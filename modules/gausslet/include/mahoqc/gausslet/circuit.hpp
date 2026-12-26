#ifndef MAHOQC_GAUSSLET_CIRCUIT_HPP
#define MAHOQC_GAUSSLET_CIRCUIT_HPP

#include "mahoqc/core/error.hpp"
#include "mahoqc/core/scalar.hpp"

#include <algorithm>
#include <array>
#include <limits>
#include <span>
#include <utility>
#include <vector>

namespace mahoqc::gausslet {

struct Range {
    Index first;
    Index count;
};

template <typename Scalar> struct Sequence {
    Index first = 0;
    std::vector<Scalar> values;
};

// TWV-EQ-001: scaling, edge sum, left-positive edge difference. No root claim.
template <RealScalar Real> struct Bank {
    std::vector<Real> angles;
    std::array<Sequence<Real>, 3> columns;
};

namespace detail {

inline Index add(Index a, Index b) {
    if ((b > 0 && a > std::numeric_limits<Index>::max() - b) ||
        (b < 0 && a < std::numeric_limits<Index>::min() - b)) {
        throw Error(ErrorKind::unsupported, "Gausslet index overflow");
    }
    return a + b;
}

inline Index triple(Index n) { return add(add(n, n), n); }

inline Index size(std::size_t n) {
    if (!std::in_range<Index>(n)) {
        throw Error(ErrorKind::unsupported, "Gausslet sequence too large");
    }
    return static_cast<Index>(n);
}

template <typename Scalar> Sequence<Scalar> zeros(Range range) {
    Sequence<Scalar> result;
    result.first = range.first;
    if (std::cmp_greater(range.count, result.values.max_size())) {
        throw Error(ErrorKind::unsupported, "Gausslet allocation too large");
    }
    result.values.assign(static_cast<std::size_t>(range.count), Scalar(0));
    return result;
}

// TWV-EQ-002. Both intervals start at 2-3N and consist of complete cells.
inline Range envelope(Index depth, std::size_t channel) {
    if (depth < 1) {
        throw Error(ErrorKind::invalid_input, "Gausslet circuit needs at least one angle");
    }
    const Index extent = triple(depth);
    return {2 - extent, add(extent, channel == 0 ? extent - 3 : extent)};
}

template <typename Scalar> void check(const std::vector<Scalar>& values, ErrorKind kind) {
    using Real = typename scalar_traits<Scalar>::real_type;
    for (const Scalar& value : values) {
        if constexpr (scalar_traits<Scalar>::is_complex) {
            if (math::is_finite(Real(value.real())) && math::is_finite(Real(value.imag()))) {
                continue;
            }
        } else if (math::is_finite(value)) {
            continue;
        }
        throw Error(kind, "Nonfinite gausslet data");
    }
}

// A differentiated layer has no odd projector (TWV-EQ-101).
template <RealScalar Real>
Bank<Real> propagate(std::span<const Real> angles, std::size_t derivative) {
    const Index depth = detail::size(angles.size());
    const Range edge = detail::envelope(depth, 1);
    Bank<Real> bank;
    bank.angles.assign(angles.begin(), angles.end());
    detail::check(bank.angles, ErrorKind::invalid_input);
    const Real half_root = math::sqrt(Real(2)) / 2;
    for (std::size_t h = 0; h < 3; ++h) {
        bank.columns[h] = detail::zeros<Real>(detail::envelope(depth, h));
    }
    const std::size_t origin = static_cast<std::size_t>(-edge.first);
    bank.columns[0].values[origin] = Real(1);
    for (std::size_t h = 1; h < 3; ++h) {
        bank.columns[h].values[origin + 1] = half_root;
        bank.columns[h].values[origin + 2] = h == 1 ? half_root : Real(-half_root);
    }

    for (std::size_t k = 0; k < angles.size(); ++k) {
        const Real c = math::cos(angles[k]), s = math::sin(angles[k]);
        const Real cosine = k == derivative ? Real(-s) : c;
        const Real coupling = (k == derivative ? c : s) * half_root;
        const Real odd(k == derivative ? 0 : 1);
        const Real same = (cosine + odd) / 2;
        const Real opposite = (cosine - odd) / 2;
        for (auto& column : bank.columns) {
            auto& x = column.values;
            const std::size_t count = x.size();
            // The omitted exterior exchanges have two zero inputs until the last layer.
            if (k != 0) {
                for (std::size_t i = 3; i < count; i += 3) {
                    std::swap(x[i - 1], x[i]);
                }
            }
            // TWV-EQ-101 in the original site coordinates.
            for (std::size_t i = 0; i < count; i += 3) {
                const Real left = x[i], center = x[i + 1], right = x[i + 2];
                x[i] = same * left + coupling * center + opposite * right;
                x[i + 1] = cosine * center - coupling * (left + right);
                x[i + 2] = same * right + coupling * center + opposite * left;
            }
        }
    }
    for (const auto& column : bank.columns) {
        detail::check(column.values, ErrorKind::numerical_failure);
    }
    return bank;
}

} // namespace detail

template <RealScalar Real> Bank<Real> synthesize(std::span<const Real> angles) {
    return detail::propagate<Real>(angles, angles.size());
}

namespace detail {

template <RealScalar Real>
Range hull(const Bank<Real>& bank, const std::array<Range, 3>& ranges, Index halo) {
    if (halo < 0) {
        throw Error(ErrorKind::invalid_input, "Negative gausslet halo");
    }
    check(bank.angles, ErrorKind::invalid_input);
    bool empty = true;
    Index first = 0, last = 0;
    for (std::size_t h = 0; h < 3; ++h) {
        const Range mask = envelope(size(bank.angles.size()), h);
        const auto& column = bank.columns[h];
        const auto [start, count] = ranges[h];
        if (count < 0 || column.first != mask.first || size(column.values.size()) != mask.count) {
            throw Error(ErrorKind::invalid_input, "Invalid gausslet channel range");
        }
        check(column.values, ErrorKind::invalid_input);
        if (count == 0) {
            continue;
        }
        const Index low = add(triple(start), mask.first);
        const Index high = add(triple(add(start, count - 1)), add(mask.first, mask.count - 1));
        first = empty ? low : std::min(first, low);
        last = empty ? high : std::max(last, high);
        empty = false;
    }
    if (empty) {
        return {0, 0};
    }
    first = add(first, -halo);
    last = add(last, halo);
    // Subtract in unsigned arithmetic: the ordered endpoints can straddle zero.
    const std::uint64_t width =
        static_cast<std::uint64_t>(last) - static_cast<std::uint64_t>(first);
    if (!std::in_range<Index>(width)) {
        throw Error(ErrorKind::unsupported, "Gausslet hull too wide");
    }
    return {first, add(static_cast<Index>(width), 1)};
}

// hull has proved every shifted support lies inside the same storage interval.
template <RealScalar Real, typename Visit>
void visit(const Bank<Real>& bank, const std::array<Range, 3>& ranges, Index first, Visit apply) {
    for (std::size_t h = 0; h < 3; ++h) {
        const auto& column = bank.columns[h];
        for (Index i = 0; i < ranges[h].count; ++i) {
            const Index offset = 3 * (ranges[h].first + i) + column.first - first;
            for (std::size_t k = 0; k < column.values.size(); ++k) {
                apply(h, static_cast<std::size_t>(i), static_cast<std::size_t>(offset) + k,
                      column.values[k]);
            }
        }
    }
}

} // namespace detail

template <typename Scalar>
Sequence<Scalar> synthesize(const Bank<typename scalar_traits<Scalar>::real_type>& bank,
                            const std::array<Sequence<Scalar>, 3>& channels, Index halo = 0) {
    using Real = typename scalar_traits<Scalar>::real_type;
    std::array<Range, 3> ranges{};
    for (std::size_t h = 0; h < 3; ++h) {
        detail::check(channels[h].values, ErrorKind::invalid_input);
        ranges[h] = {channels[h].first, detail::size(channels[h].values.size())};
    }
    auto line = detail::zeros<Scalar>(detail::hull(bank, ranges, halo));
    detail::visit(bank, ranges, line.first,
                  [&](std::size_t h, std::size_t i, std::size_t n, const Real& tap) {
                      line.values[n] += channels[h].values[i] * tap;
                  });
    detail::check(line.values, ErrorKind::numerical_failure);
    return line;
}

template <typename Scalar>
std::array<Sequence<Scalar>, 3> analyze(const Bank<typename scalar_traits<Scalar>::real_type>& bank,
                                        const std::array<Range, 3>& ranges,
                                        const Sequence<Scalar>& line, Index halo = 0) {
    using Real = typename scalar_traits<Scalar>::real_type;
    const Range expected = detail::hull(bank, ranges, halo);
    if (line.first != expected.first || detail::size(line.values.size()) != expected.count) {
        throw Error(ErrorKind::invalid_input, "Mismatched gausslet analysis interval");
    }
    detail::check(line.values, ErrorKind::invalid_input);
    std::array<Sequence<Scalar>, 3> channels;
    for (std::size_t h = 0; h < 3; ++h) {
        channels[h] = detail::zeros<Scalar>(ranges[h]);
    }
    // The conjugate transpose of a real mask leaves its taps unchanged.
    detail::visit(bank, ranges, line.first,
                  [&](std::size_t h, std::size_t i, std::size_t n, const Real& tap) {
                      channels[h].values[i] += line.values[n] * tap;
                  });
    for (const auto& channel : channels) {
        detail::check(channel.values, ErrorKind::numerical_failure);
    }
    return channels;
}

} // namespace mahoqc::gausslet

#endif
