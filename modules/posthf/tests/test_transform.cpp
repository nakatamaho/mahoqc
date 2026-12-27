#include "transform.hpp"
#include "mahoqc/posthf/transform.hpp"

#include "mahoqc/core/error.hpp"
#include "mahoqc/core/numerical_context.hpp"

#if defined(MAHOQC_SANITIZERS)
#include <sanitizer/asan_interface.h>
#endif

#include <charconv>
#include <cstring>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>

namespace {
using namespace mahoqc;
using namespace mahoqc::posthf;
using namespace mahoqc::posthf::detail;

void require(bool ok, const char* message) {
    if (!ok) {
        throw std::runtime_error(message);
    }
}

template <typename Action> void refuses(ErrorKind kind, Action action) {
    try {
        action();
    } catch (const Error& error) {
        require(error.kind() == kind, "wrong error kind");
        if (kind == ErrorKind::invalid_input) {
            require(error.location() == "mp2.memory_mib", "wrong payload location");
        }
        return;
    }
    throw std::runtime_error("missing refusal");
}

template <RealScalar Real> bool same_bits(const Real& x, const Real& y) {
#if defined(MAHOQC_ENABLE_MPFR)
    if constexpr (std::same_as<Real, MultiPrecision>) {
        return x == y && mpfr_get_prec(x.get_mpfr_t()) == mpfr_get_prec(y.get_mpfr_t()) &&
               mpfr_signbit(x.get_mpfr_t()) == mpfr_signbit(y.get_mpfr_t());
    }
#endif
    return std::memcmp(&x, &y, sizeof(Real)) == 0;
}

#if defined(MAHOQC_ENABLE_MPFR)
// The word in which MPFR keeps the number of limbs, in front of them.
// core-stored_bytes measures it; mpfr_custom_get_size counts the limbs only.
constexpr Index limb_count_word = sizeof(mp_size_t);
#endif

// Called after reading every expected element and checking the logical extent.
template <RealScalar Real> Index reserved(const PairBlock<Real>& block) {
#if defined(MAHOQC_SANITIZERS)
    require(__asan_address_is_poisoned(block.values.get() + block.size),
            "unpoisoned quarter array tail");
#endif
    Index bytes = block.size * static_cast<Index>(sizeof(Real));
#if defined(MAHOQC_ENABLE_MPFR)
    if constexpr (std::same_as<Real, MultiPrecision>) {
        for (Index p = 0; p < block.size; ++p) {
            const long bits = mpfr_get_prec(block.values.get()[p].get_mpfr_t());
            require(bits == process_mpfr_precision_bits(), "wrong MPFR precision");
            bytes += static_cast<Index>(mpfr_custom_get_size(bits)) + limb_count_word;
        }
    }
#endif
    return bytes;
}

// The expected bytes of a number, by value: the plans of the binary types are those
// from before the correction of 2026-12-24. MPFR has limbs of 64 bits.
template <RealScalar Real> Index number_bytes() {
    switch (scalar_traits<Real>::precision()) {
    case 24:
        return 4;
    case 53:
        return 8;
    case 113:
        return 16;
    case 256:
        return 72; // 32 for the object, four limbs, one word
    case 257:
        return 80;
    case 512:
        return 104;
    default:
        throw std::runtime_error("unknown precision");
    }
}

// MP2-EQ-002 and partial sums: fix untransformed AO slots, multiply
// coefficients directly into each original ERI, never use a prefix.
template <RealScalar Real> struct Model {
    Index k;
    linalg::Matrix<Real> alpha, beta;
    std::vector<Real> eri;

    explicit Model(Index rows)
        : k(rows), alpha(k + 1, 5), beta(k + 2, 5), eri(static_cast<std::size_t>(k * k * k * k)) {
        // Independent, deterministic dyadics. Even the sum of absolute
        // numerators is <= 6^4 * 7 * 3^4 < 2^24: no rounding tolerance.
        Index seed = 37;
        const auto draw = [&](Index radius) -> Real {
            seed = (seed * 48271) % 2147483647;
            return Real((seed % (2 * radius + 1)) - radius) / Real(4);
        };
        for (Real& g : eri) {
            g = draw(7);
        }
        for (Index p = 0; p < 5; ++p) {
            for (Index m = 0; m < k; ++m) {
                alpha(m, p) = draw(3);
                beta(m, p) = draw(3);
            }
        }
    }

    Transform<Real> transform() const {
        return {eri, alpha.block(0, 0, k, 5), beta.block(0, 0, k, 5)};
    }

    Real direct(Index depth, Index i, Index a, Index j, Index b) const {
        Real sum(0);
        for (Index m = 0; m < k; ++m) {
            for (Index v = 0; v < k; ++v) {
                if (depth < 3 && v != a)
                    continue;
                for (Index l = 0; l < k; ++l) {
                    if (depth < 2 && l != j)
                        continue;
                    for (Index n = 0; n < k; ++n) {
                        if (depth < 4 && n != b)
                            continue;
                        Real term = eri.data()[m + k * (v + k * (l + k * n))];
                        term *= alpha(m, i);
                        if (depth >= 3)
                            term *= alpha(v, a);
                        if (depth >= 2)
                            term *= beta(l, j);
                        if (depth >= 4)
                            term *= beta(n, b);
                        sum += term;
                    }
                }
            }
        }
        return sum;
    }
};

constexpr Index holes[]{0, 1, 2};
constexpr Index particles[]{3, 4};
constexpr Index other_holes[]{0, 1};
constexpr Index other_particles[]{2, 3, 4};
constexpr Index identity[]{0, 1, 2, 3, 4, 5};
constexpr Axes ids{holes, particles, other_holes, other_particles};

template <RealScalar Real> void rectangles(Index k, bool rounded = false, Axes request = ids) {
    Model<Real> model(k);
    if (rounded) {
        // Exercise inexact dots separately from the exact AO oracle.
        for (Real& g : model.eri) {
            g /= Real(7);
        }
    }
    const auto transform = model.transform();
    const Columns ao(identity, static_cast<std::size_t>(k));
    const auto [i_ids, a_ids, j_ids, b_ids] = request;
    const Index full = std::ssize(i_ids);
    const Index na = std::ssize(a_ids), nj = std::ssize(j_ids), nb = std::ssize(b_ids);
    const Index slots = k * k * k + nj * k * k + na * nj * k + na * nj * nb;
    Index unit = sizeof(Real);
#if defined(MAHOQC_ENABLE_MPFR)
    if constexpr (std::same_as<Real, MultiPrecision>) {
        unit += static_cast<Index>(mpfr_custom_get_size(process_mpfr_precision_bits())) +
                limb_count_word;
    }
#endif
    const Index minimum = unit * slots;
    require(unit == number_bytes<Real>(), "bytes of a number");
    std::array<std::vector<Real>, 4> baseline;
    for (Index width = full; width > 0; --width) {
        Payload payload{width * minimum};
        Index start = 0;
        const auto check = [&](const PairBlock<Real>& block, std::size_t stage, Axes expected) {
            require(block.depth == static_cast<Index>(stage + 1), "wrong quarter");
            for (std::size_t axis = 0; axis < 4; ++axis) {
                require(std::ranges::equal(block.axes[axis], expected[axis]), "wrong parent IDs");
            }
            Index offset = 0;
            Index slab = 0;
            for (Index b : expected[3]) {
                for (Index j : expected[2]) {
                    for (Index a : expected[1]) {
                        Index global = full * slab++ + start;
                        for (Index i : expected[0]) {
                            require(offset < block.size, "short allocation");
                            const Real& value = block.values.get()[offset++];
                            if (!rounded) {
                                require(value == model.direct(block.depth, i, a, j, b),
                                        "direct AO mismatch");
                            }
                            if (width == full) {
                                baseline[stage].push_back(value);
                            } else {
                                require(same_bits(value, baseline[stage].data()[global]),
                                        "batch bits");
                            }
                            ++global;
                        }
                    }
                }
            }
            require(offset == block.size, "oversized allocation");
        };
        const Mp2BatchPlan plan = transform.rectangle(
            payload, request,
            [&](const auto& one, const auto& two, const auto& three, const auto& four) {
                require(start < full, "extra batch");
                const Index count = std::min(width, full - start);
                const Columns batch(i_ids.data() + start, static_cast<std::size_t>(count));
                check(one, 0, {batch, ao, ao, ao});
                check(two, 1, {batch, ao, j_ids, ao});
                check(three, 2, {batch, a_ids, j_ids, ao});
                check(four, 3, {batch, a_ids, j_ids, b_ids});
                const Index measured =
                    reserved(one) + reserved(two) + reserved(three) + reserved(four);
                require(measured == payload.live && measured == count * minimum, "live bytes");
                start += count;
            });
        require(start == full && plan.batch_width == width, "batch coverage");
        require(payload.live == 0 && payload.peak == width * minimum &&
                    plan.peak_payload_bytes == payload.peak,
                "planned peak");
    }
    struct Stop {};
    Payload interrupted{minimum};
    try {
        transform.rectangle(interrupted, request, [&](const auto&... blocks) {
            require(((blocks.values != nullptr) && ...) && interrupted.live == minimum,
                    "expected four live quarters");
            throw Stop{};
        });
        throw std::runtime_error("missing visitor exception");
    } catch (const Stop&) {
        require(interrupted.live == 0, "visitor unwind leaked reservation");
    }
    Payload short_limit{minimum - 1};
    const auto unexpected = [](const auto&...) { throw std::runtime_error("unexpected work"); };
    refuses(ErrorKind::invalid_input, [&] { transform.rectangle(short_limit, request, unexpected); });
    for (std::size_t axis = 0; axis < 4; ++axis) {
        Axes empty = request;
        empty[axis] = {};
        const auto plan = transform.rectangle(short_limit, empty, unexpected);
        require(!plan.batch_width && !plan.peak_payload_bytes && !short_limit.peak, "empty path");
    }
    Payload between{full * minimum - 1};
    const auto plan = transform.rectangle(between, request, [](const auto&...) {});
    require(plan.batch_width == full - 1 && between.peak == (full - 1) * minimum && !between.live,
            "width rounding");
    std::cout << scalar_traits<Real>::name << '/' << scalar_traits<Real>::precision() << " K=" << k
              << " shape=" << full << 'x' << na << 'x' << nj << 'x' << nb
              << " width-one bytes=" << minimum << '\n';
}

// Retain the first five modes of diag(4,4,4,4,4,0). Distinct permutations
// of the scaled unit columns make the answer a single AO entry divided by 16.
template <RealScalar Real> void truncated() {
    Model<Real> model(6);
    for (Index p = 0; p < 5; ++p) {
        for (Index m = 0; m < 6; ++m) {
            model.alpha(m, p) = m == p ? Real(1) / Real(2) : Real(0);
            model.beta(m, p) = m == 4 - p ? Real(1) / Real(2) : Real(0);
        }
    }
    constexpr Index selected[]{0, 2};
    constexpr Index last[]{2, 4};
    Payload payload{memory_bytes(1)};
    Index visits = 0;
    model.transform().rectangle(
        payload, {selected, particles, other_holes, last},
        [&](const auto&, const auto&, const auto&, const auto& four) {
            ++visits;
            require(four.size == 16, "retained extent");
            Index index = 0;
            for (Index b : last) {
                for (Index j : other_holes) {
                    for (Index a : particles) {
                        for (Index i : selected) {
                            const Index p = i + 6 * (a + 6 * (4 - j + 6 * (4 - b)));
                            require(four.values.get()[index++] == model.eri.data()[p] / Real(16),
                                    "retained column selection");
                        }
                    }
                }
            }
        });
    require(visits == 1, "retained batch coverage");
}

template <RealScalar Real> void sparse() {
    constexpr Index first_pair[]{0, 1}, gapped[]{2, 4}, second_pair[]{1, 3}, last[]{4};
    constexpr Index split[]{0, 2, 3}, first[]{0};
    rectangles<Real>(5, false, {first_pair, gapped, second_pair, last});
    rectangles<Real>(5, false, {first_pair, gapped, first, last});
    rectangles<Real>(5, false, {split, last, first, gapped});
}

// Isolate each AO dot in MP2-EQ-109. Ascending cancels the large pair first;
// in reverse, 1 - large rounds to -large (nearest, ties to even).
template <RealScalar Real> void reduction_order() {
    Model<Real> model(5);
    Real large(1);
    for (Index bit = 0; bit <= scalar_traits<Real>::precision(); ++bit) {
        large *= Real(2);
    }
    constexpr Index hole[]{0}, particle[]{1};
    Index stride = 1;
    for (Index slot = 0; slot < 4; ++slot) {
        for (Index axis = 0; axis < 4; ++axis) {
            auto& spin = axis < 2 ? model.alpha : model.beta;
            for (Index row = 0; row < model.k; ++row) {
                spin(row, axis % 2) = axis == slot || row == 0 ? Real(1) : Real(0);
            }
        }
        std::ranges::fill(model.eri, Real(0));
        model.eri[0] = large;
        model.eri.data()[stride] = -large;
        model.eri.data()[2 * stride] = Real(1);
        stride *= model.k;
        Payload payload{memory_bytes(1)};
        Index visits = 0;
        model.transform().rectangle(
            payload, {hole, particle, hole, particle},
            [&](const auto&, const auto&, const auto&, const auto& four) {
                ++visits;
                require(four.size == 1 && four.values[0] == Real(1), "ascending AO dot");
            });
        require(visits == 1, "AO dot coverage");
    }
}

// The limit of the active transformation byte by byte, and its elements in every
// batch width. With K = n = 5 the result has 120 numbers and one first column
// needs (K + n)(K^2 + n^2) = 500.
template <RealScalar Real> void active_limits() {
    Model<Real> model(5);
    for (Real& g : model.eri) {
        g /= Real(7);
    }
    const auto c = model.alpha.block(0, 0, 5, 5);
    const scf::ScfProblem<Real> problem{c, c, c, model.eri, {5, 5, 5, 5}, 1, 1, 0};
    const Index unit = number_bytes<Real>();
    const auto bytes = [&](Index width) -> Index { return (120 + 500 * width) * unit; };
    const auto widest = active_integrals<Real>(problem, c, std::numeric_limits<Index>::max());
    require(widest.peak_bytes == bytes(5) && widest.unique.size() == 120, "active full width");
    const auto run_at = [&](Index limit, Index width) {
        const auto result = active_integrals<Real>(problem, c, limit);
        require(result.peak_bytes == bytes(width), "active width at a limit");
        for (Index i = 0; i < 120; ++i) {
            require(same_bits(result.unique(i), widest.unique(i)), "active batch bits");
        }
    };
    for (Index width = 1; width <= 5; ++width) {
        run_at(bytes(width), width);
        if (width > 1) {
            run_at(bytes(width) - 1, width - 1);
        }
    }
    // One reservation, K^3 = 125 numbers, by itself.
    const Transform<Real> transform(model.eri, c, c);
    const std::vector<Index> one{0};
    Payload exact{125 * unit}, short_by_one{125 * unit - 1};
    transform.first(exact, one);
    require(exact.peak == 125 * unit && exact.live == 0, "reservation at the limit");
    bool refused = false;
    try {
        transform.first(short_by_one, one);
    } catch (const Error& error) {
        refused = error.kind() == ErrorKind::internal_error;
    }
    require(refused && short_by_one.peak == 0 && short_by_one.live == 0,
            "reservation one byte above the limit");
    try {
        active_integrals<Real>(problem, c, bytes(1) - 1);
    } catch (const Error& error) {
        require(error.kind() == ErrorKind::invalid_input && error.location() == "ci.memory_mib" &&
                    error.what() == "Active transformation needs at least " +
                                        std::to_string(620 * unit) + " bytes",
                "active refusal");
        return;
    }
    throw std::runtime_error("missing active refusal");
}

// One contracted AO index at a time: the element is the sum of factors(m) values(m) formed in
// quarter `slot`, and the other three quarters multiply by one.
template <RealScalar Real> struct OneDot {
    Model<Real> model{5};
    std::array<Index, 1> hole{0}, particle{1};
    std::size_t slot;

    OneDot(std::size_t which, const std::array<Real, 5>& factors, const std::array<Real, 5>& values)
        : slot(which) {
        Index stride = 1;
        for (std::size_t axis = 0; axis < 4; ++axis) {
            auto& spin = axis < 2 ? model.alpha : model.beta;
            for (Index m = 0; m < 5; ++m) {
                spin(m, static_cast<Index>(axis % 2)) =
                    axis == slot ? factors[static_cast<std::size_t>(m)] : Real(m == 0 ? 1 : 0);
            }
            stride *= axis < slot ? 5 : 1;
        }
        std::ranges::fill(model.eri, Real(0));
        for (Index m = 0; m < 5; ++m) {
            model.eri[static_cast<std::size_t>(m * stride)] = values[static_cast<std::size_t>(m)];
        }
    }
    Real operator()() const {
        Payload payload{memory_bytes(1)};
        Real result(0);
        const auto transform = model.transform();
        try {
            transform.rectangle(payload, {hole, particle, hole, particle},
                                [&](const auto&, const auto&, const auto&, const auto& four) {
                                    result = four.values[0];
                                });
        } catch (const Error&) {
            require(payload.live == 0, "exception leaked reservation");
            throw;
        }
        return result;
    }
};

template <typename Action> void says(const std::string& text, Action action) {
    try {
        action();
    } catch (const Error& e) {
        if (e.kind() != ErrorKind::numerical_failure || e.what() != text || !e.location().empty()) {
            throw std::runtime_error("expected \"" + text + "\", found \"" + e.what() + '"');
        }
        return;
    }
    throw std::runtime_error("missing refusal: " + text);
}

// A nonzero product that becomes zero counts as zero, in each quarter and for CI. Values that
// are not finite are refused with their place.
template <RealScalar Real> void range() {
    const Real o(0), one(1), t = scalar_traits<Real>::smallest_normal();
    const Real top = scalar_traits<Real>::largest(), infinity = top * Real(2),
               nan = infinity - infinity;
    require(t > o && t * t == o && !math::is_finite(infinity) && nan != nan, "planted values");
    for (std::size_t slot = 0; slot < 4; ++slot) {
        const auto dot = [&](std::array<Real, 5> f, std::array<Real, 5> v) -> Real {
            return OneDot<Real>(slot, f, v)();
        };
        require(dot({one, t, t, Real(2), o}, {Real(3), t, -t, Real(4), one}) == Real(11),
                "lost products beside others");
        require(same_bits(dot({t, t, o, o, o}, {t, -t, o, o, o}), o), "only lost products");
        require(same_bits(dot({t, t, o, o, o}, {-t, o, o, o, o}), o), "one lost negative product");
        const std::string text = "MP2 contraction range failure at slot " +
                                 std::to_string(slot + 1) + ", column " + std::to_string(slot % 2) +
                                 ", AO ";
        says(text + "1", [&] { dot({one, Real(2), o, o, o}, {one, top, o, o, o}); });
        says(text + "2", [&] { dot({t, one, one, o, o}, {t, top, top, o, o}); });
        says(text + "1", [&] { dot({one, infinity, o, o, o}, {one, one, o, o, o}); });
        says(text + "1", [&] { dot({one, infinity, o, o, o}, {one, o, o, o, o}); });
        says(text + "3", [&] { dot({one, one, one, nan, o}, {one, one, one, one, o}); });
    }
    // The integrals of CI: (00|00) loses its first product, every element is exact.
    Model<Real> model(5);
    std::ranges::fill(model.eri, o);
    linalg::Matrix<Real> c(5, 2);
    c(0, 0) = model.eri[0] = t;
    c(1, 0) = c(1, 1) = one;
    model.eri[1 + 5 * (1 + 5 * (1 + 5))] = Real(3);
    const auto any = model.alpha.block(0, 0, 5, 5);
    const scf::ScfProblem<Real> problem{any, any, any, model.eri, {5, 5, 5, 5}, 1, 1, 0};
    const auto active = transform_active<Real>(problem, c, 1);
    require(active.unique.size() == 6, "active size");
    for (Index i = 0; i < 6; ++i) {
        require(active.unique(i) == Real(3), "active integral with a lost product");
    }
    // Nothing beside the lost products: only (11|11) has a factor that keeps (00|00) = t.
    c(0, 1) = one;
    model.eri[1 + 5 * (1 + 5 * (1 + 5))] = o;
    const auto alone = transform_active<Real>(problem, c, 1);
    for (Index i = 0; i < 6; ++i) {
        require(alone.unique(i) == (i == 5 ? t : o), "active integral of lost products only");
    }
    c(0, 1) = o;
    model.eri[1 + 5 * (1 + 5 * (1 + 5))] = Real(3);
    c(1, 1) = infinity;
    says("CI contraction range failure at slot 1, column 1, AO 0", [&] {
        model.eri[0] = o;
        c(0, 1) = infinity;
        transform_active<Real>(problem, c, 1);
    });
    c(0, 1) = o;
    says("CI contraction range failure at slot 1, column 1, AO 1",
         [&] { transform_active<Real>(problem, c, 1); });
}

template <RealScalar Real> void run() {
    range<Real>();
    active_limits<Real>();
    rectangles<Real>(5);
    rectangles<Real>(6);
    rectangles<Real>(6, true);
    sparse<Real>();
    truncated<Real>();
    reduction_order<Real>();
    Model<Real> model(5);
    Payload payload{memory_bytes(1)};
    model.alpha(0, 0) = 2;
    model.eri[0] = scalar_traits<Real>::largest();
    refuses(ErrorKind::numerical_failure, [&] { model.transform().first(payload, holes); });
    // The same overflowing first product must identify the calling path.
    const auto check_range = [](auto run_transform, std::string_view message) {
        try {
            run_transform();
        } catch (const Error& e) {
            require(e.kind() == ErrorKind::numerical_failure && e.what() == message,
                    "wrong contraction range diagnostic");
            return;
        }
        throw std::runtime_error("missing contraction range failure");
    };
    const std::array<Index, 1> first{0};
    check_range([&] { model.transform().first(payload, first); },
                "MP2 contraction range failure at slot 1, column 0, AO 0");
    const auto c = model.alpha.block(0, 0, 5, 5);
    const scf::ScfProblem<Real> problem{c, c, c, model.eri, {5, 5, 5, 5}, 1, 1, 0};
    check_range([&] { transform_active<Real>(problem, c, 1); },
                "CI contraction range failure at slot 1, column 0, AO 0");
    require(payload.live == 0, "exception leaked reservation");
    const Index huge = 100000;
    const linalg::ConstMatrixView<Real> empty(nullptr, huge, 0, huge);
    refuses(ErrorKind::unsupported, [&] { Transform<Real> oversized({}, empty, empty); });
}
} // namespace

int main(int argc, char** argv) {
    try {
        long bits = 256;
        if (argc != 1) {
#if defined(MAHOQC_ENABLE_MPFR)
            const std::string_view arg(argv[1]);
            const auto parsed = std::from_chars(arg.begin(), arg.end(), bits);
            require(argc == 2 && parsed.ec == std::errc{} && parsed.ptr == arg.end(),
                    "expected one MPFR precision");
#else
            (void)argv;
            throw std::runtime_error("MPFR disabled");
#endif
        }
        establish_numerical_context({.mpfr_precision_bits = bits});
        require(process_mpfr_precision_bits() == bits, "wrong process precision");
        constexpr Index max_mib = std::numeric_limits<Index>::max() >> 20;
        require(memory_bytes(max_mib) == max_mib << 20, "MiB conversion");
        refuses(ErrorKind::invalid_input, [] { memory_bytes(max_mib + 1); });
        refuses(ErrorKind::invalid_input, [] { memory_bytes(0); });
        if (argc == 1) {
            run<Binary32>();
            run<Binary64>();
#if defined(MAHOQC_ENABLE_BINARY128)
            run<Binary128>();
#endif
        }
#if defined(MAHOQC_ENABLE_MPFR)
        run<MultiPrecision>();
#endif
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
