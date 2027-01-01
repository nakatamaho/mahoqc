#pragma once
#include "mahoqc/gausslet/line.hpp"
#include "mahoqc/gausslet/map.hpp"
#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/linalg/operations.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <utility>
#include <vector>

// Complete integrals of pair densities, GPB-EQ-010 and GPB-EQ-110: the reference of
// docs/verification/gausslet-product.md, "The error of the diagonal rule". Test code, no part
// of the library. Large arrays are in Real; amplitudes, positions, differences of positions and
// the last sums are in Wide.
//
// An integer a on one axis stands for the Gaussian exp(-((L u - a/2)/rho)^2) of GPB-EQ-110,
// with the stride L and the primitive width rho of the line.

namespace mahoqc::gausslet_product::complete {

template <RealScalar Real> using Input = linalg::ConstMatrixView<Real>;
template <RealScalar Real> using Output = linalg::MatrixView<Real>;
template <class T> std::size_t place(T i) { return static_cast<std::size_t>(i); }

inline Index magnitude(Index i) { return i < 0 ? -i : i; }

inline void require(bool good, ErrorKind kind, const char* reason) {
    if (!good)
        throw Error(kind, reason);
}

// The primitives of the functions of one axis: m = low, ..., low + count - 1. All stored
// amplitudes with |m| <= cut around each site have a place.
template <RealScalar Real, RealScalar Wide> struct PrimitiveAxis {
    Index stride, first, sites, cut, low, count;
    Wide width; // rho
    gausslet::CoordinateMap<Wide, Wide> map;
    std::vector<Wide> taps; // c_m without the height, for all stored m >= 0

    PrimitiveAxis(const gausslet::Line<Real>& line, const gausslet::MapSpec<Real>& spec,
                  Index first_site, Index number, Index largest)
        : stride(gausslet::detail::power_of_three(line.expansion.stages)), first(first_site),
          sites(number), cut(std::min(largest, -line.expansion.taps.first)),
          low(stride * first - cut), count(stride * (sites - 1) + 2 * cut + 1),
          width(math::from_integer<Wide>(line.expansion.width.numerator) /
                math::from_integer<Wide>(line.expansion.width.denominator)),
          map(widened(spec)) {
        const auto& stored = line.expansion.taps;
        const Index half = -stored.first;
        for (Index m = 0; m <= half; ++m) {
            const Real &right = stored.values[place(half + m)],
                       &left = stored.values[place(half - m)];
            require(right == left, ErrorKind::unsupported, "Amplitudes are not even");
            taps.push_back(math::convert<Wide>(right));
        }
    }

    Wide tap(Index m) const { return taps[place(magnitude(m))]; }
    // The amplitudes of m and the site with the height of the primitive, zero beyond a cut of
    // its own that is not larger.
    linalg::Matrix<Wide> amplitudes(Index own) const {
        const Wide sigma = width / math::from_integer<Wide>(stride);
        const Wide height = 1 / math::sqrt(math::sqrt(Wide(math::pi<Wide>() * sigma * sigma)));
        linalg::Matrix<Wide> result(count, sites);
        const Index reach = std::min(own, cut);
        for (Index j = 0; j < sites; ++j)
            for (Index m = -reach; m <= reach; ++m)
                result(stride * j + m + cut, j) = height * tap(m);
        return result;
    }
    // The products: a = 2 low, ..., 2 low + products() - 1.
    Index first_product() const { return 2 * low; }
    Index products() const { return 2 * count - 1; }
    bool symmetric() const {
        const auto& spec = map.spec();
        return 2 * low + count - 1 == 0 && spec.offset == 0 && spec.centers.size() == 1 &&
               spec.centers[0] == 0;
    }
    // Integral of one product Gaussian over u.
    Wide area() const {
        return math::sqrt(math::pi<Wide>()) * width / math::from_integer<Wide>(stride);
    }

  private:
    static gausslet::MapSpec<Wide> widened(const gausslet::MapSpec<Real>& spec) {
        gausslet::MapSpec<Wide> result;
        for (const Real& x : spec.centers)
            result.centers.push_back(math::convert<Wide>(x));
        for (const Real& x : spec.cores)
            result.cores.push_back(math::convert<Wide>(x));
        if (spec.strength)
            result.strength = math::convert<Wide>(*spec.strength);
        result.spacing = math::convert<Wide>(spec.spacing);
        result.offset = math::convert<Wide>(spec.offset);
        return result;
    }
};

// A number of Wide as a sum of two of Real, so that a difference of two positions is formed
// before the rounding: the leading parts of neighbors subtract without an error.
template <RealScalar Real> struct Split {
    std::vector<Real> high, low;
    template <RealScalar Wide> void push_back(const Wide& x) {
        high.push_back(math::convert<Real>(x));
        low.push_back(math::convert<Real>(Wide(x - math::convert<Wide>(high.back()))));
    }
    Real difference(std::size_t p, std::size_t q) const {
        return Real(high[p] - high[q]) + Real(low[p] - low[q]);
    }
};

template <RealScalar Real> Real upper_half(const linalg::Matrix<Real>& p, Index i, Index j) {
    return Real(p(i, j) + p(j, i)) / 2;
}
template <RealScalar Real> void symmetrize(linalg::Matrix<Real>& p) {
    for (Index j = 0; j < p.columns(); ++j)
        for (Index i = 0; i <= j; ++i)
            p(i, j) = p(j, i) = upper_half(p, i, j);
}

// Rows first, ..., last - 1 in which a column is not negligible.
struct Window {
    Index first, last;
};

// The nodes of one rule, for the comparison of the map.
template <RealScalar Wide> struct MapNodes {
    std::vector<Wide> u, x, density;
};

// An inner node of a Gaussian that is sharp at the outer node x: the scaled distance v and
// the map at x + v/sqrt(zeta).
template <RealScalar Wide> struct InnerNode {
    Wide outer, scaled, x, u, density;
};
template <RealScalar Real, RealScalar Wide>
InnerNode<Wide> inner_node(const PrimitiveAxis<Real, Wide>& axis, const Wide& outer,
                           const Wide& scaled, const Wide& root) {
    const Wide x = outer + scaled / root;
    return {outer, scaled, x, axis.map.reference(x).value, axis.map.density(x).value};
}

// What makes one rule, all of it chosen by the caller. The meaning of `order` and `inner`
// depends on the rule.
struct RuleSize {
    Index order;    // nodes of u for each site (a), of each panel (b)
    Index inner;    // nodes of the scaled distance for each unit (a), of each panel (b)
    Index exponent; // cutoff: exp(-exponent) is left out
    Index switch_;  // sharp below switch_/100 of a site
};

// Rule (a) for the factors P of GPB-EQ-010: equal steps in u, and for a Gaussian that is sharp
// at the outer node equal steps in the scaled distance v = sqrt(zeta) (x' - x).
template <RealScalar Real, RealScalar Wide> class EqualSteps {
  public:
    EqualSteps(const PrimitiveAxis<Real, Wide>& axis, const RuleSize& size)
        : axis_(axis), size_(size) {
        const Wide steps = math::from_integer<Wide>(size.order);
        const Wide stride = math::from_integer<Wide>(axis.stride);
        const Wide cutoff = math::from_integer<Wide>(size.exponent);
        const Wide reach = math::sqrt(cutoff) * axis.width / stride; // of a Gaussian, in sites
        const Index n = axis.products(), least = axis.first_product();
        const auto node = [&](Index a, const Wide& shift) -> Index {
            const Wide u = math::from_integer<Wide>(a) / Wide(2 * stride) + shift;
            return gausslet::detail::to_site(math::floor(Wide(u * steps)));
        };
        first_ = node(least, Wide(-reach));
        const Index last = node(least + n - 1, reach) + 1;
        for (Index p = first_; p <= last; ++p) {
            const Wide u = math::from_integer<Wide>(p) / steps;
            nodes_.u.push_back(u);
            nodes_.x.push_back(axis.map.position(u).unrounded);
            nodes_.density.push_back(axis.map.density(nodes_.x.back()).value);
            x_.push_back(nodes_.x.back());
        }
        g_ = linalg::Matrix<Real>(last - first_ + 1, n);
        weight_ = math::convert<Real>(Wide(1 / steps));
        for (Index a = 0; a < n; ++a) {
            const Window w{std::max(first_, node(least + a, Wide(-reach))) - first_,
                           std::min(last, node(least + a, reach) + 1) - first_ + 1};
            windows_.push_back(w);
            widest_ = std::max(widest_, w.last - w.first);
            for (Index p = w.first; p < w.last; ++p) {
                const Wide y =
                    Wide(stride * nodes_.u[place(p)] - math::from_integer<Wide>(least + a) / 2) /
                    axis.width;
                g_(p, a) = math::convert<Real>(math::exp(Wide(-y * y)));
            }
        }
        const Wide step = 1 / math::from_integer<Wide>(size.inner);
        for (Index i = 0; Wide(step * step) * math::from_integer<Wide>(i * i) <= cutoff; ++i)
            for (const Index k : {i, -i}) {
                if (i == 0 && !distances_.empty())
                    continue;
                const Wide v = step * math::from_integer<Wide>(k);
                distances_.push_back(v);
                falls_.push_back(Wide(step * math::exp(Wide(-v * v))));
            }
    }

    const MapNodes<Wide>& nodes() const { return nodes_; }
    // Roundings on one path through a factor: both sums, and the arguments of the exponentials.
    Index roundings() const {
        return 2 * std::max(widest_, gausslet::detail::size(distances_.size())) +
               8 * size_.exponent + 16;
    }

    // Every `skip`-th inner node of all sharp Gaussians.
    std::vector<InnerNode<Wide>> inner_nodes(const Real& exponent, Index skip) const {
        const Wide root = math::sqrt(math::convert<Wide>(exponent));
        std::vector<InnerNode<Wide>> result;
        Index number = 0;
        for (Index p = 0; p < g_.rows(); ++p)
            for (const Wide& v : distances_)
                if (is_sharp(p, math::sqrt(exponent)) && number++ % skip == 0)
                    result.push_back(inner_node(axis_, nodes_.x[place(p)], v, root));
        return result;
    }

    linalg::Matrix<Real> factor(const Real& exponent) const {
        const Index count = g_.rows(), n = g_.columns(), block = 64, group = 12;
        const Real root = math::sqrt(exponent), limit = math::from_integer<Real>(size_.exponent);
        const Real cut = math::sqrt(limit);
        linalg::Matrix<Real> inner(count, n); // the integral over u' for each outer node
        std::vector<Index> broad;
        for (Index p = 0; p < count; ++p)
            if (is_sharp(p, root))
                sharp(exponent, p, inner);
            else
                broad.push_back(p);
        linalg::Matrix<Real> kernel(block, count), part(block, group);
        for (std::size_t s = 0; s < broad.size(); s += place(block)) {
            const Index rows = std::min(block, gausslet::detail::size(broad.size() - s));
            for (Index o = 0; o < count; ++o)
                for (Index i = 0; i < rows; ++i) {
                    const std::size_t p = place(broad[s + place(i)]), q = place(o);
                    const Real d = root * x_.difference(p, q);
                    kernel(i, o) = math::abs(d) > cut ? Real(0) : math::exp(Real(-d * d));
                }
            for (Index a = 0; a < n; a += group) {
                const Index columns = std::min(group, n - a);
                const Index first = windows_[place(a)].first;
                const Index size = windows_[place(a + columns - 1)].last - first;
                linalg::multiply(linalg::Transpose::none, linalg::Transpose::none, weight_,
                                 std::as_const(kernel).block(0, first, rows, size),
                                 g_.block(first, a, size, columns), Real(0),
                                 part.block(0, 0, rows, columns));
                for (Index k = 0; k < columns; ++k)
                    for (Index i = 0; i < rows; ++i)
                        inner(broad[s + place(i)], a + k) = part(i, k);
            }
        }
        linalg::Matrix<Real> result(n, n);
        for (Index a = 0; a < n; a += group) {
            const Index rows = std::min(group, n - a), first = windows_[place(a)].first;
            const Index size = windows_[place(a + rows - 1)].last - first;
            linalg::multiply(linalg::Transpose::transpose, linalg::Transpose::none, weight_,
                             g_.block(first, a, size, rows),
                             std::as_const(inner).block(first, 0, size, n), Real(0),
                             result.block(a, 0, rows, n));
        }
        symmetrize(result);
        return result;
    }

  private:
    bool is_sharp(Index p, const Real& root) const {
        const Real density = math::convert<Real>(nodes_.density[place(p)]);
        return density / (math::sqrt(Real(2)) * root) <
               math::from_integer<Real>(size_.switch_) / 100;
    }

    void sharp(const Real& exponent, Index p, linalg::Matrix<Real>& inner) const {
        const Wide root = math::sqrt(math::convert<Wide>(exponent));
        const Wide stride = math::from_integer<Wide>(axis_.stride);
        const Real limit = math::from_integer<Real>(size_.exponent);
        const Real rho = math::convert<Real>(axis_.width);
        const Index n = g_.columns(), least = axis_.first_product();
        const Index reach =
            1 + gausslet::detail::to_site(math::ceil(Real(2 * rho * math::sqrt(limit))));
        for (std::size_t i = 0; i < distances_.size(); ++i) {
            const auto node = inner_node(axis_, nodes_.x[place(p)], distances_[i], root);
            const Real weight = math::convert<Real>(Wide(falls_[i] / root * node.density));
            const Wide y = 2 * stride * node.u; // in units of a
            const Wide whole = math::floor(y);
            const Index center = gausslet::detail::to_site(whole) - least;
            const Real rest = math::convert<Real>(Wide(y - whole));
            for (Index a = std::max(Index(0), center - reach); a <= std::min(n - 1, center + reach);
                 ++a) {
                const Real t = Real(rest + math::from_integer<Real>(center - a)) / Real(2 * rho);
                if (t * t <= limit)
                    inner(p, a) += weight * math::exp(Real(-t * t));
            }
        }
    }

    const PrimitiveAxis<Real, Wide>& axis_;
    RuleSize size_;
    Index first_ = 0, widest_ = 0;
    MapNodes<Wide> nodes_;
    Split<Real> x_;
    linalg::Matrix<Real> g_;
    Real weight_;
    std::vector<Window> windows_;
    std::vector<Wide> distances_, falls_;
};

// Gauss-Legendre nodes and weights on [-1, 1], by Newton steps.
template <RealScalar Wide> std::vector<std::array<Wide, 2>> legendre(Index order) {
    std::vector<std::array<Wide, 2>> rule;
    const Wide n = math::from_integer<Wide>(order);
    for (Index i = order - 1; i >= 0; --i) {
        Wide z = math::cos(Wide(math::pi<Wide>() * Wide(math::from_integer<Wide>(4 * i + 3) / 4) /
                                Wide(n + Wide(1) / 2)));
        Wide slope(1);
        for (int step = 0; step < 20; ++step) {
            Wide last(1), value = z;
            for (Index k = 2; k <= order; ++k) {
                const Wide next = Wide(math::from_integer<Wide>(2 * k - 1) * z * value -
                                       math::from_integer<Wide>(k - 1) * last) /
                                  math::from_integer<Wide>(k);
                last = value;
                value = next;
            }
            slope = n * Wide(z * value - last) / Wide(z * z - 1);
            z -= value / slope;
        }
        rule.push_back({z, Wide(2 / Wide(Wide(1 - z * z) * slope * slope))});
    }
    return rule;
}

// Rule (b), written apart from rule (a): Gauss-Legendre panels of half a site in both
// variables, for a sharp Gaussian panels of a unit length in v. The double sum runs over the
// supports of the two Gaussians only.
template <RealScalar Real, RealScalar Wide> class Panels {
    // One node with the values of all Gaussians that do not vanish there.
    struct Row {
        Index first = 0;
        std::vector<Real> values;
    };

  public:
    Panels(const PrimitiveAxis<Real, Wide>& axis, const RuleSize& size) : axis_(axis), size_(size) {
        const auto rule = legendre<Wide>(size.order), short_rule = legendre<Wide>(size.inner);
        const Index per_site = 2 * axis.stride; // products for each site
        const Real reach = extent();
        const Index margin = 1 + gausslet::detail::to_site(math::ceil(
                                     Real(2 * reach / math::from_integer<Real>(per_site))));
        // Panels k/2 <= u <= (k+1)/2.
        const Index least = axis.first_product(), most = least + axis.products() - 1;
        const Index begin = -((-least + per_site) * 2 / per_site) - margin;
        const Index end = (most + per_site) * 2 / per_site + margin;
        for (Index k = begin; k < end; ++k)
            for (const auto& [t, w] : rule) {
                const Wide u = Wide(math::from_integer<Wide>(2 * k + 1) + t) / 4;
                const auto x = axis.map.position(u);
                nodes_.u.push_back(u);
                nodes_.x.push_back(x.unrounded);
                nodes_.density.push_back(axis.map.density(x.unrounded).value);
                x_.push_back(x.unrounded);
                Row row = evaluate(Wide(u * math::from_integer<Wide>(per_site)));
                const Real weight = math::convert<Real>(Wide(w / 4));
                for (Real& value : row.values)
                    value *= weight;
                rows_.push_back(std::move(row));
            }
        const Real limit = math::from_integer<Real>(size.exponent);
        const Index units = gausslet::detail::to_site(math::ceil(math::sqrt(limit)));
        for (Index k = -units; k < units; ++k)
            for (const auto& [t, w] : short_rule) {
                const Wide v = Wide(math::from_integer<Wide>(2 * k + 1) + t) / 2;
                scaled_.push_back({v, Wide(w / 2 * math::exp(Wide(-v * v)))});
            }
        for (const Row& row : rows_)
            overlaps_ += gausslet::detail::size(row.values.size());
        overlaps_ = overlaps_ / axis.products() + 2 * size.order;
    }

    const MapNodes<Wide>& nodes() const { return nodes_; }
    Index roundings() const {
        return overlaps_ + std::max(overlaps_, gausslet::detail::size(scaled_.size())) +
               8 * size_.exponent + 16;
    }

    std::vector<InnerNode<Wide>> inner_nodes(const Real& exponent, Index skip) const {
        const Wide root = math::sqrt(math::convert<Wide>(exponent));
        std::vector<InnerNode<Wide>> result;
        Index number = 0;
        for (std::size_t p = 0; p < rows_.size(); ++p)
            for (const auto& node : scaled_)
                if (narrow_at(p, math::convert<Real>(root)) && number++ % skip == 0)
                    result.push_back(inner_node(axis_, nodes_.x[p], node[0], root));
        return result;
    }

    linalg::Matrix<Real> factor(const Real& exponent) const {
        const Index n = axis_.products();
        const Wide root = math::sqrt(math::convert<Wide>(exponent));
        const Real narrow = math::convert<Real>(root);
        linalg::Matrix<Real> result(n, n);
        std::vector<Real> inner(place(n));
        for (std::size_t p = 0; p < rows_.size(); ++p) {
            if (rows_[p].values.empty())
                continue;
            std::fill(inner.begin(), inner.end(), Real(0));
            if (narrow_at(p, narrow))
                around(p, root, inner);
            else
                across(p, narrow, inner);
            const Row& row = rows_[p];
            for (std::size_t a = 0; a < row.values.size(); ++a) {
                Real* column = &result(0, row.first + static_cast<Index>(a));
                const Real value = row.values[a];
                for (std::size_t b = 0; b < inner.size(); ++b)
                    column[b] += value * inner[b];
            }
        }
        symmetrize(result);
        return result;
    }

  private:
    // Whether the Gaussian at a node is narrower than the switch, in sites.
    bool narrow_at(std::size_t p, const Real& root) const {
        const Real density = math::convert<Real>(nodes_.density[p]);
        const Real spread = density / Real(root * math::sqrt(Real(2)));
        return 100 * spread < math::from_integer<Real>(size_.switch_);
    }

    // Distance in units of a at which a Gaussian falls to exp(-exponent).
    Real extent() const {
        return 2 * math::convert<Real>(axis_.width) *
               math::sqrt(math::from_integer<Real>(size_.exponent));
    }

    // All Gaussians at 2 L u = y.
    Row evaluate(const Wide& y) const {
        const Real reach = extent();
        const Wide shifted = y - math::from_integer<Wide>(axis_.first_product());
        const Index low =
            gausslet::detail::to_site(math::ceil(Wide(shifted - math::convert<Wide>(reach))));
        const Index high =
            gausslet::detail::to_site(math::floor(Wide(shifted + math::convert<Wide>(reach))));
        Row row;
        row.first = std::max(low, Index(0));
        const Real scale = 1 / Real(2 * math::convert<Real>(axis_.width));
        for (Index a = row.first; a <= std::min(high, axis_.products() - 1); ++a) {
            const Real t = scale * math::convert<Real>(Wide(shifted - math::from_integer<Wide>(a)));
            row.values.push_back(math::exp(Real(-t * t)));
        }
        return row;
    }

    void across(std::size_t p, const Real& root, std::vector<Real>& inner) const {
        const Real limit = math::from_integer<Real>(size_.exponent);
        const auto term = [&](std::size_t q) -> Real {
            const Real d = x_.difference(p, q);
            return Real(d * root) * Real(d * root);
        };
        const auto add = [&](std::size_t q, const Real& square) {
            const Real fall = math::exp(Real(-square));
            const Row& row = rows_[q];
            if (row.values.empty()) // `first` can then lie behind the last product
                return;
            Real* target = &inner[place(row.first)];
            for (std::size_t a = 0; a < row.values.size(); ++a)
                target[a] += fall * row.values[a];
        };
        for (std::size_t q = p; q < rows_.size(); ++q) {
            const Real square = term(q);
            if (square > limit)
                break;
            add(q, square);
        }
        for (std::size_t q = p; q > 0; --q) {
            const Real square = term(q - 1);
            if (square > limit)
                break;
            add(q - 1, square);
        }
    }

    // The position is formed in Wide. Its distance from the next Gaussian is rounded once, and
    // products of both exponentials below the cutoff are left out.
    void around(std::size_t p, const Wide& root, std::vector<Real>& inner) const {
        const Wide double_stride = math::from_integer<Wide>(2 * axis_.stride);
        const Real scale = 1 / Real(2 * math::convert<Real>(axis_.width));
        const Real limit = math::from_integer<Real>(size_.exponent);
        const Index n = axis_.products();
        for (const auto& [v, w] : scaled_) {
            const Real distance = math::convert<Real>(v);
            const Real left = limit - distance * distance;
            if (left <= 0)
                continue;
            const auto node = inner_node(axis_, nodes_.x[p], v, root);
            const Real weight = math::convert<Real>(Wide(w * node.density / root));
            const Wide y = node.u * double_stride - math::from_integer<Wide>(axis_.first_product());
            const Wide below = math::floor(y);
            const Index low = gausslet::detail::to_site(below);
            const Real rest = math::convert<Real>(Wide(y - below));
            const auto square = [&](Index a) -> Real {
                const Real t = scale * Real(rest + math::from_integer<Real>(low - a));
                return t * t;
            };
            for (Index a = std::min(low, n - 1); a >= 0 && square(a) < left; --a)
                inner[place(a)] += weight * math::exp(Real(-square(a)));
            for (Index a = std::max(low + 1, Index(0)); a < n && square(a) < left; ++a)
                inner[place(a)] += weight * math::exp(Real(-square(a)));
        }
    }

    const PrimitiveAxis<Real, Wide>& axis_;
    RuleSize size_;
    MapNodes<Wide> nodes_;
    Split<Real> x_;
    std::vector<Row> rows_;
    std::vector<std::array<Wide, 2>> scaled_;
    Index overlaps_ = 0;
};

// The amplitudes F of GPB-EQ-110 for one orbital, formed in Wide and rounded once. If `even`,
// the orbital is even in x and y, and only m_y >= 0 is stored. Those of the functions on each
// axis are given, with the cut of the orbital.
template <RealScalar Real> struct Orbital {
    Index x, y, z; // stored numbers of m
    std::vector<Real> values;
    const Real* row(Index j, Index k) const { return &values[place(x * (j + y * k))]; }
};

template <RealScalar Real, RealScalar Wide>
using Axes = std::array<const PrimitiveAxis<Real, Wide>*, 3>;

template <RealScalar Real, RealScalar Wide>
Orbital<Real> expand(const std::array<linalg::Matrix<Wide>, 3>& amplitudes,
                     linalg::ConstVectorView<Real> c, bool even) {
    using linalg::Transpose;
    const auto& [a, b, d] = amplitudes;
    const Index nx = a.columns(), ny = b.columns(), nz = d.columns();
    const Index skip_x = even ? a.rows() / 2 : 0, skip_y = even ? b.rows() / 2 : 0;
    const Index mx = a.rows() - skip_x, my = b.rows() - skip_y, mz = d.rows();
    Orbital<Real> result{a.rows(), my, mz, {}};
    result.values.resize(place(a.rows() * my * mz));
    linalg::Matrix<Wide> slice(nx, ny), first(mx, ny), second(mx * my, nz);
    for (Index k = 0; k < nz; ++k) {
        for (Index j = 0; j < ny; ++j)
            for (Index i = 0; i < nx; ++i)
                slice(i, j) = math::convert<Wide>(c(i + nx * (j + ny * k)));
        linalg::multiply(Transpose::none, Transpose::none, Wide(1), a.block(skip_x, 0, mx, nx),
                         std::as_const(slice).view(), Wide(0), first.view());
        linalg::multiply(Transpose::none, Transpose::transpose, Wide(1),
                         std::as_const(first).view(), b.block(skip_y, 0, my, ny), Wide(0),
                         Output<Wide>(&second(0, k), mx, my, mx));
    }
    std::vector<Wide> sum(place(mx * my));
    for (Index m = 0; m < mz; ++m) {
        std::fill(sum.begin(), sum.end(), Wide(0));
        for (Index k = 0; k < nz; ++k) {
            const Wide t = d(m, k);
            if (t == 0)
                continue;
            const Wide* column = &second(0, k);
            for (std::size_t i = 0; i < sum.size(); ++i)
                sum[i] += t * column[i];
        }
        for (Index j = 0; j < my; ++j) {
            Real* row = &result.values[place(result.x * (j + my * m))];
            for (Index i = 0; i < mx; ++i) {
                row[skip_x + i] = math::convert<Real>(sum[place(i + mx * j)]);
                if (even)
                    row[skip_x - i] = row[skip_x + i];
            }
        }
    }
    return result;
}

// Square of the norm of F.
template <RealScalar Wide, RealScalar Real> Wide square(const Orbital<Real>& f, bool even) {
    Wide sum(0);
    for (Index k = 0; k < f.z; ++k)
        for (Index j = 0; j < f.y; ++j) {
            Wide part(0);
            const Real* row = f.row(j, k);
            for (Index i = 0; i < f.x; ++i)
                part += math::convert<Wide>(row[i]) * math::convert<Wide>(row[i]);
            sum += even && j > 0 ? Wide(2 * part) : part;
        }
    return sum;
}

// The coefficients D of GPB-EQ-110. If `even`, only a_x >= 0 and a_y >= 0 are stored.
template <RealScalar Real> struct PairDensity {
    Index x, y, z;
    bool even;
    std::vector<Real> values;
    // How often a stored element occurs.
    Index copies(Index i, Index j) const { return !even ? 1 : (i > 0 ? 2 : 1) * (j > 0 ? 2 : 1); }
};

template <RealScalar Real, RealScalar Wide>
PairDensity<Real> empty_density(const Axes<Real, Wide>& axes, bool even) {
    const Index nx = axes[0]->products(), ny = axes[1]->products(), nz = axes[2]->products();
    PairDensity<Real> d{even ? nx / 2 + 1 : nx, even ? ny / 2 + 1 : ny, nz, even, {}};
    d.values.assign(place(d.x * d.y * d.z), Real(0));
    return d;
}

// Factors exp(-d^2/(4 rho^2)) of the kept pairs, d = |m - m'|^2 <= square, and the sum of the
// left out ones over all integer triples for Lambda' of GPB-EQ-113.
template <RealScalar Real, RealScalar Wide> struct PairFalls {
    Index square;
    std::vector<Real> kept;
    Wide omitted{0};

    PairFalls(const Wide& width, Index largest) : square(largest) {
        const Wide rate = 1 / Wide(4 * width * width);
        const auto fall = [&](Index d) -> Wide {
            return math::exp(Wide(-rate * math::from_integer<Wide>(d)));
        };
        for (Index d = 0; d <= square; ++d)
            kept.push_back(math::convert<Real>(fall(d)));
        // By the number of triples of each d; the rest of the series is bounded below.
        Index end = 1;
        while (end * end < 4 * (square + 1) ||
               fall(end * end) > scalar_traits<Wide>::epsilon() * fall(square + 1))
            ++end;
        std::vector<Index> two(place(2 * end * end + 1)), three(place(3 * end * end + 1));
        for (Index i = -end; i <= end; ++i)
            for (Index j = -end; j <= end; ++j)
                ++two[place(i * i + j * j)];
        for (Index i = -end; i <= end; ++i)
            for (std::size_t d = 0; d < two.size(); ++d)
                three[place(i * i) + d] += two[d];
        for (std::size_t d = place(square + 1); d < three.size(); ++d)
            omitted += math::from_integer<Wide>(three[d]) * fall(static_cast<Index>(d));
        // Three axes with one component beyond `end`, each series below twice its first term.
        const Wide line = 2 + 4 * width; // above the sum over one axis
        omitted += 12 * fall((end + 1) * (end + 1)) * line * line;
    }
};

// D += the product of two orbitals; `sizes` takes the absolute amplitudes.
template <bool sizes, RealScalar Real>
void add_product(const Orbital<Real>& f, const Orbital<Real>& g, const std::vector<Real>& falls,
                 PairDensity<Real>& density) {
    const bool same = &f == &g;
    const Index square = gausslet::detail::size(falls.size()) - 1, px = f.x, pz = f.z;
    const Index half_y = f.y - 1; // center of the complete range if even
    const Index py = density.even ? 2 * f.y - 1 : f.y;
    const Index ox = density.even ? px - 1 : 0, oy = density.even ? py - 1 : 0;
    const auto size = [](const Real& x) -> Real {
        if constexpr (sizes)
            return math::abs(x);
        else
            return x;
    };
    const auto row = [&](const Orbital<Real>& h, Index j, Index k) -> const Real* {
        return h.row(density.even ? magnitude(j - half_y) : j, k);
    };
    std::array<std::vector<Real>, 2> sums;
    for (auto& s : sums)
        s.resize(place(px));
    for (Index c = 0; c < density.z; ++c)
        for (Index b = 0; b < density.y; ++b) {
            for (auto& s : sums)
                std::fill(s.begin(), s.end(), Real(0));
            // Differences d = m - m' of one half space; the other half is the same with the
            // two orbitals exchanged.
            for (Index dz = c % 2; dz * dz <= square; dz += 2) {
                const Index mz = (c + dz) / 2, nz = (c - dz) / 2;
                if (mz >= pz || nz < 0)
                    break;
                const Index left = square - dz * dz, ay = b + oy;
                Index dy = ay % 2;
                if (dz > 0)
                    while ((dy - 2) * (dy - 2) <= left)
                        dy -= 2;
                for (; dy * dy <= left; dy += 2) {
                    const Index my = (ay + dy) / 2, ny = (ay - dy) / 2;
                    if (my >= py || ny >= py || my < 0 || ny < 0)
                        continue;
                    const Real *f1 = row(f, my, mz), *g1 = row(g, ny, nz), *f2 = row(f, ny, nz),
                               *g2 = row(g, my, mz);
                    Index most = 0;
                    while ((most + 1) * (most + 1) <= left - dy * dy)
                        ++most;
                    for (Index dx = dz > 0 || dy > 0 ? -most : Index(0); dx <= most; ++dx) {
                        // a = 2 k + s, d = 2 e + s, m = k + e + s, m' = k - e.
                        const Index s = magnitude(dx) % 2, e = (dx - s) / 2;
                        const Index low = std::max({(ox - s + 1) / 2, e, -e - s});
                        const Index high = std::min(px - 1 + e, px - 1 - e - s);
                        if (low > high)
                            continue;
                        const Real fall = falls[place(dx * dx + dy * dy + dz * dz)];
                        // Every pointer starts at the first element that is used and stays in its
                        // row; `e` alone can be larger than the place of the element.
                        const Index length = high - low + 1, up = low + e + s, down = low - e;
                        require(length > 0 && low >= 0 && up >= 0 && down >= 0 &&
                                    std::max({low, up, down}) + length <= px,
                                ErrorKind::internal_error, "Products outside their rows");
                        Real* out = sums[place(s)].data() + low;
                        const Real *p = f1 + up, *q = g1 + down, *r = f2 + down, *t = g2 + up;
                        if (dx == 0 && dy == 0 && dz == 0) {
                            for (Index k = 0; k < length; ++k)
                                out[k] += fall * Real(size(p[k]) * size(q[k]));
                        } else if (same) {
                            const Real twice = 2 * fall;
                            for (Index k = 0; k < length; ++k)
                                out[k] += twice * Real(size(p[k]) * size(q[k]));
                        } else {
                            for (Index k = 0; k < length; ++k)
                                out[k] += fall * Real(Real(size(p[k]) * size(q[k])) +
                                                      Real(size(r[k]) * size(t[k])));
                        }
                    }
                }
            }
            Real* target = &density.values[place(density.x * (b + density.y * c))];
            for (Index i = 0; i < density.x; ++i)
                target[i] += sums[place((i + ox) % 2)][place((i + ox) / 2)];
        }
}

// Roundings on one path through D for one pair of orbitals and the sum over `orbitals`.
inline Index density_roundings(Index square, Index orbitals) {
    Index r = 0, count = 0;
    while (r * r <= square)
        ++r;
    for (Index i = -r; i <= r; ++i)
        for (Index j = -r; j <= r; ++j)
            for (Index k = -r; k <= r; ++k)
                count += i * i + j * j + k * k <= square ? 1 : 0;
    return count / 2 + 4 + orbitals; // half of them by the parity: at most, not on average
}

// Integral of the density.
template <RealScalar Wide, RealScalar Real>
Wide charge(const PairDensity<Real>& d, const Wide& volume) {
    Wide sum(0);
    for (Index k = 0; k < d.z; ++k)
        for (Index j = 0; j < d.y; ++j)
            for (Index i = 0; i < d.x; ++i)
                sum += math::from_integer<Wide>(d.copies(i, j)) *
                       math::convert<Wide>(d.values[place(i + d.x * (j + d.y * k))]);
    return sum * volume;
}

// The factor of an even density: a >= 0 on both sides.
template <RealScalar Real> linalg::Matrix<Real> folded(const linalg::Matrix<Real>& p) {
    const Index half = p.rows() / 2;
    linalg::Matrix<Real> q(half + 1, half + 1);
    for (Index j = 0; j <= half; ++j)
        for (Index i = 0; i <= half; ++i)
            q(i, j) =
                j == 0 ? p(half + i, half) : Real(p(half + i, half + j) + p(half + i, half - j));
    return q;
}

// Slices of one block of the contraction. Every block reads up to the complete density once,
// so many small blocks are limited by the memory when several processes run.
inline Index block_slices(Index slices) { return std::max(Index(8), slices / 12); }

// Rows of a factor in groups, each with the range of columns that are not zero, the diagonal
// at least. Beyond the cutoffs of a sharp Gaussian most elements vanish and need no
// multiplication.
struct Bands {
    struct Group {
        Window rows, columns;
    };
    std::vector<Group> groups;

    template <RealScalar Real> explicit Bands(const linalg::Matrix<Real>& p) {
        const Index n = p.rows(), step = 24;
        for (Index begin = 0; begin < n; begin += step) {
            const Window rows{begin, std::min(n, begin + step)};
            Index first = 0, last = n;
            const auto empty = [&](Index column) -> bool { // the matrix is symmetric
                for (Index i = rows.first; i < rows.last; ++i)
                    if (p(i, column) != 0)
                        return false;
                return true;
            };
            while (first < rows.first && empty(first))
                ++first;
            while (last > rows.last && empty(last - 1))
                --last;
            groups.push_back({rows, {first, last}});
        }
        Index elements = 0;
        for (const Group& g : groups)
            elements += (g.rows.last - g.rows.first) * (g.columns.last - g.columns.first);
        if (3 * elements > 2 * n * n)
            groups = {{{0, n}, {0, n}}};
    }
};

// D.(P^x x P^y x P^z) D' for one term, GPB-EQ-010. Of one density, that is the same object on
// both sides, only pairs of slices z >= z' in blocks are formed, because the matrices are
// symmetric. Zeros of P^z, which the cutoffs leave, are skipped.
template <RealScalar Real, RealScalar Wide>
Wide contract(const PairDensity<Real>& left, const PairDensity<Real>& d,
              const linalg::Matrix<Real>& px, const linalg::Matrix<Real>& py,
              const linalg::Matrix<Real>& pz) {
    using linalg::Transpose;
    require(px.rows() == d.x && py.rows() == d.y && pz.rows() == d.z &&
                left.values.size() == d.values.size() && left.x == d.x && left.y == d.y,
            ErrorKind::internal_error, "Factors do not belong to the density");
    const bool same = &left == &d;
    const Index slice = d.x * d.y;
    const Bands along_x(px), along_y(py);
    const Index block = block_slices(d.z);
    linalg::Matrix<Real> u(slice, block), v(slice, block), g(d.z, block);
    Wide total(0);
    for (Index begin = 0; begin < d.z; begin += block) {
        const Index size = std::min(block, d.z - begin);
        Index first = begin, last = begin + size;
        for (Index k = begin; k < begin + size; ++k) {
            for (Index i = d.z; i > last; --i)
                if (pz(i - 1, k) != 0)
                    last = i;
            for (Index i = 0; !same && i < first; ++i)
                if (pz(i, k) != 0)
                    first = i;
        }
        const Real* values = &d.values[place(slice * begin)];
        for (const auto& [rows, columns] : along_x.groups)
            linalg::multiply(
                Transpose::none, Transpose::none, Real(1),
                px.block(rows.first, columns.first, rows.last - rows.first,
                         columns.last - columns.first),
                Input<Real>(values + columns.first, columns.last - columns.first, d.y * size, d.x),
                Real(0),
                Output<Real>(u.data() + rows.first, rows.last - rows.first, d.y * size, d.x));
        for (Index k = 0; k < size; ++k) {
            for (const auto& [rows, columns] : along_y.groups)
                linalg::multiply(
                    Transpose::none, Transpose::transpose, Real(1),
                    Input<Real>(&u(d.x * columns.first, k), d.x, columns.last - columns.first, d.x),
                    py.block(rows.first, columns.first, rows.last - rows.first,
                             columns.last - columns.first),
                    Real(0),
                    Output<Real>(&v(d.x * rows.first, k), d.x, rows.last - rows.first, d.x));
            if (d.even)
                for (Index j = 0; j < d.y; ++j)
                    for (Index i = 0; i < d.x; ++i)
                        v(i + d.x * j, k) *= math::from_integer<Real>(d.copies(i, j));
        }
        linalg::multiply(
            Transpose::transpose, Transpose::none, Real(1),
            Input<Real>(&left.values[place(slice * first)], slice, last - first, slice),
            std::as_const(v).block(0, 0, slice, size), Real(0), g.block(0, 0, last - first, size));
        for (Index k = 0; k < size; ++k) {
            Wide inside(0), beyond(0);
            for (Index i = first; i < last; ++i) {
                Wide& sum = i < begin + size ? inside : beyond;
                sum += math::convert<Wide>(g(i - first, k)) * math::convert<Wide>(pz(i, begin + k));
            }
            total += same ? Wide(inside + 2 * beyond) : Wide(inside + beyond);
        }
    }
    return total;
}

// Roundings on one path through `contract`, without those of the factors.
template <RealScalar Real> Index contraction_roundings(const PairDensity<Real>& d) {
    return d.x + d.y + d.x * d.y + 6;
}

// The same integrals without products of Gaussians -------------------------------------------

// Nodes of one axis at the middles of equal steps in u, from `margin` sites before the first
// site to as many behind the last one, for an even orbital u > 0 only, with twice the weight.
// The functions are summed from the stored amplitudes, with the roots of the weights, so that
// a product of two orbitals is a density times its volume.
template <RealScalar Real, RealScalar Wide> struct Samples {
    const PrimitiveAxis<Real, Wide>& axis;
    Index steps, begin;
    bool even;
    std::vector<Wide> x;
    std::vector<Real> inverse; // du/dx over the weight
    linalg::Matrix<Real> values;

    Samples(const PrimitiveAxis<Real, Wide>& primitives, Index number, Index margin, bool half)
        : axis(primitives), steps(number), begin(half ? 0 : number * (primitives.first - margin)),
          even(half) {
        const Index end = steps * (axis.first + axis.sites - 1 + margin);
        require(end > begin, ErrorKind::invalid_input, "No nodes for the samples");
        const Wide weight = Wide(even ? 2 : 1) / math::from_integer<Wide>(steps);
        const Wide stride = math::from_integer<Wide>(axis.stride), width = axis.width;
        const Wide height =
            math::sqrt(Wide(weight * stride / Wide(math::sqrt(math::pi<Wide>()) * width)));
        values = linalg::Matrix<Real>(end - begin, axis.sites);
        const Index near = 1 + gausslet::detail::to_site(math::ceil(Wide(12 * width)));
        for (Index p = begin; p < end; ++p) {
            const Wide u =
                math::from_integer<Wide>(2 * p + 1) / math::from_integer<Wide>(2 * steps);
            x.push_back(axis.map.position(u).unrounded);
            inverse.push_back(math::convert<Real>(Wide(axis.map.density(x.back()).value / weight)));
            const Index middle = gausslet::detail::to_site(math::floor(Wide(u * stride)));
            std::vector<Wide> falls;
            for (Index k = middle - near; k <= middle + near; ++k) {
                const Wide y = Wide(u * stride - math::from_integer<Wide>(k)) / width;
                falls.push_back(math::exp(Wide(-y * y / 2)));
            }
            for (Index j = 0; j < axis.sites; ++j) {
                const Index site = axis.stride * (axis.first + j);
                Wide sum(0);
                for (Index k = std::max(middle - near, site - axis.cut);
                     k <= std::min(middle + near, site + axis.cut); ++k)
                    sum += axis.tap(k - site) * falls[place(k - middle + near)];
                values(p - begin, j) = math::convert<Real>(Wide(height * sum));
            }
        }
    }

    Index size() const { return values.rows(); }
    // Row p gives the integral of a density with the Gaussian at node p. Where the Gaussian is
    // broad the nodes themselves are enough. Where it is narrow, steps of 1/4 in the scaled
    // distance v are used, with the density between the nodes from sin(pi t)/(pi t) times a
    // broad Gaussian. For even densities both signs of the second variable are joined.
    linalg::Matrix<Real> kernel(const Real& exponent) const {
        const Index n = size(), reach = 48, distances = 25;
        const Wide root = math::sqrt(math::convert<Wide>(exponent));
        const Real pi = math::pi<Real>();
        linalg::Matrix<Real> result(n, n);
        const auto add = [&](Index p, Index node, const Real& value) -> void {
            const Index q = (even && node < 0 ? -1 - node : node) - begin;
            if (q >= 0 && q < n)
                result(p, q) += even ? Real(value / 2) : value;
        };
        for (Index p = 0; p < n; ++p) {
            const Wide& outer = x[place(p)];
            if (axis.map.density(outer).value > Wide(root / 2)) { // spread above 1/sqrt(8)
                for (Index q = 0; q < n; ++q)
                    for (const Wide& other : {x[place(q)], Wide(-x[place(q)])}) {
                        const Real d = math::convert<Real>(Wide(root * Wide(outer - other)));
                        add(p, begin + q, math::exp(Real(-d * d)));
                        if (!even)
                            break;
                    }
                continue;
            }
            for (Index k = -distances; k <= distances; ++k) {
                const Wide v = math::from_integer<Wide>(k) / 4;
                const auto inner = inner_node(axis, outer, v, root);
                const Wide weight = math::exp(Wide(-v * v)) * inner.density *
                                    math::from_integer<Wide>(steps) / Wide(4 * root);
                const Wide y = inner.u * math::from_integer<Wide>(steps) - Wide(1) / 2;
                const Index near = gausslet::detail::to_site(math::floor(Wide(y + Wide(1) / 2)));
                const Real rest = math::convert<Real>(Wide(y - math::from_integer<Wide>(near)));
                const Real wave = math::sin(Real(pi * rest)) / pi,
                           size = math::convert<Real>(weight);
                for (Index q = -reach; q <= reach; ++q) {
                    const Real t = rest - math::from_integer<Real>(q);
                    const Real part =
                        t == 0 ? Real(1) : Real((q % 2 == 0 ? wave : Real(-wave)) / t);
                    add(p, near + q, size * part * math::exp(Real(-t * t / 60)));
                }
            }
        }
        return result;
    }
};

// A density at all nodes, and its integrals with single Gaussians. Neither GPB-EQ-110 nor the
// factors, folding or contraction above are used, only the amplitudes and the map.
template <RealScalar Real, RealScalar Wide> class SampledDensity {
    using Side = Samples<Real, Wide>;

  public:
    // The sum of the products of these pairs of orbitals.
    SampledDensity(const std::array<Side, 3>& sides, const linalg::Matrix<Real>& orbitals,
                   const std::vector<std::array<Index, 2>>& products)
        : sides_(sides), nx_(sides[0].size()), ny_(sides[1].size()), nz_(sides[2].size()),
          values_(nx_ * ny_, nz_) {
        const Index sx = sides[0].values.columns(), sy = sides[1].values.columns();
        const Index sz = sides[2].values.columns();
        const auto part = [&](Index orbital) -> linalg::Matrix<Real> { // nodes on x and y
            linalg::Matrix<Real> first(nx_, sy * sz), second(nx_ * ny_, sz);
            linalg::multiply(none, none, Real(1), sides_[0].values.view(),
                             Input<Real>(&orbitals(0, orbital), sx, sy * sz, sx), Real(0),
                             first.view());
            for (Index k = 0; k < sz; ++k)
                linalg::multiply(
                    none, turned, Real(1), std::as_const(first).block(0, sy * k, nx_, sy),
                    sides_[1].values.view(), Real(0), Output<Real>(&second(0, k), nx_, ny_, nx_));
            return second;
        };
        for (const auto& [a, b] : products) {
            const linalg::Matrix<Real> left = part(a);
            const linalg::Matrix<Real> other = a == b ? linalg::Matrix<Real>(0, 0) : part(b);
            const linalg::Matrix<Real>& right = a == b ? left : other;
            linalg::Matrix<Real> f(nx_ * ny_, block), g(nx_ * ny_, block);
            for (Index begin = 0; begin < nz_; begin += block) {
                const Index size = std::min(block, nz_ - begin);
                for (auto [from, to] : {std::pair(&left, &f), std::pair(&right, &g)})
                    linalg::multiply(none, turned, Real(1), from->view(),
                                     sides_[2].values.block(begin, 0, size, sz), Real(0),
                                     to->block(0, 0, nx_ * ny_, size));
                for (Index k = 0; k < size; ++k)
                    for (Index i = 0; i < nx_ * ny_; ++i)
                        values_(i, begin + k) += f(i, k) * g(i, k);
            }
        }
    }

    // Integrals of the density, of its magnitude and of its square.
    std::array<Wide, 3> moments() const {
        std::array<Wide, 3> result{Wide(0), Wide(0), Wide(0)};
        for (Index k = 0; k < nz_; ++k)
            for (Index j = 0; j < ny_; ++j) {
                const Real outer = sides_[1].inverse[place(j)] * sides_[2].inverse[place(k)];
                for (Index i = 0; i < nx_; ++i) {
                    const Real& value = values_(i + nx_ * j, k);
                    result[0] += math::convert<Wide>(value);
                    result[1] += math::convert<Wide>(Real(math::abs(value)));
                    result[2] += math::convert<Wide>(
                        Real(Real(value * value) * Real(outer * sides_[0].inverse[place(i)])));
                }
            }
        return result;
    }

    // The double integral with exp(-exponent |r - r'|^2).
    Wide form(const Real& exponent) const {
        const bool same = &sides_[1].axis == &sides_[0].axis;
        const linalg::Matrix<Real> x = sides_[0].kernel(exponent), z = sides_[2].kernel(exponent);
        const linalg::Matrix<Real> other =
            same ? linalg::Matrix<Real>(0, 0) : sides_[1].kernel(exponent);
        const linalg::Matrix<Real>& y = same ? x : other;
        linalg::Matrix<Real> u(nx_ * ny_, block), v(nx_ * ny_, block), g(nz_, block);
        Wide total(0);
        for (Index begin = 0; begin < nz_; begin += block) {
            const Index size = std::min(block, nz_ - begin);
            linalg::multiply(none, none, Real(1), x.view(),
                             Input<Real>(&values_(0, begin), nx_, ny_ * size, nx_), Real(0),
                             Output<Real>(u.data(), nx_, ny_ * size, nx_));
            for (Index k = 0; k < size; ++k)
                linalg::multiply(none, turned, Real(1), Input<Real>(&u(0, k), nx_, ny_, nx_),
                                 y.view(), Real(0), Output<Real>(&v(0, k), nx_, ny_, nx_));
            linalg::multiply(turned, none, Real(1), values_.view(),
                             std::as_const(v).block(0, 0, nx_ * ny_, size), Real(0),
                             g.block(0, 0, nz_, size));
            for (Index k = 0; k < size; ++k)
                for (Index i = 0; i < nz_; ++i)
                    total += math::convert<Wide>(g(i, k)) * math::convert<Wide>(z(i, begin + k));
        }
        return total;
    }

  private:
    static constexpr auto none = linalg::Transpose::none, turned = linalg::Transpose::transpose;
    static constexpr Index block = 32;
    const std::array<Side, 3>& sides_;
    Index nx_, ny_, nz_;
    linalg::Matrix<Real> values_;
};

// Cuts of the amplitudes, GPB-EQ-113 --------------------------------------------------------

// The matrices S, S of the kept, and E of the omitted amplitudes on one axis.
template <RealScalar Wide> struct CutOverlaps {
    linalg::Matrix<Wide> whole, kept, omitted;
};

template <RealScalar Real, RealScalar Wide>
CutOverlaps<Wide> cut_overlaps(const PrimitiveAxis<Real, Wide>& axis, Index cut) {
    const Index n = axis.sites, half = gausslet::detail::size(axis.taps.size()) - 1;
    const Wide rate = 1 / Wide(4 * axis.width * axis.width);
    std::vector<Wide> falls;
    do {
        const Index d = gausslet::detail::size(falls.size());
        falls.push_back(math::exp(Wide(-rate * math::from_integer<Wide>(d * d))));
    } while (falls.back() > scalar_traits<Wide>::epsilon() * scalar_traits<Wide>::epsilon());
    const Index reach = gausslet::detail::size(falls.size()) - 1;
    CutOverlaps<Wide> result{linalg::Matrix<Wide>(n, n), linalg::Matrix<Wide>(n, n),
                             linalg::Matrix<Wide>(n, n)};
    for (Index shift = 0; shift < n; ++shift) {
        Wide whole(0), kept(0), omitted(0);
        for (Index m = -half; m <= half; ++m) {
            const Index center = m - axis.stride * shift;
            for (Index k = std::max(-half, center - reach); k <= std::min(half, center + reach);
                 ++k) {
                const Wide term = axis.tap(m) * axis.tap(k) * falls[place(magnitude(center - k))];
                whole += term;
                const bool in = magnitude(m) <= cut, other = magnitude(k) <= cut;
                if (in && other)
                    kept += term;
                if (!in && !other)
                    omitted += term;
            }
        }
        for (Index i = 0; i + shift < n; ++i) {
            result.whole(i, i + shift) = result.whole(i + shift, i) = whole;
            result.kept(i, i + shift) = result.kept(i + shift, i) = kept;
            result.omitted(i, i + shift) = result.omitted(i + shift, i) = omitted;
        }
    }
    return result;
}

// c.(A x B x C) c in Wide.
template <RealScalar Wide>
Wide form(const std::array<const linalg::Matrix<Wide>*, 3>& factors, const std::vector<Wide>& c) {
    using linalg::Transpose;
    const Index nx = factors[0]->rows(), ny = factors[1]->rows(), nz = factors[2]->rows();
    std::vector<Wide> u(c.size()), v(c.size());
    linalg::multiply(Transpose::none, Transpose::none, Wide(1), factors[0]->view(),
                     Input<Wide>(c.data(), nx, ny * nz, nx), Wide(0),
                     Output<Wide>(u.data(), nx, ny * nz, nx));
    for (Index k = 0; k < nz; ++k)
        linalg::multiply(Transpose::none, Transpose::transpose, Wide(1),
                         Input<Wide>(&u[place(nx * ny * k)], nx, ny, nx), factors[1]->view(),
                         Wide(0), Output<Wide>(&v[place(nx * ny * k)], nx, ny, nx));
    linalg::multiply(Transpose::none, Transpose::transpose, Wide(1),
                     Input<Wide>(v.data(), nx * ny, nz, nx * ny), factors[2]->view(), Wide(0),
                     Output<Wide>(u.data(), nx * ny, nz, nx * ny));
    Wide sum(0);
    for (std::size_t i = 0; i < c.size(); ++i)
        sum += c[i] * u[i];
    return sum;
}

// t_a of GPB-EQ-113.
template <RealScalar Wide>
Wide cut_norm(const std::array<CutOverlaps<Wide>, 3>& s, const std::vector<Wide>& c) {
    const auto root = [](const Wide& x) -> Wide { return math::sqrt(math::max(x, Wide(0))); };
    return root(form<Wide>({&s[0].omitted, &s[1].whole, &s[2].whole}, c)) +
           root(form<Wide>({&s[0].kept, &s[1].omitted, &s[2].whole}, c)) +
           root(form<Wide>({&s[0].kept, &s[1].kept, &s[2].omitted}, c));
}

} // namespace mahoqc::gausslet_product::complete
