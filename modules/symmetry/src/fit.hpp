#pragma once
#include "candidates.hpp"
#include "group.hpp"

namespace mahoqc::symmetry::detail {
template <RealScalar Real> struct Fit {
    const system::Molecule<Real>& mol;
    PointGroup<Real> g;
    const Index n;
    std::vector<Site<Real>> y;
    Real t = 0, b = 0;
    explicit Fit(const system::Molecule<Real>& m) : mol(m), n(std::ssize(m.nuclei())), y(slot(n)) {}
    // Requested fits have already checked separation on the returned sites.
    bool fixed_sites = false;
    void initialize(const Options<Real>& options) {
        if (options.distance && (!math::is_finite(*options.distance) || *options.distance <= 0))
            throw Error(ErrorKind::invalid_input, "Expected positive finite distance",
                        "numerics.thresholds.symmetry_distance");
        g.site_count = n;
        g.center = centroid(mol);
        g.axes = identity<Real>();
        g.name = "O(3)";
        g.continuous = n == 1;
        if (n == 1)
            return;
        Real input = 0;
        for (Index i = 0; i < n; ++i) {
            const auto& x = mol.nuclei()[slot(i)].position;
            y[slot(i)] = sub(x, g.center);
            g.radius = math::max(g.radius, norm(y[slot(i)]));
            input = math::max(input, norm(x));
        }
        const Real e = scalar_traits<Real>::epsilon(), root = math::sqrt(e);
        g.distance = options.distance.value_or(Real(16) * root * math::sqrt(root) * g.radius);
        g.arithmetic = Real(8) *
                       from_integer<Real>(1 + std::bit_width(static_cast<std::uint64_t>(n - 1))) *
                       e * math::max(input, g.radius);
        require(g.arithmetic > 0 && g.arithmetic < g.distance / Real(4) &&
                    math::is_finite(g.distance),
                "Insufficient resolution: arithmetic allowance must be below t/4: value=" +
                    format_decimal(g.arithmetic) +
                    " gate=" + format_decimal(Real(g.distance / Real(4))));
        t = g.distance / g.radius;
        b = g.arithmetic / g.radius;
        for (auto& x : y)
            for (Real& v : x)
                v /= g.radius;
        if (fixed_sites)
            return;
        for (Index i = 0; i < n; ++i)
            for (Index j = 0; j < i; ++j) {
                const Real distance = norm(sub(y[slot(i)], y[slot(j)]));
                if (distance <= Real(4) * t + b)
                    compatible(false, "Site separation atoms " + std::to_string(j) + " and " +
                                          std::to_string(i) + " value=" + format_decimal(distance) +
                                          " gate=" + format_decimal(Real(4 * t + b)) + " radii");
            }
    }
    void linear(const Site<Real>& axis) {
        g.continuous = true;
        const Axes<Real> axes{y};
        const auto z = axes.orient(axis);
        g.axes = axes.frame(z, axes.free_axis(z, true));
        Indices p = sequence(n);
        std::sort(p.begin(), p.end(),
                  [&](Index i, Index j) { return dot(y[slot(i)], z) < dot(y[slot(j)], z); });
        bool reverse = true;
        Index source = 0, target = 0;
        Real maximum = 0;
        for (Index i = 0; i < n; ++i) {
            const Index j = p[slot(i)], k = p[slot(n - 1 - i)];
            if (mol.nuclei()[slot(j)].atomic_number != mol.nuclei()[slot(k)].atomic_number)
                reverse = false;
            const Real miss = math::abs(Real(dot(y[slot(j)], z) + dot(y[slot(k)], z)));
            if (miss > maximum) {
                maximum = miss;
                source = j;
                target = k;
            }
        }
        // On a returned line the order uniquely determines the only
        // possible extension. Test it at the fixed-site gate, not at 2t.
        if (reverse && (fixed_sites || maximum <= Real(2) * t + b)) {
            compatible(fixed_sites || maximum < Real(2) * t - b,
                       "Unresolved axial reversal " + std::to_string(source) + " -> " +
                           std::to_string(target) + " value=" + format_decimal(maximum) +
                           " gate=" + format_decimal(Real(2 * t - b)) + " radii");
            g.reversal.resize(slot(n));
            for (Index i = 0; i < n; ++i)
                g.reversal[slot(p[slot(i)])] = p[slot(n - 1 - i)];
        }
        g.name = g.reversal.empty() ? "Cinfv" : "Dinfh";
    }
    // SYM-EQ-102. Average only the already closed, site-tested maps.
    void lift(const Matrix<Real>& rows, const std::set<Indices>& maps) {
        const Index r = g.rank;
        const Real a = gate<Real>(n);
        Matrix<Real> original(n, n), average(n, n);
        for (Index j = 0; j < n; ++j)
            for (Index i = 0; i < n; ++i)
                for (Index h = 0; h < r; ++h)
                    original(i, j) += rows(h, i) * rows(h, j);
        for (const auto& p : maps)
            for (Index j = 0; j < n; ++j)
                for (Index i = 0; i < n; ++i)
                    average(i, j) += original(p[slot(i)], p[slot(j)]);
        const Real count = from_integer<Real>(std::ssize(maps));
        for (Index j = 0; j < n; ++j)
            for (Index i = 0; i < n; ++i) {
                average(i, j) /= count;
                require(math::is_finite(average(i, j)) &&
                            (i >= j || average(i, j) == average(j, i)),
                        "Invalid projector triangles");
            }
        Matrix<Real> v = average.clone();
        Vector<Real> values(n);
        linalg::symmetric_eigen(v, values);
        g.projector_gap = values(n - r) - values(n - r - 1);
        require(g.projector_gap > Real(4) * a,
                "Unseparated invariant site space: map " + label(*maps.rbegin()) + " gap=" +
                    format_decimal(g.projector_gap) + " gate=" + format_decimal(Real(4 * a)));
        Matrix<Real> residual(n, n);
        linalg::multiply(linalg::Transpose::none, linalg::Transpose::none, Real(1), average, v,
                         Real(0), residual);
        Real error = 0;
        for (Index j = 0; j < n; ++j)
            for (Index i = 0; i < n; ++i) {
                const Real d = residual(i, j) - values(j) * v(i, j);
                error += d * d;
            }
        g.projector_defect = math::sqrt(error);
        require(g.projector_defect <= a,
                "Projector eigenpair residual: map " + label(*maps.rbegin()) +
                    " value=" + format_decimal(g.projector_defect) + " gate=" + format_decimal(a));
        Matrix<Real> fit(3, r);
        for (Index j = 0; j < r; ++j)
            for (Index h = 0; h < n; ++h)
                for (Index i = 0; i < 3; ++i)
                    fit(i, j) += y[slot(h)][slot(i)] * v(h, n - r + j);
        const Frame<Real> o = polar(fit, true, label(*maps.rbegin()));
        for (const auto& p : maps) {
            Frame<Real> l{};
            for (Index j = 0; j < r; ++j)
                for (Index i = 0; i < r; ++i)
                    for (Index h = 0; h < n; ++h)
                        l[slot(j)][slot(i)] += v(p[slot(h)], n - r + i) * v(h, n - r + j);
            for (int sign : {1, -1}) {
                if (r == 3 && sign < 0)
                    break;
                if (r == 2)
                    l[2][2] = Real(sign);
                g.operations.push_back({product(product(o, l), transpose(o)), p, sign});
            }
        }
        canonicalize(g, o[2]);
        Axes<Real>{y}.classify(g);
    }
    void solve() {
        if (n == 1)
            return;
        Matrix<Real> a(3, n);
        for (Index j = 0; j < n; ++j)
            for (Index i = 0; i < 3; ++i)
                a(i, j) = y[slot(j)][slot(i)];
        const auto d = svd(a, &g.svd_defect);
        const Real separation = Real(4) * gate<Real>(std::max(Index(3), n)) * d.values(0);
        for (Index r = 1; r <= 3; ++r) {
            const Real next = r < d.values.size() ? d.values(r) : Real(0);
            // A lower bound from the discarded singular values rules out
            // impossible ranks even in a degenerate, e.g. cubic, cloud.
            Real tail = 0;
            for (Index j = r; j < d.values.size(); ++j)
                tail += d.values(j) * d.values(j);
            if (math::sqrt(Real(tail / from_integer<Real>(n))) > t + b)
                continue;
            g.span_gap = d.values(r - 1) - next;
            require(g.span_gap > separation,
                    "Unresolved least-squares span: rank=" + std::to_string(r) + " map " +
                        label(sequence(n)) + " gap=" + format_decimal(g.span_gap) +
                        " gate=" + format_decimal(separation));
            Real miss = 0;
            Index site = 0;
            for (const auto& x : y) {
                Site<Real> w = x;
                for (Index j = 0; j < r; ++j) {
                    const auto u = column(d.left, j);
                    w = sub(w, scale(u, dot(x, u)));
                }
                const Real value = norm(w);
                if (value > miss) {
                    miss = value;
                    site = &x - y.data();
                }
            }
            if (miss > t + b)
                continue;
            compatible(miss < t - b, "Unresolved least-squares rank: site=" + std::to_string(site) +
                                         " miss=" + format_decimal(miss) +
                                         " gate=" + format_decimal(Real(t - b)) + " radii");
            g.rank = r;
            break;
        }
        require(g.rank > 0, "No resolved span");
        if (g.rank == 1) {
            linear(column(d.left, 0));
            return;
        }
        Search<Real> search(y, mol, g);
        search.run();
        g.tuple_condition = search.condition;
        lift(d.right_transpose, search.survivors);
    }
};
} // namespace mahoqc::symmetry::detail
