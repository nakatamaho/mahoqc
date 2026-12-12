#pragma once
#include "math.hpp"

namespace mahoqc::symmetry::detail {
// Sites and length guards in units of the cloud radius. No condition number
// enters the distance rejection; even an inaccurate solve gives a usable
// bound when the actual reconstruction remainder is included.
template <RealScalar Real> struct Search {
    const std::vector<Site<Real>>& y;
    const system::Molecule<Real>& mol;
    const Index n, rank;
    const Real t, b;
    Matrix<Real> distances;
    Indices tuple;
    std::vector<Site<Real>> weights;
    std::vector<Real> bounds;
    std::set<Indices> survivors;
    std::map<Indices, Real> witnesses;
    Real condition = 0;
    Search(const std::vector<Site<Real>>& sites, const system::Molecule<Real>& m,
           const PointGroup<Real>& g)
        : y(sites), mol(m), n(std::ssize(y)), rank(g.rank), t(g.distance / g.radius),
          b(g.arithmetic / g.radius), distances(n, n), weights(slot(n)), bounds(slot(n)) {
        for (Index i = 0; i < n; ++i)
            for (Index j = 0; j < i; ++j)
                distances(i, j) = distances(j, i) = norm(sub(y[slot(i)], y[slot(j)]));
    }
    Matrix<Real> columns(const Indices& p) const {
        Matrix<Real> a(3, rank);
        for (Index j = 0; j < rank; ++j)
            for (Index i = 0; i < 3; ++i)
                a(i, j) = y[slot(p[slot(j)])][slot(i)];
        return a;
    }
    void choose(Indices& p, Real& best) {
        if (std::ssize(p) == rank) {
            const auto d = svd(columns(p));
            if (d.values(rank - 1) > best) {
                best = d.values(rank - 1);
                tuple = p;
            }
            return;
        }
        for (Index i = p.empty() ? 0 : p.back() + 1; i < n; ++i) {
            p.push_back(i);
            choose(p, best);
            p.pop_back();
        }
    }
    Site<Real> predict(Index i, const Indices& p) const {
        Site<Real> x{};
        for (Index j = 0; j < rank; ++j)
            x = add(x, scale(y[slot(p[slot(tuple[slot(j)])])], weights[slot(i)][slot(j)]));
        return x;
    }
    void prepare() {
        Indices p;
        Real best = 0;
        choose(p, best);
        require(best > 0, "No spanning tuple");
        const auto d = svd(columns(tuple));
        condition = d.values(0) / best;
        p = sequence(n);
        for (Index i = 0; i < n; ++i) {
            if (best <= Real(4) * gate<Real>(3) * d.values(0)) {
                bounds[slot(i)] = -1;
                continue;
            }
            Real size = 1;
            for (Index j = 0; j < rank; ++j) {
                for (Index h = 0; h < rank; ++h)
                    weights[slot(i)][slot(j)] +=
                        d.right_transpose(h, j) * dot(column(d.left, h), y[slot(i)]) / d.values(h);
                size += math::abs(weights[slot(i)][slot(j)]);
            }
            bounds[slot(i)] =
                (Real(2) * t + Real(2) * b) * size + norm(sub(y[slot(i)], predict(i, p)));
        }
    }
    Real mismatch(const Frame<Real>& q, const Indices& p, Real& rms) const {
        Real maximum = 0;
        rms = 0;
        for (Index i = 0; i < n; ++i) {
            const Real r = norm(sub(transform(q, y[slot(i)]), y[slot(p[slot(i)])]));
            maximum = math::max(maximum, r);
            rms += r * r;
        }
        rms = math::sqrt(Real(rms / from_integer<Real>(n)));
        return maximum;
    }
    // Z-Y-X boxes, with a fixed x reflection for the other component of O(3).
    bool feasible(const Indices& p, Real& worst) const {
        struct Box {
            Site<Real> angle, width;
            int sign;
        };
        const Real pi = math::pi<Real>();
        std::vector<Box> stack;
        for (int s : {1, -1})
            stack.push_back({{}, {pi, pi / Real(2), pi}, s});
        bool unresolved = false;
        Index remaining = 100000;
        while (!stack.empty() && remaining-- > 0) {
            Box box = stack.back();
            stack.pop_back();
            Frame<Real> q = identity<Real>();
            q[0][0] = Real(box.sign);
            Index widest = 0;
            Real radius = 0;
            for (Index i = 0; i < 3; ++i) {
                if (box.width[slot(i)] > box.width[slot(widest)])
                    widest = i;
                radius += box.width[slot(i)];
                const Index j = (i + 1) % 3, k = (i + 2) % 3;
                Frame<Real> r = identity<Real>();
                r[slot(j)][slot(j)] = r[slot(k)][slot(k)] = math::cos(box.angle[slot(i)]);
                r[slot(j)][slot(k)] = math::sin(box.angle[slot(i)]);
                r[slot(k)][slot(j)] = -r[slot(j)][slot(k)];
                q = product(r, q);
            }
            Real rms;
            const Real error = mismatch(q, p, rms);
            worst = math::min(worst, error);
            if (error < Real(2) * t - b)
                return true;
            if (error - radius > Real(2) * t + Real(2) * b)
                continue;
            if (radius <= b) {
                unresolved = true;
                continue;
            }
            box.width[slot(widest)] /= Real(2);
            box.angle[slot(widest)] -= box.width[slot(widest)];
            stack.push_back(box);
            box.angle[slot(widest)] += Real(2) * box.width[slot(widest)];
            stack.push_back(box);
        }
        require(!unresolved && stack.empty(),
                "Unresolved orthogonal site fit: Euler box limit or arithmetic resolution, map " +
                    label(p) + " best=" + format_decimal(worst) +
                    " gate=" + format_decimal(Real(2 * t - b)) + " radii");
        return false;
    }
    void test(const Indices& p) {
        // Identity is an exact zero-residual Procrustes minimizer even
        // when squaring the thin direction loses its sign in covariance.
        if (p == sequence(n)) {
            survivors.insert(p);
            witnesses[p] = 0;
            return;
        }
        Matrix<Real> c(3, 3);
        for (Index j = 0; j < 3; ++j)
            for (Index i = 0; i < 3; ++i)
                for (Index h = 0; h < n; ++h)
                    c(i, j) += y[slot(p[slot(h)])][slot(i)] * y[slot(h)][slot(j)];
        // A covariance SVD can lose the last sign. Either completion can
        // witness feasibility; neither computed residual excludes a map.
        const auto d = svd(c);
        Frame<Real> left{}, right{};
        for (Index j = 0; j < 3; ++j) {
            left[slot(j)] = column(d.left, j);
            right[slot(j)] = column(d.right_transpose, j);
        }
        Real rms;
        Real worst = mismatch(product(left, right), p, rms);
        left[2] = scale(left[2], -1);
        worst = math::min(worst, mismatch(product(left, right), p, rms));
        if (worst >= Real(2) * t - b) {
            // SYM-EQ-101: [W;QW] has rank <= 3. With W the midpoint
            // of Y and Q^T YM the stack error is the site error / sqrt(2).
            Matrix<Real> stack(6, n);
            for (Index j = 0; j < n; ++j)
                for (Index i = 0; i < 3; ++i) {
                    stack(i, j) = y[slot(j)][slot(i)];
                    stack(i + 3, j) = y[slot(p[slot(j)])][slot(i)];
                }
            const auto s = svd(stack);
            Real tail = 0;
            for (Index i = 3; i < s.values.size(); ++i)
                tail += s.values(i) * s.values(i);
            const Real margin = Real(4) * gate<Real>(std::max(Index(6), n)) * s.values(0);
            if (math::sqrt(tail) > margin + (Real(2) * t + b) *
                                                math::sqrt(Real(from_integer<Real>(n) / Real(2))) ||
                !feasible(p, worst))
                return;
        }
        survivors.insert(p);
        witnesses[p] = worst;
    }
    void extend(Indices& p, Indices& used, const Indices& order, Index depth) {
        if (depth == n) {
            test(p);
            return;
        }
        const Index i = order[slot(depth)];
        const bool bounded = depth >= rank && bounds[slot(i)] >= 0;
        const Site<Real> prediction = bounded ? predict(i, p) : Site<Real>{};
        for (Index j = 0; j < n; ++j) {
            if (used[slot(j)] ||
                mol.nuclei()[slot(i)].atomic_number != mol.nuclei()[slot(j)].atomic_number)
                continue;
            if (bounded && norm(sub(y[slot(j)], prediction)) > bounds[slot(i)])
                continue;
            bool possible = true;
            for (Index h = 0; h < depth; ++h) {
                const Index k = order[slot(h)];
                if (math::abs(Real(distances(i, k) - distances(j, p[slot(k)]))) >
                    Real(4) * t + Real(2) * b) {
                    possible = false;
                    break;
                }
            }
            if (!possible)
                continue;
            used[slot(j)] = 1;
            p[slot(i)] = j;
            extend(p, used, order, depth + 1);
            used[slot(j)] = 0;
        }
    }
    void run() {
        prepare();
        Indices order = tuple, p(slot(n)), used(slot(n));
        for (Index i = 0; i < n; ++i)
            if (std::find(tuple.begin(), tuple.end(), i) == tuple.end())
                order.push_back(i);
        extend(p, used, order, 0);
        require(survivors.contains(sequence(n)), "Missing identity site fit");
        for (const auto& a : survivors)
            for (const auto& c : survivors)
                if (!survivors.contains(compose(a, c))) {
                    compatible(false, "Nonclosed site matches " + label(a) + " residual=" +
                                          format_decimal(witnesses.at(a)) + " and " + label(c) +
                                          " residual=" + format_decimal(witnesses.at(c)) +
                                          "; missing " + label(compose(a, c)) +
                                          " gate=" + format_decimal(Real(2 * t - b)) + " radii");
                }
    }
};
} // namespace mahoqc::symmetry::detail
