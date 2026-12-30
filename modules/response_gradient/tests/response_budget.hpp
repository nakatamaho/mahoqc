#ifndef MAHOQC_RESPONSE_GRADIENT_TESTS_RESPONSE_BUDGET_HPP
#define MAHOQC_RESPONSE_GRADIENT_TESTS_RESPONSE_BUDGET_HPP

// The scales of docs/verification/mp2-gradients.md, "Budgets of part B" and "Budgets of part B2",
// formed from the data of a run in the order of the propagation that is written there. All in
// binary64, errors in units of e: the budget of an element is e x + w delta-z. The fixtures have
// the same numbers for their models, which test_response.cpp and test_rohf_response.cpp compare
// with these. Step numbers are those of part B; for ROHF "B2" stands before those of part B2.

#include "dense.hpp"

#include "mahoqc/linalg/operations.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <optional>

namespace mahoqc::response_gradient::test {

// A plain matrix of binary64 with sums written out.
struct Table {
    Index rows = 0, columns = 0;
    std::vector<Binary64> values;
    Table() = default;
    Table(Index r, Index c) : rows(r), columns(c), values(static_cast<std::size_t>(r * c)) {}
    Real64& operator()(Index r, Index c) { return values[static_cast<std::size_t>(r + rows * c)]; }
    Real64 operator()(Index r, Index c) const {
        return values[static_cast<std::size_t>(r + rows * c)];
    }
    Table transposed() const {
        Table t(columns, rows);
        for (Index c = 0; c < columns; ++c)
            for (Index r = 0; r < rows; ++r)
                t(c, r) = (*this)(r, c);
        return t;
    }
};
template <RealScalar R> Table table(linalg::ConstMatrixView<R> m) {
    Table t(m.rows(), m.columns());
    for (Index c = 0; c < t.columns; ++c)
        for (Index r = 0; r < t.rows; ++r)
            t(r, c) = math::convert<Binary64>(m(r, c));
    return t;
}

// A computed quantity: its value and its error.
struct Carried {
    Table value, error;
    Carried transposed() const { return {value.transposed(), error.transposed()}; }
};

struct ScaleSet {
    std::vector<Binary64> core_multipliers; // alpha before beta, i outer, as the fixture lists them
    std::vector<Binary64> right_hand_side;
    Real64 matrix_norm = 0;
    // One entry for each set. For ROHF `asymmetry` has one, for the sum over the spins in the
    // common orbitals, and the errors of g, f^ and Theta + 2 f D' follow.
    std::vector<Table> relaxed, asymmetry;
    std::vector<Binary64> conditions;
    std::vector<Table> projected, spaces;
    Table energy_weighted, energy_weighted_correlation, truncation, truncation_correlation;
    Real64 correction = 0;
};

// What a run hands over, all converted. RHF gives two equal spins with half of its sums.
class Propagation {
  public:
    struct Spin {
        Table c, fock, correction, theta, rotation;
        std::vector<Binary64> levels;
        std::vector<Index> frozen, active;
        Index occupied = 0;
    };

    // `core` is h, `condition` that of the retained overlap; `e` of the type of the run.
    template <RealScalar R>
    Propagation(const ResponseOrbitals<R>& x, const CorrelationDensities<R>& y,
                const scf::ScfProblem<R>& problem, Real64 condition, Real64 e)
        : closed_(y.spin_summed), open_(x.method == scf::Method::rohf), k_(problem.overlap.rows()),
          n_(x.spins.front().coefficients.columns()), e_(e) {
        const Table t = table<R>(problem.kinetic), v = table<R>(problem.attraction);
        h_ = t;
        for (std::size_t i = 0; i < h_.values.size(); ++i)
            h_.values[i] += v.values[i];
        for (const R& value : problem.eri)
            eri_.push_back(math::convert<Binary64>(value));
        for (auto* m : {&direct_, &direct_size_, &exchange_, &exchange_size_})
            *m = linalg::Matrix<Binary64>(k_ * k_, k_ * k_);
        for (Index ka = 0; ka < k_; ++ka)
            for (Index la = 0; la < k_; ++la)
                for (Index nu = 0; nu < k_; ++nu)
                    for (Index mu = 0; mu < k_; ++mu) {
                        const Index row = mu + k_ * nu, column = la + k_ * ka;
                        direct_(row, column) = eri(mu, nu, la, ka);
                        exchange_(row, column) = eri(mu, la, nu, ka);
                        direct_size_(row, column) = math::abs(eri(mu, nu, la, ka));
                        exchange_size_(row, column) = math::abs(eri(mu, la, nu, ka));
                    }
        for (std::size_t at = 0; at < 2; ++at) {
            const std::size_t from = closed_ ? 0 : at;
            const ResponseSpin<R>& s = x.spins[from];
            Spin to;
            to.c = table<R>(s.coefficients);
            to.fock = table<R>(s.fock);
            to.correction = table<R>(y.sets[from].correction);
            to.theta = table<R>(y.sets[from].theta);
            if (closed_)
                for (Table* sum : {&to.correction, &to.theta})
                    for (Real64& value : sum->values)
                        value /= 2;
            for (Index p = 0; p < n_; ++p)
                to.levels.push_back(math::convert<Binary64>(s.energies(p)));
            to.frozen.assign(s.frozen.begin(), s.frozen.end());
            to.active.assign(s.active.begin(), s.active.end());
            to.occupied = s.occupied;
            if (open_)
                to.rotation = table<R>(s.rotation);
            for (Index i = 0; i < s.occupied; ++i)
                for (Index a = s.occupied; a < n_; ++a)
                    mixed_ = mixed_ || to.correction(a, i) != 0;
            spins_.push_back(std::move(to));
        }
        if (open_) {
            common_ = table<R>(x.common.coefficients);
            const Index c = x.common.closed, o = c + x.common.open;
            const auto kind = [&](Index p0, Index p1, Index r0, Index r1, bool alpha, bool beta) {
                for (Index p = p0; p < p1; ++p)
                    for (Index r = r0; r < r1; ++r)
                        pairs_.push_back({r, p, {alpha, beta}});
            };
            kind(0, c, o, n_, true, true);
            kind(c, o, o, n_, true, false);
            kind(0, c, c, o, false, true);
        }
        round_ = 64 * static_cast<Binary64>(k_);
        find_data(condition);
    }

    bool gap() const { return gamma_.has_value(); }
    // False if a divisor of a frozen-active multiplier is not usable in this type.
    bool usable() const { return usable_; }
    Index size() const {
        if (open_)
            return std::ssize(pairs_);
        Index all = 0;
        for (std::size_t s = 0; s < (closed_ ? 1U : 2U); ++s)
            all += spins_[s].occupied * (n_ - spins_[s].occupied);
        return all;
    }

    // Steps 1 to 10 with the solution z held fixed.
    ScaleSet scales(const std::vector<Binary64>& z) const {
        ScaleSet out;
        std::vector<Carried> d = fixed(&out.core_multipliers);
        out.right_hand_side = right_hand_side(d);
        if (open_) {
            const auto [g, f] = projection();
            for (const Real64 x : g.second)
                out.conditions.push_back(x);
            for (const Carried& m : f)
                out.projected.push_back(m.error);
            out.spaces = spaces(d);
        }
        const Index size_ = size();
        std::vector<Binary64> rows(static_cast<std::size_t>(size_));
        for (const std::vector<Binary64>& beta : unit_products())
            for (std::size_t r = 0; r < rows.size(); ++r)
                rows[r] += beta[r];
        for (const Real64 r : rows)
            out.matrix_norm = std::max(out.matrix_norm, r);
        fill(d, z, 0);
        finish(out, d, z, true);
        return out;
    }
    // The factors w of delta z in the same quantities.
    ScaleSet factors(const std::vector<Binary64>& z) const {
        ScaleSet out;
        std::vector<Carried> d = fixed(nullptr);
        for (Carried& m : d)
            m.error = Table(n_, n_);
        fill(d, z, closed_ ? Real64(1) / 2 : Real64(1));
        finish(out, d, z, false);
        out.asymmetry.clear();
        if (open_)
            return out;
        // Through 2 [f - epsilon, delta D] of RSP-EQ-111.
        for (std::size_t s = 0; s < (closed_ ? 1U : 2U); ++s) {
            const Spin& spin = spins_[s];
            Table w(n_, n_);
            const auto sum = [&](Index p) {
                Real64 all = 0;
                for (Index q = 0; q < n_; ++q)
                    if ((p < spin.occupied) != (q < spin.occupied))
                        all += math::abs(p < spin.occupied ? spin.fock(p, q) : spin.fock(q, p));
                return all;
            };
            for (Index q = 0; q < n_; ++q)
                for (Index p = 0; p < n_; ++p)
                    if ((p < spin.occupied) == (q < spin.occupied))
                        w(p, q) = 2 * (sum(p) + sum(q));
            out.asymmetry.push_back(std::move(w));
        }
        return out;
    }
    // 2 sum (|C|^T |F| |C|)_rp over the pairs and their spins: the size of the terms of which
    // 2 sum |g| is made.
    Real64 condition_terms() const {
        Real64 sum = 0;
        const auto fock = densities().second;
        for (std::size_t s = 0; s < 2; ++s) {
            const Table f = magnitude(magnitude(common_.transposed(), fock[s].value), common_);
            for (const Pair& pair : pairs_)
                sum += pair.spins[s] ? 2 * f(pair.r, pair.p) : 0;
        }
        return sum;
    }
    // Step 4 for any vector.
    std::vector<Binary64> product(const std::vector<Binary64>& v) const { return image(v, true); }
    // The same for every unit vector.
    const std::vector<std::vector<Binary64>>& unit_products() const {
        if (!units_) {
            std::vector<std::vector<Binary64>> units;
            for (Index c = 0; c < size(); ++c) {
                units.emplace_back(static_cast<std::size_t>(size()));
                units.back()[static_cast<std::size_t>(c)] = 1;
            }
            units_.emplace();
            if (open_)
                units_ = common_images(units, true);
            else
                for (const std::vector<Binary64>& unit : units)
                    units_->push_back(product(unit));
        }
        return *units_;
    }
    // The rounding of y - A z for exact data, largest element.
    Real64 residual(const std::vector<Binary64>& z) const {
        Real64 worst = 0;
        for (const Real64 x : image(z, false))
            worst = std::max(worst, x);
        return worst;
    }
    // Omega without a correlation part.
    Table reference() const {
        Table out(k_, k_);
        const auto [p, f] = densities();
        for (std::size_t s = 0; s < 2; ++s) {
            const Table all = magnitude(magnitude(p[s].value, f[s].value), p[s].value);
            for (std::size_t i = 0; i < out.values.size(); ++i)
                out.values[i] += round_ * all.values[i];
        }
        return out;
    }

  private:
    // |a| |b|
    static Table magnitude(const Table& a, const Table& b) {
        Table c(a.rows, b.columns);
        for (Index q = 0; q < c.columns; ++q)
            for (Index r = 0; r < b.rows; ++r)
                for (Index p = 0; p < c.rows; ++p)
                    c(p, q) += math::abs(a(p, r)) * math::abs(b(r, q));
        return c;
    }
    static Table plain(const Table& a, const Table& b) {
        Table c(a.rows, b.columns);
        for (Index q = 0; q < c.columns; ++q)
            for (Index r = 0; r < b.rows; ++r)
                for (Index p = 0; p < c.rows; ++p)
                    c(p, q) += a(p, r) * b(r, q);
        return c;
    }
    // The rule of a product; `round` 0 leaves its own rounding out.
    static Carried times(const Carried& a, const Carried& b, Real64 round) {
        Carried c{plain(a.value, b.value), magnitude(a.value, b.error)};
        const Table other = magnitude(a.error, b.value), own = magnitude(a.value, b.value);
        for (std::size_t i = 0; i < c.error.values.size(); ++i)
            c.error.values[i] += other.values[i] + round * own.values[i];
        return c;
    }
    static void add(Carried& to, const Carried& term, Real64 factor) {
        for (std::size_t i = 0; i < to.value.values.size(); ++i) {
            to.value.values[i] += factor * term.value.values[i];
            to.error.values[i] += math::abs(factor) * term.error.values[i];
        }
    }
    Carried exact(Table value) const {
        Table none(value.rows, value.columns);
        return {std::move(value), std::move(none)};
    }
    Carried coefficients(std::size_t s, bool errors) const {
        Carried c = exact(spins_[s].c);
        if (errors)
            for (std::size_t i = 0; i < c.value.values.size(); ++i)
                c.error.values[i] = math::abs(c.value.values[i]);
        return c;
    }
    static Carried only(const Carried& m, Index from, Index to) {
        Carried part = m;
        for (Index q = 0; q < m.value.columns; ++q)
            for (Index p = 0; (q < from || q >= to) && p < m.value.rows; ++p)
                part.value(p, q) = part.error(p, q) = 0;
        return part;
    }
    Real64 eri(Index i, Index j, Index l, Index m) const {
        return eri_[static_cast<std::size_t>(i + k_ * (j + k_ * (l + k_ * m)))];
    }

    // G^sigma over the functions, for several pairs of densities at once.
    using Both = std::array<Carried, 2>;
    std::vector<Both> two_electron(const std::vector<Both>& batch, bool errors,
                                   Real64 round) const {
        const Real64 integral_error = errors ? round_ * largest_ : 0;
        const Index count = std::ssize(batch), size = k_ * k_;
        std::vector<Both> g;
        for (Index i = 0; i < count; ++i)
            g.push_back({exact(Table(k_, k_)), exact(Table(k_, k_))});
        // One sum of products (mu nu|la ka) T_la,ka and one of (mu la|nu ka) D_la,ka, over all
        // ordered pairs la, ka: matrices of k^2 rows times one column for each density.
        for (std::size_t s = 0; s < 2; ++s)
            for (const bool coulomb : {true, false}) {
                linalg::Matrix<Binary64> values(size, count), sizes(size, count);
                std::vector<Binary64> sum(batch.size());
                for (Index i = 0; i < count; ++i) {
                    Carried x = batch[at(i)][coulomb ? 0 : s];
                    if (coulomb)
                        add(x, batch[at(i)][1], 1);
                    for (Index j = 0; j < size; ++j) {
                        const Real64 v = math::abs(x.value.values[at(j)]);
                        values(j, i) = x.value.values[at(j)];
                        sizes(j, i) = x.error.values[at(j)] + round * v;
                        sum[at(i)] += v;
                    }
                }
                const auto value = contracted(coulomb ? direct_ : exchange_, values),
                           error = contracted(coulomb ? direct_size_ : exchange_size_, sizes);
                for (Index i = 0; i < count; ++i)
                    for (Index j = 0; j < size; ++j) {
                        g[at(i)][s].value.values[at(j)] += (coulomb ? 1 : -1) * value(j, i);
                        g[at(i)][s].error.values[at(j)] +=
                            error(j, i) + integral_error * sum[at(i)];
                    }
            }
        return g;
    }
    Both two_electron(const std::vector<Carried>& d, bool errors, Real64 round) const {
        return std::move(two_electron(std::vector<Both>{{d[0], d[1]}}, errors, round).front());
    }
    static linalg::Matrix<Binary64> contracted(const linalg::Matrix<Binary64>& integrals,
                                               const linalg::Matrix<Binary64>& x) {
        linalg::Matrix<Binary64> out(x.rows(), x.columns());
        linalg::multiply(linalg::Transpose::none, linalg::Transpose::none, Real64(1),
                         integrals.view(), x.view(), Real64(0), out.view());
        return out;
    }
    Carried over_functions(const Carried& c, const Carried& d, Real64 round) const {
        return times(times(c, d, round), c.transposed(), round);
    }

    void find_data(Real64 condition) {
        level_ = 1;
        const auto narrow = [&](Real64 gap) { gamma_ = gamma_ ? std::min(*gamma_, gap) : gap; };
        for (const Spin& s : spins_) {
            const auto level = [&](Index p) { return s.levels[static_cast<std::size_t>(p)]; };
            for (const Real64 x : s.levels)
                level_ = std::max(level_, math::abs(x));
            for (Index i = 0; i < s.occupied; ++i)
                for (Index a = s.occupied; a < n_; ++a)
                    narrow(level(a) - level(i));
            for (const Index m : s.frozen)
                for (const Index i : s.active)
                    narrow(level(i) - level(m));
        }
        largest_ = level_;
        for (const Real64 x : eri_)
            largest_ = std::max(largest_, math::abs(x));
        if (!gamma_)
            return;
        level_error_ = round_ * level_ / *gamma_ * level_;
        for (const Spin& s : spins_)
            for (const Index m : s.frozen)
                for (const Index i : s.active)
                    usable_ =
                        usable_ && e_ * level_error_ < math::abs(s.levels[at(i)] - s.levels[at(m)]);
        start(std::max(round_, condition) * e_ * largest_);
    }
    static std::size_t at(Index i) { return static_cast<std::size_t>(i); }

    // A_D and A_Theta of one spin, times 64 K L / gamma.
    void start(Real64 theta0) {
        const Real64 factor = round_ * level_ / *gamma_;
        for (std::size_t s = 0; s < 2; ++s) {
            const Spin& x = spins_[s];
            const Index o = x.occupied;
            Table d(n_, n_), theta(k_, n_);
            for (std::size_t t = 0; t < 2; ++t) {
                const Spin& y = spins_[t];
                const bool equal = s == t;
                const Real64 w = equal ? Real64(1) / 2 : Real64(1);
                // (mu p|j b) and (q p|j b) for the active holes j and the particles b of t, with q
                // and p of s. The exchange integral (i b|j a) is an element of the pair j, a.
                const Index particles = n_ - y.occupied;
                std::vector<Table> rows, whole;
                {
                    linalg::Matrix<Binary64> pairs(k_ * k_, std::ssize(y.active) * particles);
                    Index column = 0;
                    for (const Index j : y.active)
                        for (Index b = y.occupied; b < n_; ++b, ++column)
                            for (Index ka = 0; ka < k_; ++ka)
                                for (Index la = 0; la < k_; ++la)
                                    pairs(la + k_ * ka, column) = y.c(la, j) * y.c(ka, b);
                    const auto half = contracted(direct_, pairs);
                    for (Index i = 0; i < half.columns(); ++i) {
                        Table one(k_, k_);
                        for (Index m = 0; m < half.rows(); ++m)
                            one.values[at(m)] = half(m, i);
                        rows.push_back(plain(one, x.c));
                        whole.push_back(plain(x.c.transposed(), rows.back()));
                    }
                }
                for (std::size_t hole = 0; hole < y.active.size(); ++hole)
                    for (Index b = y.occupied; b < n_; ++b) {
                        const Index j = y.active[hole];
                        const auto of = [&](Index particle) -> std::size_t {
                            return hole * at(particles) + at(particle - y.occupied);
                        };
                        const Table &row = rows[of(b)], &all = whole[of(b)];
                        Table size(n_, n_), size0(n_, n_); // b and b_0 of i, a
                        for (const Index i : x.active)
                            for (Index a = o; a < n_; ++a) {
                                if (equal && (i == j || a == b))
                                    continue;
                                Real64 number = all(i, a);
                                if (equal)
                                    number -= whole[of(a)](i, b);
                                const Real64 delta = math::abs(x.levels[at(i)] + y.levels[at(j)] -
                                                               x.levels[at(a)] - y.levels[at(b)]);
                                size(i, a) = (math::abs(number) + theta0) / delta;
                                size0(i, a) = largest_ / delta;
                            }
                        for (const Index i : x.active)
                            for (Index a = o; a < n_; ++a) {
                                for (const Index i2 : x.active)
                                    d(i, i2) +=
                                        w * (size0(i, a) * size(i2, a) + size(i, a) * size0(i2, a));
                                for (Index a2 = o; a2 < n_; ++a2)
                                    d(a, a2) +=
                                        w * (size0(i, a) * size(i, a2) + size(i, a) * size0(i, a2));
                                if (size0(i, a) == 0)
                                    continue;
                                for (Index mu = 0; mu < k_; ++mu) {
                                    theta(mu, i) +=
                                        2 * (size0(i, a) * (math::abs(row(mu, a)) + theta0) +
                                             size(i, a) * largest_);
                                    theta(mu, a) +=
                                        2 * (size0(i, a) * (math::abs(row(mu, i)) + theta0) +
                                             size(i, a) * largest_);
                                }
                            }
                    }
            }
            if (open_)
                singles(x, theta0, d);
            for (Table* m : {&d, &theta})
                for (Real64& v : m->values)
                    v *= factor;
            correction_error_.push_back(std::move(d));
            theta_error_.push_back(std::move(theta));
        }
    }
    // The products with singles in A_D, all indices active, and the singles themselves.
    void singles(const Spin& x, Real64 theta0, Table& d) const {
        Table size(n_, n_), size0(n_, n_); // b and b_0 of i, a
        for (const Index i : x.active)
            for (Index a = x.occupied; a < n_; ++a) {
                const Real64 delta = math::abs(x.levels[at(i)] - x.levels[at(a)]);
                size(i, a) = (math::abs(x.fock(i, a)) + theta0) / delta;
                size0(i, a) = largest_ / delta;
                d(i, a) += size0(i, a);
                d(a, i) += size0(i, a);
            }
        for (const Index i : x.active)
            for (Index a = x.occupied; a < n_; ++a) {
                for (const Index j : x.active)
                    d(i, j) += size0(i, a) * size(j, a) + size(i, a) * size0(j, a);
                for (Index b = x.occupied; b < n_; ++b)
                    d(a, b) += size0(i, a) * size(i, b) + size(i, a) * size0(i, b);
            }
    }

    // Step 1.
    std::pair<std::array<Carried, 2>, std::array<Carried, 2>> densities() const {
        std::vector<Carried> p;
        for (std::size_t s = 0; s < 2; ++s) {
            const Carried filled = only(coefficients(s, true), 0, spins_[s].occupied);
            p.push_back(times(filled, filled.transposed(), round_));
        }
        std::array<Carried, 2> f = two_electron(p, true, round_);
        for (Carried& m : f)
            for (std::size_t i = 0; i < m.value.values.size(); ++i) {
                m.value.values[i] += h_.values[i];
                m.error.values[i] += round_ * largest_;
            }
        return {{p[0], p[1]}, std::move(f)};
    }

    Carried theta(std::size_t s) const { return {spins_[s].theta, theta_error_[s]}; }

    // Of ROHF: a matrix of the fixture or of the run with the error e |m|.
    Carried rounded(const Table& m, bool errors) const {
        Carried c = exact(m);
        for (std::size_t i = 0; errors && i < m.values.size(); ++i)
            c.error.values[i] = math::abs(m.values[i]);
        return c;
    }
    // f of one spin from its levels and f_ia, each with the error of a level.
    Carried spin_fock(std::size_t s) const {
        const Spin& x = spins_[s];
        Carried f = exact(Table(n_, n_));
        for (Index p = 0; p < n_; ++p) {
            f.value(p, p) = x.levels[at(p)];
            f.error(p, p) = level_error_;
            for (Index q = 0; q < n_; ++q)
                if ((p < x.occupied) != (q < x.occupied)) {
                    f.value(p, q) = x.fock(p, q);
                    f.error(p, q) = level_error_;
                }
        }
        return f;
    }
    // Step B2 1: g with its errors, and f^ of both spins.
    using Values = std::pair<std::vector<Binary64>, std::vector<Binary64>>;
    std::pair<Values, std::array<Carried, 2>> projection() const {
        const auto [p, fock] = densities();
        const Carried c = rounded(common_, true);
        std::array<Carried, 2> f;
        for (std::size_t s = 0; s < 2; ++s)
            f[s] = times(times(c.transposed(), fock[s], round_), c, round_);
        Values g;
        std::array<Carried, 2> out = f;
        for (const Pair& pair : pairs_) {
            const auto [r, q, spins] = pair;
            Real64 value = 0, error = 0;
            for (std::size_t s = 0; s < 2; ++s)
                if (spins[s]) {
                    value += f[s].value(r, q);
                    error += f[s].error(r, q);
                }
            g.first.push_back(value);
            g.second.push_back(error);
            const bool both = spins[0] && spins[1];
            const Real64 half = (f[0].value(r, q) - f[1].value(r, q)) / 2;
            for (std::size_t s = 0; s < 2; ++s)
                if (spins[s]) {
                    out[s].value(r, q) = out[s].value(q, r) = !both ? 0 : s == 0 ? half : -half;
                    out[s].error(r, q) = out[s].error(q, r) = both ? error / 2 : 0;
                }
        }
        return {std::move(g), std::move(out)};
    }
    // Step B2 8: Theta + 2 f D' minus its transpose inside the spaces of each spin.
    std::vector<Table> spaces(const std::vector<Carried>& fixed_part) const {
        std::vector<Table> out;
        for (std::size_t s = 0; s < 2; ++s) {
            Carried t = times(coefficients(s, true).transposed(), theta(s), round_);
            add(t, times(spin_fock(s), fixed_part[s], round_), 2);
            Table both(n_, n_);
            const Index o = spins_[s].occupied;
            for (Index q = 0; q < n_; ++q)
                for (Index p = 0; p < n_; ++p)
                    if ((p < o) == (q < o))
                        both(p, q) = t.error(p, q) + t.error(q, p);
            out.push_back(std::move(both));
        }
        return out;
    }
    // Z of one spin over the common orbitals, with the same error of every pair.
    Carried spread(const std::vector<Binary64>& z, std::size_t s, Real64 error) const {
        Carried out = exact(Table(n_, n_));
        for (std::size_t x = 0; x < pairs_.size(); ++x)
            if (const auto [r, p, spins] = pairs_[x]; spins[s]) {
                out.value(r, p) = out.value(p, r) = z[x];
                out.error(r, p) = out.error(p, r) = error;
            }
        return out;
    }
    // Step B2 3.
    std::vector<Binary64> common_right_hand_side(const std::vector<Carried>& d) const {
        std::vector<Carried> ao;
        for (std::size_t s = 0; s < 2; ++s)
            ao.push_back(over_functions(coefficients(s, true), d[s], round_));
        const auto g = two_electron(ao, true, round_);
        std::vector<Binary64> out(pairs_.size());
        for (std::size_t s = 0; s < 2; ++s) {
            const Carried c = coefficients(s, true), f = spin_fock(s);
            const Carried b = times(c.transposed(), theta(s), round_);
            Carried all = times(times(c.transposed(), g[s], round_), c, round_);
            add(all, times(f, d[s], round_), 1);
            add(all, times(d[s], f, round_), -1);
            Carried y = exact(Table(n_, n_));
            const Index o = spins_[s].occupied;
            for (Index i = 0; i < o; ++i)
                for (Index a = o; a < n_; ++a) {
                    y.value(a, i) = (b.value(i, a) - b.value(a, i)) / 2 - all.value(a, i);
                    y.error(a, i) = (b.error(i, a) + b.error(a, i)) / 2 + all.error(a, i);
                }
            const Carried u = rounded(spins_[s].rotation, true);
            const Carried turned = times(times(u, y, round_), u.transposed(), round_);
            for (std::size_t x = 0; x < pairs_.size(); ++x)
                if (const auto [r, p, spins] = pairs_[x]; spins[s])
                    out[x] += turned.error(r, p);
        }
        return out;
    }
    // Step B2 4 for several vectors. Without `errors` C, f^ and the integrals are exact.
    std::vector<std::vector<Binary64>>
    common_images(const std::vector<std::vector<Binary64>>& batch, bool errors) const {
        if (!projected_)
            projected_ = projection().second;
        const Carried c = rounded(common_, errors);
        std::vector<std::vector<Binary64>> all;
        std::vector<Both> ao;
        for (const std::vector<Binary64>& v : batch) {
            std::vector<Binary64> out(pairs_.size());
            Both over{exact(Table()), exact(Table())};
            for (std::size_t s = 0; s < 2; ++s) {
                const Carried z = spread(v, s, 0);
                over[s] = over_functions(c, z, round_);
                Carried f = (*projected_)[s];
                if (!errors)
                    f.error = Table(n_, n_);
                const Table left = times(f, z, round_).error, right = times(z, f, round_).error;
                for (std::size_t x = 0; x < pairs_.size(); ++x)
                    out[x] += left(pairs_[x].r, pairs_[x].p) + right(pairs_[x].r, pairs_[x].p);
            }
            ao.push_back(std::move(over));
            all.push_back(std::move(out));
        }
        const std::vector<Both> g = two_electron(ao, errors, round_);
        for (std::size_t i = 0; i < batch.size(); ++i)
            for (std::size_t s = 0; s < 2; ++s) {
                const Table part = times(times(c.transposed(), g[i][s], round_), c, round_).error;
                for (std::size_t x = 0; x < pairs_.size(); ++x)
                    if (pairs_[x].spins[s])
                        all[i][x] += part(pairs_[x].r, pairs_[x].p);
            }
        return all;
    }
    // Step 2: D' of one spin with its error.
    std::vector<Carried> fixed(std::vector<Binary64>* multipliers) const {
        std::vector<Carried> d;
        for (std::size_t s = 0; s < 2; ++s) {
            const Spin& x = spins_[s];
            Carried m{x.correction, correction_error_[s]};
            const Carried b = times(coefficients(s, true).transposed(), theta(s), round_);
            for (const Index f : x.frozen)
                for (const Index i : x.active) {
                    const Real64 divisor = 2 * (x.levels[at(i)] - x.levels[at(f)]);
                    Real64 numerator = b.value(f, i), own = b.error(f, i);
                    // Step B2 2: 2 sum_a f_ma D(0)_ai.
                    for (Index a = x.occupied; mixed_ && a < n_; ++a) {
                        const Real64 left = x.fock(f, a), right = x.correction(a, i);
                        numerator += 2 * left * right;
                        own += 2 * (math::abs(left) * correction_error_[s](a, i) +
                                    level_error_ * math::abs(right) +
                                    round_ * math::abs(left) * math::abs(right));
                    }
                    const Real64 value = numerator / divisor;
                    // delta b in units of e; the divisor keeps its true size.
                    const Real64 error = (own + math::abs(value) * level_error_) /
                                             (math::abs(divisor) - e_ * level_error_) +
                                         round_ * math::abs(value);
                    m.value(f, i) = m.value(i, f) = value;
                    m.error(f, i) = m.error(i, f) = error;
                    if (multipliers != nullptr && (!closed_ || s == 0))
                        multipliers->push_back((closed_ ? 2 : 1) * error);
                }
            d.push_back(std::move(m));
        }
        return d;
    }

    // Step 3.
    std::vector<Binary64> right_hand_side(const std::vector<Carried>& d) const {
        if (open_)
            return common_right_hand_side(d);
        std::vector<Carried> ao;
        for (std::size_t s = 0; s < 2; ++s)
            ao.push_back(over_functions(coefficients(s, true), d[s], round_));
        const auto g = two_electron(ao, true, round_);
        std::vector<Binary64> out;
        for (std::size_t s = 0; s < (closed_ ? 1U : 2U); ++s) {
            const Carried c = coefficients(s, true);
            const Carried b = times(c.transposed(), theta(s), round_);
            Carried over = times(times(c.transposed(), g[s], round_), c, round_);
            if (mixed_) { // the commutator of RSP-EQ-029, as in step B2 3
                const Carried f = spin_fock(s);
                add(over, times(f, d[s], round_), 1);
                add(over, times(d[s], f, round_), -1);
            }
            const Index o = spins_[s].occupied;
            for (Index i = 0; i < o; ++i)
                for (Index a = o; a < n_; ++a)
                    out.push_back((closed_ ? 2 : 1) *
                                  ((b.error(i, a) + b.error(a, i)) / 2 + over.error(a, i)));
        }
        return out;
    }

    // Step 4. Without `errors` all data are exact. For RHF v stands for each spin and nothing
    // is doubled.
    std::vector<Binary64> image(const std::vector<Binary64>& v, bool errors) const {
        if (open_)
            return std::move(common_images({v}, errors).front());
        std::vector<Carried> ao, c;
        std::size_t next = 0;
        for (std::size_t s = 0; s < 2; ++s) {
            const Index o = spins_[s].occupied;
            Carried m = exact(Table(n_, n_));
            if (closed_)
                next = 0;
            for (Index i = 0; i < o; ++i)
                for (Index a = o; a < n_; ++a)
                    m.value(a, i) = m.value(i, a) = v[next++];
            c.push_back(coefficients(s, errors));
            ao.push_back(over_functions(c[s], m, round_));
        }
        const auto g = two_electron(ao, errors, round_);
        std::vector<Binary64> out;
        next = 0;
        for (std::size_t s = 0; s < (closed_ ? 1U : 2U); ++s) {
            const Spin& x = spins_[s];
            const Carried over = times(times(c[s].transposed(), g[s], round_), c[s], round_);
            for (Index i = 0; i < x.occupied; ++i)
                for (Index a = x.occupied; a < n_; ++a) {
                    const Real64 z = math::abs(v[next++]);
                    out.push_back((errors ? 2 * level_error_ * z : 0) +
                                  round_ * math::abs(x.levels[at(a)] - x.levels[at(i)]) * z +
                                  over.error(a, i));
                }
        }
        return out;
    }

    // Step 5, first half. An `error` other than zero is that of z, and nothing else has one.
    void fill(std::vector<Carried>& d, const std::vector<Binary64>& z, Real64 error) const {
        for (std::size_t s = 0; open_ && s < 2; ++s) { // step B2 5
            const bool data = error == 0;
            const Real64 round = data ? round_ : 0;
            const Carried u = rounded(spins_[s].rotation, data);
            const Carried turned =
                times(times(u.transposed(), spread(z, s, error), round), u, round);
            for (Index i = 0; i < spins_[s].occupied; ++i)
                for (Index a = spins_[s].occupied; a < n_; ++a) {
                    d[s].value(a, i) = d[s].value(i, a) = d[s].value(a, i) + turned.value(a, i);
                    d[s].error(a, i) = d[s].error(i, a) = d[s].error(a, i) + turned.error(a, i);
                }
        }
        if (open_)
            return;
        std::size_t next = 0;
        for (std::size_t s = 0; s < 2; ++s) {
            const Index o = spins_[s].occupied;
            if (closed_)
                next = 0;
            for (Index i = 0; i < o; ++i)
                for (Index a = o; a < n_; ++a) {
                    // Zero before, or the block of D(0) to which z is added.
                    d[s].value(a, i) = d[s].value(i, a) =
                        d[s].value(a, i) + (closed_ ? Real64(1) / 2 : Real64(1)) * z[next++];
                    d[s].error(a, i) = d[s].error(i, a) = d[s].error(a, i) + error;
                }
        }
    }

    // Steps 5 to 10. Without `errors` nothing but the error of z in `d` is carried on.
    void finish(ScaleSet& out, const std::vector<Carried>& d, const std::vector<Binary64>& z,
                bool errors) const {
        const Real64 round = errors ? round_ : 0, sets = closed_ ? 2 : 1;
        std::vector<Carried> ao;
        for (std::size_t s = 0; s < 2; ++s)
            ao.push_back(over_functions(coefficients(s, errors), d[s], round));
        const auto g = two_electron(ao, errors, round);
        auto [p, f] = densities();
        Carried common = exact(Table(n_, n_)); // X of ROHF in the common orbitals
        out.energy_weighted = out.energy_weighted_correlation = out.truncation =
            out.truncation_correlation = Table(k_, k_);
        const auto accumulate = [](Table& to, const Table& term, Real64 factor) {
            for (std::size_t i = 0; i < to.values.size(); ++i)
                to.values[i] += factor * term.values[i];
        };
        const auto scaled = [](Table t, Real64 factor) {
            for (Real64& v : t.values)
                v *= factor;
            return t;
        };
        for (std::size_t s = 0; s < 2; ++s) {
            if (!errors) {
                p[s].error = Table(k_, k_);
                f[s].error = Table(k_, k_);
            }
            const Carried c = coefficients(s, errors), turned = c.transposed();
            const Index o = spins_[s].occupied;
            if (s == 0 || !closed_)
                out.relaxed.push_back(scaled(ao[s].error, sets));
            const Carried fc = times(f[s], c, round);
            Carried x = theta(s);
            if (!errors)
                x.error = Table(k_, n_);
            add(x, times(fc, d[s], round), 2);
            add(x, only(times(g[s], c, round), 0, o), 2);
            Carried w = times(turned, x, round);
            Carried middle = w;
            add(middle, w.transposed(), 1);
            for (Table* t : {&middle.value, &middle.error})
                for (Real64& v : t->values)
                    v /= 4;
            const Table omega = times(times(c, middle, round), turned, round).error;
            const Table modes = times(x, turned, round).error;
            accumulate(out.energy_weighted_correlation, omega, 1);
            accumulate(out.truncation_correlation, modes, 1);
            accumulate(out.energy_weighted, omega, 1);
            accumulate(out.truncation, modes, 1);
            accumulate(out.energy_weighted, times(times(p[s], f[s], round), p[s], round).error, 1);
            accumulate(out.truncation, times(f[s], p[s], round).error, 2);
            add(x, only(fc, 0, o), 2);
            if (open_) { // step B2 7
                const Carried u = rounded(spins_[s].rotation, errors);
                add(common, times(times(u, times(turned, x, round), round), u.transposed(), round),
                    1);
                continue;
            }
            const Table y = times(turned, x, round).error;
            if (s == 0 || !closed_) {
                Table both = y;
                accumulate(both, y.transposed(), 1);
                out.asymmetry.push_back(scaled(both, sets));
            }
        }
        if (open_) {
            accumulate(common.error, common.error.transposed(), 1);
            out.asymmetry.push_back(common.error);
            const Values own = projection().first; // step B2 9
            for (std::size_t x = 0; x < z.size(); ++x) {
                const Real64 m = math::abs(z[x]), y = math::abs(own.first[x]);
                out.correction += 2 * (errors ? m * own.second[x] + round * m * y : y);
            }
            return;
        }
        std::size_t next = 0;
        for (std::size_t s = 0; s < (closed_ ? 1U : 2U); ++s)
            for (Index i = 0; i < spins_[s].occupied; ++i)
                for (Index a = spins_[s].occupied; a < n_; ++a) {
                    const Real64 m = math::abs(z[next++]), y = math::abs(spins_[s].fock(i, a));
                    out.correction += 2 * (errors ? m * level_error_ + round * m * y : y);
                }
    }

    struct Pair {
        Index r, p;
        std::array<bool, 2> spins;
    };
    bool closed_, open_, mixed_ = false, usable_ = true;
    Index k_, n_;
    Real64 e_, round_ = 0, level_ = 1, largest_ = 1, level_error_ = 0;
    std::optional<Binary64> gamma_;
    std::vector<Spin> spins_;
    Table h_;
    Table common_;
    std::vector<Pair> pairs_;
    mutable std::optional<std::array<Carried, 2>> projected_;
    mutable std::optional<std::vector<std::vector<Binary64>>> units_;
    std::vector<Binary64> eri_;
    // The integrals as matrices over pairs of functions, and their magnitudes.
    linalg::Matrix<Binary64> direct_, direct_size_, exchange_, exchange_size_;
    std::vector<Table> correction_error_, theta_error_;
};

} // namespace mahoqc::response_gradient::test

#endif
