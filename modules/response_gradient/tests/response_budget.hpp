#ifndef MAHOQC_RESPONSE_GRADIENT_TESTS_RESPONSE_BUDGET_HPP
#define MAHOQC_RESPONSE_GRADIENT_TESTS_RESPONSE_BUDGET_HPP

// The scales of docs/verification/mp2-gradients.md, "Budgets of part B", formed from the data of
// a run in the order of the propagation that is written there. All in binary64, errors in units
// of e: the budget of an element is e x + w delta-z. The fixture has the same numbers for its
// models, which test_response.cpp compares with these.

#include "dense.hpp"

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
    std::vector<Table> relaxed, asymmetry; // one entry for each set
    Table energy_weighted, energy_weighted_correlation, truncation, truncation_correlation;
    Real64 correction = 0;
};

// What a run hands over, all converted. RHF gives two equal spins with half of its sums.
class Propagation {
  public:
    struct Spin {
        Table c, fock, correction, theta;
        std::vector<Binary64> levels;
        std::vector<Index> frozen, active;
        Index occupied = 0;
    };

    // `core` is h, `condition` that of the retained overlap; `e` of the type of the run.
    template <RealScalar R>
    Propagation(const ResponseOrbitals<R>& x, const CorrelationDensities<R>& y,
                const scf::ScfProblem<R>& problem, Real64 condition, Real64 e)
        : closed_(y.spin_summed), k_(problem.overlap.rows()),
          n_(x.spins.front().coefficients.columns()), e_(e) {
        const Table t = table<R>(problem.kinetic), v = table<R>(problem.attraction);
        h_ = t;
        for (std::size_t i = 0; i < h_.values.size(); ++i)
            h_.values[i] += v.values[i];
        for (const R& value : problem.eri)
            eri_.push_back(math::convert<Binary64>(value));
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
            spins_.push_back(std::move(to));
        }
        round_ = 64 * static_cast<Binary64>(k_);
        find_data(condition);
    }

    bool gap() const { return gamma_.has_value(); }
    // False if a divisor of a frozen-active multiplier is not usable in this type.
    bool usable() const { return usable_; }
    Index size() const {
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
        const Index size_ = size();
        std::vector<Binary64> rows(static_cast<std::size_t>(size_));
        for (Index c = 0; c < size_; ++c) {
            std::vector<Binary64> unit(static_cast<std::size_t>(size_));
            unit[static_cast<std::size_t>(c)] = 1;
            const std::vector<Binary64> beta = product(unit);
            for (std::size_t r = 0; r < rows.size(); ++r)
                rows[r] += beta[r];
        }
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
    // Step 4 for any vector.
    std::vector<Binary64> product(const std::vector<Binary64>& v) const { return image(v, true); }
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

    // G^sigma over the functions.
    std::array<Carried, 2> two_electron(const std::vector<Carried>& d, bool errors,
                                        Real64 round) const {
        const Real64 integral_error = errors ? round_ * largest_ : 0;
        std::array<Carried, 2> g{exact(Table(k_, k_)), exact(Table(k_, k_))};
        for (Index nu = 0; nu < k_; ++nu)
            for (Index mu = 0; mu < k_; ++mu)
                for (Index ka = 0; ka < k_; ++ka)
                    for (Index la = 0; la < k_; ++la) {
                        const auto term = [&](std::size_t s, Real64 sign, Real64 x, Real64 v,
                                              Real64 dv) {
                            g[s].value(mu, nu) += sign * x * v;
                            g[s].error(mu, nu) += math::abs(x) * dv +
                                                  integral_error * math::abs(v) +
                                                  round * math::abs(x) * math::abs(v);
                        };
                        const Real64 direct = eri(mu, nu, la, ka), other = eri(mu, la, nu, ka);
                        for (std::size_t s = 0; s < 2; ++s) {
                            term(s, 1, direct, d[0].value(la, ka) + d[1].value(la, ka),
                                 d[0].error(la, ka) + d[1].error(la, ka));
                            term(s, -1, other, d[s].value(la, ka), d[s].error(la, ka));
                        }
                    }
        return g;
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
                // (mu p|j b) for the active holes j and the particles b of t.
                for (const Index j : y.active)
                    for (Index b = y.occupied; b < n_; ++b) {
                        Table half(k_, k_);
                        for (Index ka = 0; ka < k_; ++ka)
                            for (Index la = 0; la < k_; ++la)
                                for (Index nu = 0; nu < k_; ++nu)
                                    for (Index mu = 0; mu < k_; ++mu)
                                        half(mu, nu) +=
                                            eri(mu, nu, la, ka) * y.c(la, j) * y.c(ka, b);
                        const Table row = plain(half, x.c), all = plain(x.c.transposed(), row);
                        Table size(n_, n_), size0(n_, n_); // b and b_0 of i, a
                        for (const Index i : x.active)
                            for (Index a = o; a < n_; ++a) {
                                if (equal && (i == j || a == b))
                                    continue;
                                Real64 number = all(i, a);
                                if (equal)
                                    number -= exchange(s, i, b, j, a);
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
            for (Table* m : {&d, &theta})
                for (Real64& v : m->values)
                    v *= factor;
            correction_error_.push_back(std::move(d));
            theta_error_.push_back(std::move(theta));
        }
    }
    // (p q|r u) of one spin.
    Real64 exchange(std::size_t s, Index p, Index q, Index r, Index u) const {
        Real64 sum = 0;
        const Table& c = spins_[s].c;
        for (Index ka = 0; ka < k_; ++ka)
            for (Index la = 0; la < k_; ++la)
                for (Index nu = 0; nu < k_; ++nu)
                    for (Index mu = 0; mu < k_; ++mu)
                        sum += eri(mu, nu, la, ka) * c(mu, p) * c(nu, q) * c(la, r) * c(ka, u);
        return sum;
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
                    const Real64 value = b.value(f, i) / divisor;
                    // delta b in units of e; the divisor keeps its true size.
                    const Real64 error = (b.error(f, i) + math::abs(value) * level_error_) /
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
        std::vector<Carried> ao;
        for (std::size_t s = 0; s < 2; ++s)
            ao.push_back(over_functions(coefficients(s, true), d[s], round_));
        const auto g = two_electron(ao, true, round_);
        std::vector<Binary64> out;
        for (std::size_t s = 0; s < (closed_ ? 1U : 2U); ++s) {
            const Carried c = coefficients(s, true);
            const Carried b = times(c.transposed(), theta(s), round_);
            const Carried over = times(times(c.transposed(), g[s], round_), c, round_);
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

    // Step 5, first half.
    void fill(std::vector<Carried>& d, const std::vector<Binary64>& z, Real64 error) const {
        std::size_t next = 0;
        for (std::size_t s = 0; s < 2; ++s) {
            const Index o = spins_[s].occupied;
            if (closed_)
                next = 0;
            for (Index i = 0; i < o; ++i)
                for (Index a = o; a < n_; ++a) {
                    d[s].value(a, i) = d[s].value(i, a) =
                        (closed_ ? Real64(1) / 2 : Real64(1)) * z[next++];
                    d[s].error(a, i) = d[s].error(i, a) = error;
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
            const Table y = times(turned, x, round).error;
            if (s == 0 || !closed_) {
                Table both = y;
                accumulate(both, y.transposed(), 1);
                out.asymmetry.push_back(scaled(both, sets));
            }
        }
        std::size_t next = 0;
        for (std::size_t s = 0; s < (closed_ ? 1U : 2U); ++s)
            for (Index i = 0; i < spins_[s].occupied; ++i)
                for (Index a = spins_[s].occupied; a < n_; ++a) {
                    const Real64 m = math::abs(z[next++]), y = math::abs(spins_[s].fock(i, a));
                    out.correction += 2 * (errors ? m * level_error_ + round * m * y : y);
                }
    }

    bool closed_, usable_ = true;
    Index k_, n_;
    Real64 e_, round_ = 0, level_ = 1, largest_ = 1, level_error_ = 0;
    std::optional<Binary64> gamma_;
    std::vector<Spin> spins_;
    Table h_;
    std::vector<Binary64> eri_;
    std::vector<Table> correction_error_, theta_error_;
};

} // namespace mahoqc::response_gradient::test

#endif
