#ifndef MAHOQC_RESPONSE_GRADIENT_TESTS_COMPARISON_HPP
#define MAHOQC_RESPONSE_GRADIENT_TESTS_COMPARISON_HPP

// Budgets of part B with the numbers of a run, and the comparisons that use them. The record of
// the largest shares and the naive sums are those of the tests of part A.

#include "density_budget.hpp"
#include "equation.hpp"
#include "response_budget.hpp"

#include <type_traits>

namespace mahoqc::response_gradient::test {
using linalg::Matrix;
using linalg::Vector;
using response_gradient::detail::Equation;

// The type that carries the guard digits: pairs of binary64 for binary32.
template <RealScalar R> using Guard = std::conditional_t<std::same_as<R, Binary32>, Binary64, R>;

template <RealScalar R> Real64 epsilon64() {
    // The scales of all types from binary64 on are formed with that of binary64.
    return math::max(math::convert<Binary64>(scalar_traits<R>::epsilon()),
                     scalar_traits<Binary64>::epsilon());
}
inline Real64 largest(const std::vector<Binary64>& x) {
    Real64 most = 0;
    for (const Real64 v : x)
        most = std::max(most, math::abs(v));
    return most;
}
template <RealScalar R> Matrix<R> wide(const Table& t) {
    Matrix<R> m(t.rows, t.columns);
    for (Index q = 0; q < t.columns; ++q)
        for (Index p = 0; p < t.rows; ++p)
            m(p, q) = convert<R>(t(p, q));
    return m;
}
template <RealScalar R> Matrix<R> sums(const Matrix<R>& a, const Matrix<R>& b) {
    return posthf::test::product(a, b);
}
template <RealScalar R> void add(Matrix<R>& to, const Matrix<R>& term) {
    to = posthf::test::sum(to, term);
}
template <RealScalar R> bool same(const Matrix<R>& a, const Matrix<R>& b) {
    return posthf::test::same_matrix(a, b);
}
template <RealScalar R> Matrix<R> asymmetry(const Matrix<R>& x) {
    Matrix<R> out(x.rows(), x.columns());
    for (Index q = 0; q < x.columns(); ++q)
        for (Index p = 0; p < x.rows(); ++p)
            out(p, q) = x(p, q) - x(q, p);
    return out;
}

// e x + w delta-z of each element.
template <RealScalar R> struct Budget {
    ScaleSet x, w;
    Budget(ScaleSet data, ScaleSet factors) : x(std::move(data)), w(std::move(factors)) {}
    R element(Real64 own, Real64 factor, const R& dz) const {
        return scalar_traits<R>::epsilon() * convert<R>(own) + convert<R>(factor) * dz;
    }
    Matrix<R> matrix(const Table& own, const Table& factor, const R& dz) const {
        Matrix<R> m(own.rows, own.columns);
        for (Index q = 0; q < own.columns; ++q)
            for (Index p = 0; p < own.rows; ++p)
                m(p, q) = element(own(p, q), factor(p, q), dz);
        return m;
    }
};

// The unknowns as the returned D holds them.
template <RealScalar R>
Vector<R> solution(const ResponseOrbitals<R>& orbitals, const RelaxedDensities<R>& x) {
    std::vector<R> z;
    for (std::size_t s = 0; s < x.relaxed.size(); ++s) {
        const Index o = orbitals.spins[s].occupied;
        for (Index i = 0; i < o; ++i)
            for (Index a = o; a < x.relaxed[s].rows(); ++a)
                z.push_back(x.relaxed[s](a, i));
    }
    Vector<R> out(std::ssize(z));
    for (Index i = 0; i < out.size(); ++i)
        out(i) = z[static_cast<std::size_t>(i)];
    return out;
}

template <RealScalar R> std::vector<Twofold<Guard<R>>> guards(const Vector<R>& z) {
    std::vector<Twofold<Guard<R>>> exact;
    for (Index i = 0; i < z.size(); ++i)
        exact.emplace_back(convert<Guard<R>>(z(i)));
    return exact;
}
// sigma = max |y - A z| for the rounded y and z of the run, with guard digits.
template <RealScalar R>
R residual(const Dense<Guard<R>>& dense, const Vector<R>& y, const Vector<R>& z) {
    return convert<R>(dense.residual(y, guards(z)).rounded());
}

// The reported values against the same numbers formed here. Budget of a sum: its own rounding,
// 64 K e times the sum of its magnitudes.
template <RealScalar R>
void reported(posthf::test::Shares<R>& shares, const ResponseOrbitals<R>& orbitals,
              const CorrelationDensities<R>& densities, const scf::ScfProblem<R>& problem,
              bool compensated, const RelaxedDensities<R>& x,
              const std::vector<Matrix<R>>& generalized, const std::string& what) {
    using posthf::test::check;
    const Equation<R> equation(orbitals, densities, problem, compensated);
    const Vector<R> z = solution(orbitals, x), &y = equation.right_hand_side();
    Vector<R> rest(z.size());
    equation.apply(z, rest);
    for (Index i = 0; i < z.size(); ++i)
        rest(i) = y(i) - rest(i);
    const Index k = problem.overlap.rows();
    const R unit = R(64) * math::from_integer<R>(k) * scalar_traits<R>::epsilon(),
            spins(x.spin_summed ? 2 : 1);
    R coupling(0), level(0), asymmetric(0), defect(0), defect_size(0);
    std::array<R, 2> between{}, between_size{};
    bool labels = false;
    Index next = 0;
    const auto raise = [](R& most, const R& value) { most = math::max(most, R(math::abs(value))); };
    for (std::size_t s = 0; s < x.relaxed.size(); ++s) {
        const ResponseSpin<R>& set = orbitals.spins[s];
        const Index n = x.relaxed[s].rows(), o = set.occupied;
        Matrix<R> off(n, n);
        for (Index q = 0; q < n; ++q)
            for (Index p = 0; p < n; ++p) {
                off(p, q) = set.fock(p, q);
                if (p == q)
                    off(p, q) -= set.energies(p);
                if ((p < o) == (q < o))
                    raise(level, off(p, q));
                else if (q < o)
                    raise(coupling, off(p, q));
            }
        const Matrix<R>&d = x.relaxed[s], &g = generalized[s];
        const Matrix<R> left = sums(off, d), right = sums(d, off),
                        a = posthf::test::magnitudes(off), b = posthf::test::magnitudes(d),
                        size = sums(a, b), other = sums(b, a);
        for (Index q = 0; q < n; ++q)
            for (Index p = 0; p < n; ++p) {
                const R difference = g(p, q) - g(q, p);
                raise(asymmetric, difference);
                R expected = left(p, q) - right(p, q);
                if (p >= o && q < o)
                    expected += spins * off(p, q) - rest(next + p - o + (n - o) * q);
                if (p < o && q >= o)
                    expected += rest(next + q - o + (n - o) * p) - spins * off(p, q);
                raise(defect, R(difference - R(2) * expected));
                raise(defect_size, R(math::abs(difference) + R(2) * (size(p, q) + other(p, q)) +
                                     R(2) * math::abs(expected)));
            }
        next += o * (n - o);
        if (set.labels.empty())
            continue;
        labels = true;
        Matrix<R> c(k, n), overlap(k, k);
        for (Index q = 0; q < n; ++q)
            for (Index p = 0; p < k; ++p)
                c(p, q) = set.coefficients(p, q);
        for (Index q = 0; q < k; ++q)
            for (Index p = 0; p < k; ++p)
                overlap(p, q) = problem.overlap(p, q);
        const Matrix<R> sc = sums(overlap, c), turned = posthf::test::transposed(sc),
                        abs_sc =
                            sums(posthf::test::magnitudes(overlap), posthf::test::magnitudes(c)),
                        abs_turned = posthf::test::transposed(abs_sc);
        std::size_t kind = 0;
        for (const Matrix<R>* m : {&x.relaxed_ao[s], &x.energy_weighted}) {
            const Matrix<R> over = sums(turned, sums(*m, sc)),
                            sizes = sums(abs_turned, sums(posthf::test::magnitudes(*m), abs_sc));
            for (Index q = 0; q < n; ++q)
                for (Index p = 0; p < n; ++p)
                    if (set.labels[static_cast<std::size_t>(p)].species !=
                        set.labels[static_cast<std::size_t>(q)].species) {
                        raise(between[kind], over(p, q));
                        raise(between_size[kind], sizes(p, q));
                    }
            ++kind;
        }
    }
    const ResponseValues<R>& m = x.measured;
    check(m.coupling == coupling && m.level_defect == level && m.asymmetry == asymmetric,
          what + ": reported largest elements");
    shares.at_most("reported", R(m.asymmetry_defect - defect), R(unit * defect_size), what);
    check(m.species_relaxed.has_value() == labels &&
              m.species_energy_weighted.has_value() == labels,
          what + ": reported species");
    if (labels) {
        shares.at_most("reported", R(*m.species_relaxed - between[0]), R(unit * between_size[0]),
                       what);
        shares.at_most("reported", R(*m.species_energy_weighted - between[1]),
                       R(unit * between_size[1]), what);
    }
}

} // namespace mahoqc::response_gradient::test

#endif
