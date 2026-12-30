#ifndef MAHOQC_APPS_COMMON_TESTS_DENSITY_OPERATORS_HPP
#define MAHOQC_APPS_COMMON_TESTS_DENSITY_OPERATORS_HPP

// A one- and a two-electron operator that are added to the Hamiltonian, and their contraction with
// density matrices, for the tests of the matrices as derivatives of an energy, MPG-EQ-013 and
// CCG-EQ-063.
#include "mp2_gradient_points.hpp"

#include "mahoqc/rdm/density.hpp"

namespace mahoqc::app::test {

// Q over the functions, numbered from zero; exact in every type.
template <RealScalar R> Matrix<R> operator_matrix(Index k) {
    Matrix<R> q(k, k);
    for (Index nu = 0; nu < k; ++nu)
        for (Index mu = 0; mu < k; ++mu)
            q(mu, nu) = R(static_cast<int>((mu + 1) * (nu + 1) % 7) - 3) / R(8);
    return q;
}

// The molecule with h + eta Q or (mu nu|la ka) + eta Q_mu,nu Q_la,ka, with an SCF of its own from
// the default start. Not movable: the problem refers to the arrays.
template <RealScalar R> struct Changed {
    Matrix<R> kinetic;
    std::vector<R> eri;
    scf::ScfProblem<R> problem;
    scf::ScfResult<R> result;

    Changed(const Point<R>& p, bool two_electron, const R& eta)
        : kinetic(p.data.one_electron.kinetic_energy.clone()),
          eri(p.problem.eri.begin(), p.problem.eri.end()),
          problem(changed(p.problem, two_electron, eta)),
          result(Point<R>::solved(problem, p.options, p.exchange)) {}
    Changed(const Changed&) = delete;
    Changed& operator=(const Changed&) = delete;

  private:
    scf::ScfProblem<R> changed(scf::ScfProblem<R> to, bool two_electron, const R& eta) {
        const Index k = kinetic.rows();
        const Matrix<R> q = operator_matrix<R>(k);
        for (Index nu = 0; nu < k; ++nu)
            for (Index mu = 0; mu < k; ++mu) {
                if (!two_electron)
                    kinetic(mu, nu) += eta * q(mu, nu);
                for (Index x = 0; two_electron && x < k * k; ++x)
                    eri[at(x + k * k * (mu + k * nu))] += eta * q(x % k, x / k) * q(mu, nu);
            }
        to.kinetic = kinetic;
        to.eri = eri;
        return to;
    }
};

// Sum of Q^sigma gamma^sigma, or half the sum of Q^sigma Q^tau Gamma, over the orbitals of the
// output, for one pair of matrices.
template <RealScalar R>
R contracted(const posthf::SpinReference<R>& ref, const rdm::DensityMatrix<R>& density) {
    const Index n = density.orbitals();
    std::array<Matrix<R>, 2> q;
    for (std::size_t s = 0; s < 2; ++s) {
        const Matrix<R>& c = ref.method == scf::Method::rohf
                                 ? ref.common.coefficients
                                 : ref.spins[std::min(s, ref.spins.size() - 1)].coefficients;
        const Matrix<R> over = operator_matrix<R>(c.rows());
        Matrix<R> half(n, c.rows());
        q[s] = Matrix<R>(n, n);
        linalg::multiply(linalg::Transpose::transpose, linalg::Transpose::none, R(1), c, over, R(0),
                         half);
        linalg::multiply(linalg::Transpose::none, linalg::Transpose::none, R(1), half, c, R(0),
                         q[s]);
    }
    const auto element = [&](Index p, Index r) -> const R& { // spin orbitals of one spin
        return p < n ? q[0](p, r) : q[1](p - n, r - n);
    };
    const auto together = [n](Index p, Index r) { return (p < n) == (r < n); };
    R sum(0);
    for (Index r = 0; r < 2 * n; ++r)
        for (Index p = 0; p < 2 * n; ++p) {
            if (!together(p, r))
                continue;
            if (density.order() == 1) {
                sum += element(p, r) * density.element(std::span(&p, 1), std::span(&r, 1));
                continue;
            }
            R inner(0);
            for (Index s = 0; s < 2 * n; ++s)
                for (Index t = 0; t < 2 * n; ++t)
                    if (together(t, s))
                        inner += element(t, s) * density.element(std::array<Index, 2>{p, t},
                                                                 std::array<Index, 2>{r, s});
            sum += element(p, r) * inner / R(2);
        }
    return sum;
}

} // namespace mahoqc::app::test

#endif
