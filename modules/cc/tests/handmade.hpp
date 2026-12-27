#ifndef MAHOQC_CC_TESTS_HANDMADE_HPP
#define MAHOQC_CC_TESTS_HANDMADE_HPP

// Synthetic SCF results for the refusals of make_reference().

#include "solver_model.hpp"

#include "mahoqc/cc/scf_reference.hpp"
#include "mahoqc/symmetry/species.hpp"

namespace mahoqc::cc::test {

using linalg::Matrix;

// Copies of the inputs of make_reference that may be altered. The AO functions are
// the orbitals, with h = diag(0, 1, ...) and no interaction unless one is given.
template <RealScalar R> struct Handmade {
    Index n;
    Matrix<R> overlap, h, zero, unit;
    std::vector<R> eri;
    scf::ScfOptions<R> options = scf::default_options<R>();
    scf::ScfResult<R> result{};
    Index electrons_a, electrons_b;
    R nuclear = R(0);
    symmetry::Adaptation<R> adapted; // without blocks: no symmetry
    symmetry::SpeciesSet<R> catalogue;

    Handmade(Index size, Index a, Index b, scf::Method method)
        : n(size), overlap(n, n), h(n, n), zero(n, n), unit(n, n),
          eri(static_cast<std::size_t>(n * n * n * n)), electrons_a(a), electrons_b(b) {
        options.method = method;
        for (Index p = 0; p < n; ++p) {
            overlap(p, p) = unit(p, p) = R(1);
            h(p, p) = R(static_cast<int>(p));
        }
        const auto density = [&](Index o) {
            Matrix<R> d(n, n);
            for (Index i = 0; i < o; ++i) {
                d(i, i) = R(1);
            }
            return d;
        };
        result.coefficients = unit.clone();
        result.orbital_energies = levels();
        result.overlap_eigenvalues = linalg::Vector<R>(n);
        for (Index p = 0; p < n; ++p) {
            result.overlap_eigenvalues(p) = R(1);
        }
        result.density = density(a);
        for (Index i = 0; i < b; ++i) {
            result.density(i, i) += R(1);
        }
        result.n_alpha = a;
        result.n_beta = b;
        result.total = R(-3);
        result.cutoff = options.overlap_eigenvalue;
        result.nuclear_repulsion = nuclear;
        result.history = {{1, R(-2), {}, R(1)}, {2, R(-3), R(0), R(0)}};
        if (method == scf::Method::rohf) {
            result.restricted_open =
                typename scf::ScfResult<R>::RestrictedOpen{density(a), density(b), R(0)};
        }
        if (method == scf::Method::uhf) {
            result.unrestricted = typename scf::ScfResult<R>::Unrestricted{
                density(a), density(b), unit.clone(), levels(), R(0)};
        }
    }
    linalg::Vector<R> levels() const {
        linalg::Vector<R> e(n);
        for (Index p = 0; p < n; ++p) {
            e(p) = h(p, p);
        }
        return e;
    }
    scf::ScfProblem<R> problem() const {
        return {overlap, h, zero, eri, {n, n, n, n}, electrons_a, electrons_b, nuclear};
    }
    ScfReference<R> make(Formulation formulation = Formulation::spin_orbital,
                         Index frozen_core = 0) const {
        const bool labelled = !adapted.blocks.empty();
        return make_reference<R>(problem(), options, result, formulation, frozen_core,
                                 labelled ? WorkingGroup<R>{&adapted, &catalogue}
                                          : WorkingGroup<R>{});
    }
    // One level of both spins, in h and in the energies.
    void level(Index p, const R& x) {
        h(p, p) = x;
        result.orbital_energies(p) = x;
        if (result.unrestricted) {
            result.unrestricted->orbital_energies_beta(p) = x;
        }
    }
    void couple(Index p, Index q, const R& x) { h(p, q) = h(q, p) = x; }
    // Adds x to (p i|i q) and its equivalents: -x in f_pq of the spins that occupy
    // i, also -x in f_ii of those that occupy p if p = q. The Coulomb part is zero.
    void exchange(Index p, Index q, Index i, const R& x) {
        const auto add = [&](Index a, Index b, Index c, Index d) {
            eri[static_cast<std::size_t>(a + n * (b + n * (c + n * d)))] = x;
        };
        for (const auto& [a, b] : {std::pair{p, i}, std::pair{i, p}}) {
            for (const auto& [c, d] : {std::pair{q, i}, std::pair{i, q}}) {
                add(a, b, c, d);
                add(c, d, a, b);
            }
        }
    }
    // The energies of UHF are the diagonal elements of the Fock matrices.
    void settle() {
        auto& u = result.unrestricted.value();
        const auto f =
            scf::spin_fock<R>(problem(), options.method, u.density_alpha, u.density_beta, false);
        for (Index p = 0; p < n; ++p) {
            result.orbital_energies(p) = f.alpha(p, p);
            u.orbital_energies_beta(p) = f.beta(p, p);
        }
    }
    // One species for each entry of `dimensions`, numbered along the orbitals; the
    // sum is n. With `same` all are copies of one species.
    void label(const std::vector<Index>& dimensions, bool same = false) {
        std::vector<scf::OrbitalLabel> labels;
        adapted.blocks.clear();
        Index offset = 0, copy = 0;
        for (const Index d : dimensions) {
            if (!same || copy == 0) {
                adapted.blocks.push_back({"", d, 1, offset, false, symmetry::AxialSpecies{}});
            }
            for (Index row = 0; row < d; ++row) {
                labels.push_back({adapted.blocks.size() - 1, same ? copy : 0, row});
            }
            ++copy;
            offset += d;
        }
        check(offset == n, "handmade labels");
        if (same) {
            adapted.blocks[0].copies = copy;
        }
        result.labels[0] = labels;
        if (result.unrestricted) {
            result.labels[1] = labels;
        }
    }
};

// Three alpha electrons in three coupled orbitals. With x near the largest number the scale of
// the reduction limit is NaN, and the defect is the rounding of x: far above the limit that a
// scale of one would give.
template <RealScalar R> Handmade<R> coupled_levels(const R& x) {
    Handmade<R> m(3, 3, 0, scf::Method::rohf);
    m.level(0, -x);
    m.level(1, x);
    m.level(2, R(0));
    m.couple(0, 1, x / R(4));
    m.couple(1, 2, x / R(8));
    return m;
}

} // namespace mahoqc::cc::test

#endif
