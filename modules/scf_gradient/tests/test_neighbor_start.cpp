// The length of the DIIS history (docs/design/scf.md, "Length of the history") in whole SCF runs.
// pairs, oh: from the orbitals of a neighboring point, carried as in an optimization. A
// displacement of every coordinate turns the axis or the plane of the nuclei, so that rotations
// take part which the start from the core Hamiltonian leaves out by symmetry.
// stretched: from the core Hamiltonian, where a long history far from the solution ends in another
// state or does not converge. Usage: test_neighbor_start pairs|oh|stretched binary|256|512
#include "gradient_molecule.hpp"

#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/linalg/backend_control.hpp"

#include <algorithm>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using namespace mahoqc;
using scf_gradient::test::Point;
using scf_gradient::test::Positions;
using scf_gradient::test::Recipe;

void check(bool ok, const std::string& what) {
    if (!ok)
        throw std::runtime_error(what);
}

// A molecule at given positions, without an SCF.
template <RealScalar R> struct Place {
    system::Molecule<R> molecule;
    basis::BasisSet<R> set;
    integrals::IntegralSet<R> data;
    scf::ScfProblem<R> problem;
    scf::ScfOptions<R> options = scf::default_options<R>();

    Place(const Recipe& r, const Positions<R>& where)
        : molecule(Point<R>::molecule_of(r, where)), set(Point<R>::basis_of(molecule, r)),
          data(Point<R>::integrals_of(molecule, set, r.kind)),
          problem{data.one_electron.overlap,
                  data.one_electron.kinetic_energy,
                  data.one_electron.nuclear_attraction,
                  {data.electron_repulsion.data(),
                   static_cast<std::size_t>(data.electron_repulsion.size())},
                  {k(), k(), k(), k()},
                  molecule.electron_counts().alpha,
                  molecule.electron_counts().beta,
                  system::nuclear_repulsion_energy(molecule)} {
        options.method = r.method;
        check(options.max_iterations == 200, "not the default limit of the steps");
    }
    Place(const Place&) = delete;
    Place& operator=(const Place&) = delete;

  private:
    Index k() const { return data.one_electron.overlap.rows(); }
};

template <RealScalar R> struct Neighbors {
    Place<R> center, moved;
    scf::ScfResult<R> carried; // at the moved point, from the orbitals of the center

    explicit Neighbors(const Recipe& r)
        : center(r, scf_gradient::test::positions<R>(r)), moved(r, displaced(r)),
          carried(scf::solve<R>(moved.problem, moved.options, guess())) {}

    // A hundredth of a bohr times multiples of 1/8, no two of one nucleus alike.
    static Positions<R> displaced(const Recipe& r) {
        auto where = scf_gradient::test::positions<R>(r);
        const std::array<int, 9> eighths{5, -3, 7, 2, 6, -4, -7, 1, 3};
        for (std::size_t i = 0; i < 3 * where.size(); ++i)
            where[i / 3][i % 3] += R(eighths[i]) / R(800);
        return where;
    }
    scf::ScfGuess<R> guess() const {
        const auto reduction =
            scf::reduce_overlap<R>(moved.problem.overlap, moved.options.overlap_eigenvalue);
        const auto at_moved = [&](const linalg::Matrix<R>& all, Index occupied) {
            linalg::Matrix<R> c(all.rows(), occupied);
            for (Index j = 0; j < occupied; ++j)
                for (Index i = 0; i < all.rows(); ++i)
                    c(i, j) = all(i, j);
            return scf_gradient::carry_orbitals<R>(c, moved.data.one_electron.overlap,
                                                   reduction.x, Index(0));
        };
        const auto from = scf::solve<R>(center.problem, center.options);
        scf::ScfGuess<R> out{at_moved(from.coefficients, from.n_alpha)};
        out.beta = at_moved(from.unrestricted->coefficients_beta, from.n_beta);
        return out;
    }
};

// 2^-36 hartree, the default threshold of the orbital gradient in binary64 to a few of its
// spacings; written here and not taken from the program.
template <RealScalar R> R gate() { return R(1) / R(68719476736); }

struct Counts {
    Index steps = 0, largest = 0, below = 0; // below: steps below the gate that extrapolate
};
// Every step stores one pair. The limit is `most` below the gate and 8 above it; the oldest pairs
// leave until it holds.
template <RealScalar R>
Counts follow(const std::vector<scf::Iteration<R>>& rows, Index most, const std::string& name) {
    Counts out{std::ssize(rows)};
    Index held = 0;
    for (Index i = 0; i + 1 < std::ssize(rows); ++i) {
        const auto& row = rows[static_cast<std::size_t>(i)];
        const bool below = row.max_residual < gate<R>();
        const Index evicted = std::max(Index(0), held + 1 - (below ? most : 8));
        check(row.diis_evicted == evicted &&
                  row.diis_vectors + row.diis_pruned == held + 1 - evicted,
              name + ": pairs of step " + std::to_string(i + 1));
        held = row.diis_vectors;
        out.largest = std::max(out.largest, held);
        out.below += below;
    }
    std::cout << name << ": " << out.steps << " steps, " << out.below
              << " extrapolations below the gate, at most " << out.largest << " pairs\n";
    return out;
}

// NH2 excites more rotations than eight pairs can hold. With 512 bits the history grows to the
// largest number of pairs and the oldest leave; with fewer bits the run ends before.
template <RealScalar R> void limit(Index most) {
    const Neighbors<R> n(scf_gradient::test::amidogen(scf::Method::uhf));
    const std::string name = "NH2 " + std::string(scalar_traits<R>::name);
    const Counts counts = follow(n.carried.history, most, name);
    if (most == 8 || scalar_traits<R>::precision() > 256)
        check(counts.largest == most, name + ": largest number of pairs");
    else
        check(counts.largest > 8, name + ": never more than eight pairs");
}

// OH in 2Sigma+, a saddle point for the rotations that the displacement lets in. With 8 pairs this
// run took 117 steps with 256 bits and 222 with 512, more than the 200 that are allowed; ten
// rotations need eleven pairs. The energies of both starts show that it is one state.
template <RealScalar R> void hydroxyl() {
    const Neighbors<R> n(scf_gradient::test::hydroxyl(scf::Method::uhf));
    const auto fresh = scf::solve<R>(n.moved.problem, n.moved.options);
    const Index steps = follow(n.carried.history, 30, "OH").steps;
    check(steps < 50, "OH: " + std::to_string(steps) + " steps");
    // The error of an energy is of second order in the residuals, and what is left is rounding.
    check(math::abs(R(n.carried.total - fresh.total)) <=
              R(4096) * scalar_traits<R>::epsilon() * math::abs(n.carried.total),
          "OH: another state");
}

// Two hydrogen atoms far from the heavy one. With 30 pairs from the first step water ends 1e-3
// hartree higher, after 100 steps and more, and NH2 does not converge in 200.
template <RealScalar R> void stretched() {
    const auto far = [](const std::string& name, const std::string& element, const std::string& z,
                        const std::string& other, scf::Method method, Index open) {
        const std::vector<std::string> e{element, "H", "H"};
        return Recipe{name,
                      e,
                      {{"0", "0", "0"}, {"1.1", "0.01", z}, {"-1.2", "0.05", other}},
                      scf_gradient::test::small_shells(e),
                      method,
                      0,
                      open};
    };
    for (const Recipe& r : {far("water", "O", "4.2", "4.35", scf::Method::rhf, 0),
                            far("NH2", "N", "3.8", "3.95", scf::Method::uhf, 1)}) {
        const std::string name = r.name + " " + std::string(scalar_traits<R>::name);
        const Place<R> here(r, scf_gradient::test::positions<R>(r));
        const auto run = scf::solve<R>(here.problem, here.options);

        // The state is that of binary64, which has eight pairs. The other one is 1e-3 away.
        const Place<Binary64> narrow(r, scf_gradient::test::positions<Binary64>(r));
        const auto eight = scf::solve<Binary64>(narrow.problem, narrow.options);
        check(math::abs(R(run.total - math::convert<R>(eight.total))) < gate<R>(),
              name + ": another state than with eight pairs");
        const Counts counts = follow(run.history, 30, name);
        check(counts.largest > 8, name + ": never more than eight pairs");

        // With a threshold at the gate or above it there are eight pairs all the time, also in the
        // steps below the gate that the threshold of the energy asks for. Above the gate the two
        // runs are the same bit for bit.
        auto loose = here.options;
        loose.orbital_gradient = R(2) * gate<R>();
        const auto old = scf::solve<R>(here.problem, loose);
        Index most = 0, below = 0;
        for (const auto& row : old.history) {
            most = std::max(most, row.diis_vectors);
            below += row.diis_vectors > 0 && row.max_residual < gate<R>();
        }
        check(most == 8 && below > 1, name + ": eight pairs with a loose threshold");
        for (std::size_t i = 0;; ++i) {
            const auto &a = run.history.at(i), &b = old.history.at(i);
            check(a.total_energy == b.total_energy && a.max_residual == b.max_residual,
                  name + ": another path than with eight pairs, step " + std::to_string(i + 1));
            if (a.max_residual < gate<R>())
                break;
        }
    }
}
} // namespace

int main(int argc, char** argv) {
    try {
        const std::string mode = argc == 3 ? argv[1] : "", type = argc == 3 ? argv[2] : "";
        check(((mode == "pairs" || mode == "stretched") && type == "binary") ||
                  ((mode == "pairs" || mode == "oh" || mode == "stretched") &&
                   (type == "256" || type == "512")),
              "usage: test_neighbor_start pairs|oh|stretched binary|256|512, oh not with binary");
        establish_numerical_context({.mpfr_precision_bits = type == "512" ? 512 : 256});
        linalg::set_backend_threads(1);
        if (type == "binary") {
            if (mode == "pairs")
                limit<Binary64>(8);
#if defined(MAHOQC_ENABLE_BINARY128)
            if (mode == "pairs")
                limit<Binary128>(30);
            else
                stretched<Binary128>();
#endif
        } else {
#if defined(MAHOQC_ENABLE_MPFR)
            if (mode == "pairs")
                limit<MultiPrecision>(30);
            else if (mode == "oh")
                hydroxyl<MultiPrecision>();
            else
                stretched<MultiPrecision>();
#endif
        }
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
