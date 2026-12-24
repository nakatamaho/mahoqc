#ifndef MAHOQC_CC_TESTS_SOLVER_MODEL_HPP
#define MAHOQC_CC_TESTS_SOLVER_MODEL_HPP

// Weakly coupled models for the solver, and helpers of its tests.

#include "../src/solver.hpp"
#include "problem.hpp"

#include "mahoqc/cc/ao_backend.hpp"
#include "mahoqc/core/decimal.hpp"

#include <algorithm>

namespace mahoqc::cc::test {

inline void fails(const std::function<void()>& action, ErrorKind kind, std::string_view message) {
    try {
        action();
    } catch (const Error& error) {
        check(error.kind() == kind &&
                  std::string_view(error.what()).find(message) != std::string_view::npos,
              std::string("another error: ") + error.what());
        return;
    }
    throw std::runtime_error("no error: " + std::string(message));
}

template <RealScalar Real> Real power_of_two(int k) {
    Real x(1);
    for (; k > 0; --k) {
        x *= Real(2);
    }
    for (; k < 0; ++k) {
        x /= Real(2);
    }
    return x;
}
template <RealScalar Real> bool near(const Real& x, const Real& y, const Real& limit) {
    return math::abs(Real(x - y)) <= limit;
}

// n orthonormal AO functions, which are the orbitals of both spins, with levels
// one hartree apart, repulsion integrals that are multiples of 1/256 and an f_ia
// that is not zero; with `stationary`, h cancels f_ia of both spins exactly, for
// which the numbers of electrons must agree. Every number is exact in binary32.
template <RealScalar Real> struct Chain {
    linalg::Matrix<Real> h;
    linalg::Tensor4<Real> w;
    AoBackend<Real> backend;
    ReferenceSpace<Real> space;

    Chain(Index n, Index electrons_a, Index electrons_b, bool stationary, std::uint32_t seed = 5)
        : Chain(Model<Real>(n, seed), electrons_a, electrons_b, stationary) {}
    Chain(linalg::Matrix<Real> one, linalg::Tensor4<Real> two, Index electrons_a, Index electrons_b)
        : h(std::move(one)), w(std::move(two)), backend(h.view(), span(w)),
          space(make(electrons_a, electrons_b)) {}
    Chain(const Chain&) = delete;
    Chain& operator=(const Chain&) = delete;

    static std::span<const Real> span(const linalg::Tensor4<Real>& t) {
        return {t.data(), static_cast<std::size_t>(t.size())};
    }

  private:
    Chain(Model<Real> m, Index a, Index b, bool stationary) : Chain(scaled(m), scaled(m.w), a, b) {
        if (stationary) {
            const Index o = a;
            check(a == b, "chain: stationary for equal spins only");
            for (Index i = 0; i < o; ++i) {
                for (Index p = o; p < h.rows(); ++p) {
                    const Real x = space.spins[0].fock(i, p);
                    h(i, p) -= x;
                    h(p, i) -= x;
                }
            }
            space = make(a, b);
        }
    }
    static linalg::Matrix<Real> scaled(const Model<Real>& m) {
        linalg::Matrix<Real> h(m.n, m.n);
        for (Index q = 0; q < m.n; ++q) {
            for (Index p = 0; p < m.n; ++p) {
                h(p, q) = m.h(p, q) / Real(32) + (p == q ? Real(static_cast<int>(p)) : Real(0));
            }
        }
        return h;
    }
    static linalg::Tensor4<Real> scaled(const linalg::Tensor4<Real>& from) {
        auto w = copy(from);
        for (Index k = 0; k < w.size(); ++k) {
            w.data()[k] /= Real(256);
        }
        return w;
    }
    ReferenceSpace<Real> make(Index a, Index b) const {
        const Index n = h.rows();
        ReferenceSpace<Real> r;
        const std::array<Index, 2> occupied{a, b};
        for (std::size_t s = 0; s < 2; ++s) {
            const Index o = occupied[s];
            auto& c = r.spins[s];
            c.occupied = linalg::Matrix<Real>(n, o);
            c.virtuals = linalg::Matrix<Real>(n, n - o);
            c.frozen_density = linalg::Matrix<Real>(n, n);
            for (Index p = 0; p < n; ++p) {
                (p < o ? c.occupied(p, p) : c.virtuals(p, p - o)) = Real(1);
            }
        }
        complete(r, h, backend, Real(0));
        return r;
    }
};

template <RealScalar Real>
Real largest_difference(const Amplitudes<Real>& a, const Amplitudes<Real>& b) {
    Real most(0);
    compare(a, b, [&](const char*, const Real& x, const Real& y) {
        most = math::max(most, Real(math::abs(Real(x - y))));
    });
    return most;
}

// The rows of one converged run by themselves: numbering, DIIS pairs that the
// history can hold, finite numbers, and a stop at the first row that meets both
// thresholds. Nothing is assumed about another run.
template <RealScalar Real>
void check_history(const Solution<Real>& s, const SolverOptions<Real>& o, const std::string& what) {
    const Index rows = std::ssize(s.history);
    check(rows > 3 && rows <= o.max_iterations, what + ": number of rows");
    for (Index m = 0; m < rows; ++m) {
        const auto& row = s.history[static_cast<std::size_t>(m)];
        const std::string at = what + ", row " + std::to_string(m + 1);
        check(row.iteration == m + 1, at + ": number");
        // One pair is a plain step and is reported as 0.
        check(row.diis_pairs == 0 ||
                  (row.diis_pairs >= 2 && row.diis_pairs <= std::min(m, o.diis_size)),
              at + ": " + std::to_string(row.diis_pairs) + " DIIS pairs");
        check(math::is_finite(row.correlation_energy) && math::is_finite(row.residual) &&
                  row.residual >= Real(0),
              at + ": numbers");
        check(row.energy_change.has_value() == (m > 0), at + ": energy change");
        const bool stop =
            m > 0 && row.residual < o.residual && math::abs(*row.energy_change) < o.energy_change;
        check(stop == (m + 1 == rows), at + ": stopping rule");
    }
    check(s.history.back().correlation_energy == s.energy.total(), what + ": energy of the stop");
}

// Two runs, row by row as far as both go.
template <RealScalar Real> struct Aligned {
    Real residual{0}, energy{0}; // largest differences of the compared rows
    Index rows = 0;              // compared
    Index pairs_differ = 0;      // the first row with other DIIS pairs, 0 for none

    Aligned(const Solution<Real>& a, const Solution<Real>& b, Index most)
        : rows(std::min({most, Index{std::ssize(a.history)}, Index{std::ssize(b.history)}})) {
        for (Index m = 0; m < rows; ++m) {
            const auto &x = a.history[static_cast<std::size_t>(m)],
                       &y = b.history[static_cast<std::size_t>(m)];
            residual = math::max(residual, Real(math::abs(Real(x.residual - y.residual))));
            energy = math::max(energy,
                               Real(math::abs(Real(x.correlation_energy - y.correlation_energy))));
            if (pairs_differ == 0 && x.diis_pairs != y.diis_pairs) {
                pairs_differ = m + 1;
            }
        }
    }
};

// The rows of two forms of one calculation. Without DIIS and with three vectors
// they are compared over the whole length. With eight, rounding may decide whether
// a nearly dependent system is accepted: only the first two rows, which hold no
// extrapolation, are compared, and the rest is returned for a report.
template <RealScalar Real>
Aligned<Real> compare_histories(const Solution<Real>& a, const Solution<Real>& b,
                                const SolverOptions<Real>& o, const Real& limit,
                                const std::string& what) {
    check_history(a, o, what + " (closed shell)");
    check_history(b, o, what + " (spin blocks)");
    const Aligned<Real> all(a, b, o.max_iterations);
    const bool stable = o.diis_size <= 3;
    if (stable) {
        check(a.history.size() == b.history.size(), what + ": numbers of rows");
        check(all.pairs_differ == 0, what + ": DIIS pairs");
    }
    const Aligned<Real> tested = stable ? all : Aligned<Real>(a, b, 2);
    check(tested.residual <= limit && tested.energy <= limit,
          what + ": history, " + std::to_string(tested.rows) + " rows, residual off by " +
              format_decimal(tested.residual) + ", energy off by " + format_decimal(tested.energy));
    return all;
}

} // namespace mahoqc::cc::test

#endif
