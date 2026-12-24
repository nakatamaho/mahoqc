#ifndef MAHOQC_CC_SRC_SOLVER_HPP
#define MAHOQC_CC_SRC_SOLVER_HPP

// The iteration and its DIIS for any form of the amplitudes. Private to cc and
// its tests. See docs/design/cc.md, "Solver" and "Forms of the amplitudes".
//
// A form is all that the iteration knows about the amplitudes:
//
//   Index size() const                  number of unique amplitudes
//   void for_each(action) const         action(Position), index = 0, 1, ...
//   void for_each_denominator(action)   action(Position, Real), CC-EQ-023
//   Real product(x, y) const            CC-EQ-022 for x and y that map a Position
//                                       to a number
//   void complete(Amplitudes&) const    the other elements from the unique ones

#include "memory.hpp"

#include "mahoqc/cc/solver.hpp"
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/scf/extrapolation.hpp"

#include <algorithm>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace mahoqc::cc::detail {

// A unique amplitude: its number, and its place in Amplitudes.
struct Position {
    Index index;
    bool single;
    Spin sigma, tau; // equal for a single
    Index offset;    // from the first element of the block
};

template <typename Scalar> Scalar& element(Amplitudes<Scalar>& t, const Position& p) {
    return (p.single ? t.singles(p.sigma).data() : t.doubles(p.sigma, p.tau).data())[p.offset];
}
template <typename Scalar> const Scalar& element(const Amplitudes<Scalar>& t, const Position& p) {
    return (p.single ? t.singles(p.sigma).data() : t.doubles(p.sigma, p.tau).data())[p.offset];
}

// The form of CC-EQ-012: all singles, the doubles a < b, i < j of equal spins and
// all doubles of unlike spins. It refers to the energies of the space.
template <RealScalar Real> class SpinBlocks {
  public:
    explicit SpinBlocks(const ReferenceSpace<Real>& space) : space_(&space) {
        require(!space.closed_shell, "cc solver: a reference with both spins is needed");
        for (const auto& s : space.spins) {
            const auto [o, v] = s.counts();
            require(s.energies.size() == o + v, "cc solver: number of orbital energies");
        }
        walk([this](const Position&, const auto&) { ++size_; });
    }

    Index size() const noexcept { return size_; }

    template <typename Action> void for_each(Action&& action) const {
        walk([&](const Position& p, const auto&) { action(p); });
    }
    template <typename Action> void for_each_denominator(Action&& action) const {
        walk([&](const Position& p, const auto& denominator) { action(p, Real(denominator())); });
    }
    template <typename X, typename Y> Real product(X&& x, Y&& y) const {
        Real sum(0);
        for_each([&](const Position& p) { sum += Real(x(p)) * Real(y(p)); });
        return sum;
    }
    void complete(Amplitudes<Real>& t) const {
        for (const Spin s : {Spin::alpha, Spin::beta}) {
            const auto [o, v] = t.counts(s);
            for (Index j = 0; j < o; ++j) {
                for (Index i = 0; i < j; ++i) {
                    const auto ij = t.pair(s, s, i, j), ji = t.pair(s, s, j, i);
                    for (Index b = 0; b < v; ++b) {
                        for (Index a = 0; a < b; ++a) {
                            const Real x = ij(a, b);
                            ji(b, a) = x;
                            ij(b, a) = ji(a, b) = Real(-x);
                        }
                    }
                }
            }
        }
    }

  private:
    template <typename Action> void walk(Action&& action) const {
        using enum Spin;
        Index index = 0;
        for (const Spin s : {alpha, beta}) {
            const auto [o, v] = space_->spin(s).counts();
            for (Index i = 0; i < o; ++i) {
                for (Index a = 0; a < v; ++a) {
                    action(Position{index++, true, s, s, a + v * i},
                           [&]() -> Real { return -gap(s, i, a); });
                }
            }
        }
        for (const auto& [s, u] :
             {std::pair{alpha, alpha}, std::pair{beta, beta}, std::pair{alpha, beta}}) {
            const auto [os, vs] = space_->spin(s).counts();
            const auto [ou, vu] = space_->spin(u).counts();
            for (Index j = 0; j < ou; ++j) {
                for (Index i = 0; i < (s == u ? j : os); ++i) {
                    for (Index b = 0; b < vu; ++b) {
                        for (Index a = 0; a < (s == u ? b : vs); ++a) {
                            action(Position{index++, false, s, u, a + vs * (b + vu * (i + os * j))},
                                   [&]() -> Real { return -Real(gap(s, i, a) + gap(u, j, b)); });
                        }
                    }
                }
            }
        }
    }
    Real gap(Spin s, Index i, Index a) const {
        const auto& c = space_->spin(s);
        return Real(c.energies(c.counts().occupied + a) - c.energies(i));
    }

    const ReferenceSpace<Real>* space_;
    Index size_ = 0;
};

// The form of CC-EQ-018: all singles and the doubles with (a, i) >= (b, j), both
// pairs numbered a + v i. A double stands for itself and for its exchange
// t(b, a, j, i).
template <RealScalar Real> class ClosedShell {
  public:
    explicit ClosedShell(const ReferenceSpace<Real>& space)
        : space_(&space), o_(space.spin(Spin::alpha).counts().occupied),
          v_(space.spin(Spin::alpha).counts().virtuals), x_(o_ * v_) {
        require(space.closed_shell, "cc solver: a closed-shell reference is needed");
        require(space.spin(Spin::alpha).energies.size() == o_ + v_,
                "cc solver: number of orbital energies");
    }

    Index size() const noexcept { return x_ + x_ * (x_ + 1) / 2; }

    template <typename Action> void for_each(Action&& action) const {
        for (Index p = 0; p < x_; ++p) {
            action(single(p));
        }
        for (Index p = 0; p < x_; ++p) {
            for (Index q = 0; q <= p; ++q) {
                action(pair(p, q));
            }
        }
    }
    template <typename Action> void for_each_denominator(Action&& action) const {
        for (Index p = 0; p < x_; ++p) {
            action(single(p), Real(-gap(p)));
        }
        for (Index p = 0; p < x_; ++p) {
            for (Index q = 0; q <= p; ++q) {
                action(pair(p, q), Real(-Real(gap(p) + gap(q))));
            }
        }
    }
    // The last line of CC-EQ-022. The factors two are for both spins of a single,
    // and for a double with its exchange.
    template <typename X, typename Y> Real product(X&& x, Y&& y) const {
        Real singles(0), doubles(0), diagonal(0);
        for (Index p = 0; p < x_; ++p) {
            singles += Real(x(single(p))) * Real(y(single(p)));
        }
        for (Index p = 0; p < x_; ++p) {
            for (Index q = 0; q <= p; ++q) {
                // The same holes with the particles exchanged.
                const Index r = q % v_ + v_ * (p / v_), s = p % v_ + v_ * (q / v_);
                const Position at = pair(p, q);
                const Real other(y(r >= s ? pair(r, s) : pair(s, r)));
                (p == q ? diagonal : doubles) += Real(x(at)) * Real(Real(2) * Real(y(at)) - other);
            }
        }
        return Real(Real(2) * Real(singles + doubles) + diagonal);
    }
    void complete(Amplitudes<Real>& t) const {
        Real* const d = t.doubles(Spin::alpha, Spin::beta).data();
        for (Index p = 0; p < x_; ++p) {
            for (Index q = 0; q < p; ++q) {
                d[offset(q, p)] = d[offset(p, q)];
            }
        }
    }

  private:
    Index offset(Index p, Index q) const {
        return p % v_ + v_ * (q % v_ + v_ * (p / v_ + o_ * (q / v_)));
    }
    Position single(Index p) const { return {p, true, Spin::alpha, Spin::alpha, p}; }
    Position pair(Index p, Index q) const {
        return {x_ + p * (p + 1) / 2 + q, false, Spin::alpha, Spin::beta, offset(p, q)};
    }
    Real gap(Index p) const {
        const auto& e = space_->spin(Spin::alpha).energies;
        return Real(e(o_ + p % v_) - e(p / v_));
    }

    const ReferenceSpace<Real>* space_;
    Index o_, v_, x_;
};

template <RealScalar Real> void finite(const Real& x, const char* what) {
    if (!math::is_finite(x)) {
        throw Error(ErrorKind::numerical_failure, std::string("CCSD nonfinite ") + what);
    }
}

// Every excitation, with nonzero numerator or not. The limit of the doubles is
// formed only where there is one.
template <RealScalar Real, typename Form>
void check_denominators(const Form& form, const Real& gap_limit) {
    finite(gap_limit, "gap limit");
    if (gap_limit < Real(0)) {
        throw Error(ErrorKind::numerical_failure,
                    "CCSD gap limit " + format_decimal(gap_limit) + " is negative");
    }
    form.for_each_denominator([&](const Position& p, const Real& x) {
        const Real limit = p.single ? Real(-gap_limit) : Real(Real(-2) * gap_limit);
        finite(limit, "limit of the doubles denominators");
        if (!(x < limit) || !math::is_finite(x)) {
            const auto name = [](Spin s) { return s == Spin::alpha ? "alpha" : "beta"; };
            const std::string value = math::is_finite(x) ? format_decimal(x) : "nonfinite";
            throw Error(ErrorKind::numerical_failure,
                        std::string("CCSD ") + (p.single ? "singles" : "doubles") +
                            " denominator, " + name(p.sigma) +
                            (p.single ? "" : std::string(" ") + name(p.tau)) + ": " + value +
                            " must be below " + format_decimal(limit));
        }
    });
}

// The square root of CC-EQ-022. Entries are divided by the largest one, whose
// reciprocal need not be representable.
template <RealScalar Real, typename Form, typename Vector> Real norm(const Form& form, Vector&& x) {
    Real largest(0);
    form.for_each([&](const Position& p) {
        const Real size = math::abs(Real(x(p)));
        finite(size, "residual");
        largest = math::max(largest, size);
    });
    if (largest == Real(0)) {
        return largest;
    }
    const auto scaled = [&](const Position& p) -> Real { return x(p) / largest; };
    const Real result = largest * math::sqrt(Real(form.product(scaled, scaled)));
    finite(result, "residual norm");
    return result;
}

// Up to `limit` packed pairs (t + dt, dt). All storage is charged at once.
template <RealScalar Real, typename Form> class History {
  public:
    History(const Form& form, Index limit, Counter& counter)
        : form_(form), limit_(limit),
          values_(counter, detail::product(detail::product(2, limit), form.size())) {}

    Index size() const noexcept { return std::ssize(slots_); }

    // The pair made from t and its step; the oldest pair is dropped at the limit.
    void add(const Amplitudes<Real>& t, const Amplitudes<Real>& step) {
        Index slot = size();
        if (slot == limit_) {
            slot = slots_.front();
            slots_.erase(slots_.begin());
        } else {
            // The first slot that is free after rejections.
            for (slot = 0; std::ranges::find(slots_, slot) != slots_.end(); ++slot) {
            }
        }
        slots_.push_back(slot);
        Real* const plain = corrected(slot);
        Real* const change = error(slot);
        form_.for_each([&](const Position& p) {
            change[p.index] = element(step, p);
            plain[p.index] = Real(element(t, p) + element(step, p));
        });
    }

    // Writes the next amplitudes; the number of pairs used, 0 for the plain step.
    // A rejected system loses its oldest pair and is tried again.
    Index next(Amplitudes<Real>& t) {
        Index used = 0;
        while (size() > 1 && used == 0) {
            const Real scale = largest();
            if (scale == Real(0)) {
                slots_.erase(slots_.begin(), slots_.end() - 1);
            } else if (combined(scale, t)) {
                used = size();
            } else {
                slots_.erase(slots_.begin());
            }
        }
        if (used == 0) {
            const Real* const plain = corrected(slots_.back());
            form_.for_each([&](const Position& p) { element(t, p) = plain[p.index]; });
        }
        form_.complete(t);
        return used;
    }

  private:
    Real* corrected(Index slot) { return values_.data() + 2 * slot * form_.size(); }
    Real* error(Index slot) { return corrected(slot) + form_.size(); }

    Real largest() {
        Real most(0);
        for (const Index slot : slots_) {
            const Real* const change = error(slot);
            for (Index k = 0; k < form_.size(); ++k) {
                most = math::max(most, Real(math::abs(change[k])));
            }
        }
        return most;
    }
    // False if the system is rejected or the result, written into t, not finite.
    bool combined(const Real& scale, Amplitudes<Real>& t) {
        const Index n = size();
        linalg::Matrix<Real> gram(n, n);
        for (Index j = 0; j < n; ++j) {
            for (Index i = j; i < n; ++i) {
                const Real* const x = error(slots_[static_cast<std::size_t>(i)]);
                const Real* const y = error(slots_[static_cast<std::size_t>(j)]);
                gram(i, j) = gram(j, i) =
                    form_.product([&](const Position& p) -> Real { return x[p.index] / scale; },
                                  [&](const Position& p) -> Real { return y[p.index] / scale; });
            }
        }
        const Real e = scalar_traits<Real>::epsilon();
        const scf::Extrapolation<Real> system =
            scf::extrapolate<Real>(gram.view(), Real(64) * e, Real(8) * math::sqrt(e));
        if (system.status != scf::ExtrapolationStatus::accepted) {
            return false;
        }
        bool ok = true;
        form_.for_each([&](const Position& p) {
            Real sum(0);
            for (Index i = 0; i < n; ++i) {
                sum += system.coefficients(i) *
                       corrected(slots_[static_cast<std::size_t>(i)])[p.index];
            }
            ok = ok && math::is_finite(sum);
            element(t, p) = sum;
        });
        return ok;
    }

    const Form& form_;
    Index limit_;
    Array<Real> values_;
    std::vector<Index> slots_; // oldest first
};

// The rows and the memory of the last run, also of one that failed. For tests.
template <RealScalar Real> struct Trace {
    std::vector<SolverIteration<Real>> history;
    Index planned_bytes = 0, peak_bytes = 0;
};

template <RealScalar Real> void check_options(const SolverOptions<Real>& o) {
    for (const Real& x : {o.residual, o.energy_change}) {
        require(math::is_finite(x) && x > Real(0), "cc solver: a threshold is not positive");
    }
    require(o.max_iterations >= 2, "cc solver: at least two evaluations are needed");
    require(o.diis_size >= 0 && o.diis_size <= 8, "cc solver: diis_size is not in 0 to 8");
    require(o.memory_limit >= 0, "cc solver: the memory limit is negative");
}

// From t, which the caller sets to zero, to the amplitudes whose residual has
// been measured. evaluate(t, omega) overwrites omega and returns the energy. The
// caller has charged t and omega.
template <RealScalar Real, typename Form, typename Evaluate>
CorrelationEnergy<Real> iterate(const Form& form, Evaluate&& evaluate, const SolverOptions<Real>& o,
                                Amplitudes<Real>& t, Amplitudes<Real>& omega, Counter& counter,
                                std::vector<SolverIteration<Real>>& rows) {
    std::optional<History<Real, Form>> history;
    if (o.diis_size >= 2) {
        history.emplace(form, o.diis_size, counter);
    }
    Index pairs = 0;
    for (Index m = 1;; ++m) {
        const CorrelationEnergy<Real> energy = evaluate(std::as_const(t), omega);
        const Real total = energy.total();
        finite(total, "correlation energy");
        const Real residual =
            norm<Real>(form, [&](const Position& p) -> const Real& { return element(omega, p); });
        SolverIteration<Real> row{m, total, {}, residual, pairs};
        if (m > 1) {
            row.energy_change = Real(total - rows.back().correlation_energy);
            finite(*row.energy_change, "energy change");
        }
        rows.push_back(row);
        if (m > 1 && residual < o.residual && math::abs(*row.energy_change) < o.energy_change) {
            return energy;
        }
        if (m == o.max_iterations) {
            throw Error(ErrorKind::not_converged,
                        "CCSD did not converge after " + std::to_string(m) +
                            " evaluations: energy change " + format_decimal(*row.energy_change) +
                            " hartree, residual " + format_decimal(residual) + " hartree");
        }
        // CC-EQ-023 in the storage of omega.
        form.for_each_denominator([&](const Position& p, const Real& denominator) {
            Real& x = element(omega, p);
            x = Real(x / denominator);
            finite(x, "step");
            finite(Real(element(t, p) + x), "corrected amplitude");
        });
        if (history) {
            history->add(t, omega);
            pairs = history->next(t);
        } else {
            form.for_each([&](const Position& p) { element(t, p) += element(omega, p); });
            form.complete(t);
        }
    }
}

// solve() with its trace.
template <RealScalar Real>
Solution<Real> solve(const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
                     const SolverOptions<Real>& options, Trace<Real>& trace);

} // namespace mahoqc::cc::detail

#endif
