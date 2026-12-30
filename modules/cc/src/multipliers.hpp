#ifndef MAHOQC_CC_SRC_MULTIPLIERS_HPP
#define MAHOQC_CC_SRC_MULTIPLIERS_HPP

// The multiplier equations at fixed amplitudes. Everything that does not depend on the
// multipliers is made once. Private to cc and its tests. See docs/design/cc-gradients.md,
// "Multipliers".

#include "connected.hpp"
#include "dressing.hpp"

#include "mahoqc/cc/multipliers.hpp"

#include <memory>

namespace mahoqc::cc::detail {

template <RealScalar Real> class MultiplierEquations {
  public:
    virtual ~MultiplierEquations() = default;
    MultiplierEquations(const MultiplierEquations&) = delete;
    MultiplierEquations& operator=(const MultiplierEquations&) = delete;

    // eta with its exact symmetry; `source` null or added. The arguments fit to the space.
    void evaluate(const Amplitudes<Real>& lambda, const Amplitudes<Real>* source,
                  Amplitudes<Real>& eta) {
        start(source, eta);
        add_to(lambda, eta);
        kernel::finite(eta, "multiplier residual");
    }

  protected:
    MultiplierEquations() = default;

  private:
    // Adds everything but the source and gives eta its symmetry exactly.
    virtual void add_to(const Amplitudes<Real>& lambda, Amplitudes<Real>& eta) = 0;

    static void start(const Amplitudes<Real>* source, Amplitudes<Real>& eta) {
        const auto set = [source](const Real* from, Index size, Real* to) {
            source != nullptr ? void(std::copy_n(from, size, to))
                              : void(std::fill_n(to, size, Real(0)));
        };
        for (std::size_t s = 0; s < (eta.closed_shell() ? 1U : 2U); ++s) {
            const Spin spin = kernel::spins[s];
            auto& to = eta.singles(spin);
            set(source != nullptr ? source->singles(spin).data() : nullptr,
                to.rows() * to.columns(), to.data());
        }
        for (const auto& [s, u] : kernel::held_pairs) {
            if (!eta.closed_shell() || s != u) {
                auto& to = eta.doubles(s, u);
                set(source != nullptr ? source->doubles(s, u).data() : nullptr, to.size(),
                    to.data());
            }
        }
    }
};

// Both refer to their arguments. The caller has charged `space` and `t`.
template <RealScalar Real>
std::unique_ptr<MultiplierEquations<Real>>
spin_block_multipliers(const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
                       const Amplitudes<Real>& t, Counter& counter);
template <RealScalar Real>
std::unique_ptr<MultiplierEquations<Real>>
closed_shell_multipliers(const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
                         const Amplitudes<Real>& t, Counter& counter);

// solve_multipliers() with its rows, also of a run that failed. For tests.
template <RealScalar Real>
Multipliers<Real>
solve_multipliers(const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
                  const Amplitudes<Real>& t, const std::type_identity_t<Amplitudes<Real>>* source,
                  const MultiplierOptions<Real>& options, Index held_bytes,
                  std::vector<MultiplierIteration<Real>>& rows);

} // namespace mahoqc::cc::detail

#endif
