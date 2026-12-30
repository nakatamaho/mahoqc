#ifndef MAHOQC_CC_GRADIENT_PLAN_HPP
#define MAHOQC_CC_GRADIENT_PLAN_HPP

// The memory of every phase of a coupled-cluster gradient, before the first of them. See
// docs/design/cc-gradients.md, "Memory plan".

#include "mahoqc/cc/gradient_reference.hpp"
#include "mahoqc/posthf/pair_density.hpp"

#include <array>
#include <span>
#include <string_view>

namespace mahoqc::cc {

enum class GradientModel { ccsd, ccsd_t };

// Bytes of the arrays of rank three and four, the amplitudes, the history and the matrices of
// each phase; zero for one that has no work. The phases follow each other in this order.
struct GradientPlan {
    Index amplitudes = 0, triples = 0, multipliers = 0, residual_check = 0, densities = 0,
          response = 0, contraction = 0, order_two = 0;

    struct Phase {
        std::string_view name;
        Index bytes;
    };
    std::array<Phase, 8> phases() const;
    Phase largest() const; // the first one of equal phases
};

// `order` is that of the density matrices that follow, 1 or 2; `shells` are those of the
// contraction and `diis_size` that of both iterations, 0 to 8. Nothing is reserved.
//
// Errors: another order or size, shells that do not fit to the reference, internal_error; a
// number of bytes that is not representable, unsupported.
template <RealScalar Real>
GradientPlan plan_gradient(const GradientReference<Real>& reference, GradientModel model,
                           Index order, std::span<const posthf::ShellRange> shells,
                           Index diis_size);

// A limit in bytes below the largest phase is invalid_input at cc.memory_mib, with this phase.
void require_memory(const GradientPlan& plan, Index limit);

} // namespace mahoqc::cc

#endif
