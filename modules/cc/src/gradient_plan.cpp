#include "mahoqc/cc/gradient_plan.hpp"

#include "triples_gradient.hpp"

#include "mahoqc/posthf/density_matrices.hpp"

#include <algorithm>
#include <string>
#include <type_traits>

namespace mahoqc::cc {
namespace {

using detail::product, detail::sum;

struct Request {
    detail::GradientSizes sizes;
    Index diis_size;
    WeightStorage storage;
    bool triples;
};

// All phases but the matrix of order two, in elements.
GradientPlan elements(const Request& r, std::span<const posthf::ShellRange> shells) {
    using namespace detail;
    const auto& [n, alpha, beta, closed] = r.sizes;
    const auto ccsd = [&](Index pairs) {
        return closed ? plan_closed_shell(n, alpha, pairs)
                      : plan_spin_blocks(n, alpha, beta, pairs);
    };
    const Index weights =
        r.triples ? triples_weight_elements(closed, alpha, beta, r.storage) : Index{0};
    const bool source = weights > 0;
    const Index x = product(alpha.occupied, alpha.virtuals),
                y = closed ? 0 : product(beta.occupied, beta.virtuals);
    const Index lambda = sum(sum(x, y), sum(product(x, x), sum(product(y, y), product(x, y))));
    GradientPlan plan;
    plan.amplitudes = ccsd(r.diis_size).bytes(1);
    if (source) {
        plan.triples = closed ? plan_triples_gradient_closed_shell(n, alpha, r.storage)
                              : plan_triples_gradient_spin_blocks(n, alpha, beta, r.storage);
    }
    plan.multipliers = sum(plan_multipliers(r.sizes, r.diis_size, source), weights);
    plan.residual_check = sum(ccsd(0).bytes(1), sum(lambda, weights));
    plan.densities = sum(plan_densities(r.sizes, source), weights);
    plan.response = sum(plan_response(r.sizes), weights);
    plan.contraction = sum(plan_contraction(r.sizes, shells, source), weights);
    return plan;
}

// `packed`: the bytes of the matrix of order two, `size` those of an element.
GradientPlan bytes(const Request& r, std::span<const posthf::ShellRange> shells, bool excitation,
                   Index order, Index retained, Index packed, Index size) {
    const Index n = r.sizes.n;
    GradientPlan plan;
    if (excitation) {
        plan = elements(r, shells);
    }
    if (order == 2) {
        const Index weights =
            r.triples ? detail::triples_weight_elements(r.sizes.closed_shell, r.sizes.alpha,
                                                        r.sizes.beta, r.storage)
                      : Index{0};
        const Index filling = excitation ? sum(detail::plan_filling(r.sizes), weights) : Index{0},
                    checks = product(product(n, n), sum(n, retained));
        plan.order_two = std::max(filling, checks);
    }
    for (Index* const phase :
         {&plan.amplitudes, &plan.triples, &plan.multipliers, &plan.residual_check, &plan.densities,
          &plan.response, &plan.contraction, &plan.order_two}) {
        *phase = product(*phase, size);
    }
    plan.order_two = sum(plan.order_two, packed);
    return plan;
}

} // namespace

std::array<GradientPlan::Phase, 8> GradientPlan::phases() const {
    return {{{"amplitudes", amplitudes},
             {"triples", triples},
             {"multipliers", multipliers},
             {"residual-check", residual_check},
             {"densities", densities},
             {"response", response},
             {"contraction", contraction},
             {"order-two", order_two}}};
}
GradientPlan::Phase GradientPlan::largest() const {
    return std::ranges::max(phases(), {}, &Phase::bytes);
}

template <RealScalar Real>
GradientPlan plan_gradient(const GradientReference<Real>& reference, GradientModel model,
                           Index order, std::span<const posthf::ShellRange> shells,
                           Index diis_size) {
    using detail::require;
    require(order == 1 || order == 2, "cc gradient: density matrices of another order");
    require(diis_size >= 0 && diis_size <= 8, "cc gradient: diis_size is not in 0 to 8");
    const ReferenceSpace<Real>& space = reference.active.space;
    require(!reference.full.spins.empty(), "cc gradient: a reference without orbitals");
    const auto& orbitals = reference.full.spins.front().coefficients;
    const Index n = space.spin(Spin::alpha).occupied.rows();
    require(orbitals.rows() == n, "cc gradient: two references of different size");
    detail::check_shells(shells, n);
    const OrbitalCounts alpha = space.spin(Spin::alpha).counts(),
                        beta = space.spin(Spin::beta).counts();
    const auto works = [](const OrbitalCounts& c) { return c.occupied > 0 && c.virtuals > 0; };
    const Request request{{n, alpha, beta, space.closed_shell},
                          diis_size,
                          order == 2 ? WeightStorage::full : WeightStorage::averaged,
                          model == GradientModel::ccsd_t};
    const Index packed =
        order == 2 ? posthf::plan_mp2_order_two<Real>(reference.full).density_bytes : Index{0};
    try {
        return bytes(request, shells, works(alpha) || works(beta), order, orbitals.columns(),
                     packed, detail::element_bytes<Real>());
    } catch (const Error& error) {
        // Everything else has been tested: a size beyond Index.
        if (error.kind() != ErrorKind::internal_error) {
            throw;
        }
        throw Error(ErrorKind::unsupported, "CC gradient: a memory plan is not representable");
    }
}

void require_memory(const GradientPlan& plan, Index limit) {
    const auto [name, bytes] = plan.largest();
    if (limit < bytes) {
        throw Error(ErrorKind::invalid_input,
                    "CC " + std::string(name) + " phase needs " + std::to_string(bytes) +
                        " bytes and the limit is " + std::to_string(limit),
                    "cc.memory_mib");
    }
}

#define MAHOQC_CC_GRADIENT_PLAN(Real)                                                              \
    template GradientPlan plan_gradient(const GradientReference<Real>&, GradientModel, Index,      \
                                        std::span<const posthf::ShellRange>, Index);

MAHOQC_CC_GRADIENT_PLAN(std::type_identity_t<Binary32>)
MAHOQC_CC_GRADIENT_PLAN(std::type_identity_t<Binary64>)
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_CC_GRADIENT_PLAN(std::type_identity_t<Binary128>)
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_CC_GRADIENT_PLAN(std::type_identity_t<MultiPrecision>)
#endif

} // namespace mahoqc::cc
