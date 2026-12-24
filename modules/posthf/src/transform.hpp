#ifndef MAHOQC_POSTHF_TRANSFORM_HPP
#define MAHOQC_POSTHF_TRANSFORM_HPP

#include "mahoqc/core/scalar.hpp"
#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/posthf/mp2.hpp"
#include "mahoqc/posthf/transform.hpp"

#include <algorithm>
#include <array>
#include <iterator>
#include <memory>
#include <span>
#include <vector>

namespace mahoqc::posthf::detail {

using Columns = std::span<const Index>;
using Axes = std::array<Columns, 4>;

Index memory_bytes(Index mib);
Index product(Index a, Index b);
Index add(Index a, Index b);

// Shared by all live prefixes. The owner must outlive the blocks.
struct Payload {
    Index limit;
    Index live{};
    Index peak{};
};

template <RealScalar Real> struct PairBlock {
    struct Release {
        Payload* payload;
        Index bytes;
        void operator()(Real* data) const noexcept {
            delete[] data;
            payload->live -= bytes;
        }
    };

    Axes axes;
    Index depth;
    std::unique_ptr<Real[], Release> values;
    Index size;
};

// Inputs, column lists and the transform (which owns the AO identity list)
// must stay alive and unchanged through the last use of their blocks.
enum class TransformUse { mp2, active };

template <RealScalar Real> class Transform {
  public:
    Transform(std::span<const Real> eri, linalg::ConstMatrixView<Real> sigma,
              linalg::ConstMatrixView<Real> tau, TransformUse use = TransformUse::mp2);

    PairBlock<Real> first(Payload& payload, Columns holes) const;

    // Requires an intact, live, not moved-from depth 1–3 prefix produced by
    // this transform for this task. Never borrow across tasks or transforms,
    // even at equal K. Keep the payload live and the transform, AO data,
    // spin views and backing storage, and column lists alive and unchanged
    // through the last use of the blocks.
    PairBlock<Real> next(const PairBlock<Real>& parent, Columns columns) const;

    // One unbranched rectangle, in chemist's order. The visitor borrows all
    // four concurrent blocks; it must not retain them between batches.
    template <typename Visit>
    Mp2BatchPlan rectangle(Payload& payload, Axes ids, Visit visit) const {
        const Mp2BatchPlan plan = plan_rectangle(ids, payload.limit);
        if (!plan.batch_width) {
            return plan;
        }
        Columns remaining = ids[0];
        while (!remaining.empty()) {
            const Index width = std::min(plan.batch_width, std::ssize(remaining));
            const auto count = static_cast<std::size_t>(width);
            const auto one = first(payload, remaining.first(count));
            const auto two = next(one, ids[2]);
            const auto three = next(two, ids[1]);
            const auto four = next(three, ids[3]);
            visit(one, two, three, four);
            remaining = remaining.subspan(count);
        }
        return plan;
    }

  private:
    Mp2BatchPlan plan_rectangle(Axes ids, Index limit) const;
    PairBlock<Real> quarter(Payload& payload, std::span<const Real> input, Axes axes, Index depth,
                            Columns columns) const;

    std::span<const Real> eri_;
    linalg::ConstMatrixView<Real> sigma_, tau_;
    TransformUse use_;
    std::vector<Index> ao_;
};

// transform_active with its limit in bytes, after its checks of the dimensions
// and of the range of the limit.
template <RealScalar Real>
ActiveIntegrals<Real> active_integrals(const scf::ScfProblem<Real>& problem,
                                       linalg::ConstMatrixView<Real> columns, Index limit);

} // namespace mahoqc::posthf::detail

#endif
