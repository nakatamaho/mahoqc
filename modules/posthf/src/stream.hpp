#pragma once
#include "slices.hpp"
#include <functional>

namespace mahoqc::posthf::detail {
enum class Task { aa, bb, ab };
struct Blocks {
    Mp2BatchPlan plan{};
    Index candidates{}, forbidden{}, transformed{};
};

// Borrowed only during the callback. Equal-species swaps use the same
// rectangle. Both leaves use identical hole lists, including a clipped tail.
template <RealScalar R> struct Leaves {
    Task task;
    Quartet key;
    const PairBlock<R>& first;
    const PairBlock<R>* second;

    template <class Visit> void tuples(Visit visit) const {
        const auto& axes = first.axes;
        const std::size_t ni = axes[0].size(), nj = axes[2].size();
        for (std::size_t i = 0; i < ni; ++i) {
            auto domain = [&](const PairBlock<R>& direct, const PairBlock<R>& other) {
                const Columns as = direct.axes[1], bs = direct.axes[3];
                for (std::size_t j = 0; j < nj; ++j) {
                    if (task != Task::ab && axes[0][i] >= axes[2][j])
                        continue;
                    for (std::size_t a = 0; a < as.size(); ++a)
                        for (std::size_t b = 0; b < bs.size(); ++b) {
                            if (task != Task::ab && as[a] >= bs[b])
                                continue;
                            const R& value = direct.values[i + ni * (a + as.size() * (j + nj * b))];
                            const R* exchange =
                                task == Task::ab
                                    ? nullptr
                                    : &other.values[i + ni * (b + bs.size() * (j + nj * a))];
                            visit(axes[0][i], as[a], axes[2][j], bs[b], value, exchange);
                        }
                }
            };
            domain(first, second ? *second : first);
            if (second)
                domain(*second, first);
        }
    }
};

template <RealScalar R> struct StreamVisitor {
    std::function<void(const Leaves<R>&)> leaves;
    std::function<void(Task, const PairBlock<R>&)> edge{};
};

// The least sufficient limit of `stream` in bytes; zero for no work.
template <RealScalar R>
Index least_bytes(const SpinSlices<R>& alpha, const SpinSlices<R>* beta, Ranks<R>& ranks);

// Null beta means RHF reuse. The visitor must not retain any borrowed storage.
template <RealScalar R>
Blocks stream(std::span<const R> eri, const SpinSlices<R>& alpha, const SpinSlices<R>* beta,
              Ranks<R>& ranks, Payload& payload, const StreamVisitor<R>& visit);
} // namespace mahoqc::posthf::detail
