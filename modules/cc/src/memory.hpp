#ifndef MAHOQC_CC_MEMORY_HPP
#define MAHOQC_CC_MEMORY_HPP

// The plan and the counter of docs/design/cc.md, "Memory". Private to cc.

#include "mahoqc/cc/contraction.hpp"
#include "mahoqc/core/stored_bytes.hpp"
#include "mahoqc/linalg/vector.hpp"
#include "mahoqc/posthf/pair_density.hpp"

#include <array>
#include <span>
#include <utility>

namespace mahoqc::cc::detail {

template <typename Scalar> Index element_bytes() {
    using Real = typename scalar_traits<Scalar>::real_type;
    return stored_bytes<Real>() * (scalar_traits<Scalar>::is_complex ? 2 : 1);
}

// Numbers of elements of CCSD. A size beyond Index is an Error of kind
// internal_error, as for every other size of cc.
struct CcsdPlan {
    Index arrays;  // live for the whole iteration, without the history
    Index history; // of these, the DIIS history; zero for diis_size below 2
    Index phase;   // the largest of the three phases

    // The whole plan in bytes.
    Index bytes(Index element) const;
};

// `n` AO functions; n is not less than the number of orbitals of a spin.
CcsdPlan plan_spin_blocks(Index n, OrbitalCounts alpha, OrbitalCounts beta, Index diis_size);
CcsdPlan plan_closed_shell(Index n, OrbitalCounts spatial, Index diis_size);

// Numbers of elements of the triples, which follow CCSD; zero without a triple.
Index plan_triples_spin_blocks(Index n, OrbitalCounts alpha, OrbitalCounts beta);
Index plan_triples_closed_shell(Index n, OrbitalCounts spatial);

// Numbers of elements of the phases of a gradient, docs/design/cc-gradients.md, "Memory
// plan", without what other owners hold beside them. Closed shell: alpha alone counts.
struct GradientSizes {
    Index n;
    OrbitalCounts alpha, beta;
    bool closed_shell;
};
Index plan_multipliers(const GradientSizes& sizes, Index diis_size, bool with_source);
// The connected blocks are part of it. With the triples the slices of their weights are too,
// but the weights themselves are not.
Index plan_densities(const GradientSizes& sizes, bool with_triples);
// t, lambda and the held blocks of c, which every phase after the multipliers has.
Index plan_response(const GradientSizes& sizes);
// Without the weights of the triples; `with_triples` counts the step that needs them. The
// shells cover the n functions.
Index plan_contraction(const GradientSizes& sizes, std::span<const posthf::ShellRange> shells,
                       bool with_triples);
// The step that fills the matrix of order two, without the matrix and the weights.
Index plan_filling(const GradientSizes& sizes);
// The shells follow each other and cover n functions; otherwise internal_error.
void check_shells(std::span<const posthf::ShellRange> shells, Index n);

// The bytes of all live arrays. Every charged array is made through it.
class Counter {
  public:
    // A plan above the limit, both in bytes, is an Error of kind invalid_input.
    Counter(Index plan, Index limit);
    Counter(const Counter&) = delete;
    Counter& operator=(const Counter&) = delete;

    Index plan() const noexcept { return plan_; }
    Index live() const noexcept { return live_; }
    Index peak() const noexcept { return peak_; }

    // Bytes that are held until this object is destroyed. The counter must
    // outlive it.
    class Charge {
      public:
        Charge() noexcept = default;
        Charge(Counter& counter, Index bytes);
        Charge(Charge&& other) noexcept
            : counter_(std::exchange(other.counter_, nullptr)), bytes_(other.bytes_) {}
        Charge& operator=(Charge&& other) noexcept {
            std::swap(counter_, other.counter_);
            std::swap(bytes_, other.bytes_);
            return *this;
        }
        ~Charge() {
            if (counter_ != nullptr) {
                counter_->live_ -= bytes_;
            }
        }

      private:
        Counter* counter_ = nullptr;
        Index bytes_ = 0;
    };

  private:
    Index plan_, live_ = 0, peak_ = 0;
};

// An array of zeros. It is charged before it is allocated; exceeding the plan is
// an Error of kind internal_error.
template <typename Scalar> class Array {
  public:
    Array(Counter& counter, Index elements)
        : charge_(counter, product(elements, element_bytes<Scalar>())), values_(elements) {}

    Scalar* data() noexcept { return values_.data(); }
    const Scalar* data() const noexcept { return values_.data(); }
    Index size() const noexcept { return values_.size(); }
    std::span<Scalar> span() noexcept {
        return {values_.data(), static_cast<std::size_t>(values_.size())};
    }
    std::span<const Scalar> span() const noexcept {
        return {values_.data(), static_cast<std::size_t>(values_.size())};
    }

  private:
    Counter::Charge charge_;
    linalg::Vector<Scalar> values_;
};

} // namespace mahoqc::cc::detail

#endif
