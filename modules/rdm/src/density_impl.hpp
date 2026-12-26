#ifndef MAHOQC_RDM_SRC_DENSITY_IMPL_HPP
#define MAHOQC_RDM_SRC_DENSITY_IMPL_HPP

#include "mahoqc/rdm/density.hpp"

#include "scalar_operations.hpp"
#include "sizes.hpp"

#include <algorithm>
#include <utility>

namespace mahoqc::rdm {

namespace detail {

// A tuple sorted into canonical form: k_alpha increasing alpha orbitals, then
// the increasing beta orbitals.
struct SortedTuple {
    int sign = 1; // zero for a repeated index
    Index k_alpha = 0;
    Tuple orbitals{};
};

// Sorts the spin orbitals by exchanges of neighbours, each of which changes
// the sign (RDM-EQ-003). All alpha spin orbitals precede all beta ones.
inline SortedTuple sort_tuple(Index orbitals, std::span<const Index> spin_orbitals) {
    SortedTuple result;
    Tuple& sorted = result.orbitals;
    const std::size_t size = spin_orbitals.size();
    for (std::size_t i = 0; i < size; ++i) {
        const Index value = spin_orbitals[i];
        // value - orbitals does not overflow, unlike 2 * orbitals.
        require(value >= 0 && value - orbitals < orbitals, "a spin orbital is out of range");
        std::size_t place = i;
        while (place > 0 && sorted[place - 1] > value) {
            sorted[place] = sorted[place - 1];
            --place;
            result.sign = -result.sign;
        }
        sorted[place] = value;
        result.k_alpha += value < orbitals ? 1 : 0;
    }
    for (std::size_t i = 1; i < size; ++i) {
        if (sorted[i] == sorted[i - 1]) {
            result.sign = 0;
            return result;
        }
    }
    for (std::size_t i = static_cast<std::size_t>(result.k_alpha); i < size; ++i) {
        sorted[i] -= orbitals;
    }
    return result;
}

} // namespace detail

template <typename Scalar>
DensityMatrix<Scalar>::DensityMatrix(Index order, Index orbitals, Electrons electrons,
                                     std::span<const LabelCode> labels)
    : order_(order), orbitals_(orbitals), electrons_(electrons) {
    detail::require_order(order);
    detail::require_electrons(orbitals, electrons);
    detail::require(labels.empty() || static_cast<Index>(labels.size()) == orbitals,
                    "the number of labels differs from the number of orbitals");
    // The size is checked before anything is allocated.
    values_ = linalg::Vector<Scalar>(density_length(orbitals, order));
    labels_.assign(labels.begin(), labels.end());
    labels_.resize(static_cast<std::size_t>(orbitals), LabelCode{0});
    for (Index m = 0; m <= order; ++m) {
        const std::size_t entry = static_cast<std::size_t>(m);
        block_offsets_[entry] = block_offset(orbitals, order, m);
        alpha_tuples_[entry] = binomial(orbitals, m);
    }
    binomials_.reserve(static_cast<std::size_t>(orbitals * order));
    for (Index orbital = 0; orbital < orbitals; ++orbital) {
        for (Index place = 1; place <= order; ++place) {
            binomials_.push_back(binomial(orbital, place));
        }
    }
}

// The tables of a source are left as the constructor makes them for no orbitals:
// binomial(0, 0) = 1 is the only nonzero entry.
template <typename Scalar>
DensityMatrix<Scalar>::DensityMatrix(DensityMatrix&& other) noexcept
    : order_(other.order_), orbitals_(std::exchange(other.orbitals_, 0)),
      electrons_(std::exchange(other.electrons_, Electrons{})), labels_(std::move(other.labels_)),
      block_offsets_(other.block_offsets_), alpha_tuples_(other.alpha_tuples_),
      binomials_(std::move(other.binomials_)), values_(std::move(other.values_)) {
    other.labels_.clear();
    other.block_offsets_.fill(0);
    other.alpha_tuples_.fill(0);
    other.alpha_tuples_[0] = 1;
    other.binomials_.clear();
}

template <typename Scalar>
DensityMatrix<Scalar>& DensityMatrix<Scalar>::operator=(DensityMatrix&& other) noexcept {
    if (this != &other) {
        order_ = other.order_;
        orbitals_ = std::exchange(other.orbitals_, 0);
        electrons_ = std::exchange(other.electrons_, Electrons{});
        labels_ = std::move(other.labels_);
        other.labels_.clear();
        block_offsets_ = other.block_offsets_;
        other.block_offsets_.fill(0);
        alpha_tuples_ = other.alpha_tuples_;
        other.alpha_tuples_.fill(0);
        other.alpha_tuples_[0] = 1;
        binomials_ = std::move(other.binomials_);
        other.binomials_.clear();
        values_ = std::move(other.values_);
    }
    return *this;
}

template <typename Scalar>
Index DensityMatrix<Scalar>::position(std::span<const Index> tuple, Index k_alpha) const {
    Index alpha = 0;
    Index beta = 0;
    for (Index place = 0; place < order_; ++place) {
        const Index orbital = tuple[static_cast<std::size_t>(place)];
        const Index place_of_spin = place < k_alpha ? place : place - k_alpha;
        const Index term = binomials_[static_cast<std::size_t>(orbital * order_ + place_of_spin)];
        (place < k_alpha ? alpha : beta) += term;
    }
    return alpha + alpha_tuples_[static_cast<std::size_t>(k_alpha)] * beta;
}

template <typename Scalar>
linalg::VectorView<Scalar> DensityMatrix<Scalar>::block(Index k_alpha) & {
    const Index length = triangle_length(block_dimension(orbitals_, order_, k_alpha));
    Scalar* first =
        length == 0 ? values_.data() : values_.data() + block_offset(orbitals_, order_, k_alpha);
    return linalg::VectorView<Scalar>(first, length, 1);
}

template <typename Scalar>
linalg::ConstVectorView<Scalar> DensityMatrix<Scalar>::block(Index k_alpha) const& {
    const Index length = triangle_length(block_dimension(orbitals_, order_, k_alpha));
    const Scalar* first =
        length == 0 ? values_.data() : values_.data() + block_offset(orbitals_, order_, k_alpha);
    return linalg::ConstVectorView<Scalar>(first, length, 1);
}

template <typename Scalar>
Scalar DensityMatrix<Scalar>::element(std::span<const Index> upper,
                                      std::span<const Index> lower) const {
    detail::require(static_cast<Index>(upper.size()) == order_ &&
                        static_cast<Index>(lower.size()) == order_,
                    "an index tuple does not have the order of the matrix");
    const detail::SortedTuple row = detail::sort_tuple(orbitals_, upper);
    const detail::SortedTuple column = detail::sort_tuple(orbitals_, lower);
    if (row.sign * column.sign == 0 || row.k_alpha != column.k_alpha) {
        return Scalar(0);
    }
    // Every size below was checked by the constructor.
    const Index i = position(row.orbitals, row.k_alpha);
    const Index j = position(column.orbitals, column.k_alpha);
    const Index first = std::min(i, j);
    const Index second = std::max(i, j);
    Scalar value = values_(block_offsets_[static_cast<std::size_t>(row.k_alpha)] + first +
                           triangle_length(second));
    if (i > j) {
        value = detail::conjugate(value);
    }
    return row.sign == column.sign ? value : Scalar(-value);
}

template <typename Scalar>
TransitionMatrix<Scalar>::TransitionMatrix(Index orbitals, Electrons electrons)
    : orbitals_(orbitals), electrons_(electrons) {
    detail::require_electrons(orbitals, electrons);
    static_cast<void>(transition_length(orbitals));
    alpha_ = linalg::Matrix<Scalar>(orbitals, orbitals);
    beta_ = linalg::Matrix<Scalar>(orbitals, orbitals);
}

template <typename Scalar>
TransitionMatrix<Scalar>::TransitionMatrix(TransitionMatrix&& other) noexcept
    : orbitals_(std::exchange(other.orbitals_, 0)),
      electrons_(std::exchange(other.electrons_, Electrons{})), alpha_(std::move(other.alpha_)),
      beta_(std::move(other.beta_)) {}

template <typename Scalar>
TransitionMatrix<Scalar>& TransitionMatrix<Scalar>::operator=(TransitionMatrix&& other) noexcept {
    if (this != &other) {
        orbitals_ = std::exchange(other.orbitals_, 0);
        electrons_ = std::exchange(other.electrons_, Electrons{});
        alpha_ = std::move(other.alpha_);
        beta_ = std::move(other.beta_);
    }
    return *this;
}

template <typename Scalar>
Scalar TransitionMatrix<Scalar>::element(Index upper, Index lower) const {
    detail::require(upper >= 0 && upper - orbitals_ < orbitals_ && lower >= 0 &&
                        lower - orbitals_ < orbitals_,
                    "a spin orbital is out of range");
    const bool upper_alpha = upper < orbitals_;
    if (upper_alpha != (lower < orbitals_)) {
        return Scalar(0);
    }
    return upper_alpha ? alpha_(upper, lower) : beta_(upper - orbitals_, lower - orbitals_);
}

template <typename Scalar> Scalar TransitionMatrix<Scalar>::trace(Spin spin) const {
    const linalg::ConstMatrixView<Scalar> matrix = block(spin);
    Scalar total = Scalar(0);
    for (Index p = 0; p < orbitals_; ++p) {
        total += matrix(p, p);
    }
    return total;
}

} // namespace mahoqc::rdm

#endif
