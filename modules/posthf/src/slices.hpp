#pragma once
#include "mahoqc/scf/scf.hpp"
#include "rank.hpp"

namespace mahoqc::posthf::detail {
using Groups = std::map<std::size_t, std::vector<Index>>;
template <RealScalar R> struct SpinSlices {
    linalg::Matrix<R> coefficients;
    Groups holes, particles;
};

// Use the same result/labels for both spins of RHF. The caller supplies
// the successful solve's ordered columns and the selected frozen IDs.
template <RealScalar R>
SpinSlices<R> slices(linalg::ConstMatrixView<R> overlap, const linalg::Matrix<R>& c, Index occupied,
                     Columns frozen, const symmetry::Adaptation<R>* adapted,
                     std::span<const scf::OrbitalLabel> labels);
} // namespace mahoqc::posthf::detail
