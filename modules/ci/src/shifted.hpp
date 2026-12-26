#ifndef MAHOQC_CI_SHIFTED_HPP
#define MAHOQC_CI_SHIFTED_HPP

#include "mahoqc/ci/hamiltonian.hpp"

namespace mahoqc::ci::detail {
template <RealScalar Scalar>
void apply_shifted(const CiSpace&, const Replacements&, const ActiveHamiltonian<Scalar>&,
                   linalg::ConstVectorView<Scalar>, linalg::VectorView<Scalar>,
                   const typename scalar_traits<Scalar>::real_type& shift);
} // namespace mahoqc::ci::detail
#endif
