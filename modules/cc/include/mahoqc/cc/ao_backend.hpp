#ifndef MAHOQC_CC_AO_BACKEND_HPP
#define MAHOQC_CC_AO_BACKEND_HPP

// The contractions over the resident AO integrals. See docs/design/cc.md, "AO
// backend".

#include "mahoqc/cc/contraction.hpp"
#include "mahoqc/core/scalar.hpp"

#include <span>

namespace mahoqc::cc {

// `one_body` and `eri` are referred to, not copied; they must outlive the
// backend. `eri` is the unpacked M2 tensor (mu nu|lambda kappa), mu fastest,
// with the eightfold permutation symmetry of real functions, which is used and
// not tested.
template <RealScalar Real> class AoBackend final : public ContractionBackend<Real> {
  public:
    // Pairs contracted together in pair_ladder.
    static constexpr Index ladder_batch = 32;

    AoBackend(linalg::ConstMatrixView<Real> one_body, std::span<const Real> eri);

  private:
    using View = linalg::ConstMatrixView<Real>;
    using Shapes = typename ContractionBackend<Real>::Shapes;

    Index fock_elements() const override;
    void form_fock(View density_alpha, View density_beta, linalg::MatrixView<Real> fock_alpha,
                   linalg::MatrixView<Real> fock_beta, std::span<Real> work) const override;
    Index block_elements(const Shapes& k) const override;
    void form_block(Spin sigma, Spin tau, const std::array<Coefficient<Real>, 4>& k,
                    std::span<Real> result, std::span<Real> work) const override;
    Index ladder_elements(const LadderShape& s) const override;
    void stream_ladder(const LadderRequest<Real>& request,
                       const std::function<void(const PairProjection<Real>&)>& consumer,
                       std::span<Real> work) const override;
    Index slice_elements(Index b, Index d, Index c) const override;
    void form_slice(Spin sigma, Spin tau, View b, View d, View c, View hole, std::span<Real> result,
                    std::span<Real> work) const override;

    // A free index of a transformation: its coefficients and the distance of
    // its neighbours in the result.
    struct Axis {
        View matrix;
        Index stride;
    };
    void transform_hole(View hole, Axis x, Axis y, Axis partner, Real* result,
                        std::span<Real> work) const;

    View h_;
    std::span<const Real> eri_;
};

} // namespace mahoqc::cc

#endif
