#ifndef MAHOQC_CC_AMPLITUDES_HPP
#define MAHOQC_CC_AMPLITUDES_HPP

// Singles and doubles amplitudes. The order of the indices is defined in
// docs/design/cc.md, "Amplitudes".

#include "mahoqc/core/error.hpp"
#include "mahoqc/core/index.hpp"
#include "mahoqc/core/scalar_traits.hpp"
#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/linalg/tensor4.hpp"

#include <array>
#include <cstddef>
#include <limits>

namespace mahoqc::cc {

enum class Spin { alpha, beta };

// The active occupied and virtual orbitals of one spin.
struct OrbitalCounts {
    Index occupied, virtuals;
};

// Either the blocks of CC-EQ-012 (singles of both spins, doubles alpha-alpha,
// beta-beta and alpha-beta, every block in full) or the one closed-shell set of
// CC-EQ-018, whose doubles are those of the alpha-beta block. All zero when
// created. It can be moved, not copied; an object that was moved from can only be
// assigned to or destroyed.
template <typename Scalar> class Amplitudes {
  public:
    // Spin blocks. A negative count, or a number of elements beyond the range
    // of Index, is an Error of kind internal_error, before anything is allocated.
    Amplitudes(OrbitalCounts alpha, OrbitalCounts beta) : counts_{checked(alpha), checked(beta)} {
        doubles_[0] = tensor(alpha, alpha);
        doubles_[1] = tensor(beta, beta);
        doubles_[2] = tensor(alpha, beta);
        singles_[0] = {alpha.virtuals, alpha.occupied};
        singles_[1] = {beta.virtuals, beta.occupied};
    }

    // The closed-shell set. That form is for real orbitals only.
    explicit Amplitudes(OrbitalCounts spatial)
        requires(!scalar_traits<Scalar>::is_complex)
        : closed_shell_(true), counts_{checked(spatial), spatial} {
        doubles_[2] = tensor(spatial, spatial);
        singles_[0] = {spatial.virtuals, spatial.occupied};
    }

    bool closed_shell() const noexcept { return closed_shell_; }
    OrbitalCounts counts(Spin spin) const noexcept { return counts_[position(spin)]; }

    // In the closed-shell form both spins name the same matrix.
    linalg::Matrix<Scalar>& singles(Spin spin) noexcept { return singles_[held(spin)]; }
    const linalg::Matrix<Scalar>& singles(Spin spin) const noexcept { return singles_[held(spin)]; }

    // (beta, alpha), and an equal-spin block of the closed-shell form, are not
    // held: internal_error.
    linalg::Tensor4<Scalar>& doubles(Spin sigma, Spin tau) { return doubles_[held(sigma, tau)]; }
    const linalg::Tensor4<Scalar>& doubles(Spin sigma, Spin tau) const {
        return doubles_[held(sigma, tau)];
    }

    // The matrix (a, b) of the holes i of spin sigma and j of spin tau.
    linalg::MatrixView<Scalar> pair(Spin sigma, Spin tau, Index i, Index j) {
        return pair_of<Scalar>(doubles(sigma, tau), i, j);
    }
    linalg::ConstMatrixView<Scalar> pair(Spin sigma, Spin tau, Index i, Index j) const {
        return pair_of<const Scalar>(doubles(sigma, tau), i, j);
    }

  private:
    // x = o v and x^2 are within the range of Index for this spin. The product of
    // the x of both spins is at most the larger square.
    static OrbitalCounts checked(OrbitalCounts c) {
        constexpr Index largest = std::numeric_limits<Index>::max();
        const auto [o, v] = c;
        if (o < 0 || v < 0) {
            throw Error(ErrorKind::internal_error, "cc: a number of orbitals is negative");
        }
        if (o > 0 && v > 0 && (v > largest / o || o * v > largest / (o * v))) {
            throw Error(ErrorKind::internal_error, "cc: the number of amplitudes exceeds Index");
        }
        return c;
    }
    static std::size_t position(Spin spin) noexcept { return spin == Spin::alpha ? 0 : 1; }
    std::size_t held(Spin spin) const noexcept { return closed_shell_ ? 0 : position(spin); }
    std::size_t held(Spin sigma, Spin tau) const {
        if (sigma != tau ? sigma != Spin::alpha : closed_shell_) {
            throw Error(ErrorKind::internal_error, "cc: this block of doubles is not held");
        }
        return sigma != tau ? 2 : position(sigma);
    }
    static linalg::Tensor4<Scalar> tensor(OrbitalCounts first, OrbitalCounts second) {
        return {first.virtuals, second.virtuals, first.occupied, second.occupied};
    }
    template <typename Element, typename Tensor>
    static linalg::BasicMatrixView<Element> pair_of(Tensor& t, Index i, Index j) {
        if (i < 0 || i >= t.dimension(2) || j < 0 || j >= t.dimension(3)) {
            throw Error(ErrorKind::internal_error, "cc: a hole of a pair is out of range");
        }
        const Index rows = t.dimension(0), columns = t.dimension(1);
        Element* first = t.data();
        if (t.size() > 0) {
            first += rows * columns * (i + t.dimension(2) * j);
        }
        return {first, rows, columns, rows > 0 ? rows : 1};
    }

    bool closed_shell_ = false;
    std::array<OrbitalCounts, 2> counts_;
    std::array<linalg::Matrix<Scalar>, 2> singles_;
    std::array<linalg::Tensor4<Scalar>, 3> doubles_;
};

} // namespace mahoqc::cc

#endif
