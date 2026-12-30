#ifndef MAHOQC_CC_CONTRACTION_HPP
#define MAHOQC_CC_CONTRACTION_HPP

// The contractions with the interaction that coupled cluster asks for. See
// docs/design/cc.md, "Contraction interface", and docs/design/cc-gradients.md,
// "Backend operations". No operation returns the
// interaction in the AO basis or a block with more than two virtual-like
// indices, except the slice of one hole.
//
// Rules of every operation:
//   - A violated precondition is an Error of kind internal_error, thrown here,
//     for every backend, before the backend is called.
//   - The caller supplies the results, which are overwritten, and a workspace of
//     at least the number of elements stated by the matching *_workspace
//     function. That number depends on shapes only, so that it can be planned.
//     A backend holds no other array that grows with the problem.
//   - Results, workspace and inputs must not share memory; inputs may.
//   - Nothing is tested for overflow of the scalar type; the caller tests what
//     it receives.

#include "mahoqc/cc/amplitudes.hpp"

#include <algorithm>
#include <array>
#include <functional>
#include <limits>
#include <span>

namespace mahoqc::cc {

// The class of the free index of a coefficient matrix, whatever was mixed into
// its columns.
enum class IndexClass { hole, particle };

// AO rows, one column per orbital.
template <typename Scalar> struct Coefficient {
    linalg::ConstMatrixView<Scalar> matrix;
    IndexClass tag;
};

struct ColumnShape {
    Index columns;
    IndexClass tag;
};

// The two views, holes and particles, of the projecting coefficients of a spin.
template <typename Scalar> struct ProjectionColumns {
    Coefficient<Scalar> holes, particles;
};

// The sizes of a ladder request: number of pairs, columns of R1 and R2, and
// columns of the holes and particles of L1 and L2.
struct LadderShape {
    Index pairs;
    Index right_1, right_2;
    Index holes_1, particles_1;
    Index holes_2, particles_2;
};

// Q(p, q) of CC-EQ-035 for one pair, p from L1 and q from L2. The views are
// valid until the consumer returns.
template <typename Scalar> struct PairProjection {
    Index pair;
    linalg::ConstMatrixView<Scalar> particle_particle, particle_hole, hole_particle, hole_hole;
};

template <typename Scalar> struct LadderRequest {
    Spin sigma, tau; // of the first and the second electron
    Index pairs;
    // The amplitudes T(c, d) of pair 0 to pairs - 1, columns of R1 by columns
    // of R2. Called in ascending order, once per pair.
    std::function<linalg::ConstMatrixView<Scalar>(Index)> amplitudes;
    Coefficient<Scalar> right_1, right_2;     // particles
    ProjectionColumns<Scalar> left_1, left_2; // conjugated by the backend

    LadderShape shape() const {
        return {pairs,
                right_1.matrix.columns(),
                right_2.matrix.columns(),
                left_1.holes.matrix.columns(),
                left_1.particles.matrix.columns(),
                left_2.holes.matrix.columns(),
                left_2.particles.matrix.columns()};
    }
};

// The four indices p, q, r, s of a weight of CCG-EQ-033, and the place of the one
// that is given one value at a time.
struct FreeRowShape {
    std::array<ColumnShape, 4> columns;
    std::size_t outer;            // 0 to 3, a hole
    bool three_particles = false; // only for the weights of the triples
};

template <typename Scalar> struct FreeRowRequest {
    Spin sigma, tau;                       // of (mu nu| and |lambda kappa)
    ColumnShape free;                      // p, the columns of the result
    Coefficient<Scalar> nu, lambda, kappa; // C2, C3 and C4 of CCG-EQ-033
    std::size_t outer;                     // 0 to 3 for p, q, r, s: a hole
    // w(p; q, r, s) for one value of the outer index, the three others in this
    // order, the first one fastest. Called once for each value, ascending; the
    // numbers must stay until the next call.
    std::function<std::span<const Scalar>(Index)> weight;
    bool three_particles = false; // only for the weights of the triples

    FreeRowShape shape() const {
        return {{{free,
                  {nu.matrix.columns(), nu.tag},
                  {lambda.matrix.columns(), lambda.tag},
                  {kappa.matrix.columns(), kappa.tag}}},
                outer,
                three_particles};
    }
};

namespace detail {

inline void require(bool ok, const char* message) {
    if (!ok) {
        throw Error(ErrorKind::internal_error, message);
    }
}

// Sizes beyond Index violate the contract: the AO tensor, which is larger than
// any array of coupled cluster, could not have been indexed.
inline Index product(Index a, Index b) {
    require(a >= 0 && b >= 0, "cc: a size is negative");
    require(a == 0 || b <= std::numeric_limits<Index>::max() / a, "cc: a size exceeds Index");
    return a * b;
}
inline Index sum(Index a, Index b) {
    require(a >= 0 && b >= 0, "cc: a size is negative");
    require(b <= std::numeric_limits<Index>::max() - a, "cc: a size exceeds Index");
    return a + b;
}

} // namespace detail

// A one-body operator and an interaction over one AO basis, kept for the
// lifetime of the backend. The spins of an operation name the electrons; an
// interaction that does not depend on spin ignores them.
template <typename Scalar> class ContractionBackend {
  public:
    using View = linalg::ConstMatrixView<Scalar>;
    using Shapes = std::array<ColumnShape, 4>;

    virtual ~ContractionBackend() = default;
    ContractionBackend(const ContractionBackend&) = delete;
    ContractionBackend& operator=(const ContractionBackend&) = delete;

    Index basis_size() const noexcept { return n_; }

    // CC-EQ-006: the matrices of both spins over the AO basis. The densities
    // D(nu, mu) need not be symmetric or Hermitian and contain the frozen
    // orbitals of their spin.
    Index fock_workspace() const { return fock_elements(); }
    void fock(View density_alpha, View density_beta, linalg::MatrixView<Scalar> fock_alpha,
              linalg::MatrixView<Scalar> fock_beta, std::span<Scalar> workspace) const {
        for (const View& m : {density_alpha, density_beta, View(fock_alpha), View(fock_beta)}) {
            detail::require(m.rows() == n_ && m.columns() == n_, "cc fock: matrix shape");
        }
        form_fock(density_alpha, density_beta, fock_alpha, fock_beta,
                  reserve(workspace, fock_workspace()));
    }

    // CCG-EQ-035: fock without the one-body operator, for matrices that need not be
    // symmetric. They are given as densities are: the element (kappa, lambda) is
    // B(lambda, kappa), lambda being the creation index. The workspace is that of fock.
    void two_electron(View b_alpha, View b_beta, linalg::MatrixView<Scalar> phi_alpha,
                      linalg::MatrixView<Scalar> phi_beta, std::span<Scalar> workspace) const {
        for (const View& m : {b_alpha, b_beta, View(phi_alpha), View(phi_beta)}) {
            detail::require(m.rows() == n_ && m.columns() == n_, "cc two_electron: matrix shape");
        }
        form_two_electron(b_alpha, b_beta, phi_alpha, phi_beta,
                          reserve(workspace, fock_workspace()));
    }

    // CCG-EQ-033, the transpose of block: result(mu, p) is the sum over nu, lambda,
    // kappa and q, r, s of (mu nu|lambda kappa) C2(nu, q) C3*(lambda, r) C4(kappa, s)
    // w(p; q, r, s). At most two of the four indices are particles, three where the
    // request says so. If one of them has no value, the result is zero and the
    // weight is not asked for.
    Index free_row_workspace(const FreeRowShape& shape) const {
        return free_row_size(shape) == 0 ? 0 : free_row_elements(shape);
    }
    void free_row(const FreeRowRequest<Scalar>& request, linalg::MatrixView<Scalar> result,
                  std::span<Scalar> workspace) const {
        for (const auto* c : {&request.nu, &request.lambda, &request.kappa}) {
            shape(*c); // the AO basis
        }
        detail::require(static_cast<bool>(request.weight), "cc free_row: a function is missing");
        const FreeRowShape shapes = request.shape();
        const Index size = free_row_size(shapes);
        detail::require(result.rows() == n_ && result.columns() == request.free.columns,
                        "cc free_row: shape of the result");
        const auto work = reserve(workspace, free_row_workspace(shapes));
        for (Index p = 0; p < result.columns(); ++p) {
            for (Index mu = 0; mu < n_; ++mu) {
                result(mu, p) = Scalar(0);
            }
        }
        if (size > 0) {
            add_free_row(request, result, work);
        }
    }

    // result(p, q, r, s), p fastest: the sum over the AO functions of
    // K1*(mu, p) K2(nu, q) K3*(lambda, r) K4(kappa, s) (mu nu|lambda kappa), K1
    // and K2 of spin sigma, K3 and K4 of spin tau. At most two particles.
    Index block_workspace(const Shapes& k) const {
        return block_size(k) == 0 ? 0 : block_elements(k);
    }
    void block(Spin sigma, Spin tau, const Coefficient<Scalar>& k1, const Coefficient<Scalar>& k2,
               const Coefficient<Scalar>& k3, const Coefficient<Scalar>& k4,
               std::span<Scalar> result, std::span<Scalar> workspace) const {
        const Shapes shapes{shape(k1), shape(k2), shape(k3), shape(k4)};
        const Index size = block_size(shapes);
        detail::require(std::ssize(result) == size, "cc block: size of the result");
        const auto work = reserve(workspace, block_workspace(shapes));
        if (size > 0) {
            form_block(sigma, tau, {k1, k2, k3, k4}, result, work);
        }
    }

    // CC-EQ-035: the four projections of every pair, one pair at a time and in
    // ascending order, through one buffer. Without a pair the consumer is not
    // called; empty classes give empty or zero views.
    Index pair_ladder_workspace(const LadderShape& s) const {
        for (const Index size :
             {s.pairs, s.right_1, s.right_2, s.holes_1, s.particles_1, s.holes_2, s.particles_2}) {
            detail::require(size >= 0, "cc pair_ladder: a size is negative");
        }
        return s.pairs == 0 ? 0 : ladder_elements(s);
    }
    void pair_ladder(const LadderRequest<Scalar>& request,
                     const std::function<void(const PairProjection<Scalar>&)>& consumer,
                     std::span<Scalar> workspace) const {
        using enum IndexClass;
        const auto& [holes_1, particles_1] = request.left_1;
        const auto& [holes_2, particles_2] = request.left_2;
        for (const auto* c : {&request.right_1, &request.right_2, &particles_1, &particles_2}) {
            detail::require(shape(*c).tag == particle, "cc pair_ladder: a particle tag is needed");
        }
        for (const auto* c : {&holes_1, &holes_2}) {
            detail::require(shape(*c).tag == hole, "cc pair_ladder: a hole tag is needed");
        }
        detail::require(request.amplitudes && consumer, "cc pair_ladder: a function is missing");
        const auto work = reserve(workspace, pair_ladder_workspace(request.shape()));
        if (request.pairs > 0) {
            stream_ladder(request, consumer, work);
        }
    }

    // result(b, d, c), b fastest: (b d|c k) for one column k of `holes`; B and D
    // of spin sigma, C and the hole of spin tau; B and C conjugated.
    Index hole_slice_workspace(Index b, Index d, Index c) const {
        return detail::product(detail::product(b, d), c) == 0 ? 0 : slice_elements(b, d, c);
    }
    void hole_slice(Spin sigma, Spin tau, const Coefficient<Scalar>& b,
                    const Coefficient<Scalar>& d, const Coefficient<Scalar>& c,
                    const Coefficient<Scalar>& holes, Index k, std::span<Scalar> result,
                    std::span<Scalar> workspace) const {
        using enum IndexClass;
        const ColumnShape sb = shape(b), sd = shape(d), sc = shape(c), sk = shape(holes);
        detail::require(sb.tag == particle && sd.tag == particle && sc.tag == particle,
                        "cc hole_slice: three particle tags are needed");
        detail::require(sk.tag == hole, "cc hole_slice: a hole tag is needed");
        detail::require(k >= 0 && k < sk.columns, "cc hole_slice: the hole is out of range");
        const Index size = detail::product(detail::product(sb.columns, sd.columns), sc.columns);
        detail::require(std::ssize(result) == size, "cc hole_slice: size of the result");
        const auto work =
            reserve(workspace, hole_slice_workspace(sb.columns, sd.columns, sc.columns));
        if (size > 0) {
            form_slice(sigma, tau, b.matrix, d.matrix, c.matrix, holes.matrix.block(0, k, n_, 1),
                       result, work);
        }
    }

  protected:
    explicit ContractionBackend(Index basis_size) : n_(basis_size) {
        detail::require(basis_size > 0, "cc: a backend needs an AO basis");
    }

    // The amplitudes of a pair, with their shape verified.
    static View amplitudes_of(const LadderRequest<Scalar>& request, Index pair) {
        const View t = request.amplitudes(pair);
        detail::require(t.rows() == request.right_1.matrix.columns() &&
                            t.columns() == request.right_2.matrix.columns(),
                        "cc pair_ladder: shape of the amplitudes");
        return t;
    }

    // The weights of one value of the outer index, with their number verified.
    static std::span<const Scalar> weight_of(const FreeRowRequest<Scalar>& request, Index value) {
        Index size = 1;
        const FreeRowShape s = request.shape();
        for (std::size_t slot = 0; slot < s.columns.size(); ++slot) {
            size *= slot == s.outer ? 1 : s.columns[slot].columns;
        }
        const std::span<const Scalar> w = request.weight(value);
        detail::require(std::ssize(w) == size, "cc free_row: size of the weight");
        return w;
    }

  private:
    // The arguments are verified, `work` has exactly the stated size, and no
    // block, slice or list of pairs is empty.
    virtual Index fock_elements() const = 0;
    virtual void form_fock(View density_alpha, View density_beta,
                           linalg::MatrixView<Scalar> fock_alpha,
                           linalg::MatrixView<Scalar> fock_beta, std::span<Scalar> work) const = 0;
    virtual void form_two_electron(View b_alpha, View b_beta, linalg::MatrixView<Scalar> phi_alpha,
                                   linalg::MatrixView<Scalar> phi_beta,
                                   std::span<Scalar> work) const = 0;
    virtual Index free_row_elements(const FreeRowShape& shape) const = 0;
    // The result is zero on entry.
    virtual void add_free_row(const FreeRowRequest<Scalar>& request,
                              linalg::MatrixView<Scalar> result, std::span<Scalar> work) const = 0;
    virtual Index block_elements(const Shapes& k) const = 0;
    virtual void form_block(Spin sigma, Spin tau, const std::array<Coefficient<Scalar>, 4>& k,
                            std::span<Scalar> result, std::span<Scalar> work) const = 0;
    virtual Index ladder_elements(const LadderShape& s) const = 0;
    virtual void stream_ladder(const LadderRequest<Scalar>& request,
                               const std::function<void(const PairProjection<Scalar>&)>& consumer,
                               std::span<Scalar> work) const = 0;
    virtual Index slice_elements(Index b, Index d, Index c) const = 0;
    virtual void form_slice(Spin sigma, Spin tau, View b, View d, View c, View hole,
                            std::span<Scalar> result, std::span<Scalar> work) const = 0;

    ColumnShape shape(const Coefficient<Scalar>& c) const {
        detail::require(c.matrix.rows() == n_, "cc: a coefficient matrix has another AO basis");
        return {c.matrix.columns(), c.tag};
    }
    static Index block_size(const Shapes& k) {
        const auto particles = std::ranges::count(k, IndexClass::particle, &ColumnShape::tag);
        detail::require(particles <= 2, "cc block: more than two particle tags");
        return elements(k);
    }
    static Index free_row_size(const FreeRowShape& s) {
        detail::require(s.outer < s.columns.size(), "cc free_row: the outer index is out of range");
        detail::require(s.columns[s.outer].tag == IndexClass::hole,
                        "cc free_row: the outer index needs a hole tag");
        const auto particles =
            std::ranges::count(s.columns, IndexClass::particle, &ColumnShape::tag);
        detail::require(particles <= (s.three_particles ? 3 : 2),
                        "cc free_row: more particle tags than allowed");
        return elements(s.columns);
    }
    static Index elements(const Shapes& k) {
        Index size = 1;
        for (const ColumnShape& s : k) {
            size = detail::product(size, s.columns);
        }
        return size;
    }
    static std::span<Scalar> reserve(std::span<Scalar> workspace, Index elements) {
        detail::require(std::ssize(workspace) >= elements, "cc: the workspace is too small");
        return workspace.first(static_cast<std::size_t>(elements));
    }

    Index n_;
};

} // namespace mahoqc::cc

#endif
