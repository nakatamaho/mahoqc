#ifndef MAHOQC_SYSTEM_RIGID_MOTION_HPP
#define MAHOQC_SYSTEM_RIGID_MOTION_HPP

// The rigid-motion (translation and rotation) vectors of a geometry and their
// orthonormalization (M5 part C; docs/design/gradients.md, "Rigid-motion
// vectors in `system`", owner decision D2 and judge decision J2). With unit
// weights and the centroid as origin they are the external vectors of
// OPT-EQ-001 (docs/formulation/gradients/geometry-optimization.md); with
// weights sqrt(M_A) and the center of mass those of FRQ-EQ-003.
//
// `system` does not depend on `linalg`: a stacked 3 N_nuc vector is a
// std::vector<std::array<Real, 3>> with one element per nucleus in input
// order, and the orthonormalization is modified Gram-Schmidt applied twice
// on plain arrays, with no eigendecomposition. No new mathematics is
// introduced here.

#include "mahoqc/core/error.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/core/scalar_traits.hpp"

#include <array>
#include <cstddef>
#include <vector>

namespace mahoqc::system {

// A stacked vector of 3 N_nuc components: element A holds the x, y, z
// components of nucleus A.
template <RealScalar Real> using Stacked = std::vector<std::array<Real, 3>>;

// The six vectors t_x, t_y, t_z, w_x, w_y, w_z in this order:
// (t_iota)_A = c_A e_iota and (w_iota)_A = c_A e_iota x (R_A - o), with the
// per-nucleus weights c_A > 0 and the origin o given by the caller.
//
// Errors: no nucleus, a weight count different from the position count, or
// a weight that is not positive and finite, is internal_error.
template <RealScalar Real>
std::array<Stacked<Real>, 6> rigid_motion_vectors(const std::vector<std::array<Real, 3>>& positions,
                                                  const std::vector<Real>& weights,
                                                  const std::array<Real, 3>& origin) {
    if (positions.empty() || weights.size() != positions.size()) {
        throw Error(ErrorKind::internal_error,
                    "system::rigid_motion_vectors: one positive weight per nucleus is required");
    }
    for (const Real& c : weights) {
        if (!math::is_finite(c) || !(c > Real(0))) {
            throw Error(ErrorKind::internal_error,
                        "system::rigid_motion_vectors: one positive weight per nucleus is required");
        }
    }
    const std::size_t n = positions.size();
    std::array<Stacked<Real>, 6> result;
    for (Stacked<Real>& v : result) { v.assign(n, {Real(0), Real(0), Real(0)}); }
    for (std::size_t a = 0; a < n; ++a) {
        const Real& c = weights[a];
        const Real dx = positions[a][0] - origin[0];
        const Real dy = positions[a][1] - origin[1];
        const Real dz = positions[a][2] - origin[2];
        for (std::size_t iota = 0; iota < 3; ++iota) { result[iota][a][iota] = c; }
        // e_x x d = (0, -d_z, d_y), e_y x d = (d_z, 0, -d_x), e_z x d = (-d_y, d_x, 0).
        result[3][a] = {Real(0), Real(-(c * dz)), Real(c * dy)};
        result[4][a] = {Real(c * dz), Real(0), Real(-(c * dx))};
        result[5][a] = {Real(-(c * dy)), Real(c * dx), Real(0)};
    }
    return result;
}

// The accepted orthonormal vectors and their number n_ext (6 for a nonlinear
// geometry, 5 for a linear one, 3 for one nucleus).
template <RealScalar Real> struct RigidMotionBasis {
    std::vector<Stacked<Real>> vectors;
    std::size_t count = 0;
    // The cutoff tau_rm = 64 e max(1, gamma) applied to the squared residual.
    Real cutoff;
};

namespace detail {

template <RealScalar Real> Real stacked_dot(const Stacked<Real>& u, const Stacked<Real>& v) {
    Real sum(0);
    for (std::size_t a = 0; a < u.size(); ++a) {
        for (std::size_t k = 0; k < 3; ++k) { sum += u[a][k] * v[a][k]; }
    }
    return sum;
}

} // namespace detail

// docs/design/gradients.md, "Rigid-motion vectors in `system`": the six
// vectors of rigid_motion_vectors in their order; gamma = max_j |v_j|^2 and
// tau_rm = 64 e max(1, gamma); for each v_j in order, two passes of modified
// Gram-Schmidt against the accepted vectors in acceptance order; the residual
// r is accepted as r / |r| when |r|^2 > tau_rm and discarded otherwise.
template <RealScalar Real>
RigidMotionBasis<Real> orthonormal_rigid_motion_basis(const std::vector<std::array<Real, 3>>& positions,
                                                      const std::vector<Real>& weights,
                                                      const std::array<Real, 3>& origin) {
    const std::array<Stacked<Real>, 6> raw = rigid_motion_vectors(positions, weights, origin);
    Real gamma(0);
    for (const Stacked<Real>& v : raw) { gamma = math::max(gamma, detail::stacked_dot(v, v)); }
    RigidMotionBasis<Real> result;
    result.cutoff = Real(64) * scalar_traits<Real>::epsilon() * math::max(Real(1), gamma);
    for (const Stacked<Real>& v : raw) {
        Stacked<Real> r = v;
        for (int pass = 0; pass < 2; ++pass) {
            for (const Stacked<Real>& q : result.vectors) {
                const Real projection = detail::stacked_dot(q, r);
                for (std::size_t a = 0; a < r.size(); ++a) {
                    for (std::size_t k = 0; k < 3; ++k) { r[a][k] -= q[a][k] * projection; }
                }
            }
        }
        const Real norm_squared = detail::stacked_dot(r, r);
        if (!math::is_finite(norm_squared)) {
            throw Error(ErrorKind::numerical_failure, "Nonfinite rigid-motion vector");
        }
        if (norm_squared > result.cutoff) {
            const Real norm = math::sqrt(norm_squared);
            for (auto& component : r) {
                for (Real& x : component) { x /= norm; }
            }
            result.vectors.push_back(std::move(r));
        }
    }
    result.count = result.vectors.size();
    return result;
}

} // namespace mahoqc::system

#endif
