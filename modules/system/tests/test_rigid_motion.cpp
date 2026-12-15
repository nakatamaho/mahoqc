// Tests of the rigid-motion vectors and their orthonormalization in `system`
// (M5 part C; docs/design/gradients.md, "Rigid-motion vectors in `system`",
// owner decision D2 and judge decision J2), as planned in
// docs/verification/gradients.md, "Implementation correctness", for every
// enabled real type:
//
//   - with unit weights and the centroid the six vectors are those of
//     OPT-EQ-001, component by component (exact for dyadic positions); with
//     weights sqrt(M_A) and the center of mass those of FRQ-EQ-003;
//   - the accepted vectors are orthonormal to rounding, span the six raw
//     vectors (each raw vector is reproduced by its projection onto them), and
//     their number n_ext is 6, 5 and 3 for a nonlinear, a linear and a
//     one-nucleus geometry;
//   - the span does not depend on the origin (the projector is the same for the
//     centroid and for a shifted origin);
//   - the documented cutoff 64 e max(1, gamma) decides the rank at constructed
//     nearly linear geometries: an off-axis displacement whose squared rotation
//     residual is below the cutoff gives 5, one well above it gives 6;
//   - invalid weights are internal_error.
//
// Tolerances (floating-point). The vectors have norms of order one after
// normalization; two passes of modified Gram-Schmidt on six vectors of 3 N
// components leave orthogonality defects of a few n e. The checks allow
// 64 n e, n = 3 N_nuc, and the same for the span residuals relative to the
// norm of the raw vector.

#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/system/rigid_motion.hpp"
#include "test_support.hpp"

#include <array>
#include <cstddef>
#include <string>
#include <type_traits>
#include <vector>

namespace {

using mahoqc::ErrorKind;
using mahoqc::RealScalar;
using mahoqc::scalar_traits;
namespace math = mahoqc::math;
namespace system = mahoqc::system;

template <RealScalar Real> using Positions = std::vector<std::array<Real, 3>>;

template <RealScalar Real> Positions<Real> positions_of(const std::vector<std::array<std::string, 3>>& text) {
    Positions<Real> result;
    for (const auto& row : text) {
        result.push_back({mahoqc::parse_decimal<Real>(row[0]), mahoqc::parse_decimal<Real>(row[1]),
                          mahoqc::parse_decimal<Real>(row[2])});
    }
    return result;
}

template <RealScalar Real> std::array<Real, 3> centroid(const Positions<Real>& p) {
    std::array<Real, 3> o{Real(0), Real(0), Real(0)};
    for (const auto& r : p) {
        for (std::size_t k = 0; k < 3; ++k) { o[k] += r[k]; }
    }
    const Real n = math::from_integer<Real>(static_cast<std::int64_t>(p.size()));
    for (Real& x : o) { x /= n; }
    return o;
}

template <RealScalar Real> Real tolerance(std::size_t atoms) {
    return Real(64) * math::from_integer<Real>(static_cast<std::int64_t>(3 * atoms)) *
           scalar_traits<Real>::epsilon();
}

// The residual of v after projection onto the span of `basis`, relative to |v|.
template <RealScalar Real>
Real span_residual(const system::Stacked<Real>& v, const std::vector<system::Stacked<Real>>& basis) {
    system::Stacked<Real> r = v;
    for (const auto& q : basis) {
        const Real c = system::detail::stacked_dot(q, v);
        for (std::size_t a = 0; a < r.size(); ++a) {
            for (std::size_t k = 0; k < 3; ++k) { r[a][k] -= q[a][k] * c; }
        }
    }
    const Real norm = math::sqrt(system::detail::stacked_dot(v, v));
    const Real residual = math::sqrt(system::detail::stacked_dot(r, r));
    return norm > Real(0) ? Real(residual / norm) : residual;
}

template <RealScalar Real>
void check_orthonormal_span(const Positions<Real>& p, const std::vector<Real>& w,
                            const std::array<Real, 3>& origin, std::size_t expected) {
    const auto basis = system::orthonormal_rigid_motion_basis(p, w, origin);
    MAHOQC_CHECK(basis.count == expected);
    MAHOQC_CHECK(basis.vectors.size() == expected);
    const Real limit = tolerance<Real>(p.size());
    for (std::size_t i = 0; i < basis.vectors.size(); ++i) {
        for (std::size_t j = 0; j < basis.vectors.size(); ++j) {
            const Real dot = system::detail::stacked_dot(basis.vectors[i], basis.vectors[j]);
            const Real target(i == j ? 1 : 0);
            MAHOQC_CHECK(math::abs(Real(dot - target)) <= limit);
        }
    }
    for (const auto& v : system::rigid_motion_vectors(p, w, origin)) {
        MAHOQC_CHECK(span_residual(v, basis.vectors) <= limit);
    }
}

template <RealScalar Real> void test_vectors(std::type_identity<Real>) {
    // A nonlinear four-nucleus geometry with dyadic coordinates; its centroid
    // (1/2, 1/4, 1/8) is exact.
    const Positions<Real> p = positions_of<Real>({{"0", "0", "0"}, {"2", "0", "0"},
                                                  {"0", "1", "0"}, {"0", "0", "0.5"}});
    const std::array<Real, 3> o = centroid(p);
    MAHOQC_CHECK(o[0] == Real(1) / Real(2) && o[1] == Real(1) / Real(4) && o[2] == Real(1) / Real(8));
    const std::vector<Real> unit(p.size(), Real(1));
    // OPT-EQ-001, exact for dyadic positions.
    const auto v = system::rigid_motion_vectors(p, unit, o);
    for (std::size_t a = 0; a < p.size(); ++a) {
        const Real dx = p[a][0] - o[0], dy = p[a][1] - o[1], dz = p[a][2] - o[2];
        for (std::size_t iota = 0; iota < 3; ++iota) {
            for (std::size_t k = 0; k < 3; ++k) { MAHOQC_CHECK(v[iota][a][k] == Real(iota == k ? 1 : 0)); }
        }
        MAHOQC_CHECK(v[3][a][0] == Real(0) && v[3][a][1] == -dz && v[3][a][2] == dy);
        MAHOQC_CHECK(v[4][a][0] == dz && v[4][a][1] == Real(0) && v[4][a][2] == -dx);
        MAHOQC_CHECK(v[5][a][0] == -dy && v[5][a][1] == dx && v[5][a][2] == Real(0));
    }
    // FRQ-EQ-003: weights c_A multiply every component.
    const std::vector<Real> weights{Real(4), Real(1), Real(1), Real(2)};
    const auto m = system::rigid_motion_vectors(p, weights, o);
    for (std::size_t j = 0; j < 6; ++j) {
        for (std::size_t a = 0; a < p.size(); ++a) {
            for (std::size_t k = 0; k < 3; ++k) { MAHOQC_CHECK(m[j][a][k] == weights[a] * v[j][a][k]); }
        }
    }
    check_orthonormal_span(p, unit, o, 6);
    // Weighted, about the c^2-weighted center (the center of mass for c = sqrt(M)).
    std::array<Real, 3> mass_center{Real(0), Real(0), Real(0)};
    Real total(0);
    for (std::size_t a = 0; a < p.size(); ++a) {
        const Real c2 = weights[a] * weights[a];
        total += c2;
        for (std::size_t k = 0; k < 3; ++k) { mass_center[k] += c2 * p[a][k]; }
    }
    for (Real& x : mass_center) { x /= total; }
    check_orthonormal_span(p, weights, mass_center, 6);
}

template <RealScalar Real> void test_ranks(std::type_identity<Real>) {
    const auto rank = [](const Positions<Real>& p) -> std::size_t {
        const std::vector<Real> unit(p.size(), Real(1));
        return system::orthonormal_rigid_motion_basis(p, unit, centroid(p)).count;
    };
    // Linear (on a line off the coordinate axes) and one nucleus.
    const Positions<Real> linear =
        positions_of<Real>({{"0", "0", "0"}, {"1", "1", "1"}, {"3", "3", "3"}});
    const std::vector<Real> unit3(3, Real(1));
    check_orthonormal_span(linear, unit3, centroid(linear), 5);
    const Positions<Real> axis = positions_of<Real>({{"0", "0", "-1"}, {"0", "0", "1.5"}});
    check_orthonormal_span(axis, std::vector<Real>(2, Real(1)), centroid(axis), 5);
    const Positions<Real> atom = positions_of<Real>({{"0.25", "-1", "3"}});
    check_orthonormal_span(atom, std::vector<Real>(1, Real(1)), centroid(atom), 3);
    // The span does not depend on the origin: the projector onto the accepted
    // vectors is the same for the centroid and a shifted origin.
    const Positions<Real> p = positions_of<Real>({{"0", "0", "0"}, {"1.5", "0", "0"}, {"0", "1", "0.5"}});
    const std::vector<Real> unit(p.size(), Real(1));
    const auto a = system::orthonormal_rigid_motion_basis(p, unit, centroid(p));
    const std::array<Real, 3> shifted{Real(3), Real(-2), Real(1)};
    const system::RigidMotionBasis<Real> b = system::orthonormal_rigid_motion_basis(p, unit, shifted);
    MAHOQC_CHECK(a.count == 6 && b.count == 6);
    for (const auto& q : b.vectors) { MAHOQC_CHECK(span_residual(q, a.vectors) <= tolerance<Real>(p.size())); }
    // The cutoff at constructed nearly linear geometries: three nuclei on the
    // z axis at -1, 0, 1 with the middle one displaced by d along x. The
    // squared residual of the last rotation is of order d^2 (gamma = 3 here
    // is the translation norm), so d^2 well below 64 e gives rank 5 and d^2
    // well above it rank 6.
    const Real e = scalar_traits<Real>::epsilon();
    const Real small = math::sqrt(e);         // d^2 = e: below 64 e max(1, gamma)
    const Real large = Real(64) * math::sqrt(e); // d^2 = 4096 e: above
    MAHOQC_CHECK(rank(Positions<Real>{{Real(0), Real(0), Real(-1)}, {small, Real(0), Real(0)},
                                      {Real(0), Real(0), Real(1)}}) == 5);
    MAHOQC_CHECK(rank(Positions<Real>{{Real(0), Real(0), Real(-1)}, {large, Real(0), Real(0)},
                                      {Real(0), Real(0), Real(1)}}) == 6);
    // Exactly linear: rank 5.
    MAHOQC_CHECK(rank(Positions<Real>{{Real(0), Real(0), Real(-1)}, {Real(0), Real(0), Real(0)},
                                      {Real(0), Real(0), Real(1)}}) == 5);
}

template <RealScalar Real> void test_errors(std::type_identity<Real>) {
    const Positions<Real> p = positions_of<Real>({{"0", "0", "0"}, {"1", "0", "0"}});
    const std::array<Real, 3> o{Real(0), Real(0), Real(0)};
    MAHOQC_CHECK_THROWS(system::rigid_motion_vectors(p, std::vector<Real>{Real(1)}, o), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(system::rigid_motion_vectors(p, std::vector<Real>{Real(1), Real(0)}, o),
                        ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(system::orthonormal_rigid_motion_basis(Positions<Real>{}, std::vector<Real>{}, o),
                        ErrorKind::internal_error);
}

} // namespace

int main(int argc, char** argv) {
    return mahoqc::test::run(argc, argv, [] {
        mahoqc::test::for_each_real_type([](auto type) { test_vectors(type); });
        mahoqc::test::for_each_real_type([](auto type) { test_ranks(type); });
        mahoqc::test::for_each_real_type([](auto type) { test_errors(type); });
    });
}
