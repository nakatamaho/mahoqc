#pragma once
#include "mahoqc/basis/normalization.hpp"
#include "mahoqc/basis/solid_harmonics.hpp"
#include "mahoqc/core/stored_bytes.hpp"
#include "mahoqc/gausslet_mp2/reference.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <optional>
#include <utility>
#include <vector>

// A space of virtual functions with everything that is formed once from the operators,
// docs/design/gausslet-mp2.md, "Interfaces". Lengths in bohr, energies in hartree.

namespace mahoqc::gausslet_mp2 {

// All solid harmonics of one degree at a nucleus, each times exp(-exponent r^2) for every exponent,
// GMP-EQ-010. Nuclei are numbered from zero in the order of the molecule, exponents in 1/bohr^2.
template <RealScalar Real> struct FunctionShell {
    Index nucleus;
    int angular_momentum;
    std::vector<Real> exponents;
};

// X with X^T F X = diag(levels), ascending, and what else was formed from the operators.
template <RealScalar Real, RealScalar Work> struct VirtualSpace {
    linalg::Matrix<Real> vectors;
    linalg::Matrix<Real> image; // F x_a, not projected
    linalg::Vector<Real> levels;
    // (i a|j b) in row a, column b for the active pairs i <= j, in the order of `pair_position`.
    // Those of j, i are the transposes.
    std::vector<linalg::Matrix<Real>> integrals;
    Work defect; // upper value of the largest element of |[C X]^T [C X] - 1| in the columns of X
    Real gap;    // that the levels had to exceed

    Index size() const { return vectors.columns(); }
};

// Of the given functions, how many were left out.
struct LeftOut {
    Index occupied;  // zero, or in the occupied space
    Index dependent; // on the others
};

template <RealScalar Real, RealScalar Work> struct GivenSpace {
    VirtualSpace<Real, Work> space;
    LeftOut left_out;
};

// Place of the active pair i <= j, both counted from the first active orbital.
inline Index pair_position(Index i, Index j) { return j * (j + 1) / 2 + i; }

namespace detail {

// Potentials that are held at once are those of so many functions.
inline constexpr Index batch = 16;
// Rows that are multiplied at once by a matrix in their place.
inline constexpr Index block_sites = 512;

// 2^10 m eps, eps the unit roundoff: eigenvalues of an overlap matrix of m normalized functions,
// and squares of norms, at or below it belong to dependent functions.
template <RealScalar Real> Real dependence_limit(Index functions) {
    return 512 * math::from_integer<Real>(functions) * scalar_traits<Real>::epsilon();
}

// x <- x u for a square u.
template <RealScalar Real> void rotate(linalg::Matrix<Real>& x, linalg::ConstMatrixView<Real> u) {
    const Index columns = x.columns();
    linalg::Matrix<Real> old(std::min(block_sites, x.rows()), columns);
    for (Index first = 0; first < x.rows(); first += block_sites) {
        const Index rows = std::min(block_sites, x.rows() - first);
        for (Index a = 0; a < columns; ++a)
            for (Index i = 0; i < rows; ++i)
                old(i, a) = x(first + i, a);
        linalg::multiply(linalg::Transpose::none, linalg::Transpose::none, Real(1),
                         std::as_const(old).block(0, 0, rows, columns), u, Real(0),
                         x.block(first, 0, rows, columns));
    }
}

// Normalizes the columns in their places and returns their norms. A column of zeros stays.
template <RealScalar Real> std::vector<Real> normalize(linalg::Matrix<Real>& x) {
    std::vector<Real> norms;
    for (Index a = 0; a < x.columns(); ++a) {
        const Real norm =
            gausslet_scf::detail::norm<Real>(std::as_const(x).block(0, a, x.rows(), 1));
        require(math::is_finite(norm), ErrorKind::numerical_failure,
                "Norm of a virtual function is not finite");
        for (Index i = 0; norm > 0 && i < x.rows(); ++i)
            x(i, a) /= norm;
        norms.push_back(norm);
    }
    return norms;
}

// x <- (1 - C C^T) x.
template <RealScalar Real, RealScalar Work>
void project(const Reference<Real, Work>& reference, linalg::Matrix<Real>& x) {
    const linalg::Matrix<Real> inside = overlap<Real>(reference.orbitals().view(), x.view());
    linalg::multiply(linalg::Transpose::none, linalg::Transpose::none, Real(-1),
                     reference.orbitals().view(), inside.view(), Real(1), x.view());
}

// The columns `kept` moved to the front, the others given up.
template <RealScalar Real>
linalg::ConstMatrixView<Real> compress(linalg::Matrix<Real>& x, const std::vector<Index>& kept) {
    Index next = 0;
    for (const Index a : kept) {
        for (Index i = 0; a != next && i < x.rows(); ++i)
            x(i, next) = x(i, a);
        ++next;
    }
    return std::as_const(x).block(0, 0, x.rows(), next);
}

// Orthonormal combinations of the columns, by the eigenvectors of their overlap matrix. Those with
// eigenvalues at or below the limit are left out.
template <RealScalar Real>
linalg::Matrix<Real> orthonormalized(linalg::ConstMatrixView<Real> x, const Real& limit) {
    const Index m = x.columns();
    linalg::Matrix<Real> vectors = overlap<Real>(x, x);
    linalg::Vector<Real> values(m);
    linalg::symmetric_eigen(vectors.view(), values.view());
    Index first = 0;
    while (first < m && !(values(first) > limit))
        ++first;
    for (Index a = first; a < m; ++a) {
        const Real root = math::sqrt(values(a));
        for (Index b = 0; b < m; ++b)
            vectors(b, a) /= root;
    }
    return product<Real>(x, std::as_const(vectors).block(0, first, m, m - first));
}

// Virtual functions from the given ones: orthonormal and orthogonal to all occupied orbitals.
template <RealScalar Real, RealScalar Work>
linalg::Matrix<Real> orthonormal_virtuals(const Reference<Real, Work>& reference,
                                          linalg::Matrix<Real> x, LeftOut& left_out) {
    const Index given = x.columns();
    const Real limit = dependence_limit<Real>(given);
    require(limit < 1, ErrorKind::unsupported, "Too many virtual functions for the scalar type");
    normalize(x);
    project(reference, x);
    std::vector<Index> kept;
    const std::vector<Real> norms = normalize(x);
    for (Index a = 0; a < given; ++a) {
        const Real& norm = norms[static_cast<std::size_t>(a)];
        if (Real(norm * norm) > limit)
            kept.push_back(a);
    }
    linalg::Matrix<Real> result = orthonormalized<Real>(compress(x, kept), limit);
    left_out.occupied = given - gausslet::detail::size(kept.size());
    left_out.dependent = gausslet::detail::size(kept.size()) - result.columns();
    require(result.columns() > 0, ErrorKind::invalid_input, "No independent virtual function");
    // The division by a small root has enlarged the errors of the first pass.
    project(reference, result);
    const Index independent = result.columns();
    result = orthonormalized<Real>(std::as_const(result).view(), limit);
    require(result.columns() == independent, ErrorKind::numerical_failure,
            "Virtual functions are not independent");
    return result;
}

template <RealScalar Real, RealScalar Work>
Work measured_defect(const Reference<Real, Work>& reference, linalg::ConstMatrixView<Real> x) {
    Work result = gausslet_scf::orthonormality_defect<Work>(x);
    const auto& c = reference.orbitals();
    for (Index a = 0; a < x.columns(); ++a)
        for (Index i = 0; i < c.columns(); ++i) {
            gausslet_scf::detail::CompensatedSum<Work> sum(x.rows());
            for (Index k = 0; k < x.rows(); ++k)
                sum.add(math::convert<Work>(c(k, i)), math::convert<Work>(x(k, a)));
            const Work most = math::abs(sum.value()) + sum.error();
            result = math::max(result, most);
        }
    require(result <= orthonormality_limit<Real, Work>(), ErrorKind::numerical_failure,
            "Virtual functions are not orthonormal");
    return result;
}

// The gaps of docs/design/mp2.md#gates. The defect there is that of the matrix of F, here the norm
// of the residual, which contains every element between occupied and virtual orbitals.
template <RealScalar Real, RealScalar Work>
Real check_gaps(const Reference<Real, Work>& reference, const linalg::Vector<Real>& levels) {
    const auto& occupied = reference.levels();
    const Index n = occupied.size(), frozen = reference.frozen(), m = levels.size();
    Real scale(1);
    for (const Real& level : {occupied(0), occupied(n - 1), levels(0), levels(m - 1)})
        scale = math::max(scale, math::abs(level));
    const Real resolution = 8 * math::sqrt(scalar_traits<Real>::epsilon()) * scale;
    const Real gap = math::max(resolution, Real(4 * reference.residual()));
    const auto kind = ErrorKind::numerical_failure;
    require(Real(levels(0) - occupied(n - 1)) > gap, kind,
            "Lowest virtual level not above the highest occupied one by the gap");
    require(frozen == 0 || Real(occupied(frozen) - occupied(frozen - 1)) > gap, kind,
            "First active level not above the last frozen one by the gap");
    return gap;
}

template <RealScalar Real> void check_finite(const linalg::Matrix<Real>& x, const char* what) {
    for (Index b = 0; b < x.columns(); ++b)
        for (Index a = 0; a < x.rows(); ++a)
            require(math::is_finite(x(a, b)), ErrorKind::numerical_failure, what);
}

// F x for all columns, and the pair integrals of the active orbitals, from the same potentials
// V (c_j o x_b).
template <RealScalar Real, RealScalar Work>
void apply_operators(const Reference<Real, Work>& reference, VirtualSpace<Real, Work>& space) {
    const auto& factors = reference.factors();
    const auto& c = reference.orbitals();
    const auto& x = std::as_const(space.vectors);
    const Index n = x.rows(), m = x.columns(), active = reference.active();
    const gausslet_product::OneBody<Real, Work> h(factors);
    const gausslet_product::Interaction<Real, Work> interaction(factors);
    Workspace<Real> workspace(factors.plan());
    space.image = linalg::Matrix<Real>(n, m);
    for (Index b = 0; b < m; ++b) {
        h.apply(x.column(b), space.image.column(b), workspace);
        for (Index k = 0; k < n; ++k)
            space.image(k, b) += reference.potential()(k) * x(k, b);
    }
    space.integrals.clear();
    for (Index pair = 0; pair < pair_position(0, active); ++pair)
        space.integrals.emplace_back(m, m);
    linalg::Vector<Real> charges(n);
    linalg::Matrix<Real> potential(n, std::min(batch, m)), turned(n, potential.columns());
    for (Index first = 0; first < m; first += batch) {
        const Index columns = std::min(batch, m - first);
        for (Index j = 0; j < c.columns(); ++j) {
            for (Index b = 0; b < columns; ++b) {
                gausslet_scf::detail::multiply<Real>(c.column(j), x.column(first + b), charges);
                interaction.apply(charges, potential.column(b), workspace);
                for (Index k = 0; k < n; ++k)
                    space.image(k, first + b) -= c(k, j) * potential(k, b);
            }
            for (Index i = reference.frozen(); i <= j; ++i) {
                for (Index b = 0; b < columns; ++b)
                    for (Index k = 0; k < n; ++k)
                        turned(k, b) = c(k, i) * potential(k, b);
                const Index pair = pair_position(i - reference.frozen(), j - reference.frozen());
                linalg::multiply(
                    linalg::Transpose::transpose, linalg::Transpose::none, Real(1), x.view(),
                    std::as_const(turned).block(0, 0, n, columns), Real(0),
                    space.integrals[static_cast<std::size_t>(pair)].block(0, first, m, columns));
            }
        }
    }
    check_finite(space.image, "Fock action is not finite");
    for (Index i = 0; i < active; ++i)
        symmetrize(space.integrals[static_cast<std::size_t>(pair_position(i, i))]);
}

// u^T g u for all pairs.
template <RealScalar Real>
std::vector<linalg::Matrix<Real>> rotated(const std::vector<linalg::Matrix<Real>>& integrals,
                                          linalg::ConstMatrixView<Real> u) {
    std::vector<linalg::Matrix<Real>> result;
    for (const linalg::Matrix<Real>& g : integrals) {
        const linalg::Matrix<Real> half = product<Real>(g.view(), u);
        result.push_back(overlap<Real>(u, half.view()));
        check_finite(result.back(), "Pair integral is not finite");
    }
    for (Index i = 0; pair_position(0, i) < gausslet::detail::size(result.size()); ++i)
        symmetrize(result[static_cast<std::size_t>(pair_position(i, i))]);
    return result;
}

} // namespace detail

// The functions GMP-EQ-010 at the sites, one column for each, not normalized: for each shell the
// exponents, for each exponent m = l, ..., -l.
template <RealScalar Real, RealScalar Work>
    requires Preparation<Work, Real>
linalg::Matrix<Real> sampled_functions(const ProductFactors<Real, Work>& factors,
                                       const std::vector<FunctionShell<Real>>& shells) {
    using detail::require;
    const auto& plan = factors.plan();
    const auto kind = ErrorKind::invalid_input;
    Index columns = 0;
    for (const FunctionShell<Real>& shell : shells) {
        require(shell.nucleus >= 0 &&
                    shell.nucleus < gausslet::detail::size(plan.positions().size()),
                kind, "No such nucleus for a virtual function");
        require(shell.angular_momentum >= 0 &&
                    shell.angular_momentum <= basis::max_angular_momentum,
                kind, "Angular momentum of a virtual function outside the range");
        require(!shell.exponents.empty(), kind, "No exponent of a virtual function");
        for (const Real& exponent : shell.exponents)
            require(gausslet_product::detail::positive(exponent), kind,
                    "Invalid exponent of a virtual function");
        columns = gausslet_product::detail::sum(
            columns,
            gausslet_product::detail::product({basis::spherical_count(shell.angular_momentum),
                                               gausslet::detail::size(shell.exponents.size())}));
    }
    require(columns > 0, kind, "No virtual function");
    const Index nx = plan.axes()[0].size(), ny = plan.axes()[1].size();
    linalg::Matrix<Real> result(plan.sizes().functions, columns);
    Index column = 0;
    for (const FunctionShell<Real>& shell : shells) {
        const int l = shell.angular_momentum;
        const std::vector<std::array<int, 3>> powers = basis::cartesian_components(l);
        const Index monomials = basis::cartesian_count(l), harmonics = basis::spherical_count(l);
        // Coefficients of the monomials: the matrix belongs to normalized monomials.
        std::vector<Real> coefficients = basis::cartesian_to_spherical<Real>(l);
        for (std::size_t k = 0; k < coefficients.size(); ++k)
            coefficients[k] *= basis::component_normalization<Real>(
                powers[k % static_cast<std::size_t>(monomials)]);
        const auto& center = plan.positions()[static_cast<std::size_t>(shell.nucleus)];
        std::vector<Real> values(powers.size());
        for (Index i = 0; i < result.rows(); ++i) {
            const std::array<Index, 3> site{i % nx, i / nx % ny, i / nx / ny};
            Real weight(1), square(0);
            std::array<Real, 3> r{Real(0), Real(0), Real(0)};
            for (std::size_t axis = 0; axis < 3; ++axis) {
                const auto j = static_cast<std::size_t>(site[axis]);
                r[axis] = factors.axis(axis).sites[j].value - center[axis];
                weight *= factors.axis(axis).weights[j];
                square += r[axis] * r[axis];
            }
            for (std::size_t k = 0; k < powers.size(); ++k) {
                values[k] = Real(1);
                for (std::size_t axis = 0; axis < 3; ++axis)
                    values[k] *= math::integer_power(r[axis], Index(powers[k][axis]));
            }
            for (Index m = 0; m < harmonics; ++m) {
                Real harmonic(0);
                for (Index k = 0; k < monomials; ++k)
                    harmonic += coefficients[static_cast<std::size_t>(k + monomials * m)] *
                                values[static_cast<std::size_t>(k)];
                harmonic *= weight;
                Index at = column + m;
                for (const Real& exponent : shell.exponents) {
                    result(i, at) = harmonic * math::exp(Real(-exponent * square));
                    at += harmonics;
                }
            }
        }
        column += harmonics * gausslet::detail::size(shell.exponents.size());
    }
    return result;
}

// The space of the given functions, columns in the order of the sites. It is made orthonormal and
// orthogonal to all occupied orbitals, and F is diagonal in it. One application of h for each
// independent function and one of the interaction for each function and occupied orbital.
template <RealScalar Real, RealScalar Work>
    requires Preparation<Work, Real>
GivenSpace<Real, Work> virtual_space(const Reference<Real, Work>& reference,
                                     linalg::Matrix<Real> functions) {
    detail::require(functions.columns() > 0, ErrorKind::invalid_input, "No virtual function");
    detail::require(functions.rows() == reference.functions(), ErrorKind::invalid_input,
                    "Virtual functions of the wrong length");
    for (Index a = 0; a < functions.columns(); ++a)
        for (Index i = 0; i < functions.rows(); ++i)
            detail::require(math::is_finite(functions(i, a)), ErrorKind::invalid_input,
                            "Virtual function is not finite");
    GivenSpace<Real, Work> result{{}, {0, 0}};
    VirtualSpace<Real, Work>& space = result.space;
    space.vectors = detail::orthonormal_virtuals(reference, std::move(functions), result.left_out);
    detail::apply_operators(reference, space);
    linalg::Matrix<Real> u = detail::overlap<Real>(std::as_const(space.vectors).view(),
                                                   std::as_const(space.image).view());
    detail::symmetrize(u);
    space.levels = linalg::Vector<Real>(space.size());
    linalg::symmetric_eigen(u.view(), space.levels.view());
    space.gap = detail::check_gaps(reference, space.levels);
    detail::rotate<Real>(space.vectors, std::as_const(u).view());
    detail::rotate<Real>(space.image, std::as_const(u).view());
    space.integrals = detail::rotated<Real>(space.integrals, std::as_const(u).view());
    space.defect =
        detail::measured_defect<Real, Work>(reference, std::as_const(space.vectors).view());
    return result;
}

// The part of a space that is spanned by the columns of X v, for orthonormal columns v. No operator
// is applied: everything is rotated, and F made diagonal again.
template <RealScalar Real, RealScalar Work>
    requires Preparation<Work, Real>
VirtualSpace<Real, Work> subspace(const Reference<Real, Work>& reference,
                                  const VirtualSpace<Real, Work>& space,
                                  linalg::ConstMatrixView<Real> v) {
    const auto kind = ErrorKind::invalid_input;
    detail::require(space.vectors.rows() == reference.functions() &&
                        gausslet::detail::size(space.integrals.size()) ==
                            pair_position(0, reference.active()),
                    kind, "Space of another reference");
    detail::require(v.rows() == space.size() && v.columns() > 0 && v.columns() <= v.rows(), kind,
                    "Combinations of another space");
    linalg::Matrix<Real> scaled(v.rows(), v.columns());
    for (Index p = 0; p < v.columns(); ++p)
        for (Index a = 0; a < v.rows(); ++a)
            scaled(a, p) = space.levels(a) * v(a, p);
    linalg::Matrix<Real> turn = detail::overlap<Real>(v, std::as_const(scaled).view());
    detail::symmetrize(turn);
    VirtualSpace<Real, Work> result{};
    result.levels = linalg::Vector<Real>(v.columns());
    linalg::symmetric_eigen(turn.view(), result.levels.view());
    result.gap = detail::check_gaps(reference, result.levels);
    const linalg::Matrix<Real> u = detail::product<Real>(v, std::as_const(turn).view());
    result.vectors = detail::product<Real>(space.vectors.view(), u.view());
    result.image = detail::product<Real>(space.image.view(), u.view());
    result.integrals = detail::rotated<Real>(space.integrals, u.view());
    result.defect =
        detail::measured_defect<Real, Work>(reference, std::as_const(result.vectors).view());
    return result;
}

// Bytes of the reference and of the spaces, at most. Not contained: the factors, the given
// orbitals, and the buffers of the back end.
struct SpaceSizes {
    Index vectors;   // of the length N
    Index integrals; // pair integrals and amplitudes
    Index matrices;  // of the order of the space
    Index records;   // small objects and copies of the nuclei
    Index total;
};

// Before any allocation of the size of the basis: for so many given functions, a first cut to at
// most `space` of them and a second one to at most `active`. It holds if the space of the given
// functions is given up after the first cut, or, without one, after the second.
template <RealScalar Real, RealScalar Work>
    requires Preparation<Work, Real>
SpaceSizes space_sizes(const gausslet_product::ProductPlan<Real, Work>& plan, Index occupied,
                       Index frozen, Index functions, std::optional<Index> space,
                       std::optional<Index> active) {
    using gausslet_product::detail::product;
    using gausslet_product::detail::sum;
    const auto kind = ErrorKind::invalid_input;
    detail::require(occupied > 0 && frozen >= 0 && frozen < occupied, kind,
                    "No active occupied orbital");
    detail::require(functions > 0, kind, "No virtual function");
    detail::require((!space || *space > 0) && (!active || *active > 0), kind,
                    "No virtual orbital is kept");
    const Index bytes = stored_bytes<Real>(), n = plan.sizes().functions;
    const Index cut = std::min(functions, std::max(space.value_or(0), active.value_or(0)));
    const Index pairs = product({occupied - frozen, sum(occupied - frozen, 1)}) / 2;
    const Index square = product({functions, functions}), small = cut * cut;
    SpaceSizes result{};
    // The reference has its orbitals, images and residuals and four more vectors; then a space has
    // its vectors and images, and besides them either a cut one, or two batches, the charges and
    // the workspace.
    result.vectors = product(
        {n, bytes,
         sum(sum(product({4, occupied}), 6),
             sum(product({2, functions}), std::max(product({2, cut}), 2 * detail::batch + 4)))});
    // Of both spaces, before and after a rotation or with the amplitudes.
    result.integrals = product({2, pairs, sum(square, small), bytes});
    // Overlaps, eigenvectors, density and their products, and as in G3 at most 64 numbers for each
    // row of an eigenproblem; and one block of sites.
    result.matrices = product({bytes, sum(sum(product({8, square}), product({64, functions})),
                                          product({detail::block_sites, functions}))});
    // One KiB for each nucleus covers its copies in the energy of the determinant.
    result.records = sum(product({1024, sum(4, gausslet::detail::size(plan.charges().size()))}),
                         product({4, pairs, Index(sizeof(linalg::Matrix<Real>)) + 64}));
    for (const Index part : {result.vectors, result.integrals, result.matrices, result.records})
        result.total = sum(result.total, part);
    return result;
}

} // namespace mahoqc::gausslet_mp2
