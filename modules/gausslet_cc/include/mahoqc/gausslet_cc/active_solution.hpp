#pragma once
#include "mahoqc/cc/ao_backend.hpp"
#include "mahoqc/cc/diagnostics.hpp"
#include "mahoqc/cc/triples.hpp"
#include "mahoqc/gausslet_mp2/active_space.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <numeric>
#include <optional>
#include <span>
#include <utility>
#include <vector>

// CCSD of the active space by `cc`, GCL-EQ-001, with the active orbitals as the functions of its
// basis, docs/design/gausslet-cc.md, "What is taken over". Energies in hartree.

namespace mahoqc::gausslet_cc {

using gausslet::Preparation;
using gausslet_mp2::ActiveHamiltonian;
using gausslet_mp2::Reference;
using gausslet_mp2::VirtualSpace;

namespace detail {

using gausslet_product::detail::require;

// Place of the ordered pair i, j of occupied orbitals.
inline std::size_t ordered(Index i, Index j, Index occupied) {
    return static_cast<std::size_t>(i + occupied * j);
}

// t_ij^ab in row a, column b.
template <RealScalar Real>
linalg::ConstMatrixView<Real> doubles(const cc::Amplitudes<Real>& t, Index i, Index j) {
    return t.pair(cc::Spin::alpha, cc::Spin::beta, i, j);
}

// u_ij^ab = 2 t_ij^ab - t_ij^ba.
template <RealScalar Real>
linalg::Matrix<Real> combined(const cc::Amplitudes<Real>& t, Index i, Index j) {
    const auto x = doubles(t, i, j);
    linalg::Matrix<Real> u(x.rows(), x.columns());
    for (Index b = 0; b < x.columns(); ++b)
        for (Index a = 0; a < x.rows(); ++a)
            u(a, b) = 2 * x(a, b) - x(b, a);
    return u;
}

template <RealScalar Real>
Real inner(linalg::ConstMatrixView<Real> x, linalg::ConstMatrixView<Real> y) {
    Real sum(0);
    for (Index b = 0; b < x.columns(); ++b)
        for (Index a = 0; a < x.rows(); ++a)
            sum += x(a, b) * y(a, b);
    return sum;
}

// All electrons are correlated: GCL-EQ-003 has no frozen orbital.
template <RealScalar Real, RealScalar Work>
void check_space(const Reference<Real, Work>& reference, const VirtualSpace<Real, Work>& space) {
    const auto kind = ErrorKind::invalid_input;
    require(reference.frozen() == 0, kind, "Coupled cluster with a frozen core is not defined");
    require(space.size() > 0 && space.vectors.rows() == reference.functions() &&
                space.image.rows() == reference.functions() &&
                space.image.columns() == space.size() && space.levels.size() == space.size(),
            kind, "Space of another reference");
}

// Orthonormal and orthogonal to these occupied orbitals. For the entries that take a space and a
// reference with something computed from them.
template <RealScalar Real, RealScalar Work>
void check_overlap(const Reference<Real, Work>& reference, const VirtualSpace<Real, Work>& space) {
    check_space(reference, space);
    gausslet_mp2::detail::measured_defect<Real, Work>(reference, space.vectors.view());
}

// The packed integrals of m functions, before any element is read.
template <RealScalar Real> void check_packed(const ActiveHamiltonian<Real>& given, Index m) {
    using gausslet_product::detail::product;
    using gausslet_product::detail::sum;
    require(m > 0 && given.one_body.rows() == m && given.one_body.columns() == m,
            ErrorKind::invalid_input, "Integrals of another space");
    const Index pairs = product({m, sum(m, 1)}) / 2;
    require(gausslet::detail::size(given.two_body.size()) == product({pairs, sum(pairs, 1)}) / 2,
            ErrorKind::invalid_input, "Number of the packed integrals");
}

template <RealScalar Real, RealScalar Work>
void check_amplitudes(const Reference<Real, Work>& reference, const VirtualSpace<Real, Work>& space,
                      const cc::Amplitudes<Real>& t) {
    const auto counts = t.counts(cc::Spin::alpha);
    require(t.closed_shell() && counts.occupied == reference.occupied() &&
                counts.virtuals == space.size(),
            ErrorKind::invalid_input, "Amplitudes of another space");
}

// Up to eight different integrals of a class, active indices where `kind` is true: those of the
// first and of the last functions, then others in steps of the golden section through all of them.
inline std::vector<std::array<Index, 4>> spread(const std::array<bool, 4>& kind, Index occupied,
                                                Index active) {
    using gausslet_mp2::pair_position;
    const auto count = [&](std::size_t k) { return kind[k] ? active : occupied; };
    const Index all = gausslet_product::detail::product({count(0), count(1), count(2), count(3)});
    // all * 0.618..., without a common divisor, so every integral has its turn.
    constexpr Index golden = 648056, unit = Index(1) << 20;
    Index step = all / unit * golden + all % unit * golden / unit;
    while (std::gcd(step, all) != 1)
        ++step;
    std::vector<std::array<Index, 4>> result;
    std::vector<std::pair<Index, Index>> places; // of the pairs of functions
    for (Index turn = 0, at = 0; turn <= all && result.size() < 8; ++turn) {
        std::array<Index, 4> index{};
        Index rest = at;
        for (std::size_t k = 0; k < 4; ++k) {
            index[k] = rest % count(k) + (kind[k] ? occupied : 0);
            rest /= count(k);
        }
        const auto [p, q, r, s] = index;
        const auto place = std::minmax({pair_position(std::min(p, q), std::max(p, q)),
                                        pair_position(std::min(r, s), std::max(r, s))});
        if (std::find(places.begin(), places.end(), std::pair(place)) == places.end()) {
            places.emplace_back(place);
            result.push_back(index);
        }
        at = turn == 0 ? all - 1 : (at + step) % all;
    }
    return result;
}

} // namespace detail

// The arrays GMP-EQ-012 as `cc` takes them.
template <RealScalar Real> struct ActiveTensor {
    linalg::Matrix<Real> one_body;
    std::vector<Real> two_body; // (pq|rs) at p + m (q + m (r + m s))

    Index size() const { return one_body.rows(); }
    const Real& operator()(Index p, Index q, Index r, Index s) const {
        const Index m = size();
        return two_body[static_cast<std::size_t>(p + m * (q + m * (r + m * s)))];
    }
};

// Of m functions; other integrals are refused before the tensor is allocated. Gives the packed
// integrals up when it returns.
template <RealScalar Real> ActiveTensor<Real> unpacked(ActiveHamiltonian<Real>&& packed, Index m) {
    ActiveHamiltonian<Real> given = std::move(packed);
    detail::check_packed(given, m);
    ActiveTensor<Real> result{std::move(given.one_body), {}};
    result.two_body.reserve(
        static_cast<std::size_t>(gausslet_product::detail::product({m, m, m, m})));
    for (Index s = 0; s < m; ++s)
        for (Index r = 0; r < m; ++r)
            for (Index q = 0; q < m; ++q)
                for (Index p = 0; p < m; ++p)
                    result.two_body.push_back(given(p, q, r, s));
    return result;
}

// What `cc` gets in the place of an SCF solution: unit columns for the orbitals, the Fock matrix of
// the determinant over occupied and active orbitals, the levels and the gap of the space. `energy`
// is that of the determinant. The arrays are refused if this Fock matrix differs from the levels by
// more than a quarter of the gap, the largest norm of a residual that the gap allows: they then
// belong to other orbitals.
template <RealScalar Real, RealScalar Work>
    requires Preparation<Work, Real>
cc::ScfReference<Real> active_reference(const Reference<Real, Work>& reference,
                                        const VirtualSpace<Real, Work>& space,
                                        const ActiveTensor<Real>& arrays, const Real& energy) {
    detail::check_space(reference, space);
    const Index occupied = reference.occupied(), m = occupied + space.size();
    detail::require(arrays.one_body.rows() == m && arrays.one_body.columns() == m &&
                        gausslet::detail::size(arrays.two_body.size()) ==
                            gausslet_product::detail::product({m, m, m, m}),
                    ErrorKind::invalid_input, "Integrals of another space");
    cc::ScfReference<Real> result{};
    cc::SpinSpace<Real>& spin = result.space.spins[0];
    spin.occupied = linalg::Matrix<Real>(m, occupied);
    spin.virtuals = linalg::Matrix<Real>(m, space.size());
    spin.fock = linalg::Matrix<Real>(m, m);
    spin.energies = linalg::Vector<Real>(m);
    spin.frozen_density = linalg::Matrix<Real>(m, m);
    for (Index p = 0; p < m; ++p) {
        (p < occupied ? spin.occupied(p, p) : spin.virtuals(p, p - occupied)) = Real(1);
        spin.energies(p) = p < occupied ? reference.levels()(p) : space.levels(p - occupied);
    }
    Real largest(0);
    for (Index q = 0; q < m; ++q)
        for (Index p = 0; p < m; ++p) {
            Real f = arrays.one_body(p, q);
            for (Index k = 0; k < occupied; ++k)
                f += 2 * arrays(p, q, k, k) - arrays(p, k, q, k);
            spin.fock(p, q) = f;
            const Real off = math::abs(p == q ? Real(f - spin.energies(p)) : f);
            detail::require(math::is_finite(off), ErrorKind::numerical_failure,
                            "Fock matrix of the active space is not finite");
            largest = math::max(largest, off);
        }
    detail::require(4 * largest <= space.gap, ErrorKind::numerical_failure,
                    "Integrals and levels of the active space do not belong together");
    result.space.reference_energy = energy;
    result.space.gap_limit = space.gap;
    result.space.closed_shell = true;
    result.one_body = arrays.one_body.clone();
    for (auto& orbitals : result.orbitals) {
        orbitals.energies = spin.energies.clone();
        for (Index p = 0; p < m; ++p)
            orbitals.active.push_back(p);
    }
    return result;
}

// B^ij = X^T K^ij X of GCL-EQ-003 for every ordered pair, at i + n_o j: the whole residual
// CC-EQ-020 less its terms with both free indices on amplitudes. This holds for all amplitudes, not
// only for those of a solution, where the residual vanishes.
template <RealScalar Real>
std::vector<linalg::Matrix<Real>> inside_part(const cc::ScfReference<Real>& reference,
                                              const ActiveTensor<Real>& arrays,
                                              const cc::Amplitudes<Real>& t) {
    using linalg::Transpose;
    using Matrix = linalg::Matrix<Real>;
    const cc::AoBackend<Real> backend(arrays.one_body.view(), arrays.two_body);
    const cc::Residual<Real> whole = cc::residual(reference.space, backend, t);
    const auto [n, v] = t.counts(cc::Spin::alpha);
    const Index m = n + v;
    const auto& single = t.singles(cc::Spin::alpha);
    const auto at = [n](Index i, Index j) { return detail::ordered(i, j, n); };
    const auto product = [](Transpose left, linalg::ConstMatrixView<Real> x, Transpose right,
                            linalg::ConstMatrixView<Real> y) -> Matrix {
        Matrix result(left == Transpose::none ? x.rows() : x.columns(),
                      right == Transpose::none ? y.columns() : y.rows());
        linalg::multiply(left, right, Real(1), x, y, Real(0), result.view());
        return result;
    };
    // y_j in the functions of the active space; (kc|ld) in row c, column d; u.
    Matrix dressed(m, n);
    std::vector<Matrix> g, u;
    for (Index j = 0; j < n; ++j) {
        dressed(j, j) = Real(1);
        for (Index a = 0; a < v; ++a)
            dressed(n + a, j) = single(a, j);
    }
    for (Index l = 0; l < n; ++l)
        for (Index k = 0; k < n; ++k) {
            Matrix& x = g.emplace_back(v, v);
            for (Index d = 0; d < v; ++d)
                for (Index c = 0; c < v; ++c)
                    x(c, d) = arrays(k, n + c, l, n + d);
            u.push_back(detail::combined(t, k, l));
        }
    // (ki|lj)~ and the intermediate F_kj of CC-EQ-021.
    const auto repulsion = [&](Index k, Index i, Index l, Index j) -> Real {
        Real sum(0);
        for (Index s = 0; s < m; ++s)
            for (Index q = 0; q < m; ++q)
                sum += Real(arrays(k, q, l, s) * dressed(q, i)) * dressed(s, j);
        return sum;
    };
    Matrix level(n, n);
    for (Index j = 0; j < n; ++j)
        for (Index k = 0; k < n; ++k) {
            for (Index q = 0; q < m; ++q)
                level(k, j) += arrays.one_body(k, q) * dressed(q, j);
            for (Index l = 0; l < n; ++l) {
                level(k, j) += 2 * repulsion(k, j, l, l) - repulsion(k, l, l, j);
                level(k, j) += detail::inner<Real>(u[at(j, l)].view(), g[at(k, l)].view());
            }
        }
    // The terms of Lambda_ij that are dropped.
    std::vector<Matrix> half;
    for (Index j = 0; j < n; ++j)
        for (Index i = 0; i < n; ++i) {
            Matrix& x = half.emplace_back(v, v);
            for (Index k = 0; k < n; ++k)
                for (Index b = 0; b < v; ++b)
                    for (Index a = 0; a < v; ++a)
                        x(a, b) -= detail::doubles(t, i, k)(a, b) * level(k, j);
            const auto add = [&](const Real& factor, linalg::ConstMatrixView<Real> first,
                                 const Matrix& middle, linalg::ConstMatrixView<Real> last) {
                const Matrix one = product(Transpose::none, first, Transpose::none, middle.view());
                linalg::multiply(Transpose::none, Transpose::transpose, factor, one.view(), last,
                                 Real(1), x.view());
            };
            for (Index l = 0; l < n; ++l)
                for (Index k = 0; k < n; ++k) {
                    const Matrix& w = g[at(k, l)];
                    Matrix exchanged(v, v); // 2 (ld|kc) - (lc|kd) in row d, column c
                    for (Index c = 0; c < v; ++c)
                        for (Index d = 0; d < v; ++d)
                            exchanged(d, c) = 2 * w(c, d) - w(d, c);
                    add(Real(-1), detail::doubles(t, i, j), w, u[at(k, l)].view());
                    add(Real(1) / 4, detail::doubles(t, l, i), w, detail::doubles(t, k, j));
                    add(Real(1) / 2, detail::doubles(t, l, j), w, detail::doubles(t, k, i));
                    add(Real(1) / 4, u[at(i, l)].view(), exchanged, u[at(j, k)].view());
                }
        }
    std::vector<Matrix> result;
    for (Index j = 0; j < n; ++j)
        for (Index i = 0; i < n; ++i) {
            Matrix& x = result.emplace_back(v, v);
            const auto omega = detail::doubles(whole.omega, i, j);
            for (Index b = 0; b < v; ++b)
                for (Index a = 0; a < v; ++a)
                    x(a, b) = Real(omega(a, b) - half[at(i, j)](a, b)) - half[at(j, i)](b, a);
            for (Index l = 0; l < n; ++l)
                for (Index k = 0; k < n; ++k) {
                    const Real factor =
                        repulsion(k, i, l, j) +
                        detail::inner<Real>(g[at(k, l)].view(), detail::doubles(t, i, j));
                    for (Index b = 0; b < v; ++b)
                        for (Index a = 0; a < v; ++a)
                            x(a, b) -= detail::doubles(t, k, l)(a, b) * factor;
                }
        }
    return result;
}

template <RealScalar Real> struct ActiveRequest {
    bool triples;
    // `memory_limit` holds for all of `solve_active`, the packed integrals included.
    cc::SolverOptions<Real> solver;
};

template <RealScalar Real> struct ActiveSolution {
    cc::Solution<Real> ccsd;
    std::optional<cc::TriplesCorrection<Real>> triples; // of the active space, CC-EQ-034
    Real t1_diagnostic;                                 // CC-EQ-036
    std::vector<linalg::Matrix<Real>> inside;           // B^ij, see `inside_part`
    Index planned_bytes;                                // with those of `cc`

    Real correlation() const { return ccsd.energy.total(); }
};

// Bytes of `solve_active`, at most, without what `cc` plans itself.
struct ActiveBytes {
    Index packed, tensor, matrices, total;
};

// Before any allocation.
template <RealScalar Real> ActiveBytes active_bytes(Index occupied, Index space) {
    using gausslet_product::detail::product;
    using gausslet_product::detail::sum;
    detail::require(occupied > 0 && space > 0, ErrorKind::invalid_input, "Empty active space");
    const Index bytes = stored_bytes<Real>(), m = sum(occupied, space);
    const Index pairs = product({m, sum(m, 1)}) / 2, holes = product({occupied, occupied});
    ActiveBytes result{};
    result.packed = product({bytes, sum(product({pairs, sum(pairs, 1)}) / 2, product({m, m}))});
    result.tensor = product({bytes, m, m, m, m});
    // The reference: orbitals, Fock matrix, frozen density, two one-body matrices, levels; the
    // amplitudes and their residual; g, u, the two halves of B, and three products.
    result.matrices =
        sum(product({bytes, sum(product({6, m, m}),
                                product({sum(product({7, holes}), 4), space, space}))}),
            product({sum(product({8, holes}), sum(m, 16)), 256 + 4 * bytes}));
    result.total = sum(sum(result.packed, result.tensor), result.matrices);
    return result;
}

// E_act, the amplitudes, the triples on request, and what the residual outside needs of the
// integrals, which are given up at the end. Errors: those of `cc`, `not_converged` among them.
template <RealScalar Real, RealScalar Work>
    requires Preparation<Work, Real>
ActiveSolution<Real> solve_active(const Reference<Real, Work>& reference,
                                  const VirtualSpace<Real, Work>& space,
                                  ActiveHamiltonian<Real>&& integrals, const Real& energy,
                                  const ActiveRequest<Real>& request) {
    ActiveHamiltonian<Real> packed = std::move(integrals);
    detail::check_overlap(reference, space);
    const Index own = active_bytes<Real>(reference.occupied(), space.size()).total;
    cc::SolverOptions<Real> options = request.solver;
    detail::require(own < options.memory_limit, ErrorKind::invalid_input,
                    "The integrals of the active space need more than the limit of the memory");
    options.memory_limit -= own;
    const ActiveTensor<Real> arrays =
        unpacked(std::move(packed), reference.occupied() + space.size());
    const cc::ScfReference<Real> small = active_reference(reference, space, arrays, energy);
    const cc::AoBackend<Real> backend(arrays.one_body.view(), arrays.two_body);
    std::optional<cc::TriplesCorrection<Real>> triples;
    cc::Solution<Real> ccsd = [&] {
        if (!request.triples)
            return cc::solve(small.space, backend, options);
        cc::CorrectedSolution<Real> both = cc::solve_with_triples(small, {}, backend, options);
        triples = std::move(both.triples);
        return std::move(both.ccsd);
    }();
    const std::optional<Real> diagnostic = cc::t1_diagnostic(ccsd.amplitudes, scf::Method::rhf);
    auto inside = inside_part(small, arrays, ccsd.amplitudes);
    const Index planned = std::max(ccsd.planned_bytes, triples ? triples->planned_bytes : Index(0));
    return {std::move(ccsd), std::move(triples), diagnostic.value(), std::move(inside),
            own + planned};
}

// The space of functions that are orthonormal, orthogonal to the occupied orbitals and already have
// a diagonal F, such as the active orbitals of an earlier run: no function is turned or changes its
// sign, so arrays of that run still belong to them. Levels that do not ascend, by more than what is
// allowed for an element beside the diagonal, belong to another order and are refused. n_o actions
// of the interaction and one of h for each function.
template <RealScalar Real, RealScalar Work>
    requires Preparation<Work, Real>
VirtualSpace<Real, Work> given_space(const Reference<Real, Work>& reference,
                                     linalg::Matrix<Real> vectors) {
    namespace g5 = gausslet_mp2::detail;
    detail::require(vectors.columns() > 0 && vectors.rows() == reference.functions(),
                    ErrorKind::invalid_input, "Active orbitals of the wrong length");
    VirtualSpace<Real, Work> result{};
    result.vectors = std::move(vectors);
    result.defect =
        g5::measured_defect<Real, Work>(reference, std::as_const(result.vectors).view());
    g5::apply_operators(reference, result);
    const linalg::Matrix<Real> f =
        g5::overlap<Real>(std::as_const(result.vectors).view(), std::as_const(result.image).view());
    result.levels = linalg::Vector<Real>(result.size());
    for (Index a = 0; a < result.size(); ++a)
        result.levels(a) = f(a, a);
    // Degenerate levels can be in any order by rounding; the test of the gap wants the extrema.
    std::vector<Real> ascending;
    for (Index a = 0; a < result.size(); ++a) {
        detail::require(math::is_finite(result.levels(a)), ErrorKind::numerical_failure,
                        "Level of an active orbital is not finite");
        ascending.push_back(result.levels(a));
    }
    std::sort(ascending.begin(), ascending.end());
    linalg::Vector<Real> sorted(result.size());
    for (Index a = 0; a < result.size(); ++a)
        sorted(a) = ascending[static_cast<std::size_t>(a)];
    result.gap = g5::check_gaps(reference, sorted);
    for (Index a = 0; a < result.size(); ++a)
        detail::require(4 * math::abs(Real(result.levels(a) - sorted(a))) <= result.gap,
                        ErrorKind::numerical_failure,
                        "Active orbitals are not in the order of their levels");
    for (Index b = 0; b < result.size(); ++b)
        for (Index a = 0; a < result.size(); ++a)
            detail::require(a == b || 4 * math::abs(f(a, b)) <= result.gap,
                            ErrorKind::numerical_failure,
                            "Fock matrix of the active orbitals is not "
                            "diagonal");
    return result;
}

// Forms h and up to eight different integrals of each class of occupied and active indices anew and
// compares them with the given ones, within twice the rounding of an integral of absolute functions
// by the count of G3. Refuses integrals of other functions or in another order; a wrong integral
// that is not among them stays unseen. One action of h for each function and two of the interaction
// for each of the at most 48 integrals.
template <RealScalar Real, RealScalar Work>
    requires Preparation<Work, Real>
void check_integrals(const Reference<Real, Work>& reference, const VirtualSpace<Real, Work>& space,
                     const ActiveHamiltonian<Real>& given) {
    detail::check_space(reference, space);
    const auto& factors = reference.factors();
    const Index n = reference.functions(), occupied = reference.occupied(), v = space.size(),
                m = occupied + v;
    detail::check_packed(given, m);
    const auto function = [&](Index p) -> linalg::ConstVectorView<Real> {
        return p < occupied ? reference.orbitals().column(p) : space.vectors.column(p - occupied);
    };
    const Index roundings = gausslet_scf::detail::energy_roundings(
        gausslet_scf::detail::action_roundings(factors.plan()), n, occupied);
    const Real share = 2 * math::convert<Real>(math::from_integer<Work>(roundings)) *
                       Real(scalar_traits<Real>::epsilon() / 2);
    const char* const message = "Integrals do not belong to the active orbitals";
    gausslet_product::Workspace<Real> workspace(factors.plan());
    linalg::Vector<Real> image(n), charges(n);
    const gausslet_product::OneBody<Real, Work> h(factors);
    for (Index q = 0; q < m; ++q) {
        h.apply(function(q), image, workspace);
        const Real size =
            gausslet_scf::detail::norm<Real>(linalg::ConstMatrixView<Real>(image.data(), n, 1, n));
        for (Index p = 0; p < m; ++p) {
            const Real x =
                gausslet_scf::detail::dot<Real>(function(p), std::as_const(image).view());
            // T and the attraction can cancel; their sizes are below those of the steepest image.
            detail::require(math::abs(Real(x - given.one_body(p, q))) <=
                                share * Real(16 * (1 + size)),
                            ErrorKind::numerical_failure, message);
        }
    }
    const gausslet_product::Interaction<Real, Work> interaction(factors);
    for (const std::array<bool, 4>& kind :
         {std::array{false, false, false, false}, std::array{false, false, false, true},
          std::array{false, false, true, true}, std::array{false, true, false, true},
          std::array{false, true, true, true}, std::array{true, true, true, true}})
        for (const std::array<Index, 4>& index : detail::spread(kind, occupied, v)) {
            const auto [p, q, r, s] = index;
            const auto contracted = [&](bool absolute) -> Real {
                const auto one = [&](Index a, Index b, Index i) -> Real {
                    const Real x = function(a)(i) * function(b)(i);
                    return absolute ? math::abs(x) : x;
                };
                for (Index i = 0; i < n; ++i)
                    charges(i) = one(r, s, i);
                interaction.apply(charges, image, workspace);
                Real sum(0);
                for (Index i = 0; i < n; ++i)
                    sum += one(p, q, i) * image(i);
                return sum;
            };
            const Real value = contracted(false), most = contracted(true);
            detail::require(math::abs(Real(value - given(p, q, r, s))) <= share * most,
                            ErrorKind::numerical_failure, message);
        }
}

} // namespace mahoqc::gausslet_cc
