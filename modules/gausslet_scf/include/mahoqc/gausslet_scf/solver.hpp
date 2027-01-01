#pragma once
#include "mahoqc/core/stored_bytes.hpp"
#include "mahoqc/gausslet_scf/errors.hpp"
#include "mahoqc/scf/extrapolation.hpp"
#include "mahoqc/scf/scf.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <optional>
#include <span>
#include <string>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

// Closed-shell Hartree-Fock in a growing space of trial vectors, GRH-EQ-006 to GRH-EQ-009,
// docs/design/gausslet-rhf.md, "Solver". The small problem of the space is solved by `scf`.
// Lengths in bohr, energies in hartree.

namespace mahoqc::gausslet_scf {

// exp(-exponent |r - R|) at the sites, GRH-EQ-008, the exponent in 1/bohr. Nuclei are numbered from
// zero in the order of the molecule.
template <RealScalar Real> struct StartFunction {
    Index nucleus;
    Real exponent;
};

// Nothing has a default.
template <RealScalar Real> struct ClosedShellRequest {
    // Simple functions, or the columns of a matrix, which are read during the call only.
    std::variant<std::vector<StartFunction<Real>>, linalg::ConstMatrixView<Real>> start;
    Real residual;    // tau_R, for the norm of the computed residual
    Real least_shift; // tau_min of GRH-EQ-007
    Index vectors;    // limit of the trial space, at least three for each occupied orbital
    Index updates;    // limit
    bool rounding;    // whether the rounding of energy and residual is estimated
    Index bytes;      // limit of closed_shell_sizes(...).total
};

// Bytes of one solution, at most. Not contained: the factors, what a number of MPFR needs beyond
// its nominal size, and the buffers of the back end.
struct ClosedShellSizes {
    Index occupied;      // orbitals, not bytes
    Index vectors;       // trial space, orbitals, images and further vectors of the length N
    Index integrals;     // of the small problem, twice while the space grows
    Index small_problem; // its matrices, and those of single axes
    Index history;
    Index rounding; // values of the factors in their copy
    Index records;  // copies of the nuclei, and all else that the copy of the factors contains
    Index total;
};

enum class Outcome {
    converged,     // the computed residual is small; no proof of a stationary point or a minimum
    limit_reached, // the last allowed update was accepted, but is not converged
    stalled,       // the solver cannot go on
};

enum class StallReason {
    small_problem,  // not solved by `scf`
    orthonormality, // of the trial vectors or of the orbitals not reached
    energy_rise,    // beyond the allowance for the rounding of both energies
    no_direction,   // no new trial vector is left
};

// One update. Numbers that were not reached are absent.
template <RealScalar Real> struct ClosedShellUpdate {
    Index vectors; // m
    bool restarted;
    std::optional<Real> occupied; // highest occupied level of the trial space
    std::optional<Real> empty;    // lowest empty level; also absent without one
    std::optional<Real> energy, residual;
    std::optional<Real> inside; // part of the residual in the trial space
    std::optional<Real> noise;  // estimated rounding of the energy, for the test of a rise
    bool accepted;
};

// Applications of h and of the interaction that were made. The kinetic energy alone is not
// counted. No sum can leave the range: every application is work that was done, and n_o (n_o + 1)
// is below 2^31 by the range of the error fields.
struct Applications {
    Index one_body, interaction;
};

// Everything belongs to exactly these orbitals. No field shows the error of the Gaussian sum, of
// the box or of the diagonal rule.
template <RealScalar Real, RealScalar Work>
    requires Preparation<Work, Real>
struct ClosedShellSolution {
    linalg::Matrix<Real> orbitals; // with the signs that the solver found
    linalg::Matrix<Real> epsilon;  // c_a . F_C c_b in row a, column b, as computed
    EnergyParts<Real> energy;
    Real residual;                      // norm, GRH-EQ-005
    Real convergence;                   // eta_c of GRH-EQ-009, an estimate and no bound
    Work defect;                        // upper value of the largest element of |C^T C - 1|
    ClosedShellErrors<Work> errors;     // of the arrays, and of the defect
    ClosedShellRounding<Work> rounding; // absent if not requested, or if it would not hold
};

// It owns its data and may outlive factors and plan.
template <RealScalar Real, RealScalar Work>
    requires Preparation<Work, Real>
struct ClosedShell {
    Outcome outcome;
    std::optional<StallReason> reason;                       // of `stalled`
    std::optional<ClosedShellSolution<Real, Work>> solution; // of the last accepted update
    std::vector<ClosedShellUpdate<Real>> history;
    Applications applications;
    Applications rounding_applications; // of the estimate of the rounding, if any were made
};

namespace detail {

inline constexpr Index small_iterations = 200;
// Sites of one block in the products of potentials and trial vectors.
inline constexpr Index block_sites = 512;

// A vector that grows holds up to three times its elements for a moment.
inline constexpr Index growth = 3;

// How far an energy may be above the one before, from the `energy_noise` of both: an allowance for
// rounding, docs/design/gausslet-rhf.md#allowance.
template <RealScalar Real> Real energy_allowance(const Real& now, const Real& before) {
    const Real noise = now + before;
    return 4 * scf::default_options<Real>().energy_change + noise;
}

// The number of occupied orbitals, after all tests that need no factors.
template <RealScalar Real, RealScalar Work>
Index check_request(const gausslet_product::ProductPlan<Real, Work>& plan,
                    const system::Molecule<Real>& molecule,
                    const ClosedShellRequest<Real>& request) {
    using gausslet_product::detail::positive;
    const auto kind = ErrorKind::invalid_input;
    const auto& electrons = molecule.electron_counts();
    if (electrons.total == 0)
        throw Error(kind, "No electrons");
    if (molecule.multiplicity() != 1 || electrons.alpha != electrons.beta)
        throw Error(kind, "Not a closed shell (electrons: " + std::to_string(electrons.total) +
                              ", multiplicity: " + std::to_string(molecule.multiplicity()) + ")");
    const auto& nuclei = molecule.nuclei();
    bool same = nuclei.size() == plan.charges().size();
    for (std::size_t a = 0; same && a < nuclei.size(); ++a)
        same = nuclei[a].atomic_number == plan.charges()[a] &&
               nuclei[a].position == plan.positions()[a];
    require(same, kind, "Factors belong to other charges or positions than the molecule");

    const Index n = plan.sizes().functions, occupied = electrons.alpha;
    require(occupied <= n, kind, "More occupied orbitals than functions");
    require(positive(request.residual), kind, "Invalid threshold of the residual");
    require(positive(request.least_shift), kind, "Invalid shift of the preconditioner");
    require(request.updates >= 1, kind, "Invalid limit of the updates");
    require(request.bytes >= 1, kind, "Invalid limit of the memory");
    require(request.vectors / 3 >= occupied, kind,
            "The limit of the trial space is below three vectors for each occupied orbital");
    if (const std::vector<StartFunction<Real>>* functions = std::get_if<0>(&request.start)) {
        for (const StartFunction<Real>& f : *functions) {
            require(f.nucleus >= 0 && f.nucleus < gausslet::detail::size(nuclei.size()), kind,
                    "No such nucleus for a starting function");
            require(positive(f.exponent), kind, "Invalid exponent of a starting function");
        }
    } else {
        const auto& vectors = std::get<1>(request.start);
        require(vectors.columns() == 0 || vectors.rows() == n, kind,
                "Starting vectors of the wrong length");
    }
    const Index start = std::visit(
        [](const auto& x) -> Index {
            if constexpr (std::is_same_v<std::remove_cvref_t<decltype(x)>,
                                         linalg::ConstMatrixView<Real>>)
                return x.columns();
            else
                return gausslet::detail::size(x.size());
        },
        request.start);
    require(start >= occupied, kind, "Fewer starting vectors than occupied orbitals");
    require(start <= request.vectors, kind,
            "More starting vectors than the limit of the trial space");
    // The small problem is solved to tau_R / (2 m), GRH-EQ-115.
    require(Real(request.residual / 2) / math::from_integer<Real>(request.vectors) >=
                scf::default_options<Real>().orbital_gradient,
            kind, "Threshold of the residual below the precision of the small problem");
    // What the residual and the error fields would refuse after the solution.
    check_range(n, occupied);
    CompensatedSum<Real>::check(gausslet_product::detail::product({n, occupied}));
    charge_inflation<Real, Work>(occupied);
    return occupied;
}

// The line of the factors. Factors from exported data have none.
template <RealScalar Real, RealScalar Work>
const gausslet::Line<Work>* line_of(const ProductFactors<Real, Work>& factors) {
    try {
        return &factors.line();
    } catch (const Error&) {
        return nullptr;
    }
}

// Bytes of an object with so many numbers in it.
template <class Object, RealScalar Real> Index object_bytes(Index numbers) {
    return Index(sizeof(Object)) + numbers * (stored_bytes<Real>() - Index(sizeof(Real)));
}

// Upper value for what `scf` and its input hold at once for a small problem of this order, without
// the integrals, docs/design/gausslet-rhf.md#small-problem. Matrices of this order: four for each
// pair of the longest history, of which `scf` uses up to three (Fock matrix, error, scaled error),
// and 16 for all else. Of the extrapolation, whose order is one above the number of pairs: three
// matrices, and 64 numbers for each row for three vectors and the workspace of the eigensolver. And
// the list of iterations. This assumes that `linalg::symmetric_eigen` asks for at most 61 numbers
// for each row. A back end that asks for more is not covered; the test `solver-workspace` fails
// there.
template <RealScalar Real> Index small_problem_bytes(Index order) {
    using gausslet_product::detail::product;
    using gausslet_product::detail::sum;
    const Index pairs = scf::largest_extrapolation<Real>(), bordered = pairs + 1;
    const Index numbers =
        sum(product({4 * pairs + 16, order, order}), product({bordered, 3 * bordered + 64}));
    return sum(product({numbers, stored_bytes<Real>()}),
               product({growth, small_iterations, object_bytes<scf::Iteration<Real>, Real>(3)}));
}

// Upper value for the copies of the molecule that the energies and the rounding make.
template <RealScalar Real> Index nuclei_bytes(Index nuclei) {
    return gausslet_product::detail::product(
        {growth, nuclei,
         object_bytes<io::Atom<Real>, Real>(3) + 2 * object_bytes<system::Nucleus<Real>, Real>(3)});
}

// Upper value for a copy of the factors without the values of the matrices.
template <RealScalar Real, RealScalar Work>
Index copy_bytes(const gausslet_product::ProductPlan<Real, Work>& plan,
                 const gausslet::Line<Work>* line) {
    using gausslet::detail::size;
    using gausslet_product::detail::product;
    using gausslet_product::detail::sum;
    const Index real = stored_bytes<Real>(), work = stored_bytes<Work>(), index = sizeof(Index);
    const Index record = object_bytes<gausslet::Quadrature<Work>, Work>(10);
    const Index pair = object_bytes<gausslet::PairRecord<Work>, Work>(18);
    // Of a nucleus: charge and position, six lists for each axis, and its group: two vectors with
    // one element at most, which the allocator can round up by 32 bytes.
    const Index nucleus = index + 3 * real + 3 * (3 * real + work + 2 * index) +
                          2 * Index(sizeof(std::vector<Index>)) + 2 * index + 32;
    Index result = sum(product({size(plan.charges().size()), nucleus}),
                       product({2, plan.terms(), real})); // of the sum
    Index sets = 0;
    for (std::size_t i = 0; i < 3; ++i) {
        if (plan.sets()[i] != sets)
            continue;
        ++sets;
        const auto& axis = plan.axes()[i];
        const Index matrices =
            sum(product({plan.terms(), size(axis.projections.size())}), 3); // S, T and the weights
        result = sum(result, sum(product({matrices, record}), product({plan.terms(), pair})));
        // Sites with their errors, weights, and the ratios of the weights while they are tested.
        result = sum(result, product({axis.size(), 3 * real + work}));
    }
    if (line != nullptr) {
        const gausslet::Line<Work>& x = *line;
        for (const std::vector<Work>* v :
             {&x.expansion.taps.values, &x.expansion.storage, &x.weighted, &x.fine.values,
              &x.fine.radii, &x.metric.values, &x.metric.radii})
            result = sum(result, v->empty() ? 0 : product({size(v->size()), work}));
    }
    return result;
}

} // namespace detail

// Before any allocation of the size of the basis. The electron counts are those of the molecule.
// `line` is that of the factors, which their copy contains, and null for factors from exported
// data.
template <RealScalar Real, RealScalar Work>
    requires Preparation<Work, Real>
ClosedShellSizes closed_shell_sizes(const gausslet_product::ProductPlan<Real, Work>& plan,
                                    const gausslet::Line<Work>* line,
                                    const system::Molecule<Real>& molecule,
                                    const ClosedShellRequest<Real>& request) {
    using gausslet_product::detail::product;
    using gausslet_product::detail::sum;
    const Index n = plan.sizes().functions, bytes = stored_bytes<Real>();
    ClosedShellSizes result{};
    result.occupied = detail::check_request(plan, molecule, request);
    const Index m = std::min(request.vectors, n);
    // 2 m for the space and its images, 6 n_o + 4 others, and two of the workspace. The error
    // fields need at most 2 n_o + 4 and five of the preparation type, which has at most twice the
    // bytes, after the space is given up.
    result.vectors =
        product({sum(product({2, m}), sum(product({6, result.occupied}), 6)), n, bytes});
    result.integrals = product({2, m, m, m, m, bytes});
    result.small_problem =
        sum(detail::small_problem_bytes<Real>(m), product({m, detail::block_sites, bytes}));
    // For each axis the eigenvectors of the preconditioner, and at the same time a matrix of the
    // preparation type for the error fields. At most, since equal axes share the first.
    for (const auto& axis : plan.axes())
        result.small_problem =
            sum(result.small_problem,
                product({axis.size(), axis.size(), sum(bytes, stored_bytes<Work>())}));
    result.history =
        product({request.updates, detail::object_bytes<ClosedShellUpdate<Real>, Real>(6)});
    result.records = detail::nuclei_bytes<Real>(gausslet::detail::size(plan.charges().size()));
    if (request.rounding) {
        result.rounding = sum(plan.sizes().factor_bytes,
                              sum(plan.sizes().pair_bytes, plan.sizes().grouped_bytes));
        result.records = sum(result.records, detail::copy_bytes(plan, line));
    }
    for (const Index part : {result.vectors, result.integrals, result.small_problem, result.history,
                             result.rounding, result.records})
        result.total = sum(result.total, part);
    return result;
}

namespace detail {

// Makes one column orthogonal to those before it and normalizes it. False if it is zero or has
// lost more than 1 - 2^(-p/2) of its norm: it is no new direction. Unless it is zero, the norm is
// one before each of the at most four passes, so `now` is what is left by it.
template <RealScalar Real> bool orthonormalize(linalg::Matrix<Real>& basis, Index column) {
    const Index n = basis.rows();
    const linalg::MatrixView<Real> x = basis.block(0, column, n, 1);
    const linalg::ConstMatrixView<Real> before = std::as_const(basis).block(0, 0, n, column);
    const auto normalize = [&]() -> Real {
        const Real now = norm<Real>(x);
        require(math::is_finite(now), ErrorKind::numerical_failure,
                "Norm of a vector is not finite");
        for (Index i = 0; now > 0 && i < n; ++i)
            x(i, 0) /= now;
        return now;
    };
    normalize();
    const Real least = math::sqrt(Real(scalar_traits<Real>::epsilon() / 2));
    Real left(1);
    linalg::Matrix<Real> overlap(column, 1);
    for (int pass = 0; pass < 4; ++pass) {
        if (column > 0) {
            using linalg::Transpose;
            linalg::multiply(Transpose::transpose, Transpose::none, Real(1), before, x, Real(0),
                             overlap.view());
            linalg::multiply(Transpose::none, Transpose::none, Real(-1), before,
                             std::as_const(overlap).view(), Real(1), x);
        }
        const Real now = normalize();
        left *= now;
        if (!(left >= least))
            return false;
        if (now >= Real(1) / 2)
            break;
    }
    return true;
}

// 2^10 times the unit roundoff, docs/design/gausslet-rhf.md#orthonormality.
template <RealScalar Real, RealScalar Work> bool orthonormal(const Work& defect) {
    return defect <= 512 * math::convert<Work>(scalar_traits<Real>::epsilon());
}

template <RealScalar Real>
Real contraction(linalg::ConstVectorView<Real> x, linalg::ConstVectorView<Real> y,
                 const char* what) {
    const Real result = dot<Real>(x, y);
    require(math::is_finite(result), ErrorKind::numerical_failure, what);
    return result;
}

// Whether the computed difference of two energies is above the allowance. It is exact for near
// numbers, while the sum of energy and allowance could be rounded up to the next number. A
// difference above the range is infinite, and its sign gives the right answer.
template <RealScalar Real>
bool energy_rose(const Real& now, const Real& before, const Real& allowance) {
    return !(Real(now - before) <= allowance);
}

// The test of an update against the last accepted one. The history shows the noise with the same
// count.
template <RealScalar Real, RealScalar Work> struct EnergyTest {
    Index roundings; // on one path to an energy

    Real noise(const EnergyParts<Real>& e) const { return energy_noise<Real, Work>(e, roundings); }
    bool rose(const EnergyParts<Real>& now, const EnergyParts<Real>& before) const {
        return energy_rose(now.total(), before.total(),
                           energy_allowance(noise(now), noise(before)));
    }
};

template <RealScalar Real, RealScalar Work> class ClosedShellSolver {
    using Matrix = linalg::Matrix<Real>;
    using Vector = linalg::Vector<Real>;
    using View = linalg::ConstMatrixView<Real>;
    using Solution = ClosedShellSolution<Real, Work>;

  public:
    ClosedShellSolver(const ProductFactors<Real, Work>& factors,
                      const ClosedShellRequest<Real>& request, const ClosedShellSizes& sizes)
        : factors_(factors), request_(request), n_(factors.plan().sizes().functions),
          occupied_(sizes.occupied),
          test_{energy_roundings(action_roundings(factors.plan()), n_, occupied_)},
          options_(scf::default_options<Real>()), interaction_(factors), inverse_(factors),
          workspace_(factors.plan()), space_(n_, std::min(request.vectors, n_)),
          images_(n_, space_.columns()) {
        options_.max_iterations = small_iterations;
        result_.history.reserve(static_cast<std::size_t>(request.updates));
    }

    ClosedShell<Real, Work> run() {
        const Index left = numbered(Index(1), [&] { return start(); });
        require(left >= occupied_, ErrorKind::invalid_input,
                "Fewer independent starting vectors than occupied orbitals");
        for (Index k = 1;; ++k) {
            if (const auto reason = update(k)) {
                result_.outcome = Outcome::stalled;
                result_.reason = reason;
                break;
            }
            if (present_->residual.norm <= request_.residual) {
                result_.outcome = Outcome::converged;
                break;
            }
            if (k == request_.updates) {
                result_.outcome = Outcome::limit_reached;
                break;
            }
            if (!numbered(k, [&] { return extend(); })) {
                result_.outcome = Outcome::stalled;
                result_.reason = StallReason::no_direction;
                break;
            }
        }
        if (present_)
            numbered(gausslet::detail::size(result_.history.size()), [&] { finish(); });
        return std::move(result_);
    }

  private:
    // Orbitals with everything that was formed from them.
    struct State {
        Matrix orbitals;
        Work defect;
        ClosedShellFock<Real> fock{};
        OccupiedResidual<Real> residual{};
        Matrix directions{}; // g_a of GRH-EQ-007
        Real convergence{};
    };

    // Numbers that are not finite are reported with the number of the update. The errors of
    // `scf` pass unchanged.
    template <class Function>
    static std::invoke_result_t<const Function&> numbered(Index update, const Function& function) {
        try {
            return function();
        } catch (const Error& e) {
            if (e.kind() != ErrorKind::numerical_failure)
                throw;
            throw Error(e.kind(), "Update " + std::to_string(update) + ": " + e.what(),
                        e.location());
        }
    }

    // The column after the last trial vector becomes one of them, if it is a new direction.
    void take() {
        if (orthonormalize(space_, size_))
            ++size_;
    }

    // The number of independent starting vectors.
    Index start() {
        if (const auto* vectors = std::get_if<1>(&request_.start)) {
            for (Index a = 0; a < vectors->columns() && size_ < space_.columns(); ++a) {
                copy(vectors->column(a));
                take();
            }
            return size_;
        }
        const auto& plan = factors_.plan();
        const Index nx = plan.axes()[0].size(), ny = plan.axes()[1].size();
        for (const StartFunction<Real>& f : std::get<0>(request_.start)) {
            if (size_ == space_.columns())
                break;
            const auto& center = plan.positions()[static_cast<std::size_t>(f.nucleus)];
            for (Index i = 0; i < n_; ++i) {
                const std::array<Index, 3> site{i % nx, i / nx % ny, i / nx / ny};
                Real weight(1), square(0);
                for (std::size_t axis = 0; axis < 3; ++axis) {
                    const auto j = static_cast<std::size_t>(site[axis]);
                    const Real x = factors_.axis(axis).sites[j].value - center[axis];
                    weight *= factors_.axis(axis).weights[j];
                    square += x * x;
                }
                space_(i, size_) = weight * math::exp(Real(-f.exponent * math::sqrt(square)));
            }
            take();
        }
        return size_;
    }

    void copy(linalg::ConstVectorView<Real> x) {
        for (Index i = 0; i < n_; ++i)
            space_(i, size_) = x(i);
    }

    View space(Index columns) const { return space_.block(0, 0, n_, columns); }

    // X^T x for some columns.
    Matrix coordinates(View x) const {
        Matrix result(size_, x.columns());
        linalg::multiply(linalg::Transpose::transpose, linalg::Transpose::none, Real(1),
                         space(size_), x, Real(0), result.view());
        return result;
    }

    Real& integral(std::vector<Real>& all, Index p, Index q, Index r, Index s) const {
        return all[static_cast<std::size_t>(p + size_ * (q + size_ * (r + size_ * s)))];
    }

    // h x_p, and the potentials of x_p o x_q, for the trial vectors that have none yet. A
    // potential gives its integrals with all pairs up to its own and is not kept.
    void apply_operators() {
        const Index old = one_body_.rows();
        if (old == size_)
            return;
        Matrix one_body(size_, size_);
        for (Index q = 0; q < old; ++q)
            for (Index p = 0; p < old; ++p)
                one_body(p, q) = one_body_(p, q);
        std::vector<Real> integrals(static_cast<std::size_t>(size_ * size_ * size_ * size_),
                                    Real(0));
        for (Index s = 0; s < old; ++s)
            for (Index r = 0; r < old; ++r)
                for (Index q = 0; q < old; ++q)
                    for (Index p = 0; p < old; ++p)
                        integral(integrals, p, q, r, s) = integrals_[static_cast<std::size_t>(
                            p + old * (q + old * (r + old * s)))];
        integrals_ = std::move(integrals);
        Vector charges(n_), potential(n_);
        const gausslet_product::OneBody<Real, Work> h(factors_);
        for (Index p = old; p < size_; ++p) {
            h.apply(space_.column(p), images_.column(p), workspace_);
            ++result_.applications.one_body;
            for (Index q = 0; q <= p; ++q) {
                const char* what = "Matrix of the trial space is not finite";
                const Real left = contraction<Real>(space_.column(p), images_.column(q), what);
                const Real right = contraction<Real>(space_.column(q), images_.column(p), what);
                one_body(p, q) = one_body(q, p) = left / 2 + right / 2;
                multiply<Real>(space_.column(p), space_.column(q), charges);
                interaction_.apply(charges, potential, workspace_);
                ++result_.applications.interaction;
                integrate(potential, p, q);
            }
        }
        one_body_ = std::move(one_body);
    }

    // (pq|rs) = sum_i x_ir potential_i x_is for all pairs (rs) up to (pq), by blocks of sites.
    void integrate(const Vector& potential, Index p, Index q) {
        const Index columns = p + 1;
        Matrix turned(std::min(block_sites, n_), columns), all(columns, columns);
        for (Index first = 0; first < n_; first += block_sites) {
            const Index rows = std::min(block_sites, n_ - first);
            for (Index r = 0; r < columns; ++r)
                for (Index i = 0; i < rows; ++i)
                    turned(i, r) = potential(first + i) * space_(first + i, r);
            linalg::multiply(linalg::Transpose::transpose, linalg::Transpose::none, Real(1),
                             std::as_const(space_).block(first, 0, rows, columns),
                             std::as_const(turned).block(0, 0, rows, columns), Real(1), all.view());
        }
        for (Index r = 0; r < columns; ++r)
            for (Index s = 0; s <= (r == p ? q : r); ++s) {
                const Real& value = all(r, s);
                require(math::is_finite(value), ErrorKind::numerical_failure,
                        "Integral of the trial space is not finite");
                for (const auto& [a, b] : {std::pair{p, q}, std::pair{q, p}})
                    for (const auto& [c, d] : {std::pair{r, s}, std::pair{s, r}})
                        integral(integrals_, a, b, c, d) = integral(integrals_, c, d, a, b) = value;
            }
    }

    // GRH-EQ-006 from the present orbitals, or from the core Hamiltonian if there are none.
    scf::ScfResult<Real> solve_small() {
        Matrix unit(size_, size_);
        for (Index p = 0; p < size_; ++p)
            unit(p, p) = Real(1);
        const Matrix zero(size_, size_);
        const scf::ScfProblem<Real> problem{unit.view(),
                                            std::as_const(one_body_).view(),
                                            zero.view(),
                                            std::span<const Real>(integrals_),
                                            {size_, size_, size_, size_},
                                            occupied_,
                                            occupied_,
                                            Real(0)}; // the repulsion changes nothing here
        options_.orbital_gradient =
            Real(request_.residual / 2) / math::from_integer<Real>(size_); // GRH-EQ-115
        if (!present_)
            return scf::solve<Real>(problem, options_);
        return scf::solve<Real>(problem, options_,
                                scf::ScfGuess<Real>{coordinates(present_->orbitals.view())});
    }

    // One update. Nothing is returned if it was accepted.
    std::optional<StallReason> update(Index number) {
        ClosedShellUpdate<Real>& row = result_.history.emplace_back(ClosedShellUpdate<Real>{
            size_, std::exchange(restarted_, false), {}, {}, {}, {}, {}, {}, false});
        // Only the vectors that are new have not been measured.
        const bool good = numbered(number, [&] {
            return orthonormal<Real>(
                orthonormality_defect<Work>(space(size_), std::as_const(one_body_).rows()));
        });
        if (!good)
            return StallReason::orthonormality;
        numbered(number, [&] { apply_operators(); });
        State next{Matrix(n_, occupied_), Work(0)};
        try {
            const scf::ScfResult<Real> small = solve_small();
            row.occupied = small.orbital_energies(occupied_ - 1);
            if (size_ > occupied_)
                row.empty = small.orbital_energies(occupied_);
            linalg::multiply(linalg::Transpose::none, linalg::Transpose::none, Real(1),
                             space(size_), small.coefficients.block(0, 0, size_, occupied_),
                             Real(0), next.orbitals.view());
        } catch (const Error& e) {
            if (e.kind() != ErrorKind::not_converged)
                throw;
            return StallReason::small_problem;
        }
        return numbered(number, [&] { return judge(std::move(next), row); });
    }

    // From here on the orbitals are not changed, and all numbers are formed from them afresh.
    std::optional<StallReason> judge(State next, ClosedShellUpdate<Real>& row) {
        for (Index a = 0; a < occupied_; ++a)
            if (!orthonormalize(next.orbitals, a))
                return StallReason::orthonormality;
        const View c = std::as_const(next.orbitals).view();
        next.defect = orthonormality_defect<Work>(c, Index(0));
        if (!orthonormal<Real>(next.defect))
            return StallReason::orthonormality;
        next.fock = closed_shell_fock(factors_, c);
        result_.applications.one_body += occupied_;
        result_.applications.interaction += occupied_ * (occupied_ + 1) / 2;
        next.residual = occupied_residual<Real>(c, next.fock);
        row.energy = next.fock.energy.total();
        row.noise = test_.noise(next.fock.energy);
        row.residual = next.residual.norm;
        const Matrix inside = coordinates(next.residual.vectors.view());
        row.inside = norm<Real>(inside);
        require(math::is_finite(*row.inside), ErrorKind::numerical_failure,
                "Norm of the residual is not finite");
        if (present_ && test_.rose(next.fock.energy, present_->fock.energy))
            return StallReason::energy_rise;
        row.accepted = true;
        if (present_)
            previous_ = std::move(present_->orbitals);
        present_.reset();
        next.directions = Matrix(n_, occupied_);
        for (Index a = 0; a < occupied_; ++a) {
            const Real shift = math::max(Real(-next.fock.epsilon(a, a)), request_.least_shift);
            inverse_.apply(shift, next.residual.vectors.column(a), next.directions.column(a),
                           workspace_);
            next.convergence += 2 * dot<Real>(next.residual.vectors.column(a),
                                              std::as_const(next.directions).column(a));
            require(math::is_finite(next.convergence), ErrorKind::numerical_failure,
                    "Estimate of the convergence is not finite");
        }
        next.residual.vectors = Matrix();
        present_ = std::move(next);
        return std::nullopt;
    }

    // GRH-EQ-007. Whether the space has a new direction.
    bool extend() {
        if (size_ + occupied_ > request_.vectors) {
            size_ = 0;
            one_body_ = Matrix();
            integrals_ = std::vector<Real>();
            for (const Matrix* c : {&present_->orbitals, &previous_})
                for (Index a = 0; a < c->columns() && size_ < space_.columns(); ++a) {
                    copy(c->column(a));
                    take();
                }
            restarted_ = true;
        }
        const Index before = size_;
        for (Index a = 0; a < occupied_ && size_ < space_.columns(); ++a) {
            copy(std::as_const(present_->directions).column(a));
            take();
        }
        // Not needed any more, and the next update needs vectors.
        present_->directions = Matrix();
        previous_ = Matrix();
        return size_ > before;
    }

    // The trial space is given up first, since the estimates need vectors, too.
    void finish() {
        space_ = Matrix();
        images_ = Matrix();
        previous_ = Matrix();
        integrals_ = std::vector<Real>();
        State& last = *present_;
        last.directions = Matrix();
        const View c = std::as_const(last.orbitals).view();
        ClosedShellErrors<Work> errors = closed_shell_errors(factors_, c, last.fock);
        last.fock.image = Matrix();
        ClosedShellRounding<Work> rounding;
        if (request_.rounding) {
            rounding = closed_shell_rounding(factors_, c);
            // One more evaluation, and one application of each for the allowance.
            if (rounding_estimable(factors_.plan(), molecule(factors_.plan()), occupied_))
                result_.rounding_applications = {occupied_ + 1,
                                                 occupied_ * (occupied_ + 1) / 2 + 1};
        }
        result_.solution.emplace(Solution{std::move(last.orbitals), std::move(last.fock.epsilon),
                                          last.fock.energy, last.residual.norm, last.convergence,
                                          last.defect, std::move(errors), std::move(rounding)});
    }

    const ProductFactors<Real, Work>& factors_;
    const ClosedShellRequest<Real>& request_;
    Index n_, occupied_;
    EnergyTest<Real, Work> test_;
    scf::ScfOptions<Real> options_;
    gausslet_product::Interaction<Real, Work> interaction_;
    gausslet_product::KineticInverse<Real, Work> inverse_;
    Workspace<Real> workspace_;
    Matrix space_, images_; // x_p and h x_p, the first size_ columns
    Index size_ = 0;        // m
    Matrix one_body_{};     // h of the trial space, for the vectors with images
    std::vector<Real> integrals_{};
    std::optional<State> present_{}; // the last accepted one
    Matrix previous_{};              // orbitals of the accepted one before
    bool restarted_ = false;
    ClosedShell<Real, Work> result_{Outcome::stalled, {}, {}, {}, {0, 0}, {0, 0}};
};

} // namespace detail

// Closed-shell orbitals of the molecule for whose nuclei the factors were made. All refusals but
// those of dependent starting vectors come before any allocation of the size of the basis. The
// solver is serial. See Outcome for what `converged` says.
template <RealScalar Real, RealScalar Work>
    requires Preparation<Work, Real>
ClosedShell<Real, Work> solve_closed_shell(const ProductFactors<Real, Work>& factors,
                                           const system::Molecule<Real>& molecule,
                                           const ClosedShellRequest<Real>& request) {
    detail::require(factors.has_interaction(), ErrorKind::invalid_input,
                    "Factors have no interaction");
    const ClosedShellSizes sizes =
        closed_shell_sizes(factors.plan(), detail::line_of(factors), molecule, request);
    if (sizes.total > request.bytes)
        throw Error(ErrorKind::unsupported, "The solution needs " + std::to_string(sizes.total) +
                                                " bytes, above the limit of the caller");
    if (const auto* vectors = std::get_if<1>(&request.start))
        for (Index a = 0; a < vectors->columns(); ++a)
            for (Index i = 0; i < vectors->rows(); ++i)
                detail::require(math::is_finite((*vectors)(i, a)), ErrorKind::invalid_input,
                                "Starting vector is not finite");
    // Refused here if at all, and formed again with every energy.
    system::nuclear_repulsion_energy(detail::molecule(factors.plan()));
    return detail::ClosedShellSolver<Real, Work>(factors, request, sizes).run();
}

} // namespace mahoqc::gausslet_scf
