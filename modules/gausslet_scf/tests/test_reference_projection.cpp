// Route 2 of the reference energies of G3 (part C): the potential of every density is a projection
// on polynomials in x = 1/xi and eta. Implements GRH-EQ-112 and GRH-EQ-114. Written from the
// equations by another session than route 1. Sizes, limits and expected values belong to
// tools/symbolic/reference_gausslet.py; the plan is docs/verification/gausslet-rhf.md.

#include "reference.hpp"

#include "mahoqc/core/math.hpp"
#include "mahoqc/core/scalar_traits.hpp"

#include <array>

namespace mahoqc::gausslet_scf::reference {
namespace {

using linalg::Matrix;
using linalg::multiply;
constexpr auto keep = linalg::Transpose::none;
constexpr auto turn = linalg::Transpose::transpose;

// A vector that takes the signed Index of linalg.
template <class T> struct List : std::vector<T> {
    using std::vector<T>::vector;
    T& operator[](Index i) { return this->data()[i]; }
    const T& operator[](Index i) const { return this->data()[i]; }
};

template <class Real>
Matrix<Real> product(linalg::Transpose left_turn, const Matrix<Real>& left,
                     linalg::Transpose right_turn, const Matrix<Real>& right) {
    Matrix<Real> result(left_turn == keep ? left.rows() : left.columns(),
                        right_turn == keep ? right.columns() : right.rows());
    multiply(left_turn, right_turn, Real(1), left, right, Real(0), result);
    return result;
}

// left^T middle right
template <class Real>
Matrix<Real> between(const Matrix<Real>& left, const Matrix<Real>& middle,
                     const Matrix<Real>& right) {
    return product(turn, left, keep, product(keep, middle, keep, right));
}

template <class Real> void add(Matrix<Real>& sum, const Real& factor, const Matrix<Real>& term) {
    const Index size = sum.rows() * sum.columns();
    for (Index i = 0; i < size; ++i)
        sum.data()[i] += factor * term.data()[i];
}

template <class Real> Real dot(const Matrix<Real>& a, const Matrix<Real>& b) {
    Real sum(0);
    for (Index i = 0; i < a.rows() * a.columns(); ++i)
        sum += a.data()[i] * b.data()[i];
    return sum;
}

template <class Real> struct Rule {
    List<Real> node, weight;
};

// The normalized polynomials sqrt(l + 1/2) P_l, l < count, at the points t (one row for
// each), and their derivatives, from P'_{l+1} = P'_{l-1} + (2l + 1) P_l.
template <class Real> struct Table {
    Matrix<Real> value, slope;
};

template <class Real> Table<Real> legendre(const List<Real>& t, Index count) {
    const Index rows = std::ssize(t);
    Table<Real> table{Matrix<Real>(rows, count), Matrix<Real>(rows, count)};
    for (Index i = 0; i < rows; ++i) {
        Real before(0), here(1), slope_before(0), slope(0);
        for (Index l = 0; l < count; ++l) {
            const Real norm = math::sqrt(Real(2 * l + 1) / Real(2));
            table.value(i, l) = norm * here;
            table.slope(i, l) = norm * slope;
            const Real after = (Real(2 * l + 1) * t[i] * here - Real(l) * before) / Real(l + 1);
            const Real slope_after = slope_before + Real(2 * l + 1) * here;
            before = here;
            here = after;
            slope_before = slope;
            slope = slope_after;
        }
    }
    return table;
}

// Gauss rule with n nodes on [-1, 1], by Newton's method for the zeros of P_n.
template <class Real> Rule<Real> gauss(Index n) {
    Rule<Real> rule;
    const Real norm = math::sqrt(Real(2 * n + 1) / Real(2));
    for (Index i = 0; i < n; ++i) {
        List<Real> t{-math::cos(math::pi<Real>() * Real(4 * i + 3) / Real(4 * n + 2))};
        Real slope(0);
        const int limit = 100; // the steps shrink quadratically; ten are enough in every type
        for (int step = 0;; ++step) {
            const Table<Real> table = legendre(t, n + 1);
            slope = table.slope(0, n) / norm;
            const Real change = table.value(0, n) / norm / slope;
            t[0] -= change;
            if (math::abs(change) <= Real(4) * scalar_traits<Real>::epsilon())
                break;
            if (step == limit)
                throw Error(ErrorKind::numerical_failure, "reference: node of the Gauss rule");
        }
        slope = legendre(t, n + 1).slope(0, n) / norm;
        rule.node.push_back(t[0]);
        rule.weight.push_back(Real(2) / ((Real(1) - t[0] * t[0]) * slope * slope));
    }
    return rule;
}

// One term of a form of GRH-EQ-112 in x and eta: the integral of
// x_part(x) eta_part(eta) f g, or of the same with both derivatives in x or both in eta.
// The parts contain the weights of the rules.
template <class Real> struct Term {
    enum class Slope { none, x, eta } slope;
    List<Real> x, eta;
};
template <class Real> using Form = List<Term<Real>>;

template <class Real> class Domain {
  public:
    // x = 1/xi in (0, 1), eta in (-1, 1)
    Domain(const Real& distance, Index x_nodes, Index eta_nodes)
        : distance_(distance), x(gauss<Real>(x_nodes)), eta(gauss<Real>(eta_nodes)) {
        for (Index g = 0; g < x_nodes; ++g) {
            x.node[g] = (Real(1) + x.node[g]) / Real(2);
            x.weight[g] /= Real(2);
        }
    }

    // d xi = dx / x^2 up to the sign, and d/d xi = -x^2 d/dx.
    Form<Real> overlap() const { // (xi^2 - eta^2) f g
        const Real c = math::pi<Real>() * distance_ * distance_ * distance_ / Real(4);
        return {term(
                    Slope::none, [&](Real s) -> Real { return c / (s * s * s * s); }, one),
                term(
                    Slope::none, [&](Real s) -> Real { return -c / (s * s); },
                    [](Real e) -> Real { return e * e; })};
    }
    Form<Real> kinetic() const { // (xi^2 - 1) f_xi g_xi + (1 - eta^2) f_eta g_eta
        const Real c = math::pi<Real>() * distance_ / Real(2);
        return {term(
                    Slope::x, [&](Real s) -> Real { return c * (Real(1) - s * s); }, one),
                term(
                    Slope::eta, [&](Real s) -> Real { return c / (s * s); },
                    [](Real e) -> Real { return Real(1) - e * e; })};
    }
    // Unit charge at the first (sign 1) or the second focus (sign -1): (xi - sign eta) f g.
    Form<Real> attraction(Index sign) const {
        const Real c = math::pi<Real>() * distance_ * distance_ / Real(2);
        return {term(
                    Slope::none, [&](Real s) -> Real { return c / (s * s * s); }, one),
                term(
                    Slope::none, [&](Real s) -> Real { return -Real(sign) * c / (s * s); },
                    [](Real e) -> Real { return e; })};
    }

    // Volume element with the weights of both rules, eta by x.
    Matrix<Real> volume() const {
        Matrix<Real> result(std::ssize(eta.node), std::ssize(x.node));
        for (const auto& part : overlap())
            for (Index g = 0; g < result.columns(); ++g)
                for (Index h = 0; h < result.rows(); ++h)
                    result(h, g) += part.x[g] * part.eta[h];
        return result;
    }

    List<Real> legendre_argument() const { // 2x - 1
        List<Real> t;
        for (const Real& s : x.node)
            t.push_back(Real(2) * s - Real(1));
        return t;
    }

  private:
    using Slope = typename Term<Real>::Slope;
    static Real one(Real) { return Real(1); }

    template <class X, class Eta> Term<Real> term(Slope slope, const X& fx, const Eta& fe) const {
        Term<Real> result{slope, {}, {}};
        for (Index g = 0; g < std::ssize(x.node); ++g)
            result.x.push_back(x.weight[g] * fx(x.node[g]));
        for (Index h = 0; h < std::ssize(eta.node); ++h)
            result.eta.push_back(eta.weight[h] * fe(eta.node[h]));
        return result;
    }

    Real distance_;

  public:
    Rule<Real> x, eta;
};

// Functions x^power p_j(2x - 1) P_l(eta); the function (l, j) has the index l + eta.columns() * j.
template <class Real> struct Functions {
    Table<Real> x, eta;

    Functions(const Domain<Real>& domain, Index power, Index x_count, Index eta_count)
        : x(legendre(domain.legendre_argument(), x_count)),
          eta(legendre(domain.eta.node, eta_count)) {
        for (Index j = 0; j < x_count; ++j)
            for (Index g = 0; g < x.value.rows(); ++g) {
                const Real s = domain.x.node[g], p = x.value(g, j);
                const Real lower = math::integer_power(s, power - 1);
                x.value(g, j) = s * lower * p;
                x.slope(g, j) = Real(power) * lower * p + Real(2) * s * lower * x.slope(g, j);
            }
    }
    Index per_x() const { return eta.value.columns(); }
    Index count() const { return per_x() * x.value.columns(); }
};

// Matrix of one coordinate: sum over the nodes of part * f * g.
template <class Real> Matrix<Real> line(const List<Real>& part, const Matrix<Real>& f) {
    Matrix<Real> weighted = f.clone();
    for (Index j = 0; j < f.columns(); ++j)
        for (Index i = 0; i < f.rows(); ++i)
            weighted(i, j) *= part[i];
    return product(turn, f, keep, weighted);
}

template <class Real>
std::array<Matrix<Real>, 2> lines(const Term<Real>& term, const Functions<Real>& f) {
    using Slope = typename Term<Real>::Slope;
    return {line(term.x, term.slope == Slope::x ? f.x.slope : f.x.value),
            line(term.eta, term.slope == Slope::eta ? f.eta.slope : f.eta.value)};
}

template <class Real> Matrix<Real> matrix(const Form<Real>& form, const Functions<Real>& f) {
    Matrix<Real> result(f.count(), f.count());
    const Index inner = f.per_x();
    for (const auto& term : form) {
        const auto [in_x, in_eta] = lines(term, f);
        for (Index k = 0; k < in_x.columns(); ++k)
            for (Index m = 0; m < inner; ++m)
                for (Index j = 0; j < in_x.rows(); ++j)
                    for (Index l = 0; l < inner; ++l)
                        result(l + inner * j, m + inner * k) += in_x(j, k) * in_eta(l, m);
    }
    return result;
}

// Integrals of every function of f, every one of g and a function on the grid, which contains the
// volume element.
template <class Real>
Matrix<Real> weighted(const Functions<Real>& f, const Functions<Real>& g,
                      const Matrix<Real>& grid) {
    const auto pairs = [](const Matrix<Real>& a, const Matrix<Real>& b) {
        Matrix<Real> result(a.rows(), a.columns() * b.columns());
        for (Index k = 0; k < b.columns(); ++k)
            for (Index j = 0; j < a.columns(); ++j)
                for (Index i = 0; i < a.rows(); ++i)
                    result(i, j + a.columns() * k) = a(i, j) * b(i, k);
        return result;
    };
    const auto all = between(pairs(f.eta.value, g.eta.value), grid, pairs(f.x.value, g.x.value));
    const Index inner_f = f.per_x(), inner_g = g.per_x(), outer_f = f.x.value.columns();
    Matrix<Real> result(f.count(), g.count());
    for (Index k = 0; k < g.x.value.columns(); ++k)
        for (Index m = 0; m < inner_g; ++m)
            for (Index j = 0; j < outer_f; ++j)
                for (Index l = 0; l < inner_f; ++l)
                    result(l + inner_f * j, m + inner_g * k) =
                        all(l + inner_f * m, j + outer_f * k);
    return result;
}

// Values on the grid (eta by x) of the function with the coefficients c.
template <class Real> Matrix<Real> values(const Functions<Real>& f, const Real* c) {
    Matrix<Real> coefficients(f.per_x(), f.x.value.columns());
    std::copy_n(c, f.count(), coefficients.data());
    return product(keep, product(keep, f.eta.value, keep, coefficients), turn, f.x.value);
}

template <class Real> Matrix<Real> times(const Matrix<Real>& a, const Matrix<Real>& b) {
    Matrix<Real> result = a.clone();
    for (Index i = 0; i < a.rows() * a.columns(); ++i)
        result.data()[i] *= b.data()[i];
    return result;
}

// Inverse of the lower factor L of a positive matrix L L^T.
template <class Real> Matrix<Real> inverse_factor(Matrix<Real> a) {
    const Index n = a.rows();
    for (Index j = 0; j < n; ++j) {
        for (Index k = 0; k < j; ++k)
            for (Index i = j; i < n; ++i)
                a(i, j) -= a(i, k) * a(j, k);
        if (!(a(j, j) > Real(0)))
            throw Error(ErrorKind::numerical_failure, "reference: matrix is not positive");
        const Real root = math::sqrt(a(j, j));
        for (Index i = j; i < n; ++i)
            a(i, j) /= root;
    }
    Matrix<Real> inverse(n, n);
    for (Index j = 0; j < n; ++j) {
        inverse(j, j) = Real(1);
        for (Index k = j; k < n; ++k) {
            inverse(k, j) /= a(k, k);
            for (Index i = k + 1; i < n; ++i)
                inverse(i, j) -= a(i, k) * inverse(k, j);
        }
    }
    return inverse;
}

// The columns raw L^-T with raw^T S raw = L L^T: orthonormal in the metric S.
template <class Real>
Matrix<Real> orthonormalized(const Matrix<Real>& raw, const Matrix<Real>& metric) {
    return product(keep, raw, turn, inverse_factor(between(raw, metric, raw)));
}

// The linear equation of GRH-EQ-114 with the matrix A. The matrices in eta are diagonal for
// Legendre polynomials, so A falls into one matrix for each l; this is verified, not assumed.
template <class Real> class Potential {
  public:
    Potential(const Domain<Real>& domain, Index x_count, Index eta_count)
        : functions(domain, 1, x_count, eta_count) {
        List<Matrix<Real>> blocks;
        for (Index l = 0; l < eta_count; ++l)
            blocks.emplace_back(x_count, x_count);
        for (const auto& term : domain.kinetic()) {
            const auto [in_x, in_eta] = lines(term, functions);
            for (Index m = 0; m < eta_count; ++m)
                for (Index l = 0; l < eta_count; ++l) {
                    // Rounding of a sum over the nodes, with room for the largest derivatives.
                    const Real rounding =
                        Real(domain.eta.node.size() * 64) * scalar_traits<Real>::epsilon() *
                        math::sqrt(math::abs(in_eta(l, l) * in_eta(m, m)) + Real(1));
                    if (l == m)
                        add(blocks[l], Real(2) * in_eta(l, l), in_x); // twice the kinetic form
                    else if (!(math::abs(in_eta(l, m)) <= rounding))
                        throw Error(ErrorKind::numerical_failure,
                                    "reference: the rule in eta is not exact");
                }
        }
        for (auto& block : blocks)
            inverses_.push_back(inverse_factor(std::move(block)));
    }

    // L^-1 b for b_p = integral of v_p times the function on the grid: (rho|rho') is 4 pi times
    // the product of two of them.
    Matrix<Real> projection(const Matrix<Real>& grid) const {
        const auto b = between(functions.eta.value, grid, functions.x.value);
        Matrix<Real> result(b.columns(), b.rows());
        for (Index l = 0; l < b.rows(); ++l)
            for (Index j = 0; j < b.columns(); ++j)
                for (Index i = j; i < b.columns(); ++i)
                    result(i, l) += inverses_[l](i, j) * b(l, j);
        return result;
    }

    // Potential on the grid.
    Matrix<Real> field(const Matrix<Real>& projected) const {
        Matrix<Real> solution(functions.per_x(), projected.rows());
        const Real factor = Real(4) * math::pi<Real>();
        for (Index l = 0; l < solution.rows(); ++l)
            for (Index i = 0; i < solution.columns(); ++i)
                for (Index j = 0; j <= i; ++j)
                    solution(l, j) += factor * inverses_[l](i, j) * projected(i, l);
        return values(functions, solution.data());
    }

    // Exchange matrix (mu f|nu f) of the basis functions mu, nu in g with one orbital f on the
    // grid.
    void add_exchange(Matrix<Real>& sum, const Functions<Real>& g, const Matrix<Real>& f) const {
        const auto b = weighted(functions, g, f);
        const Index inner = functions.per_x(), outer = functions.x.value.columns();
        for (Index l = 0; l < inner; ++l) {
            Matrix<Real> part(outer, g.count());
            for (Index q = 0; q < g.count(); ++q)
                for (Index j = 0; j < outer; ++j)
                    part(j, q) = b(l + inner * j, q);
            const auto half = product(keep, inverses_[l], keep, part);
            multiply(turn, keep, Real(4) * math::pi<Real>(), half, half, Real(1), sum);
        }
    }

    // Number of functions in x and eta: orders of the factors that solve the equation.
    void put_sizes() const {
        std::cout << "potential_functions " << inverses_[0].rows() << ' ' << std::ssize(inverses_)
                  << '\n';
    }

    const Functions<Real> functions;

  private:
    List<Matrix<Real>> inverses_;
};

template <class Real> Real repulsion(const Matrix<Real>& a, const Matrix<Real>& b) {
    return Real(4) * math::pi<Real>() * dot(a, b);
}

// Gauss orders for which A and the integrals of v_p with two orbital functions are exact, text of
// GRH-EQ-114.
Index nodes(Index potential, Index orbital) {
    return std::max(potential + 1, orbital + (potential + 3) / 2);
}

template <class Real> Matrix<Real> eigen(Matrix<Real>& a) { // vectors replace a
    Matrix<Real> levels(a.rows(), 1);
    linalg::symmetric_eigen(a, levels.column(0));
    return levels;
}

template <class Real> Matrix<Real> some_columns(const Matrix<Real>& a, Index first, Index count) {
    Matrix<Real> result(a.rows(), count);
    std::copy_n(&a(0, first), a.rows() * count, result.data());
    return result;
}

template <class Real> struct Setting {
    Index z1, z2, potential_x, potential_eta, more;
    Real distance;

    explicit Setting(Arguments& arguments)
        : z1(arguments.integer("z1", 1)), z2(arguments.integer("z2")),
          potential_x(arguments.integer("potential_x", 1)),
          potential_eta(arguments.integer("potential_eta", 1)),
          more(arguments.integer("more_nodes")), distance(arguments.real<Real>("distance")) {
        if (!(distance > Real(0)))
            Arguments::fail("distance of the foci");
    }
};

void put_orders(Index x_nodes, Index eta_nodes) {
    std::cout << "gauss " << x_nodes << ' ' << eta_nodes << '\n';
}

template <class Real> class Solver {
  public:
    Solver(const Setting<Real>& setting, Index orbital_x, Index orbital_eta, Index occupied)
        : domain_(setting.distance, nodes(setting.potential_x, orbital_x) + setting.more,
                  nodes(setting.potential_eta, orbital_eta) + setting.more),
          functions_(domain_, 2, orbital_x, orbital_eta),
          potential_(domain_, setting.potential_x, setting.potential_eta),
          volume_(domain_.volume()), overlap_(matrix(domain_.overlap(), functions_)),
          kinetic_(matrix(domain_.kinetic(), functions_)), one_body_(kinetic_.clone()),
          occupied_(occupied), nuclear_(Real(setting.z1 * setting.z2) / setting.distance) {
        add(one_body_, -Real(setting.z1), matrix(domain_.attraction(1), functions_));
        add(one_body_, -Real(setting.z2), matrix(domain_.attraction(-1), functions_));
        // Columns that are orthonormal in the metric.
        frame_ = overlap_.clone();
        const auto levels = eigen(frame_);
        const Index n = functions_.count();
        metric_ = levels(0, 0) / levels(n - 1, 0);
        if (!(metric_ > Real(0)))
            throw Error(ErrorKind::numerical_failure, "reference: overlap is not positive");
        for (Index j = 0; j < n; ++j)
            for (Index i = 0; i < n; ++i)
                frame_(i, j) /= math::sqrt(levels(j, 0));
    }

    // `skipped` lowest orbitals stay empty; it is zero but for the test of the occupation. `seen`
    // receives the matrices whose orbitals the first two steps take.
    void run(const Real& threshold, Index limit, Index skipped,
             List<Matrix<Real>>* seen = nullptr) {
        put_orders(volume_.columns(), volume_.rows());
        potential_.put_sizes();
        std::cout << "orbital_functions " << functions_.x.value.columns() << ' '
                  << functions_.eta.value.columns() << '\n';
        put_count("functions", overlap_.rows());
        put("distance", measured_distance());
        put("metric", metric_);
        const auto lowest = orbitals(one_body_, 1).second;
        put("one_electron", between(lowest, one_body_, lowest)(0, 0));

        // Start: the field of two electrons in the lowest orbital. The bare operator would not do,
        // because 2s and 2p of one nucleus have the same energy in it.
        Matrix<Real> mixed = one_body_.clone();
        add(mixed, Real(1), two_electron(lowest));
        for (Index step = 1; step <= limit; ++step) {
            if (seen != nullptr && step <= 2)
                seen->push_back(mixed.clone());
            const auto c = orbitals(mixed, occupied_, skipped).second;
            const auto interaction = two_electron(c);
            Matrix<Real> fock = one_body_.clone();
            add(fock, Real(1), interaction);
            const Real residual = residual_norm(fock, c);
            if (residual <= threshold) {
                put_count("iterations", step);
                put("residual", residual);
                report(c, fock);
                return;
            }
            // Damping: the mean of the last matrix and the new one.
            for (Index i = 0; i < fock.rows() * fock.columns(); ++i)
                mixed.data()[i] = (mixed.data()[i] + fock.data()[i]) / Real(2);
        }
        throw Error(ErrorKind::numerical_failure,
                    "reference: no solution after " + std::to_string(limit) + " iterations");
    }

    // The first two matrices and what they must consist of: first = one_body + field of two
    // electrons in the lowest orbital, 2 second = first + fock, the Fock matrix of its orbitals.
    void put_path(const List<Matrix<Real>>& seen) const {
        if (seen.size() != 2)
            throw Error(ErrorKind::numerical_failure, "reference: no second step");
        Matrix<Real> fock = one_body_.clone();
        add(fock, Real(1), two_electron(orbitals(seen[0], occupied_).second));
        put("one_body", one_body_);
        put("field", two_electron(orbitals(one_body_, 1).second));
        put("first", seen[0]);
        put("second", seen[1]);
        put("fock", fock);
    }

  private:
    // Distance of the foci from the first volume element, GRH-EQ-112 with x = 1/xi.
    Real measured_distance() const {
        const Real s = domain_.x.node[0], e = domain_.eta.node[0];
        const Real rest = math::pi<Real>() / Real(4) * domain_.x.weight[0] * domain_.eta.weight[0] *
                          (Real(1) - s * s * e * e) / (s * s * s * s);
        return math::exp(math::log(volume_(0, 0) / rest) / Real(3));
    }

    // Levels and `count` eigenvectors above the `skipped` lowest, orthonormal in the metric.
    std::pair<Matrix<Real>, Matrix<Real>> orbitals(const Matrix<Real>& a, Index count,
                                                   Index skipped = 0) const {
        auto small = between(frame_, a, frame_);
        auto levels = eigen(small);
        const auto raw = product(keep, frame_, keep, some_columns(small, skipped, count));
        // Once more, because the frame has the rounding of a small eigenvalue of the overlap.
        return {std::move(levels), orthonormalized(raw, overlap_)};
    }

    // 2J - K of the orbitals.
    Matrix<Real> two_electron(const Matrix<Real>& c) const {
        const Index n = functions_.count();
        Matrix<Real> density(volume_.rows(), volume_.columns()), exchange(n, n);
        for (Index a = 0; a < c.columns(); ++a) {
            const auto f = values(functions_, &c(0, a));
            const auto heavy = times(volume_, f);
            add(density, Real(1), times(heavy, f));
            potential_.add_exchange(exchange, functions_, heavy);
        }
        const auto field = potential_.field(potential_.projection(density));
        auto result = weighted(functions_, functions_, times(volume_, field));
        for (Index i = 0; i < n * n; ++i)
            result.data()[i] = Real(2) * result.data()[i] - exchange.data()[i];
        return result;
    }

    // Norm of F c_a - sum_b S c_b eps_ba in the inverse metric.
    Real residual_norm(const Matrix<Real>& fock, const Matrix<Real>& c) const {
        auto rest = product(keep, fock, keep, c);
        add(rest, Real(-1),
            product(keep, product(keep, overlap_, keep, c), keep, between(c, fock, c)));
        const auto inner = product(turn, frame_, keep, rest);
        return math::sqrt(dot(inner, inner));
    }

    // Norm of F D S - S D F, D = C C^T, in the same metric: sqrt(2) times the residual.
    Real commutator(const Matrix<Real>& fock, const Matrix<Real>& c) const {
        const auto f = product(turn, frame_, keep, product(keep, fock, keep, c));
        const auto s = product(turn, frame_, keep, product(keep, overlap_, keep, c));
        const auto forward = product(keep, f, turn, s);
        Real sum(0);
        for (Index j = 0; j < forward.columns(); ++j)
            for (Index i = 0; i < forward.rows(); ++i) {
                const Real element = forward(i, j) - forward(j, i);
                sum += element * element;
            }
        return math::sqrt(sum);
    }

    void report(const Matrix<Real>& c, const Matrix<Real>& fock) const {
        Real kinetic(0), one_body(0), from_fock(0), interaction(0), defect(0);
        const auto t = between(c, kinetic_, c), h = between(c, one_body_, c),
                   f = between(c, fock, c), s = between(c, overlap_, c);
        List<Matrix<Real>> on_grid;
        for (Index a = 0; a < occupied_; ++a)
            on_grid.push_back(values(functions_, &c(0, a)));
        const auto projected = [&](Index a, Index b) {
            return potential_.projection(times(volume_, times(on_grid[a], on_grid[b])));
        };
        for (Index a = 0; a < occupied_; ++a) {
            kinetic += Real(2) * t(a, a);
            one_body += Real(2) * h(a, a);
            from_fock += h(a, a) + f(a, a);
            for (Index b = 0; b < occupied_; ++b) {
                const auto pair = projected(a, b);
                interaction +=
                    Real(2) * repulsion(projected(a, a), projected(b, b)) - repulsion(pair, pair);
                defect = math::max(defect, math::abs(s(a, b) - Real(a == b ? 1 : 0)));
            }
        }
        const Real energy = one_body + interaction + nuclear_;
        put("energy", energy);
        put("energy_fock", from_fock + nuclear_);
        put("nuclear", nuclear_);
        put("kinetic", kinetic);
        put("potential", (one_body - kinetic) + interaction + nuclear_);
        put("defect", defect);
        put("commutator", commutator(fock, c));
        const auto levels = orbitals(fock, 1).first;
        put("levels", std::vector<Real>(levels.data(), levels.data() + occupied_ + 1));
        auto block = f.clone(); // between the occupied orbitals; its eigenvalues are their levels
        const auto filled = eigen(block);
        put("occupied", std::vector<Real>(filled.data(), filled.data() + occupied_));
    }

    Domain<Real> domain_;
    Functions<Real> functions_;
    Potential<Real> potential_;
    Matrix<Real> volume_, overlap_, kinetic_, one_body_, frame_;
    Real metric_;
    Index occupied_;
    Real nuclear_;
};

template <class Real> void solve(Arguments& arguments, bool path) {
    const Setting<Real> setting(arguments);
    const Index electrons = arguments.integer("electrons", 2);
    const Index orbital_x = arguments.integer("orbital_x", 1);
    const Index orbital_eta = arguments.integer("orbital_eta", 1);
    const Real residual = arguments.real<Real>("residual");
    const Index iterations = arguments.integer("iterations", 1);
    const Index skipped = arguments.integer("skipped");
    arguments.finish();
    if (electrons % 2 != 0)
        Arguments::fail("odd number of electrons");
    if (orbital_x * orbital_eta <= electrons / 2 + skipped)
        Arguments::fail("too few functions");
    if (!(residual > Real(0)))
        Arguments::fail("limit of the residual");
    Solver<Real> solver(setting, orbital_x, orbital_eta, electrons / 2);
    if (!path)
        return solver.run(residual, iterations, skipped);
    if (skipped != 0)
        Arguments::fail("the path is that of the lowest orbitals");
    List<Matrix<Real>> seen;
    solver.run(residual, iterations, skipped, &seen);
    solver.put_path(seen);
}

// A 1s function at one focus on the grid, with its derivatives. r = R (1/x + side eta) / 2.
template <class Real> struct Atomic {
    Matrix<Real> value, slope_x, slope_eta;

    Atomic(const Domain<Real>& domain, const Real& distance, const Real& exponent, Index side)
        : value(std::ssize(domain.eta.node), std::ssize(domain.x.node)),
          slope_x(value.rows(), value.columns()), slope_eta(value.rows(), value.columns()) {
        const Real norm = math::sqrt(exponent * exponent * exponent / math::pi<Real>());
        const Real half = distance / Real(2);
        for (Index g = 0; g < value.columns(); ++g)
            for (Index h = 0; h < value.rows(); ++h) {
                const Real s = domain.x.node[g];
                const Real r = half * (Real(1) / s + Real(side) * domain.eta.node[h]);
                value(h, g) = norm * math::exp(-exponent * r);
                slope_x(h, g) = value(h, g) * exponent * half / (s * s);
                slope_eta(h, g) = -value(h, g) * exponent * half * Real(side);
            }
    }
};

template <class Real> void integrals(Arguments& arguments) {
    const Setting<Real> setting(arguments);
    const std::array<Real, 2> exponents{arguments.real<Real>("exponent_a"),
                                        arguments.real<Real>("exponent_b")};
    arguments.finish();
    if (!(exponents[0] > Real(0) && exponents[1] > Real(0)))
        Arguments::fail("exponents");
    const Domain<Real> domain(setting.distance, nodes(setting.potential_x, 0) + setting.more,
                              nodes(setting.potential_eta, 0) + setting.more);
    put_orders(std::ssize(domain.x.node), std::ssize(domain.eta.node));
    List<Atomic<Real>> functions;
    for (const Index side : {1, -1})
        for (const Real& exponent : exponents)
            functions.emplace_back(domain, setting.distance, exponent, side);

    const auto evaluate = [&](std::string_view name, const Form<Real>& form) {
        using Slope = typename Term<Real>::Slope;
        const Index n = std::ssize(functions);
        Matrix<Real> result(n, n);
        for (const auto& term : form) {
            const auto part = [&](const Atomic<Real>& f) -> const Matrix<Real>& {
                return term.slope == Slope::x     ? f.slope_x
                       : term.slope == Slope::eta ? f.slope_eta
                                                  : f.value;
            };
            for (Index j = 0; j < n; ++j)
                for (Index i = 0; i < n; ++i) {
                    const auto both = times(part(functions[i]), part(functions[j]));
                    for (Index g = 0; g < both.columns(); ++g)
                        for (Index h = 0; h < both.rows(); ++h)
                            result(i, j) += term.x[g] * term.eta[h] * both(h, g);
                }
        }
        put(name, result);
        return result;
    };
    // The overlap matrix is a metric that is not diagonal: X^T S X must be the unit matrix.
    const Matrix<Real> overlap = evaluate("overlap", domain.overlap());
    Matrix<Real> unit(overlap.rows(), overlap.columns());
    for (Index i = 0; i < unit.rows(); ++i)
        unit(i, i) = Real(1);
    const auto columns = orthonormalized(unit, overlap);
    put("orthonormal", between(columns, overlap, columns));
    evaluate("kinetic", domain.kinetic());
    evaluate("attraction1", domain.attraction(1));
    evaluate("attraction2", domain.attraction(-1));

    const Potential<Real> potential(domain, setting.potential_x, setting.potential_eta);
    potential.put_sizes();
    const auto density = [&](const Atomic<Real>& f) {
        return times(domain.volume(), times(f.value, f.value));
    };
    const auto first = density(functions[0]), second = density(functions[3]);
    Matrix<Real> difference = first.clone();
    add(difference, Real(-1), second);
    List<Real> results;
    for (const Matrix<Real>* rho :
         std::initializer_list<const Matrix<Real>*>{&first, &second, &difference}) {
        const Matrix<Real> projected = potential.projection(*rho);
        results.push_back(repulsion(projected, projected));
    }
    put("repulsion", results);
}

struct Run {
    template <class Real> void operator()(Arguments& arguments) const {
        put_precision<Real>();
        if (arguments.command() == "solve" || arguments.command() == "path")
            solve<Real>(arguments, arguments.command() == "path");
        else if (arguments.command() == "integrals")
            integrals<Real>(arguments);
        else
            Arguments::fail("command " + arguments.command());
    }
};

} // namespace
} // namespace mahoqc::gausslet_scf::reference

int main(int count, char** values) {
    return mahoqc::gausslet_scf::reference::reference_main(count, values,
                                                           mahoqc::gausslet_scf::reference::Run{});
}
