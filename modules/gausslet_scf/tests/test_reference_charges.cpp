#include "mahoqc/core/math.hpp"
#include "reference.hpp"

#include <cfenv>
#include <functional>

// Route 1 to the Hartree-Fock energies of He, Be, H2 and LiH (G3, part C): charges inside a
// surface. Test code; it uses linalg only and nothing of the gausslet line.
//
// GRH-EQ-111 (one nucleus, coordinate t = r), GRH-EQ-112 and GRH-EQ-113 (two nuclei, t = xi and
// y = eta) of docs/derivations/gausslet/gausslet-rhf.md. Both are the same sums on a grid of
// panels in t and Gauss nodes in y; one nucleus is the case with l = 0 and one node in y.
//
//   Q_l(t)     = int^t P_l(s) sigma_l(s) ds,  sigma_l = int g(t,y) rho P_l(y) dy,
//   Phi_l(t)   = a_l P_l(t) int_t^inf k_l(s) Q_l(s) ds,
//   (rho|rho') = sum_l b_l int k_l Q_l Q'_l dt.
//
//   nuclei  g             k_l                    a_l                b_l
//   one     1             1/r^2                  1                  1       rho for u_a u_b
//   two     xi^2 - eta^2  1/((xi^2-1) P_l^2)     (2l+1) pi R^2 / 2  (2l+1) pi^2 R^5 / 8
//
// Beyond the last node T the charge stays Q_l(T) for every l. The integral of k_l from T on is
// 1/T for one nucleus. For two it is sum_{n>l} 1/(n P_(n-1)(T) P_n(T)): with the second solution
// q_l of the equation of Legendre, (q_l/P_l)' = -k_l and P_n q_(n-1) - P_(n-1) q_n = 1/n.

namespace {
using namespace mahoqc;
using gausslet_scf::reference::Arguments;
using gausslet_scf::reference::put;
using gausslet_scf::reference::put_count;
using gausslet_scf::reference::put_precision;
using linalg::Matrix;
using linalg::Transpose;

template <RealScalar Real> using View = linalg::ConstMatrixView<Real>;

template <RealScalar Real> Real square(const Real& x) { return x * x; }

template <RealScalar Real> Real ratio(Index numerator, Index denominator) {
    return Real(math::from_integer<Real>(numerator) / math::from_integer<Real>(denominator));
}

std::size_t at(Index i) { return static_cast<std::size_t>(i); }

// P_0 to P_count(x) and their derivatives.
template <RealScalar Real> struct Legendre {
    std::vector<Real> value, slope;

    Legendre(const Real& x, Index count) : value(at(count + 1)), slope(at(count + 1)) {
        value[0] = Real(1);
        slope[0] = Real(0);
        if (count > 0) {
            value[1] = x;
            slope[1] = Real(1);
        }
        for (Index n = 1; n < count; ++n) {
            const Real odd = math::from_integer<Real>(2 * n + 1);
            value[at(n + 1)] =
                (odd * x * value[at(n)] - math::from_integer<Real>(n) * value[at(n - 1)]) /
                math::from_integer<Real>(n + 1);
            slope[at(n + 1)] = slope[at(n - 1)] + odd * value[at(n)];
        }
    }
};

// Gauss-Legendre rule on [-1, 1], nodes ascending, by Newton's iteration.
template <RealScalar Real> struct Gauss {
    std::vector<Real> node, weight;

    explicit Gauss(Index order) : node(at(order)), weight(at(order)) {
        for (Index i = 0; i < order; ++i) {
            Real x = -math::cos(Real(math::pi<Real>() * ratio<Real>(4 * i + 3, 4 * order + 2)));
            Real slope = Real(1);
            for (int step = 0;; ++step) {
                const Legendre<Real> p(x, order);
                slope = p.slope[at(order)];
                const Real change = p.value[at(order)] / slope;
                x -= change;
                if (math::abs(change) <= 4 * scalar_traits<Real>::epsilon())
                    break;
                if (step == 60)
                    throw Error(ErrorKind::not_converged, "reference: Gauss nodes");
            }
            slope = Legendre<Real>(x, order).slope[at(order)];
            node[at(i)] = x;
            weight[at(i)] = 2 / ((1 - x * x) * slope * slope);
        }
    }
};

template <RealScalar Real> struct Geometry {
    Real z1, z2, distance; // distance 0: one nucleus with the charge z1
    bool two() const { return distance > 0; }
};

struct Orders {
    Index panel, nodes, largest; // nodes in t for each panel, nodes in y, largest l
};

template <RealScalar Real> struct Grid {
    Geometry<Real> geometry;
    std::vector<Real> ends; // of the panels, from the origin (0 or 1) on
    Index order, panels, angular, moments;
    std::vector<Real> t, weight, half; // weight contains the half width of the panel
    std::vector<Real> y;
    Matrix<Real> inner;          // row i: integral from the start of a panel to node i, width 2
    Matrix<Real> legendre;       // P_l(y), nodes by l
    Matrix<Real> projector;      // the same times the weights in y
    Matrix<Real> growth, kernel; // P_l(t) and k_l(t), nodes by l
    std::vector<Real> beyond;    // integral of k_l from the last end on
    std::vector<Real> factor_a, factor_b;
    // For every point, y fastest: weights of the overlap, of the two parts of the kinetic energy,
    // of the attraction by each nucleus, and g.
    std::vector<Real> volume, slope_t, slope_y, attraction1, attraction2, charge;

    Grid(const Geometry<Real>& g, std::vector<Real> panel_ends, const Orders& orders)
        : geometry(g), ends(std::move(panel_ends)), order(orders.panel),
          panels(static_cast<Index>(ends.size()) - 1), angular(g.two() ? orders.nodes : 1),
          moments(g.two() ? orders.largest + 1 : 1), inner(order, order),
          legendre(angular, moments), projector(angular, moments), growth(order * panels, moments),
          kernel(order * panels, moments) {
        std::feclearexcept(FE_ALL_EXCEPT);
        radial_nodes();
        const Gauss<Real> rule(angular);
        for (Index q = 0; q < angular; ++q) {
            y.push_back(rule.node[at(q)]);
            // One nucleus has no integral over y.
            const Real w = g.two() ? rule.weight[at(q)] : Real(1);
            const Legendre<Real> p(y.back(), moments - 1);
            for (Index l = 0; l < moments; ++l) {
                legendre(q, l) = p.value[at(l)];
                projector(q, l) = w * p.value[at(l)];
            }
            y_weight_.push_back(w);
        }
        potentials();
        for (Index i = 0; i < nodes(); ++i)
            for (Index q = 0; q < angular; ++q)
                point(t[at(i)], y[at(q)], Real(weight[at(i)] * y_weight_[at(q)]));
        // The large Legendre polynomials must stay inside the range of the type.
        if (std::fetestexcept(FE_OVERFLOW | FE_INVALID | FE_DIVBYZERO) != 0)
            throw Error(ErrorKind::numerical_failure, "reference: overflow in the grid");
    }

    Index nodes() const { return order * panels; }
    Index points() const { return order * angular; } // of one panel

  private:
    std::vector<Real> y_weight_;

    void radial_nodes() {
        const Gauss<Real> rule(order);
        for (Index k = 0; k < panels; ++k) {
            const Real start = ends[at(k)], width = (ends[at(k + 1)] - start) / 2;
            half.push_back(width);
            for (Index i = 0; i < order; ++i) {
                t.push_back(start + width * (1 + rule.node[at(i)]));
                weight.push_back(width * rule.weight[at(i)]);
            }
        }
        // The polynomial through the nodes, expanded in Legendre polynomials, and
        // (2n+1) int_-1^x P_n = P_(n+1)(x) - P_(n-1)(x).
        for (Index j = 0; j < order; ++j) {
            const Legendre<Real> source(rule.node[at(j)], order);
            for (Index i = 0; i < order; ++i) {
                const Legendre<Real> p(rule.node[at(i)], order);
                Real sum = 1 + rule.node[at(i)];
                for (Index n = 1; n < order; ++n)
                    sum += source.value[at(n)] * (p.value[at(n + 1)] - p.value[at(n - 1)]);
                inner(i, j) = rule.weight[at(j)] * sum / 2;
            }
        }
    }

    void potentials() {
        const Real& distance = geometry.distance;
        const Real pi = math::pi<Real>(), last = ends.back();
        for (Index i = 0; i < nodes(); ++i) {
            const Real x = t[at(i)];
            const Legendre<Real> p(x, moments - 1);
            for (Index l = 0; l < moments; ++l) {
                growth(i, l) = geometry.two() ? p.value[at(l)] : Real(1);
                kernel(i, l) = geometry.two() ? Real(1 / ((x * x - 1) * square(p.value[at(l)])))
                                              : Real(1 / (x * x));
            }
        }
        if (!geometry.two()) {
            beyond = {Real(1 / last)};
            factor_a = factor_b = {Real(1)};
            return;
        }
        if (last < 2)
            Arguments::fail("outer end too small for the sum beyond it");
        // P_n(T) >= T P_(n-1)(T) for T >= 1, by the recurrence and induction. So each term is at
        // most 1/T^2 of the one before, and with T >= 2 all terms after `terms` together are below
        // epsilon^2 times the first term of the shortest sum, l = moments - 1. More terms would
        // change nothing and leave the range of binary64.
        Index terms = moments;
        for (Real left = Real(1); left > square(scalar_traits<Real>::epsilon()); ++terms)
            left /= square(last);
        const Legendre<Real> p(last, terms);
        beyond.assign(at(moments), Real(0));
        Real sum = Real(0);
        for (Index n = terms; n > 0; --n) {
            sum += 1 / (math::from_integer<Real>(n) * p.value[at(n - 1)] * p.value[at(n)]);
            if (n <= moments)
                beyond[at(n - 1)] = sum;
        }
        for (Index l = 0; l < moments; ++l) {
            const Real odd = math::from_integer<Real>(2 * l + 1);
            factor_a.push_back(odd * pi * square(distance) / 2);
            factor_b.push_back(odd * square(pi) * math::integer_power(distance, Index(5)) / 8);
        }
    }

    void point(const Real& x, const Real& eta, const Real& w) {
        if (!geometry.two()) {
            volume.push_back(w);
            slope_t.push_back(w / 2);
            slope_y.push_back(Real(0));
            attraction1.push_back(w / x);
            attraction2.push_back(Real(0));
            charge.push_back(Real(1));
            return;
        }
        const Real& distance = geometry.distance;
        const Real pi = math::pi<Real>(), g = x * x - eta * eta;
        volume.push_back(pi * distance * square(distance) / 4 * g * w);
        slope_t.push_back(pi * distance / 2 * (x * x - 1) * w);
        slope_y.push_back(pi * distance / 2 * (1 - eta * eta) * w);
        attraction1.push_back(pi * square(distance) / 2 * (x - eta) * w);
        attraction2.push_back(pi * square(distance) / 2 * (x + eta) * w);
        charge.push_back(g);
    }
};

// Functions at the points of one panel, points by functions.
template <RealScalar Real> struct Samples {
    Matrix<Real> value, slope_t, slope_y;
    Index radial = 0, angular = 0; // sizes of the two tables of a product basis
    Samples(Index points, Index functions)
        : value(points, functions), slope_t(points, functions), slope_y(points, functions) {}
};
template <RealScalar Real> struct Functions {
    Index count;
    std::function<Samples<Real>(const Grid<Real>&, Index panel)> sample;
};

// exp(-x/2) L_n^(k)(x) times its norm, and the derivative in x.
template <RealScalar Real> struct Laguerre {
    std::vector<Real> value, slope;

    Laguerre(const Real& x, Index count, Index k) : value(at(count)), slope(at(count)) {
        Real last = Real(0), present = math::exp(Real(-x / 2)), below = Real(0);
        Real norm = Real(1); // Gamma(n+k+1)/n!
        for (Index i = 1; i <= k; ++i)
            norm *= math::from_integer<Real>(i);
        for (Index n = 0; n < count; ++n) {
            // d L_n^(k)/dx = - sum_{m<n} L_m^(k)
            const Real scale = 1 / math::sqrt(norm);
            value[at(n)] = scale * present;
            slope[at(n)] = scale * (-below - present / 2);
            below += present;
            const Real m = math::from_integer<Real>(n + 1);
            const Real next = ((math::from_integer<Real>(2 * n + k + 1) - x) * present -
                               math::from_integer<Real>(n + k) * last) /
                              m;
            last = present;
            present = next;
            norm *= math::from_integer<Real>(n + k + 1) / m;
        }
    }
};

// One nucleus: u(r) = r exp(-decay r) L_n^(2)(2 decay r). Two: exp(-decay (xi-1)) L_i(2 decay
// (xi-1)) P_j(eta).
template <RealScalar Real> Functions<Real> basis(Index radial, Index angular, const Real& decay) {
    const auto sample = [=](const Grid<Real>& grid, Index panel) {
        const bool two = grid.geometry.two();
        Samples<Real> result(grid.points(), radial * angular);
        std::vector<Legendre<Real>> faces;
        for (const Real& y : grid.y)
            faces.emplace_back(y, angular - 1);
        result.angular = std::ssize(faces.front().value);
        for (Index i = 0; i < grid.order; ++i) {
            const Real t = grid.t[at(panel * grid.order + i)];
            const Real x = 2 * decay * (two ? Real(t - 1) : t);
            const Laguerre<Real> f(x, radial, two ? 0 : 2);
            result.radial = std::ssize(f.value);
            for (Index j = 0; j < result.angular; ++j)
                for (Index n = 0; n < result.radial; ++n) {
                    Real value = f.value[at(n)], slope = 2 * decay * f.slope[at(n)];
                    if (!two) {
                        slope = value + t * slope;
                        value *= t;
                    }
                    for (Index q = 0; q < grid.angular; ++q) {
                        const Legendre<Real>& p = faces[at(q)];
                        const Index row = i * grid.angular + q, column = j * result.radial + n;
                        result.value(row, column) = value * p.value[at(j)];
                        result.slope_t(row, column) = slope * p.value[at(j)];
                        result.slope_y(row, column) = value * p.slope[at(j)];
                    }
                }
        }
        return result;
    };
    return {radial * angular, sample};
}

// Normalized 1s functions with the given exponents: all at the first nucleus, then all at the
// second one if there is one.
template <RealScalar Real> Functions<Real> one_s(const std::vector<Real>& exponents, bool two) {
    const Index single = static_cast<Index>(exponents.size()), count = two ? 2 * single : single;
    const auto sample = [=](const Grid<Real>& grid, Index panel) {
        Samples<Real> result(grid.points(), count);
        for (Index row = 0; row < grid.points(); ++row)
            for (Index column = 0; column < count; ++column) {
                const Real t = grid.t[at(panel * grid.order + row / grid.angular)];
                const Real& zeta = exponents[at(column % single)];
                const Real cube = zeta * zeta * zeta;
                if (!two) {
                    const Real f = 2 * math::sqrt(cube) * math::exp(Real(-zeta * t));
                    result.value(row, column) = t * f;
                    result.slope_t(row, column) = (1 - zeta * t) * f;
                    continue;
                }
                const Real side = column < single ? Real(1) : Real(-1);
                const Real scale = zeta * grid.geometry.distance / 2;
                const Real f =
                    math::sqrt(Real(cube / math::pi<Real>())) *
                    math::exp(Real(-scale * (t + side * grid.y[at(row % grid.angular)])));
                result.value(row, column) = f;
                result.slope_t(row, column) = -scale * f;
                result.slope_y(row, column) = -scale * side * f;
            }
        return result;
    };
    return {count, sample};
}

template <RealScalar Real>
void add_product(const Matrix<Real>& left, const Matrix<Real>& right, Matrix<Real>& sum) {
    linalg::multiply(Transpose::transpose, Transpose::none, Real(1), left.view(), right.view(),
                     Real(1), sum.view());
}

// result = diag(w) F for as many weights as rows. The long loops of this program run on plain
// columns, because they decide its time in a build with sanitizers.
template <RealScalar Real>
void scale_rows(const Matrix<Real>& f, const Real* weights, Matrix<Real>& result) {
    const Index rows = f.rows();
    for (Index j = 0; j < f.columns(); ++j) {
        const Real* from = f.data() + j * rows;
        Real* to = result.data() + j * rows;
        for (Index i = 0; i < rows; ++i)
            to[i] = weights[i] * from[i];
    }
}

// sum += F^T diag(w) F, with the weights of the points of one panel from `first` on.
template <RealScalar Real>
void add_weighted(const Matrix<Real>& f, const std::vector<Real>& weights, Index first,
                  Matrix<Real>& sum) {
    Matrix<Real> scaled(f.rows(), f.columns());
    scale_rows(f, weights.data() + first, scaled);
    add_product(f, scaled, sum);
}

template <RealScalar Real> struct OneBody {
    Matrix<Real> overlap, kinetic, attraction1, attraction2; // attraction by unit charges
    Index radial = 0, angular = 0;                           // as in the samples
};

// The values of the functions, one matrix for each panel, are kept for what follows.
template <RealScalar Real>
OneBody<Real> one_body(const Grid<Real>& grid, const Functions<Real>& functions,
                       std::vector<Matrix<Real>>& values) {
    const Index n = functions.count;
    OneBody<Real> result{Matrix<Real>(n, n), Matrix<Real>(n, n), Matrix<Real>(n, n),
                         Matrix<Real>(n, n)};
    for (Index k = 0; k < grid.panels; ++k) {
        Samples<Real> f = functions.sample(grid, k);
        const Index first = k * grid.points();
        add_weighted(f.value, grid.volume, first, result.overlap);
        add_weighted(f.slope_t, grid.slope_t, first, result.kinetic);
        add_weighted(f.slope_y, grid.slope_y, first, result.kinetic);
        add_weighted(f.value, grid.attraction1, first, result.attraction1);
        add_weighted(f.value, grid.attraction2, first, result.attraction2);
        values.push_back(std::move(f.value));
        result.radial = f.radial;
        result.angular = f.angular;
    }
    return result;
}

// The charges Q_l of several densities, panel by panel from the inside outward.
template <RealScalar Real> class Charges {
  public:
    Charges(const Grid<Real>& grid, Index densities)
        : grid_(grid), inside_(grid.moments, densities) {}

    // Densities at the points of the next panel, points by densities. Q_l at its nodes, with the
    // node fastest, then l: one column for each density.
    Matrix<Real> next(const Matrix<Real>& densities) {
        const Index order = grid_.order, moments = grid_.moments, count = inside_.columns();
        const Index first = panel_ * order;
        Matrix<Real> weighted(grid_.points(), count), sigma(moments, count);
        scale_rows(densities, grid_.charge.data() + panel_ * grid_.points(), weighted);
        Matrix<Real> source(order * moments, count), result(order * moments, count);
        for (Index i = 0; i < order; ++i) {
            linalg::multiply(Transpose::transpose, Transpose::none, Real(1), grid_.projector.view(),
                             View<Real>(weighted.block(i * grid_.angular, 0, grid_.angular, count)),
                             Real(0), sigma.view());
            for (Index l = 0; l < moments; ++l) {
                const Real growth = grid_.growth(first + i, l);
                const Real* from = sigma.data() + l;
                Real* to = source.data() + i + l * order;
                for (Index m = 0; m < count; ++m)
                    to[m * order * moments] = growth * from[m * moments];
            }
        }
        linalg::multiply(Transpose::none, Transpose::none, grid_.half[at(panel_)],
                         grid_.inner.view(),
                         View<Real>(source.data(), order, moments * count, order), Real(0),
                         linalg::MatrixView<Real>(result.data(), order, moments * count, order));
        for (Index m = 0; m < count; ++m)
            for (Index l = 0; l < moments; ++l) {
                const Real before = inside_(l, m);
                const Real *from = source.data() + (l + m * moments) * order,
                           *weight = grid_.weight.data() + first;
                Real* to = result.data() + (l + m * moments) * order;
                Real all = Real(0);
                for (Index i = 0; i < order; ++i) {
                    to[i] += before;
                    all += weight[i] * from[i];
                }
                inside_(l, m) += all;
            }
        ++panel_;
        return result;
    }

    // After the last panel: the charges that stay beyond it.
    const Matrix<Real>& inside() const { return inside_; }

  private:
    const Grid<Real>& grid_;
    Matrix<Real> inside_;
    Index panel_ = 0;
};

// sum += (rho_m|rho_n) for all pairs, last line of GRH-EQ-113. `densities(k)` are the values at the
// points of panel k.
template <RealScalar Real, class Densities>
void add_repulsion(const Grid<Real>& grid, Index count, const Densities& densities,
                   Matrix<Real>& sum) {
    Charges<Real> charges(grid, count);
    for (Index k = 0; k < grid.panels; ++k) {
        const Matrix<Real> q = charges.next(densities(k));
        std::vector<Real> roots;
        for (Index l = 0; l < grid.moments; ++l)
            for (Index i = 0; i < grid.order; ++i) {
                const Index node = k * grid.order + i;
                roots.push_back(math::sqrt(
                    Real(grid.factor_b[at(l)] * grid.weight[at(node)] * grid.kernel(node, l))));
            }
        Matrix<Real> scaled(q.rows(), count);
        scale_rows(q, roots.data(), scaled);
        add_product(scaled, scaled, sum);
    }
    Matrix<Real> outer = charges.inside().clone();
    for (Index m = 0; m < count; ++m)
        for (Index l = 0; l < grid.moments; ++l)
            outer(l, m) *= math::sqrt(Real(grid.factor_b[at(l)] * grid.beyond[at(l)]));
    add_product(outer, outer, sum);
}

// The potential of one density at all points, formed from the outside inward.
template <RealScalar Real>
std::vector<Real> potential(const Grid<Real>& grid, const std::vector<Matrix<Real>>& density) {
    Charges<Real> charges(grid, 1);
    std::vector<Matrix<Real>> q;
    for (const Matrix<Real>& panel : density)
        q.push_back(charges.next(panel));
    std::vector<Real> outside(at(grid.moments)), result(at(grid.panels * grid.points()));
    for (Index l = 0; l < grid.moments; ++l)
        outside[at(l)] = grid.beyond[at(l)] * charges.inside()(l, 0);
    for (Index k = grid.panels - 1; k >= 0; --k)
        for (Index l = 0; l < grid.moments; ++l) {
            Real all = Real(0);
            std::vector<Real> field(at(grid.order));
            for (Index i = 0; i < grid.order; ++i) {
                const Index node = k * grid.order + i;
                field[at(i)] = grid.kernel(node, l) * q[at(k)](i + l * grid.order, 0);
                all += grid.weight[at(node)] * field[at(i)];
            }
            for (Index i = 0; i < grid.order; ++i) {
                Real below = Real(0);
                for (Index j = 0; j < grid.order; ++j)
                    below += grid.inner(i, j) * field[at(j)];
                const Index node = k * grid.order + i;
                const Real part = grid.factor_a[at(l)] * grid.growth(node, l) *
                                  (outside[at(l)] + all - grid.half[at(k)] * below);
                for (Index y = 0; y < grid.angular; ++y)
                    result[at(node * grid.angular + y)] += part * grid.legendre(y, l);
            }
            outside[at(l)] += all;
        }
    return result;
}

template <RealScalar Real> Matrix<Real> product(View<Real> left, View<Real> right) {
    Matrix<Real> result(left.rows(), right.columns());
    linalg::multiply(Transpose::none, Transpose::none, Real(1), left, right, Real(0),
                     result.view());
    return result;
}

template <RealScalar Real>
Matrix<Real> transformed(const Matrix<Real>& x, const Matrix<Real>& matrix) { // X^T M X
    const Matrix<Real> right = product<Real>(matrix.view(), x.view());
    Matrix<Real> result(x.columns(), x.columns());
    add_product(x, right, result);
    return result;
}

// 2 J - K of the occupied orbitals, in the basis whose values are given for every panel.
template <RealScalar Real>
Matrix<Real> interaction(const Grid<Real>& grid, const std::vector<Matrix<Real>>& values,
                         const Matrix<Real>& c) {
    const Index n = c.rows();
    std::vector<Matrix<Real>> orbitals, density;
    for (const Matrix<Real>& f : values) {
        orbitals.push_back(product<Real>(f.view(), c.view()));
        density.emplace_back(grid.points(), 1);
        for (Index a = 0; a < c.columns(); ++a)
            for (Index i = 0; i < grid.points(); ++i)
                density.back()(i, 0) += square(orbitals.back()(i, a));
    }
    std::vector<Real> field = potential(grid, density);
    for (std::size_t i = 0; i < field.size(); ++i)
        field[i] *= 2 * grid.volume[i];
    Matrix<Real> result(n, n), exchange(n, n);
    for (Index k = 0; k < grid.panels; ++k)
        add_weighted(values[at(k)], field, k * grid.points(), result);
    for (Index a = 0; a < c.columns(); ++a)
        add_repulsion(
            grid, n,
            [&](Index k) {
                Matrix<Real> pairs(grid.points(), n);
                scale_rows(values[at(k)], orbitals[at(k)].data() + a * grid.points(), pairs);
                return pairs;
            },
            exchange);
    for (Index j = 0; j < n; ++j)
        for (Index i = 0; i < n; ++i)
            result(i, j) -= exchange(i, j);
    return result;
}

// Ascending eigenvalues; the matrix becomes the eigenvectors.
template <RealScalar Real> std::vector<Real> diagonalize(Matrix<Real>& matrix) {
    std::vector<Real> values(at(matrix.rows()));
    linalg::symmetric_eigen(matrix.view(),
                            linalg::VectorView<Real>(values.data(), matrix.rows(), 1));
    return values;
}

// X with X^T S X = 1; all functions are kept. `least` is the smallest eigenvalue of S over the
// largest one.
template <RealScalar Real> Matrix<Real> orthonormal(const Matrix<Real>& overlap, Real& least) {
    Matrix<Real> x = overlap.clone();
    const std::vector<Real> values = diagonalize(x);
    least = values.front() / values.back();
    if (!(least > 0))
        throw Error(ErrorKind::numerical_failure, "reference: the overlap is not positive");
    for (Index j = 0; j < x.columns(); ++j)
        for (Index i = 0; i < x.rows(); ++i)
            x(i, j) /= math::sqrt(values[at(j)]);
    // One step against rounding: X (3 - X^T S X)/2.
    Matrix<Real> step = transformed(x, overlap);
    for (Index j = 0; j < x.columns(); ++j)
        for (Index i = 0; i < x.columns(); ++i)
            step(i, j) = (i == j ? ratio<Real>(3, 2) : Real(0)) - step(i, j) / 2;
    return product<Real>(x.view(), step.view());
}

// Weights with the sum 1 that make the combined error vector shortest, from the products of the
// error vectors; elimination with exchange of rows in the bordered system.
template <RealScalar Real> std::vector<Real> shortest(const Matrix<Real>& products) {
    const Index n = products.rows();
    Real scale = Real(0);
    for (Index i = 0; i < n; ++i)
        scale = math::max(scale, products(i, i));
    Matrix<Real> a(n + 1, n + 2);
    for (Index i = 0; i < n; ++i) {
        for (Index j = 0; j < n; ++j)
            a(i, j) = products(i, j) / scale;
        a(i, n) = a(n, i) = Real(1);
    }
    a(n, n + 1) = Real(1);
    for (Index k = 0; k <= n; ++k) {
        Index best = k;
        for (Index i = k + 1; i <= n; ++i)
            if (math::abs(a(i, k)) > math::abs(a(best, k)))
                best = i;
        for (Index j = 0; j < n + 2; ++j)
            std::swap(a(k, j), a(best, j));
        for (Index i = 0; i <= n; ++i)
            if (i != k) {
                const Real f = a(i, k) / a(k, k);
                for (Index j = k; j < n + 2; ++j)
                    a(i, j) -= f * a(k, j);
            }
    }
    std::vector<Real> result;
    for (Index i = 0; i < n; ++i)
        result.push_back(a(i, n + 1) / a(i, i));
    return result;
}

// Closed-shell equations in the basis, by extrapolation of Fock matrices: that combination of the
// last ones whose combined commutator F D - D F is shortest, D = C C^T for one spin.
template <RealScalar Real> struct SelfConsistent {
    static constexpr std::size_t kept = 8;

    Index steps = 0;
    Real residual = Real(0), commutator = Real(0), one_electron = Real(0), least = Real(0),
         defect = Real(0);
    Real kinetic = Real(0), energy = Real(0); // energy of the electrons
    std::vector<Real> levels; // of the final Fock matrix: the lowest ones, one more than occupied
    std::vector<Real> filled; // eigenvalues of its block between the occupied orbitals
    Index size = 0;           // of the matrices
    Index radial = 0, angular = 0; // of the tables that made the functions
    Real decay = Real(0);          // of the functions that were used

    // `skipped` lowest orbitals stay empty; it is zero but for the test of the occupation.
    bool solve(const Grid<Real>& grid, const Functions<Real>& functions, Index occupied,
               Index skipped, const Real& threshold, Index limit) {
        std::vector<Matrix<Real>> values;
        const OneBody<Real> parts = one_body(grid, functions, values);
        size = parts.overlap.rows();
        radial = parts.radial;
        angular = parts.angular;
        decay = measured_decay(grid, values);
        const Matrix<Real> x = orthonormal(parts.overlap, least);
        const Index n = functions.count;
        Matrix<Real> h(n, n);
        for (Index j = 0; j < n; ++j)
            for (Index i = 0; i < n; ++i)
                h(i, j) = parts.kinetic(i, j) - grid.geometry.z1 * parts.attraction1(i, j) -
                          grid.geometry.z2 * parts.attraction2(i, j);
        const Matrix<Real> core = transformed(x, h), kinetic_part = transformed(x, parts.kinetic);
        Matrix<Real> vectors = core.clone();
        one_electron = diagonalize(vectors).front();
        std::vector<Matrix<Real>> focks, errors;
        for (steps = 1;; ++steps) {
            Matrix<Real> c(n, occupied); // in the orthonormal basis
            for (Index a = 0; a < occupied; ++a)
                for (Index i = 0; i < n; ++i)
                    c(i, a) = vectors(i, a + skipped);
            Matrix<Real> f =
                transformed(x, interaction(grid, values, product<Real>(x.view(), c.view())));
            for (Index j = 0; j < n; ++j)
                for (Index i = 0; i < n; ++i)
                    f(i, j) += core(i, j);
            measure(core, kinetic_part, f, c);
            const Matrix<Real> image = product<Real>(f.view(), c.view());
            Matrix<Real> error(n, n); // F D - D F
            linalg::multiply(Transpose::none, Transpose::transpose, Real(1), image.view(), c.view(),
                             Real(0), error.view());
            linalg::multiply(Transpose::none, Transpose::transpose, Real(-1), c.view(),
                             image.view(), Real(1), error.view());
            if (residual <= threshold) {
                Matrix<Real> norm(1, 1);
                linalg::multiply(Transpose::transpose, Transpose::none, Real(1), flat(error),
                                 flat(error), Real(0), norm.view());
                commutator = math::sqrt(norm(0, 0));
                defect = measured_defect(parts.overlap, product<Real>(x.view(), c.view()));
                Matrix<Real> block = transformed(c, f);
                filled = diagonalize(block);
                levels = diagonalize(f);
                levels.resize(at(occupied + 1));
                return true;
            }
            if (steps == limit)
                return false;
            focks.push_back(std::move(f));
            errors.push_back(std::move(error));
            if (focks.size() > kept) {
                focks.erase(focks.begin());
                errors.erase(errors.begin());
            }
            vectors = combined(focks, errors);
            diagonalize(vectors);
        }
    }

  private:
    // The first function is exp(-decay s), s the distance from the start of the grid, for one
    // nucleus times s: its decay between the first and the last point.
    static Real measured_decay(const Grid<Real>& grid, const std::vector<Matrix<Real>>& values) {
        const Real first = grid.t.front(), last = grid.t.back();
        const Matrix<Real>& end = values.back();
        Real quotient = values.front()(0, 0) / end(end.rows() - 1, 0);
        if (!grid.geometry.two())
            quotient *= last / first;
        return math::log(quotient) / (last - first);
    }

    static View<Real> flat(const Matrix<Real>& matrix) { // as one column
        const Index size = matrix.rows() * matrix.columns();
        return View<Real>(matrix.data(), size, 1, size);
    }

    static Matrix<Real> combined(const std::vector<Matrix<Real>>& focks,
                                 const std::vector<Matrix<Real>>& errors) {
        const Index m = static_cast<Index>(focks.size()), n = focks.front().rows();
        Matrix<Real> products(m, m);
        for (Index i = 0; i < m; ++i)
            for (Index j = 0; j < m; ++j)
                linalg::multiply(Transpose::transpose, Transpose::none, Real(1),
                                 flat(errors[at(i)]), flat(errors[at(j)]), Real(0),
                                 products.block(i, j, 1, 1));
        const std::vector<Real> weights = shortest(products);
        Matrix<Real> result(n, n);
        for (Index i = 0; i < m; ++i) {
            const Real weight = weights[at(i)];
            const Real* from = focks[at(i)].data();
            Real* to = result.data();
            for (Index k = 0; k < n * n; ++k)
                to[k] += weight * from[k];
        }
        return result;
    }

    // Energies and the norm of F c_a - sum_b c_b (c_b . F c_a) over all orbitals.
    void measure(const Matrix<Real>& core, const Matrix<Real>& kinetic_part, const Matrix<Real>& f,
                 const Matrix<Real>& c) {
        const Matrix<Real> image = product<Real>(f.view(), c.view());
        const Matrix<Real> epsilon = transformed(c, f), h = transformed(c, core);
        const Matrix<Real> t = transformed(c, kinetic_part);
        const Matrix<Real> inside = product<Real>(c.view(), epsilon.view());
        Real norm = Real(0);
        kinetic = energy = Real(0);
        for (Index a = 0; a < c.columns(); ++a) {
            for (Index i = 0; i < c.rows(); ++i)
                norm += square(Real(image(i, a) - inside(i, a)));
            kinetic += 2 * t(a, a);
            energy += h(a, a) + epsilon(a, a);
        }
        residual = math::sqrt(norm);
    }

    static Real measured_defect(const Matrix<Real>& overlap, const Matrix<Real>& c) {
        const Matrix<Real> s = transformed(c, overlap);
        Real result = Real(0);
        for (Index a = 0; a < c.columns(); ++a)
            for (Index b = 0; b < c.columns(); ++b)
                result = math::max(result, math::abs(Real(s(a, b) - (a == b ? 1 : 0))));
        return result;
    }
};

// Panels to 1.5^k/(8 Z) for one nucleus and xi - 1 = 1.6^k/8 for two. With one nucleus the last
// end is the largest one below `outer`, with two the first one not below it; it is then multiplied
// by `stretch`.
template <RealScalar Real>
std::vector<Real> panel_ends(const Geometry<Real>& g, const Real& outer, const Real& stretch,
                             bool halved) {
    const Real origin = g.two() ? Real(1) : Real(0);
    const Real growth = g.two() ? ratio<Real>(8, 5) : ratio<Real>(3, 2);
    std::vector<Real> lengths;
    Real next = g.two() ? ratio<Real>(1, 8) : Real(1 / (8 * g.z1));
    for (; next < outer; next *= growth)
        lengths.push_back(next);
    if (g.two())
        lengths.push_back(next);
    if (lengths.size() < 2 || !(stretch * lengths.back() > lengths[lengths.size() - 2]))
        Arguments::fail("outer end");
    lengths.back() *= stretch;
    std::vector<Real> result{origin};
    Real last = Real(0);
    for (const Real& x : lengths) {
        if (halved)
            result.push_back(origin + (last + x) / 2);
        result.push_back(origin + x);
        last = x;
    }
    return result;
}

template <RealScalar Real> void solve(Arguments& arguments, const Grid<Real>& grid) {
    const Index electrons = arguments.integer("electrons", 2);
    const Index radial = arguments.integer("radial", 1), angular = arguments.integer("angular", 1);
    const Real decay = arguments.real<Real>("decay"), threshold = arguments.real<Real>("residual");
    const Index limit = arguments.integer("iterations", 1);
    const Index skipped = arguments.integer("skipped");
    arguments.finish();
    const Functions<Real> functions = basis(radial, angular, decay);
    if (electrons % 2 != 0 || electrons / 2 + skipped >= functions.count ||
        (!grid.geometry.two() && angular != 1))
        Arguments::fail("electrons or functions");
    SelfConsistent<Real> state;
    const bool converged = state.solve(grid, functions, electrons / 2, skipped, threshold, limit);
    if (!converged)
        throw Error(ErrorKind::not_converged, "reference: residual " +
                                                  format_decimal(state.residual) + " after " +
                                                  std::to_string(state.steps) + " iterations");
    const Geometry<Real>& g = grid.geometry;
    const Real nuclear = g.two() ? Real(g.z1 * g.z2 / g.distance) : Real(0);
    put_count("functions", state.size);
    std::cout << "orbital_functions " << state.radial << ' ' << state.angular << '\n';
    put("decay", state.decay);
    put_count("iterations", state.steps);
    put("residual", state.residual);
    put("commutator", state.commutator); // sqrt(2) times the residual, formed from F D - D F
    put("energy", Real(state.energy + nuclear));
    put("nuclear", nuclear);
    put("kinetic", state.kinetic);
    put("potential", Real(state.energy - state.kinetic + nuclear));
    put("levels", state.levels);
    put("occupied", state.filled);
    put("one_electron", state.one_electron);
    put("defect", state.defect);
    put("metric", state.least);
}

template <RealScalar Real> void integrals(Arguments& arguments, const Grid<Real>& grid) {
    const std::vector<Real> exponents{arguments.real<Real>("exponent_a"),
                                      arguments.real<Real>("exponent_b")};
    arguments.finish();
    const bool two = grid.geometry.two();
    const Functions<Real> functions = one_s(exponents, two);
    std::vector<Matrix<Real>> values;
    const OneBody<Real> parts = one_body(grid, functions, values);
    put("overlap", parts.overlap);
    put("kinetic", parts.kinetic);
    put("attraction1", parts.attraction1);
    if (two)
        put("attraction2", parts.attraction2);
    // a^2, b^2 and a^2 - b^2, with b at the second nucleus if there is one.
    const Index b = two ? 3 : 1;
    const auto densities = [&](Index k) {
        const Matrix<Real>& f = values[at(k)];
        Matrix<Real> result(grid.points(), 3);
        for (Index i = 0; i < grid.points(); ++i) {
            result(i, 0) = square(f(i, 0));
            result(i, 1) = square(f(i, b));
            result(i, 2) = result(i, 0) - result(i, 1);
        }
        return result;
    };
    Matrix<Real> by_charges(3, 3);
    add_repulsion(grid, 3, densities, by_charges);
    put("repulsion", std::vector<Real>{by_charges(0, 0), by_charges(1, 1), by_charges(2, 2)});
    // The same with the potential, as the Coulomb matrix uses it.
    std::vector<Real> by_potential;
    for (Index m = 0; m < 3; ++m) {
        std::vector<Matrix<Real>> density;
        for (Index k = 0; k < grid.panels; ++k) {
            const Matrix<Real> all = densities(k);
            density.emplace_back(grid.points(), 1);
            for (Index i = 0; i < grid.points(); ++i)
                density.back()(i, 0) = all(i, m);
        }
        const std::vector<Real> field = potential(grid, density);
        Real sum = Real(0);
        for (Index k = 0; k < grid.panels; ++k)
            for (Index i = 0; i < grid.points(); ++i) {
                const Index point = k * grid.points() + i;
                sum += grid.volume[at(point)] * density[at(k)](i, 0) * field[at(point)];
            }
        by_potential.push_back(sum);
    }
    put("repulsion_potential", by_potential);
}

struct Run {
    template <RealScalar Real> void operator()(Arguments& arguments) const {
        Geometry<Real> geometry{arguments.real<Real>("z1"), arguments.real<Real>("z2"),
                                arguments.real<Real>("distance")};
        if (!(geometry.z1 > 0) || geometry.z2 < 0 || geometry.distance < 0 ||
            geometry.two() != (geometry.z2 > 0))
            Arguments::fail("nuclei");
        const Orders orders{arguments.integer("order", 2), arguments.integer("nodes", 1),
                            arguments.integer("largest")};
        const Real outer = arguments.real<Real>("outer"), stretch = arguments.real<Real>("stretch");
        const bool halved = arguments.integer("halved") == 1;
        const Grid<Real> grid(geometry, panel_ends(geometry, outer, stretch, halved), orders);
        // Sizes of the arrays that all integrals use.
        put_precision<Real>();
        put_count("points", std::ssize(grid.volume));
        std::cout << "orders " << grid.inner.rows() << ' ' << grid.projector.rows() << ' '
                  << grid.projector.columns() - 1 << '\n';
        put("ends", grid.ends);
        if (arguments.command() == "solve")
            solve(arguments, grid);
        else if (arguments.command() == "integrals")
            integrals(arguments, grid);
        else
            Arguments::fail("command " + arguments.command());
    }
};

} // namespace

int main(int argc, char** argv) {
    return mahoqc::gausslet_scf::reference::reference_main(argc, argv, Run{});
}
