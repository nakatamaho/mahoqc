#pragma once
#include "mahoqc/gausslet/measure.hpp"

namespace mahoqc::gausslet {

// G0 measurement tool, no interface for G1.
// Equal-weight least squares on the sites |j| <= sites and 257 nodes of [-4, 4]
// by a truncated SVD, docs/verification/gausslet.md, record 4. The delivered
// coefficients are the stored numbers; `uncertainty` bounds the Euclidean
// distance of their vector from the exact truncated solution. It is never added
// to the discrepancy, which belongs to the delivered coefficients.
template <RealScalar Real> struct Fit {
    std::vector<Real> coefficients; // sites -sites ... sites
    Real uncertainty;
    std::array<Ball<Real>, 4> norms; // the arguments of Perturbation::distance
    Discrepancy<Real> holdout;
};

namespace detail {

// Perturbation of a truncated pseudoinverse, derived at GLT-EQ-108.
// With orthonormal factors U, V of the kept part, `kept` its least value s,
// U'', V'' the rejected exact factors and values at most `rejected`, defects
// eta give |U^T U''|, |V^T V''| <= angle.
// For the kept pseudoinverses M (computed) and N (exact)
//   M b - N b = M U'' U''^T b - (1 - M A) N b,
//   |M U''| <= angle/s, |1 - M A| on N b <= angle + eta/s.
// Outside a positive gap the numbers have no meaning, see `resolved`.
template <RealScalar Real> struct Perturbation {
    using B = Ball<Real>;
    B left, right;       // distances of the factors from orthonormal ones
    B kept, eta;         // s and the defect of the matrix
    B angle, turn, room; // room = 1 - turn
    bool resolved = false;

    Perturbation() = default;
    Perturbation(const B& l, const B& r, const B& s, const B& next, const B& defect)
        : left(l), right(r), kept(s), eta(defect) {
        const B rejected = next + eta, gap = kept - rejected;
        if (!(gap.value > gap.radius))
            return;
        angle = B((eta / gap).upper());
        turn = angle + eta / kept;
        room = B(Real(1)) - turn;
        resolved = room.value > room.radius;
    }

    // The bound of GLT-EQ-108. Norms of the target, of its rest outside the
    // kept space, of the computed coefficients and of their radii.
    Real distance(const B& target, const B& rest, const B& size, const B& spread) const {
        if (!resolved)
            throw Error(ErrorKind::numerical_failure, "Unresolved fit subspace");
        const B factors = (left + right + left * right) * target / kept;
        const B outside = rest + (angle + left * B(Real(2)) + left * left) * target;
        const B stored = spread + factors; // from the stored vector to M b
        return ((angle * outside / kept + turn * (size + stored)) / room + stored).upper();
    }
};

} // namespace detail

template <RealScalar Real> class LeastSquares {
    using B = Ball<Real>;

  public:
    static constexpr Index nodes = 257;
    static Position node(Index i) { return {i - 128, 5}; }

    // `bits` is the precision of the request: singular values are kept strictly
    // above 2^-floor(bits/2) times the largest, also at a wider working type.
    LeastSquares(Shapes<Real>& shapes, Index sites, Index bits)
        : LeastSquares(shapes, sites, bits, linalg::ThinSvd<Real>()) {}

    // Approximate thin factors may be supplied, wholly empty ones are computed.
    // They must have the dimensions of the matrix and finite entries; the values
    // must be nonnegative and nonincreasing from a positive first one (GLT-AS-002).
    // Orthogonality and reconstruction are measured here and enter the bounds.
    LeastSquares(Shapes<Real>& shapes, Index sites, Index bits, linalg::ThinSvd<Real> factors)
        : half(sites), svd(std::move(factors)) {
        if (sites < 1 || sites > 64)
            throw Error(ErrorKind::unsupported, "Fit window");
        if (bits < 2 || bits > Index(scalar_traits<Real>::precision()))
            throw Error(ErrorKind::unsupported, "Fit cutoff precision");
        columns = 2 * sites + 1;
        const bool supplied =
            !(empty(svd.left) && svd.values.size() == 0 && empty(svd.right_transpose));
        if (supplied)
            admit();
        linalg::Matrix<Real> stored(nodes, columns);
        B error;
        for (Index j = 0; j < columns; ++j)
            for (Index i = 0; i < nodes; ++i) {
                const B x = shapes(node(i), j - half);
                stored(i, j) = x.value;
                error = error + square(B(x.radius));
            }
        if (!supplied)
            svd = linalg::thin_svd<Real>(stored.view());
        const auto s = [&](Index k) { return B(svd.values(k)); };
        // Distances of both factors from orthonormal ones, and of the matrix.
        const B left = gap(nodes, [&](Index i, Index k) { return svd.left(i, k); });
        const B right = gap(columns, [&](Index i, Index k) { return svd.right_transpose(k, i); });
        B residual;
        for (Index j = 0; j < columns; ++j)
            for (Index i = 0; i < nodes; ++i) {
                const B sum = detail::total<Real>(0, columns, [&](Index k) -> B {
                    return B(svd.left(i, k)) * s(k) * B(svd.right_transpose(k, j));
                });
                residual = residual + square(sum - B(stored(i, j)));
            }
        const B left_gap(left.upper()), right_gap(right.upper());
        const B both = left_gap + right_gap + left_gap * right_gap;
        matrix = B(root(error).upper());
        product = B(root(residual).upper());
        eta = B((matrix + product + both * s(0)).upper());
        const B cut = B(detail::scale(Real(1), -(bits / 2)));
        rank = 0;
        while (rank < columns && svd.values(rank) > Real(cut.value * svd.values(0)))
            ++rank;
        if (rank == 0) // only a zero matrix
            throw Error(ErrorKind::numerical_failure, "Empty kept singular subspace");
        // Every exact singular value is within eta of the computed one.
        const auto separated = [](const B& large, const B& small) -> bool {
            return large.value - large.radius > small.upper();
        };
        const B least = s(rank - 1) - eta, next = (rank < columns ? s(rank) : B()) + eta;
        if (!separated(least, cut * (s(0) + eta)) ||
            (rank < columns && !separated(cut * (s(0) - eta), next)) ||
            !separated(s(rank - 1), next))
            throw Error(ErrorKind::numerical_failure, "Unresolved singular value cutoff");
        charge = detail::Perturbation<Real>(left_gap, right_gap, s(rank - 1),
                                            rank < columns ? s(rank) : B(), eta);
        if (!charge.resolved) // the coefficients would have no bound
            throw Error(ErrorKind::numerical_failure, "Unresolved fit subspace");
        for (Index i = 0; i < Polynomials<Real>::bins; ++i)
            for (Index j = 0; j < columns; ++j)
                holdout.push_back(shapes(Polynomials<Real>::bin_middle(i), j - half));
    }

    Fit<Real> operator()(const std::vector<B>& p) const {
        const auto value = [&](Position x) {
            const B y = detail::abscissa<Real>(x);
            B sum;
            for (std::size_t k = p.size(); k > 0; --k)
                sum = sum * y + p[k - 1];
            return sum;
        };
        std::vector<B> target, inner;
        for (Index i = 0; i < nodes; ++i)
            target.push_back(value(node(i)));
        for (Index k = 0; k < rank; ++k)
            inner.push_back(detail::total<Real>(0, nodes, [&](Index i) -> B {
                return B(svd.left(i, k)) * target[static_cast<std::size_t>(i)];
            }));
        Fit<Real> fit;
        B spread, size, norm, rest;
        for (Index j = 0; j < columns; ++j) {
            const B c = detail::total<Real>(0, rank, [&](Index k) -> B {
                return B(svd.right_transpose(k, j)) * inner[static_cast<std::size_t>(k)] /
                       B(svd.values(k));
            });
            fit.coefficients.push_back(c.value);
            spread = spread + square(B(c.radius));
            size = size + square(c);
        }
        for (Index i = 0; i < nodes; ++i) {
            const B y = detail::total<Real>(0, rank, [&](Index k) -> B {
                return B(svd.left(i, k)) * inner[static_cast<std::size_t>(k)];
            });
            const B& t = target[static_cast<std::size_t>(i)];
            rest = rest + square(t - y);
            norm = norm + square(t);
        }
        fit.norms = {root(norm), root(rest), root(size), root(spread)};
        fit.uncertainty = charge.distance(fit.norms[0], fit.norms[1], fit.norms[2], fit.norms[3]);
        std::vector<B> errors;
        for (Index i = 0; i < Polynomials<Real>::bins; ++i) {
            const B exact = value(Polynomials<Real>::bin_middle(i));
            errors.push_back(
                detail::total<Real>(0, columns,
                                    [&](Index j) -> B {
                                        return B(fit.coefficients[static_cast<std::size_t>(j)]) *
                                               holdout[static_cast<std::size_t>(i * columns + j)];
                                    }) -
                exact);
        }
        fit.holdout = summarize(std::move(errors));
        return fit;
    }

    Index half, columns = 0, rank = 0;
    linalg::ThinSvd<Real> svd;
    B matrix, product; // Frobenius norms: radii of the shapes, residual of the factors
    B eta;             // both and the two corrections to orthonormal factors
    detail::Perturbation<Real> charge;

  private:
    std::vector<B> holdout; // translated shapes, row by row

    static B square(const B& x) { return x * x; }

    static bool empty(const linalg::Matrix<Real>& x) { return x.rows() == 0 && x.columns() == 0; }

    // The assumptions of GLT-EQ-108 that no defect measures. An unordered value
    // could leave a rejected exact direction inside the kept space.
    void admit() const {
        const auto refuse = [](bool bad, const char* reason) {
            if (bad)
                throw Error(ErrorKind::invalid_input, reason);
        };
        const auto &u = svd.left, &v = svd.right_transpose;
        refuse(u.rows() != nodes || u.columns() != columns || svd.values.size() != columns ||
                   v.rows() != columns || v.columns() != columns,
               "Invalid fit factor dimensions");
        for (Index k = 0; k < columns; ++k) {
            refuse(!math::is_finite(svd.values(k)), "Nonfinite fit factors");
            for (Index i = 0; i < nodes; ++i)
                refuse(!math::is_finite(u(i, k)), "Nonfinite fit factors");
            for (Index j = 0; j < columns; ++j)
                refuse(!math::is_finite(v(k, j)), "Nonfinite fit factors");
        }
        refuse(!(svd.values(0) > 0), "Zero fit singular values");
        for (Index k = 1; k < columns; ++k) {
            refuse(svd.values(k) < 0, "Negative fit singular value");
            refuse(svd.values(k) > svd.values(k - 1), "Unordered fit singular values");
        }
    }

    // Frobenius norm of X^T X - 1, which bounds the distance of X from its
    // orthonormal polar factor.
    template <class Entry> B gap(Index rows, const Entry& entry) const {
        B sum;
        for (Index k = 0; k < columns; ++k)
            for (Index l = 0; l < columns; ++l) {
                const B x = detail::total<Real>(
                    0, rows, [&](Index i) -> B { return B(entry(i, k)) * B(entry(i, l)); });
                sum = sum + square(k == l ? x - B(Real(1)) : x);
            }
        return root(sum);
    }
};

} // namespace mahoqc::gausslet
