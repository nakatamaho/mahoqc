#include "equation.hpp"

#include "mahoqc/core/error.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/core/scalar_traits.hpp"
#include "mahoqc/linalg/metric.hpp"
#include "mahoqc/linalg/operations.hpp"

#include <type_traits>
#include <utility>

namespace mahoqc::response_gradient::detail {
namespace {
using linalg::ConstMatrixView;
using linalg::ConstVectorView;
using linalg::Matrix;
using linalg::MatrixView;
using linalg::Vector;
using linalg::VectorView;
using enum linalg::Transpose;

template <RealScalar R>
Matrix<R> product(linalg::Transpose left, linalg::Transpose right, const R& factor,
                  ConstMatrixView<R> a, ConstMatrixView<R> b) {
    Matrix<R> c(left == none ? a.rows() : a.columns(), right == none ? b.columns() : b.rows());
    linalg::multiply(left, right, factor, a, b, R(0), c.view());
    return c;
}

// Both triangles get the middle of their values.
template <RealScalar R> void symmetrize(Matrix<R>& a) {
    for (Index q = 0; q < a.columns(); ++q)
        for (Index p = 0; p < q; ++p)
            a(p, q) = a(q, p) = a(p, q) + (a(q, p) - a(p, q)) / R(2);
}

template <RealScalar R>
Matrix<R> over_functions(ConstMatrixView<R> c, ConstMatrixView<R> over_orbitals) {
    const Matrix<R> half = product<R>(none, none, R(1), c, over_orbitals);
    Matrix<R> result = product<R>(none, transpose, R(1), half, c);
    symmetrize(result);
    return result;
}

template <RealScalar R> void add(Matrix<R>& to, const Matrix<R>& term) {
    for (Index q = 0; q < to.columns(); ++q)
        for (Index p = 0; p < to.rows(); ++p)
            to(p, q) += term(p, q);
}

void require(bool finite, const std::string& what) {
    if (!finite)
        throw Error(ErrorKind::numerical_failure, "Orbital response: nonfinite " + what);
}
template <RealScalar R> void require_finite(const Matrix<R>& a, const std::string& what) {
    for (Index q = 0; q < a.columns(); ++q)
        for (Index p = 0; p < a.rows(); ++p)
            require(math::is_finite(a(p, q)), what);
}

// The larger magnitude; a value that is not finite stays.
template <RealScalar R> void raise(R& largest, const R& x) {
    if (math::is_finite(largest) && !(math::abs(x) <= largest))
        largest = math::abs(x);
}

// The smallest positive number of a type without subnormal numbers, zero for the others. There a
// quotient below it is lost or rounded up to it, and a level at the end of the range makes of this
// an error as large as Theta itself.
template <RealScalar R> R smallest_without_subnormals() {
    const R smallest = scalar_traits<R>::smallest_normal();
    return smallest / R(2) == R(0) ? smallest : R(0);
}

const char* spin_name(std::size_t set, std::size_t sets) {
    return sets == 1 ? "closed-shell" : set == 0 ? "alpha" : "beta";
}
} // namespace

template <RealScalar R> ConstMatrixView<R> Equation<R>::Set::holes() const {
    return orbitals.coefficients.block(0, 0, orbitals.coefficients.rows(), occupied);
}
template <RealScalar R> ConstMatrixView<R> Equation<R>::Set::particles() const {
    return orbitals.coefficients.block(0, occupied, orbitals.coefficients.rows(), virtuals);
}

template <RealScalar R>
Equation<R>::Equation(const ResponseOrbitals<R>& orbitals, const CorrelationDensities<R>& densities,
                      const scf::ScfProblem<R>& problem, bool compensated, const R& floor)
    : densities_(densities), problem_(problem), method_(orbitals.method), compensated_(compensated),
      floor_(floor), spins_(densities.spin_summed ? 2 : 1) {
    for (const ResponseSpin<R>& s : orbitals.spins) {
        const Index v = s.coefficients.columns() - s.occupied;
        sets_.push_back({s, s.occupied, v, size_});
        size_ += s.occupied * v;
    }
    y_ = Vector<R>(size_);
    levels_ = Vector<R>(size_);
    std::vector<Matrix<R>> d;
    for (std::size_t at = 0; at < sets_.size(); ++at) {
        const auto& [s, o, v, offset] = sets_[at];
        const CorrelationSet<R>& given = densities.sets[at];
        const Index n = o + v;
        const Matrix<R> theta = product<R>(transpose, none, R(1), s.coefficients, given.theta);
        Matrix<R> fixed(n, n);
        for (Index q = 0; q < n; ++q)
            for (Index p = 0; p < n; ++p)
                fixed(p, q) = given.correction(p, q);
        // Implements RSP-EQ-003. `smallest` is a power of two: its product with a divisor from one
        // on is exact, and with a smaller one not above the magnitude of any number but zero.
        const R smallest = smallest_without_subnormals<R>();
        for (const Index i : s.active)
            for (const Index m : s.frozen) {
                const R divisor = R(2) * (s.energies(i) - s.energies(m));
                if (theta(m, i) != R(0) && math::abs(theta(m, i)) < smallest * divisor)
                    throw Error(ErrorKind::numerical_failure,
                                "Orbital response: a multiplier between frozen and active orbitals "
                                "is below the range of the scalar type");
                fixed(m, i) = fixed(i, m) = theta(m, i) / divisor;
            }
        for (Index i = 0; i < o; ++i)
            for (Index a = 0; a < v; ++a) {
                const Index x = offset + a + v * i;
                levels_(x) = s.energies(o + a) - s.energies(i);
                y_(x) = (theta(i, o + a) - theta(o + a, i)) / R(2);
            }
        if (size_ > 0)
            d.push_back(over_functions<R>(s.coefficients, fixed));
        fixed_.push_back(std::move(fixed));
    }
    if (size_ == 0)
        return;
    // Implements the right-hand side of RSP-EQ-004 and RSP-EQ-006.
    const std::vector<Matrix<R>> g = two_electron(std::move(d));
    for (std::size_t at = 0; at < sets_.size(); ++at) {
        const Set& set = sets_[at];
        Matrix<R> part(set.virtuals, set.occupied);
        virtual_occupied(set, g[at], part);
        for (Index i = 0; i < set.occupied; ++i)
            for (Index a = 0; a < set.virtuals; ++a)
                y_(set.offset + a + set.virtuals * i) -= part(a, i);
    }
}

// G^sigma[D] of RSP-EQ-001 for each set; for RHF, where d is a sum over the spins, 2 G-bar[D],
// so that the formulas for one spin hold for the sum.
template <RealScalar R>
std::vector<Matrix<R>> Equation<R>::two_electron(std::vector<Matrix<R>> d) const {
    // With one set the density of the build is d + d.
    auto part = scf::two_electron_part<R>(problem_, method_, d.front(), d.back(), compensated_);
    std::vector<Matrix<R>> g;
    g.push_back(std::move(part.alpha));
    if (sets_.size() == 2)
        g.push_back(std::move(part.beta));
    return g;
}

template <RealScalar R>
void Equation<R>::virtual_occupied(const Set& set, const Matrix<R>& over_functions,
                                   MatrixView<R> result) const {
    const Matrix<R> half = product<R>(none, none, R(1), over_functions, set.holes());
    linalg::multiply(transpose, none, R(1), set.particles(), half, R(0), result);
}

// Implements the products of RSP-EQ-005 and RSP-EQ-006.
template <RealScalar R> void Equation<R>::apply(ConstVectorView<R> v, VectorView<R> image) const {
    const Index k = problem_.overlap.rows();
    std::vector<Matrix<R>> d;
    for (const Set& set : sets_) {
        Matrix<R> z(k, k);
        if (set.occupied > 0 && set.virtuals > 0) {
            const ConstMatrixView<R> block(v.data() + set.offset, set.virtuals, set.occupied,
                                           set.virtuals);
            const Matrix<R> half = product<R>(none, none, R(1), set.particles(), block);
            const Matrix<R> one = product<R>(none, transpose, R(1), half, set.holes());
            for (Index q = 0; q < k; ++q)
                for (Index p = 0; p < k; ++p)
                    z(p, q) = one(p, q) + one(q, p);
        }
        d.push_back(std::move(z));
    }
    const std::vector<Matrix<R>> g = two_electron(std::move(d));
    for (std::size_t at = 0; at < sets_.size(); ++at) {
        const Set& set = sets_[at];
        if (set.occupied > 0 && set.virtuals > 0)
            virtual_occupied(
                set, g[at],
                MatrixView<R>(image.data() + set.offset, set.virtuals, set.occupied, set.virtuals));
    }
    for (Index x = 0; x < size_; ++x)
        image(x) += levels_(x) * v(x);
}

template <RealScalar R>
void Equation<R>::precondition(ConstVectorView<R> v, VectorView<R> image) const {
    for (Index x = 0; x < size_; ++x)
        image(x) = v(x) / math::max(R(math::abs(levels_(x))), floor_);
}

template <RealScalar R>
RelaxedDensities<R> Equation<R>::relax(const Vector<R>& z, const Vector<R>& residuals,
                                       bool truncated, std::vector<Matrix<R>>* returned) const {
    const Index k = problem_.overlap.rows();
    RelaxedDensities<R> out;
    out.spin_summed = densities_.spin_summed;
    std::vector<Matrix<R>> copies;
    for (std::size_t at = 0; at < sets_.size(); ++at) {
        const auto& [s, o, v, offset] = sets_[at];
        Matrix<R> d = fixed_[at].clone();
        for (Index i = 0; i < o; ++i)
            for (Index a = 0; a < v; ++a)
                d(o + a, i) = d(i, o + a) = z(offset + a + v * i);
        const std::string name = spin_name(at, sets_.size());
        require_finite(d, name + " relaxed density over the orbitals");
        out.relaxed_ao.push_back(over_functions<R>(s.coefficients, d));
        require_finite(out.relaxed_ao.back(), name + " relaxed density over the basis functions");
        out.relaxed.push_back(std::move(d));
        copies.push_back(out.relaxed_ao.back().clone());
    }
    const std::vector<Matrix<R>> g = two_electron(std::move(copies));

    out.energy_weighted = Matrix<R>(k, k);
    out.energy_weighted_correlation = Matrix<R>(k, k);
    Matrix<R> modes(k, truncated ? k : 0), modes_correlation(k, truncated ? k : 0);
    std::vector<Matrix<R>> generalized; // X over the orbitals
    for (std::size_t at = 0; at < sets_.size(); ++at) {
        const auto& [s, o, v, offset] = sets_[at];
        const Index n = o + v;
        const ConstMatrixView<R> c = s.coefficients;
        // Implements RSP-EQ-002 with rows over the functions; without 2 F C n first.
        const Matrix<R> fc = product<R>(none, none, R(1), s.fock_ao, c);
        const Matrix<R> gc = product<R>(none, none, R(1), g[at], sets_[at].holes());
        Matrix<R> x = product<R>(none, none, R(2), fc, out.relaxed[at]);
        for (Index p = 0; p < n; ++p)
            for (Index m = 0; m < k; ++m) {
                x(m, p) += densities_.sets[at].theta(m, p);
                if (p < o)
                    x(m, p) += R(2) * gc(m, p);
            }
        const std::string name = spin_name(at, sets_.size());
        // Implements the correlation part of RSP-EQ-007 and RSP-EQ-010.
        Matrix<R> w = product<R>(transpose, none, R(1), c, x);
        for (Index q = 0; q < n; ++q)
            for (Index p = 0; p <= q; ++p)
                w(p, q) = w(q, p) = (w(p, q) + w(q, p)) / R(4);
        add(out.energy_weighted_correlation, over_functions<R>(c, w));
        if (truncated)
            linalg::multiply(none, transpose, R(1), x, c, R(1), modes_correlation.view());
        for (Index p = 0; p < o; ++p)
            for (Index m = 0; m < k; ++m)
                x(m, p) += R(2) * spins_ * fc(m, p);
        require_finite(x, name + " generalized matrix");
        generalized.push_back(product<R>(transpose, none, R(1), c, x));
        require_finite(generalized.back(), name + " generalized matrix over the orbitals");
        // The reference part, in the order of the gradient of M5: P (F P).
        const Matrix<R> fp = product<R>(none, none, R(1), s.fock_ao, s.density);
        linalg::multiply(none, none, spins_, s.density, fp, R(1), out.energy_weighted.view());
        // Implements the matrix of RSP-EQ-008.
        if (truncated)
            for (Index q = 0; q < k; ++q)
                for (Index p = 0; p < k; ++p)
                    modes(p, q) += R(2) * spins_ * fp(p, q);
    }
    symmetrize(out.energy_weighted);
    add(out.energy_weighted, out.energy_weighted_correlation);
    require_finite(out.energy_weighted_correlation,
                   "correlation part of the energy-weighted density");
    require_finite(out.energy_weighted, "energy-weighted density");
    if (truncated) {
        add(modes, modes_correlation);
        require_finite(modes_correlation, "correlation part of the matrix of the dropped modes");
        require_finite(modes, "matrix of the dropped modes");
        out.truncation = std::move(modes);
        out.truncation_correlation = std::move(modes_correlation);
    }
    // Implements RSP-EQ-011.
    for (const Set& set : sets_)
        for (Index i = 0; i < set.occupied; ++i)
            for (Index a = 0; a < set.virtuals; ++a)
                out.energy_correction += R(2) * z(set.offset + a + set.virtuals * i) *
                                         set.orbitals.fock(set.occupied + a, i);
    require(math::is_finite(out.energy_correction), "energy correction");
    measure(out, generalized, residuals);
    if (returned != nullptr)
        *returned = std::move(generalized);
    return out;
}

template <RealScalar R>
void Equation<R>::measure(RelaxedDensities<R>& out, const std::vector<Matrix<R>>& generalized,
                          const Vector<R>& residuals) const {
    ResponseValues<R>& m = out.measured;
    for (std::size_t at = 0; at < sets_.size(); ++at) {
        const auto& [s, o, v, offset] = sets_[at];
        const Index n = o + v;
        const Matrix<R>&d = out.relaxed[at], &x = generalized[at];
        Matrix<R> off(n, n); // f - epsilon
        for (Index q = 0; q < n; ++q)
            for (Index p = 0; p < n; ++p) {
                off(p, q) = p == q ? R(s.fock(p, q) - s.energies(p)) : s.fock(p, q);
                if ((p < o) == (q < o))
                    raise(m.level_defect, off(p, q));
                else if (p >= o)
                    raise(m.coupling, off(p, q));
            }
        const Matrix<R> left = product<R>(none, none, R(1), off, d),
                        right = product<R>(none, none, R(1), d, off);
        for (Index q = 0; q < n; ++q)
            for (Index p = 0; p < n; ++p) {
                const R difference = x(p, q) - x(q, p);
                raise(m.asymmetry, difference);
                // Implements RSP-EQ-111, for RHF its sum over the spins.
                R expected = left(p, q) - right(p, q);
                if (q < o && p >= o)
                    expected += spins_ * off(p, q) - residuals(offset + p - o + v * q);
                if (p < o && q >= o)
                    expected += residuals(offset + q - o + v * p) - spins_ * off(p, q);
                raise(m.asymmetry_defect, R(difference - R(2) * expected));
            }
        if (s.labels.empty())
            continue;
        if (!m.species_relaxed)
            m.species_relaxed = m.species_energy_weighted = R(0);
        // Both matrices are C (...) C^T, so that C^T S on both sides gives the orbitals back.
        const Matrix<R> sc = linalg::multiply_accurate<R>(problem_.overlap, s.coefficients);
        const auto between = [&](const Matrix<R>& matrix, R& largest) {
            const Matrix<R> half = product<R>(none, none, R(1), matrix, sc);
            const Matrix<R> over = product<R>(transpose, none, R(1), sc, half);
            for (Index q = 0; q < n; ++q)
                for (Index p = 0; p < n; ++p)
                    if (s.labels[static_cast<std::size_t>(p)].species !=
                        s.labels[static_cast<std::size_t>(q)].species)
                        raise(largest, over(p, q));
        };
        between(out.relaxed_ao[at], *m.species_relaxed);
        between(out.energy_weighted, *m.species_energy_weighted);
    }
    // The coupling is an element of the input.
    require(math::is_finite(m.level_defect), "difference of Fock matrix and levels");
    require(math::is_finite(m.asymmetry), "asymmetry of the generalized matrix");
    require(math::is_finite(m.asymmetry_defect), "defect of RSP-EQ-111");
    if (m.species_relaxed) {
        require(math::is_finite(*m.species_relaxed), "relaxed density between species");
        require(math::is_finite(*m.species_energy_weighted),
                "energy-weighted density between species");
    }
}

template class Equation<Binary32>;
template class Equation<Binary64>;
#if defined(MAHOQC_ENABLE_BINARY128)
template class Equation<Binary128>;
#endif
#if defined(MAHOQC_ENABLE_MPFR)
template class Equation<MultiPrecision>;
#endif

} // namespace mahoqc::response_gradient::detail
