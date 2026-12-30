#include "equation.hpp"

#include "matrices.hpp"

#include "mahoqc/core/scalar_traits.hpp"
#include "mahoqc/linalg/metric.hpp"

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

// Both triangles get the middle of their values.
template <RealScalar R> void symmetrize(Matrix<R>& a) {
    for (Index q = 0; q < a.columns(); ++q)
        for (Index p = 0; p < q; ++p)
            a(p, q) = a(q, p) = a(p, q) + (a(q, p) - a(p, q)) / R(2);
}

template <RealScalar R>
Matrix<R> over_functions(ConstMatrixView<R> c, ConstMatrixView<R> over_orbitals) {
    Matrix<R> result = between<R>(c, over_orbitals, c);
    symmetrize(result);
    return result;
}

// The smallest positive number of a type without subnormal numbers, zero for the others. There a
// quotient below it is lost or rounded up to it, and a level at the end of the range makes of this
// an error as large as Theta itself.
template <RealScalar R> R smallest_without_subnormals() {
    const R smallest = scalar_traits<R>::smallest_normal();
    return smallest / R(2) == R(0) ? smallest : R(0);
}

// Whether a set has a number other than zero between its occupied and its virtual orbitals.
template <RealScalar R>
bool has_mixed_block(const ResponseOrbitals<R>& orbitals, const CorrelationDensities<R>& given) {
    for (std::size_t at = 0; at < given.sets.size(); ++at) {
        const ConstMatrixView<R>& d = given.sets[at].correction;
        const Index o = orbitals.spins[at].occupied;
        for (Index i = 0; i < o; ++i)
            for (Index a = o; a < d.rows(); ++a)
                if (d(a, i) != R(0))
                    return true;
    }
    return false;
}

const char* spin_name(std::size_t set, std::size_t sets) {
    return sets == 1 ? "closed-shell" : set == 0 ? "alpha" : "beta";
}
} // namespace

template <RealScalar R>
Equation<R>::Equation(const ResponseOrbitals<R>& orbitals, const CorrelationDensities<R>& densities,
                      const scf::ScfProblem<R>& problem, bool compensated, const R& floor)
    : common_orbitals_(orbitals.common), densities_(densities), problem_(problem),
      method_(orbitals.method), compensated_(compensated),
      mixed_(orbitals.method == scf::Method::rohf || has_mixed_block(orbitals, densities)),
      floor_(floor), spins_(densities.spin_summed ? 2 : 1) {
    for (const ResponseSpin<R>& s : orbitals.spins) {
        const Index v = s.coefficients.columns() - s.occupied;
        sets_.push_back({s, s.occupied, v, size_});
        size_ += s.occupied * v;
    }
    if (method_ == scf::Method::rohf) {
        common_.emplace(orbitals, floor);
        size_ = common_->size();
        conditions_ = common_->conditions().clone();
    } else {
        conditions_ = Vector<R>(size_);
        levels_ = Vector<R>(size_);
    }
    y_ = Vector<R>(size_);
    std::vector<Matrix<R>> d, right; // right: y of each set as a block over its orbitals
    for (std::size_t at = 0; at < sets_.size(); ++at) {
        const auto& [s, o, v, offset] = sets_[at];
        const CorrelationSet<R>& given = densities.sets[at];
        const Index n = o + v;
        const Matrix<R> theta = product<R>(transpose, none, R(1), s.coefficients, given.theta);
        Matrix<R> fixed(n, n);
        for (Index q = 0; q < n; ++q)
            for (Index p = 0; p < n; ++p)
                fixed(p, q) = given.correction(p, q);
        // Implements RSP-EQ-003, and with a block between the spaces, which couples with f,
        // RSP-EQ-028 or for ROHF RSP-EQ-013. `smallest`
        // is a power of two: its product with a divisor from one on is exact, and with a smaller
        // one not above the magnitude of any number but zero.
        const R smallest = smallest_without_subnormals<R>();
        for (const Index i : s.active)
            for (const Index m : s.frozen) {
                R numerator = theta(m, i);
                if (mixed_) {
                    R coupled(0);
                    for (Index a = o; a < n; ++a)
                        coupled += s.fock(a, m) * given.correction(a, i);
                    numerator += R(2) * coupled;
                }
                const R divisor = R(2) * (s.energies(i) - s.energies(m));
                if (numerator != R(0) && math::abs(numerator) < smallest * divisor)
                    throw Error(ErrorKind::numerical_failure,
                                "Orbital response: a multiplier between frozen and active orbitals "
                                "is below the range of the scalar type");
                fixed(m, i) = fixed(i, m) = numerator / divisor;
            }
        Matrix<R> block(v, o);
        for (Index i = 0; i < o; ++i)
            for (Index a = 0; a < v; ++a) {
                block(a, i) = (theta(i, o + a) - theta(o + a, i)) / R(2);
                if (!common_) {
                    levels_(offset + a + v * i) = s.energies(o + a) - s.energies(i);
                    conditions_(offset + a + v * i) = s.fock(o + a, i);
                }
            }
        // The commutator of RSP-EQ-014, RSP-EQ-029 and RSP-EQ-030 with the physical f.
        if (mixed_ && size_ > 0) {
            linalg::multiply(none, none, R(-1), s.fock.block(o, 0, v, n), fixed.block(0, 0, n, o),
                             R(1), block.view());
            linalg::multiply(none, none, R(1), fixed.block(o, 0, v, n), s.fock.block(0, 0, n, o),
                             R(1), block.view());
        }
        if (size_ > 0)
            d.push_back(over_functions<R>(s.coefficients, fixed));
        right.push_back(std::move(block));
        fixed_.push_back(std::move(fixed));
    }
    if (size_ == 0)
        return;
    // Implements the right-hand side of RSP-EQ-004, RSP-EQ-006 and RSP-EQ-014, with a block
    // between the spaces that of RSP-EQ-029 and RSP-EQ-030.
    const std::vector<Matrix<R>> g = two_electron(std::move(d));
    for (std::size_t at = 0; at < sets_.size(); ++at) {
        const auto& [s, o, v, offset] = sets_[at];
        const Matrix<R> part = virtual_occupied(sets_[at], s.coefficients, g[at]);
        for (Index i = 0; i < o; ++i)
            for (Index a = 0; a < v; ++a)
                right[at](a, i) -= part(a, i);
        if (common_)
            right[at] =
                between<R>(s.rotation.block(o, o, v, v), right[at], s.rotation.block(0, 0, o, o));
    }
    collect(right, y_);
}

template <RealScalar R> ConstMatrixView<R> Equation<R>::turning(const Set& set) const {
    return common_ ? common_->coefficients() : set.orbitals.coefficients;
}

template <RealScalar R> std::vector<Matrix<R>> Equation<R>::blocks(ConstVectorView<R> z) const {
    std::vector<Matrix<R>> out;
    for (std::size_t at = 0; at < sets_.size(); ++at) {
        if (common_) {
            out.push_back(common_->block(z, at));
            continue;
        }
        const Set& set = sets_[at];
        Matrix<R> block(set.virtuals, set.occupied);
        for (Index i = 0; i < set.occupied; ++i)
            for (Index a = 0; a < set.virtuals; ++a)
                block(a, i) = z(set.offset + a + set.virtuals * i);
        out.push_back(std::move(block));
    }
    return out;
}

template <RealScalar R>
void Equation<R>::collect(const std::vector<Matrix<R>>& from, VectorView<R> to) const {
    if (common_) {
        common_->collect(from, to);
        return;
    }
    for (std::size_t at = 0; at < sets_.size(); ++at)
        for (Index i = 0; i < sets_[at].occupied; ++i)
            for (Index a = 0; a < sets_[at].virtuals; ++a)
                to(sets_[at].offset + a + sets_[at].virtuals * i) = from[at](a, i);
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
Matrix<R> Equation<R>::virtual_occupied(const Set& set, ConstMatrixView<R> orbitals,
                                        const Matrix<R>& over_functions) const {
    const Index k = orbitals.rows();
    return elements<R>(orbitals.block(0, set.occupied, k, set.virtuals), over_functions,
                       orbitals.block(0, 0, k, set.occupied));
}

// Implements the products of RSP-EQ-005, RSP-EQ-006 and RSP-EQ-016.
template <RealScalar R> void Equation<R>::apply(ConstVectorView<R> v, VectorView<R> image) const {
    const Index k = problem_.overlap.rows();
    const std::vector<Matrix<R>> given = blocks(v);
    std::vector<Matrix<R>> d;
    for (std::size_t at = 0; at < sets_.size(); ++at) {
        const Set& set = sets_[at];
        const ConstMatrixView<R> c = turning(set);
        const Matrix<R> one = between<R>(c.block(0, set.occupied, k, set.virtuals), given[at],
                                         c.block(0, 0, k, set.occupied));
        Matrix<R> z(k, k);
        for (Index q = 0; q < k; ++q)
            for (Index p = 0; p < k; ++p)
                z(p, q) = one(p, q) + one(q, p);
        d.push_back(std::move(z));
    }
    const std::vector<Matrix<R>> g = two_electron(std::move(d));
    std::vector<Matrix<R>> parts;
    for (std::size_t at = 0; at < sets_.size(); ++at)
        parts.push_back(virtual_occupied(sets_[at], turning(sets_[at]), g[at]));
    collect(parts, image);
    if (common_)
        common_->add_commutators(v, image);
    for (Index x = 0; x < levels_.size(); ++x)
        image(x) += levels_(x) * v(x);
}

template <RealScalar R>
void Equation<R>::precondition(ConstVectorView<R> v, VectorView<R> image) const {
    if (common_)
        common_->precondition(v, image);
    for (Index x = 0; x < levels_.size(); ++x)
        image(x) = v(x) / math::max(R(math::abs(levels_(x))), floor_);
}

template <RealScalar R>
RelaxedDensities<R> Equation<R>::relax(const Vector<R>& z, const Vector<R>& residuals,
                                       bool truncated, std::vector<Matrix<R>>* returned) const {
    const Index k = problem_.overlap.rows();
    RelaxedDensities<R> out;
    out.spin_summed = densities_.spin_summed;
    std::vector<Matrix<R>> copies, given = blocks(z);
    for (std::size_t at = 0; at < sets_.size(); ++at) {
        const auto& [s, o, v, offset] = sets_[at];
        Matrix<R> d = fixed_[at].clone();
        // Implements RSP-EQ-018, RSP-EQ-029 and RSP-EQ-030: the solution is added to the block
        // between the spaces. Without one it takes its place, RSP-EQ-004.
        if (common_) {
            const Matrix<R> half =
                product<R>(transpose, none, R(1), s.rotation.block(o, o, v, v), given[at]);
            linalg::multiply(none, none, R(1), half, s.rotation.block(0, 0, o, o), R(0),
                             given[at].view());
        }
        for (Index i = 0; i < o; ++i)
            for (Index a = 0; a < v; ++a)
                d(o + a, i) = d(i, o + a) =
                    mixed_ ? R(d(o + a, i) + given[at](a, i)) : given[at](a, i);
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
        const Matrix<R> gc = product<R>(none, none, R(1), g[at], c.block(0, 0, k, o));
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
    // Implements RSP-EQ-011 and RSP-EQ-019.
    for (Index x = 0; x < size_; ++x) {
        out.energy_correction += R(2) * z(x) * conditions_(x);
        out.correction_magnitude += math::abs(R(R(2) * z(x) * conditions_(x)));
    }
    require(math::is_finite(out.energy_correction), "energy correction");
    measure(out, generalized, z, residuals);
    if (returned != nullptr)
        *returned = std::move(generalized);
    return out;
}

template <RealScalar R>
void Equation<R>::measure(RelaxedDensities<R>& out, const std::vector<Matrix<R>>& generalized,
                          const Vector<R>& z, const Vector<R>& residuals) const {
    ResponseValues<R>& m = out.measured;
    for (Index x = 0; x < size_; ++x)
        raise(m.coupling, conditions_(x));
    std::vector<Matrix<R>> off; // f - epsilon of each set
    for (const auto& [s, o, v, offset] : sets_) {
        const Index n = o + v;
        Matrix<R> difference(n, n);
        for (Index q = 0; q < n; ++q)
            for (Index p = 0; p < n; ++p) {
                difference(p, q) = p == q ? R(s.fock(p, q) - s.energies(p)) : s.fock(p, q);
                if ((p < o) == (q < o))
                    raise(m.level_defect, difference(p, q));
            }
        off.push_back(std::move(difference));
    }
    if (common_)
        measure_common(m, generalized, off, z, residuals);
    for (std::size_t at = 0; !common_ && at < sets_.size(); ++at) {
        const auto& [s, o, v, offset] = sets_[at];
        const Index n = o + v;
        const Matrix<R>& x = generalized[at];
        // RSP-EQ-129: the commutator with D' is part of y, and Z takes the place of D.
        Matrix<R> solution(mixed_ ? n : 0, mixed_ ? n : 0);
        for (Index i = 0; mixed_ && i < o; ++i)
            for (Index a = 0; a < v; ++a)
                solution(o + a, i) = solution(i, o + a) = z(offset + a + v * i);
        const Matrix<R>& d = mixed_ ? solution : out.relaxed[at];
        const Matrix<R> left = product<R>(none, none, R(1), off[at], d),
                        right = product<R>(none, none, R(1), d, off[at]);
        for (Index q = 0; q < n; ++q)
            for (Index p = 0; p < n; ++p) {
                const R difference = x(p, q) - x(q, p);
                raise(m.asymmetry, difference);
                // Implements RSP-EQ-111 or RSP-EQ-129, for RHF its sum over the spins.
                R expected = left(p, q) - right(p, q);
                if (q < o && p >= o)
                    expected += spins_ * off[at](p, q) - residuals(offset + p - o + v * q);
                if (p < o && q >= o)
                    expected += residuals(offset + q - o + v * p) - spins_ * off[at](p, q);
                raise(m.asymmetry_defect, R(difference - R(2) * expected));
            }
    }
    measure_species(out);
    // The coupling is an element of the input, or was tested with the projection.
    require(math::is_finite(m.level_defect), "difference of Fock matrix and levels");
    require(math::is_finite(m.asymmetry), "asymmetry of the generalized matrix");
    require(math::is_finite(m.asymmetry_defect),
            std::string("defect of ") + (common_  ? "RSP-EQ-118"
                                         : mixed_ ? "RSP-EQ-129"
                                                  : "RSP-EQ-111"));
    if (m.spin_asymmetry)
        for (const R& value : *m.spin_asymmetry)
            require(math::is_finite(value), "asymmetry inside the spaces of a spin");
    if (m.species_relaxed) {
        require(math::is_finite(*m.species_relaxed), "relaxed density between species");
        require(math::is_finite(*m.species_energy_weighted),
                "energy-weighted density between species");
    }
}

// Only the sum over the spins is symmetric for ROHF, and that at a stationary determinant alone.
template <RealScalar R>
void Equation<R>::measure_common(ResponseValues<R>& out, const std::vector<Matrix<R>>& generalized,
                                 const std::vector<Matrix<R>>& off, const Vector<R>& z,
                                 const Vector<R>& residuals) const {
    // Implements RSP-EQ-118 with the rounding of f inside the spaces.
    Matrix<R> expected = common_->antisymmetric_part(z, residuals);
    const Index n = expected.rows();
    Matrix<R> sum(n, n);
    out.spin_asymmetry.emplace();
    for (std::size_t at = 0; at < sets_.size(); ++at) {
        const auto& [s, o, v, offset] = sets_[at];
        const auto inside = [o](Index p, Index q) { return (p < o) == (q < o); };
        add(sum, between<R>(s.rotation, generalized[at], s.rotation));
        Matrix<R> rounding(n, n);
        for (Index q = 0; q < n; ++q)
            for (Index p = 0; p < n; ++p)
                if (inside(p, q))
                    rounding(p, q) = off[at](p, q);
        Matrix<R> turned = commutator<R>(rounding, fixed_[at]);
        for (Index q = 0; q < n; ++q)
            for (Index p = 0; p < n; ++p)
                if (!inside(p, q))
                    turned(p, q) = R(0);
        add(expected, between<R>(s.rotation, turned, s.rotation));
        // The condition for the orbitals of one spin alone, RSP-EQ-113 (ii).
        Matrix<R> own =
            product<R>(transpose, none, R(1), s.coefficients, densities_.sets[at].theta);
        linalg::multiply(none, none, R(2), s.fock, fixed_[at], R(1), own.view());
        for (Index q = 0; q < n; ++q)
            for (Index p = 0; p < q; ++p)
                if (inside(p, q))
                    raise((*out.spin_asymmetry)[at], R(own(p, q) - own(q, p)));
    }
    for (Index q = 0; q < n; ++q)
        for (Index p = 0; p < n; ++p) {
            const R difference = sum(p, q) - sum(q, p);
            raise(out.asymmetry, difference);
            raise(out.asymmetry_defect, R(difference - R(2) * expected(p, q)));
        }
}

template <RealScalar R> void Equation<R>::measure_species(RelaxedDensities<R>& out) const {
    ResponseValues<R>& m = out.measured;
    const auto measure = [&](ConstMatrixView<R> c, std::span<const scf::OrbitalLabel> labels,
                             std::span<const Matrix<R>> densities) {
        if (labels.empty())
            return;
        if (!m.species_relaxed)
            m.species_relaxed = m.species_energy_weighted = R(0);
        // Both matrices are C (...) C^T, so that C^T S on both sides gives the orbitals back.
        const Matrix<R> sc = linalg::multiply_accurate<R>(problem_.overlap, c);
        const auto largest = [&](const Matrix<R>& matrix, R& value) {
            const Matrix<R> over = elements<R>(sc, matrix, sc);
            for (Index q = 0; q < over.columns(); ++q)
                for (Index p = 0; p < over.rows(); ++p)
                    if (labels[static_cast<std::size_t>(p)].species !=
                        labels[static_cast<std::size_t>(q)].species)
                        raise(value, over(p, q));
        };
        for (const Matrix<R>& density : densities)
            largest(density, *m.species_relaxed);
        largest(out.energy_weighted, *m.species_energy_weighted);
    };
    if (common_)
        measure(common_orbitals_.coefficients, common_orbitals_.labels, out.relaxed_ao);
    for (std::size_t at = 0; !common_ && at < sets_.size(); ++at)
        measure(sets_[at].orbitals.coefficients, sets_[at].orbitals.labels,
                std::span(out.relaxed_ao).subspan(at, 1));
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
