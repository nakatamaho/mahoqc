#pragma once
#include "mahoqc/gausslet_mp2/pair_energy.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <utility>
#include <vector>

// One step in the whole empty space, its traces from random signs, and a second step that shows
// what the first one leaves, docs/design/gausslet-mp2.md, "Clarified in implementation (part B)".
// Energies in hartree.

namespace mahoqc::gausslet_mp2 {

// Vectors that give the length of the step, GMP-EQ-009.
inline constexpr Index length_vectors = 16;
// The sum GMP-EQ-105 has at most so many terms, for memory plans. That is enough for a largest
// kinetic energy of 10^7 hartree.
inline constexpr Index most_terms = 16;
// Largest number of vectors for a mean: every scalar type has all integers up to it.
inline constexpr Index most_vectors = Index(1) << 24;

// theta of the second step, GMP-EQ-014.
template <RealScalar Real> Real second_length() { return Real(6) / Real(5); }

// sum_k weights[k] exp(-exponents[k] v), about 1 / v.
template <RealScalar Real> struct StepSum {
    std::vector<Real> exponents, weights;
};

// GMP-EQ-105 with the step 1.6 for lowest <= v <= highest.
template <RealScalar Real> StepSum<Real> step_sum(const Real& lowest, const Real& highest) {
    detail::require(gausslet_product::detail::positive(lowest) && math::is_finite(highest) &&
                        highest >= lowest,
                    ErrorKind::numerical_failure, "Invalid range of the energies of the step");
    const Real step = Real(8) / Real(5), ratio = math::exp(step), last = 6 / lowest;
    StepSum<Real> result;
    for (Real exponent = Real(1) / Real(20 * highest);; exponent *= ratio) {
        detail::require(gausslet::detail::size(result.exponents.size()) < most_terms,
                        ErrorKind::unsupported, "Kinetic energy too large for the step");
        result.exponents.push_back(exponent);
        result.weights.push_back(step * exponent);
        if (exponent >= last)
            return result;
    }
}

// Vectors for the length, for the mean and for the second step are never the same ones, nor are
// those of a ratio of two steps and of its lengths, docs/design/gausslet-cc.md#singles.
enum class VectorSet { length = 0, mean = 1, second = 2, ratio_length = 3, ratio = 4 };

namespace detail {

// A permutation of the 64-bit numbers in which every input bit changes about half of the output
// bits: the mixing function of the generator SplitMix64.
constexpr std::uint64_t mixed(std::uint64_t x) {
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9U;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBU;
    return x ^ (x >> 31);
}
constexpr std::uint64_t chained(std::uint64_t before, std::uint64_t next) {
    return mixed((before ^ next) + 0x9E3779B97F4A7C15U);
}

inline void require_count(Index vectors) {
    require(vectors >= 2, ErrorKind::invalid_input, "Fewer than two random vectors for a mean");
    require(vectors <= most_vectors, ErrorKind::invalid_input,
            "More than 2^24 random vectors for a mean");
}

} // namespace detail

// The signs of one vector, each from its place alone, docs/design/gausslet-mp2.md#random-signs.
class RandomSigns {
  public:
    RandomSigns(std::uint64_t seed, VectorSet set, Index vector)
        : stream_(
              detail::chained(detail::chained(0, seed), (static_cast<std::uint64_t>(set) << 40) +
                                                            static_cast<std::uint64_t>(vector))) {
        detail::require(vector >= 0 && vector < Index(1) << 40, ErrorKind::invalid_input,
                        "Number of a random vector outside the range");
    }
    bool negative(Index site) const {
        return detail::chained(stream_, static_cast<std::uint64_t>(site)) >> 63 != 0;
    }

  private:
    std::uint64_t stream_;
};

// b and a of GMP-EQ-007 for one pair i <= j, frozen orbitals counted, for one vector: for S and T,
// without the factors 3 and 2 - delta_ij.
template <RealScalar Real> struct PairTraces {
    Index i, j;
    std::array<Real, 2> b, a;
};

template <RealScalar Real> struct StepSample {
    std::vector<PairTraces<Real>> pairs; // in the order of `pair_position`
    Real b, a;                           // of all pairs and spins, with the factors
};

// Images of one projected vector z: the residual R^ij z and the step D^ij z of the **ordered** pair
// i, j of active orbitals in column i + active j.
template <RealScalar Real> struct PairImages {
    linalg::Matrix<Real> vector, residual, step;
};

template <RealScalar Real> struct StepLength {
    Real theta; // zero if there is no step, because all D^ij z vanish
    // Largest element of X^T R^ij X X^T z for the first vector, zero in exact arithmetic by
    // GMP-EQ-006, and what rounding allows.
    Real inside, inside_limit;
    std::vector<StepSample<Real>> samples;
};

// Mean of 2 theta b - theta^2 a and the estimated standard deviation of this mean.
template <RealScalar Real> struct Lowering {
    Real theta, mean, deviation;
    std::vector<StepSample<Real>> samples;
};

// Applies residual and step for one space. A view on the space and on its amplitudes, and by the
// reference on the factors, which must all live longer. It has buffers, so each thread needs its
// own. One vector at a time: the products of matrices have a column for each term of the sum, so no
// bit of a result depends on the other vectors.
template <RealScalar Real, RealScalar Work>
    requires Preparation<Work, Real>
class Remainder {
    using Matrix = linalg::Matrix<Real>;
    using Input = linalg::ConstMatrixView<Real>;
    using Vector = linalg::Vector<Real>;

  public:
    Remainder(const Reference<Real, Work>& reference, const VirtualSpace<Real, Work>& space,
              const SpaceEnergy<Real>& energy)
        : reference_(&reference), space_(&space), energy_(&energy),
          shape_(reference.factors().plan()), h_(reference.factors()),
          interaction_(reference.factors()), workspace_(reference.factors().plan()),
          charges_(reference.functions()) {
        const Index active = reference.active();
        const auto kind = ErrorKind::invalid_input;
        detail::require(space.vectors.rows() == reference.functions() && space.size() > 0, kind,
                        "Space of another reference");
        detail::require(gausslet::detail::size(energy.amplitudes.size()) ==
                                pair_position(0, active) &&
                            energy.amplitudes.front().rows() == space.size(),
                        kind, "Amplitudes of another space");
        kinetic_spectrum();
        Real lowest(0), highest(0);
        for (Index j = 0; j < active; ++j)
            for (Index i = 0; i <= j; ++i) {
                const Real s = shift(i, j);
                lowest = i + j == 0 ? s : math::min(lowest, s);
                highest = math::max(highest, s);
            }
        for (const Vector* t : kinetic_)
            highest += 2 * (*t)(t->size() - 1);
        sum_ = step_sum(lowest, highest);
        // exp(-tau_k t) for each level t of the distinct axes, levels in rows.
        for (const Vector& t : values_) {
            Matrix& table = decays_.emplace_back(t.size(), terms());
            for (Index k = 0; k < terms(); ++k)
                for (Index p = 0; p < t.size(); ++p)
                    table(p, k) = math::exp(Real(-exponent(k) * t(p)));
        }
    }
    Remainder(const Reference<Real, Work>&&, const VirtualSpace<Real, Work>&,
              const SpaceEnergy<Real>&) = delete;
    Remainder(const Reference<Real, Work>&, const VirtualSpace<Real, Work>&&,
              const SpaceEnergy<Real>&) = delete;
    Remainder(const Reference<Real, Work>&, const VirtualSpace<Real, Work>&,
              const SpaceEnergy<Real>&&) = delete;
    Remainder(const Remainder&) = delete;
    Remainder& operator=(const Remainder&) = delete;
    ~Remainder() = default;

    const StepSum<Real>& sum() const { return sum_; }

    // R z and D z of GMP-EQ-006 to GMP-EQ-008.
    PairImages<Real> first_step(linalg::ConstVectorView<Real> z) {
        return step_of(z, [&](const Matrix& w, const auto& sink) -> void { residual(w, sink); });
    }

    // R z and D z for a given residual in the place of GMP-EQ-006. `given(w, sink)` gets a matrix w
    // with projected columns and calls sink(i, j, first, r) with a matrix r of its own, which the
    // sink may change: the images R^ij w of the columns first, first + 1, ... of w, for every
    // ordered pair of active orbitals and every column once. The images are projected, and R^ji is
    // the transpose of R^ij. `traces` takes the result.
    template <class Given>
    PairImages<Real> step_of(linalg::ConstVectorView<Real> z, Given&& given) {
        PairImages<Real> result = projected(z);
        given(std::as_const(result.vector), store(result.residual));
        apply_step(
            result.vector, [&](const Matrix& w, const auto& sink) -> void { given(w, sink); },
            result.step);
        return result;
    }

    // The same after a step of the length theta, GMP-EQ-014.
    PairImages<Real> second_step(linalg::ConstVectorView<Real> z, const Real& theta) {
        PairImages<Real> result = projected(z);
        residual_after(theta, result.vector, store(result.residual));
        apply_step(
            result.vector,
            [&](const Matrix& w, const auto& sink) -> void { residual_after(theta, w, sink); },
            result.step);
        return result;
    }

    // GMP-EQ-009 for one vector.
    StepSample<Real> traces(const PairImages<Real>& images) {
        const Index active = reference_->active(), n = reference_->functions();
        const Matrix &r = images.residual, &y = images.step, fock = fock_image(y);
        StepSample<Real> result{{}, Real(0), Real(0)};
        bool zero = true;
        for (Index j = 0; j < active; ++j)
            for (Index i = 0; i <= j; ++i) {
                const Index ij = i + active * j, ji = j + active * i;
                PairTraces<Real> pair{reference_->frozen() + i,
                                      reference_->frozen() + j,
                                      {Real(0), Real(0)},
                                      {Real(0), Real(0)}};
                const Real occupied = pair_level(i, j);
                for (std::size_t spin = 0; spin < 2; ++spin) {
                    const Real sign(spin == 0 ? 1 : -1);
                    Real norm(0);
                    for (Index k = 0; k < n; ++k) {
                        const Real yk = (y(k, ij) + sign * y(k, ji)) / 2;
                        pair.b[spin] += Real((r(k, ij) + sign * r(k, ji)) / 2) * yk;
                        pair.a[spin] += yk * Real(fock(k, ij) + sign * fock(k, ji));
                        norm += yk * yk;
                    }
                    pair.a[spin] -= occupied * norm;
                    zero = zero && norm == 0;
                    const Real weight(i == j ? (spin == 0 ? 1 : 3) : (spin == 0 ? 2 : 6));
                    result.b += weight * pair.b[spin];
                    result.a += weight * pair.a[spin];
                }
                result.pairs.push_back(pair);
            }
        detail::require(math::is_finite(result.a) && math::is_finite(result.b),
                        ErrorKind::numerical_failure, "Trace of the step is not finite");
        detail::require(zero || result.a > 0, ErrorKind::numerical_failure,
                        "Pair energy falls without limit along the step: a level of the whole "
                        "empty space is below the occupied ones");
        return result;
    }

    // The signs of one vector as numbers, not projected.
    Vector random(std::uint64_t seed, VectorSet set, Index number) const {
        const RandomSigns signs(seed, set, number);
        Vector z(reference_->functions());
        for (Index k = 0; k < z.size(); ++k)
            z(k) = Real(signs.negative(k) ? -1 : 1);
        return z;
    }

    // The length of the step from vectors of its own.
    StepLength<Real> length(std::uint64_t seed) {
        StepLength<Real> result{Real(0), Real(0), Real(0), {}};
        Real a(0), b(0);
        for (Index k = 0; k < length_vectors; ++k) {
            const Vector z = random(seed, VectorSet::length, k);
            const PairImages<Real> images = first_step(z);
            if (k == 0)
                check_inside(images.vector, result);
            result.samples.push_back(traces(images));
            b += result.samples.back().b;
            a += result.samples.back().a;
        }
        if (a == 0) // of every vector, because none is negative
            return result;
        result.theta = b / a;
        detail::require(gausslet_product::detail::positive(result.theta),
                        ErrorKind::numerical_failure, "Length of the step is not positive");
        return result;
    }

    // The lowering by the first step with the given length, from `count` vectors for the mean.
    Lowering<Real> first(const Real& theta, std::uint64_t seed, Index count) {
        return lowering(theta, count, [&](Index k) -> StepSample<Real> {
            const Vector z = random(seed, VectorSet::mean, k);
            return traces(first_step(z));
        });
    }

    // L of GMP-EQ-014 after a first step of this length.
    Lowering<Real> second(const Real& theta, std::uint64_t seed, Index count) {
        return lowering(second_length<Real>(), count, [&](Index k) -> StepSample<Real> {
            const Vector z = random(seed, VectorSet::second, k);
            return traces(second_step(z, theta));
        });
    }

  private:
    Index terms() const { return gausslet::detail::size(sum_.exponents.size()); }
    const Real& exponent(Index k) const { return sum_.exponents[static_cast<std::size_t>(k)]; }

    // Of active orbitals.
    Real pair_level(Index i, Index j) const {
        return reference_->levels()(reference_->frozen() + i) +
               reference_->levels()(reference_->frozen() + j);
    }
    // s_ij of GMP-EQ-008 with s_0 = 1/2 hartree.
    Real shift(Index i, Index j) const {
        return Real(1) / 2 + math::max(Real(0), Real(-pair_level(i, j)));
    }

    // The levels and eigenvectors of T on each axis, as in the preconditioner of G3.
    void kinetic_spectrum() {
        const auto& factors = reference_->factors();
        const auto& sets = factors.plan().sets();
        for (std::size_t axis = 0; axis < 3; ++axis) {
            if (sets[axis] != gausslet::detail::size(vectors_.size()))
                continue;
            const auto t = factors.kinetic(axis);
            Matrix& u = vectors_.emplace_back(t.rows(), t.rows());
            for (Index k = 0; k < t.rows(); ++k)
                for (Index j = 0; j < t.rows(); ++j)
                    u(j, k) = t(j, k);
            linalg::symmetric_eigen(u.view(), values_.emplace_back(t.rows()).view());
            // Else the sum would not cover the range.
            detail::require(values_.back()(0) > 0, ErrorKind::numerical_failure,
                            "Kinetic energy is not positive");
        }
        for (std::size_t axis = 0; axis < 3; ++axis) {
            axis_set_[axis] = static_cast<std::size_t>(sets[axis]);
            kinetic_[axis] = &values_[axis_set_[axis]];
        }
    }

    // To the eigenvectors of T, or back, each column in its place.
    void change_basis(linalg::Transpose transposed, Matrix& x) {
        const std::array<Input, 3> u{std::as_const(vectors_[axis_set_[0]]).view(),
                                     std::as_const(vectors_[axis_set_[1]]).view(),
                                     std::as_const(vectors_[axis_set_[2]]).view()};
        for (Index b = 0; b < x.columns(); ++b) {
            Real* column = x.data() + b * x.rows();
            gausslet_product::detail::contract(transposed, shape_, u, Real(1), column, Real(0),
                                               column, workspace_);
        }
    }

    // out += weight exp(-tau_k T) in or, without `add`, out = ..., in the eigenvectors of T.
    void decay(Index k, const Real& weight, linalg::ConstVectorView<Real> in,
               linalg::VectorView<Real> out, bool add) const {
        const Matrix &x = decays_[axis_set_[0]], &y = decays_[axis_set_[1]],
                     &z = decays_[axis_set_[2]];
        Index at = 0;
        for (Index c = 0; c < shape_.z; ++c)
            for (Index b = 0; b < shape_.y; ++b) {
                const Real yz = weight * Real(y(b, k) * z(c, k));
                for (Index a = 0; a < shape_.x; ++a, ++at) {
                    const Real value = Real(yz * x(a, k)) * in(at);
                    out(at) = add ? Real(out(at) + value) : value;
                }
            }
    }

    // F x for all columns.
    Matrix fock_image(const Matrix& x) {
        const auto& c = reference_->orbitals();
        const Index n = x.rows();
        Matrix result(n, x.columns());
        Vector potential(n);
        for (Index b = 0; b < x.columns(); ++b) {
            h_.apply(x.column(b), result.column(b), workspace_);
            for (Index k = 0; k < n; ++k)
                result(k, b) += reference_->potential()(k) * x(k, b);
            for (Index j = 0; j < c.columns(); ++j) {
                gausslet_scf::detail::multiply<Real>(c.column(j), x.column(b), charges_);
                interaction_.apply(charges_, potential, workspace_);
                for (Index k = 0; k < n; ++k)
                    result(k, b) -= c(k, j) * potential(k);
            }
        }
        return result;
    }

    PairImages<Real> projected(linalg::ConstVectorView<Real> z) const {
        const Index n = reference_->functions(),
                    pairs = reference_->active() * reference_->active();
        detail::require(z.size() == n, ErrorKind::invalid_input, "Vector of the wrong length");
        PairImages<Real> result{Matrix(n, 1), Matrix(n, pairs), Matrix(n, pairs)};
        for (Index k = 0; k < n; ++k) {
            detail::require(math::is_finite(z(k)), ErrorKind::invalid_input,
                            "Vector is not finite");
            result.vector(k, 0) = z(k);
        }
        detail::project(*reference_, result.vector);
        return result;
    }

    // A sink that keeps the images of one vector.
    struct Store {
        Matrix* out;
        Index active;
        void operator()(Index i, Index j, Index, const Matrix& r) const {
            for (Index k = 0; k < r.rows(); ++k)
                (*out)(k, i + active * j) = r(k, 0);
        }
    };
    Store store(Matrix& out) const { return {&out, reference_->active()}; }

    // sink(i, j, first, R^ij w) for every ordered pair; w is projected. The columns of w have the
    // numbers first, first + 1, ... for the sink. R^ij w = Pi [c_i o V (c_j o w) + FX tau X^T w +
    // X (tau (FX)^T w - (e_i + e_j) tau X^T w)], tau in row a of i and column b of j.
    template <class Sink> void residual(const Matrix& w, const Sink& sink) {
        using linalg::Transpose;
        const auto& c = reference_->orbitals();
        const Index n = w.rows(), columns = w.columns(), m = space_->size(),
                    active = reference_->active(), frozen = reference_->frozen();
        const Matrix inside = detail::overlap<Real>(space_->vectors.view(), w.view()),
                     raised = detail::overlap<Real>(space_->image.view(), w.view());
        Matrix potential(n, columns), result(n, columns), first(m, columns), second(m, columns);
        for (Index j = 0; j < active; ++j) {
            for (Index b = 0; b < columns; ++b) {
                gausslet_scf::detail::multiply<Real>(c.column(frozen + j), w.column(b), charges_);
                interaction_.apply(charges_, potential.column(b), workspace_);
            }
            for (Index i = 0; i < active; ++i) {
                for (Index b = 0; b < columns; ++b)
                    for (Index k = 0; k < n; ++k)
                        result(k, b) = c(k, frozen + i) * potential(k, b);
                const Matrix& tau = energy_->amplitudes[static_cast<std::size_t>(
                    pair_position(std::min(i, j), std::max(i, j)))];
                const Transpose turned = i <= j ? Transpose::none : Transpose::transpose;
                linalg::multiply(turned, Transpose::none, Real(1), tau.view(), inside.view(),
                                 Real(0), first.view());
                for (Index b = 0; b < columns; ++b)
                    for (Index a = 0; a < m; ++a)
                        second(a, b) = first(a, b);
                linalg::multiply(turned, Transpose::none, Real(1), tau.view(), raised.view(),
                                 Real(-pair_level(i, j)), second.view());
                linalg::multiply(Transpose::none, Transpose::none, Real(1), space_->image.view(),
                                 std::as_const(first).view(), Real(1), result.view());
                linalg::multiply(Transpose::none, Transpose::none, Real(1), space_->vectors.view(),
                                 std::as_const(second).view(), Real(1), result.view());
                detail::project(*reference_, result);
                sink(i, j, Index(0), result);
            }
        }
    }

    // The same for R^ij - theta A_ij D^ij, one column after the other.
    template <class Sink>
    void residual_after(const Real& theta, const Matrix& w, const Sink& sink) {
        const Index n = w.rows(), active = reference_->active(), pairs = active * active;
        const auto step = [this](const Matrix& x, Matrix& out) -> void {
            apply_step(
                x, [this](const Matrix& v, const auto& inner) -> void { residual(v, inner); }, out);
        };
        Matrix one(n, 1), before(n, pairs), left(n, pairs), right(n, pairs);
        for (Index b = 0; b < w.columns(); ++b) {
            for (Index k = 0; k < n; ++k)
                one(k, 0) = w(k, b);
            residual(one, store(before));
            step(one, left);
            // A D w = Pi F D w + D Pi F w - (e_i + e_j) D w.
            Matrix image = fock_image(one);
            detail::project(*reference_, image);
            step(image, right);
            image = fock_image(left);
            detail::project(*reference_, image);
            for (Index j = 0; j < active; ++j)
                for (Index i = 0; i < active; ++i) {
                    const Index p = i + active * j;
                    const Real level = pair_level(i, j);
                    for (Index k = 0; k < n; ++k) {
                        const Real changed = Real(image(k, p) + right(k, p)) - level * left(k, p);
                        one(k, 0) = before(k, p) - theta * changed;
                    }
                    sink(i, j, b, one);
                }
        }
    }

    // out = Pi sum_k weight_k exp(-tau_k s_ij) e_k R^ij (Pi e_k z) for every ordered pair, for a
    // projected z and the residual that `apply` gives to its sink.
    template <class Apply> void apply_step(const Matrix& z, const Apply& apply, Matrix& out) {
        const Index n = z.rows(), active = reference_->active();
        Matrix turned = z.clone();
        change_basis(linalg::Transpose::transpose, turned);
        Matrix w(n, terms());
        for (Index k = 0; k < terms(); ++k)
            decay(k, Real(1), std::as_const(turned).column(0), w.column(k), false);
        change_basis(linalg::Transpose::none, w);
        detail::project(*reference_, w);
        for (Index p = 0; p < out.columns(); ++p)
            for (Index k = 0; k < n; ++k)
                out(k, p) = Real(0);
        apply(w, [&](Index i, Index j, Index first, Matrix& r) -> void {
            change_basis(linalg::Transpose::transpose, r);
            for (Index b = 0; b < r.columns(); ++b) {
                const Index k = first + b;
                const Real weight = sum_.weights[static_cast<std::size_t>(k)] *
                                    math::exp(Real(-exponent(k) * shift(i, j)));
                decay(k, weight, std::as_const(r).column(b), out.column(i + active * j), true);
            }
        });
        change_basis(linalg::Transpose::none, out);
        detail::project(*reference_, out);
    }

    // X^T R^ij X X^T z against the count of the roundings of G3 times the norms of the terms.
    void check_inside(const Matrix& z, StepLength<Real>& result) {
        const auto& c = reference_->orbitals();
        const auto& plan = reference_->factors().plan();
        const Index n = z.rows(), active = reference_->active(), frozen = reference_->frozen();
        const auto norm = [](Input x) -> Real { return gausslet_scf::detail::norm<Real>(x); };
        const Matrix part = detail::overlap<Real>(space_->vectors.view(), z.view()),
                     vector = detail::product<Real>(space_->vectors.view(), part.view());
        Matrix images(n, active * active);
        residual(vector, store(images));
        const Matrix inside =
            detail::overlap<Real>(space_->vectors.view(), std::as_const(images).view());
        Real steepest(0), most(0);
        for (Index a = 0; a < space_->size(); ++a)
            steepest = math::max(steepest, norm(space_->image.block(0, a, n, 1)));
        Matrix source(n, 1);
        Vector potential(n);
        for (Index j = 0; j < active; ++j) {
            for (Index k = 0; k < n; ++k)
                charges_(k) = math::abs(Real(c(k, frozen + j) * vector(k, 0)));
            interaction_.apply(charges_, potential, workspace_);
            for (Index i = 0; i < active; ++i) {
                for (Index k = 0; k < n; ++k)
                    source(k, 0) = c(k, frozen + i) * potential(k);
                const Real tau = norm(energy_
                                          ->amplitudes[static_cast<std::size_t>(
                                              pair_position(std::min(i, j), std::max(i, j)))]
                                          .view());
                most = math::max(most, Real(norm(std::as_const(source).view()) +
                                            4 * tau * steepest * norm(vector.view())));
            }
        }
        const Index roundings = gausslet_scf::detail::energy_roundings(
            gausslet_scf::detail::action_roundings(plan), n, reference_->occupied());
        // `Real` may not have this integer.
        const Real share = math::convert<Real>(math::from_integer<Work>(roundings)) *
                           Real(scalar_traits<Real>::epsilon() / 2);
        result.inside_limit = share * most;
        for (Index p = 0; p < inside.columns(); ++p)
            for (Index a = 0; a < inside.rows(); ++a)
                result.inside = math::max(result.inside, math::abs(inside(a, p)));
        detail::require(result.inside <= result.inside_limit, ErrorKind::numerical_failure,
                        "Residual has a part in the space of the virtual functions");
    }

    template <class Sample>
    static Lowering<Real> lowering(const Real& theta, Index count, const Sample& sample) {
        detail::require(gausslet_product::detail::positive(theta), ErrorKind::invalid_input,
                        "Invalid length of the step");
        detail::require_count(count);
        Lowering<Real> result{theta, Real(0), Real(0), {}};
        std::vector<Real> values;
        for (Index k = 0; k < count; ++k) {
            result.samples.push_back(sample(k));
            const StepSample<Real>& s = result.samples.back();
            values.push_back(theta * Real(2 * s.b - theta * s.a));
            result.mean += values.back();
        }
        const Real n = math::from_integer<Real>(count);
        result.mean /= n;
        Real squares(0);
        for (const Real& q : values)
            squares += Real(q - result.mean) * Real(q - result.mean);
        result.deviation = math::sqrt(Real(squares / Real(n * Real(n - 1))));
        detail::require(math::is_finite(result.deviation), ErrorKind::numerical_failure,
                        "Lowering by the step is not finite");
        return result;
    }

    const Reference<Real, Work>* reference_;
    const VirtualSpace<Real, Work>* space_;
    const SpaceEnergy<Real>* energy_;
    gausslet_product::detail::Shape shape_;
    gausslet_product::OneBody<Real, Work> h_;
    gausslet_product::Interaction<Real, Work> interaction_;
    Workspace<Real> workspace_;
    Vector charges_;
    std::vector<Matrix> vectors_, decays_; // of the distinct axes
    std::vector<Vector> values_;
    std::array<const Vector*, 3> kinetic_{};
    std::array<std::size_t, 3> axis_set_{};
    StepSum<Real> sum_;
};

struct StepRequest {
    std::uint64_t seed;
    Index vectors;        // for the mean, 2 to `most_vectors`
    Index second_vectors; // for the second step, the same; without it zero
};

namespace detail {
inline void require_counts(const StepRequest& request) {
    require_count(request.vectors);
    if (request.second_vectors != 0)
        require_count(request.second_vectors);
}
} // namespace detail

// E_1^(2) of GMP-EQ-009 with everything that it was formed from. It is a random number with the
// deviation of `first`.
template <RealScalar Real> struct StepEnergy {
    // Of the space with the step. The pairs are the changes of e_S and e_T by the step.
    std::vector<PairEnergy<Real>> pairs;
    Real opposite_spin, same_spin, correlation;
    StepLength<Real> length;
    std::optional<Lowering<Real>> first;  // absent if the length is zero
    std::optional<Lowering<Real>> second; // also absent without vectors for it

    // 1.5 (L + 3 sigma): estimated magnitude of what the first step leaves, no bound.
    std::optional<Real> left() const {
        if (!second)
            return std::nullopt;
        return Real(Real(3 * Real(second->mean + 3 * second->deviation)) / 2);
    }
};

template <RealScalar Real, RealScalar Work>
    requires Preparation<Work, Real>
StepEnergy<Real> step_energy(const Reference<Real, Work>& reference,
                             const VirtualSpace<Real, Work>& space, const SpaceEnergy<Real>& energy,
                             const StepRequest& request) {
    detail::require_counts(request);
    Remainder<Real, Work> step(reference, space, energy);
    StepEnergy<Real> result{{},
                            energy.opposite_spin,
                            energy.same_spin,
                            energy.correlation,
                            step.length(request.seed),
                            std::nullopt,
                            std::nullopt};
    for (const PairEnergy<Real>& pair : energy.pairs)
        result.pairs.push_back({pair.i, pair.j, Real(0), Real(0)});
    const Real theta = result.length.theta;
    if (theta == 0)
        return result;
    result.first = step.first(theta, request.seed, request.vectors);
    result.correlation -= result.first->mean;
    const Real count = math::from_integer<Real>(request.vectors);
    for (std::size_t p = 0; p < result.pairs.size(); ++p) {
        PairEnergy<Real>& pair = result.pairs[p];
        for (const StepSample<Real>& sample : result.first->samples) {
            const PairTraces<Real>& x = sample.pairs[p];
            pair.singlet -= theta * Real(2 * x.b[0] - theta * x.a[0]);
            pair.triplet -= theta * Real(2 * x.b[1] - theta * x.a[1]);
        }
        pair.singlet /= count;
        pair.triplet /= count;
        const Real orders(pair.i == pair.j ? 1 : 2);
        result.opposite_spin += orders * Real(pair.singlet + pair.triplet);
        result.same_spin += orders * Real(2 * pair.triplet);
    }
    if (request.second_vectors > 0)
        result.second = step.second(theta, request.seed, request.second_vectors);
    return result;
}

// Bytes of one `step_energy`, at most, beside the reference, the space and its amplitudes.
struct StepSizes {
    Index vectors;  // of the length N
    Index matrices; // of the space and of the axes
    Index samples;
    Index total;
};

// Before any allocation of the size of the basis, for at most `space` virtual functions.
template <RealScalar Real, RealScalar Work>
    requires Preparation<Work, Real>
StepSizes step_sizes(const gausslet_product::ProductPlan<Real, Work>& plan, Index occupied,
                     Index frozen, Index space, const StepRequest& request) {
    using gausslet_product::detail::product;
    using gausslet_product::detail::sum;
    const auto kind = ErrorKind::invalid_input;
    detail::require(occupied > 0 && frozen >= 0 && frozen < occupied, kind,
                    "No active occupied orbital");
    detail::require(space > 0, kind, "No virtual function");
    detail::require_counts(request);
    const Index bytes = stored_bytes<Real>(), active = occupied - frozen;
    const Index ordered = product({active, active});
    StepSizes result{};
    // One step in the other: two sets of four blocks with a column for each term, of which the
    // outer step uses one, six vectors for each ordered pair, and single ones.
    const Index blocks = request.second_vectors > 0 ? 4 : 3;
    result.vectors = product({plan.sizes().functions, bytes,
                              sum(product({blocks, most_terms}), sum(product({6, ordered}), 12))});
    result.matrices = product({bytes, space, sum(product({8, most_terms}), ordered)});
    for (const auto& axis : plan.axes())
        result.matrices =
            sum(result.matrices, product({bytes, axis.size(), sum(axis.size(), most_terms + 66)}));
    const Index pairs = product({active, active + 1}) / 2;
    // A vector that grows holds up to three times its elements for a moment.
    const Index sample = sum(product({3, pairs, 2 * Index(sizeof(Index)) + 4 * bytes}),
                             3 * (Index(sizeof(StepSample<Real>)) + 3 * bytes + 32));
    result.samples = product(
        {sum(sum(length_vectors, request.vectors), sum(request.second_vectors, 4)), sample});
    result.total = sum(sum(result.vectors, result.matrices), sum(result.samples, 4096));
    return result;
}

} // namespace mahoqc::gausslet_mp2
