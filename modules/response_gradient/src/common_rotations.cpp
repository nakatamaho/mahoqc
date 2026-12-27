#include "common_rotations.hpp"

#include "matrices.hpp"

#include <type_traits>
#include <utility>

namespace mahoqc::response_gradient::detail {
using linalg::ConstMatrixView;
using linalg::ConstVectorView;
using linalg::Matrix;
using linalg::MatrixView;
using linalg::Vector;
using linalg::VectorView;
using enum linalg::Transpose;

template <RealScalar R>
PairPreconditioner<R>::PairPreconditioner(Matrix<R> upper, Matrix<R> lower, const R& floor)
    : upper_(std::move(upper)), lower_(std::move(lower)), upper_levels_(upper_.rows()),
      lower_levels_(lower_.rows()), floor_(floor) {
    // An operator, a sum of two matrices, can leave the range as a difference of its levels can.
    const std::string what = "gap between occupied and virtual levels";
    require_finite(upper_, what);
    require_finite(lower_, what);
    linalg::symmetric_eigen(upper_.view(), upper_levels_.view());
    linalg::symmetric_eigen(lower_.view(), lower_levels_.view());
    for (Index k = 0; k < lower_levels_.size(); ++k)
        for (Index j = 0; j < upper_levels_.size(); ++j)
            require(math::is_finite(R(upper_levels_(j) - lower_levels_(k))), what);
}

template <RealScalar R>
void PairPreconditioner<R>::apply(ConstMatrixView<R> remainder, MatrixView<R> image) const {
    Matrix<R> over_levels = elements<R>(upper_, remainder, lower_);
    for (Index k = 0; k < over_levels.columns(); ++k)
        for (Index j = 0; j < over_levels.rows(); ++j)
            over_levels(j, k) /=
                math::max(R(math::abs(R(upper_levels_(j) - lower_levels_(k)))), floor_);
    const Matrix<R> half = product<R>(none, none, R(1), upper_, over_levels);
    linalg::multiply(none, transpose, R(1), half, lower_, R(0), image);
}

template <RealScalar R>
CommonRotations<R>::CommonRotations(const ResponseOrbitals<R>& orbitals, const R& floor)
    : common_(orbitals.common), occupied_{common_.closed + common_.open, common_.closed} {
    const Index c = common_.closed, o = common_.open, v = common_.virtuals, n = c + o + v;
    const auto add_kind = [this](Index lower, Index lower_size, Index upper, Index upper_size,
                                 std::array<bool, 2> spins) {
        for (Index p = lower; p < lower + lower_size; ++p)
            for (Index r = upper; r < upper + upper_size; ++r)
                pairs_.push_back({r, p, spins});
    };
    add_kind(0, c, c + o, v, {true, true});
    add_kind(c, o, c + o, v, {true, false});
    add_kind(0, c, c, o, {false, true});
    conditions_ = Vector<R>(size());
    if (size() == 0)
        return;

    // From the matrices over the functions, not from those over the orbitals of the spins.
    const std::string over_common = "Fock matrix over the common orbitals";
    std::array<Matrix<R>, 2> fock;
    for (std::size_t spin = 0; spin < 2; ++spin) {
        fock[spin] =
            elements<R>(common_.coefficients, orbitals.spins[spin].fock_ao, common_.coefficients);
        require_finite(fock[spin], over_common);
        projected_[spin] = fock[spin].clone();
        removed_[spin] = Matrix<R>(n, n);
    }
    // Implements RSP-EQ-012 and RSP-EQ-015.
    for (Index x = 0; x < size(); ++x) {
        const auto& [r, p, spins] = pairs_[static_cast<std::size_t>(x)];
        const R &alpha = fock[0](r, p), &beta = fock[1](r, p);
        const bool both = spins[0] && spins[1];
        conditions_(x) = both ? R(alpha + beta) : spins[0] ? alpha : beta;
        const R half = both ? R((alpha - beta) / R(2)) : R(0);
        // A sum or a difference of two elements can leave the range, and nothing would show it
        // where the solution is zero.
        require(math::is_finite(conditions_(x)) && math::is_finite(half), over_common);
        for (std::size_t spin = 0; spin < 2; ++spin) {
            if (!spins[spin])
                continue;
            const R kept = spin == 0 ? half : R(-half);
            projected_[spin](r, p) = projected_[spin](p, r) = kept;
            // Each triangle with its own element, so that an unsymmetric matrix shows.
            removed_[spin](r, p) = fock[spin](r, p) - kept;
            removed_[spin](p, r) = fock[spin](p, r) - kept;
        }
    }

    const auto part = [&](Index from, Index count, bool alpha, bool beta) {
        Matrix<R> h(count, count);
        for (Index q = 0; q < count; ++q)
            for (Index p = 0; p < count; ++p)
                h(p, q) =
                    !beta ? projected_[0](from + p, from + q)
                    : !alpha
                        ? projected_[1](from + p, from + q)
                        : R(projected_[0](from + p, from + q) + projected_[1](from + p, from + q));
        return h;
    };
    if (c * v > 0)
        kinds_[0].emplace(part(c + o, v, true, true), part(0, c, true, true), floor);
    if (o * v > 0)
        kinds_[1].emplace(part(c + o, v, true, false), part(c, o, true, false), floor);
    if (c * o > 0)
        kinds_[2].emplace(part(c, o, false, true), part(0, c, false, true), floor);
}

template <RealScalar R>
Matrix<R> CommonRotations<R>::block(ConstVectorView<R> z, std::size_t spin) const {
    const Index o = occupied_[spin];
    Matrix<R> out(common_.coefficients.columns() - o, o);
    for (Index x = 0; x < size(); ++x)
        if (const Pair& pair = pairs_[static_cast<std::size_t>(x)]; pair.spins[spin])
            out(pair.r - o, pair.p) = z(x);
    return out;
}

template <RealScalar R>
Matrix<R> CommonRotations<R>::spread(ConstVectorView<R> z, std::size_t spin) const {
    const Index n = common_.coefficients.columns();
    Matrix<R> out(n, n);
    for (Index x = 0; x < size(); ++x)
        if (const Pair& pair = pairs_[static_cast<std::size_t>(x)]; pair.spins[spin])
            out(pair.r, pair.p) = out(pair.p, pair.r) = z(x);
    return out;
}

template <RealScalar R>
void CommonRotations<R>::collect(const std::vector<Matrix<R>>& blocks, VectorView<R> to) const {
    for (Index x = 0; x < size(); ++x) {
        const Pair& pair = pairs_[static_cast<std::size_t>(x)];
        to(x) = R(0);
        for (std::size_t spin = 0; spin < 2; ++spin)
            if (pair.spins[spin])
                to(x) += blocks[spin](pair.r - occupied_[spin], pair.p);
    }
}

// Implements the first sum of RSP-EQ-016.
template <RealScalar R>
void CommonRotations<R>::add_commutators(ConstVectorView<R> z, VectorView<R> to) const {
    for (std::size_t spin = 0; spin < 2; ++spin) {
        const Matrix<R> whole = spread(z, spin), term = commutator<R>(projected_[spin], whole);
        for (Index x = 0; x < size(); ++x) {
            const Pair& pair = pairs_[static_cast<std::size_t>(x)];
            to(x) += term(pair.r, pair.p);
        }
    }
}

template <RealScalar R>
void CommonRotations<R>::precondition(ConstVectorView<R> v, VectorView<R> image) const {
    Index first = 0;
    for (const auto& kind : kinds_) {
        if (!kind)
            continue;
        const Index rows = kind->upper_levels().size(), columns = kind->lower_levels().size();
        kind->apply(ConstMatrixView<R>(v.data() + first, rows, columns, rows),
                    MatrixView<R>(image.data() + first, rows, columns, rows));
        first += rows * columns;
    }
}

template <RealScalar R>
Matrix<R> CommonRotations<R>::antisymmetric_part(ConstVectorView<R> z,
                                                 const Vector<R>& residuals) const {
    const Index n = common_.coefficients.columns();
    Matrix<R> out(n, n);
    for (std::size_t spin = 0; size() > 0 && spin < 2; ++spin) {
        Matrix<R> density = spread(z, spin); // n + Z, whose blocks do not overlap
        for (Index i = 0; i < occupied_[spin]; ++i)
            density(i, i) = R(1);
        add(out, commutator<R>(removed_[spin], density));
    }
    for (Index x = 0; x < size(); ++x) {
        const Pair& pair = pairs_[static_cast<std::size_t>(x)];
        out(pair.r, pair.p) -= residuals(x);
        out(pair.p, pair.r) += residuals(x);
    }
    return out;
}

template class PairPreconditioner<Binary32>;
template class PairPreconditioner<Binary64>;
template class CommonRotations<Binary32>;
template class CommonRotations<Binary64>;
#if defined(MAHOQC_ENABLE_BINARY128)
template class PairPreconditioner<Binary128>;
template class CommonRotations<Binary128>;
#endif
#if defined(MAHOQC_ENABLE_MPFR)
template class PairPreconditioner<MultiPrecision>;
template class CommonRotations<MultiPrecision>;
#endif

} // namespace mahoqc::response_gradient::detail
