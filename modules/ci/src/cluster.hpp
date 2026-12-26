#ifndef MAHOQC_CI_CLUSTER_HPP
#define MAHOQC_CI_CLUSTER_HPP

#include "mahoqc/core/scalar.hpp"
#include "mahoqc/linalg/operations.hpp"

namespace mahoqc::ci::detail {

template <RealScalar R> R cluster_width(const R& scale, const R& residual) {
    return math::max<R>(8 * math::sqrt(scalar_traits<R>::epsilon()) * math::max(R(1), scale),
                        4 * residual);
}

template <RealScalar R>
void rotate_columns(linalg::MatrixView<R> x, const linalg::Matrix<R>& rotation) {
    linalg::Vector<R> row(x.columns());
    for (Index i = 0; i < x.rows(); ++i) {
        for (Index j = 0; j < x.columns(); ++j)
            row(j) = x(i, j);
        for (Index j = 0; j < x.columns(); ++j) {
            R sum(0);
            for (Index k = 0; k < x.columns(); ++k)
                sum += row(k) * rotation(k, j);
            x(i, j) = sum;
        }
    }
}

// CI-EQ-006. Each callback forms the lower triangle on the supplied
// columns. Keep the grouping independent of which observable is measured.
template <RealScalar R, typename Observable, typename Assign, typename Hamiltonian>
void resolve_clusters(linalg::MatrixView<R> vectors, linalg::VectorView<R> energies,
                      const R& tolerance, Observable observable, Assign assign, Hamiltonian h) {
    for (Index first = 0; first < energies.size();) {
        Index end = first + 1;
        while (end < energies.size() && energies(end) - energies(end - 1) <= tolerance)
            ++end;
        const Index count = end - first;
        if (count > 1) {
            const auto y = vectors.block(0, first, vectors.rows(), count);
            linalg::Vector<R> s(count);
            {
                linalg::Matrix<R> z(count, count);
                observable(y, z.view());
                linalg::symmetric_eigen(z.view(), s.view());
                rotate_columns(y, z);
            }
            for (Index begin = 0; begin < count;) {
                const Index group = assign(s(begin));
                Index next = begin + 1;
                while (next < count && assign(s(next)) == group)
                    ++next;
                const Index size = next - begin;
                const auto x = y.block(0, begin, y.rows(), size);
                linalg::Matrix<R> w(size, size);
                linalg::Vector<R> values(size);
                h(x, w.view());
                linalg::symmetric_eigen(w.view(), values.view());
                rotate_columns(x, w);
                for (Index j = 0; j < size; ++j)
                    energies(first + begin + j) = values(j);
                begin = next;
            }
        }
        first = end;
    }
}
} // namespace mahoqc::ci::detail
#endif
