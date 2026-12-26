#ifndef MAHOQC_CC_KERNEL_HPP
#define MAHOQC_CC_KERNEL_HPP

// What the residuals of both formulations are written with. Private to cc.

#include "memory.hpp"

#include "mahoqc/core/math.hpp"
#include "mahoqc/linalg/operations.hpp"

#include <algorithm>
#include <complex>
#include <string>

namespace mahoqc::cc::detail::kernel {

using linalg::ConstMatrixView;
using linalg::MatrixView;
using enum IndexClass;

inline constexpr std::array<Spin, 2> spins{Spin::alpha, Spin::beta};
constexpr std::size_t position(Spin s) { return s == Spin::alpha ? 0 : 1; }
constexpr Spin other(Spin s) { return s == Spin::alpha ? Spin::beta : Spin::alpha; }

// The two spins of the held blocks of doubles.
struct SpinPair {
    Spin first, second;
};
inline constexpr std::array<SpinPair, 3> held_pairs{
    {{Spin::alpha, Spin::alpha}, {Spin::beta, Spin::beta}, {Spin::alpha, Spin::beta}}};
constexpr std::size_t held(Spin s, Spin u) { return s == u ? position(s) : 2; }

template <typename Scalar> Scalar conjugate(const Scalar& x) {
    if constexpr (scalar_traits<Scalar>::is_complex) {
        return std::conj(x);
    } else {
        return x;
    }
}

template <typename Scalar> void finite(const Scalar& x, const char* what) {
    bool ok;
    if constexpr (scalar_traits<Scalar>::is_complex) {
        ok = math::is_finite(x.real()) && math::is_finite(x.imag());
    } else {
        ok = math::is_finite(x);
    }
    if (!ok) {
        throw Error(ErrorKind::numerical_failure, std::string("CCSD nonfinite ") + what);
    }
}
template <typename Scalar> void finite(std::span<const Scalar> all, const char* what) {
    for (const Scalar& x : all) {
        finite(x, what);
    }
}
template <typename Scalar> void finite(const Amplitudes<Scalar>& t, const char* what) {
    for (const Spin s : spins) {
        const auto& m = t.singles(s);
        finite(std::span(m.data(), static_cast<std::size_t>(m.rows() * m.columns())), what);
    }
    for (const auto& [s, u] : held_pairs) {
        if (t.closed_shell() && s == u) {
            continue;
        }
        const auto& d = t.doubles(s, u);
        finite(std::span(d.data(), static_cast<std::size_t>(d.size())), what);
    }
}

// A contiguous matrix.
template <typename Element>
linalg::BasicMatrixView<Element> matrix(Element* data, Index rows, Index columns) {
    return {data, rows, columns, std::max(Index{1}, rows)};
}

enum class Form { plain, transposed, adjoint };

// result += factor op(left) op(right). linalg has the product of real matrices.
template <typename Scalar>
void add_product(Form left_form, Form right_form, const Scalar& factor,
                 ConstMatrixView<Scalar> left, ConstMatrixView<Scalar> right,
                 MatrixView<Scalar> result) {
    if constexpr (scalar_traits<Scalar>::is_complex) {
        const auto element = [](Form form, const ConstMatrixView<Scalar>& m, Index i, Index j) {
            return form == Form::plain        ? m(i, j)
                   : form == Form::transposed ? m(j, i)
                                              : conjugate<Scalar>(m(j, i));
        };
        const Index inner = left_form == Form::plain ? left.columns() : left.rows();
        for (Index j = 0; j < result.columns(); ++j) {
            for (Index k = 0; k < inner; ++k) {
                const Scalar scaled = factor * element(right_form, right, k, j);
                for (Index i = 0; i < result.rows(); ++i) {
                    result(i, j) += element(left_form, left, i, k) * scaled;
                }
            }
        }
    } else {
        const auto form = [](Form f) {
            return f == Form::plain ? linalg::Transpose::none : linalg::Transpose::transpose;
        };
        linalg::multiply(form(left_form), form(right_form), factor, left, right, Scalar(1), result);
    }
}

// Four indices over stored elements. order() names the same elements by a
// permutation of the indices, so that no exchange counterpart is stored.
template <typename Element> struct Four {
    Element* data;
    std::array<Index, 4> size, stride;

    Four(Element* first, Index n0, Index n1, Index n2, Index n3)
        : data(first), size{n0, n1, n2, n3}, stride{1, n0, n0 * n1, n0 * n1 * n2} {}

    Element& operator()(Index i, Index j, Index k, Index l) const {
        return data[i * stride[0] + j * stride[1] + k * stride[2] + l * stride[3]];
    }
    Four order(std::size_t i, std::size_t j, std::size_t k, std::size_t l) const {
        Four result = *this;
        result.size = {size[i], size[j], size[k], size[l]};
        result.stride = {stride[i], stride[j], stride[k], stride[l]};
        return result;
    }
};

// action(i, j, k, l) for all elements, the first index fastest.
template <typename Action> void for_each(const std::array<Index, 4>& size, Action&& action) {
    for (Index l = 0; l < size[3]; ++l) {
        for (Index k = 0; k < size[2]; ++k) {
            for (Index j = 0; j < size[1]; ++j) {
                for (Index i = 0; i < size[0]; ++i) {
                    action(i, j, k, l);
                }
            }
        }
    }
}

// The elements in the order of the view, as the matrix of the first `split`
// indices and the others.
template <typename Scalar>
ConstMatrixView<Scalar> gather(const Four<const Scalar>& from, std::size_t split,
                               Array<Scalar>& to) {
    Index rows = 1, columns = 1;
    for (std::size_t axis = 0; axis < 4; ++axis) {
        (axis < split ? rows : columns) *= from.size[axis];
    }
    require(rows * columns <= to.size(), "cc: a reordered factor exceeds its buffer");
    Scalar* next = to.data();
    for_each(from.size, [&](Index i, Index j, Index k, Index l) { *next++ = from(i, j, k, l); });
    return matrix<const Scalar>(to.data(), rows, columns);
}

// The sum of the parts of an energy, in the order of the calls.
template <typename Real> struct CompensatedReal {
    Real value{}, correction{};
    void add(const Real& term) {
        const Real y = term - correction, next = value + y;
        correction = (next - value) - y;
        value = next;
    }
};
template <typename Scalar> class CompensatedSum {
  public:
    void add(const Scalar& term) {
        if constexpr (scalar_traits<Scalar>::is_complex) {
            re_.add(term.real());
            im_.add(term.imag());
        } else {
            re_.add(term);
        }
    }
    Scalar value() const {
        if constexpr (scalar_traits<Scalar>::is_complex) {
            return {re_.value, im_.value};
        } else {
            return re_.value;
        }
    }

  private:
    using Real = typename scalar_traits<Scalar>::real_type;
    CompensatedReal<Real> re_, im_;
};

} // namespace mahoqc::cc::detail::kernel

#endif
