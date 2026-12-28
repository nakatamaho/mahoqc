// How far the rounding of the bordered solve of DII-EQ-002 stays below the limits 64 e and
// 8 sqrt(e) up to the largest order (docs/verification/scf.md, "Limits for order 31"). binary128
// against MPFR with 512 bits. Not a test: it prints one row for each family of errors and order.
// The eigenvalues in binary128 are compared with those of the same Gram matrix, which is divided by
// its largest diagonal element and diagonalized again with 512 bits. That is the error of the
// eigenvalues with the normalization, not the backward error of the decomposition. The numbers are
// cut, not rounded, to three digits.
// Usage: measure_extrapolation FAMILY TRIALS
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/linalg/backend_control.hpp"
#include "mahoqc/linalg/operations.hpp"
#include "mahoqc/scf/extrapolation.hpp"

#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace {
using namespace mahoqc;
using R = std::type_identity_t<Binary128>;
using W = std::type_identity_t<MultiPrecision>;
using linalg::Matrix;
using linalg::Vector;
using Errors = std::vector<std::vector<R>>;

struct Random {
    std::uint64_t state;
    R operator()() { // uniform in [-1, 1)
        state += 0x9e3779b97f4a7c15U;
        std::uint64_t z = state;
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9U;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebU;
        return R(static_cast<long>((z ^ (z >> 31)) >> 11)) / R(1L << 52) - R(1);
    }
};
R power(int base, const R& exponent) { return math::exp(R(exponent * math::log(R(base)))); }
const R e = scalar_traits<R>::epsilon();

struct Row {
    Index solved = 0, conditioned = 0, other = 0;
    R eigenvalue{0}, backward{0}, excess{0}, accepted{1}, refused{0};
};

template <class T> Matrix<T> gram_of(const Errors& errors) {
    const Index n = std::ssize(errors);
    Matrix<T> g(n, n);
    for (Index i = 0; i < n; ++i)
        for (Index j = 0; j <= i; ++j) {
            T sum(0);
            const auto &a = errors[static_cast<std::size_t>(i)],
                       &b = errors[static_cast<std::size_t>(j)];
            for (std::size_t k = 0; k < a.size(); ++k)
                sum += math::convert<T>(a[k]) * math::convert<T>(b[k]);
            g(i, j) = g(j, i) = sum;
        }
    return g;
}
// The eigenvalues of the scaled bordered matrix, in ascending order, and its eigenvectors.
template <class T> Vector<T> spectrum(const Matrix<T>& g, Matrix<T>& a) {
    const Index n = g.rows();
    T largest(0);
    for (Index i = 0; i < n; ++i)
        largest = std::max(largest, g(i, i));
    a = Matrix<T>(n + 1, n + 1);
    for (Index i = 0; i < n; ++i) {
        for (Index j = 0; j < n; ++j)
            a(i, j) = g(i, j) / largest;
        a(i, n) = a(n, i) = T(1);
    }
    Vector<T> values(n + 1);
    linalg::symmetric_eigen(a.view(), values.view());
    return values;
}
template <class T> T ratio(const Vector<T>& values) {
    T low = math::abs(values(0)), high = low;
    for (Index i = 1; i < values.size(); ++i) {
        low = std::min(low, math::abs(values(i)));
        high = std::max(high, math::abs(values(i)));
    }
    return low / high;
}

// Solves for errors as the SCF does and compares with 512 bits. Returns the coefficients.
Vector<R> measure(Errors errors, Row& row) {
    R scale(0);
    for (const auto& v : errors)
        for (const R& x : v)
            scale = std::max(scale, math::abs(x));
    for (auto& v : errors)
        for (R& x : v)
            x /= scale;
    const auto g = gram_of<R>(errors);
    const R affine = R(8) * math::sqrt(e);
    scf::Extrapolation<R> x = scf::extrapolate<R>(g, R(64) * e, affine);
    Matrix<R> a;
    Matrix<W> b, exact;
    const auto values = spectrum(g, a);
    // The same matrix with 512 bits, for the error of the eigenvalues alone.
    Matrix<W> same(g.rows(), g.rows());
    for (Index i = 0; i < g.rows(); ++i)
        for (Index j = 0; j < g.rows(); ++j)
            same(i, j) = math::convert<W>(g(i, j));
    const auto wide = spectrum(same, b);
    const W top = std::max(math::abs(wide(0)), math::abs(wide(wide.size() - 1)));
    for (Index i = 0; i < values.size(); ++i)
        row.eigenvalue = std::max(
            row.eigenvalue,
            math::convert<R>(W(math::abs(W(math::convert<W>(values(i)) - wide(i))) / top)));
    const R true_ratio = math::convert<R>(ratio(wide));
    if (x.status != scf::ExtrapolationStatus::accepted) {
        ++(x.status == scf::ExtrapolationStatus::ill_conditioned ? row.conditioned : row.other);
        row.refused = std::max(row.refused, true_ratio);
        return Vector<R>();
    }
    ++row.solved;
    row.accepted = std::min(row.accepted, true_ratio);
    // The backward error that the function sees, to a factor of two: the limits that it still
    // meets. The search ends at e/64, which then is an upper bound only.
    R limit = R(64) * e;
    while (limit > e / R(64) && scf::extrapolate<R>(g, R(limit / R(2)), affine).status !=
                                    scf::ExtrapolationStatus::backward_error)
        limit /= R(2);
    row.backward = std::max(row.backward, limit);
    // The norm that the coefficients reach against the smallest one, both from the exact Gram
    // matrix.
    const auto h = gram_of<W>(errors);
    const auto levels = spectrum(h, exact);
    const Index n = g.rows();
    std::vector<W> best(static_cast<std::size_t>(n), W(0));
    W largest(0), sum(0), reached(0), least(0);
    for (Index i = 0; i < n; ++i)
        largest = std::max(largest, h(i, i));
    for (Index i = 0; i < n; ++i) {
        for (Index k = 0; k <= n; ++k)
            best[static_cast<std::size_t>(i)] += exact(i, k) * exact(n, k) / levels(k);
        sum += math::convert<W>(x.coefficients(i));
    }
    for (Index i = 0; i < n; ++i)
        for (Index j = 0; j < n; ++j) {
            reached +=
                math::convert<W>(x.coefficients(i)) * h(i, j) * math::convert<W>(x.coefficients(j));
            least +=
                best[static_cast<std::size_t>(i)] * h(i, j) * best[static_cast<std::size_t>(j)];
        }
    const W excess = math::abs(W(reached / (sum * sum) - least)) / largest;
    row.excess = std::max(row.excess, math::convert<R>(W(math::sqrt(excess))));
    return std::move(x.coefficients);
}

Errors family(const std::string& name, int degree, Index n, std::size_t size, Random& random) {
    Errors out;
    if (name == "dependent") // the bordered matrix is just regular, or singular
        size = static_cast<std::size_t>(n - 1 - degree);
    std::vector<R> common(size), spectrum(size);
    for (std::size_t k = 0; k < size; ++k) {
        common[k] = random();
        spectrum[k] = degree == 0 ? R((random() + R(1)) / R(2)) : R(R(degree) * random());
    }
    for (Index m = 0; m < n; ++m) {
        std::vector<R> v(size);
        for (std::size_t k = 0; k < size; ++k) {
            if (name == "powers")
                v[k] = m == 0 ? common[k] : R(out.back()[k] * spectrum[k]);
            else
                v[k] = random();
            if (name == "near")
                v[k] = common[k] + v[k] * power(10, R(-2 * degree));
            if (name == "falling")
                v[k] *= power(10, R(R(-m * degree) / R(4)));
        }
        out.push_back(std::move(v));
    }
    return out;
}
// The errors that the method itself makes: x -> x - (A x - b) for a diagonal A with eigenvalues of
// both signs, as at a saddle point, and with a history of n pairs.
void iteration(Index n, std::size_t size, Random& random, Row& row) {
    std::vector<R> a(size), x(size);
    for (std::size_t k = 0; k < size; ++k) {
        a[k] = R(R(9) / R(10) * random() + R(1) / R(2));
        x[k] = random();
    }
    Errors errors, plain;
    for (int step = 0; step < 4 * n; ++step) {
        std::vector<R> error(size), next(size);
        R most(0);
        for (std::size_t k = 0; k < size; ++k) {
            error[k] = a[k] * x[k];
            next[k] = x[k] - error[k];
            most = std::max(most, math::abs(error[k]));
        }
        if (!(most > R(8) * e * e))
            return;
        errors.push_back(error);
        plain.push_back(next);
        if (std::ssize(errors) > n) {
            errors.erase(errors.begin());
            plain.erase(plain.begin());
        }
        x = plain.back();
        while (errors.size() > 1) {
            const auto c = measure(errors, row);
            if (c.size() == 0) {
                errors.erase(errors.begin());
                plain.erase(plain.begin());
                continue;
            }
            std::fill(x.begin(), x.end(), R(0));
            for (std::size_t m = 0; m < plain.size(); ++m)
                for (std::size_t k = 0; k < size; ++k)
                    x[k] += c(static_cast<Index>(m)) * plain[m][k];
            break;
        }
    }
}
std::string brief(const R& x) {
    const auto s = format_decimal(x);
    return s.substr(0, 4) + s.substr(s.find('e'));
}
} // namespace

int main(int argc, char** argv) {
    try {
        if (argc != 3)
            throw std::runtime_error("usage: measure_extrapolation FAMILY TRIALS");
        establish_numerical_context({.mpfr_precision_bits = 512});
        linalg::set_backend_threads(1);
        const std::string name = argv[1];
        const int trials = std::stoi(argv[2]);
        const int degrees = name == "near"        ? 8
                            : name == "falling"   ? 5
                            : name == "powers"    ? 3
                            : name == "dependent" ? 2
                                                  : 1;
        std::cout << "family degree order numbers | solved, refused by the condition, by another "
                     "test | in units of e: "
                     "eigenvalues, backward error (to 2), smallest ratio solved, largest refused | "
                     "norm above the least, in sqrt(e)\n";
        for (int degree = 0; degree < degrees; ++degree)
            for (const Index n : {2, 8, 16, 24, 30})
                for (const std::size_t size : {std::size_t{40}, std::size_t{600}}) {
                    if (name == "dependent" && (size == 600 || n < 8))
                        continue;
                    Row row;
                    Random random{static_cast<std::uint64_t>(1000 * n + 10 * degree) + size};
                    for (int t = 0; t < trials; ++t) {
                        if (name == "iteration")
                            iteration(n, size, random, row);
                        else
                            (void)measure(family(name, degree, n, size, random), row);
                    }
                    std::cout << name << ' ' << degree << ' ' << n << ' ' << size << " | "
                              << row.solved << ' ' << row.conditioned << ' ' << row.other << " | "
                              << brief(row.eigenvalue / e) << ' ' << brief(row.backward / e) << ' '
                              << brief(row.accepted / e) << ' ' << brief(row.refused / e) << " | "
                              << brief(R(row.excess / math::sqrt(e))) << std::endl;
                }
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
