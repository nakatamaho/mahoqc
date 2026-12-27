// The open-shell reference of mahoqc/posthf/open_shell.hpp (docs/design/mp2.md, "Step 1:
// open-shell reference in posthf"). The matrices are made from the result: chosen
// energies, couplings and rational rotations, so that every expected number is known from
// the definitions CC-EQ-026 and CC-EQ-027 and none is output of the module.
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/posthf/open_shell.hpp"

#include <algorithm>
#include <initializer_list>
#include <iostream>
#include <stdexcept>
#include <string_view>

namespace {
using namespace mahoqc;
using namespace mahoqc::posthf;
using linalg::Matrix;
using enum ReferenceStatus;
using Labels = std::vector<scf::OrbitalLabel>;
using Blocks = std::vector<scf::SpeciesBlock>;

void check(bool ok, const std::string& message) {
    if (!ok)
        throw std::runtime_error(message);
}
template <RealScalar R> R infinity() { return math::adjacent(scalar_traits<R>::largest(), true); }
template <RealScalar R> R nan() { return R(infinity<R>() - infinity<R>()); }
template <RealScalar R> R whole(Index i) { return R(static_cast<int>(i)); }

template <RealScalar R> Matrix<R> filled(Index rows, Index columns, const R& x) {
    Matrix<R> m(rows, columns);
    for (Index q = 0; q < columns; ++q)
        for (Index p = 0; p < rows; ++p)
            m(p, q) = x;
    return m;
}
template <RealScalar R> Matrix<R> diagonal(std::initializer_list<int> values) {
    Matrix<R> m(std::ssize(values), std::ssize(values));
    Index i = 0;
    for (const int x : values) {
        m(i, i) = R(x);
        ++i;
    }
    return m;
}
template <RealScalar R> void both(Matrix<R>& m, Index p, Index q, const R& x) {
    m(p, q) = m(q, p) = x;
}
// Rounding of sums of at most 36 products that are below 2^10 here.
template <RealScalar R> void near(const R& x, const R& y, const std::string& what) {
    check(math::abs(R(x - y)) <= R(1 << 15) * scalar_traits<R>::epsilon(), what);
}
template <RealScalar R>
void exactly(const ReferenceDefect<R>& x, const R& value, const std::string& what) {
    check(x.status == measured && x.value == value, what);
}
template <RealScalar R> void overflows(const ReferenceDefect<R>& x, const std::string& what) {
    check(x.status == nonfinite_result && !math::is_finite(x.value), what);
}
template <class F> void throws(ErrorKind kind, std::string_view text, F&& f) {
    try {
        f();
    } catch (const Error& e) {
        check(e.kind() == kind && std::string_view(e.what()).find(text) != std::string_view::npos,
              std::string("another error: ") + e.what());
        return;
    }
    check(false, "no error: " + std::string(text));
}

template <RealScalar R> void transformation() {
    Matrix<R> f(3, 3), c(3, 2);
    for (Index i = 0; i < 9; ++i)
        f(i / 3, i % 3) = whole<R>(i + 1); // 1 2 3 / 4 5 6 / 7 8 9
    c(0, 0) = c(2, 0) = R(1);
    c(1, 1) = R(2);
    c(2, 1) = R(-1);
    const Matrix<R> m = over_orbitals<R>(f, c);
    check(m.rows() == 2 && m.columns() == 2 && m(0, 0) == R(20) && m(0, 1) == R(8) &&
              m(1, 0) == R(4) && m(1, 1) == R(1),
          "C^T F C");
    const Matrix<R> none(3, 0), small(2, 2);
    check(over_orbitals<R>(f, none).rows() == 0, "no orbitals");
    throws(ErrorKind::internal_error, "", [&] { over_orbitals<R>(small, c); });
}

// Two closed, two open, three virtual orbitals. What the blocks do not name is NaN, the
// transposed elements included, so that a wrong class or spin is not measured at all.
template <RealScalar R> struct Classes {
    Matrix<R> a = filled<R>(7, 7, nan<R>()), b = filled<R>(7, 7, nan<R>());
    Classes() {
        const std::array<int, 6> five{1, 2, 2, 4, 0, 0}; // norm 5
        const std::array<int, 4> eighteen{2, 8, 0, 16};  // norm 18
        for (Index q = 0; q < 3; ++q)
            for (Index p = 0; p < 2; ++p) {
                const int x = five[static_cast<std::size_t>(2 * q + p)];
                a(2 + p, 4 + q) = R(x);
                a(p, 4 + q) = R(100);
                b(p, 4 + q) = R(8 * x - 100);
            }
        for (Index q = 0; q < 2; ++q)
            for (Index p = 0; p < 2; ++p)
                b(p, 2 + q) = R(eighteen[static_cast<std::size_t>(2 * q + p)]);
        for (Index p = 0; p < 7; ++p) {
            a(p, p) = R(p == 6 ? -9 : 1);
            b(p, p) = R(p == 0 ? 11 : -2);
        }
    }
    OpenShellBlocks<R> measure() const { return open_shell_blocks<R>(a, b, 4, 2); }
};

template <RealScalar R> void stationarity() {
    const Classes<R> clean;
    const auto same = [](const OpenShellBlocks<R>& m, int skip) {
        for (int i = 0; i < 5; ++i) {
            const auto& x = i < 2    ? m.diagonal[static_cast<std::size_t>(i)]
                            : i == 2 ? m.alpha_open_virtual
                            : i == 3 ? m.beta_closed_open
                                     : m.closed_virtual_sum;
            if (i == skip)
                check(x.status == nonfinite_entry, "an element that is not finite");
            else
                exactly<R>(x, R(std::array{9, 11, 5, 18, 40}[static_cast<std::size_t>(i)]),
                           "norm " + std::to_string(i));
        }
    };
    same(clean.measure(), -1);
    // One element that is not finite is reported by its own block alone.
    for (const R& bad : {infinity<R>(), nan<R>()}) {
        const auto one = [&](int block, std::size_t spin, Index p, Index q) {
            Classes<R> m;
            (spin == 0 ? m.a : m.b)(p, q) = bad;
            same(m.measure(), block);
        };
        one(0, 0, 6, 6);
        one(1, 1, 0, 0);
        one(2, 0, 3, 6);
        one(3, 1, 1, 3);
        one(4, 0, 0, 4);
        one(4, 1, 1, 6);
    }
    // Finite elements whose norm, or whose sum over the spins, is not.
    const R top = scalar_traits<R>::largest();
    Classes<R> m;
    m.a(2, 4) = m.a(3, 6) = top;
    overflows<R>(m.measure().alpha_open_virtual, "norm of f_ov");
    m.b(0, 2) = m.b(1, 3) = top;
    overflows<R>(m.measure().beta_closed_open, "norm of f_co");
    m.a(0, 4) = m.b(0, 4) = top;
    check(m.measure().closed_virtual_sum.status == nonfinite_entry, "f_cv of both spins");
    m.b(0, 4) = R(0);
    m.a(1, 5) = top;
    m.b(1, 5) = R(0);
    overflows<R>(m.measure().closed_virtual_sum, "norm of the sum");
    // Squares that leave the range at either end.
    for (const R& x :
         {R(R(4) * scalar_traits<R>::smallest_normal()), R(scalar_traits<R>::largest() / R(8))}) {
        Matrix<R> f(3, 3);
        f(1, 2) = x;
        exactly<R>(open_shell_blocks<R>(f, f, 2, 1).alpha_open_virtual, x, "range");
        exactly<R>(occupied_virtual_norm<R>(f, 2), x, "range");
    }
    // Classes without orbitals. Four orbitals with every element one.
    const Matrix<R> ones = filled<R>(4, 4, R(1)), nothing(0, 0);
    const auto expect = [&](Index a, Index b, int ov, int co, int cv) {
        const auto x = open_shell_blocks<R>(ones, ones, a, b);
        const auto norm = [](int squared) -> R { return math::sqrt(R(squared)); };
        exactly<R>(x.alpha_open_virtual, norm(ov), "f_ov without a class");
        exactly<R>(x.beta_closed_open, norm(co), "f_co without a class");
        exactly<R>(x.closed_virtual_sum, norm(4 * cv), "f_cv without a class");
    };
    expect(2, 2, 0, 0, 4); // no open
    expect(1, 0, 3, 0, 0); // no closed
    expect(4, 1, 0, 3, 0); // no virtual
    expect(4, 4, 0, 0, 0);
    expect(0, 0, 0, 0, 0);
    exactly<R>(open_shell_blocks<R>(nothing, nothing, 0, 0).diagonal[0], R(0), "no orbitals");

    const Matrix<R> wide(4, 5), five(5, 5);
    const auto refused = [](const OpenShellBlocks<R>& x) {
        check(x.diagonal[0].status == inconsistent && x.diagonal[1].status == inconsistent &&
                  x.alpha_open_virtual.status == inconsistent &&
                  x.beta_closed_open.status == inconsistent &&
                  x.closed_virtual_sum.status == inconsistent,
              "shapes and counts");
    };
    refused(open_shell_blocks<R>(wide, ones, 2, 1));
    refused(open_shell_blocks<R>(ones, wide, 2, 1));
    refused(open_shell_blocks<R>(ones, five, 2, 1));
    refused(open_shell_blocks<R>(ones, ones, 1, 2));
    refused(open_shell_blocks<R>(ones, ones, 5, 2));
    refused(open_shell_blocks<R>(ones, ones, 2, -1));
}

template <RealScalar R> void coupling_norm() {
    Matrix<R> f = filled<R>(5, 5, nan<R>());
    for (Index a = 2; a < 5; ++a)
        for (Index i = 0; i < 2; ++i)
            f(i, a) = R(std::array{1, 2, 2, 4, 0, 0}[static_cast<std::size_t>(2 * (a - 2) + i)]);
    exactly<R>(occupied_virtual_norm<R>(f, 2), R(5), "f_ia alone is read");
    exactly<R>(occupied_virtual_norm<R>(f, 0), R(0), "no occupied orbital");
    exactly<R>(occupied_virtual_norm<R>(f, 5), R(0), "no virtual orbital");
    check(occupied_virtual_norm<R>(f, 3).status == nonfinite_entry, "nonfinite f_ia");
    f(0, 2) = f(1, 4) = scalar_traits<R>::largest();
    overflows<R>(occupied_virtual_norm<R>(f, 2), "norm of f_ia");
    const Matrix<R> wide(4, 5);
    check(occupied_virtual_norm<R>(f, -1).status == inconsistent &&
              occupied_virtual_norm<R>(f, 6).status == inconsistent &&
              occupied_virtual_norm<R>(wide, 2).status == inconsistent,
          "shape and count");
    // The sum runs over i inside a, which fixes the last digits of every reported norm: the
    // squares after the one of the largest element are each lost, before it they are not.
    const Index many = 66;
    const R small = math::sqrt(scalar_traits<R>::epsilon()) / R(2);
    Matrix<R> g(many, many);
    g(1, 2) = R(1);
    for (Index a = 2; a < many; ++a)
        g(0, a) = small;
    exactly<R>(occupied_virtual_norm<R>(g, 2), R(1), "order of the sum");
}

// Orbitals C = T, T(i, i) = T(i, i + 1) = 1, and one more AO function that no orbital
// contains. The inverse of T has the elements (-1)^(j - i) for i <= j, so that S and
// F = T^-T f T^-1 are whole numbers.
template <RealScalar R> struct Oblique {
    Matrix<R> c, overlap, fock;
    explicit Oblique(const Matrix<R>& f)
        : c(f.rows() + 1, f.rows()), overlap(f.rows() + 1, f.rows() + 1),
          fock(f.rows() + 1, f.rows() + 1) {
        const Index n = f.rows();
        overlap(n, n) = R(1);
        fock(n, n) = R(7);
        for (Index j = 0; j < n; ++j) {
            c(j, j) = R(1);
            if (j > 0)
                c(j - 1, j) = R(1);
        }
        for (Index mu = 0; mu < n; ++mu)
            for (Index nu = 0; nu < n; ++nu)
                for (Index p = 0; p <= mu; ++p)
                    for (Index q = 0; q <= nu; ++q) {
                        const R sign((mu - p + nu - q) % 2 == 0 ? 1 : -1);
                        fock(mu, nu) += sign * f(p, q);
                        if (p == q)
                            overlap(mu, nu) += sign;
                    }
    }
    SemicanonicalSpin<R> step(const Matrix<R>& f, Index occupied, const Blocks& blocks = {},
                              const Labels& labels = {}) const {
        return semicanonical_spin<R>(c, fock, f, overlap, blocks, labels, occupied, "test step");
    }
};

// What holds for every result: C' = C U and f' = U^T f U, by written sums over the given f.
template <RealScalar R>
void consistent(const Oblique<R>& basis, const Matrix<R>& f, const SemicanonicalSpin<R>& x,
                Index occupied) {
    const Index n = f.rows();
    check(x.occupied == occupied && x.metric.status == measured && x.reduction.status == measured,
          "status of the step");
    near<R>(x.metric.value, R(0), "metric of the new orbitals");
    near<R>(x.reduction.value, R(0), "reduction");
    for (Index q = 0; q < n; ++q) {
        for (Index mu = 0; mu <= n; ++mu) {
            R sum(0);
            for (Index p = 0; p < n; ++p)
                sum += basis.c(mu, p) * x.rotation(p, q);
            near<R>(x.coefficients(mu, q), sum, "coefficients");
        }
        for (Index p = 0; p < n; ++p) {
            if ((p < occupied) != (q < occupied))
                check(x.rotation(p, q) == R(0), "the classes are mixed");
            R sum(0);
            for (Index i = 0; i < n; ++i)
                for (Index j = 0; j < n; ++j)
                    sum += R(x.rotation(i, p) * f(i, j)) * x.rotation(j, q);
            near<R>(x.fock(p, q), sum, "Fock matrix over the new orbitals");
            if ((p < occupied) == (q < occupied))
                near<R>(x.fock(p, q), p == q ? x.energies(p) : R(0), "diagonal blocks");
        }
    }
}

// f = U f' U^T with U = (3 4; 4 -3) / 5 for two occupied and (2 2 1; 1 -2 2; -2 1 2) / 3
// for three virtual orbitals. The latter is not symmetric for any signs of its columns.
template <RealScalar R> void rotation() {
    const std::array<std::array<int, 5>, 5> u{
        {{3, 4, 0, 0, 0}, {4, -3, 0, 0, 0}, {0, 0, 2, 2, 1}, {0, 0, 1, -2, 2}, {0, 0, -2, 1, 2}}};
    const std::array<int, 5> size{5, 5, 3, 3, 3}, energy{-50, -25, 9, 18, 36};
    const std::array<std::array<int, 3>, 2> coupling{{{15, 30, 0}, {0, -15, 45}}};
    const auto fresh = [&](std::size_t p, std::size_t q) -> int { // f'
        if (p == q)
            return energy[p];
        if (p < 2 && q >= 2)
            return coupling[p][q - 2];
        return q < 2 && p >= 2 ? coupling[q][p - 2] : 0;
    };
    Matrix<R> f(5, 5);
    for (std::size_t i = 0; i < 5; ++i)
        for (std::size_t j = 0; j < 5; ++j) {
            int sum = 0;
            for (std::size_t p = 0; p < 5; ++p)
                for (std::size_t q = 0; q < 5; ++q)
                    sum += u[i][p] * fresh(p, q) * u[j][q] * (15 / size[p]) * (15 / size[q]);
            check(sum % 225 == 0, "whole numbers");
            f(static_cast<Index>(i), static_cast<Index>(j)) = R(sum / 225);
        }
    const Oblique<R> basis(f);
    const auto x = basis.step(f, 2);
    consistent<R>(basis, f, x, 2);
    check(x.labels.empty(), "no labels without symmetry");
    const auto sign = [&](std::size_t q) -> R { // of a column of U
        const std::size_t row = q < 2 ? 0 : 2;
        const bool same =
            (x.rotation(static_cast<Index>(row), static_cast<Index>(q)) > R(0)) == (u[row][q] > 0);
        return R(same ? 1 : -1);
    };
    for (std::size_t q = 0; q < 5; ++q) {
        const Index j = static_cast<Index>(q);
        near<R>(x.energies(j), R(energy[q]), "semicanonical energies");
        for (std::size_t p = 0; p < 5; ++p) {
            const Index i = static_cast<Index>(p);
            near<R>(x.rotation(i, j), R(sign(q) * R(u[p][q]) / R(size[q])), "rotation");
            near<R>(x.fock(i, j), R(sign(p) * sign(q) * R(fresh(p, q))), "f' with its coupling");
        }
    }
    near<R>(x.block_norm, math::sqrt(R(2500 + 625 + 81 + 324 + 1296)), "norm of both blocks");
    const auto norm = occupied_virtual_norm<R>(x.fock, 2);
    check(norm.status == measured, "norm of f'_ia");
    near<R>(norm.value, math::sqrt(R(225 + 900 + 225 + 2025)), "norm of f'_ia");
}

void same_labels(const Labels& x, const Labels& y) {
    check(std::ranges::equal(x, y,
                             [](const auto& a, const auto& b) {
                                 return a.species == b.species && a.copy == b.copy &&
                                        a.row == b.row;
                             }),
          "labels of the new orbitals");
}

// Two occupied copies of a species of dimension two, coupled by (-9 -12; -12 -16) in each
// row, energies -25 and 0, with a level of another species between them; their rows couple
// to the same row of the virtual copy by 5 and 10, afterwards 11 and -2 up to sign.
template <RealScalar R> void coupled_copies() {
    const Blocks blocks{{1, 2, 0, false}, {2, 3, 2, false}};
    const Labels labels{{1, 0, 0}, {1, 0, 1}, {0, 0, 0}, {1, 1, 0},
                        {1, 1, 1}, {1, 2, 0}, {1, 2, 1}, {0, 1, 0}};
    Matrix<R> f = diagonal<R>({-9, -9, -5, -16, -16, 40, 40, 30});
    for (Index row = 0; row < 2; ++row) {
        both<R>(f, row, 3 + row, R(-12));
        both<R>(f, row, 5 + row, R(5));
        both<R>(f, 3 + row, 5 + row, R(10));
    }
    both<R>(f, 2, 7, R(6));
    const Oblique<R> basis(f);
    const auto x = basis.step(f, 5, blocks, labels);
    consistent<R>(basis, f, x, 5);
    const std::array<int, 8> energy{-25, -25, -5, 0, 0, 30, 40, 40};
    for (std::size_t p = 0; p < 8; ++p)
        near<R>(x.energies(static_cast<Index>(p)), R(energy[p]), "energies of the copies");
    // Species, copy, row. Copies are numbered along the new orbitals: the last two change places.
    same_labels(
        x.labels,
        {{1, 0, 0}, {1, 0, 1}, {0, 0, 0}, {1, 1, 0}, {1, 1, 1}, {0, 1, 0}, {1, 2, 0}, {1, 2, 1}});
    near<R>(math::abs(x.fock(0, 6)), R(11), "coupling of the first copy");
    near<R>(math::abs(x.fock(3, 6)), R(2), "coupling of the second copy");
    near<R>(math::abs(x.fock(2, 5)), R(6), "coupling of the other species");
    near<R>(x.fock(0, 6), x.fock(1, 7), "partners of the first copy");
    near<R>(x.fock(3, 6), x.fock(4, 7), "partners of the second copy");
    // Labels that do not fit are refused by the step itself, under the name of the caller.
    throws(ErrorKind::internal_error, "test step", [&] { basis.step(f, 4, blocks, labels); });
    throws(ErrorKind::internal_error, "test step", [&] { basis.step(f, 5, blocks); });
}

// A conjugate pair. The coupling of copy a to copy b is (x -y; y x), the complex number
// z = x + iy; elements between different rows are allowed and stay in f_ia.
template <RealScalar R> void conjugate_pair() {
    const auto couple = [](Matrix<R>& f, Index a, Index b, int x, int y) {
        both<R>(f, a, b, R(x));
        both<R>(f, a + 1, b + 1, R(x));
        both<R>(f, a, b + 1, R(-y));
        both<R>(f, a + 1, b, R(y));
    };
    {
        const Blocks blocks{{2, 2, 0, true}};
        const Labels labels{{0, 0, 0}, {0, 0, 1}, {0, 1, 0}, {0, 1, 1}};
        Matrix<R> f = diagonal<R>({-3, -3, 5, 5});
        couple(f, 0, 2, 0, 4); // between different rows only
        const Oblique<R> basis(f);
        const auto x = basis.step(f, 2, blocks, labels);
        consistent<R>(basis, f, x, 2);
        same_labels(x.labels, labels);
        // One copy in each class: the step may turn a pair in itself, by the same phase in
        // both rows, and leaves |z| = 4.
        near<R>(math::sqrt(R(x.fock(0, 2) * x.fock(0, 2) + x.fock(0, 3) * x.fock(0, 3))), R(4),
                "magnitude of the coupling");
        near<R>(math::abs(x.fock(0, 3)), R(4), "coupling between different rows");
        near<R>(math::abs(x.fock(1, 2)), R(4), "coupling between different rows");
        near<R>(occupied_virtual_norm<R>(x.fock, 2).value, math::sqrt(R(32)), "norm of f_ia");
    }
    // Two occupied copies with (-9 12i; -12i -16): energies -25 and 0, vectors (3, 4i) / 5
    // and (4i, 3) / 5. The couplings 5 + 15i and 10i to the virtual copy become 11 + 9i and
    // 12 + 2i, each up to a phase.
    const Blocks blocks{{2, 3, 0, true}};
    const Labels labels{{0, 0, 0}, {0, 0, 1}, {0, 1, 0}, {0, 1, 1}, {0, 2, 0}, {0, 2, 1}};
    Matrix<R> f = diagonal<R>({-9, -9, -16, -16, 30, 30});
    couple(f, 0, 2, 0, 12);
    couple(f, 0, 4, 5, 15);
    couple(f, 2, 4, 0, 10);
    const Oblique<R> basis(f);
    const auto x = basis.step(f, 4, blocks, labels);
    consistent<R>(basis, f, x, 4);
    same_labels(x.labels, labels);
    R between(0);
    for (Index copy = 0; copy < 2; ++copy) {
        const Index i = 2 * copy;
        const R &same = x.fock(i, 4), &other = x.fock(i, 5);
        near<R>(x.energies(i), R(copy == 0 ? -25 : 0), "energies of the pair");
        near<R>(x.energies(i + 1), x.energies(i), "energies of the pair");
        near<R>(math::sqrt(R(same * same + other * other)), math::sqrt(R(copy == 0 ? 202 : 148)),
                "coupling of a copy");
        near<R>(x.fock(i + 1, 5), same, "form of a pair");
        near<R>(x.fock(i + 1, 4), R(-other), "form of a pair");
        between = math::max(between, R(math::abs(other)));
    }
    check(between > R(1), "no coupling between different rows is left: the test is empty");
}

// Each measurement alone. The step sees a diagonal f; F and S are given separately.
template <RealScalar R> void measurements() {
    const Index n = 4;
    const Matrix<R> f = diagonal<R>({-4, -3, 2, 5}), unit = diagonal<R>({1, 1, 1, 1});
    const auto step = [&](const Matrix<R>& fock, const Matrix<R>& s) {
        return semicanonical_spin<R>(unit, fock, f, s, {}, {}, 2, "test step");
    };
    // Off-diagonal elements 4 and 8 in the two classes; the coupling of the classes, 100,
    // is no defect.
    for (const bool swapped : {false, true}) {
        Matrix<R> fock = f.clone();
        both<R>(fock, 0, 1, R(swapped ? 8 : 4));
        both<R>(fock, 2, 3, R(swapped ? 4 : 8));
        both<R>(fock, 1, 2, R(100));
        const auto x = step(fock, unit);
        exactly<R>(x.metric, R(0), "exact orbitals");
        check(x.reduction.status == measured, "reduction");
        near<R>(x.reduction.value, math::sqrt(R(128)), "the larger defect of the two classes");
        near<R>(x.block_norm, math::sqrt(R(16 + 9 + 4 + 25 + 2 * 16 + 2 * 64)), "norm of blocks");
        near<R>(math::abs(x.fock(1, 2)), R(100), "f_ia as computed");
    }
    // Energies that are not the diagonal elements: 3 and 4 off.
    {
        Matrix<R> fock = f.clone();
        fock(0, 0) += R(3);
        fock(1, 1) -= R(4);
        near<R>(step(fock, unit).reduction.value, R(5), "diagonal elements against energies");
    }
    // S - 1 = (u 2u; 2u 0) has the norm 3u, across the classes too.
    for (const Index q : {1, 2}) {
        Matrix<R> s = unit.clone();
        const R u = R(1) / R(8);
        s(0, 0) += u;
        both<R>(s, 0, q, R(R(2) * u));
        const auto x = step(f, s);
        exactly<R>(x.metric, R(R(3) * u), "metric over all orbitals");
        exactly<R>(x.reduction, R(0), "the reduction does not see the metric");
    }
    // The status of one measurement leaves the other alone.
    const R top = scalar_traits<R>::largest();
    Matrix<R> s = unit.clone(), fock = f.clone();
    both<R>(s, 0, 1, infinity<R>());
    check(step(f, s).metric.status == nonfinite_entry && step(f, s).reduction.status == measured,
          "nonfinite metric");
    both<R>(s, 0, 1, top);
    check(step(f, s).metric.status == nonfinite_result, "norm of the metric");
    for (const Index p : {0, 2}) {
        fock = f.clone();
        fock(p, p + 1) = nan<R>();
        const auto x = step(fock, unit);
        check(x.metric.status == measured && x.reduction.status == nonfinite_entry,
              "nonfinite f' in a class");
        fock = f.clone();
        both<R>(fock, p, p + 1, top);
        overflows<R>(step(fock, unit).reduction, "norm of the reduction");
    }
    // The scale has no status of its own. Levels of 3/4 of the largest number are reduced
    // exactly, while the norm of both blocks, or already that of one, is not finite.
    const Blocks species{{1, 1, 0, false}, {1, 1, 1, false}};
    const Labels each{{0, 0, 0}, {1, 0, 0}};
    const Matrix<R> one = diagonal<R>({1, 1});
    const auto levels = [&](const R& operator_level, const R& given, Index occupied) {
        Matrix<R> a(2, 2), m(2, 2);
        a(0, 0) = a(1, 1) = operator_level;
        m(0, 0) = m(1, 1) = given;
        return semicanonical_spin<R>(one, a, m, one, species, each, occupied, "test step");
    };
    for (const Index occupied : {0, 1, 2}) {
        const SemicanonicalSpin<R> x = levels(R(top / R(4) * R(3)), R(top / R(4) * R(3)), occupied);
        exactly<R>(x.reduction, R(0), "exact reduction of large levels");
        check(!math::is_finite(x.block_norm), "scale of large levels");
    }
    // The reverse: levels 5/8 and energies -1/4 of the largest number differ by 7/8.
    {
        const SemicanonicalSpin<R> x = levels(R(top / R(8) * R(5)), R(-top / R(4)), 2);
        overflows<R>(x.reduction, "norm of the reduction");
        near<R>(R(x.block_norm / top), R(R(5) / R(8) * math::sqrt(R(2))),
                "scale beside a reduction that is not finite");
    }
    // An operator that is not finite fails in the step, under the name of the caller.
    Matrix<R> bad = f.clone();
    bad(1, 1) = nan<R>();
    throws(ErrorKind::numerical_failure, "test step",
           [&] { semicanonical_spin<R>(unit, f, bad, unit, {}, {}, 2, "test step"); });
    const Matrix<R> small(3, 3), wide(4, 5);
    const auto refused = [&](const Matrix<R>& a, const Matrix<R>& m, const Matrix<R>& o) {
        const auto x = semicanonical_spin<R>(unit, a, m, o, {}, {}, 2, "test step");
        check(x.metric.status == inconsistent && x.reduction.status == inconsistent &&
                  x.energies.size() == 0,
              "shapes");
    };
    for (const auto* m : {&small, &wide}) {
        refused(*m, f, unit);
        refused(f, *m, unit);
        refused(f, f, *m);
    }
    throws(ErrorKind::internal_error, "test step",
           [&] { semicanonical_spin<R>(unit, f, f, unit, {}, {}, n + 1, "test step"); });
}

template <RealScalar R> void empty_classes() {
    // (-9 -12; -12 -16): energies -25 and 0, whichever class has the orbitals.
    Matrix<R> f = diagonal<R>({-9, -16});
    both<R>(f, 0, 1, R(-12));
    const Oblique<R> basis(f);
    for (const Index occupied : {0, 2}) {
        const auto x = basis.step(f, occupied);
        consistent<R>(basis, f, x, occupied);
        near<R>(x.energies(0), R(-25), "one class");
        near<R>(x.energies(1), R(0), "one class");
        near<R>(x.block_norm, R(25), "norm of one class");
        exactly<R>(occupied_virtual_norm<R>(x.fock, occupied), R(0), "no coupling");
    }
    // One orbital, occupied or virtual.
    const Matrix<R> level = diagonal<R>({7});
    const Oblique<R> single(level);
    for (const Index occupied : {0, 1}) {
        const auto x = single.step(level, occupied, {{1, 1, 0, false}}, {{0, 0, 0}});
        consistent<R>(single, level, x, occupied);
        near<R>(math::abs(x.rotation(0, 0)), R(1), "one orbital");
        near<R>(x.energies(0), R(7), "one orbital");
        near<R>(x.fock(0, 0), R(7), "one orbital");
        near<R>(x.block_norm, R(7), "one orbital");
        same_labels(x.labels, {{0, 0, 0}});
    }
    const Matrix<R> none(2, 0), square(2, 2), zero(0, 0);
    const auto x = semicanonical_spin<R>(none, square, zero, square, {}, {}, 0, "test step");
    exactly<R>(x.metric, R(0), "no orbitals");
    exactly<R>(x.reduction, R(0), "no orbitals");
    check(x.energies.size() == 0 && x.coefficients.rows() == 2 && x.coefficients.columns() == 0 &&
              x.fock.rows() == 0,
          "no orbitals");
}

template <RealScalar R> void run() {
    transformation<R>();
    stationarity<R>();
    coupling_norm<R>();
    rotation<R>();
    coupled_copies<R>();
    conjugate_pair<R>();
    measurements<R>();
    empty_classes<R>();
}
} // namespace

int main(int argc, char**) {
    try {
        establish_numerical_context({.mpfr_precision_bits = argc > 1 ? 512 : 256});
        if (argc == 1) {
            run<Binary32>();
            run<Binary64>();
#if defined(MAHOQC_ENABLE_BINARY128)
            run<Binary128>();
#endif
        }
#if defined(MAHOQC_ENABLE_MPFR)
        run<MultiPrecision>();
#endif
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
