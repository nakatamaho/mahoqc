#!/usr/bin/env python3
"""Reference values for the tests of the basis module.

The values are written to modules/basis/tests/reference_values.hpp. They come
from routes that are independent of the code under test, as planned in
docs/verification/basis.md, "Implementation correctness":

  - the Cartesian order: all power triples of degree l sorted by decreasing
    a_x, then decreasing a_y, which is owner decision 2 as stated, not
    GBS-EQ-003;
  - the matrices U^(l) of GBS-EQ-015: the polynomial of GBS-EQ-009 with
    GBS-EQ-010 expanded by SymPy (exact rationals and square roots), its
    monomial coefficients divided by C_a of GBS-EQ-006 (SymPy), and the exact
    value evaluated with mpmath at 120 digits. This is a different route from
    the integer accumulation of docs/design/basis.md;
  - N_l(xi) of GBS-EQ-005, C_a of GBS-EQ-006, N^c of GBS-EQ-007, and the
    primitive factors N^c D_g N_l(xi_g) of GBS-EQ-019: the closed forms
    evaluated with mpmath at 120 digits;
  - the condition number of the sum of GBS-EQ-007,
    kappa = sum |D_g D_g'| rho^(l+3/2) / sum D_g D_g' rho^(l+3/2), which the
    tolerance of N^c uses (docs/design/basis.md, "Precision").

Every exponent and coefficient below is a dyadic rational with at most 24
significant bits, written as its exact decimal text, so that every supported
type stores it exactly and the reference is the value at the stored input.
They were chosen for the tests; none is taken from a published basis set.
Every value is written with 100 significant digits, enough for mpfr at 256
bits (about 77 digits). No value is taken from another program.

Requires SymPy and mpmath. To regenerate the header of the tests:

    python3 tools/reference/basis-test-values.py --header > modules/basis/tests/reference_values.hpp
"""

from __future__ import annotations

import sys
from fractions import Fraction
from math import comb, factorial

import mpmath
import sympy

DIGITS = 100
WORKING_DIGITS = 120
MAX_L = 6

mpmath.mp.dps = WORKING_DIGITS

X, Y, Z = sympy.symbols("x y z")


def odd_double_factorial(k: int) -> int:
    """(2k - 1)!! for k >= 0 (GBS-EQ-004)."""
    result = 1
    for i in range(1, k + 1):
        result *= 2 * i - 1
    return result


def decimal(value: mpmath.mpf) -> str:
    """value with DIGITS significant digits in scientific notation."""
    if value == 0:
        return "0"
    return mpmath.nstr(value, DIGITS, min_fixed=1, max_fixed=0, strip_zeros=False)


def cartesian_order(l: int) -> list[tuple[int, int, int]]:
    """Owner decision 2: decreasing a_x, then decreasing a_y."""
    triples = [(ax, ay, l - ax - ay) for ax in range(l + 1) for ay in range(l + 1 - ax)]
    return sorted(triples, key=lambda a: (-a[0], -a[1]))


def solid_harmonic(l: int, m: int) -> sympy.Expr:
    """S_lm of GBS-EQ-009 with GBS-EQ-010, as a SymPy polynomial expression."""
    am = abs(m)
    normalization = sympy.sqrt(sympy.Rational(2 * factorial(l + am) * factorial(l - am), 2 if m == 0 else 1)) / (
        2**am * factorial(l)
    )
    ks = range(0, am + 1, 2) if m >= 0 else range(1, am + 1, 2)
    total = sympy.Integer(0)
    for t in range((l - am) // 2 + 1):
        for u in range(t + 1):
            for k in ks:
                coefficient = (
                    sympy.Rational(-1, 4) ** t
                    * comb(l, t)
                    * comb(l - t, am + t)
                    * comb(t, u)
                    * comb(am, k)
                    * (-1) ** (k // 2)
                )
                total += coefficient * X ** (2 * t - 2 * u + am - k) * Y ** (2 * u + k) * Z ** (l - 2 * t - am)
    return sympy.expand(normalization * total)


def transformation(l: int) -> list[tuple[str, bool]]:
    """U^(l), column-major, as (100-digit text, exact zero)."""
    rows = cartesian_order(l)
    entries = []
    for m in range(l, -l - 1, -1):
        polynomial = sympy.Poly(solid_harmonic(l, m), X, Y, Z)
        for a in rows:
            coefficient = polynomial.coeff_monomial(X ** a[0] * Y ** a[1] * Z ** a[2])
            c_a = sympy.sqrt(
                sympy.Rational(
                    odd_double_factorial(l),
                    odd_double_factorial(a[0]) * odd_double_factorial(a[1]) * odd_double_factorial(a[2]),
                )
            )
            exact = coefficient / c_a
            if exact == 0:
                entries.append(("0", True))
            else:
                entries.append((decimal(mpmath.mpf(sympy.N(exact, WORKING_DIGITS))), False))
    return entries


def primitive_normalization(l: int, xi: mpmath.mpf) -> mpmath.mpf:
    """N_l(xi) of GBS-EQ-005."""
    return (2 * xi / mpmath.pi) ** mpmath.mpf("0.75") * (4 * xi) ** (mpmath.mpf(l) / 2) / mpmath.sqrt(
        odd_double_factorial(l)
    )


def component_normalization(a: tuple[int, int, int]) -> mpmath.mpf:
    """C_a of GBS-EQ-006."""
    l = sum(a)
    return mpmath.sqrt(
        mpmath.mpf(odd_double_factorial(l))
        / (odd_double_factorial(a[0]) * odd_double_factorial(a[1]) * odd_double_factorial(a[2]))
    )


# Exponents for N_l, from about 1e-3 to 1e7; dyadic, at most 24 significant bits.
EXPONENTS = ["0.0009765625", "0.0078125", "0.15625", "1", "1.5", "3.75", "50.25", "1024.5", "65536.25", "10000000"]

# Contracted shells for N^c: (l, exponents, coefficients). Coefficients of
# both signs, equal exponents, and widely different exponents occur.
CONTRACTIONS = [
    (0, ["3.375", "0.625", "0.171875"], ["0.15625", "0.53125", "0.4375"]),
    (0, ["10000000", "0.0009765625"], ["0.75", "0.25"]),
    (1, ["5", "1.25", "0.3125"], ["-0.09375", "0.4375", "0.75"]),
    (2, ["2.5", "0.5"], ["0.5", "0.625"]),
    (2, ["1.5", "1.5"], ["0.25", "0.5"]),
    (3, ["4", "0.75", "0.1875"], ["0.25", "-0.5", "1.125"]),
    (4, ["1.25"], ["1"]),
    (4, ["8", "2", "0.5"], ["-0.125", "0.75", "0.375"]),
    (5, ["3", "0.6875"], ["0.375", "0.6875"]),
    (6, ["0.8125", "2.5"], ["0.625", "0.5"]),
    (6, ["12.5", "1.5", "0.25"], ["0.25", "-0.75", "1.5"]),
]


def contraction_values(l: int, exponents: list[str], coefficients: list[str]) -> tuple[str, str, list[str]]:
    """N^c, the condition number of its sum, and the primitive factors."""
    xs = [mpmath.mpf(text) for text in exponents]
    ds = [mpmath.mpf(text) for text in coefficients]
    total = mpmath.mpf(0)
    absolute = mpmath.mpf(0)
    for g in range(len(xs)):
        for h in range(len(xs)):
            rho = 2 * mpmath.sqrt(xs[g] * xs[h]) / (xs[g] + xs[h])
            term = ds[g] * ds[h] * rho ** (l + mpmath.mpf(3) / 2)
            total += term
            absolute += abs(term)
    normalization = 1 / mpmath.sqrt(total)
    factors = [decimal(normalization * ds[g] * primitive_normalization(l, xs[g])) for g in range(len(xs))]
    return decimal(normalization), mpmath.nstr(absolute / total, 20), factors


def check_exact_inputs() -> None:
    """Every input is a dyadic rational of at most 24 significant bits."""
    texts = set(EXPONENTS)
    for _, exponents, coefficients in CONTRACTIONS:
        texts.update(exponents)
        texts.update(coefficients)
    for text in texts:
        value = abs(Fraction(text))
        if value == 0:
            continue
        numerator, denominator = value.numerator, value.denominator
        if denominator & (denominator - 1):
            raise SystemExit(f"{text} is not dyadic")
        while numerator % 2 == 0:
            numerator //= 2
        if numerator.bit_length() > 24:
            raise SystemExit(f"{text} has more than 24 significant bits")


def header() -> str:
    check_exact_inputs()
    out: list[str] = []
    out.append(
        """#ifndef MAHOQC_BASIS_TESTS_REFERENCE_VALUES_HPP
#define MAHOQC_BASIS_TESTS_REFERENCE_VALUES_HPP

// Generated by tools/reference/basis-test-values.py --header; do not edit.
//
// Reference values from routes independent of the code under test: the
// Cartesian order by sorting (owner decision 2), the matrices U^(l) from SymPy
// expansion of GBS-EQ-009, and the normalization constants from their closed
// forms in mpmath at 120 digits, written with 100 significant digits. Every
// exponent and coefficient is an exact dyadic decimal chosen for the tests.

#include <array>
#include <span>
#include <string_view>

namespace mahoqc::test::reference {

"""
    )
    # Cartesian orders.
    for l in range(MAX_L + 1):
        triples = cartesian_order(l)
        body = ", ".join(f"{{{a[0]}, {a[1]}, {a[2]}}}" for a in triples)
        out.append(f"inline constexpr std::array<std::array<int, 3>, {len(triples)}> cartesian_order_{l}{{{{{body}}}}};\n")
    out.append("\ninline constexpr std::array<std::span<const std::array<int, 3>>, 7> cartesian_orders{\n")
    out.append("".join(f"    std::span<const std::array<int, 3>>(cartesian_order_{l}),\n" for l in range(MAX_L + 1)))
    out.append("};\n\n")
    # Transformation matrices.
    out.append("// U^(l) of GBS-EQ-015, column-major; \"0\" marks an exact zero.\n")
    for l in range(MAX_L + 1):
        entries = transformation(l)
        body = "".join(f'    "{text}",\n' for text, _ in entries)
        out.append(f"inline constexpr std::array<std::string_view, {len(entries)}> transformation_{l}{{\n{body}}};\n")
    out.append("\ninline constexpr std::array<std::span<const std::string_view>, 7> transformations{\n")
    out.append("".join(f"    std::span<const std::string_view>(transformation_{l}),\n" for l in range(MAX_L + 1)))
    out.append("};\n\n")
    # Primitive normalization.
    out.append("// N_l(xi) of GBS-EQ-005: the exponents, and for each the values for l = 0..6.\n")
    out.append(f"inline constexpr std::array<std::string_view, {len(EXPONENTS)}> exponents{{\n")
    out.append("".join(f'    "{text}",\n' for text in EXPONENTS))
    out.append("};\n")
    out.append(
        f"inline constexpr std::array<std::array<std::string_view, 7>, {len(EXPONENTS)}> primitive_normalizations{{{{\n"
    )
    for text in EXPONENTS:
        xi = mpmath.mpf(text)
        values = ", ".join(f'"{decimal(primitive_normalization(l, xi))}"' for l in range(MAX_L + 1))
        out.append(f"    {{{values}}},\n")
    out.append("}};\n\n")
    # Component normalization.
    out.append("// C_a of GBS-EQ-006 for l = 0..6, in the Cartesian order of each l.\n")
    for l in range(MAX_L + 1):
        triples = cartesian_order(l)
        body = "".join(f'    "{decimal(component_normalization(a))}",\n' for a in triples)
        out.append(
            f"inline constexpr std::array<std::string_view, {len(triples)}> component_normalization_{l}{{\n{body}}};\n"
        )
    out.append("\ninline constexpr std::array<std::span<const std::string_view>, 7> component_normalizations{\n")
    out.append(
        "".join(f"    std::span<const std::string_view>(component_normalization_{l}),\n" for l in range(MAX_L + 1))
    )
    out.append("};\n\n")
    # Contractions.
    out.append(
        """// Contracted shells: N^c of GBS-EQ-007, the condition number of its sum,
// and the primitive factors N^c D_g N_l(xi_g).
struct Contraction {
    int angular_momentum;
    std::span<const std::string_view> exponents;
    std::span<const std::string_view> coefficients;
    std::string_view contraction_normalization;
    std::string_view condition_number;
    std::span<const std::string_view> primitive_factors;
};

"""
    )
    for index, (l, exponents, coefficients) in enumerate(CONTRACTIONS):
        normalization, condition, factors = contraction_values(l, exponents, coefficients)
        n = len(exponents)
        out.append(
            f"inline constexpr std::array<std::string_view, {n}> contraction_{index}_exponents{{"
            + ", ".join(f'"{t}"' for t in exponents)
            + "};\n"
        )
        out.append(
            f"inline constexpr std::array<std::string_view, {n}> contraction_{index}_coefficients{{"
            + ", ".join(f'"{t}"' for t in coefficients)
            + "};\n"
        )
        out.append(
            f"inline constexpr std::array<std::string_view, {n}> contraction_{index}_factors{{\n"
            + "".join(f'    "{t}",\n' for t in factors)
            + "};\n"
        )
        out.append(
            f'inline constexpr std::string_view contraction_{index}_normalization =\n    "{normalization}";\n'
        )
        out.append(f'inline constexpr std::string_view contraction_{index}_condition = "{condition}";\n\n')
    out.append(f"inline constexpr std::array<Contraction, {len(CONTRACTIONS)}> contractions{{{{\n")
    for index, (l, _, _) in enumerate(CONTRACTIONS):
        out.append(
            f"    {{{l}, contraction_{index}_exponents, contraction_{index}_coefficients, "
            f"contraction_{index}_normalization, contraction_{index}_condition, contraction_{index}_factors}},\n"
        )
    out.append("}};\n\n")
    out.append("} // namespace mahoqc::test::reference\n\n#endif\n")
    return "".join(out)


def main() -> None:
    if sys.argv[1:] != ["--header"]:
        print("usage: basis-test-values.py --header", file=sys.stderr)
        sys.exit(2)
    sys.stdout.write(header())


if __name__ == "__main__":
    main()
