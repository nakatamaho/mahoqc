# Scalar types

Status: Accepted by the owner on 2026-12-08 with milestones M0 and M1. The `core`
module implements it, and it is normative.

This document specifies how MahoQC code is written so that the same source
evaluates a formulation in binary32, binary64, binary128, or multiple precision.
It refines the "Scalar types" section of [`architecture.md`](architecture.md) and
the corresponding rule in [`AGENTS.md`](../../AGENTS.md).

## Terms

| Term | Meaning |
| --- | --- |
| Real type | A floating-point type that represents real numbers. Template parameter name: `Real`. |
| Scalar type | A real type or the complex type built on a real type. Template parameter name: `Scalar`. |
| Precision `p` | The number of significand bits of a real type. |
| Epsilon | `2^(1-p)`, the distance from 1 to the next larger representable number. |
| Working precision | The precision of the real type a computation is instantiated with. |

## Supported real types

| Name in output | C++ type | Precision `p` | Linear algebra | Status |
| --- | --- | --- | --- | --- |
| `binary64` | `double` | 53 | BLAS/LAPACK | Required. The production type. |
| `binary32` | `float` | 24 | BLAS/LAPACK | Required. |
| `binary128` | `_Float128` | 113 | MPLAPACK | Supported with GCC only, as a compiler extension under C++20. |
| `mpfr` | MPFR-based real type of the gmpfrxx_mkII library | Set at run time, 256 or more | MPLAPACK | Required. The multiple-precision type that CI builds. |
| `dd`, `qd` | Double-double and quad-double types | About 106 and 212 | MPLAPACK | Deferred. Not supported until a later decision. |

The precision of the `mpfr` type is chosen at run time. The default is 256 bits
and a request below 256 bits is an error. The [input schema](input-output-schema.md#numerics)
limits executable requests to 65536 bits; this is not a limit of the scalar
type. CI builds and tests the type at 256 bits.
Where the precision lives, and the rules that keep one process at one precision,
are specified in [`runtime-model.md`](runtime-model.md#numerical-context).

The language standard stays C++20. The binary128 type is therefore a compiler
extension, not the C++23 name `std::float128_t`. MahoQC uses `_Float128` because
MPLAPACK, as configured for MahoQC, uses it. Its spelling appears only in the
traits and in `mahoqc::math`; no other code names it. With GCC, `_Float128` and
`__float128` are distinct types; with Clang they are the same type, so a
Clang-built program cannot link the binary128 routines of a GCC-built MPLAPACK,
and MPLAPACK does not support binary128 with Clang. The binary128 type is
therefore available only when MahoQC is built with GCC.

`binary64` and `binary32` are always built. `binary128` and `mpfr` are enabled
by build options, because they need MPLAPACK. A milestone meets its exit
criteria in the configuration with all four types enabled, built with GCC.

Two types are deliberately not supported.

- `long double`. Its format differs between platforms, so results would not be
  comparable between machines.
- Types without elementary functions of documented accuracy. MahoQC needs `exp`,
  `erf`, and related functions at the working precision, and an error bound for
  each must be known.

The elementary functions come from these sources.

| Type | Source | Accuracy |
| --- | --- | --- |
| `binary32`, `binary64` | The C library, through the C++ standard library | Not correctly rounded. The error is at most a few units in the last place; the bound is the one the C library documents, and it can change between releases. |
| `binary128` | The `f128` functions of the C library | As above. |
| `mpfr` | MPFR | Correctly rounded. |

An algorithm whose error analysis depends on the accuracy of an elementary
function states the bound it assumes. The C library in use is recorded in the
output.

The complex scalar type for a real type is the complex type that MPLAPACK uses
with that real type: `std::complex<float>`, `std::complex<double>`,
`std::complex<_Float128>`, and the MPC-based `mpc_class` of gmpfrxx_mkII. It is
selected through the traits and is never written as `std::complex<Real>` in
templated code, because for `mpfr` it is not a `std::complex`. The C++ standard
library does not provide mathematical functions for `std::complex<_Float128>`;
functions of complex values, such as the absolute value, are therefore provided
by `mahoqc::math` for every complex type. They are added with the first module
that computes with complex values; until then `core` provides the complex types
and their traits only.

The `mpfr` real type is `mpfrxx::mpfr_class`. An array of such values has the
layout MPLAPACK expects, so `linalg` passes the data pointer directly.

gmpfrxx_mkII must be compiled in its external-provider mode in every MahoQC
translation unit, because MPLAPACK requires that mode and the two modes cannot
be mixed in one program. The build sets the corresponding definition for every
target when `mpfr` is enabled. The MPLAPACK library owns the provider, so every
MahoQC target that uses `mpfr` links MPLAPACK.

## Requirements on a real type

A real type satisfies the C++20 concept `mahoqc::RealScalar`. Templates are
constrained with it, so a type that lacks an operation fails at the point of use
with a readable message.

A real type provides:

- value semantics: default construction, copy, move, assignment;
- construction from built-in integers, exact for every integer `n` with
  `|n| <= 2^p`;
- correctly rounded construction from a decimal string;
- the operators `+ - * /` and their compound forms, and all six comparisons,
  between two values of the type and between a value and a built-in integer;
- the mathematical functions listed below, at the working precision.

The result of an operator need not have the type `Real`; it must convert to
`Real`. gmpfrxx_mkII returns expression objects that refer to their operands.

| Group | Functions |
| --- | --- |
| Basic | `abs`, `sqrt`, `fma`, `floor`, `ceil`, `min`, `max` |
| Exponential | `exp`, `expm1`, `log`, `log1p`, `asinh`, `integer_power` |
| Trigonometric | `sin`, `cos`, `atan2` |
| Special | `erf`, `erfc` |

`asinh(x)` is the inverse hyperbolic sine of a real argument (owner decision of
2026-12-24). It is defined on the whole real line and odd. It keeps the sign of a
zero and of an infinity, and a NaN gives a NaN. Its result is finite for every
finite argument. It is taken from the sources
listed above, with their accuracy and no additional guarantee: correctly rounded
for `mpfr`, and to the accuracy of the C library for the other types. A formula
through `log` and `sqrt` would lose digits near zero and overflow for large
arguments. The tests use arguments of both kinds.

`expm1(x)` is $e^x-1$ and `log1p(x)` is $\ln(1+x)$, each for a real argument and
evaluated as one function (owner decision of 2026-12-24). They come from the same
sources with the same accuracy and no additional guarantee. `expm1` is defined on
the whole real line. For large negative arguments it approaches $-1$, which is
also its value at minus infinity. Above the logarithm of the largest number it
overflows to infinity. `log1p` is defined for $x\ge-1$. It is minus infinity at
$-1$, a NaN below $-1$, and infinity at infinity. Both keep the sign of a zero,
and a NaN gives a NaN. The plain differences `exp(x) - 1` and `log(1 + x)` lose
digits near zero: for $|x|$ below the roundoff nothing is left. The tests compare
relative to the value, so such a loss fails.

`integer_power(x, n)` is defined for every type by the same sequence of
multiplications, left-to-right binary exponentiation, followed by one division
when `n` is negative. It is not the `pow` function of the underlying library, so
its rounding is the same function of the type's arithmetic everywhere. For
negative `n` the positive power is formed first: when it overflows, the result
is zero even if the true value is representable. The exponent has the type
`Index`; another integer type does not compile.

A formulation that needs a function outside this list adds it here first.

Properties of the type are read through `mahoqc::scalar_traits<Real>`, never
through `std::numeric_limits`. The traits give the precision, the epsilon, the
largest and smallest positive normal values, the name used in output, and the
associated complex type. For `mpfr`, which has no subnormal numbers, the largest
and smallest values follow from the exponent range of the numerical context.

Epsilon in MahoQC is `2^(1-p)`. LAPACK and MPLAPACK report `2^(-p)`, half of it,
as their relative machine precision. An error bound taken from the LAPACK
literature is converted before it is used in a threshold. Precision and epsilon are functions, not compile-time
constants, because the precision of a multiple-precision type is set at run
time.

<a id="stored-size"></a>
### Size of a stored number

Added on 2026-12-24 (owner decision); reviewed and judged on 2026-12-24. The memory charges for arrays of real
numbers in `posthf`, `rdm` and CI take the bytes of one number from `mahoqc::stored_bytes<Real>()`
([`stored_bytes.hpp`](../../modules/core/include/mahoqc/core/stored_bytes.hpp)):

- binary32, binary64, binary128: the object, 4, 8 and 16 bytes;
- `mpfr`: the object, the whole limbs that hold `p` bits, and one word more, in which MPFR keeps the number
  of limbs. In the builds measured here (object of 32 bytes, limbs and word of 8 bytes) this is 72 bytes at
  256 bits, 80 at 300 and 168 at 1024.

The [dense integrals of CI](../../modules/ci/src/integrals.cpp) also check, with the size of the object alone,
that their array of objects can be represented. That check is not a charge; the program charges the same array
with the size above.

The word was observed with MPFR 4.2.2. The interface of MPFR does not promise it, and `mpfr_custom_get_size`
does not count it; the test [`core-stored_bytes`](../../modules/core/tests/test_stored_bytes.cpp) measures the
allocations and fails with a library that differs. The test does not guard a run: if a program is linked with an
MPFR of another layout, the charge can be too large or too small, which affects the reported peaks, the batch widths
and which runs are accepted. Repeat the test when a library is changed. The size is a function because the precision
of `mpfr` is set at run time; for that type only, a call before the numerical context is established is an
`internal_error`. The padding of the allocator is not counted. The planners multiply the size by their counts with their own range checks and messages.

## Rules for templated code

1. **No fixed floating-point type.** `double`, `float`, and `long double` do not
   appear in quantum-chemistry code. They appear only as template arguments
   where a library or executable instantiates a template.
2. **No floating-point literals.** A literal such as `0.5` or `1e-10` does not
   appear in templated code, even when it is exactly representable. There is no
   exception, so the rule can be checked mechanically. Write
   `Real(1) / Real(2)`, or use a named constant.
3. **Integers are exact.** Small integer factors are written as integer literals
   or `Real(n)`. This form is used only for constants of magnitude at most
   `2^24`, which every supported type represents exactly. Any other integer is
   converted with `math::from_integer<Real>(n)`, which reports an error when the
   conversion is not exact. Integer-valued quantities such as factorials and
   binomial coefficients are computed in integer arithmetic while they fit, and
   are converted once, with that function. A comparison between a real value
   and an integer variable is written with an explicitly converted integer.
4. **Mathematical functions through `mahoqc::math`.** Call `math::sqrt(x)`, not
   `std::sqrt(x)`. A qualified `std::` call can convert its argument to
   `double` without a diagnostic for some types.
5. **Mathematical constants at the working precision.** Constants such as pi are
   obtained as `math::pi<Real>()`. They are computed at the working precision
   and cached per precision. `M_PI` and similar macros are not used.
6. **No implicit change of precision.** Conversion between real types is written
   explicitly with `math::convert<To>(value)` and occurs only at module
   boundaries and at input and output. A narrowing conversion is never implicit.
   In particular no `double` or `float` value is converted to `Real` implicitly;
   gmpfrxx_mkII would accept such a conversion silently. `math::convert` rounds
   to nearest. A finite value beyond the range of the target is an error. A
   value too small for the target becomes a subnormal number or zero without an
   error, unlike a decimal input datum that rounds to zero: a computed quantity
   that vanishes at the target precision is a legitimate result. An infinity or
   a NaN is passed on and is detected at the module boundary.
7. **Real and complex are distinguished.** A function whose formulation is
   restricted to real quantities takes `Real`. A function that is valid for
   complex quantities takes `Scalar` and obtains the real type from the traits.
   Symmetric and Hermitian are not interchangeable.

8. **No `auto` for arithmetic results.** The result of an arithmetic expression
   is stored in a variable declared with its type, `Real t = a * b + c;`. With
   `auto`, an expression object of gmpfrxx_mkII would be stored instead of a
   value, and it would refer to operands that may change or be destroyed.

Rules 1, 2, 4, and 8 are mechanical and are enforced by
`tools/check-scalar-rules.py`, which is registered with CTest. The files that
name the real types and implement `mahoqc::math` for them are exempt; they are
listed in the tool, and a file cannot exempt itself. The checks are textual and
err on the side of reporting:

- rule 1 also covers the aliases `Binary32`, `Binary64`, `Binary128`, and
  `MultiPrecision`, which may appear only as template arguments;
- rule 4 reports every function of `<cmath>`, qualified or not, `std::numbers`,
  and `std::numeric_limits` of a type that is not an integer type;
- rule 8 reports an `auto` variable whose initializer contains an arithmetic
  operator, every function with a deduced return type, and every lambda that
  returns an arithmetic expression without a stated return type. Code that
  trips the check without an arithmetic result of a scalar type, such as
  `auto next = iterator + 1`, is written with its type as well.

Every function of `mahoqc::math` deduces `Real` from its arguments, and all
arguments of a call must have exactly that type. An integer, a value of another
real type, or an expression object is rejected at compile time. A call such as
`math::max(a * b, c)` therefore does not compile for `mpfr`; the argument is
written `Real(a * b)`.

<a id="decimal-data"></a>
## Decimal data

Physical constants, published parameters, and basis set data are decimal numbers
with a finite number of digits. MahoQC treats such a number as the exact rational
value its digits denote.

- The data is stored as decimal text, exactly as published or retrieved.
- It is converted to the working real type by correctly rounded decimal-to-binary
  conversion when it is loaded.
- It is never routed through `double` on the way to a wider type.
- The text follows the number grammar of JSON: an optional minus sign, digits,
  an optional fraction, and an optional decimal exponent. `core` checks the
  grammar itself before it calls a library conversion, because the library
  functions also accept other forms, such as hexadecimal numbers, `nan`, and
  surrounding white space.
- A number whose magnitude exceeds the largest finite value of the working type
  is an error. A nonzero number that rounds to zero is an error. For the IEEE
  types a subnormal result is accepted.
- The conversions are `std::from_chars` for `binary32` and `binary64`,
  `strtof128` for `binary128`, and the MPFR string conversion for `mpfr`. They
  do not depend on the locale for the grammar above.

Consequently a binary64 run uses the binary64 number nearest to the published
decimal, and a higher-precision run uses a closer approximation of the same
decimal. The results of the two runs differ by rounding only, not by a different
reading of the data.

Conversion factors between units follow the same rule. Their values and the
CODATA release they come from are specified in the constants document of
milestone M0.

<a id="thresholds-and-tolerances"></a>
## Thresholds and tolerances

A numerical threshold is never a bare constant. Each threshold belongs to one of
the three kinds that [`AGENTS.md`](../../AGENTS.md) distinguishes, and each kind
has its own rule.

| Kind | Example | Rule |
| --- | --- | --- |
| Floating-point comparison | Is a matrix symmetric? Do two evaluations agree? | A multiple of epsilon times the scale of the compared quantities. The multiple comes from a stated rounding-error bound. |
| Algorithmic | Series truncation, switch between two evaluation branches | A formula in the precision `p`, derived from an error analysis in the design document of the algorithm. It is not a constant tuned for binary64. |
| Convergence | Energy change between iterations | A user input. The default is a documented function of epsilon for each quantity. |

Further rules:

- This document gives the general rules only. The formula for each threshold is
  fixed in the design document of the module that uses it, from the error
  analysis of that algorithm.
- A requested convergence threshold that the working precision cannot resolve is
  an error. It is not clamped silently.
- Every threshold in effect is written to the output.
- A test tolerance states which kind it is and how it was obtained.

## Floating-point environment

- Rounding is to nearest, ties to even, for IEEE types, and the corresponding
  mode for multiple-precision types. Code does not change the rounding mode
  after the numerical context is established
  ([`runtime-model.md`](runtime-model.md#numerical-context)).
- Compiler options that relax IEEE semantics, such as `-ffast-math`, are not
  used. Subnormal numbers are not flushed to zero.
- The compiler does not contract `a * b + c` into a fused multiply-add. The build
  disables contraction for every MahoQC target. A fused multiply-add occurs only
  where the code calls `math::fma` explicitly, so each use is visible in the
  source and identical on every compiler and target.
- A NaN or an infinity is never a valid result. It is detected at module
  boundaries and reported as an error.
- Results are reproducible bit for bit under the conditions stated in
  [`runtime-model.md`](runtime-model.md#reproducibility).
- BLAS and LAPACK implementations may differ from each other in the last bits.
  The implementation in use is recorded in the output.

## Instantiation and build

- Templates are defined in headers. Each module library contains explicit
  instantiations for `binary64` and `binary32`, so ordinary builds do not pay
  for repeated instantiation. The back-end functions of `linalg` are the
  exception: they are declared in headers and defined in source files for the
  enabled types, so that the headers of BLAS, LAPACK, and MPLAPACK are not
  included by any MahoQC header.
- The other real types are enabled by CMake options, one per type, and are built
  as additional instantiations of the same templates.
- Module tests are written once and run for every enabled real type.
- CI builds and tests `binary64`, `binary32`, and the required multiple-precision
  type, so that templated code cannot silently become binary64-only.

<a id="output"></a>
## Output

The output records the scalar type by the name in the table above, together with
its precision in bits. Numbers are written so that reading them back at the same
precision reproduces the value exactly. The form is fixed for each type, so that
equal values give equal bytes.

| Type | JSON form | Digits | Produced by |
| --- | --- | --- | --- |
| `binary32`, `binary64` | Number | Shortest that reads back to the same value | `std::to_chars` in scientific format |
| `binary128` | String | 36 significant digits | `strfromf128` |
| `mpfr` | String | `ceil(p * log10(2)) + 1` significant digits, 79 at 256 bits | MPFR string conversion |

Every real number is written in scientific form: an optional minus sign, one
digit, a fraction if there are further digits, the letter `e`, the sign of the
exponent, and at least two exponent digits. Examples are `2e+00` and
`-7.602676e+01`. A real is therefore never written in the form of an integer.
The string forms always carry the full number of digits, including trailing
zeros. Zero is written with zero digits and exponent `+00`, and negative zero
keeps its sign. The count for `binary128` is the formula above evaluated at
`p = 113`.

## Use in verification

Running an algorithm at higher precision measures the rounding error of its
binary64 evaluation. It does not verify the algorithm: the two runs share the
formulation and the implementation path. A higher-precision run therefore counts
as an independent numerical oracle only when it evaluates a different
mathematical route, for example numerical quadrature of the defining integral.
