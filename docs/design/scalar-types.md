# Scalar types

Status: Draft design for milestone M0. Not yet normative. The questions in
[Open questions](#open-questions) must be decided before this document becomes
binding.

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
| `binary128` | Compiler-provided IEEE binary128 type | 113 | MPLAPACK | Supported as a compiler extension under C++20. |
| `mpfr` | MPFR-based type provided with MPLAPACK | Set at run time | MPLAPACK | Proposed as the required multiple-precision type. |
| `dd`, `qd` | Double-double and quad-double types | About 106 and 212 | MPLAPACK | Candidate, see open question 1. |

The types MPLAPACK provides, and their exact names, are to be taken from the
MPLAPACK documentation when the `linalg` module is designed.

The language standard stays C++20. The binary128 type is therefore a compiler
extension, not the C++23 name `std::float128_t`. Its spelling appears only in
the traits and in `mahoqc::math`; no other code names it.

Two types are deliberately not supported.

- `long double`. Its format differs between platforms, so results would not be
  comparable between machines.
- Types without correctly rounded elementary functions. MahoQC needs `exp`,
  `erf`, and related functions at the working precision, and their accuracy must
  be known.

The complex scalar type for a real type is obtained from a trait, not written as
`std::complex<Real>`: the C++ standard leaves `std::complex` unspecified for
types other than `float`, `double`, and `long double`.

## Requirements on a real type

A real type satisfies the C++20 concept `mahoqc::RealScalar`. Templates are
constrained with it, so a type that lacks an operation fails at the point of use
with a readable message.

A real type provides:

- value semantics: default construction, copy, move, assignment;
- exact construction from built-in integers;
- correctly rounded construction from a decimal string;
- the operators `+ - * /` and their compound forms, and all six comparisons,
  between two values of the type and between a value and a built-in integer;
- the mathematical functions listed below, at the working precision.

| Group | Functions |
| --- | --- |
| Basic | `abs`, `sqrt`, `floor`, `ceil`, `min`, `max` |
| Exponential | `exp`, `log`, integer power |
| Trigonometric | `sin`, `cos`, `atan2` |
| Special | `erf`, `erfc` |

A formulation that needs a function outside this list adds it here first.

Properties of the type are read through `mahoqc::scalar_traits<Real>`, never
through `std::numeric_limits`. The traits give the precision, the epsilon, the
largest and smallest positive normal values, the name used in output, and the
associated complex type. Precision and epsilon are functions, not compile-time
constants, because the precision of a multiple-precision type is set at run
time.

## Rules for templated code

1. **No fixed floating-point type.** `double`, `float`, and `long double` do not
   appear in quantum-chemistry code. They appear only as template arguments
   where a library or executable instantiates a template.
2. **No floating-point literals.** A literal such as `0.5` or `1e-10` does not
   appear in templated code, even when it is exactly representable. Write
   `Real(1) / Real(2)`, or use a named constant.
3. **Integers are exact.** Small integer factors are written as integer literals
   or `Real(n)`. Integer-valued quantities such as factorials and binomial
   coefficients are computed in integer arithmetic while they fit, and are
   converted once.
4. **Mathematical functions through `mahoqc::math`.** Call `math::sqrt(x)`, not
   `std::sqrt(x)`. A qualified `std::` call can convert its argument to
   `double` without a diagnostic for some types.
5. **Mathematical constants at the working precision.** Constants such as pi are
   obtained as `math::pi<Real>()`. They are computed at the working precision
   and cached per precision. `M_PI` and similar macros are not used.
6. **No implicit change of precision.** Conversion between real types is written
   explicitly with `math::convert<To>(value)` and occurs only at module
   boundaries and at input and output. A narrowing conversion is never implicit.
7. **Real and complex are distinguished.** A function whose formulation is
   restricted to real quantities takes `Real`. A function that is valid for
   complex quantities takes `Scalar` and obtains the real type from the traits.
   Symmetric and Hermitian are not interchangeable.

Rules 1, 2, and 4 are mechanical and are enforced by a checker in `tools/` that
is registered with CTest.

## Decimal data

Physical constants, published parameters, and basis set data are decimal numbers
with a finite number of digits. MahoQC treats such a number as the exact rational
value its digits denote.

- The data is stored as decimal text, exactly as published or retrieved.
- It is converted to the working real type by correctly rounded decimal-to-binary
  conversion when it is loaded.
- It is never routed through `double` on the way to a wider type.

Consequently a binary64 run uses the binary64 number nearest to the published
decimal, and a higher-precision run uses a closer approximation of the same
decimal. The results of the two runs differ by rounding only, not by a different
reading of the data.

Conversion factors between units follow the same rule. Their values and the
CODATA release they come from are specified in the constants document of
milestone M0.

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

- A requested convergence threshold that the working precision cannot resolve is
  an error. It is not clamped silently.
- Every threshold in effect is written to the output.
- A test tolerance states which kind it is and how it was obtained.

## Floating-point environment

- Rounding is to nearest, ties to even, for IEEE types, and the corresponding
  mode for multiple-precision types. Code does not change the rounding mode.
- Compiler options that relax IEEE semantics, such as `-ffast-math`, are not
  used. Subnormal numbers are not flushed to zero.
- A NaN or an infinity is never a valid result. It is detected at module
  boundaries and reported as an error.
- For a fixed build, scalar type, and thread count, results are reproducible bit
  for bit. Parallel sums use a fixed order.
- BLAS and LAPACK implementations may differ from each other in the last bits.
  The implementation in use is recorded in the output.

## Instantiation and build

- Templates are defined in headers. Each module library contains explicit
  instantiations for `binary64` and `binary32`, so ordinary builds do not pay
  for repeated instantiation.
- The other real types are enabled by CMake options, one per type, and are built
  as additional instantiations of the same templates.
- Module tests are written once and run for every enabled real type.
- CI builds and tests `binary64`, `binary32`, and the required multiple-precision
  type, so that templated code cannot silently become binary64-only.

## Output

The output records the scalar type by the name in the table above, together with
its precision in bits. Numbers are written so that reading them back at the same
precision reproduces the value exactly: binary64 in shortest round-trip form,
other types as decimal strings with `ceil(p * log10(2)) + 1` significant digits.
The representation is specified in the input and output schema.

## Use in verification

Running an algorithm at higher precision measures the rounding error of its
binary64 evaluation. It does not verify the algorithm: the two runs share the
formulation and the implementation path. A higher-precision run therefore counts
as an independent numerical oracle only when it evaluates a different
mathematical route, for example numerical quadrature of the defining integral.

<a id="open-questions"></a>
## Open questions

1. **Set of supported types.** Is `binary32` required from the start? Are `dd`
   and `qd` supported, and is any type beyond MPFR wanted?
2. **Required multiple-precision type.** Which MPLAPACK type is the one that CI
   must build.
3. **Decimal data as exact rationals.** This document proposes it. The
   alternative is to define each datum as its nearest binary64 value, which
   makes binary64 the reference and higher precision an extension of it.
4. **Strict literal rule.** This document forbids every floating-point literal in
   templated code, including exactly representable ones, so that the rule can be
   checked mechanically.
5. **Fused multiply-add.** Whether compilers may contract `a * b + c` into a
   fused operation. Forbidding it gives identical results across compilers and
   targets; allowing it is faster and often more accurate.
6. **Complex type.** A MahoQC complex template, or the complex types that
   MPLAPACK provides, selected through the traits.
