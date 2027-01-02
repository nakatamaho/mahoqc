# Run-time model

Status: Accepted by the owner on 2026-12-08 with milestones M0 and M1. The `core`
module implements it, and it is normative.

This document specifies how a MahoQC executable is invoked, where the working
precision lives, how threads are used, and how errors are reported. It completes
[`scalar-types.md`](scalar-types.md) and
[`input-output-schema.md`](input-output-schema.md).

<a id="executables"></a>
## Executables

A module that performs a calculation has one executable, `mahoqc-<module>`. The
modules `core`, `linalg`, and `io` are libraries only.

```text
mahoqc-<module> <input.json>
mahoqc-<module> -
mahoqc-<module> --version
```

- The argument is the path of the input document. `-` reads the input document
  from standard input.
- The output document is written to standard output and diagnostics to standard
  error.
- The exit status is 0 when `status` is `success` and 1 otherwise.
- The input directory is the directory of the input file, or the current
  directory when the input arrives on standard input. A relative path inside the
  input document is relative to the input directory.

<a id="version-option"></a>
**The option `--version` (M9 part F).** `--version` given alone is the only output
that is not JSON (owner decision, 2026-12-24). Every executable, converters included,
then prints one line,

```text
<program> <version text> (<revision>)
```

in the [form shown to people](input-output-schema.md#version-text), and exits with
status 0; if the write returns an error, with 1 and a message on standard error. If
the reader of a pipe has gone, the signal SIGPIPE may end the program without a
message, as it may for the output document (clarified in implementation (M9 part F)).
The option reads no input and no data, and needs no directory. With another argument
beside it the call is a wrong number of arguments, reported by an error document as before, and
no other option exists. An input file of this name is given as `./--version`. The code
is one function, [`version.hpp`](../../apps/common/version.hpp), which every main
program calls first; a [test](../../apps/common/tests/test_version.py) fails for an
executable without it.

The scalar type is chosen at run time from `numerics.scalar_type`. The executable
contains one instantiation of the calculation for each scalar type that was
enabled when it was built, and selects among them once, after reading the input.
A request for a type that was not built is an error of kind `unsupported`.

<a id="data-directory"></a>
**External data (M2 part C).** An executable that reads basis-set data reads
it from one data directory ([`basis.md`](basis.md#finding-the-data-directory)):
the directory named by the environment variable `MAHOQC_BASIS_DATA_DIR`, which
must then be an absolute path, or otherwise the relative data path configured
at build time (by default `../share/mahoqc/basis/bse`) next to the directory
of the running executable, read from `/proc/self/exe`. There is no fallback,
and the directory is determined only when the input names a basis set. The
executable creates an empty data-use record before it parses the input and
writes it to the success and the error document: the files read and verified
as `provenance.data_files`, and the directory as `run.data_directory`
([`basis.md`](basis.md#output-record),
[`input-output-schema.md`](input-output-schema.md#provenance)). Every
executable writes both members; `mahoqc-system`, which reads no data, writes
`[]` and `null`. Executables are built into `<build>/<bindir>/` and installed
into `<prefix>/<bindir>/` ([`architecture.md`](architecture.md#build-and-install-layout)).

<a id="numerical-context"></a>
## Numerical context

The numerical context is the state outside the values themselves that determines
the result of an arithmetic operation. For the IEEE types it is the rounding
mode. For `mpfr` it is the precision, the rounding mode, and the exponent range.

gmpfrxx_mkII holds the precision in each object. A new object takes the default
precision of the calling thread, and that default is thread-local state of the
MPFR library. Assignment to an existing object keeps the precision of the
destination. Two `mpfr` values of different precision therefore have the same
C++ type, and the compiler cannot detect a mixture. MahoQC excludes mixtures by
the following rules.

1. **One precision per process.** A process computes with exactly one `mpfr`
   precision, taken from `numerics.precision_bits`. It is fixed before the first
   `mpfr` value is created and never changes.
2. **`core` sets the context.** `core` provides one function that establishes
   the numerical context of the calling thread: the precision, rounding to
   nearest, and a fixed exponent range. The exponent range is a constant of the
   `core` implementation.
3. **Every thread, before any value.** The function is called in every thread
   that computes, before that thread creates a value of the scalar type. No
   object of a scalar type may be initialized before the context exists.
   Function-local caches initialized after context setup are allowed; see the
   integral constants in [`integrals.md`](integrals.md#public-interface).
4. **The environment has no effect.** gmpfrxx_mkII reads default precision,
   rounding mode, and exponent range from environment variables, separately for
   its real and its complex type. Because `core` sets every one of these
   explicitly, for both types, those variables do not influence a MahoQC
   result. The tests of `core`, `linalg`, and `io` run a second time with all
   of them set, and with the C locale of the process set from
   `LC_ALL=de_DE.UTF-8`, a locale with a decimal comma; that run is reported as
   skipped when the locale is not installed.
5. **The context is checked.** Conversion to and from decimal text and
   conversion between real types verify that an `mpfr` value has the precision
   of the process and that the calling thread has established the context. In
   debug builds, the `linalg` back end verifies the same for the values it
   receives.
6. **The context is recorded.** The output states the precision, the rounding
   mode, and the exponent range.

MPLAPACK derives its machine parameters, such as its epsilon, from the default
precision and exponent range of the calling thread. Rules 1 to 3 therefore also
make MPLAPACK consistent with MahoQC.

Mathematical constants are cached per thread and per precision. Because of rule
1 a thread sees only one precision; the key guards against a violation.

<a id="threads"></a>
## Threads

- In the current implementation MahoQC code is serial. **Proposed for M23,
  part 2:** parallel evaluation of repulsion quartets and direct Coulomb/exchange
  builds only; see [workers and order of sums](larger-bases.md#groups-sums-memory-and-errors)
  and the [worker key](larger-bases.md#application-contract). One-electron and
  derivative integral evaluation remain serial.
- The linear-algebra back ends may use threads internally. The number of threads
  they use is `numerics.threads`, with default 1. How the count is passed to each
  back end is part of the `linalg` implementation, and the count in effect for
  each back end is recorded in the output.
- Regression runs use one back-end thread. **Proposed for M23, part 2:** keep
  one integral worker by default; verify worker independence in dedicated tests.

<a id="reproducibility"></a>
## Reproducibility

A result is reproducible bit for bit under these conditions together: the same
executable, the same shared libraries (C library, BLAS and LAPACK, GMP, MPFR,
MPC, MPLAPACK), the same processor model, the same scalar type and numerical
context, and one thread in the back ends. Outside these conditions results may
differ in the last bits, for these reasons:

- the elementary functions of the C library are not correctly rounded and change
  between releases;
- a BLAS implementation may select different kernels on different processors and
  may use fused multiply-add internally;
- a threaded back end may add partial sums in an order that depends on
  scheduling.

The build disables floating-point contraction for MahoQC targets only; it does
not control the libraries MahoQC links.

**Proposed for M23, part 2:** changing `numerics.integral_threads` does not
change integral or Fock bits with other settings fixed, including the
back-end thread count. This does not extend the reproducibility guarantee
of a multithreaded back end itself, or promise equality between the two
SCF contraction paths.

<a id="errors"></a>
## Errors

A failure is reported by throwing an exception of type `mahoqc::Error`, defined
in `core`. It carries a kind, a message in English, and, for input errors, the
location in the input document, in the form specified in
[`input-output-schema.md`](input-output-schema.md#errors).

| Kind | Meaning |
| --- | --- |
| `invalid_input` | The input document or a file it refers to violates the schema |
| `unsupported` | The request is valid but this build cannot serve it |
| `not_converged` | An iteration reached its limit without meeting its threshold |
| `numerical_failure` | A NaN or infinity arose, a matrix that must be positive definite is not, or a similar breakdown occurred |
| `io_failure` | A file could not be read or written |
| `internal_error` | A violated precondition or invariant; a defect in MahoQC |

- Library code throws; it does not print and does not terminate the process.
- Only the executable catches. It writes the error document described in
  [`input-output-schema.md`](input-output-schema.md#errors) and exits with
  status 1. An exception that is not a `mahoqc::Error` is reported with kind
  `internal_error`. An allocation failure (`std::bad_alloc`) is reported by the
  executable as `internal_error` with the message "out of memory", pending a
  kind for resource exhaustion
  ([open question](linear-algebra.md#open-questions)).
- When the failure occurs before the input was parsed or before the scalar type
  is known, the fields of the output that cannot be filled are `null`.
- The linear-algebra back ends terminate the process when they are called with
  an invalid argument. `linalg` therefore validates every argument before a
  back-end call, and such a termination is a defect in MahoQC.
- A nonzero status returned by a back-end routine is converted into an error of
  kind `numerical_failure`, or `internal_error` when it reports an invalid
  argument.
