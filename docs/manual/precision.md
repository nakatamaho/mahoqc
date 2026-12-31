# Precision

Verified at M10

Every MahoQC calculation is written once for a generic real type and runs in
the scalar type chosen by `numerics.scalar_type`. This page states what each
type gives, what it costs and what it refuses. The normative statements are
in [`docs/design/scalar-types.md`](../design/scalar-types.md) and
[`docs/design/runtime-model.md`](../design/runtime-model.md#numerical-context);
the measured errors are in the verification records linked below.

<a id="the-scalar-types"></a>
## The scalar types

| `scalar_type` | Precision $p$ (bits) | Spacing at one $e = 2^{1-p}$ | Output digits | Linear algebra | Elementary functions | Build |
| --- | ---: | ---: | --- | --- | --- | --- |
| `binary32` | 24 | $1.2 \times 10^{-7}$ | Shortest round-trip, JSON number | BLAS/LAPACK | C library | Always |
| `binary64` | 53 | $2.2 \times 10^{-16}$ | Shortest round-trip, JSON number | BLAS/LAPACK | C library | Always |
| `binary128` | 113 | $1.9 \times 10^{-34}$ | 36 significant digits, JSON string | MPLAPACK | C library (`f128` functions) | GCC, `MAHOQC_ENABLE_BINARY128=ON` |
| `mpfr` | `precision_bits`, default 256, range 256 to 65536 inclusive | $1.7 \times 10^{-77}$ at 256 bits | $\lceil p \log_{10} 2 \rceil + 1$ digits (79 at 256), JSON string | MPLAPACK | MPFR, correctly rounded | `MAHOQC_ENABLE_MPFR=ON` |

Output digits describe computed scientific reals, not [echoed tokens,
metadata or timing](outputs.md#numbers-and-quantities). For thread requests
and actual backend counts see [numerics](input-document.md#numerics).

- Rounding is to nearest, ties to even. The build disables floating-point
  contraction: a fused multiply-add happens only where the code asks for one.
- Input decimals (coordinates, exponents, coefficients, thresholds, basis-set
  data, physical constants) are converted once from their decimal text to the
  working type. A `binary64` run uses the nearest `binary64` value of each
  published number. A wider type can reduce rounding in this conversion
  and in subsequent arithmetic.
- One process uses one `mpfr` precision. The precision, rounding and exponent
  range ($\pm 1073741823$) are written in `provenance.scalar_type`. The
  environment variables of the MPFR C++ wrapper have no effect.
- `long double`, double-double and quad-double are not supported.
- Thresholds that depend on the precision are formulas in $e$, not constants
  tuned for `binary64`; their values are written in the output.

A difference between runs at two precisions need not be rounding error.
To isolate rounding, match the electronic branch, retained overlap rank,
geometry and settings (including the finite-difference step), and control
convergence error in both runs. A wider run alone is not independent
verification: the runs share formulas and code
([`scalar-types.md`](../design/scalar-types.md), "Use in verification").

<a id="what-each-type-gives"></a>
## What each type gives

| Quantity | `binary32` | `binary64` | `binary128`, `mpfr` |
| --- | --- | --- | --- |
| Nuclear repulsion energy ([`mahoqc-system`](mahoqc-system.md#limits-per-scalar-type)) | Relative error bound at most $10^{-4}$, guaranteed by the 58-atom limit | Bound about $6 \times 10^{-13}$ for 100 atoms | Correspondingly smaller |
| Integrals ([`mahoqc-integrals`](mahoqc-integrals.md#limits-per-scalar-type)) | Within the a priori bounds of the design, relative to the absolute companion of each integral; blocks that cannot meet them are refused | Same bounds | Same bounds |
| SCF ([`mahoqc-scf`](mahoqc-scf.md#limits-per-scalar-type)) | Converged to about $5 \times 10^{-5}$ hartree in the residual; energies within $5 \times 10^{-7}$ relative of binary64 on the M3 cases | Residual about $1.5 \times 10^{-11}$ hartree | Residual $4 \times 10^{-25}$ (`binary128`), $2 \times 10^{-57}$ (`mpfr` 256) hartree |
| Symmetry detection ([Symmetry](symmetry.md#detection-tolerance)) | Tolerance $1.0 \times 10^{-4} L$ | $2.9 \times 10^{-11} L$ | $8.3 \times 10^{-25} L$, $4.3 \times 10^{-57} L$ |

For the integrals of the M2 regression molecules, no element of any type
exceeded its a priori bound; the largest ratio of error to bound was 0.057
([record](../verification/integrals.md#precision-record-2026-12-10)).

<a id="cost"></a>
## Cost

RHF water (`regressions/molecules/water.xyz`) in cc-pVDZ, 24 spherical
functions, symmetry off, default thresholds, one thread, GCC 15.2.0 Release, OpenBLAS 0.3.32, MPLAPACK
`f1575f6`. Iterations and energies are those of 2026-12-28 on an AMD Ryzen Threadripper 3970X. CPU time and memory are
older, from 2026-12-14 on an Intel Core i5-9600, at the lowest priority on a shared host; `binary32` then took 10 iterations, and
`binary128` and `mpfr` took 33 and 70 with at most 8 stored pairs; now they keep [up to 30 near the solution](mahoqc-scf.md#diis-acceleration):

| Type | Iterations | Total energy (hartree) | User CPU time | Peak memory |
| --- | ---: | --- | ---: | ---: |
| `binary32` | 9 | `-7.602668e+01` | 0.42 s | 15 MB |
| `binary64` | 17 | `-7.602665364775036e+01` | 0.44 s | 16 MB |
| `binary128` | 29 | `-7.60266536477503512156640730381359310e+01` | 4.3 s | 17 MB |
| `mpfr` (256 bits) | 54 | `-7.6026653647750351215664073038135803...e+01` (79 digits) | 21 s | 40 MB |

The tighter defaults of the wider types need more iterations, and each
operation is slower: software `binary128` and `mpfr` cost one to two orders
of magnitude more than `binary64` here. Memory grows with the element size;
`mpfr` values carry their own limb arrays. The integrals alone of water in
cc-pVDZ at 256 bits write a text side-car of about 28 MB
([`water-ccpvdz-mpfr`](../../samples/M000002/water-ccpvdz-mpfr/README.md)).
These timings illustrate the ratios; they are not a benchmark.

For [MP2](mahoqc-mp2.md#output), inspect the achieved SCF accuracy and the
reported separation gate `mp2_gap`. A gap that is unresolved at one precision
can be resolved at another. Increasing precision can also increase the
transformation memory needed per column. For [MP2 gradients](mahoqc-mp2-gradient.md#limits)
use `binary64` or wider: the checks of the density matrices prove little in `binary32`, and a
[nearly dependent basis](mahoqc-mp2-gradient.md#near-dependence) costs digits in energy and gradient. The same holds for optimization and frequencies [with MP2](mahoqc-optimize.md#noise-with-mp2).

For [coupled cluster](mahoqc-cc.md#input), precision sets the default thresholds of the
residual and the energy change, the default of `cc.max_iterations` (300 for `mpfr`, 100
otherwise) and the smallest accepted gap. Both thresholds are
[stopping rules](mahoqc-cc.md#details), not error bounds. The default for the residual is
$\max(8e^{3/4},32\,e\,n)$ hartree with $n$ retained orbitals. In `binary32` the term in $n$ is the larger one from $n=14$
on. It allows for the rounding that was observed, which follows no simple law in $n$, and the default lies close to
what the arithmetic can reach, see [there](mahoqc-cc.md#limits-per-scalar-type). In the wider types the default is
$8e^{3/4}$ for every $n$ that can be calculated in practice.
In [`mahoqc-cc-gradient`](mahoqc-cc-gradient.md#thresholds) the residuals of amplitudes, multipliers and response enter the gradient in first order, so that there a larger threshold than
the default is not used. In a nearly dependent basis `binary64` can rest above the default, and with `mpfr` 300 evaluations can be too few: [what to do](mahoqc-cc-gradient.md#not-converged).
The forces of `binary32` are for tests and small systems.

For [gausslets](mahoqc-gausslet-scf.md), precision sets the default threshold, $e^{3/8}$ hartree, the smallest threshold for a number of trial vectors, and the goals that the integrals can have. `binary32` runs; the typical rounding of the energy depends on the system and the basis, $1.7\cdot10^{-4}$ hartree for helium with [settings that it admits](mahoqc-gausslet-scf.md#precision-of-helium), which are coarser than the measured ones, and each run warns with its own estimate. Line data exist for `mpfr` with 256 bits only.
The errors of basis and box do not depend on the type, and [times](mahoqc-gausslet-scf.md#times) grow by a factor near 100 from `binary64` to `binary128`.
For their [second-order energy](mahoqc-gausslet-mp2.md) use `binary64`: in the [small cases tested](mahoqc-gausslet-mp2.md#gausslet-mp2) its rounding is far below the random error of the step. That is not shown for full systems or for `binary32`, whose rounding is much larger; without a step there is no random error at all. The reference must have the same type.
The same holds for [coupled cluster](mahoqc-gausslet-cc.md) on top of it: `binary64`, and one type for all three runs.

For [CI](mahoqc-ci.md#output), precision sets the default residual and
energy tolerances and affects orbital cuts, spin and angular acceptance and
the automatic dense limit. In binary32 some
[density checks](mahoqc-ci.md#density-checks) decide nothing and are reported as such. The [FCIDUMP writer](mahoqc-fcidump.md) uses
the source precision without rounding to binary64.

For a [gradient](mahoqc-scf-gradient.md#limits-per-scalar-type), the SCF
residual affects the derivative even if the energy appears stable. For an
[optimization](mahoqc-optimize.md#limits-per-scalar-type), check both the
force and displacement tests; neither bounds the distance to a minimum.
Precision-dependent thresholds can change when the solver stops and thus
which geometry it returns. For [`mahoqc-frequencies`](mahoqc-frequencies.md),
the default step shrinks as the fourth root of the spacing at one, so
changing precision also changes the finite-difference truncation error. Check the [measured step sensitivity](../verification/gradients.md#part-d-implementation-record)
before interpreting a small binary32 splitting. The force test for the
stationarity warning also tightens with precision.

<a id="refused-cases"></a>
## Refused cases

| Case | Types | Error |
| --- | --- | --- |
| A type not built into the executable | any | `unsupported` at `numerics.scalar_type` |
| `precision_bits` below 256, above 65536, or given for another type | `mpfr`, other | `invalid_input` at `numerics.precision_bits` |
| More than 58 atoms in a nuclear repulsion energy calculation (`mahoqc-system`, SCF, MP2, CI, CC, gradients, optimization, frequencies or `mahoqc-gausslet-scf`; not integrals or standalone symmetry) | `binary32` | `invalid_input` at `system.geometry` |
| An input number outside the range of the type, or a nonzero number that rounds to zero | any (in practice `binary32`) | `invalid_input` at the number |
| Two positions equal in the working type | any | `invalid_input` |
| Integral intermediates outside the range of the type (heavy-atom basis sets in `binary32`, extreme exponents in `binary64`) | mainly `binary32` | `numerical_failure` at `basis.name` or `basis.shells[i]`, `... leave the range of <type> at <quantity>; use a wider type` |
| A [nearly dependent basis](mahoqc-scf.md#nearly-dependent-bases) in which orthonormality or symmetry cannot be kept or tested | all, mostly `binary32`; for a larger condition number than $1/(4e)$ always with symmetry on | `numerical_failure` at null, `... metric ...`, `... too ill-conditioned ...` or a symmetry test |
| `precision_bits` from 257 to 65536 in `mahoqc-gausslet-scf`, so no reference for `mahoqc-gausslet-mp2` and `mahoqc-gausslet-cc` | `mpfr` | `unsupported` at `numerics.precision_bits` |
| Angular momentum above 6 | all | `unsupported` |
| A side-car, a restart, a gausslet reference or a gausslet active space of another type or precision | all | `invalid_input`: side-cars are never converted |

<a id="basis"></a>
## Basis

- IEEE, IEEE Standard for Floating-Point Arithmetic, IEEE Std 754-2019
  ([bibliography](../references/bibliography.md#ieee-754-2019); no DOI recorded).
- The error analyses are in the design documents
  ([`system.md`](../design/system.md#precision), [`integrals.md`](../design/integrals.md#precision),
  [`scf.md`](../design/scf.md#thresholds), [`symmetry.md`](../design/symmetry.md)),
  and the measurements in [`docs/verification/system.md`](../verification/system.md#binary32-adequacy),
  [`docs/verification/integrals.md`](../verification/integrals.md#precision-per-scalar-type),
  [`docs/verification/scf.md`](../verification/scf.md#precision-per-type-proposed)
  and [`docs/verification/symmetry.md`](../verification/symmetry.md).
