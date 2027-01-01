# `mahoqc-scf-gradient`

Verified at M10

`mahoqc-scf-gradient` runs the Hartree–Fock calculation of
[`mahoqc-scf`](mahoqc-scf.md) (RHF, UHF or ROHF, with DIIS, restart and
point-group symmetry) and then computes the analytic gradient of the
converged energy with respect to every nuclear coordinate, in hartree per
bohr. It is the executable of the `scf_gradient` module, added in milestone
M5 (part B). It evaluates a single geometry after any symmetry projection.
Geometry optimization is done by
[`mahoqc-optimize`](mahoqc-optimize.md) (M5 part C), which runs the same SCF
and gradient at every geometry, and since M10 also with [MP2](mahoqc-optimize.md#optimization-with-mp2). [`mahoqc-frequencies`](mahoqc-frequencies.md)
uses these gradients at pairs of displaced geometries (M5 part D).

Design: [`docs/design/gradients.md`](../design/gradients.md#gradient) (the
gradient, its [clarifications](../design/gradients.md#part-b-clarifications),
the [executable](../design/gradients.md#executables) and the
[thresholds](../design/gradients.md#thresholds)); the SCF part is that of
[`docs/design/scf.md`](../design/scf.md) and
[`docs/design/symmetry.md`](../design/symmetry.md#c-scf-contract).
Source: [`apps/scf_gradient/main.cpp`](../../apps/scf_gradient/main.cpp),
[`apps/scf_gradient/gradient.hpp`](../../apps/scf_gradient/gradient.hpp), the
SCF driver shared with `mahoqc-scf`
([`apps/common/scf_driver.hpp`](../../apps/common/scf_driver.hpp),
[`apps/common/scf_calculate.hpp`](../../apps/common/scf_calculate.hpp)) and the
module [`scf_gradient.hpp`](../../modules/scf_gradient/include/mahoqc/scf_gradient/scf_gradient.hpp).

<a id="usage"></a>
## Usage

```bash
mahoqc-scf-gradient input.json > result.json
```

The input is a `mahoqc-scf` input: the same document runs with either
executable. Coefficient, density and energy-weighted density matrices are
always written to side-car files in `output.directory`; keep `result.json`
together with them. With `-` the input is read from standard input, and then
`output.prefix` is required, because side-cars are always written
([Input document](input-document.md#invocation)).

<a id="input"></a>
## Input

`mahoqc-scf-gradient` accepts exactly the keys of `mahoqc-scf`; there is no
gradient-specific key and no additional threshold. Every key:

| Key | Type | Default | Allowed values and notes |
| --- | --- | --- | --- |
| `schema.name`, `schema.version` | string, integer | required | `mahoqc-input`, `2` |
| `system.geometry` (`unit`, `atoms` with `element` and `position`, or `file`) | object | required | As on the [input document](input-document.md#geometry) page |
| `system.charge`, `system.multiplicity` | integer | required | RHF requires multiplicity 1 |
| `method.name` | string | required | `rhf`, `uhf`, `rohf` |
| `method.max_iterations` | integer | 200 | At least 2; counts evaluations of the physical Fock operator(s) |
| `method.guess` | object | `{"kind": "core"}` | [Guess and restart](#guess-and-restart) |
| `method.guess.kind` | string | required if object present | `core` (no selectors) or `restart` (exactly one); omit the object for core |
| `method.guess.file` | string | | With `restart`: a previous successful `mahoqc-scf` **or** `mahoqc-scf-gradient` output, absolute or relative to the input directory |
| `method.guess.record` | object | | With `restart`: the restart record (requires archived files) that an output echoes; exactly one of `file` and `record` |
| `basis.name` | string | one of `name`, `shells` is required | A basis-set name, as for [`mahoqc-integrals`](mahoqc-integrals.md#the-basis-section) |
| `basis.shells` | array | one of `name`, `shells` is required | Inline shells with `atom`, `angular_momentum`, `exponents`, `coefficients`, as for [`mahoqc-integrals`](mahoqc-integrals.md#the-basis-section) |
| `basis.functions` | string | `spherical` | `cartesian` or `spherical`; `both` is refused |
| `symmetry.enabled` | Boolean | `true` | `false` uses the original geometry and an unblocked solve ([Symmetry behaviour](#symmetry-behaviour)) |
| `symmetry.point_group` | string | absent | Request invariance under a group and project the geometry onto it ([Symmetry](symmetry.md#requested-point-group)) |
| `symmetry.subgroup` | string or object | absent | Work in a subgroup of the detected group: a name (`C1`, `Cs`, `Ci`, `C2`, `C2v`, `C2h`, `D2`, `D2h`) or an object `{"generators": [i, ...]}` with the single key `generators` ([Symmetry](symmetry.md#subgroup-selection)) |
| `symmetry.occupations` | array | absent (aufbau) | Fixed counts per species: objects with `species`, `alpha`, `beta` ([Symmetry](symmetry.md#fixed-occupations)) |
| `numerics.scalar_type` | string | required | `binary32`, `binary64`, `binary128`, `mpfr` (as built) |
| `numerics.precision_bits` | integer | 256 | `mpfr` only; 256 to 65536 inclusive |
| `numerics.threads` | integer | 1 | [BLAS thread request and limits](input-document.md#numerics) |
| `numerics.thresholds.overlap_eigenvalue` | real | $64e$ | Overlap eigenvalues below it are dropped (dimensionless); the dropped modes enter the gradient through the [complement term](#truncated-retained-spaces) |
| `numerics.thresholds.energy_change` | real | $16e^{4/5}$ | Absolute change of the total energy between iterations, hartree |
| `numerics.thresholds.orbital_gradient` | real | $8e^{3/4}$ | Largest absolute entry of the orbital residual, hartree; it also sets the accuracy of the gradient ([Limits](#limits-per-scalar-type)) |
| `numerics.thresholds.symmetry_distance` | real | $16e^{3/4}L$ | Geometric tolerance of symmetry detection, bohr ([Symmetry](symmetry.md#detection-tolerance)) |
| `output.directory`, `output.prefix`, `output.inline_limit` | string, string, integer | `.`, plain input stem (none on stdin), 1024 | As on the [input document](input-document.md#output) page; coefficients, densities and the energy-weighted density are side-cars whatever the inline limit |

Here $e = 2^{1-p}$ is the spacing of the working type at one ($p$ the precision
in bits) and $L$ the radius of the centered molecule. The default values per
type are in the threshold table of [`mahoqc-scf`](mahoqc-scf.md#input). Every
threshold must be a positive finite real.

`gradient_symmetry` is **not** an input key: it is a derived gate that is
only reported in the output `thresholds` ([Output](#output)). Like any other
name outside the four keys above (for example the later M5 keys
`max_force` or `finite_difference_step`), it is refused with `Unknown key`.

The minimal input is that of `mahoqc-scf`, for example RHF water in STO-3G
with the geometry file of the [water gradient sample](../../samples/M000005/grad-rhf-water-sto3g/README.md):

```json
{
  "schema": {"name": "mahoqc-input", "version": 2},
  "system": {"geometry": {"file": "water.xyz"}, "charge": 0, "multiplicity": 1},
  "basis": {"name": "sto-3g"},
  "method": {"name": "rhf"},
  "numerics": {"scalar_type": "binary64"}
}
```

<a id="guess-and-restart"></a>
### Guess and restart

The guess and restart rules are those of
[`mahoqc-scf`](mahoqc-scf.md#guess-and-restart), with one difference: the
restart source of `mahoqc-scf-gradient` may be a successful version-3 output
of `mahoqc-scf` or of `mahoqc-scf-gradient` (the gradient output begins with
the same SCF members). `mahoqc-scf` itself still accepts only its own outputs
and refuses a gradient output. On success the starting coefficients are copied
to `<prefix>.guess_coefficients_spatial` (RHF, ROHF) or
`<prefix>.guess_coefficients_alpha` and `<prefix>.guess_coefficients_beta`
(UHF), and the echo becomes `{"kind": "restart", "record": {...}}`. The
restart only supplies the starting orbitals of the SCF; the gradient is
always computed anew from the converged determinant.

For replay use the [SCF archive table, occupied-copy checks and directory example](mahoqc-scf.md#restart-archive),
including the copied coefficient files and a fresh prefix. Loading errors
report `method.guess.file` or `method.guess.record`, not the nested object.

| Record part | Parent, object or source | Members |
| --- | --- | --- |
| `method.guess.record` | `method.guess` | `method`, `symmetry`, `atoms`, `n_alpha`, `n_beta`, `scalar_type`, `basis`, `inline_shells`, `orbitals` |
| `method.guess.record.atoms[i]` | `atoms` | `atomic_number`, `position` |
| `method.guess.record.atoms[i].position` | `position` | `unit`, `shape`, `values` and the optional `complex` of an inline quantity, in bohr; a side-car description (`file`, `element_type`, `precision_bits`, `byte_order`, `symmetry`, `sha256`) is refused |
| `method.guess.record.orbitals.<spin>` | `orbitals.<spin>` | `occupations`, `coefficients` (`<spin>` is `spatial`, or `alpha` and `beta`) |
| `method.guess.record.orbitals.<spin>.coefficients` | `coefficients` | `unit`, `shape`, `file`, `element_type`, `precision_bits`, `complex`, `byte_order`, `symmetry`, `sha256` (a side-car description); the inline form with `values` is refused |
| `method.guess.record.symmetry` | `results.symmetry` | The members of [`results.symmetry`](mahoqc-scf.md#symmetry-results) and the restart context; `{"enabled": false}` with symmetry off |

<a id="validation-order"></a>
### Validation order

Steps 1 to 8 are those of [`mahoqc-scf`](mahoqc-scf.md#validation-order):
the common envelope (an unknown threshold name fails here), `system`,
`method`, symmetry, nuclear energy (58 nuclei maximum in binary32), `basis`
and the integrals, then overlap reduction (not reached with empty shells
on neutral He RHF: `invalid_input`, null, `Invalid RHF problem or options`),
symmetry adaptation and restart checks, the SCF iterations. Then:

9. The gradient of the converged determinant, before any result member or
   side-car is written: the spin Fock matrices are rebuilt from the converged
   densities; the overlap reduction is recomputed and, if modes were dropped,
   the retained/dropped gap is checked (gap failure) before any derivative
   integral; then the energy-weighted density, the five terms, their
   finiteness, the total, the sum-rule diagnostics and the symmetry defect
   (failure when symmetry is enabled and the defect exceeds its gate).
10. Writing restart copies if any, SCF matrices, then the energy-weighted
    density side-car.

A failure at step 9 therefore leaves no results and no side-car of the run.

<a id="output"></a>
## Output

`provenance.program` is `mahoqc-scf-gradient`. The `input` echo is the same as
that of `mahoqc-scf` for the same input, including the [optional distance
override](outputs.md#the-output-document). The top-level `thresholds` record
holds the members of `mahoqc-scf` (`overlap_eigenvalue`, `energy_change`,
`orbital_gradient`, `symmetry_distance`, `symmetry_arithmetic`) followed by
`gradient_symmetry`: the gate $\tau_{\mathrm{sym}}$ in hartree per bohr,

$$ \tau_{\mathrm{sym}} = \min\big(256 e \max(1, g_{\mathrm{scale}}),\ 4 e^{1/2}\big) $$

where $g_{\mathrm{scale}}$ is `gradient_diagnostics.term_scale` and
$4e^{1/2}$ is a quarter of the default force threshold $16e^{1/2}$ of the
optimizer ([threshold table](../design/gradients.md#thresholds)). It is
always written (never null) on success, and absent from an error document of
a failure at or before the gradient.

`results`: the members of [`mahoqc-scf`](mahoqc-scf.md#output) in their order
(`symmetry`, `energy`, `orbitals`, `densities`, `spin_squared` for UHF and
ROHF, `electron_counts`, `iterations`, `orthogonalization`, `basis`),
followed by:

| Member | Content |
| --- | --- |
| `geometry` | The geometry at which the energy and the gradient were evaluated, inline, `{"unit": "bohr", "atoms": [{"element", "position"}, ...]}`, atoms in input order: the projected geometry with symmetry enabled (equal to `symmetry.symmetrized_geometry`), the input geometry with symmetry disabled |
| `gradient` | Inline quantity in `hartree_per_bohr`, shape `[3, atom_count]`, direction fastest: the values are $\partial E/\partial x_1, \partial E/\partial y_1, \partial E/\partial z_1, \partial E/\partial x_2, \ldots$ in the input frame. The force is its negative |
| `gradient_terms` | `nuclear_repulsion`, `one_electron`, `two_electron`, `overlap`, `truncation`, each like `gradient`; `gradient` is their sum in this order ([below](#analytic-hartreefock-gradient)) |
| `gradient_diagnostics` | [below](#gradient-diagnostics) |
| `energy_weighted_density` | Side-car, `hartree`, shape `[ao_count, ao_count]`, quantity name `density_energy_weighted`: the matrix $\Omega$ of the overlap term |

The side-car files of a run are those of `mahoqc-scf`
(`coefficients_spatial` or `coefficients_alpha` and `coefficients_beta`,
`density_total`, for UHF and ROHF `density_alpha` and `density_beta`, and the
`guess_coefficients_*` copies of a restart) plus
`<prefix>.density_energy_weighted.bin` (`.txt` for `mpfr`). The format is
described on the [Outputs](outputs.md#side-car-files) page.

<a id="symmetry-results"></a>
### `results.symmetry`

See the [SCF table](mahoqc-scf.md#symmetry-results) for absent and null
fields and the separate [archive context](mahoqc-scf.md#restart-archive).
Members in order, when present:
`detected_group`, `requested_group` (only with `symmetry.point_group`),
`higher_symmetry_unresolved` (diagnostic, only when present), `enabled`,
`geometry_used`, `center`, `axes`, `symmetrized_geometry`, `displacements`,
`max_displacement`, `detected`, `working_group`, `working`, `working_axes`,
`selection`, `descent` (only after a descent), `species`, `blocks`,
`constrained`, `occupations`.

<a id="gradient-diagnostics"></a>
### `results.gradient_diagnostics`

Members in this order. They are reported; none of them corrects the gradient.

| Member | Content |
| --- | --- |
| `net_force` | $\sum_A \mathbf g_A$, inline, `hartree_per_bohr`, shape `[3]`; zero for an exact gradient (translation invariance) |
| `net_torque` | $\sum_A (\mathbf R_A - \mathbf o) \times \mathbf g_A$ about the unweighted centroid $\mathbf o$ of the nuclei, inline, `hartree`, shape `[3]`; zero at exact stationarity in rotationally invariant spaces |
| `term_scale` | $g_{\mathrm{scale}}$, the largest absolute component among the five terms, `hartree_per_bohr` |
| `symmetry_defect` | The covariance defect $\max_{g,A} \lVert \mathbf g_{\pi_g(A)} - Q_g \mathbf g_A \rVert_{\infty}$ over the operations of the checked group, `hartree_per_bohr`; `null` with symmetry disabled when detection failed ([Symmetry behaviour](#symmetry-behaviour)) |
| `dropped_overlap_modes` | Number of overlap eigenvectors dropped by the SCF (equal to `orthogonalization.dropped_count`) |
| `overlap_gap` | The smallest retained minus the largest dropped overlap eigenvalue, `dimensionless`; `null` at full rank |
| `overlap_gap_gate` | $64 e \max(1, s_{\max})$ with $s_{\max}$ the largest overlap eigenvalue, `dimensionless`; always written |

<a id="symmetry-behaviour"></a>
### Symmetry behaviour

The SCF runs with the symmetry policy of the input, as in `mahoqc-scf`. The
gradient itself is computed from atomic-orbital quantities in the full basis,
without blocking and without symmetrization; the symmetry is checked, not
imposed.

- **Enabled (default).** The geometry is projected onto the detected (or
  requested) group, and the energy and gradient are those of the projected
  geometry, reported in `geometry`. The defect is computed over the
  operations of the working group (after any subgroup selection or descent;
  for a continuous group over its generators). A defect above
  `thresholds.gradient_symmetry` is a `numerical_failure`, because invariant
  densities at a symmetric geometry give a covariant gradient up to rounding.
  Components that vanish by symmetry are therefore at the rounding level, not
  exact zeros.
- **Disabled.** The input geometry is used. The defect with respect to the
  detected group is reported when detection succeeded (`null` otherwise) and
  is not gated: a broken-symmetry determinant is a legitimate branch.
  A nonfinite defect still fails.

For RHF water/STO-3G in binary64 (the input above), the working group is
$C_{2v}$ and the defect $2.3 \times 10^{-15}$ hartree/bohr against the gate
$3.5 \times 10^{-13}$; with `"enabled": false` the defect with respect to the
detected $C_{2v}$ is $4.7 \times 10^{-15}$.

<a id="warnings-errors-and-exit-status"></a>
## Warnings, errors and exit status

After the [SCF warnings](mahoqc-scf.md#warnings-errors-and-exit-status)
(off-mode detection failure, constraint, descent, tie, dropped modes),
applicable gradient warnings follow in table order:

| Warning | When |
| --- | --- |
| `The net force <f> hartree/bohr exceeds the gate <g> (GRD-EQ-006)` | The largest absolute component of `net_force` exceeds $\tau_{\mathrm{sym}}$ |
| `The net torque <t> hartree exceeds the gate <g> (GRD-EQ-006)` | The largest absolute component of `net_torque` exceeds $\tau_{\mathrm{sym}} \max(1, \max_A \lVert \mathbf R_A - \mathbf o \rVert) + 16 r$, $r$ the residual of the last SCF iteration in hartree (the factor 16 is measured, not derived); checked only when no overlap mode was dropped or the functions are spherical, where the rotational sum rule holds |
| `The retained-space complement term (GRD-EQ-004) is nonzero: <n> overlap modes dropped` | Overlap modes were dropped and the `truncation` term has a nonzero component |

Errors exit 1 without results. Validation and calculation failures write no
new files, including restart archives. Late publication failure may leave or
replace individual files; see [recovery advice](outputs.md#side-car-files).
Once the molecule
has been validated, every message begins with `Detected group: <group>; `, as
for `mahoqc-scf`. The errors of [`mahoqc-scf`](mahoqc-scf.md#warnings-errors-and-exit-status)
apply unchanged, with the program name in the messages that name it; the
observed and specified errors that differ or are new:

| Condition | Kind | Location | Message (after the prefix) |
| --- | --- | --- | --- |
| Not exactly one argument | `invalid_input` | `null` | `usage: mahoqc-scf-gradient <input.json>, or mahoqc-scf-gradient - to read the input from standard input` |
| No `method` | `invalid_input` | `method` | `mahoqc-scf-gradient requires method` |
| No `basis` | `invalid_input` | `basis` | `mahoqc-scf-gradient requires basis` |
| Unknown threshold name, including `gradient_symmetry`, `max_force` | `invalid_input` | `numerics.thresholds.<name>` | `Unknown key "<name>"` (no prefix: the molecule is not yet validated) |
| Restart source not a successful version-3 output of either program | `invalid_input` | `method.guess.file` | `Restart source is not a successful version-3 mahoqc-scf or mahoqc-scf-gradient document` |
| [Nearly dependent basis](mahoqc-scf.md#nearly-dependent-bases) | `numerical_failure` | `null` | As for `mahoqc-scf` |
| Iteration cap reached | `not_converged` | `null` | `SCF did not converge after <n> iterations: energy change <dE> hartree, residual <r> hartree` |
| Retained/dropped overlap gap below `overlap_gap_gate` (gap failure) | `numerical_failure` | `null` | `The gap <gap> between the retained and the dropped overlap eigenvalues is below its gate <gate>; the retained space is not resolved in <type> (GRD-AS-002)` |
| Symmetry enabled and `symmetry_defect` above `gradient_symmetry` | `numerical_failure` | `null` | `The gradient symmetry defect <d> hartree/bohr exceeds the gate <g> of the group <group> (GRD-EQ-007)` |
| Nuclear gradient term or accumulator out of range, even with finite energy | `invalid_input` | `system.geometry` | `The nuclear repulsion gradient exceeds the range of <type>` |
| Nonfinite computed defect, even with symmetry off | `numerical_failure` | `null` | `Nonfinite gradient symmetry defect` |
| Subsequent gradient term, total or $\Omega$ not finite | `numerical_failure` | `null` | `The <term> term of the gradient is not finite`, `The energy-weighted density is not finite` |
| A derivative-integral block outside the range of the type | `numerical_failure` | `basis.name` or the first inline `basis.shells[i]`, as for [`mahoqc-integrals`](mahoqc-integrals.md#warnings-errors-and-exit-status) | `The integrals of shells <i>, <j>[, <k>, <l>] leave the range of <type> at <quantity>; use a wider type` |
| [Side-car creation, write or rename failed](outputs.md#side-car-files), including a missing or unwritable directory | `io_failure` | `output.directory` | See [publication messages](outputs.md#side-car-files) |

The [split H4 test](../../apps/scf_gradient/tests/test_mahoqc_scf_gradient.py)
uses two parallel H2 pairs at $x=0,11$, each at $z=0,0.5$, all $y=0$ bohr,
one $s$ function of exponent 0.5 per atom and symmetry off. In binary64 set
the cutoff to the second-lowest overlap eigenvalue from the full-rank run:
`Detected group: D2h; The gap 8.833211939673902e-15 between the retained and
the dropped overlap eigenvalues is below its gate 2.7560717268409237e-14; the
retained space is not resolved in binary64 (GRD-AS-002)`. Choose an
`overlap_eigenvalue` that lies clearly between two eigenvalues (the spectrum
is in `orthogonalization.overlap_eigenvalues` of a full-rank run), or a wider
type.

<a id="limits-per-scalar-type"></a>
## Limits per scalar type

The gradient is that of the converged determinant. Its error is first order
in the SCF residual, so the orbital-gradient threshold sets its accuracy;
there is no tighter default for the gradient
([accuracy note](../derivations/gradients/hartree-fock-gradients.md#accuracy-at-finite-convergence)).
Measured over the cases of the [part B record](../verification/gradients.md#part-b-implementation-record)
(every type, symmetry enabled and disabled), the largest difference from a
512-bit reference:

| Scalar type | Largest error (hartree/bohr) | Relative to the default `orbital_gradient` | Notes |
| --- | ---: | ---: | --- |
| All | | | Real orbitals; the full $K^4$ ERI tensor of the SCF in memory; the two-electron term is accumulated shell quartet by shell quartet without storing derivative integrals. A stationary point of the SCF, not a certified minimum. No second derivatives. Cost: water/STO-3G took 0.10 s (binary32, binary64), 0.52 s (binary128) and 2.0 s (`mpfr`, 256 bits) including the SCF, with 7, 9, 12 and 15 iterations |
| `binary32` | $1.8 \times 10^{-5}$ | 0.36 | Converges with the defaults on every recorded case; a derivative block may be refused one angular order earlier than an M2 integral block ([range rule](../design/gradients.md#part-a-clarifications)) |
| `binary64` | $4.6 \times 10^{-12}$ | 0.31 | The production type |
| `binary128` | $8.4 \times 10^{-26}$ | 0.20 | |
| `mpfr` (256) | $4.1 \times 10^{-58}$ | 0.19 | |

With dropped overlap modes and Cartesian functions the rotational sum rule
is not guaranteed, so the torque warning is not evaluated.

<a id="examples"></a>
## Examples

Run the [water sample](../../samples/M000005/grad-rhf-water-sto3g/README.md)
to inspect the gradient and its five terms. The [M5 cases](../../regressions/M000005/README.md)
also exercise UHF and ROHF on OH at 1.85 bohr, not the 0.97 Å example below.
See the [external comparison](../verification/gradients.md#black-box-comparison-plan)
for the matched electronic states.

RHF water/STO-3G with the input of the [Input](#input) section, binary64,
symmetry enabled (the default):

```text
energy.total   -74.96331912285153 hartree, 9 iterations, working group C2v
gradient       O ( -4.3e-16, -2.8e-32,  0.057984367498707 )
               H ( -0.021069167068263,  9.3e-33, -0.028992183749360 )
               H (  0.021069167068261,  1.8e-32, -0.028992183749359 )
thresholds.gradient_symmetry   3.486450000826022e-13
warnings       Constrained SCF excludes spatially broken branches; stability was not tested
side-cars      input.coefficients_spatial.bin, input.density_total.bin,
               input.density_energy_weighted.bin
```

The same input in the other types gives the oxygen $z$ component
0.05798337 (binary32), 0.0579843674987107126614775202683879 (binary128) and
0.05798436749871071266147752026036... (`mpfr`); with `"enabled": false` in
binary64, 0.057984367498597866 at the input geometry.

UHF and ROHF OH/STO-3G (O at the origin, H at 0.97 Å on $z$, doublet):
$z$ component of the oxygen gradient 0.055660241582882 (UHF) and
0.054875378236628 (ROHF) hartree/bohr; the run descends from $C_{\infty v}$
to $C_{2v}$ with the warnings `Constrained SCF excludes spatially broken branches; stability was not tested`,
`Partial multiplet: symmetry descent to C2v`
and `Alternative whole-copy occupations at an energy tie`.

A truncated retained space: four H atoms on the $z$ axis at 0, 1.5, 2.625
and 4.5 bohr, one inline $s$ function of exponent 0.05 on each, RHF,
`overlap_eigenvalue` `2.5e-3`, symmetry disabled (the `h4-diffuse` case of
the verification record). One mode is dropped; `overlap_gap` is 0.0239
against the gate $5.0 \times 10^{-14}$; the warnings are `Dropped 1 overlap
modes` and `The retained-space complement term (GRD-EQ-004) is nonzero: 1
overlap modes dropped`.

Restart: with the `mahoqc-scf` output of the water input saved as
`../scf/result.json`, adding
`"guess": {"kind": "restart", "file": "../scf/result.json"}` to `method`
converges in 2 iterations to the same gradient within the convergence
thresholds; a `mahoqc-scf-gradient` output works as well, whereas
`mahoqc-scf` refuses it with `Restart source is not a successful version-3
mahoqc-scf document`.

These numbers are illustrations, not reference values. The references of
the tests are in [`gradient-references.json`](../../apps/scf_gradient/tests/gradient-references.json),
generated by [`scf-gradient-test-values.py`](../../tools/reference/scf-gradient-test-values.py).

<a id="analytic-hartreefock-gradient"></a>
## Analytic Hartree–Fock gradient

### Details

The gradient of nucleus $A$ is the sum of five terms, evaluated in this fixed
order and reported separately in `gradient_terms`:

1. `nuclear_repulsion`: the derivative of the nuclear repulsion energy.
2. `one_electron`: the core-Hamiltonian derivative integrals (kinetic energy
   and nuclear attraction, including the term from moving the attracting
   nucleus) contracted with the total density.
3. `two_electron`: the electron-repulsion derivative integrals contracted
   with the Coulomb and exchange combination of the spin densities.
4. `overlap`: minus the overlap derivative integrals contracted with the
   energy-weighted density $\Omega = \sum_{\sigma} P^{\sigma} F^{\sigma} P^{\sigma}$,
   which replaces the orbital response (Pulay force).
5. `truncation`: the retained-space complement term, zero at full rank
   ([below](#truncated-retained-spaces)).

The spin Fock matrices $F^{\sigma}$ are the physical ones rebuilt from the
converged densities; for ROHF they are the two spin Fock matrices, not the
Roothaan coupling operator whose eigenvalues are the reported orbital
energies. RHF uses $P^{\alpha} = P^{\beta} = P/2$. $\Omega$ is written to the
`density_energy_weighted` side-car. Every derivative integral is evaluated
at each of its centers explicitly; the translational sum rules are checks,
not shortcuts. The arithmetic is done in the working type throughout.

### Derivation

- Nuclear repulsion term [`GRD-EQ-001`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-001),
  one- and two-electron terms [`GRD-EQ-002`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-002),
  energy-weighted density and overlap term [`GRD-EQ-003`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-003),
  total gradient [`GRD-EQ-005`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-005);
  derived in [`GRD-EQ-101`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-101)
  to [`GRD-EQ-107`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-107)
  and [`GRD-EQ-110`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-110),
  under the stationarity assumption [`GRD-AS-001`](../derivations/gradients/hartree-fock-gradients.md#grd-as-001).
- Derivative integrals: [`DRV-EQ-001`](../formulation/gradients/derivative-integrals.md#drv-eq-001)
  to [`DRV-EQ-007`](../formulation/gradients/derivative-integrals.md#drv-eq-007),
  with the sum rules [`DRV-EQ-008`](../formulation/gradients/derivative-integrals.md#drv-eq-008);
  derived in [`DRV-EQ-101`](../derivations/gradients/derivative-integrals.md#drv-eq-101)
  to [`DRV-EQ-108`](../derivations/gradients/derivative-integrals.md#drv-eq-108).
- The SCF densities and Fock matrices: [`UHF-EQ-001`](../formulation/scf/hartree-fock.md#uhf-eq-001),
  [`RHF-EQ-001`](../formulation/scf/hartree-fock.md#rhf-eq-001),
  [`ROH-EQ-001`](../formulation/scf/hartree-fock.md#roh-eq-001).
- Design: [`docs/design/gradients.md`](../design/gradients.md#gradient)
  (steps, [clarifications B1 to B13](../design/gradients.md#part-b-clarifications),
  [output](../design/gradients.md#output-documents)).
- Symbolic verification: [`tools/symbolic/verify_hf_gradient.py`](../../tools/symbolic/verify_hf_gradient.py)
  (`GRD-TR-001` to `GRD-TR-004`) and
  [`tools/symbolic/verify_derivative_integrals.py`](../../tools/symbolic/verify_derivative_integrals.py).

### Basis

- P. Pulay, Ab initio calculation of force constants and equilibrium
  geometries in polyatomic molecules. I. Theory, *Mol. Phys.* 17, 197–204
  (1969), DOI [`10.1080/00268976900100941`](https://doi.org/10.1080/00268976900100941)
  ([bibliography](../references/bibliography.md#pulay-1969)): the RHF
  gradient with the energy-weighted density.
- T. Helgaker, P. Jørgensen and J. Olsen, *Molecular Electronic-Structure
  Theory*, Wiley (2000), Sections 9.2–9.4 and 9.9, DOI
  [`10.1002/9781119019572`](https://doi.org/10.1002/9781119019572)
  ([bibliography](../references/bibliography.md#helgaker-jorgensen-olsen-mest)):
  derivative integrals.
- L. E. McMurchie and E. R. Davidson (1978), DOI
  [`10.1016/0021-9991(78)90092-x`](https://doi.org/10.1016/0021-9991(78)90092-x)
  ([bibliography](../references/bibliography.md#mcmurchie-davidson-1978)):
  the Hermite route of the integrals.
- The energies being differentiated: Roothaan (1951), Pople and Nesbet (1954),
  Roothaan (1960) ([bibliography](../references/bibliography.md#roothaan-1951),
  [bibliography](../references/bibliography.md#pople-nesbet-1954),
  [bibliography](../references/bibliography.md#roothaan-1960)).
- The UHF and ROHF energy-weighted density has no source in the literature
  consulted; it rests on the MahoQC derivation and the numerical oracles
  ([source fidelity](../verification/gradients.md#source-fidelity)).
- Verification record: [`docs/verification/gradients.md`](../verification/gradients.md#part-b-implementation-record)
  (exact symbolic checks, finite differences of 512-bit SCF energies for
  every component of ten cases, an independent Python energy for H2,
  invariance, mutation checks, precision per type).

<a id="truncated-retained-spaces"></a>
## Truncated retained spaces

### Details

When the SCF drops overlap eigenvectors below `overlap_eigenvalue`, the
energy depends on the nuclei also through the rotation of the retained space.
The `truncation` term accounts for it from the retained and dropped overlap
eigenvectors, recomputed in the working type with the cutoff of the SCF. It
needs the gap between the smallest retained and the largest dropped
eigenvalue: when the gap is below $64e\max(1, s_{\max})$ the retained space
is not resolved in the working precision and the run fails (gap failure)
before any derivative integral is computed. `overlap_gap` and
`overlap_gap_gate` report both numbers; a warning reports a nonzero term.

### Derivation

- Complement term [`GRD-EQ-004`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-004);
  derived from the first-order rotation of the overlap eigenvectors
  [`GRD-EQ-108`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-108)
  and [`GRD-EQ-109`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-109),
  under the gap assumption [`GRD-AS-002`](../derivations/gradients/hartree-fock-gradients.md#grd-as-002);
  canonical orthogonalization [`SCF-EQ-002`](../formulation/scf/hartree-fock.md#scf-eq-002).
- Design: [`docs/design/gradients.md`](../design/gradients.md#gradient)
  (step 4, owner decision D3, clarification B5).

### Basis

- No published source: the term is a MahoQC derivation, recorded as such in
  the [source fidelity](../verification/gradients.md#source-fidelity)
  section; the eigenvector perturbation it uses is standard linear algebra.
  The orthogonalization it differentiates follows Helgaker et al. (2000)
  ([bibliography](../references/bibliography.md#helgaker-jorgensen-olsen-mest)).
- Verification record: [`docs/verification/gradients.md`](../verification/gradients.md#part-b-implementation-record)
  (the exact closed-form check `GRD-TR-004`, the truncated `h4-diffuse` RHF
  and ROHF cases against 512-bit energy differences, the gap failure).

<a id="sum-rules-and-symmetry-covariance"></a>
## Sum rules and symmetry covariance

### Details

Translation invariance gives zero net force. At stationarity the energy
has zero rotational directional derivative (zero net torque) at full rank
or with retained complete solid harmonics, not generally with Cartesian
truncation. A gradient rotates with the molecule; point-group covariance
at a fixed geometry requires an invariant determinant or density. `gradient_diagnostics`
reports the net force, the net torque about the centroid and the symmetry
defect, with warnings and (symmetry enabled) a failure as described under
[Symmetry behaviour](#symmetry-behaviour) and
[Warnings](#warnings-errors-and-exit-status). The gate
$\tau_{\mathrm{sym}}$ is a rounding-level multiple of $e$ times the term
scale, capped at a quarter of the **default** maximum force threshold,
not necessarily below a user threshold; the factor 256 was calibrated in part B (largest measured
force sum 23 $e\,g_{\mathrm{scale}}$, largest defect 7.4 $e\,g_{\mathrm{scale}}$).

### Derivation

- Translational and rotational sum rules [`GRD-EQ-006`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-006),
  derived in [`GRD-EQ-111`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-111).
- Point-group covariance [`GRD-EQ-007`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-007),
  derived in [`GRD-EQ-112`](../derivations/gradients/hartree-fock-gradients.md#grd-eq-112);
  point-group operations [`SYM-EQ-001`](../formulation/symmetry/point-groups.md#sym-eq-001).
- Design: [`docs/design/gradients.md`](../design/gradients.md#symmetry-interaction-proposed)
  (symmetry interaction, [thresholds](../design/gradients.md#thresholds),
  clarifications B6 and B7).

### Basis

- T. Helgaker, P. Jørgensen and J. Olsen (2000), the invariance discussion
  following Eq. (4.2.73) ([bibliography](../references/bibliography.md#helgaker-jorgensen-olsen-mest)).
- The point-group sources of the [Symmetry](symmetry.md#basis) page.
- Verification record: [`docs/verification/gradients.md`](../verification/gradients.md#part-b-implementation-record)
  (per-term and total sum rules, rotation and translation of the molecule,
  covariance of finite, axial and orthogonal groups, calibration of the gate).
