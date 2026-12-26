# `mahoqc-mp2`

Verified at M9

Run a fresh closed-shell RHF or unrestricted UHF calculation and add the
conventional second-order correlation energy. **Read `results.mp2.total`
for the corrected energy.** `results.energy.total` is still the HF energy,
and the densities and orbitals are those of the HF reference.

## Usage

Run `mahoqc-mp2 input.json > result.json` or supply JSON on standard input.
For example, in a writable directory with the installed programs on `PATH`:

```bash
mahoqc-mp2 - > result.json <<'JSON'
{
  "schema": {"name":"mahoqc-input", "version":2},
  "system": {"charge":0, "multiplicity":1, "geometry":{"unit":"bohr", "atoms":[
    {"element":"H", "position":[0,0,0]}, {"element":"H", "position":[0,0,1.4]}]}},
  "method":{"name":"rhf"}, "basis":{"name":"sto-3g"},
  "numerics":{"scalar_type":"binary64"}, "output":{"prefix":"h2"}
}
JSON
```

Here there is one occupied and one virtual orbital per spin. Only opposite
spins contribute. Adding `"mp2":{"frozen_core":1}` freezes both electrons:
the correction is zero and the HF calculation is unchanged.

For a file-based run, copy one of the [M6 samples](../../samples/M000006/README.md)
and run `mahoqc-mp2 input.json > result.json` in that directory. Compare [all-electron water](../../samples/M000006/mp2-water-all/README.md)
with [one frozen pair](../../samples/M000006/mp2-water-frozen/README.md): the HF
total stays fixed while the active counts and correlation change. For
[OH](../../samples/M000006/mp2-oh-uhf/README.md), check `results.symmetry.working_group`
after descent. For [methane](../../samples/M000006/mp2-methane-blocks/README.md),
inspect `results.mp2.blocks` for exclusions in the full tetrahedral group.

<a id="input"></a>
## Input

Use the [SCF input](mahoqc-scf.md#input) with the following restrictions and
two optional controls. No other executable accepts `mp2`.

| Key | Type and default | Values |
| --- | --- | --- |
| `mp2` | object, optional | Omit or use `{}` for both defaults. No scale factors, frozen virtuals, element lists or per-species settings. |
| `mp2.frozen_core` | integer, 0 | Zero through the smaller spin population inclusive. Freeze this many lowest occupied columns **per spin**. UHF spatial cores may differ. |
| `mp2.memory_mib` | integer, 512 | 1 through 8796093022207 MiB. Limits concurrent additional four-index buffers, including MPFR significands, each with one word more than its limbs. That word was missing until 2026-12-24: an MPFR run may now keep its `batch_width`, use a smaller one, or be refused close to the limit (raise the limit). At 256 bits on the measured build a nonzero `peak_payload_bytes` is larger by one eighth for the same width; a smaller width can make it lower than before. If the runs before and after the correction both succeed in the same numerical context, their energies are the same, bit for bit. Binary types are charged as before. Excludes resident AO integrals, SCF storage, matrices, metadata, allocator overhead and backend scratch. Not a process memory limit. No disk spill. |
| `schema.name`, `schema.version` | string, integer, required | `mahoqc-input`, `2` |
| `system.geometry` (`unit`, `atoms` with `element` and `position`, or `file`) | object, required | [Inline atoms or XYZ file](input-document.md#geometry); angstrom unless inline bohr specified |
| `system.charge`, `system.multiplicity` | integers, required | [Valid spin populations](mahoqc-system.md); RHF requires multiplicity 1 |
| `method.name` | string, required | `rhf` or `uhf`, not `mp2` or `rohf` |
| `method.max_iterations` | integer, 200 | At least 2 physical evaluations |
| `method.guess` | object, core | `method.guess.kind` (required string) is `core` without selectors or `restart` with exactly one selector |
| `method.guess.file`, `method.guess.record` | string path or object, no default | Successful version-3 `mahoqc-scf` output or its archived starting data, respectively; see below |
| `basis.name` | string, required unless using shells | [Named basis](mahoqc-integrals.md#the-basis-section) |
| `basis.shells` | array, instead of name | Inline shells with `atom`, `angular_momentum`, `exponents`, `coefficients` |
| `basis.functions` | string, `spherical` | `spherical` or `cartesian`, not `both` |
| `symmetry.enabled` | Boolean, true | False keeps the original geometry and disables spatial exclusions; do not combine with other symmetry keys |
| `symmetry.point_group`, `symmetry.subgroup` | string, string or object, absent | [Request projection](symmetry.md#requested-point-group) or [select a subgroup](symmetry.md#subgroup-selection) by name or `symmetry.subgroup.generators` |
| `symmetry.occupations` | array, automatic filling | [Whole-copy counts](symmetry.md#fixed-occupations) with `species`, `alpha`, `beta` |
| `numerics.scalar_type` | string, required | Real `binary32`, `binary64`, `binary128`, `mpfr` as built |
| `numerics.precision_bits`, `numerics.threads` | integers, 256 and 1 | MPFR only, 256–65536 bits; [backend threads](input-document.md#numerics) as supported |
| `numerics.thresholds.overlap_eigenvalue`, `numerics.thresholds.energy_change`, `numerics.thresholds.orbital_gradient`, `numerics.thresholds.symmetry_distance` | positive finite reals, [SCF defaults by precision](mahoqc-scf.md#input) | Dimensionless, hartree, hartree and bohr respectively. No MP2 threshold inputs: `numerics.thresholds.mp2` is refused. |
| `output.directory`, `output.prefix`, `output.inline_limit` | string, string, nonnegative integer | [Common defaults](input-document.md#output): `.`, input stem (supply on stdin), 1024. Directory must exist. |

### Replay

Follow the [SCF archive contract](mahoqc-scf.md#restart-archive), including
matching geometry, symmetry, occupations, basis and numerical context.
A restart supplies starting occupied spaces only. A file path is relative
to the input directory unless absolute. **An MP2 output is not a restart
file**, even for a second MP2 run. Instead save its `input` as JSON in the
original input directory and run that file. Keep its `output.directory`
with the checksummed `guess_coefficients_spatial` or `guess_coefficients_alpha`
and `guess_coefficients_beta` copies. The original SCF archive can then be
removed. When relocating the echo beside the copies set `output.directory`
to `.`. Keep decimal tokens intact.

| Archive object | Context | Members as in the [SCF table](mahoqc-scf.md#restart-archive) |
| --- | --- | --- |
| `method.guess.record` | `method.guess` | `method`, `symmetry`, `atoms`, `n_alpha`, `n_beta`, `scalar_type`, `basis`, `inline_shells`, `orbitals` |
| `method.guess.record.atoms[i]` | `atoms` | `atomic_number`, `position` |
| `method.guess.record.atoms[i].position` | `position` | Inline `unit`, `shape`, `values` in bohr, optional `complex`; no side-car `file`, `element_type`, `precision_bits`, `byte_order`, `symmetry` or `sha256` |
| `method.guess.record.orbitals.<spin>` | `orbitals.<spin>` | `occupations`, `coefficients` for spatial or alpha and beta blocks |
| `method.guess.record.orbitals.<spin>.coefficients` | `coefficients` | `unit`, `shape`, `file`, `element_type`, `precision_bits`, `complex`, `byte_order`, `symmetry`, `sha256` as applicable; inline `values` refused |
| `method.guess.record.symmetry` | `results.symmetry` | `enabled` only when off; otherwise [SCF symmetry results](mahoqc-scf.md#symmetry-results) and archive context: `detected_group`, `requested_group`, `higher_symmetry_unresolved`, `geometry_used`, `center`, `axes`, `symmetrized_geometry`, `displacements`, `max_displacement`, `working_group`, `working_axes`, `selection`, `species`, `blocks`, `occupations`, `descent`, `constrained`, `detected`, `working` as applicable |

<a id="output"></a>
## Output

Version 3, `provenance.program` = `mahoqc-mp2`. Both controls appear in
`input.mp2` even when omitted. Keep all [SCF results](mahoqc-scf.md#output),
including UHF `spin_squared`, coefficient and density side-cars and any
starting copies. There are no new files, amplitudes or correlated densities.
`results.mp2` is inline:

| Member | Meaning |
| --- | --- |
| `alpha_alpha`, `beta_beta`, `same_spin`, `opposite_spin`, `correlation`, `total` | Hartree quantities: the two like-spin corrections, their sum, mixed-spin correction, sum of all corrections, HF total plus that sum |
| `alpha`, `beta` | Each contains `frozen` (ascending zero-based original occupied column IDs), integer counts `active_occupied`, `active_virtual`, and hartree quantities `gap` (lowest virtual minus highest occupied before freezing) and `freeze_gap` (first active minus last frozen). Null gap where there is no such boundary. |
| `canonical_defect` | Larger spin defect in the physical Fock eigenproblem, hartree |
| `blocks` | Integer `candidates`, `forbidden`, `transformed` count distinct ordered spatial species tuples before masking, excluded and kept, including exchange, without repeats for spins or batches. `batch_width` counts first-hole columns and `peak_payload_bytes` is the planned peak in bytes. Both are zero without work. |

With work, off and C1 give counts 1, 0, 1. With no eligible doubles all
three counts vanish; if all are forbidden only the last vanishes.
Top-level `thresholds` adds these working-type values to the SCF thresholds:

- `mp2_energy_change`, `mp2_orbital_gradient`: stricter of requested and
  default SCF bounds; `mp2_resolution`, `mp2_gap`, `mp2_denominator`:
  resolution floor, required separation and twice that separation, all in
  hartree. The last is null if no denominator was evaluated.
- `mp2_metric`, `mp2_frame`, `mp2_leakage`, `mp2_character_factor`:
  dimensionless orthonormality, off-species, reconstruction and character
  bounds. The first and the third grow with the condition number of a
  [nearly dependent basis](mahoqc-scf.md#nearly-dependent-bases). Frame and leakage are null off; character factor is null without
  a finite-group mask evaluation.

<a id="warnings-errors-and-exit-status"></a>
## Warnings, errors and exit status

Exit 0 on success, 1 on [error](outputs.md#error-documents). The
[SCF warnings and errors](mahoqc-scf.md#warnings-errors-and-exit-status)
still apply. There are no new warnings. Common envelope validation rejects
a non-object `mp2` as `invalid_input` at `mp2` before method selection.
Unknown names and options are `invalid_input` at the offending path. ROHF
and unavailable types are `unsupported` at `method.name` and
`numerics.scalar_type` respectively. Invalid members of the `mp2` object
or a count outside the population bound give `invalid_input` at the
offending member after method and guess syntax, symmetry, basis and
integrals, but before loading the guess.
Incompatible or unreadable guesses fail at `method.guess.file` or
`method.guess.record` (`invalid_input` or `io_failure`). SCF exhaustion is
`not_converged`. Only after convergence can a split multiplet or unresolved
core cut fail at `mp2.frozen_core`. Insufficient room for one column fails
at `mp2.memory_mib`. Both are `invalid_input`.

An unrepresentable tensor extent is `unsupported`. Insufficient achieved
convergence, metric or symmetry failures in MP2, inverted or unresolved
reference gaps, denominator or arithmetic failures are `numerical_failure`.
`MP2 alpha metric` or `beta metric`: the orbitals miss the limit `mp2_metric` of a
[nearly dependent basis](mahoqc-scf.md#nearly-dependent-bases), where the remedies are. `the overlap spectrum gives no metric limit in this scalar type`: the same, beyond any test.
With symmetry on, each followed by `defect=... gate=...`: `MP2 occupied projector`, `frozen projector`, `active projector`, `virtual projector`: the space is not invariant
under the group; this limit also grows with the condition number, but is not in `thresholds`. `MP2 slice reconstruction`: the orbitals are not recovered within `mp2_leakage`.
`MP2 off-species leakage`: parts outside the species exceed `mp2_frame`, which does not grow.
Unexpected allocation or internal mapping failures are `internal_error`.
These errors and nonconvergence have null location. Calculation failures
publish no results or success files. A late `io_failure` at `output.directory`
can leave [complete individual files](outputs.md#side-car-files).

<a id="conventional-mp2"></a>
## Conventional MP2

### Details

The calculation uses the final SCF group and retained orbitals, without a
second descent or change to the occupied spaces. A requested C1 still uses
SCF projection and checks. Freezing excludes holes only. Check the measured
gaps even for fixed occupations. Passing the checks does not certify HF
stability, spin purity or convergence of the perturbation series.

### Derivation

The [projected response](../derivations/mp2/mp2.md#mp2-eq-103) reduces to
[`MP2-EQ-106`](../derivations/mp2/mp2.md#mp2-eq-106) and the spin decomposition
[`MP2-EQ-107`](../derivations/mp2/mp2.md#mp2-eq-107). See
[`MP2-EQ-004`](../formulation/mp2/mp2.md#mp2-eq-004),
[`MP2-EQ-005`](../formulation/mp2/mp2.md#mp2-eq-005),
[`MP2-EQ-007`](../formulation/mp2/mp2.md#mp2-eq-007), the
[mask](../formulation/mp2/mp2.md#mp2-eq-008) and [design and gates](../design/mp2.md#gates).

### Basis

[Binkley and Pople (1975)](../references/bibliography.md#binkley-pople-1975),
DOI 10.1002/qua.560090204; [Pople, Binkley and Seeger (1976)](../references/bibliography.md#pople-binkley-seeger-1976),
DOI 10.1002/qua.560100802. See the [verification and source limits](../verification/mp2.md),
[regression cases](../../regressions/M000006/README.md) and
[external comparison](../verification/mp2.md#external-mp2).
