# `mahoqc-nddo`

Verified at M14, part E (MNDO, AM1 and PM3 only)

`mahoqc-nddo` calculates a restricted (RHF) or unrestricted (UHF) valence
SCF energy at a fixed geometry. The numbers come from the papers; MahoQC is
independent of MOPAC. No source code or parameter files of that program were
used. There are no gradients, geometry optimization, ROHF, half-electron SCF,
or complex orbitals. Point-group symmetry is off; symmetry detection for
Slater shells has not been examined in this step.

```bash
mahoqc-nddo input.json > result.json
mahoqc-nddo --version
```

`-` reads [standard input](input-document.md#invocation); give `output.prefix`
in that case. Save `result.json` in the input directory to keep its side-car
paths relative to the right place. See the [samples](../../samples/M000014/README.md)
and [regression cases](../../regressions/M000014/README.md).

<a id="input"></a>
## Input

The common [input document](input-document.md) applies:

- `schema` gives `schema.name` (`mahoqc-input`) and `schema.version` (2).
- `system.geometry` is inline (`system.geometry.unit`, default `angstrom`, and
  `system.geometry.atoms` with `system.geometry.atoms[i].element` and
  `system.geometry.atoms[i].position`) or specifies `system.geometry.file`
  (XYZ). Supply integer `system.charge` and positive integer `system.multiplicity`.
  The reference must fit the *valence* electrons and functions. Each atom has
  an s function and, except H, three p functions.
- `numerics` gives `numerics.scalar_type`, required, `numerics.precision_bits`
  for MPFR (256 by default), `numerics.threads` (1), and optional
  `numerics.thresholds` (below).
- `output` is optional: see [`output.directory`, `output.prefix` and
  `output.inline_limit`](input-document.md#output).
- `method` is required; `symmetry` is optional. No `basis` input is allowed,
  including `basis.name`, `basis.functions`, `basis.shells`, or the shell
  members `basis.shells[i].atom`, `basis.shells[i].angular_momentum`,
  `basis.shells[i].exponents` and `basis.shells[i].coefficients`.

| Key | Type and allowed values | Default |
| --- | --- | --- |
| `method.name` | String: `mndo`, `am1`, `pm3`; `pm6` is known but not yet available | Required |
| `method.reference` | String: `rhf` (singlets only), `uhf` | `rhf` for multiplicity 1; otherwise required |
| `method.max_iterations` | Integer at least 2, cap for each start separately | 200 |
| `method.guess` | String: `all`, `core`, `atoms`, `shifted`; or a restart object below | `all` |
| `method.guess.kind` | String: `restart` in a restart object | Required in that object |
| `method.guess.file` | String: file name of a previous successful output, absolute or relative to this input | One of `file` or `record` required for restart |
| `method.guess.record` | Object: restart metadata and side-car descriptors as archived by the program | One of `file` or `record` required for restart |
| `numerics.thresholds.energy_change` | Positive finite real, absolute change of total energy | $16e^{4/5}$ |
| `numerics.thresholds.orbital_gradient` | Positive finite real, largest absolute orbital residual | $8e^{3/4}$ |
| `symmetry.enabled` | Boolean, only `false` accepted; no other symmetry keys | `false` |
| `basis` | Refused: the parameter set fixes the basis | Absent |

Here $e=2^{1-p}$ is the spacing at one for the working precision $p$; see the
[SCF thresholds](mahoqc-scf.md#input). The two thresholds use the hartree of
MNDO1977, not the slightly different CODATA2022 hartree used in the results.

| Method | Supported elements |
| --- | --- |
| MNDO | H, B, C, N, O, F |
| AM1 | H, C, N, O |
| PM3 | H, C, N, O, F, Al, Si, P, S, Cl, Br, I |

The parameter directory defaults to `share/mahoqc/nddo` in the same build or
installation as the executable (`share` is the configured data directory).
`MAHOQC_NDDO_DATA_DIR`, if set, must be an absolute path to the directory
containing the method subdirectories. The data file must match the SHA-256
stated in its accompanying provenance record. A bad override does not fall
back to the default directory.

### Starts and restart

`core` starts from the core Hamiltonian eigenvectors. `atoms` diagonalizes a
Fock matrix made from free-atom densities. `shifted` perturbs that matrix and
lowers occupied levels for some steps before switching to ordinary SCF. Of
all successful starts, the first in that order within ten `energy_change`
thresholds of the lowest is chosen. Other SCF errors stop the calculation.

No warning is **not** proof of the lowest solution, especially for stretched
or highly symmetric molecules. The disturbance depends on the order of atoms
and on the orientation. Both spins get the same disturbance; equal-spin-count
UHF does not search for broken spin symmetry. For example, for linear N4 in
AM1 with `binary64` and z coordinates 0, 1.65, 3.3 and 4.949999999999999 Å
(x and y zero), exchanging the middle two atoms in the input gave a solution
9.8 kcal/mol lower; the original run gave no warning. Along x, both orders
found the lower solution. See the [review examples](../verification/nddo.md#review-2-examples).
Try another atom order, a different `guess`, or a restart from a nearby geometry or known branch.

[U-07](../../UNDECIDABLES.md) records that in the fixture PM3 AlN ends about
40.8 kcal/mol above the lowest known solution, with a warning about differing
solutions. The published PM3 heats of AlF, AlCl, AlH and Al+ belong to higher
self-consistent solutions.

Set `method.guess` to `{"kind":"restart","file":"result.json"}` to run one
start using the occupied columns of an earlier successful version-3
`mahoqc-nddo` result. Method, parameter SHA-256, element order, charge,
multiplicity and reference must agree; positions can change. Use the same
scalar type and precision, and keep the earlier output's coefficient side-cars.
The occupied columns must be finite and pass the SCF orthonormality check in
an identity metric. MahoQC refuses a bad restart; it never repairs the columns
or falls back to another start. On success it saves local copies of the
starting coefficient files, `guess_coefficients_spatial` or
`guess_coefficients_alpha` and `guess_coefficients_beta`, with the usual prefix
and extensions. The `input` echo replaces `file` with a self-contained
restart `record`. Its fields are `method.guess.record.method`,
`method.guess.record.sha256`, `method.guess.record.elements` (symbols in
order), `method.guess.record.charge`, `method.guess.record.multiplicity`,
`method.guess.record.reference` and `method.guess.record.orbitals`.
Each block has `method.guess.record.orbitals.<block>.occupations` and
`method.guess.record.orbitals.<block>.coefficients`. Coefficients must use a
[side-car descriptor](../design/side-car-format.md#reading), not inline values.
Replay uses the copies in `output.directory`.

<a id="output"></a>
## Output

The [common output envelope](outputs.md) applies. On success `input` echoes
validated options including defaults, `thresholds` gives both effective
stopping limits, and `warnings` at the top level contains any of the messages
below. `provenance.constants_set` is `CODATA2022`; `method_constants_set` is
`MNDO1977` in a run that loaded a parameter set. `provenance.data_files` records
that verified file (`kind: "nddo_parameters"`), and `run.data_directory`
records how its directory was found.

| Member of `results` | Content |
| --- | --- |
| `energy` | `total`, `electronic`, `core_repulsion` in hartree; `total_electronvolt` in `electronvolt` |
| `heat_of_formation`, `heat_of_formation_kilocalorie_per_mole` | Heat in hartree and `kilocalorie_per_mole`, respectively; both `null` if any atomic heat is missing |
| `heat_of_formation_note` | Present only for a missing heat; names the elements without verified atomic heats |
| `starts` | One row per attempted start: `name`, `converged`, `selected`, `total_energy` (hartree or `null` on failure), `iterations` (including `shifted_steps`), `shifted_steps`, `ambiguous` (first diagonalization), and `message` only for failure |
| `iterations` | Selected start's ordinary SCF history (excluding shifted steps): `iteration`, `total_energy`, `energy_change` (null in row 1), `max_residual`, `diis_vectors`, `diis_evicted`, `diis_pruned`. Energy quantities including the residual are in CODATA2022 hartree |
| `orbitals` | `spatial` for RHF or `alpha` and `beta` for UHF, each with inline `energies` (hartree, shape `[K]`), `occupations` (0 or 2 for RHF, 0 or 1 for UHF), `labels` (null) and a dimensionless `[K,K]` `coefficients` side-car. Rows are AO functions (`s`, then `px`, `py`, `pz` where present, in atom order); columns are orbitals |
| `densities` | Dimensionless `[K,K]` side-cars: `total` and, for UHF, `alpha` and `beta`, even for a spin block without electrons |
| `electron_counts` | Valence counts `n_alpha`, `n_beta` |
| `spin_squared` | UHF only, dimensionless |
| `atoms` | In input order: `core_charge` (integer), `population` (sum of diagonal total density entries), `net_charge` (core charge minus population), in elementary-charge units |
| `parameter_set` | `name`, `file` (relative to data directory), `sha256`, `reference` (bibliography ID of the main parameter paper) |
| `inferred_rules` | Array of `{id, kind, message}` for applicable rules below, or `[]` |

Here `K` is the number of Slater functions. Coefficients and densities are
always [side-cars](outputs.md#side-car-files): names use `coefficients_spatial`,
`coefficients_alpha`, `coefficients_beta`, `density_total`, `density_alpha`,
`density_beta`, as applicable. They have the chosen prefix, and `.bin` for the
binary types or `.txt` for MPFR. `output.inline_limit` does not change these
fixed choices of inline or side-car storage.

The heat adds the tabulated atomic heats to the molecular total energy less
the method's isolated-atom electronic energies. The latter are evaluated at
the ground configurations, not obtained by running atomic SCF. The atomic
heat values and their individual sources are in the verified
[MNDO](../../modules/nddo/data/mndo/README.md),
[AM1](../../modules/nddo/data/am1/README.md) and
[PM3](../../modules/nddo/data/pm3/README.md) sets. All currently shipped
supported elements have such values. PM3 uses 79.5 and 108.4 kcal/mol for
Al and Si; P, S, Cl, Br and I use 75.57, 66.40, 28.99, 26.74 and 25.52
kcal/mol, respectively. These are atomic values, not heats of molecules.
Published heats of open shells often
belong to another treatment, the half-electron energy (U-04); UHF heats need
not agree with them.

| Rule from [`UNDECIDABLES.md`](../../UNDECIDABLES.md) | When reported and what it means |
| --- | --- |
| U-01 | PM3 with Cl: the lower limit of 0.1 eV in the quadrupole condition (`inferred`) |
| U-02 | MNDO with O: the oxygen s parameter is −99.644309 eV (`inferred`) |
| U-03 | AM1 with N–H or O–H pairs: keep the special MNDO core form (`inferred`) |
| U-05 | PM3 with Al, Si, P, S, Cl, Br or I having a verified heat: accepted atomic heats, one decimal for Al and Si, two for P, S, Cl, Br and I (`choice`) |
| U-13 | Always for AM1 and PM3: MNDO1977 conversion factors for AM1 (`inferred`); PM3 prints 27.21 eV but leaves the length conversion open, so MahoQC uses the MNDO1977 length (`choice`) |
| U-23 | AM1 or PM3 using Gaussian core terms: core-charge product divided by Å distance, in eV (`inferred`) |

U-25 remains unexplained: some printed PM3 heats (SF4 and vinyl radical) and
some oxygen-containing AM1 radicals from 1985 are not matched. U-28 is the
unexplained PM3 heat of HCCOH; the published comparison for MNDO and AM1 also
differs. None of these discrepancies is patched in the calculation.

<a id="warnings-errors-and-exit-status"></a>
## Warnings, errors and exit status

- Different converged starts: the warning lists the energies of all that
  converged. The lowest is used up to the tie tolerance.
- A start hit the iteration cap but another converged: a warning names each
  failed start and gives its convergence message. In that warning, the failed
  start's `message`, and the error when no start converges, the energy change
  and residual are in MNDO1977 hartree, unlike the CODATA2022 history values.
- An atomic start had a tie at the occupied boundary: a warning says the
  eigensolver chose; it says nothing about ties later in the calculation.

Exit status is 0 on success (including warnings), 1 on error. Standard output
is a JSON document except for `--version` given alone.

| Condition | Error kind and location |
| --- | --- |
| Unknown or invalid inputs, forbidden basis, bad guess or thresholds | `invalid_input` at the offending key; see also [common errors](input-document.md#errors-common-to-all-executables) |
| PM6 is not available yet | `unsupported` at `method.name` |
| Element absent from the parameter set, including elements that need later d shells | `unsupported` at `system.geometry.atoms[i].element` (zero-based) or at `system.geometry.file` for XYZ. The message lists the atom and supported elements and, for XYZ, the file name, line and column |
| Symmetry requested | `unsupported` at `symmetry.enabled` |
| Squared distance in Å is below the smallest normal number or is not finite, or four times the squared distance in method bohr is not finite | `invalid_input` at `system.geometry`, with both atoms for the pair-range check |
| Charge or multiplicity incompatible with valence counts, capacity, or reference | `invalid_input` at `system.charge` or `system.multiplicity` |
| Restart missing, corrupt or incompatible, including a failed metric test | `invalid_input` at `method.guess` |
| No start converged | `not_converged`, with last start's convergence reason |
| Parameter data missing, malformed or mismatched SHA-256 | `io_failure` at `method.name` |
| Output directory or side-car write fails | `io_failure` at `output.directory` |

All enabled real types work. Use `binary32` only for small molecules: at a
total energy of 1000 eV its spacing is about $6\times10^{-5}$ eV. The wider
types expose arithmetic rounding, not better parameters (which have only
six or seven digits). Very small or large separations can be refused in one
type and not in another.

## NDDO energies and heats of formation

### Details

The fixed-geometry energy uses only the valence electrons in an orthonormal
Slater basis. The model uses Slater overlaps in its resonance terms, not as a
metric of the SCF. The [output](#output) distinguishes the electronic and
core contributions, and the heat is available only with verified atomic heats.

### Derivation

[Design](../design/nddo.md#program) and definitions: Slater overlap
[`STO-EQ-003`](../formulation/nddo/slater-overlap.md#sto-eq-003), multipole
integrals [`NDI-EQ-001`](../formulation/nddo/two-center-integrals.md#ndi-eq-001),
RHF/UHF Fock matrices [`NDO-EQ-005`](../formulation/nddo/nddo.md#ndo-eq-005)
and [`NDO-EQ-006`](../formulation/nddo/nddo.md#ndo-eq-006), energy
[`NDO-EQ-007`](../formulation/nddo/nddo.md#ndo-eq-007), valence counts
[`NDO-EQ-009`](../formulation/nddo/nddo.md#ndo-eq-009), heat
[`NDO-EQ-012`](../formulation/nddo/nddo.md#ndo-eq-012), core terms
[`MND-EQ-001`](../formulation/nddo/mndo-am1-pm3.md#mnd-eq-001) and
[`MND-EQ-002`](../formulation/nddo/mndo-am1-pm3.md#mnd-eq-002), and the
shift [`SCF-EQ-051`](../formulation/scf/hartree-fock.md#scf-eq-051).
See the derivations of [overlap](../derivations/nddo/slater-overlap.md#sto-eq-110),
[two-center interactions](../derivations/nddo/two-center-integrals.md#ndi-eq-103),
[Fock and energy](../derivations/nddo/nddo.md#ndo-eq-102),
[one-center and core terms](../derivations/nddo/mndo-am1-pm3.md#mnd-eq-106),
and [level lowering](../derivations/scf/hartree-fock.md#scf-eq-151).

### Basis

- MNDO: [Dewar and Thiel (1977), `10.1021/ja00457a004`](../references/bibliography.md#dewar-thiel-1977a)
  and [Dewar and Thiel (1977), `10.1007/BF00548085`](../references/bibliography.md#dewar-thiel-1977b).
- AM1: [Dewar, Zoebisch, Healy and Stewart (1985), `10.1021/ja00299a024`](../references/bibliography.md#dewar-1985).
  One-center data for MNDO and AM1: [Bingham, Dewar and Lo (1975), `10.1021/ja00839a001`](../references/bibliography.md#bingham-1975).
- PM3: [Stewart (1989), `10.1002/jcc.540100208`](../references/bibliography.md#stewart-1989)
  and [Stewart (1989), `10.1002/jcc.540100209`](../references/bibliography.md#stewart-1989-ii).
  Some atomic heats: supplement to [Stewart (2007), `10.1007/s00894-007-0233-4`](../references/bibliography.md#stewart-2007).
- [Verification](../verification/nddo.md#program-results) separates tests of
  the numerical library, executable contract, and comparisons with print.
