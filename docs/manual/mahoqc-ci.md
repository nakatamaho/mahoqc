# `mahoqc-ci`

Verified at M7

Run `mahoqc-ci input.json > result.json` or use `-` for stdin. Start with a
[restricted SCF input](mahoqc-scf.md#input) and add `"ci":{"method":"fci"}`
for a small full-CI calculation. **Read `results.ci.roots` for CI energies.**
`results.energy.total`, densities and orbital files still describe HF.
See the [worked inputs](../../samples/M000007/README.md) and the
[regression cases](../../regressions/M000007/README.md).

<a id="input"></a>
## Input

The [common document](input-document.md) plus a required `ci` object.
Names are case sensitive. The [SCF precision limits](precision.md) apply,
including at most 58 atoms in binary32. No other calculation accepts this section.

| Key | Type, default and limits |
| --- | --- |
| `ci.method` | Required string: `cis`, `cisd`, `casci` or `fci`. |
| `ci.multiplicity` | Integer, defaults to `system.multiplicity`. Target twice total spin plus one, from one through active electron count plus one, with attainable spin parity. |
| `ci.twice_ms` | Integer, defaults to `ci.multiplicity` minus one. Twice the spin projection, from minus twice the target spin to plus twice that spin in steps of two. |
| `ci.species` | String: one blocking label, or `all`. Default `all` for CIS, otherwise the reference label (product of open orbital labels). Try `all` when changing spin. |
| `ci.roots` | Positive integer, 1. Per label, not a global cap. An explicit label must supply that many states of the target spin; `all` returns up to this many from each, including zero from empty blocks. |
| `ci.frozen_core` | Integer, 0 through the number of closed orbitals, default 0. Freeze that many lowest closed pairs. Forbidden for CASCI. |
| `ci.active_electrons`, `ci.active_orbitals` | Integers, required only for CASCI and forbidden otherwise. The omitted electrons must form whole closed pairs. Keep every remaining occupied orbital including all open orbitals; fill the requested size with the lowest available virtuals. No explicit lists. |
| `ci.solver` | String, `auto` (dense up to 1024 determinants per block for binary32/64, 256 for binary128/MPFR; Davidson above), `dense` or `davidson`. |
| `ci.max_iterations` | Positive integer, 100, Davidson only. |
| `ci.memory_mib` | Integer, 1024, range 1–8796093022207 MiB. See [memory](#memory). |
| `ci.leading_determinants` | Nonnegative integer, 5. Return at most this many per root; zero disables the list. |
| `ci.write_integrals` | Boolean, false. Write both [active arrays](#output) for [FCIDUMP](mahoqc-fcidump.md). |
| `numerics.thresholds.ci_residual`, `numerics.thresholds.ci_energy_change` | Finite reals in hartree, at least working epsilon $e$. Defaults $8e^{3/4}$ for final residual norms and $16e^{4/5}$ for Davidson Ritz changes. No `numerics.thresholds.ci` object. |

### Reference and replay

Use the [SCF options and defaults](mahoqc-scf.md#input) with these restrictions:

| Key | Meaning |
| --- | --- |
| `schema.name`, `schema.version` | Required string `mahoqc-input` and integer 2. |
| `system.geometry`, `system.charge`, `system.multiplicity` | Required integer charge and multiplicity and geometry object (`file` for XYZ or `atoms` with `element` and `position`, `unit` angstrom by default or bohr). The multiplicity here is for HF. |
| `method.name`, `method.max_iterations` | Required string `rhf` (singlet) or `rohf`; integer at least 2, default 200. |
| `method.guess` | Object, default core. `method.guess.kind` string `core` or `restart`; for restart supply exactly one of `method.guess.file` (successful version-3 `mahoqc-scf` output path) and `method.guess.record` (archived object). |
| `basis.shells`, `basis.name`, `basis.functions` | [Named basis](mahoqc-integrals.md#the-basis-section) string or array of shells (`atom`, `angular_momentum`, `exponents`, `coefficients`); function string `spherical` (default) or `cartesian`. |
| `symmetry.enabled`, `symmetry.point_group`, `symmetry.subgroup` | Boolean true; optional group string, subgroup name or object with `symmetry.subgroup.generators`. With false omit the rest. See [symmetry](symmetry.md). |
| `symmetry.occupations` | Optional whole-copy array with `species`, `alpha`, `beta`; otherwise automatic. |
| `numerics.scalar_type`, `numerics.precision_bits`, `numerics.threads` | Required real type string `binary32`, `binary64`, `binary128` or `mpfr` as built. MPFR only: integer 256–65536 bits, default 256. Thread count integer, default 1, subject to backend support. |
| `numerics.thresholds.overlap_eigenvalue`, `numerics.thresholds.energy_change`, `numerics.thresholds.orbital_gradient`, `numerics.thresholds.symmetry_distance` | Positive finite reals, [SCF defaults](mahoqc-scf.md#input), respectively dimensionless, hartree, hartree and bohr. |
| `output.directory`, `output.prefix`, `output.inline_limit` | Existing directory string (`.`), plain filename string (input stem; supply on stdin), nonnegative integer (1024). |

A restart is only a guess. CI always runs HF again. Replay by saving `input`
with decimal tokens intact in the input directory and keeping the archived
starting coefficients under `output.directory`; no original SCF file is then
needed. The CI result itself is **not** a restart file. Use the
[SCF archive contract](mahoqc-scf.md#restart-archive) without editing:

| Archive path | Members |
| --- | --- |
| `method.guess` archive (`method.guess.record`) | `method`, `symmetry`, `atoms`, `n_alpha`, `n_beta`, `scalar_type`, `basis`, `inline_shells`, `orbitals` |
| `atoms` | `atomic_number`, `position` |
| `position` | Inline `unit`, `shape`, `values`, optional `complex`; not `file`, `element_type`, `precision_bits`, `byte_order`, `symmetry`, `sha256` |
| `orbitals.<spin>` | `occupations`, `coefficients` (spatial for restricted references) |
| `coefficients` | `unit`, `shape`, `file`, `element_type`, `precision_bits`, `complex`, `byte_order`, `symmetry`, `sha256` as applicable; no inline `values` |
| Archived `results.symmetry` | `enabled` only if off; otherwise also `detected_group`, `requested_group`, `higher_symmetry_unresolved`, `geometry_used`, `center`, `axes`, `symmetrized_geometry`, `displacements`, `max_displacement`, `working_group`, `working_axes`, `selection`, `species`, `blocks`, `occupations`, `descent`, `constrained`, `detected`, `working` as applicable |

## Spin-selected configuration interaction

### Details

The calculation fixes the spin projection and selects by **total spin**.
Different projections of a multiplet are not separate roots. CASCI and FCI
include all allowed occupations in their respective active sets. Every
internal closed or virtual cut must keep whole levels with a resolved gap.

For CIS and CISD the excitation level is the larger of the number of holes
in the active closed class and the number of electrons in the virtual class.
Keep **all** arrangements in each admitted sector. CISD keeps levels 0–2.
CIS keeps level 1 at the reference spin and levels 0 and 1 at other spins:
it excludes the reference multiplet, not other spins at level 0. For RHF
these are ordinary CIS and CISD. For ROHF the output says, respectively:

- The class-sector space contains the determinant ROHF CIS space and further determinants; see the manual.
- The class-sector space contains the determinant ROHF CISD space and further determinants; see the manual.

These spin-complete spaces are not replacement-rank truncations. Even CIS
allows recoupling of open spins. With two or more open orbitals it also
admits rearrangements among open orbitals beyond the configuration-level
spin completion of singles. It contains and exceeds the restricted open-shell
CIS of Maurice and Head-Gordon; do not identify the two excitation spectra.

### Derivation

See the [design](../design/ci.md#executable-contract), inactive folding and
active Hamiltonian [CI-EQ-002](../formulation/ci/ci.md#ci-eq-002) and
[CI-EQ-003](../formulation/ci/ci.md#ci-eq-003), spaces
[CI-EQ-004](../formulation/ci/ci.md#ci-eq-004) and comparison
[CI-EQ-110](../derivations/ci/ci.md#ci-eq-110), spin counts
[SPN-EQ-002](../formulation/ci/ci.md#spn-eq-002), root selection
[CI-EQ-005](../formulation/ci/ci.md#ci-eq-005), joint resolution
[CI-EQ-006](../formulation/ci/ci.md#ci-eq-006), preconditioning
[DAV-EQ-103](../derivations/ci/ci.md#dav-eq-103), and angular values and
acceptance [CI-EQ-011](../formulation/ci/ci.md#ci-eq-011)–[CI-EQ-013](../formulation/ci/ci.md#ci-eq-013)
from [CI-EQ-117](../derivations/ci/ci.md#ci-eq-117).

### Basis

[Helgaker, Jørgensen and Olsen (2000)](../references/bibliography.md#helgaker-jorgensen-olsen-mest), DOI `10.1002/9781119019572`;
[Roos, Taylor and Siegbahn (1980)](../references/bibliography.md#roos-taylor-siegbahn-1980), DOI `10.1016/0301-0104(80)80045-0` (active space only, no orbital optimization);
[Knowles and Handy (1984)](../references/bibliography.md#knowles-handy-1984), DOI `10.1016/0009-2614(84)85513-X`;
[Knowles and Handy (1989)](../references/bibliography.md#knowles-1989), DOI `10.1016/0010-4655(89)90033-7`;
[Olsen et al. (1988)](../references/bibliography.md#olsen-1988), DOI `10.1063/1.455063`;
[Davidson (1975)](../references/bibliography.md#davidson-1975), DOI `10.1016/0021-9991(75)90065-0`;
for comparison [Maurice and Head-Gordon (1995)](../references/bibliography.md#maurice-head-gordon-1995), DOI `10.1002/qua.560560840`.
See the [verification record](../verification/ci.md).

<a id="output"></a>
## Output

Version 3 retains the [HF output](mahoqc-scf.md#output). In `results.ci`,
energies, shifts, widths and residuals are quantities in hartree. Indices
are zero based. Read the following members:

| Member | Interpretation |
| --- | --- |
| `method`, `multiplicity`, `twice_ms` | CI model and selected spin controls. |
| `space` | `levels` as above, `reference_multiplet_excluded` true only for CIS, `equals_determinant_truncation` true for RHF and false for ROHF truncations, `note` as above or null. Levels and equivalence are null for CASCI/FCI. |
| `blocking` | `parent` final HF group, `group` largest commuting sign subgroup, `generators` parent operation indices (frame signs for continuous groups), `labels` catalogue with `label`, XOR `code` and generator `characters` (minus sign sets the corresponding bit). |
| `orbitals` | `inactive` source IDs, `secondary` count, `active_electrons`, and `active` in closed, open, virtual order. Each has source slot `id`, `class`, blocking `label`, `level` index and orbital `energy`. Rotations within a level can change the orbital at a slot. |
| `core_energy`, `reference_energy` | Nuclear plus inactive contribution; HF total. |
| `blocks` | Per requested `label`: `determinants`, spatial `configurations`, `spin_states`, returned `roots` count and underlying `alpha_strings`, `beta_strings` counts before block filtering. |
| `solver` | Per solved `label`: `kind`, `iterations`, Hamiltonian `applications`, `largest_subspace`, `shift` and local `cluster` width. The `shift` is the lowest spin-averaged diagonal element of the block; both solvers subtract it while they work and add it back to the energies, so that residuals are not limited by rounding of the total energy ([design](../design/ci.md#dense-shift)). |
| `angular_route` | Null or `operator`, `axes` in the parent frame, generator scale `omega` and largest check `defect` (dimensionless). |
| `roots` | Catalogue order, increasing energy within each label. Each has blocking `label`, total `energy`, `relative_energy` from HF (not from the CI ground state), dimensionless `spin_squared` expectation, assigned `spin`, `residual` norm, `full_group_label`, `angular_momentum`, and `leading`. The energy of a dense root is fitted to the same computed image as its `residual`, so the norm does not show rounding along the vector; in binary32 the energy can be off by more than the residual ([measurements](../verification/ci.md#dense-backend-fix)). |
| `roots[].leading` | Largest absolute coefficients first. Each signed `coefficient` accompanies `occupation` in active order: `2` doubly occupied, `a` alpha, `b` beta, `0` empty. Largest magnitude positive, lowest index breaks ties. Degenerate vectors need not be unique. |

`thresholds` adds `ci_residual`, `ci_energy_change`, maximum local `ci_cluster`,
orbital `ci_resolution` and cut `ci_gap` (hartree), `ci_metric`, `ci_spin_squared`,
`ci_angular` and `ci_generator` (dimensionless; last two null without the route).
See [threshold definitions](../design/ci.md#thresholds).

Only with `write_integrals` does `results.ci_integrals` appear: `one_body`
(inactive Fock, square) and `two_body` (chemist order, rank four), all axes
active, first index fastest, unpacked in hartree. These are always
[side-cars](outputs.md) with quantity names `ci_one_body` and `ci_two_body`.
No CI vectors or correlated densities are written.

### Reading labels

`full_group_label` refers to the **working** parent, not necessarily the
detected group. With symmetry off or equal groups it is the blocking label.
For other finite parents request `all`. A cluster gets a name only if every
block is exhausted (including empty blocks) or has evidence excluding missing
members beyond the cluster width, and exactly one parent species and no sum
of species restricts to the observed labels. Dense can use the first omitted
matching energy; capped Davidson has only the last returned energy. Unknown
coverage, ambiguity or insufficient scope gives null, not a guessed name.
Most degenerate patterns, including cubic E and T, remain unresolved.

`angular_momentum` is null except for final C∞v, D∞h and O(3). On these
routes even one requested label suffices. A requested finite subgroup,
symmetry off or descent on partial filling loses this route. A ²Π radical
can split the π pair on filling, as can an atom with a partially filled p
shell. Where appropriate use a whole-multiplet reference such as high-spin
ROHF with all three p orbitals singly occupied, then select the desired CI spin.

- `operator: lambda_squared`: `value` estimates the squared axial quantum
  number. `quantum_number` gives its nonnegative integer root. Names are
  `sigma`, `pi`, `delta`, `phi`, then `m4`, `m5`, etc.; D∞h adds `_g` or
  `_u`. Sigma adds the mirror sign last, for example `sigma_u+`.
- `operator: l_squared`: `value` estimates $\mathcal L(\mathcal L+1)$;
  `quantum_number` gives $\mathcal L$. Names `S`, `P`, `D`, `F`, `G`, `H`,
  `I`, `K`, then `L8`, etc. always carry parity, for example `S_u`.

Values are in atomic units of squared angular momentum. They survive a cut
nonsingleton cluster, insufficient integer resolution or failed angular
eigenvector residual test; both number and name then become null. Spin is
separate. Increasing `roots` can complete a cut cluster.

<a id="memory"></a>
## Memory

The additional payload limit covers transformation buffers, simultaneous
unique and dense integrals at expansion, retained one- and two-electron
arrays, strings, replacement tables including angular images, solver vectors
and products, dense matrix or Davidson subspace, returned columns, energies
and residuals, and angular work vectors. Dense work includes determinant-length
energies, ranking indices, work and spin image. Angular resolution retains
results but reuses the solver scratch allowance (clarified in implementation (M7 part F)). Equal spin spaces share tables. MPFR includes significands.
It is not an RSS limit: HF/AO storage, orbital preparation, metadata, small
work arrays, cluster and backend scratch, allocator overhead and JSON are
not bounded. No disk fallback. Reduce the active space or use Davidson if
the dense matrix is the limiting allocation.

<a id="warnings-and-errors"></a>
## Warnings and errors

[SCF warnings and errors](mahoqc-scf.md) apply. No extra warning for a null
label or a short `all` block. Exit 0 on success, 1 on error, no partial
`results`. Bad keys, types, parity, projections, cuts, labels, root requests
or excess payload are `invalid_input` at the relevant key. Split or unresolved
cuts point to `ci.frozen_core`, `ci.active_electrons` or `ci.active_orbitals`.
UHF and unavailable or complex types are `unsupported` at `method.name` or
`numerics.scalar_type`; unrepresentable counts are `unsupported` without a
location. Iteration exhaustion is `not_converged`. Loose HF convergence can
still fail the stricter reference check. Reference, adaptation, generator,
spin, energy residual, stagnation, angular character inconsistency or arithmetic
failures are `numerical_failure`; impossible mappings are `internal_error`.
Recognized complex names are `complex`, `complex64`, `complex128`,
`complex_binary32`, `complex_binary64`, `complex_binary128` and `complex_mpfr`;
unknown names are `invalid_input` at `numerics.scalar_type`. A CI contraction
range failure reports the slot, column and AO when the running sum is not
finite or a nonzero product rounds to zero. Try a wider scalar type.
See [common failures](outputs.md) for file errors.
