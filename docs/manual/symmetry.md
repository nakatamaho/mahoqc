# Symmetry

Verified at M10

Point-group symmetry (milestone M4) is used by
[`mahoqc-symmetry`](mahoqc-symmetry.md), which detects the group, projects the
geometry and builds the symmetry-adapted orbital basis on its own, and
[`mahoqc-scf`](mahoqc-scf.md), which uses the same steps to constrain the SCF
solution. [`mahoqc-mp2`](mahoqc-mp2.md) uses the final SCF working group
for both spins and requires whole, resolved frozen spaces. It does not
lower the group further; so does [`mahoqc-mp2-gradient`](mahoqc-mp2-gradient.md), whose response equation is not blocked, and an optimization or frequencies with [MP2](mahoqc-optimize.md#optimization-with-mp2). [`mahoqc-ci`](mahoqc-ci.md#output) uses a
commuting sign subgroup for blocking and reports labels of the final
SCF group where they can be assigned. [`mahoqc-cc`](mahoqc-cc.md#details) takes orbitals and labels of the
final SCF group and checks that the amplitudes it forbids vanish; a frozen
core must consist of whole levels. [`mahoqc-cc-gradient`](mahoqc-cc-gradient.md) does the same with the multipliers and checks the gradient against the group. See the
[O2 example](../../samples/M000007/ci-fci-o2-singlet/README.md) for how
whole-level occupations preserve the linear group.
[`mahoqc-scf-gradient`](mahoqc-scf-gradient.md#symmetry-behaviour)
runs the SCF of `mahoqc-scf` with the same options and checks the gradient
against the working group, and [`mahoqc-optimize`](mahoqc-optimize.md#symmetry-behaviour)
keeps the working group of the starting geometry for a whole geometry
optimization. [`mahoqc-frequencies`](mahoqc-frequencies.md) uses symmetry
only for the reference and measures the Cartesian Hessian defect. It does
not constrain displaced SCFs or assign symmetry labels to modes. Compare
the [constrained water optimization](../../samples/M000005/opt-rhf-water-sto3g/README.md)
with [OH run without symmetry](../../samples/M000005/opt-uhf-oh-off/README.md).
Detection alone does not imply a constraint. For both optimizations, check
`results.symmetry.enabled`. For frequencies, check
`results.reference.symmetry.enabled`; it applies only to the reference,
not to the displaced calculations.
This page explains the options they share and how
to read the results. The design is
[`docs/design/symmetry.md`](../design/symmetry.md).

<a id="what-happens"></a>
## What happens

1. **Detection.** The nuclear point group is found from the geometry alone,
   with equal geometric weights for all atoms and atoms of the same element
   interchangeable. A single atom gives `O(3)`, a linear molecule `Dinfh`
   (with inversion) or `Cinfv`, otherwise a finite group named `C1`, `Cs`,
   `Ci`, `Cn`, `Cnv`, `Cnh`, `S2n`, `Dn`, `Dnh`, `Dnd`, `T`, `Td`, `Th`, `O`,
   `Oh`, `I` or `Ih` (no limit on $n$). `detected_group` names the returned
   parent (see [requested groups](#requested-point-group)). `detected` describes finite operations, site permutations,
   generators and classes, or a continuous group (axial or orthogonal).
2. **Projection.** The symmetry calculation projects a copy onto the fixed
   symmetry action (`symmetrized_geometry`, `displacements`,
   `max_displacement`). Atom order and the echoed starting positions are
   preserved. With symmetry disabled the SCF starts on the original geometry.
   Optimization trials and final positions and frequency displacements can
   differ from the starting positions.
3. **Species and adapted basis.** The irreducible representations of the
   working group ("species") are computed from the group itself, not taken
   from tables, and the retained orbital basis is split into blocks, one per
   species, each with a number of copies.
4. **SCF only.** One eigenproblem is solved per species; degenerate partners
   are kept together. Occupations are assigned to whole copies.

<a id="detection-tolerance"></a>
## Detection tolerance

Detection compares positions with a distance tolerance $t$ in bohr. The
default is $t = 16 e^{3/4} L$, where $e = 2^{1-p}$ and $L$ is the radius of the
centered molecule; it is about $2.9 \times 10^{-11} L$ in `binary64` and
$1.0 \times 10^{-4} L$ in `binary32` (owner decision of 2026-12-13, after the
cross-type calibration). An arithmetic allowance
$b = 8 (1 + \lceil \log_2 N_{\mathrm{nuc}} \rceil) e B$ in bohr reserves room
for rounding. Here $B$ is the largest distance of any site from the origin
or the center, in bohr.

`numerics.thresholds.symmetry_distance` replaces $t$, in bohr. Use it for
**input** uncertainty, for example coordinates rounded to four decimals in an
XYZ file ([`sym-rhf-ammonia`](../../samples/M000004/sym-rhf-ammonia/README.md)
uses `0.001`). The input echo preserves a supplied override. Top-level
`thresholds.symmetry_distance` and `thresholds.symmetry_arithmetic` give the
effective distances in bohr for the returned parent (`null` for a single
atom or unavailable detection). These describe the initial geometry in
optimization and the reference in frequencies.

A single atom needs neither test below. For multiple sites, ordinary
detection applies these guards:

- Detection requires finite $t$ and $0 < b < t/4$. Insufficient resolution
  gives `numerical_failure` at `null` (`Insufficient resolution: arithmetic allowance must be below t/4: ...`);
  the program does not raise the tolerance.
- Ordinary detection requires every pair to be **farther apart** than
  $4t+b$. The comparison and the `Site separation atoms ...` diagnostic use
  units of the radius $L$ (divide both distances by $L$). Equality or less
  gives `invalid_input` at `system.geometry`, even for distinct sites, before
  comparing candidate fits. Conflicting fits can also give `invalid_input`
  at `system.geometry`; diagnostic details depend on the conflict.

**Without `point_group`**, these errors stop `mahoqc-symmetry` or an enabled
SCF-family run with `Detected group: undetermined; `. With `symmetry.enabled: false`,
SCF, MP2, CI, CC, gradient, optimization and frequencies instead warn
`Symmetry detection failed: <reason>` on detection or projection failure
and continue on the original sites. Off mode forbids other symmetry controls,
including `point_group`. All modes still reject coincident input atoms and
require positive finite threshold overrides.

<a id="requested-point-group"></a>
## Requested point group

`"symmetry": {"point_group": "C3v"}` requests invariance under the named group
(names as above; `S2` is `Ci`) and projects the geometry onto it, even far
outside the detection tolerance. `requested_group` records the request, not
necessarily the working group.

1. For a valid request, ordinary detection uses the input tolerance. If the
   parent contains the requested action, its ordinary projection is used.
2. Otherwise the program tries to fit the requested action directly. It also
   tries this after `numerical_failure` (any location) or `invalid_input` at
   `system.geometry` during initial detection, containment or projection.
   Success need not expose the first error. This retry does not cover later
   subgroup selection, adaptation, restart, SCF or publication errors.
3. Forced fits, even `C1`, require every pair on the projected sites to be
   farther apart than $33b$, with $b$ recomputed there. The fixed-site search
   skips the ordinary pair screen and uses $8b$ as its effective distance,
   not a clamped input tolerance. It does not project again.

`detected_group` reports a larger parent if certified. It need not be the
largest possible group. A failing axial reversal can be dropped. If the higher
symmetry search or certification fails, the verified action may be retained
with `higher_symmetry_unresolved` (a diagnostic, not an off-mode warning).
If finite fallback itself fails, its kind and location propagate with
`; finite fallback: <failure>` appended to the higher-symmetry error.

If both attempts fail with errors, the realization error determines kind and location:
`Detected group: undetermined; Input detection: <cause>; realization: <failure>`.
A missing embedding alone supplies no caught cause, so there is no combined
message. Incompatible charges or counts, for example, give `invalid_input`
at `symmetry.point_group`; not all realization failures do.

Later [optimization checks](mahoqc-optimize.md#symmetry-behaviour) for a
larger group use the input override if supplied, not the forced distance.
A failed check silently leaves the working group in force.

For methane, `point_group: "C3v"` is satisfied by the input geometry: the
output reports `detected_group` `Td`, `requested_group` `C3v`, `selection`
`full`.

<a id="subgroup-selection"></a>
## Subgroup selection

`"symmetry": {"subgroup": ...}` makes a subgroup of the detected group the
*working group*; the projected geometry of the returned parent is still used.

- A name: `C1`, `Cs`, `Ci`, `C2`, `C2v`, `C2h`, `D2` or `D2h`. These are the
  groups of simultaneous sign changes in some orthogonal frame. When several
  embeddings exist, the largest order and then a fixed lexicographic rule
  choose one.
- `{"generators": [i, j, ...]}`: zero-based indices of operations in
  `results.symmetry.detected.operations` for finite groups (frequencies:
  `results.reference.symmetry.detected.operations`). Continuous parents have
  no such array. Instead index the signs applied to $(x,y,z)$ in the reported
  parent frame, starting at zero:
  - `O(3)` and `Dinfh`, indices 0–7: `+++`, `++-`, `+-+`, `+--`, `-++`, `-+-`, `--+`, `---`.
  - `Cinfv` fixes z. Its shorter list is reindexed 0–3: `+++`, `+-+`, `-++`, `--+`.

The generators must close to a proper subgroup of the **parent**. For a
continuous parent this allows the entire finite sign group.

An unavailable request is refused at `symmetry.subgroup` with
`Unavailable subgroup embedding` (for methane, `D2h` is not a subgroup of
`Td`). The result has `selection` `requested`. A run of `mahoqc-symmetry` on
methane with `subgroup: "C2v"` reports four species `R1.1` to `R1.4`.

<a id="species-labels"></a>
## Species labels

Species are named by computed ordinals, not Mulliken symbols:

| Group | Labels |
| --- | --- |
| Finite | `R<d>.<n>`: the $n$-th species of real dimension $d$, ordered by dimension and then by character signature. A pair of complex-conjugate one-dimensional species is merged into one real two-row species `E(R1.i,R1.j)` |
| Linear | `sigma+`, `sigma-`, `pi`, `delta`, `phi`, then `m4`, `m5`, ...; with inversion `sigma_g+`, `pi_u`, ... |
| Atom | `l0`, `l1`, `l2`, ... (degree; parity follows) |

The labels are local: they depend on the ordered geometry, the basis, the
precision, the tolerance and the subgroup. For $C_{2v}$ water the totally
symmetric species is `R1.4` (last in signature order). To find the labels and
capacities of a system, run [`mahoqc-symmetry`](mahoqc-symmetry.md) with the
same geometry, basis, scalar settings and compatible `point_group` and
`subgroup` requests. Copy only compatible thresholds (`symmetry_distance`
and, with a basis, `overlap_eigenvalue`), not SCF, MP2, CI, CC, optimization or step
options, `method`, `enabled` or `occupations`. Read `species` (finite
characters or continuous rule) and `blocks` (with `copies`). Regenerate occupations whenever
any of these change: a stale label may still be valid and silently mean
something else.

<a id="fixed-occupations"></a>
## Fixed occupations (`mahoqc-scf`)

Without `symmetry.occupations`, `mahoqc-scf` fills by aufbau over whole
copies, separately for each spin. With it, the counts per species are fixed:

```json
"symmetry": {
  "occupations": [
    {"species": "sigma_g+", "alpha": 3, "beta": 3},
    {"species": "sigma_u+", "alpha": 2, "beta": 2},
    {"species": "pi_g", "alpha": 2, "beta": 0},
    {"species": "pi_u", "alpha": 2, "beta": 2}
  ]
}
```

(the triplet O2 sample [`sym-rohf-oxygen-counts`](../../samples/M000004/sym-rohf-oxygen-counts/README.md)).
`alpha` and `beta` count **columns** (orbitals times rows): a complete `pi`
pair contributes 2. List every species with a nonzero count, each once; an
omitted species has zero. Each count must be a multiple of the species
dimension and at most its capacity (`copies` times `dimension`); the totals
must equal $N_{\alpha}$ and $N_{\beta}$; RHF requires `alpha` = `beta`; ROHF
requires `beta` $\le$ `alpha`. Errors are located at
`symmetry.occupations[i].species`, `.alpha`, `.beta`, or `symmetry.occupations`
for the totals. A count that splits a degenerate set is refused
(`Count splits a multiplet; select a subgroup or disable symmetry`); fixed
counts never trigger a descent. The echo and `results.symmetry.occupations`
list the counts in catalogue order.

<a id="automatic-descent-mahoqc-scf"></a>
## Automatic descent (`mahoqc-scf`)

When aufbau would have to occupy only part of a degenerate set (OH with three
$\pi$ electrons, atomic B or C with a partial $2p$ shell), `mahoqc-scf` does
not use fractional occupation. It descends to a subgroup in which every
species has one row (for OH from `Cinfv` to `C2v`), continues there for the
rest of the run, warns `Partial multiplet: symmetry descent to <group>`, sets
`selection` to `partial_aufbau` and records `descent` (`from_group`,
`to_group`, `stage`, `step`, `spin`, `species`, `remaining`, `reason`,
`source_catalogue`). The regression case `sym-rohf-oh-auto` shows it.

<a id="nearly-dependent-bases"></a>
## Nearly dependent bases

Overlap and Fock matrix are invariant under the group only to rounding, and the
[orthonormal vectors](mahoqc-scf.md#nearly-dependent-bases) magnify this by the condition number $c$ of the retained overlap.
Tests of this kind therefore allow $e\,c$ if that is more than their usual limit
([`SYM-EQ-111`](../derivations/symmetry/point-groups.md#sym-eq-111) to [`SYM-EQ-114`](../derivations/symmetry/point-groups.md#sym-eq-114),
[table](../design/symmetry.md#metric-step)). Ranks, labels and occupations keep their limits.
A failure is a `numerical_failure`, in most cases with defect and limit in the message. Exceptions: `occupied spin projector violates symmetry` has neither;
[starting orbitals](mahoqc-scf.md#restart-archive) that fail and a cutoff that cannot be verified are `invalid_input`. All messages and the remedies are [here](mahoqc-scf.md#nearly-dependent-bases), those of the fifth test, of `mahoqc-mp2`, [there](mahoqc-mp2.md#warnings-errors-and-exit-status).

<a id="basis"></a>
## Basis

- Symmetry-element detection: O. Beruski and L. N. Vidal, Algorithms for
  Computer Detection of Symmetry Elements in Molecular Systems,
  *J. Comput. Chem.* 35, 290–299 (2014), DOI
  [`10.1002/jcc.23493`](https://doi.org/10.1002/jcc.23493)
  ([bibliography](../references/bibliography.md#beruski-vidal-2014)). MahoQC
  adapts the candidate tests; it does not use the inertia or isotope criteria.
- Class multiplication and characters: J. D. Dixon, High Speed Computation of
  Group Characters, *Numer. Math.* 10, 446–450 (1967), DOI
  [`10.1007/bf02162877`](https://doi.org/10.1007/bf02162877)
  ([bibliography](../references/bibliography.md#dixon-1967)).
- Representation theory: J.-P. Serre, *Linear Representations of Finite
  Groups*, Springer (1977), DOI [`10.1007/978-1-4684-9458-7`](https://doi.org/10.1007/978-1-4684-9458-7)
  ([bibliography](../references/bibliography.md#serre-1977)).
- Symmetry in SCF: M. Dupuis and H. F. King (1977), DOI
  [`10.1002/qua.560110408`](https://doi.org/10.1002/qua.560110408)
  ([bibliography](../references/bibliography.md#dupuis-king-1977)).
- Equations: [`SYM-EQ-001`](../formulation/symmetry/point-groups.md#sym-eq-001)
  (nuclear point group) to [`SYM-EQ-012`](../formulation/symmetry/point-groups.md#sym-eq-012)
  (whole-copy spin counts), derived in [`point-groups.md`](../derivations/symmetry/point-groups.md#sym-eq-101).
- Verification record: [`docs/verification/symmetry.md`](../verification/symmetry.md).
