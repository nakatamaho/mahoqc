# Symmetry

Verified at M5 part E (2026-12-16, `de5cb5b`): water, OH and fixed O2
occupations. Earlier checks at M5 part A (commit `bb48440`, 2026-12-14): the commands, examples
and quoted messages of this page were run with a Release build of that commit
(all four scalar types); conditions that this build cannot produce (a scalar
type not built, a serial BLAS, exhausted memory) are stated from the design
documents. Updated at M5 part B (working tree of part B on commit `4e5bdf0`,
2026-12-14): the mention of `mahoqc-scf-gradient`. Updated at M5 part C
(working tree of part C on commit `0b78ec5`, 2026-12-14): the mention of
`mahoqc-optimize`.

Point-group symmetry (milestone M4) is used by
[`mahoqc-symmetry`](mahoqc-symmetry.md), which detects the group, projects the
geometry and builds the symmetry-adapted orbital basis on its own, and
[`mahoqc-scf`](mahoqc-scf.md), which uses the same steps to constrain the SCF
solution. [`mahoqc-scf-gradient`](mahoqc-scf-gradient.md#symmetry-behaviour)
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
   `Oh`, `I` or `Ih` (no limit on $n$). The group is reported as
   `detected_group` with its operations, site permutations, generators and
   classes in `detected`.
2. **Projection.** The geometry is replaced by the nearest geometry with
   exactly that symmetry (`symmetrized_geometry`, `displacements`,
   `max_displacement`). Atoms keep their order. The input itself is not
   changed, and the echo keeps it. Off (`mahoqc-scf` with `"enabled": false`)
   uses the original geometry.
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
$b = 8 (1 + \lceil \log_2 N \rceil) e B$ ($B$ the largest distance from the
origin or the center) is reserved for rounding; if $b \ge t/4$ the geometry
is reported as unresolved rather than the tolerance being raised.

`numerics.thresholds.symmetry_distance` replaces $t$, in bohr. Use it for
**input** uncertainty, for example coordinates rounded to four decimals in an
XYZ file ([`sym-rhf-ammonia`](../../samples/M000004/sym-rhf-ammonia/README.md)
uses `0.001`). The effective values are written in the top-level `thresholds`
as `symmetry_distance` and `symmetry_arithmetic` (`null` for a single atom).
The override is echoed even when it does not apply.

<a id="requested-point-group"></a>
## Requested point group

`"symmetry": {"point_group": "C3v"}` requests invariance under the named group
(names as above; `S2` is `Ci`) and projects the geometry onto it, even far
outside the detection tolerance. It is not a request to work in that group: if
the projected geometry has more symmetry, the larger group is reported as
`detected_group` and used, with `requested_group` recording the request.
Incompatible requests (for example atoms that would have to share the center)
are refused at `symmetry.point_group`. A disabled `mahoqc-scf` run cannot
request a group.

For methane, `point_group: "C3v"` is satisfied by the input geometry: the
output reports `detected_group` `Td`, `requested_group` `C3v`, `selection`
`full`.

<a id="subgroup-selection"></a>
## Subgroup selection

`"symmetry": {"subgroup": ...}` makes a subgroup of the detected group the
*working group*; the projected geometry of the full group is still used.

- A name: `C1`, `Cs`, `Ci`, `C2`, `C2v`, `C2h`, `D2` or `D2h`. These are the
  groups of simultaneous sign changes in some orthogonal frame. When several
  embeddings exist, the largest order and then a fixed lexicographic rule
  choose one.
- `{"generators": [i, j, ...]}`: zero-based indices of operations in
  `results.symmetry.detected.operations` (for a linear molecule or an atom,
  indices into the ordered list of frame sign operations); the closure must
  be a proper subgroup.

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
same geometry, basis, numerics and subgroup, and read `species` (with
`characters`) and `blocks` (with `copies`). Regenerate occupations whenever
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
