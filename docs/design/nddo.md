# The `nddo` module and `mahoqc-nddo`

Status: proposed on 2027-01-01 with M14, part A, by an AI agent, reviewed and judged by AI agents and accepted by the owner on that day, not implemented. Mathematics: [overlap](../formulation/nddo/slater-overlap.md), [two-center integrals](../formulation/nddo/two-center-integrals.md), [Fock matrices and energies](../formulation/nddo/nddo.md), [MNDO, AM1 and PM3](../formulation/nddo/mndo-am1-pm3.md), [PM6](../formulation/nddo/pm6.md). Evidence: [plan](../verification/nddo.md). Parts: [roadmap](../../ROADMAP.md#m14-parts).

<a id="modules"></a>
## Modules

| Module | Gets | Depends on |
| --- | --- | --- |
| `basis` (layer 1) | `slater.hpp`: quantum number, exponent and [`STO-EQ-001`](../formulation/nddo/slater-overlap.md#sto-eq-001), [`STO-EQ-002`](../formulation/nddo/slater-overlap.md#sto-eq-002), as [planned](basis.md) | No new dependency |
| `integrals` (layer 2) | `slater_overlap.hpp`: [`STO-EQ-003`](../formulation/nddo/slater-overlap.md#sto-eq-003) to [`STO-EQ-009`](../formulation/nddo/slater-overlap.md#sto-eq-009) for one pair of shells | `basis`, as before |
| `scf` (layer 2) | One new way to give the two-electron part, see [below](#scf) | No new dependency |
| `nddo` (layer 3) | Everything else | `core`, `io`, `linalg`, `system`, `basis`, `integrals`, `scf` |

`nddo` does not depend on `symmetry`, `scf_gradient` or a correlation module. PM7 (M16) is meant to use the same module with other core terms; nothing is generalized for it now.

| Part of `nddo` | Content |
| --- | --- |
| `parameters` | Reads and checks a parameter set; refuses elements and pairs that are not complete |
| `derived` | $D_1$, $D_2$, $\rho_0$, $\rho_1$, $\rho_2$ and $E_{\mathrm{at}}$ of each element in the molecule |
| `pair_integrals` | 100 numbers for a pair of atoms with p functions, 10 or 1 with H; local, then rotated |
| `hamiltonian` | $h$; the contraction [`NDO-EQ-005`](../formulation/nddo/nddo.md#ndo-eq-005), [`NDO-EQ-006`](../formulation/nddo/nddo.md#ndo-eq-006) |
| `core_terms` | Two functions: [`MND-EQ-001`](../formulation/nddo/mndo-am1-pm3.md#mnd-eq-001), [`MND-EQ-002`](../formulation/nddo/mndo-am1-pm3.md#mnd-eq-002) for MNDO, AM1 and PM3; [`PM6-EQ-003`](../formulation/nddo/pm6.md#pm6-eq-003) to [`PM6-EQ-008`](../formulation/nddo/pm6.md#pm6-eq-008) for PM6 |
| `energy` | Total energy, heat of formation or the reason why there is none |

<a id="methods"></a>
## One path for four methods

A method is a name, a parameter set, one of the two functions for the core terms, and the limit [`MND-EQ-003`](../formulation/nddo/mndo-am1-pm3.md#mnd-eq-003) (PM3 and PM6). Everything else is the same code without a branch on the method: a set with $\zeta_{\mathrm s}=\zeta_{\mathrm p}$ or without Gaussian terms is an ordinary case. MNDO, AM1 and PM3 differ in their data only. Elements of different sets are never mixed.

<a id="numerical-choices"></a>
## Numerical choices

- **Overlap.** The sum over $u^ks^it^j$ of [`STO-EQ-004`](../formulation/nddo/slater-overlap.md#sto-eq-004), not powers of the elliptic coordinates: by [`STO-EQ-008`](../formulation/nddo/slater-overlap.md#sto-eq-008) the exact terms do not cancel. The coefficients $w_{kij}$ are integers times $\tfrac12$ and $\sqrt3$ factors and are formed once for each pair of quantum numbers.
- **Range of the terms.** The prefactor is that of [`STO-EQ-110`](../derivations/nddo/slater-overlap.md#sto-eq-110), and the powers of $p$ are joined before anything is evaluated, so that none is negative. $p^{n_a+n_b-k}$, $e^{-p-|q|}$ and $M$ can each leave the range of binary32 where their product does not: for 6s–6s with $q=0$ and $p=110$ the exponential is zero and the first term is $4\cdot10^{-33}$. So the **whole term** is kept as a number between 1 and 2 and an integer power of two, the exponential too, and only the finished term is turned into a number of the type.
- **The function $M$.** Direct summation of [`STO-EQ-007`](../formulation/nddo/slater-overlap.md#sto-eq-007) with $x=2|q|$, in the same form with a separate power of two. The ratio of two terms is below $r_m=x/(m+1)$, which falls. So the sum may stop after term $m$ if $m+1>x$ and the rest, at most $r_m/(1-r_m)$ times this term, is below the spacing relative to the sum. One small term alone is no reason to stop.
- **Long distances.** $M\le e^{x}$ put into the sum **with the absolute values of its coefficients**, that is with the positive signs of [`STO-EQ-107`](../derivations/nddo/slater-overlap.md#sto-eq-107), bounds the integral without the series. With the signed coefficients it is no bound: their terms can cancel, and the $zz$ integral changes its sign. If this bound is below $\varepsilon^2$, the result is zero. This is tested first, so that $|q|$, and with it the number of terms, stays bounded for a given ratio of exponents.
- **Charges.** The integrals are summed over the charges of [`NDI-EQ-001`](../formulation/nddo/two-center-integrals.md#ndi-eq-001). The explicit forms [`NDI-EQ-103`](../derivations/nddo/two-center-integrals.md#ndi-eq-103) are not needed and would be a second source of errors. Cost is no issue: at most 16 roots for one integral.
- **Additive terms.** Newton steps on the forms without subtraction of [`NDI-EQ-006`](../formulation/nddo/two-center-integrals.md#ndi-eq-006), [`NDI-EQ-007`](../formulation/nddo/two-center-integrals.md#ndi-eq-007), kept in a bracket whose upper end is [`NDI-EQ-008`](../formulation/nddo/two-center-integrals.md#ndi-eq-008); a step that leaves the bracket is replaced by bisection. Stop when the bracket or the step is at the spacing of the type. For PM3 and PM6 the caller passes the limited value of [`MND-EQ-003`](../formulation/nddo/mndo-am1-pm3.md#mnd-eq-003). For $h\le0$ the function returns "no solution".
- **Rotation.** $O$ has the third row $\mathbf e$; the first is made from the Cartesian axis with the smallest $|e_{\iota}|$. The result does not depend on it.
- **No cutoff.** All pairs are calculated at every distance. Screening is not part of M14.
- **Sums.** Core repulsion and electronic energy are large and cancel to a large part. They are added with compensation, in the new path of `scf` only (see [below](#scf)).

<a id="parameter-sets"></a>
## Parameter sets

Under the rules for [published parameter sets](../../SOURCE_INDEPENDENCE.md#published-parameter-sets). Directories `modules/nddo/data/mndo/`, `am1/`, `pm3/` and `pm6/`, mirrored into the build and install trees like the [basis-set data](basis.md#data-directory).

The files of PM6; the other three sets have the same form.

| File | Content |
| --- | --- |
| `pm6.json` | The values, as decimal **strings** with the digits of the print |
| `pm6.provenance.json` | Reference, table and page of every block, units as printed, date, who entered and who checked, SHA-256 of `pm6.json`, corrections with their source, entries that are inferred and not printed |
| `README.md` | Format and rights |

```json
{
  "schema": {"name": "mahoqc-nddo-parameters", "version": 1},
  "name": "pm6",
  "units": {"u": "electronvolt", "beta": "electronvolt", "g": "electronvolt", "zeta": "reciprocal_bohr",
            "gaussian_b": "reciprocal_angstrom_squared", "gaussian_c": "angstrom", "pair_alpha": "reciprocal_angstrom"},
  "elements": [
    {"symbol": "C", "core_charge": 4, "n": {"s": 2, "p": 2}, "ground_configuration": {"s": 2, "p": 2},
     "u": {"s": "...", "p": "..."}, "beta": {"s": "...", "p": "..."}, "zeta": {"s": "...", "p": "..."},
     "g_ss": "...", "g_sp": "...", "g_pp": "...", "g_p2": "...", "h_sp": "...",
     "gaussians": [{"a": "...", "b": "...", "c": "..."}]}
  ],
  "pairs": [{"elements": ["C", "C"], "alpha": "...", "x": "..."}],
  "atomic_heats": [{"symbol": "C", "value": "170.89", "unit": "kilocalorie_per_mole", "source": "dewar-thiel-1977a"}]
}
```

- MNDO, AM1 and PM3 have a member `alpha` for each element, in Å$^{-1}$, up to four entries in `gaussians`, and no `pairs`.
- The one-center integrals of MNDO and AM1 come from another publication than the rest. Each block of the provenance record names its source. An AM1 file repeats the integrals of MNDO, since the AM1 paper says that they are the same.
- **An element is stored only when all its numbers are printed.** These are all elements of the three papers. The one exception is $U_{\mathrm s}$ of oxygen in MNDO, $-99.644309$ eV, where a digit is missing in the print; the provenance record gives the print and [`MND-EQ-106`](../derivations/nddo/mndo-am1-pm3.md#mnd-eq-106). $h_{\mathrm{pp}}$ is not stored: it is calculated, also for N, where 1975 prints the rounded 0.70.
- `core_charge` and `ground_configuration` are not printed in the paper; in the PM6 record they are marked as [inferred](../notes/nddo/m14-pm6-notes.md#open-8) (U-24). For MNDO, AM1 and PM3 they are the valence electrons of the main-group atoms, as the PM3 paper says (p. 211), with the printed energies of the MNDO atoms and the heats as a check, and are no inferred rule. For Ne, Ar, Kr and Xe they are 6 and $\mathrm s^0\mathrm p^6$.
- Constants in formulas (2, 0.0003, 9.28, 5.98, $10^{-8}$, 0.1 eV, and the two of `MNDO1977`) belong to the method. They are in one place in `nddo`, with their equation ID, as decimal strings. They and the values of the file are read for each scalar type from the string, never through `double`; no floating-point literal is in the templated code.
- `pair_alpha` is stored with the unit printed in table 4. For O–H, N–H and C–H it multiplies $R^2$ and is used as Å$^{-2}$ ([point 10](../notes/nddo/m14-pm6-notes.md#open-10)); the file says so at these three pairs.
- A pair is stored once, its elements in the order of the print. The reader makes it symmetric and refuses a second entry.
- Nothing is derived in the file. An element with $g_{\mathrm{pp}}\le g_{\mathrm p2}$ is stored as printed.
- `tools/check-nddo-data.py` (part B) checks $g_{\mathrm{ss}}$, $h_{\mathrm{sp}}$, $h_{\mathrm{pp}}$ and the energies of the atoms of MNDO against the additive terms printed in its paper, for nitrogen with the historical $h_{\mathrm{pp}}=0.70$ eV in this check only ([`MND-EQ-102`](../derivations/nddo/mndo-am1-pm3.md#mnd-eq-102), [`MND-EQ-103`](../derivations/nddo/mndo-am1-pm3.md#mnd-eq-103)). It also checks the schema, the digits, the hash and the completeness, and compares two independent transcriptions, which are kept outside the repository.

<a id="constants"></a>
## Constants

The module has the constants set `MNDO1977` as [allowed](units-and-constants.md) for such methods: bohr 0.529167 Å and hartree 27.21 eV ([`PM6-EQ-001`](../formulation/nddo/pm6.md#pm6-eq-001)). It is used for the integrals only.

1. Coordinates arrive in bohr of `CODATA2022`. They are converted back to Å with the same factor, so that a geometry given in Å has its own distances again.
2. Distances in Å enter the core terms; divided by 0.529167 they enter the integrals. Energies in eV are divided by 27.21.
3. The total energy is a number of eV, and becomes hartree with `CODATA2022`. The solver of `scf` works in the hartree of the method, and its thresholds are in that unit; the difference is $5\cdot10^{-5}$ of their value.
4. Orbital energies and every other energy of the output are converted like the total energy. The output names both sets.

<a id="scf"></a>
## Use of `scf`

`scf::solve` takes the whole array of $K^4$ integrals now. For this module that is a waste of memory: 100 atoms with p functions have 400 functions, and $2.6\cdot10^{10}$ numbers instead of $5\cdot10^5$.

Change, accepted on 2027-01-01: `ScfProblem` gets one more member, `two_electron`, a function that receives $P^{\alpha}$ and $P^{\beta}$ and returns the two-electron parts $F^{\sigma}-h$ of both Fock matrices. Empty by default. Exactly one of `eri` and `two_electron` must be given. Occupation, DIIS, convergence and $\langle\mathcal S^2\rangle$ are used as they are.

| Point | Contract of the new path |
| --- | --- |
| Checks of the array | Shape, size and symmetry of `eri` are checked only if `eri` is given. All checks of the one-electron matrices, electron counts and options stay |
| What the function returns | Two $K\times K$ matrices, finite and exactly symmetric; anything else is an error of the caller (`invalid`) and is never reported as a failure to converge |
| Results | One- and two-electron energy are given separately, as on the existing path |
| Other functions of `scf` | `spin_fock` and `two_electron_part` read `eri` themselves. They refuse a problem with `two_electron` and say so |
| Arguments | Always two densities. RHF, which has one occupied block and no $\beta$ block, gives $\tfrac12P$ twice, and the first matrix is used. UHF gives both, also with no $\beta$ electron: the density is then a zero matrix, not a missing one |
| ROHF | Refused with `two_electron` |
| Energy | $\tfrac12\sum P(h+F)$ and the repulsion of the cores with compensated sums, on this path only |
| Existing path | Not one operation changes. **No output of an existing program may change by a bit**, tested over the regression and sample inputs, as the [rules](../../regressions/README.md) ask. The new path is tested against the old one with the same integrals in a full array |

The overlap is the unit matrix, $h$ is given in place of the kinetic part with a zero attraction, the core repulsion in place of the nuclear one.

**Start from atoms.** Densities of free atoms with equal p occupation, $\mathrm s^ap^b$ with $b/3$ electrons in each p function, are no projector and cannot be given as a `ScfGuess`, which has orthonormal occupied columns. So:

1. The total density is diagonal, $a$ and $b/3$ from `ground_configuration`; H and the alkali metals have $\mathrm s^1$, Ne to Xe $\mathrm s^0\mathrm p^6$. Half of it is taken for each spin. Its trace need not be the number of electrons of an ion.
2. One Fock matrix is made from it and diagonalized.
3. The lowest $N_{\alpha}$ and $N_{\beta}$ columns are the `ScfGuess`. If the last occupied and the first empty orbital agree within $K\varepsilon$ times the largest absolute eigenvalue, the order of the eigensolver is used, and the output says that the start was ambiguous.

**Both starts** are run by default and the lower solution is taken (owner decision, 2027-01-01). The equations can have several solutions ([PM3 examples](../notes/nddo/m14-pm6-notes.md#aluminium)); from the eigenvectors of $h$ P2 and Br2 end far too high, from atoms they do not.

| Outcome | Result |
| --- | --- |
| Both converge, energies equal within ten times the energy threshold | The lower one |
| Both converge, energies differ | The lower one and a warning with both energies |
| One converges | That one and a warning that the other start failed |
| None converges | `not_converged` |

This costs a factor of two in a fast step and is no proof that the solution is the lowest.

**Restart** runs one start only. It reads the occupied orbitals of an earlier output of `mahoqc-nddo`. Method, SHA-256 of the parameter set, elements in their order, charge, multiplicity and reference must be the same; the geometry may differ. The columns must be finite and orthonormal within the limit `scf` has for a start. Anything else is `invalid_input`; nothing is repaired.

- RHF and UHF. ROHF would work without new mathematics, but is not part of the scope.

<a id="program"></a>
## The program

`mahoqc-nddo`, with the [common envelope](input-output-schema.md). M14 makes four methods. The name of the program is that of the module.

| Key | Form | Default |
| --- | --- | --- |
| `system` | As everywhere; charge and multiplicity of the molecule | |
| `method.name` | `"mndo"`, `"am1"`, `"pm3"` or `"pm6"` | Required; no default, since the results are not comparable |
| `method.reference` | `"rhf"` or `"uhf"` | `"rhf"` for multiplicity 1, otherwise required |
| `method.max_iterations` | Integer, at least 2 | 200, as in `mahoqc-scf` |
| `method.guess` | `both`, `core`, `atoms` or `restart` | `both` (owner decision, 2027-01-01, see [above](#scf)) |
| `numerics.thresholds` | `energy_change`, `orbital_gradient` | Those of `mahoqc-scf` |
| `basis` | Not allowed: the method fixes it | |
| `symmetry` | Only `{"enabled": false}`; see below | Off |

| Member of `results` | Content |
| --- | --- |
| `energy` | `total`, `electronic`, `core_repulsion`, in hartree, and `total_electronvolt` |
| `heat_of_formation` | In hartree, with the additional field in kcal/mol; `null` if it is not given |
| `heat_of_formation_note` | The elements without a verified atomic value; in PM6 the nitrogen atoms with the term [`PM6-EQ-009`](../formulation/nddo/pm6.md#pm6-eq-009), or the [C–C bond](../formulation/nddo/pm6.md#alkynes) for which there is no heat; absent if there is nothing to say |
| `inferred_rules` | For each rule in use that no paper states: its ID in [`UNDECIDABLES.md`](../../UNDECIDABLES.md), `"inferred"` (printed results single it out) or `"choice"` (they do not decide), and a sentence, by the [table below](#inferred) |
| `warnings` | Two solutions, one start without convergence, an ambiguous start |
| `orbitals`, `densities`, `electron_counts`, `spin_squared`, `iterations` | As in [`mahoqc-scf`](scf.md); counts are valence electrons |
| `atoms` | Core charge, population $\sum_{\mu\in A}P_{\mu\mu}$ and net charge of each atom |
| `parameter_set` | Name, file, SHA-256, reference |

<a id="inferred"></a>
| ID | In the output if | Kind |
| --- | --- | --- |
| U-01, U-08 | The limit of $h_{\mathrm{pp}}$ changes an element: Cl in PM3; 16 elements in PM6 | Inferred |
| U-02 | MNDO with O | Inferred |
| U-03 | AM1 with a pair N–H or O–H | Inferred |
| U-05, U-14 | A heat of formation uses an atomic value with one decimal; PM6 always, since its paper prints none | U-05 accepted data; U-14 inferred, the digits for H, C, N, O and F a choice |
| U-09 | PM6 with a pair C–H | Inferred |
| U-10 | The nitrogen term is used, with the atoms | Atoms inferred; criterion for a neighbour, neighbours other than C, N, O and H, and place of the term choices |
| U-12, U-20 | PM6 with two atoms or more | Inferred |
| U-24 | PM6, always | Inferred |
| U-13 | AM1, PM3 and PM6, always | Inferred for AM1; a choice for the length of PM3 and for PM6 |
| U-23 | AM1, PM3 and PM6 with Gaussian terms | Inferred for AM1 and PM3; PM6 by reference to them |

The manual lists the same IDs. What stays open (U-07, U-11, U-21, U-22, U-25, U-26) is no rule in use: it leads to a warning, an error, a missing heat or a note in the manual.

New unit names: `electronvolt`, `kilocalorie_per_mole`, and for data files `reciprocal_bohr`, `reciprocal_angstrom`, `reciprocal_angstrom_squared`.

| Condition | Error |
| --- | --- |
| Element that the paper of the method does not have | `unsupported`, at the atom, with the elements of the method |
| Element with d functions, before the later part | `unsupported`, at the atom |
| PM6: pair without numbers in table 4 | `unsupported`, with both atoms |
| Charge and multiplicity against the valence electrons and functions, [`NDO-EQ-009`](../formulation/nddo/nddo.md#ndo-eq-009) | `invalid_input` |
| No convergence | `not_converged`, as in `mahoqc-scf` |
| Data file does not match its hash | `io_failure` |

Symmetry: the detection of M4 needs only the geometry, its adapted functions need shells of a `basis` object. Whether Slater shells can be given to it unchanged is examined in the part of the program. Until then symmetry is off.

## Scalar types

All enabled real types, real orbitals. The parameters have six to seven digits, so a wide type shows rounding errors and not a better result. Binary32 is meant for small molecules; a total energy of 1000 eV has a spacing of $6\cdot10^{-5}$ eV there.

<a id="heat-pm6"></a>
## Heat of formation in PM6

Two rules go beyond the printed equations. That the heat is left out for short C–C bonds is decided; both distances are proposed:

1. *Neighbours of nitrogen* for [`PM6-EQ-009`](../formulation/nddo/pm6.md#pm6-eq-009): atoms closer than 1.3 times the sum of their covalent radii, a criterion of MahoQC, to be taken from a published table of radii in part C. The output lists the atoms. Near the limit the heat of formation jumps by at most 0.5 kcal/mol for each nitrogen atom.
2. *Short C–C bonds:* no heat of formation if two carbon atoms are closer than 1.29 Å. This is a rule of MahoQC that separates the molecules of the [list](../notes/nddo/m14-pm6-notes.md#alkynes), not a statement about bonds. The total energy is given. **Limits:** it is made from equilibrium structures. An acetylene stretched beyond 1.29 Å would get a heat although the unknown difference does not end there, and a strongly compressed single bond would lose its heat. Cumulated double bonds are included because those of C3 and C3O2 differ too; allene and ketene (1.30 Å) are not. All this needs the approval of the owner.

<a id="decisions"></a>
## For the owner

Decided on 2027-01-01 ([`UNDECIDABLES.md`](../../UNDECIDABLES.md)): the limit of 0.1 eV for PM3, whose condition, an independent repetition, is met; atomic heats of Al, Si, P, S, Cl, Br and I with one decimal; two starts as the default, the lower solution, a warning if they differ; the program for MNDO, AM1 and PM3 may come before PM6 is complete; the parameters are committed as data. Points 1, 2 and 7 are decided, the others open:

1. PM6: the same limit for its 16 elements (U-08), the form of C–H (U-09), the factor 2 in the pair term (U-20) and the atoms with the nitrogen term (U-10). **Accepted on 2027-01-01**, named as inferred in manual and output.
2. Heat of formation with C≡C in PM6 (U-21): left out with the reason, $E_{\mathrm{tot}}$ is given. **Decided on 2027-01-01.** The distance of 1.29 Å that recognizes such a bond, its use for cumulated bonds and its [limits](#heat-pm6) are still proposed.
3. Nitrogen term: part of the heat of formation with the criterion above (proposed), or only a note.
4. Pairs without numbers: refuse (proposed).
5. Atomic heats with one decimal for the other elements of PM6 as verified (proposed: yes, for all elements of the [table](../notes/nddo/m14-pm6-notes.md#result)).
6. Half-electron energy: only in the reference program (proposed), or as `method.reference` `"half_electron"` for users. The published heats of radicals are of this kind.
7. `mahoqc-nddo` as the name, and the new member of `ScfProblem`. **Accepted on 2027-01-01.**
