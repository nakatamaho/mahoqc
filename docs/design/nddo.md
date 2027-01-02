# The `nddo` module and `mahoqc-nddo`

Status: proposed on 2027-01-01 with M14, part A, by an AI agent, reviewed and judged by AI agents and accepted by the owner on that day. The module is implemented for MNDO, AM1 and PM3 (part B, 2027-01-02, [as implemented](#as-implemented)); the executable for these methods is part E. PM6 follows. Mathematics: [overlap](../formulation/nddo/slater-overlap.md), [two-center integrals](../formulation/nddo/two-center-integrals.md), [Fock matrices and energies](../formulation/nddo/nddo.md), [MNDO, AM1 and PM3](../formulation/nddo/mndo-am1-pm3.md), [PM6](../formulation/nddo/pm6.md). Evidence: [plan](../verification/nddo.md). Parts: [roadmap](../../ROADMAP.md#m14-parts).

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
| `core_terms` | Two functions, of which part B has the first: [`MND-EQ-001`](../formulation/nddo/mndo-am1-pm3.md#mnd-eq-001), [`MND-EQ-002`](../formulation/nddo/mndo-am1-pm3.md#mnd-eq-002) for MNDO, AM1 and PM3; [`PM6-EQ-003`](../formulation/nddo/pm6.md#pm6-eq-003) to [`PM6-EQ-008`](../formulation/nddo/pm6.md#pm6-eq-008) for PM6 |
| `calculation` | The starts, the choice among their solutions, total energy, heat of formation or the elements without an atomic value |

<a id="methods"></a>
## One path for four methods

A method is a name, a parameter set, one of the two functions for the core terms, and the limit [`MND-EQ-003`](../formulation/nddo/mndo-am1-pm3.md#mnd-eq-003) (PM3 and PM6). Everything else is the same code without a branch on the method: a set with $\zeta_{\mathrm s}=\zeta_{\mathrm p}$ or without Gaussian terms is an ordinary case. MNDO, AM1 and PM3 differ in their data only. Elements of different sets are never mixed.

<a id="numerical-choices"></a>
## Numerical choices

- **Overlap.** The sum over $u^ks^it^j$ of [`STO-EQ-004`](../formulation/nddo/slater-overlap.md#sto-eq-004), not powers of the elliptic coordinates: by [`STO-EQ-008`](../formulation/nddo/slater-overlap.md#sto-eq-008) the exact terms do not cancel. The coefficients $w_{kij}$ are integers times $\tfrac12$ and $\sqrt3$ factors and are formed once for each pair of quantum numbers.
- **Range of the terms.** The prefactor is that of [`STO-EQ-110`](../derivations/nddo/slater-overlap.md#sto-eq-110), and the powers of $p$ are joined before anything is evaluated, so that none is negative. $p^{n_a+n_b-k}$, $e^{-p-|q|}$ and $M$ can each leave the range of binary32 where their product does not: for 6s–6s with $q=0$ and $p=110$ the exponential is zero and the first term is $4\cdot10^{-33}$. So the **whole term** is kept as a number between 1 and 2 and an integer power of two, the exponential too, and only the finished term is turned into a number of the type.
- **The function $M$.** Direct summation of [`STO-EQ-007`](../formulation/nddo/slater-overlap.md#sto-eq-007) with $x=2|q|$, in the same form with a separate power of two. The ratio of two terms is below $r_m=x/(m+1)$, which falls. So the sum may stop after term $m$ if $m+1>x$ and the rest, at most $r_m/(1-r_m)$ times this term, is below the spacing relative to the sum. One small term alone is no reason to stop.
- **Long distances.** $M\le e^{x}$ put into the sum **with the absolute values of its coefficients**, that is with the positive signs of [`STO-EQ-107`](../derivations/nddo/slater-overlap.md#sto-eq-107), bounds the integral without the series. With the signed coefficients it is no bound: their terms can cancel, and the $zz$ integral changes its sign. If this bound is below $\varepsilon^2$, the result is zero. This is tested first, so that $|q|$, and with it the number of terms, stays bounded for a given ratio of exponents.
- **As implemented (part B).** The finished *sum* of the terms, in units of its largest term, is turned into a number of the type, not each term. $e^{-x}$ and $M$ get the same rounded $x=2|q|$, and the rest of the exponent is $\zeta_<R$ with the smaller exponent: $p$ and $|q|$ rounded apart would bring a relative error of $x\varepsilon$. Above $x=2^{16}$ the integral is refused. Details: [`integrals.md`](integrals.md#slater-overlap).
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

Implemented in part B; the interface and its errors are in [`scf.md`](scf.md#two-electron-function).

The overlap is the unit matrix, $h$ is given in place of the kinetic part with a zero attraction, the core repulsion in place of the nuclear one.

<a id="starts"></a>
## Starts

The equations can have several solutions ([PM3 examples](../notes/nddo/m14-pm6-notes.md#aluminium)). By default **three starts** are run, always, and the lowest is taken up to the tolerance below
(owner decisions, 2027-01-01). Each is a calculation of its own with its own count of iterations:

| Start | Occupied orbitals at the beginning | Why |
| --- | --- | --- |
| `core` | Lowest eigenvectors of $h$ | The default of `scf`. Alone it ends far too high for P2, Br2 and others |
| `atoms` | From the densities of free atoms, below | Good for most molecules, not for some nearly straight ones |
| `shifted` | Those of `atoms`, disturbed, then followed by steps with [lowered occupied levels](../formulation/scf/hartree-fock.md#scf-eq-051) without extrapolation | Heuristic: can leave an unstable solution, but need not |

**Start from atoms.** Densities of free atoms with equal p occupation, $\mathrm s^ap^b$ with $b/3$ electrons in each p function, are no projector and cannot be given as a `ScfGuess`, which has orthonormal occupied columns. So:

1. The total density is diagonal, $a$ and $b/3$ from `ground_configuration`; H and the alkali metals have $\mathrm s^1$, Ne to Xe $\mathrm s^0\mathrm p^6$. Half of it is taken for each spin. Its trace need not be the number of electrons of an ion.
2. One Fock matrix is made from it and diagonalized.
3. The lowest $N_{\alpha}$ and $N_{\beta}$ columns are the `ScfGuess`. If the last occupied and the first empty orbital agree within $K\varepsilon$ times the largest absolute eigenvalue, the order of the eigensolver is used, and the output says that the start was ambiguous. The flag describes only this first diagonalization from atoms (with the disturbance for `shifted`), not degeneracies in later steps.

<a id="third-start"></a>
**Third start.** All four numbers are choices of MahoQC and no parameters of a method; they are in `constants.hpp`.

1. Add a symmetric disturbance of at most $10^{-4}$ hartree per element to the first atomic Fock matrix. The owner accepted it on 2027-01-02 **before the examples of review 2 were known**. Its entries follow the function indices, so it depends on atom order and the orientation of the molecule relative to the axes. It broke symmetry in the cases tested but is not guaranteed to do so. Both spins get the same disturbance, so UHF with equal spin counts does not search for broken spin symmetry.
2. Steps with [`SCF-EQ-051`](../formulation/scf/hartree-fock.md#scf-eq-051) and $\eta=3$ eV, without extrapolation and without the disturbance, until the largest element of the commutator is below $10^{-6}$ hartree, or below the
   threshold of the run if that is larger. At most `min(max_iterations / 2, max_iterations - 2)` steps are taken, with the half rounded down.
3. The orbitals are the `ScfGuess` of an ordinary run, without a shift and with the iterations that are left. So its result meets the same conditions as the others.

*What was found in the trials.* The third start is a heuristic. The disturbance and plain iteration can leave an unstable solution but need not. DIIS looks for a nearby stationary point. With the limit at $10^{-3}$ instead of $10^{-6}$ hartree
eight molecules of the [fixture](../../modules/nddo/tests/data/nddo-reference.json) ended too high, with $10^{-5}$ or less only AlN, whatever the shift from 0 to 4 eV. The shift protects against swinging to and fro and is not decisive in these molecules. Without the
disturbance **exactly straight** molecules stay in a wrong filling of their $\pi$ levels, since the iteration keeps the symmetry: C2F2 in MNDO and PM3 and C3O2 in AM1 and PM3 end 200 to 250 kcal/mol too high from all three starts.
The tested disturbances from $10^{-5}$ to $10^{-3}$ hartree removed this problem in those cases. The values were chosen on the molecules of the fixture after seeing these results; that is a calibration and no proof for others.

Results for the 208 entries of the fixture with RHF or UHF, kcal/mol above the lowest solution known, in binary64:

| Molecule | `core` | `atoms` | `shifted` |
| --- | ---: | ---: | ---: |
| C2F2, MNDO / PM3 | 247.4 / 202.2 | 247.4 / 202.2 | 0 / 0 |
| C3O2, MNDO / AM1 / PM3 | 0 / 226.0 / 204.6 | 282.9 / not converged / 204.6 | 0 / 0 / 0 |
| AlI3, PM3 | not converged | not converged | 0 |
| AlN, PM3 | 55.2 | 40.8 | **40.8** |
| 13 others | 58 to 243 | 0 | 0 |
| 5 others | 0 | 112 to 287 | 0 |

Among these 208 entries, **PM3 AlN is the only molecule whose lowest known solution no default start finds**. The owner accepted its result 40.8 kcal/mol above the lowest known solution on 2027-01-02, with the warning and the record in [U-07](../../UNDECIDABLES.md); no fourth start. Lowered levels from the eigenvectors of $h$ instead of `atoms` find it, and miss about ten others. The [examples of review 2](../verification/nddo.md#review-2-examples) show further limitations outside the fixture.

**Choice and warnings.** Two energies are equal if they differ by no more than ten times the energy threshold. Of the solutions equal to the lowest one, that of the first start in the order of the table is given, so that rounding does not decide which orbitals are written.

| Outcome | Result |
| --- | --- |
| All converge to equal energies | That solution, no warning |
| At least two converge, energies differ | The lowest one and a warning with the energy of every start that converged |
| Some converge | The lowest of them and a warning for each start that failed, with its reason; the warning above too, if they differ |
| None converges | `not_converged` |
| Levels equal across the limit of occupation in `atoms` | A warning that the eigensolver decided |

A failure other than `not_converged` in any start ends the calculation with that error. Three starts take about four times the steps of `atoms` alone (16, 14 and 30 on average in the fixture), and the steps are fast. Equal energies of all starts, and therefore no warning about different solutions, are no proof that the solution is the lowest.

**`method.guess`** is the string `all` by default; the strings `core`, `atoms` and `shifted` run one start alone and give the same numbers as within `all`; restart uses an object as described next.

**Restart** runs one start only. It reads the occupied orbitals of an earlier output of `mahoqc-nddo`. Method, SHA-256 of the parameter set, elements in their order, charge, multiplicity and reference must be the same; the geometry may differ. The columns must be finite and orthonormal within the limit `scf` has for a start. Anything else is `invalid_input`; nothing is repaired.

- RHF and UHF. ROHF would work without new mathematics, but is not part of the scope.

<a id="as-implemented"></a>
## As implemented (part B)

`modules/nddo`, library only: `ParameterSet` and `read_parameter_set`, `Element` with the derived numbers, `Hamiltonian`, `calculate`. All enabled real types.

- **Parameter data.** The top-level CMake file copies `modules/nddo/data/` to `<datadir>/mahoqc/nddo/` in the build and install trees, in the same way as the basis-set data. The reader gets the directory from its caller; how the program finds it belongs to the part of the program.
  It compares the SHA-256 with the provenance record, accepts exactly the members of the format and refuses a second entry, a unit that is not expected, a number that is not a decimal string and a ground configuration without `core_charge` electrons. Every such error is `io_failure` at `method.name`.
- **Additive terms.** The Newton steps are made for $\ln h$ as a function of $\ln\rho$, whose slope lies between $-5$ and $-1$, so that they need no good starting value.
- **Two-electron part.** One function for both spins. Integrals of a pair are stored once as products, at most $10\times10$.
- **Given orbitals.** `calculate` takes occupied orbitals in place of the starts, for the restart of the program and for solutions that are not the lowest.
- **Heat of formation.** Left out if an element has no atomic value; the result names the elements. No set of this part has such an element.
- **Half-electron energy** ([`NDO-EQ-014`](../formulation/nddo/nddo.md#ndo-eq-014)) is not in the C++ code (point 6 [below](#decisions)).

### As implemented (part E, first step)

[`apps/nddo`](../../apps/nddo/) wraps the part B module without changing its results. No Gaussian basis or symmetry is built. The executable takes the parameter directory from the absolute `MAHOQC_NDDO_DATA_DIR` override, or relative to `/proc/self/exe` like the basis data, but under `mahoqc/nddo`. The reader verifies the file against its provenance record. `run.data_directory` describes the resolved directory and `provenance.data_files` records the verified parameter file. `provenance.method_constants_set` is `MNDO1977`; the common `constants_set` is `CODATA2022`.

The restart input is `{"kind":"restart","file":"previous.json"}`, with the file path relative to the current input directory or absolute. Only successful version-3 `mahoqc-nddo` output is admitted. Read only metadata and coefficient side-cars from it, not references in its echoed input. The parameter digest must agree with both source provenance and the current set. The side-cars follow the common type, precision, shape, checksum and path checks. Refuse any mismatch at `method.guess`, including unlocatable or unreadable source data. Check the occupied columns with the SCF start's identity metric and never repair them. A success archives the read coefficient files with prefix and `guess_coefficients_<block>`, and echoes `{"kind":"restart","record":{...}}`. That record contains exactly `method`, `sha256`, `elements`, `charge`, `multiplicity`, `reference` and `orbitals` (each block's `occupations` and archived `coefficients`). Its side-cars are resolved in the current `output.directory` on replay.

<a id="program"></a>
## The program

`mahoqc-nddo`, with the [common envelope](input-output-schema.md). M14 makes four methods. The name of the program is that of the module.

| Key | Form | Default |
| --- | --- | --- |
| `system` | As everywhere; charge and multiplicity of the molecule | |
| `method.name` | `"mndo"`, `"am1"`, `"pm3"`; `"pm6"` is known but answers `unsupported` until available | Required; no default, since the results are not comparable |
| `method.reference` | `"rhf"` or `"uhf"` | `"rhf"` for multiplicity 1, otherwise required |
| `method.max_iterations` | Integer, at least 2 | 200, as in `mahoqc-scf` |
| `method.guess` | `all`, `core`, `atoms`, `shifted` or a `restart` object with `kind` and exactly one of `file` or `record` | `all`, three starts (owner decision, 2027-01-01, see [above](#starts)) |
| `numerics.thresholds` | `energy_change`, `orbital_gradient` | Those of `mahoqc-scf` |
| `basis` | Not allowed: the method fixes it | |
| `symmetry` | Only `{"enabled": false}`; see below | Off |

| Member of `results` | Content |
| --- | --- |
| `energy` | `total`, `electronic`, `core_repulsion`, in hartree, and `total_electronvolt` |
| `heat_of_formation`, `heat_of_formation_kilocalorie_per_mole` | In hartree and kcal/mol respectively; both `null` if not given |
| `heat_of_formation_note` | The elements without a verified atomic value; in PM6 the nitrogen atoms with the term [`PM6-EQ-009`](../formulation/nddo/pm6.md#pm6-eq-009), or the [C–C bond](../formulation/nddo/pm6.md#alkynes) for which there is no heat; absent if there is nothing to say |
| `inferred_rules` | For each rule in use that no paper states: its ID in [`UNDECIDABLES.md`](../../UNDECIDABLES.md), `"inferred"` (printed results single it out) or `"choice"` (they do not decide), and a sentence, by the [table below](#inferred) |
| `starts` | `name`, `converged`, `selected`, `total_energy` (CODATA2022 hartree or `null`), `iterations`, `shifted_steps`, `ambiguous`, and `message` if failed. Warnings are in the top-level `warnings`, not in `results` |
| `orbitals`, `densities`, `electron_counts`, `spin_squared`, `iterations` | As in [`mahoqc-scf`](scf.md); counts are valence electrons, orbital labels are null, and the ordinary SCF history is for the selected start, with every energy quantity in CODATA2022 hartree |
| `atoms` | Core charge, population $\sum_{\mu\in A}P_{\mu\mu}$ and net charge of each atom |
| `parameter_set` | Name, file, SHA-256, reference |

<a id="inferred"></a>
| ID | In the output if | Kind |
| --- | --- | --- |
| U-01, U-08 | The limit of $h_{\mathrm{pp}}$ changes an element: Cl in PM3; 16 elements in PM6 | Inferred |
| U-02 | MNDO with O | Inferred |
| U-03 | AM1 with a pair N–H or O–H | Inferred |
| U-05, U-14 | U-05 for PM3 with Al, Si, P, S, Cl, Br or I; U-14 for PM6 always, since its paper prints none | U-05 accepted data (`choice`); U-14 inferred, the digits for H, C, N, O and F a choice |
| U-09 | PM6 with a pair C–H | Inferred |
| U-10 | The nitrogen term is used, with the atoms | Atoms inferred; criterion for a neighbour, neighbours other than C, N, O and H, and place of the term choices |
| U-12, U-20 | PM6 with two atoms or more | Inferred |
| U-24 | PM6, always | Inferred |
| U-13 | AM1, PM3 and PM6, always | Inferred for AM1; a choice for the length of PM3 and for PM6 |
| U-23 | AM1, PM3 and PM6 with Gaussian terms used in a pair | Inferred for AM1 and PM3; PM6 by reference to them |

The manual lists the same IDs. What stays open (U-07, U-11, U-21, U-22, U-25, U-26) is no rule in use: it leads to a warning, an error, a missing heat or a note in the manual.

New unit names: `electronvolt`, `kilocalorie_per_mole`, and for data files `reciprocal_bohr`, `reciprocal_angstrom`, `reciprocal_angstrom_squared`.

| Condition | Error |
| --- | --- |
| Element absent from the parameter set, including elements with d functions before the later part | `unsupported`, with the atom and supported elements. For inline geometry the location is `system.geometry.atoms[i].element` (zero-based); for XYZ the location is `system.geometry.file`, and the message names the file, line and column of the element symbol |
| PM6: pair without numbers in table 4 | `unsupported`, with both atoms |
| Pair distance out of range (squared Å distance not finite or below the smallest normal; four times the squared distance in method bohr not finite) | `invalid_input` at `system.geometry`, with both atom numbers |
| Charge and multiplicity against the valence electrons and functions, [`NDO-EQ-009`](../formulation/nddo/nddo.md#ndo-eq-009) | `invalid_input` at `system.charge` or `system.multiplicity` |
| No convergence | `not_converged`, with the last start's reason |
| Data file is missing, malformed or does not match its hash | `io_failure` at `method.name` |
| Restart rejected | `invalid_input` at `method.guess` |
| Symmetry requested | `unsupported` at `symmetry.enabled` |
| Output directory or side-car write fails | `io_failure` at `output.directory` |

The failed-start `message`, its warning, and the `not_converged` error text
label the solver's energy change and residual in MNDO1977 hartree. The
structured history and different-solutions warning use CODATA2022 hartree.
The shared SCF solver's own diagnostic text is unchanged.

Symmetry is off. The detection of M4 needs only the geometry, but its adapted functions need shells of a `basis` object. Whether it can be used unchanged for Slater shells remains open; it was not examined in this step.

## Scalar types

All enabled real types, real orbitals. The parameters have six to seven digits, so a wide type shows rounding errors and not a better result. Binary32 is meant for small molecules; a total energy of 1000 eV has a spacing of $6\cdot10^{-5}$ eV there.

<a id="heat-pm6"></a>
## Heat of formation in PM6

Two rules go beyond the printed equations. That the heat is left out for short C–C bonds is decided; both distances are proposed:

1. *Neighbours of nitrogen* for [`PM6-EQ-009`](../formulation/nddo/pm6.md#pm6-eq-009): atoms closer than 1.3 times the sum of their covalent radii, a criterion of MahoQC, to be taken from a published table of radii in part C. The output lists the atoms. Near the limit the heat of formation jumps by at most 0.5 kcal/mol for each nitrogen atom.
2. *Short C–C bonds:* no heat of formation if two carbon atoms are closer than 1.29 Å. This is a rule of MahoQC that separates the molecules of the [list](../notes/nddo/m14-pm6-notes.md#alkynes), not a statement about bonds. The total energy is given. **Limits:** it is made from equilibrium structures. An acetylene stretched beyond 1.29 Å would get a heat although the unknown difference does not end there, and a strongly compressed single bond would lose its heat. Cumulated double bonds are included because those of C3 and C3O2 differ too; allene and ketene (1.30 Å) are not. All this needs the approval of the owner.

<a id="decisions"></a>
## For the owner

Decided on 2027-01-01 ([`UNDECIDABLES.md`](../../UNDECIDABLES.md)): the limit of 0.1 eV for PM3, whose condition, an independent repetition, is met; atomic heats of Al and Si with one decimal, of P, S, Cl, Br and I with two in PM3; at first two and later that day three starts as the default, the lowest solution, a warning if they differ; the program for MNDO, AM1 and PM3 may come before PM6 is complete; the parameters are committed as data. Points 1, 2 and 7 are decided, the others open:

1. PM6: the same limit for its 16 elements (U-08), the form of C–H (U-09), the factor 2 in the pair term (U-20) and the atoms with the nitrogen term (U-10). **Accepted on 2027-01-01**, named as inferred in manual and output.
2. Heat of formation with C≡C in PM6 (U-21): left out with the reason, $E_{\mathrm{tot}}$ is given. **Decided on 2027-01-01.** The distance of 1.29 Å that recognizes such a bond, its use for cumulated bonds and its [limits](#heat-pm6) are still proposed.
3. Nitrogen term: part of the heat of formation with the criterion above (proposed), or only a note.
4. Pairs without numbers: refuse (proposed).
5. Atomic heats with one decimal for the other elements of PM6 as verified (proposed: yes, for all elements of the [table](../notes/nddo/m14-pm6-notes.md#result)).
6. Half-electron energy: only in the reference program (proposed), or as `method.reference` `"half_electron"` for users. The published heats of radicals are of this kind.
7. `mahoqc-nddo` as the name, and the new member of `ScfProblem`. **Accepted on 2027-01-01.**
