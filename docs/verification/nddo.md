# Verification of the `nddo` module

Plan for M14, proposed on 2027-01-01 with part A by an AI agent, reviewed and judged by AI agents and accepted by the owner on that day. [Formulation](../formulation/nddo/nddo.md), [design](../design/nddo.md), [notes](../notes/nddo/m14-pm6-notes.md). Results are added by the parts.

<a id="symbolic"></a>
## Exact programs (part A)

| Program, CTest name | Derivation | Checks |
| --- | --- | --- |
| [`verify_slater_overlap.py`](../../tools/symbolic/verify_slater_overlap.py), `symbolic-slater-overlap` | [Overlap](../derivations/nddo/slater-overlap.md) | STO-TR-001 to 007: prefactor, coordinates, polynomials, both auxiliary integrals, majorants, coinciding centers, closed forms |
| [`verify_nddo_integrals.py`](../../tools/symbolic/verify_nddo_integrals.py), `symbolic-nddo-integrals` | [Two-center integrals](../derivations/nddo/two-center-integrals.md) | NDI-TR-001 to 008: moments, explicit forms, large distance, one-center conditions, rotation, form without local axes |
| [`verify_nddo_fock.py`](../../tools/symbolic/verify_nddo_fock.py), `symbolic-nddo-fock` | [Fock matrices](../derivations/nddo/nddo.md) | NDO-TR-001 to 008: blocks, derivative of the energy, one-center integrals, atoms, a turned molecule with its integrals made again, interaction of two frozen atoms, half-electron energy, two neutral molecules at long distance |
| [`verify_nddo_one_center.py`](../../tools/symbolic/verify_nddo_one_center.py), `symbolic-nddo-one-center` | [MNDO, AM1 and PM3](../derivations/nddo/mndo-am1-pm3.md) | MND-TR-001 to 005: energy of an atom in the undetermined integrals, intervals from printed additive terms, what remains, the one-center energy of oxygen, the integrals printed in 1975 and 1966 |

Result of 2027-01-01, after the review: all pass, 7 s, 10 s, 2 s and below 1 s. Nine planted faults, at least one for each check added then, were found. NDO-TR-008 was added after the second look, with two planted faults. Statements that a function falls or is bounded are arguments of the text and not results of the programs. They say "proof" for identities in symbols and "finite" for exact calculations with chosen numbers; the second kind is no proof for every case. The fourth also has "bound", for intervals from rounded print. Controls, which must fail, are included.

<a id="source-check"></a>
## Source fidelity (part A)

- The print was compared with the derivation formula by formula. Differences are [listed](../notes/nddo/m14-pm6-notes.md#misprints).
- Programs outside the repository, written from the formulation, reproduce the derived parameters of MNDO and printed heats of MNDO, AM1, PM3 and PM6 for more than 300 values, [listed](#cases) with those they miss. This tests the formulation with printed numbers, not the code of MahoQC. Two programs were used, the second with other code for integrals, charges and forces; they agree where both were run.
- A second reader (S of the [list of misprints](../references/misprints.md#use)) saw the disputed places on the page images on 2027-01-01.
- An agent who was told no result [determined](../notes/nddo/m14-pm6-notes.md#repetition) the limit, the pair factor and the form of C–H again with a program of its own.

<a id="oracles"></a>
## Oracles for the code

None of them uses the formula of the code, with one exception that is named.

| Quantity | Oracle | Independent because |
| --- | --- | --- |
| Overlap | Two-dimensional quadrature in spherical coordinates about $A$, mpmath, 30 digits; all five kinds, $n$ from 1 to 6, equal and very different exponents, 0.05 to 60 bohr. With 1s–1s, $\zeta=2$ and 0.1 per bohr, $R=60$ bohr ($p=63$, $|q|=57$): $e^{-p-|q|}$ leaves the range of binary32, the overlap is $2.2224674142\cdot10^{-4}$, far above the limit | No elliptic coordinates, no finite sum |
| Its scaled sum | The same quadrature, **relative** to the result, before the cutoff for long distances and the conversion to the type; $p=110$, $q=0$ for 6s–6s, $4\cdot10^{-33}$, included | The absolute limit cannot see a lost factor there, and zero is a correct result of the whole function in binary32 |
| Overlap | The expansion in powers of $\xi$, $\eta$ with 60 digits, on a larger grid | Another expansion, its loss of digits covered by the precision; checked against the quadrature |
| Derived parameters | Table IV of MNDO for carbon; roots by bisection with 50 digits on the forms **with** subtraction | Printed numbers; another form and method |
| Two-center integrals | The explicit interactions [`NDI-EQ-103`](../derivations/nddo/two-center-integrals.md#ndi-eq-103), [`NDI-EQ-104`](../derivations/nddo/two-center-integrals.md#ndi-eq-104) with [`NDI-EQ-009`](../formulation/nddo/two-center-integrals.md#ndi-eq-009), and [`NDI-EQ-108`](../derivations/nddo/two-center-integrals.md#ndi-eq-108) for oblique bonds | No sum over charges, no local axes, no rotation of four indices. Charges turned as a whole would test nothing, and charges along the global axes are another model |
| Fock matrix, energy | Contraction of the whole array of $K^4$ numbers; derivative of the energy by differences in MPFR | General contraction of M3 |
| Free atoms | Sum over the occupied spin orbitals of a determinant | No counting of pairs |
| Core terms | Limits: zero for two neutral atoms with s electrons at long distance but for the short-range factors ([`MND-EQ-105`](../derivations/nddo/mndo-am1-pm3.md#mnd-eq-105)), value at 1 Å where the forms agree; published heats below | Mathematics, print |
| | Evaluation with mpmath from the equations of the formulation, entered a second time | **Not independent**; finds slips only. The printed forms are not used where a reading replaces them |

The reference program for whole molecules is Python under `tools/reference/`, written from the formulation by another run than the C++ code.

<a id="invariances"></a>
## Invariances and limits

1. Rotation with a turn that is not its own inverse, reflection and translation of the molecule, against integrals made again ([`NDO-EQ-013`](../formulation/nddo/nddo.md#ndo-eq-013)); exchange of atoms; along and close to each Cartesian axis, where the choice of the local $x$ axis changes.
2. The same energy for two choices of the local axes. Control: with the square charges for $(p_xp_y|p_xp_y)$ it changes.
3. Separated systems, with the densities of the parts kept fixed, since the self-consistent field may move charge or spin between them:
   - a neutral atom with s electrons only next to any neutral atom: no interaction but the overlap, the exchange between the atoms and the short-range factors of the cores ([`NDO-EQ-106`](../derivations/nddo/nddo.md#ndo-eq-106)). Where these are below $\varepsilon$, the sum of the energies holds within the limit for the total energy;
   - two neutral molecules on a line, each shorter than 2.5 Å, at $R$, $2R$ and $4R$ with $R=50$ Å in binary64: $R^3\Delta E$ is compared with its limit [`NDO-EQ-107`](../derivations/nddo/nddo.md#ndo-eq-107), calculated from the same densities. The difference allowed is the remainder at that distance, calculated with mpmath for the fixture before the C++ test. Fixtures: HF with HF, H2 with H2, CO2 with HF. **No ratio of energies at two distances is required:** it is not 8 for longer molecules, and the leading coefficient can vanish. Nor need the interaction be zero at any finite distance.
4. Free atoms: the energy of the determinant $\mathrm s^ap^b$ at its fixed density is $E_{\mathrm{at}}$ within rounding. This is a test. The converged UHF energy of the atom is a **diagnostic**: it may be lower, or belong to another stationary solution, and table S1 has such differences.
5. RHF and UHF agree for a closed shell started from equal orbitals.

<a id="published-tests"></a>
<a id="cases"></a>
## Printed values

Every printed value used as a test is one line of [`nddo-cases.tsv`](nddo-cases.tsv): species, charge, multiplicity, reference, solution, source with row, constraint, limit, status and what the trial calculations of 2027-01-01 gave. The first lines of the file explain the columns. This page does not repeat the lists. [`check-nddo-cases.py`](../../tools/check-nddo-cases.py), CTest `nddo-cases`, checks the form of the file and not the physics.

| Status | Meaning | MNDO | AM1 | PM3 | PM6 |
| --- | --- | ---: | ---: | ---: | ---: |
| Required | Met in the trials. The part passes only if the reference program meets every one | 80 | 49 | 96 | 143 |
| Holdout | Drawn by a rule from the printed tables, before any calculation of it by us | 13 | 13 | 15 | 13 |
| Diagnostic | Missed in the trials, or belongs to another solution or structure, or the print is doubtful. Calculated and shown with its difference, never counted as passed | 3 | 6 | 6 | 42 |

- **Required cases were selected after they had been met.** They show that the code does what the trials did, and are no independent proof of the rules. The **holdouts** are that test. Their rules are in the head of the file. They are calculated for the first time in the part concerned, and all results are recorded. A miss stays in the list. The part is closed only when its cause is found in the sources or in our work, or the owner accepts it as unexplained.
- **Frozen:** the lines of MNDO, AM1 and PM3 before part B, those of PM6 before part C. After that no line is added, removed or given another status, limit or solution because of a result. An error of typing is corrected with a note here.
- The limit follows from the rounding of the print and the constants: 0.1 kcal/mol for closed shells in AM1, 0.15 for other heats, 0.03 Å for bond lengths of PM6 and 0.01 Å for the two of PM3. No limit is widened for a case.
- Geometries are optimized with the reference program without gradients until the energy is stable to 0.001 kcal/mol; M14 has no gradients.
- A case with another solution than the lowest is started from orbitals that lead to it and identified by the occupation or structure named in its line. The default of the program, the lower of two starts, does not find it, or not reliably.
- *Typing.* The heats of 1985 and 1989 for species with up to five atoms (1989) or six (1985) and the additive terms of 1977 were typed by two readers, or by one and read again here on the page image; the larger molecules of 1985 and 1989 were read once, on the page image. Tables S1 and S2 were taken from converted text by a program.

<a id="older-methods"></a>
### MNDO, AM1 and PM3, before PM6 (part B)

| Test | Subject |
| --- | --- |
| M1, M2, M3 | Closed shells in MNDO, AM1, PM3 |
| M4 | [`MND-EQ-002`](../formulation/nddo/mndo-am1-pm3.md#mnd-eq-002): NH3 and H2O in the three methods; the two [other forms](../notes/nddo/m14-pm6-notes.md#nh-oh) miss by more than 1 kcal/mol |
| M5 | PM3 with Cl and [`MND-EQ-003`](../formulation/nddo/mndo-am1-pm3.md#mnd-eq-003); without it CCl4 misses by more than 20 kcal/mol |
| M6 | PM3: second solutions of AlF, AlCl and AlH, and Al$^+$ |
| M7 | **Historical check**, see below |
| M8 | [Radicals and triplets](../notes/nddo/m14-pm6-notes.md#open-12) with [`NDO-EQ-014`](../formulation/nddo/nddo.md#ndo-eq-014); C2H5 of the AM1 paper with UHF |

*M7 is not a test of production values.* It asks whether the integrals of 1975 give the numbers printed by MNDO in 1977, within half a unit of the last digit, and is made in Python ([`verify_nddo_one_center.py`](../../tools/symbolic/verify_nddo_one_center.py) and the reference program). For nitrogen it uses $h_{\mathrm{pp}}=0.70$ eV, as in 1977. MahoQC uses 0.695 eV, which moves $E_{\mathrm{at}}$ of N by 0.015 eV and its $\rho_2$ by 0.0007 Å. So the production values of every element are compared with values calculated anew with mpmath from the production parameters, within the [limits](#tolerances), and never with the print for nitrogen. $U_{\mathrm s}$ of oxygen is not in the list, since its print is [damaged](../derivations/nddo/mndo-am1-pm3.md#mnd-eq-106).

M8 is a test of the **reference program**. If the half-electron energy is not made in C++, the C++ code is compared with it at fixed densities: the matrices and energies of [`NDO-EQ-005`](../formulation/nddo/nddo.md#ndo-eq-005) to [`NDO-EQ-007`](../formulation/nddo/nddo.md#ndo-eq-007) for the half-electron densities of these species, and for different spin densities, within the [limits](#tolerances). The heats are then no gate for C++.

### PM6 (part C)

| Test | Subject |
| --- | --- |
| T0 | [Factor 2](../notes/nddo/m14-pm6-notes.md#factor-two); with the printed factor 1 each misses by more than 50 kcal/mol |
| T1 | Form of [C–H](../notes/nddo/m14-pm6-notes.md#open-2), factor of the C–C term; with the general form each misses by more than 5 |
| T2 | Units of the [inner-shell term](../notes/nddo/m14-pm6-notes.md#open-6). O2 is the singlet, 41.7 kcal/mol; the triplet, −16.7, is in T7 |
| T3 | Atoms with the [nitrogen term](../notes/nddo/m14-pm6-notes.md#open-7), for these neighbours |
| T4 | The limit for [$\rho_2$](../notes/nddo/m14-pm6-notes.md#open-1): molecules with its elements, ions of rare gases |
| T5 | All closed shells but those of T3, T6 |
| T6 | [Short C–C bonds](../notes/nddo/m14-pm6-notes.md#alkynes), known difference, diagnostics only |
| T7 | [Open shells](../notes/nddo/m14-pm6-notes.md#open-12), half-electron; N3 and triplet CH2 with UHF; reference program, as M8 |

**Heats that the program does not give.** Until the owner accepts atomic heats with one decimal for PM6 (U-14), and for short C–C bonds in any case (U-21), the reference program compares *trial heats*, internal numbers of the test. They authorize no output. Tests of the program require that it gives no heat and the reason in these cases.

<a id="tolerances"></a>
## Limits

$\varepsilon$ is the spacing at one of the type.

| Comparison | Limit | Reason |
| --- | --- | --- |
| Overlap | $200\varepsilon$, absolute, also where a factor of a term leaves the range of the type | Terms at most 3 in sum ([`STO-EQ-008`](../formulation/nddo/slater-overlap.md#sto-eq-008)); about 50 terms, each with fewer than 20 operations; exponentials of arguments up to 100 |
| $D_1$, $D_2$, $\rho$ | $100\varepsilon$, relative | Closed forms or well-conditioned roots: $\rho\,\mathrm{d}h/h\,\mathrm{d}\rho$ lies between $-5$ and $-1$ |
| Two-center integral | $100\varepsilon$ hartree, absolute | Up to 25 terms below 1 hartree; the four rotations have rows of length one |
| Fock matrix | $100\varepsilon N$ hartree | Sum over the electrons |
| Total energy at a fixed density | $K\cdot100\varepsilon\max(1,\sum|E_{\mathrm{at}}|)$ | Rounding in sums |
| Converged energy | The same plus the change of the energy if the threshold of the residual is made ten times smaller, which itself has to be below $10^{-9}$ hartree in binary64 | The error is of second order in the residual, but no gap bounds its factor: H, degenerate atoms and full shells have none, and a gap of orbitals is not the curvature of the energy |
| Printed heats and bond lengths | In [`nddo-cases.tsv`](nddo-cases.tsv) | Roundings of the print, each half a unit of its last digit, and constants |
| Printed derived parameters, historical check M7 only | Half a unit of the last digit | Rounding |

The constants are estimates. They are measured in the part that has the code; a test has to keep a distance from its limit, and a limit is not widened to make it pass.

## Faults to plant

Few, for the errors that would matter: $n_{\mathrm s}$ for $n_{\mathrm p}$ in $D_1$; $D_2^2$ for $D_2^4$; square charges in [`NDI-EQ-009`](../formulation/nddo/two-center-integrals.md#ndi-eq-009); opposite sign of $\mathbf e$ for one atom; $P$ for $P^{\sigma}$ in the exchange part between atoms; the inverse turn in [`NDO-EQ-013`](../formulation/nddo/nddo.md#ndo-eq-013); atomic number for core charge, and the reverse in [`PM6-EQ-008`](../formulation/nddo/pm6.md#pm6-eq-008); CODATA constants in the integrals; the factor of [`MND-EQ-002`](../formulation/nddo/mndo-am1-pm3.md#mnd-eq-002) at the exponential of H; $G_{AB}$ for $1/\hat R$ at the Gaussian terms; $\hat R$ for $\hat R^2$ in [`PM6-EQ-006`](../formulation/nddo/pm6.md#pm6-eq-006); $x_{AB}$ for $2x_{AB}$; the limit [`MND-EQ-003`](../formulation/nddo/mndo-am1-pm3.md#mnd-eq-003) also in the Fock matrix; 0.70 for 0.695 in the production value of nitrogen.

<a id="black-box"></a>
## Black-box comparison

Last, after all tests above, with the official MOPAC binary: inputs and outputs only, version and keywords recorded, nothing inside the program inspected. Energies at fixed geometries for molecules of the elements that are supported, first those without an open point. The level of agreement is set after the first data, as the [roadmap](../../ROADMAP.md) says. A disagreement leads back to the formulation and the literature. By the owner decision of 2027-01-01 no open point is settled with it, neither a choice between readings nor a number.
