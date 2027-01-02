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
| Overlap | Two-dimensional quadrature in spherical coordinates about $A$, mpmath, agreement of two rules to $10^{-88}$; 71 pairs, all five kinds, $n$ from 1 to 6, equal and very different exponents, 0.05 to 60 bohr ([what was done](#results-b2)). With 1s–1s, $\zeta=2$ and 0.1 per bohr, $R=60$ bohr ($p=63$, $|q|=57$): $e^{-p-|q|}$ leaves the range of binary32, the overlap is $2.2244674142\cdot10^{-4}$, far above the limit | No elliptic coordinates, no finite sum |
| Its scaled sum | The same quadrature, **relative** to the result, before the cutoff for long distances and the conversion to the type; $p=110$, $q=0$ for 6s–6s, $4\cdot10^{-33}$, included | The absolute limit cannot see a lost factor there, and zero is a correct result of the whole function in binary32 |
| Overlap | The expansion in powers of $\xi$, $\eta$ with 400 digits, on the same 71 pairs as a check, and as the value on a larger grid of 85 more, there checked by the quadrature to $10^{-25}$ | Another expansion, its loss of digits covered by the precision |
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
- A case with another solution than the lowest is started from orbitals that lead to it and identified by the occupation or structure named in its line. The C++ default selects the lowest of [three starts](#module-starts); it does not target these higher solutions.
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

M8 tests half-electron heats in the **reference program**. C++ compares Fock matrices and energies for both the half-electron and determinant densities of these entries, held fixed in [the separate fixture](#fixed-densities). It does not iterate half electrons or evaluate the half-electron correction.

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
| Orbital energies and $\langle\mathcal S^2\rangle$ against the fixture in binary64 | $1.5\cdot10^{-9}$ hartree and dimensionless, respectively | Fixture change detectors, not bounds from the residual; see [module results](#results-b3) |
| Net charges against the fixture in binary64 | $10^{-8}$, dimensionless | Set after seeing the numbers; see [module results](#results-b3) |
| Printed heats and bond lengths | In [`nddo-cases.tsv`](nddo-cases.tsv) | Roundings of the print, each half a unit of its last digit, and constants |
| Printed derived parameters, historical check M7 only | Half a unit of the last digit | Rounding |

The constants are estimates. They are measured in the part that has the code; a test has to keep a distance from its limit, and a limit is not widened to make it pass.

<a id="faults"></a>
## Faults to plant

Few, for the errors that would matter: $n_{\mathrm s}$ for $n_{\mathrm p}$ in $D_1$; $D_2^2$ for $D_2^4$; square charges in [`NDI-EQ-009`](../formulation/nddo/two-center-integrals.md#ndi-eq-009); opposite sign of $\mathbf e$ for one atom; $P$ for $P^{\sigma}$ in the exchange part between atoms; the inverse turn in [`NDO-EQ-013`](../formulation/nddo/nddo.md#ndo-eq-013); atomic number for core charge, and the reverse in [`PM6-EQ-008`](../formulation/nddo/pm6.md#pm6-eq-008); CODATA constants in the integrals; the factor of [`MND-EQ-002`](../formulation/nddo/mndo-am1-pm3.md#mnd-eq-002) at the exponential of H; $G_{AB}$ for $1/\hat R$ at the Gaussian terms; $\hat R$ for $\hat R^2$ in [`PM6-EQ-006`](../formulation/nddo/pm6.md#pm6-eq-006); $x_{AB}$ for $2x_{AB}$; the limit [`MND-EQ-003`](../formulation/nddo/mndo-am1-pm3.md#mnd-eq-003) also in the Fock matrix; 0.70 for 0.695 in the production value of nitrogen.

<a id="black-box"></a>
## Black-box comparison

Last, after all tests above, with the official MOPAC binary: inputs and outputs only, version and keywords recorded, nothing inside the program inspected. Energies at fixed geometries for molecules of the elements that are supported, first those without an open point. The level of agreement is set after the first data, as the [roadmap](../../ROADMAP.md) says. A disagreement leads back to the formulation and the literature. By the owner decision of 2027-01-01 no open point is settled with it, neither a choice between readings nor a number.

<a id="results-b1"></a>
## Results of part B, step 1: data and reference program

2027-01-01, Pi, Claude Opus 5.6.

**Parameter files.** [`check-nddo-data.py`](../../tools/check-nddo-data.py), CTest `nddo-data`: three sets, no problem; eleven planted faults, each found. All 71, 77 and 209 parameters and heats of MNDO, AM1 and PM3 that were transcribed twice agree in both lists, but for the damaged $U_{\mathrm s}$ of oxygen; the atomic heats of Al, Si, P, S, Cl, Br and I were read by one reader before and again here on the page image. The tables of the four papers were seen again on the page images.

**Reference program.** [`nddo_reference.py`](../../tools/reference/nddo_reference.py), written from the formulation, without a look at the trial programs of part A. It needs numpy and runs on the host only. `--check`, 2 s:

| Check | Largest difference | Limit |
| --- | ---: | ---: |
| Table IV of MNDO, every number | 4.8e-7 | 5e-7 |
| Overlap against quadrature without elliptic coordinates | 6e-15 | 1e-10 |
| 22 free atoms as determinants in the matrices, eV | 2e-13 | 1e-11 |
| Formamide turned, reflected, moved; atoms in another order; other local axes, three methods, eV | 6e-13 | 1e-9 |
| CO along and close to the axes, eV | 1e-13 | 1e-9 |
| Derivative of the energy against both Fock matrices, relative | 3e-14 | 1e-9 |
| Fock matrix against the contraction of the whole array, eV | 2e-14 | 1e-10 |
| Gradient at fixed densities against converged energies, eV/Å | 5e-5 | 1e-4 |
| H atom at 40 Å from H2O, sum of the energies, eV | 4e-14 | 1e-10 |
| HF with HF at 200 Å against [`NDO-EQ-107`](../derivations/nddo/nddo.md#ndo-eq-107), relative | 4e-5 | 2e-4 |
| Half-electron energy of O2 against its determinant, eV | 2e-13 | 1e-10 |

Ten of the [faults](#faults) were planted in a copy: each was found, seven by the checks and the three in the core terms and in [`MND-EQ-003`](../formulation/nddo/mndo-am1-pm3.md#mnd-eq-003) by six printed heats.

**Printed values.** [`nddo_cases.py`](../../tools/reference/nddo_cases.py), with start structures of its own from standard bond lengths and angles, moved at random by about 0.02 Å, several conformers where there are some. The search uses derivatives by central differences and ends at 4e-4 eV/Å. Two exceptions: 2e-3 eV/Å if no step lowers the energy any more, and for half-electron energies also ten steps that gain less than 0.001 kcal/mol together. The [runner](../../tools/reference/nddo_cases.py) states all rules in its head. A second run, of the 209 species that are no holdouts, gave the same numbers. Geometries, energies and orbital energies are in [`nddo-reference.json`](../../modules/nddo/tests/data/nddo-reference.json), 250 species.

| Method | Required | Diagnostic | Holdout |
| --- | ---: | ---: | ---: |
| MNDO | 80 of 80 | 0 of 3 | 12 of 13 |
| AM1 | 49 of 49 | 1 of 6 | 11 of 13 |
| PM3 | 96 of 96 | 1 of 6 | 13 of 15 |

These are the numbers of 2027-01-01 with the parameter files of that run (SHA-256 `113f36e0…`, `2072e370…` and, for PM3, `e99669c5…`). The [change of PM3 on the same day](#after-decision) is not in them.

**With a search for the lowest conformer in every case MNDO would have 79 of 80**, by glyoxal:

*Glyoxal* (MNDO-024) is met by the flat trans form that the case names, −61.37. In MNDO this form is no minimum: the molecule turns by 85 degrees and ends at −62.45. The first run started slightly off the plane, found that minimum and missed the print; the flat form was then started exactly flat, after the miss had been seen. The reason is in the print: the table of 1985 says glyoxal only, but [part II of PM3](../references/bibliography.md#stewart-1989-ii), p. 226, has the same observed heat and the same errors of MNDO and AM1, −10.7 and −8.0, in a row named trans. That makes the flat form the structure of the row and no minimum. The runner holds the exception for this named isomer alone and tests the torsion at the end, 180.00 degrees in both methods. AM1 has −58.70 for both forms within 0.01.

*CH3O* in MNDO has its lowest half-electron energy where two solutions cross, so that no derivative vanishes; the energy is stable to 0.001 kcal/mol.

*Diagnostics missed,* calculated and printed: MNDO-035 C2H4 15.42, 15.64; MNDO-036 HNO3 −17.53, −17.3; MNDO-037 formamide −40.20, −39.4; AM1-035 HNO3 −37.46, −37.3; AM1-050 OH 0.920, 1.07 (by 0.0004 over the limit; the trial had it as met); AM1-052 HCO −0.95, −0.72; AM1-053 NO 1.19, 1.38; AM1-054 NO2 −14.96, −14.68; PM3-054 SF4 −192.45, −185.3; PM3-075 AlBr3 −85.95, −85.8; PM3-086 AlI −32.9, 49.3; PM3-087 AlI3 −52.5, −39.9; PM3-090 C2H3 62.99, 63.3.

<a id="holdouts-b1"></a>
### Holdouts of MNDO, AM1 and PM3

Calculated once, with the finished program and the parameter files of that day (PM3: `e99669c5…`), heats in kcal/mol. **36 of 41 are met. This table and this number are the result of the holdouts and are not changed by anything found later.**

| Case | Molecule | Calculated | Printed | Difference | |
| --- | --- | ---: | ---: | ---: | --- |
| MNDO-084 | n-butane | −29.67 | −29.7 | +0.03 | Met |
| MNDO-085 | vinylacetylene | 65.59 | 65.6 | −0.01 | Met |
| MNDO-086 | 1-methylcyclopropene | 53.72 | 53.7 | +0.02 | Met |
| MNDO-087 | fulvene | 53.72 | 53.7 | +0.02 | Met |
| MNDO-088 | spiropentane | 33.71 | 33.7 | +0.01 | Met |
| MNDO-089 | methylamine | −7.53 | −7.5 | −0.03 | Met |
| MNDO-090 | pyridine | 28.84 | 28.9 | −0.06 | Met |
| MNDO-091 | dicyanoacetylene | 111.41 | 111.4 | +0.01 | Met |
| MNDO-092 | ethanol | −62.977 | −63.01 | +0.033 | Met |
| MNDO-093 | t-butyl alcohol | −64.25 | −64.3 | +0.05 | Met |
| MNDO-094 | acetaldehyde | −42.27 | −42.3 | +0.03 | Met |
| MNDO-095 | p-quinone | −32.83 | −32.9 | +0.07 | Met |
| MNDO-096 | acetic anhydride | −132.60 | −132.4 | −0.20 | **Missed** |
| AM1-056 | n-butane | −31.10 | −31.1 | −0.00 | Met |
| AM1-057 | vinylacetylene | 67.94 | 67.9 | +0.04 | Met |
| AM1-058 | 1-methylcyclopropene | 64.68 | 64.7 | −0.02 | Met |
| AM1-059 | fulvene | 62.68 | 62.7 | −0.02 | Met |
| AM1-060 | spiropentane | 50.48 | 50.5 | −0.02 | Met |
| AM1-061 | methylamine | −7.37 | −7.4 | +0.03 | Met |
| AM1-062 | pyridine | 32.06 | 32.1 | −0.04 | Met |
| AM1-063 | dicyanoacetylene | 119.80 | 119.8 | +0.00 | Met |
| AM1-064 | ethanol | −64.20 | −62.7 | −1.50 | **Missed** |
| AM1-065 | t-butyl alcohol | −71.58 | −71.6 | +0.02 | Met |
| AM1-066 | acetaldehyde | −41.55 | −41.6 | +0.05 | Met |
| AM1-067 | p-quinone | −25.05 | −25.0 | −0.05 | Met |
| AM1-068 | acetic anhydride | −131.67 | −142.8 | +11.13 | **Missed** |
| PM3-103 | ethynol, HCCOH | 14.00 | 23.2 | −9.20 | **Missed** |
| PM3-104 | diazirene | 91.69 | 91.7 | −0.01 | Met |
| PM3-105 | hypofluorous acid | −29.26 | −29.2 | −0.06 | Met |
| PM3-106 | difluorodiazene, trans | 29.12 | 29.2 | −0.08 | Met |
| PM3-107 | chlorofluoromethane | −57.57 | −57.5 | −0.07 | Met |
| PM3-108 | hypobromous acid | −33.98 | −33.9 | −0.08 | Met |
| PM3-109 | cyanogen iodide, ICN | 63.51 | 63.5 | +0.01 | Met |
| PM3-110 | silylene, singlet | 72.81 | 72.8 | +0.01 | Met |
| PM3-111 | silicon dioxide, molecule | −88.90 | −88.9 | −0.00 | Met |
| PM3-112 | trifluorosilane | −280.24 | −280.2 | −0.04 | Met |
| PM3-113 | tetrabromosilane | −108.08 | −107.9 | −0.18 | **Missed** |
| PM3-114 | phosphenous fluoride, FPO | −123.96 | −124.0 | +0.04 | Met |
| PM3-115 | fluorine nitrate, FONO2 | −6.11 | −6.1 | −0.01 | Met |
| PM3-116 | sulfur tetrachloride | −19.76 | −19.8 | +0.04 | Met |
| PM3-117 | phosphoryl chloride | −140.11 | −140.2 | +0.09 | Met |

The five misses, looked at afterwards. No case, limit, start structure or equation was changed for them; the runner got further output members later, which leave every number as it was:

| Case | Finding | State |
| --- | --- | --- |
| MNDO-096, AM1-068, acetic anhydride | All 14 start structures end at −132.60 in MNDO, and at −131.67 or −131.17 in AM1. [Part II of PM3](../references/bibliography.md#stewart-1989-ii), p. 226, prints errors that give −132.6 and −131.7. Both are met; the values of 1985 are not, as with [formamide](#cases) | Explained by the later print |
| AM1-064, ethanol | The print is consistent with the anti form, −62.65 here. The gauche form is lower in AM1, −64.20. The table does not name a conformer | Probable: the print is not the lowest conformer |
| PM3-113, SiBr4 | 0.18 too low, as AlBr3 is by 0.15. The atomic heat of Br is used with one decimal, 26.7. Table S5 of the supplement of [Stewart (2007)](../references/bibliography.md#stewart-2007), read as converted text, has 26.74, which would give −107.92 and −85.83, both within the limit | Probable cause; see [below](#after-decision) |
| PM3-103, HCCOH | 9.2 too low. The errors of MNDO and AM1 in the same row give 19.3 and 24.5; calculated are 12.5 and 18.9, 6.8 and 5.6 too low. Straight C–O–H, oxirene and formylmethylene are higher than the print by 29 or more | **Not explained.** Accepted as such by the owner on 2027-01-01 ([U-28](../../UNDECIDABLES.md)); not met |

<a id="two-starts"></a>
**Earlier trials with two starts in the reference program.** For the C++ default, see [module starts](#module-starts). At the final geometry of C2F2 in MNDO and PM3, C3O2, AlN and AlI3 in PM3 and CH3O (half-electron) in MNDO, both starts with DIIS end higher, by 1 to 250 kcal/mol, than the solution that was followed from the start structure. Nearly straight molecules with degenerate orbitals are the typical case. Two different uses of a level shift must be kept apart. *Rescue:* inside one run the reference program gives up DIIS and lowers the occupied orbitals by 3 eV if the residual is still above 1e-4 eV after 80 steps, or after 300 steps in any case. It makes a run converge and is no other start; the energies above include it. *Another path:* an iteration with this shift from the first step and without DIIS. In a separate trial it reached the lower solution from both starts for all but AlN. Only this second use speaks for the third start of the program ([U-07](../../UNDECIDABLES.md)); the trial is not part of the reference program. A start can also depend on rounding: for BrCl in PM3 the start from $h$ ended in the lowest solution in the first run, and 7.8 eV higher when it was repeated at positions rounded to ten decimals. The fixture has the occupied orbitals of these entries and of the second solutions of aluminium, so that a test can start from them.

<a id="after-decision"></a>
### After the decision of 2027-01-01

**Post hoc. Nothing here is a result of the holdouts, whose score stays 36 of 41.** Order of events: the holdouts were calculated with one decimal for the atomic heats; SiBr4 was missed; only then table S5 of the supplement of [Stewart (2007)](../references/bibliography.md#stewart-2007) was searched and found to print two decimals; the owner then decided to use them in PM3: P 75.57, S 66.40, Cl 28.99, Br 26.74 and I 25.52 kcal/mol in place of 75.6, 66.4, 29.0, 26.7 and 25.5. Read on the page images (supplement, table S5, [provenance](../../modules/nddo/data/pm3/pm3.provenance.json)). Al and Si are not listed there as atoms and keep one decimal. The source is independent of our calculations, the choice is not: a miss led to it. That the calculations of 1989 used these digits is not shown.

The file `pm3.json` now has the SHA-256 `d2d0643c…`. It differs from `e99669c5…` in these five heats and their source only, so that no energy, orbital or geometry changes. Heats change by the sum over the atoms, at most 0.16 kcal/mol (SiBr4). Two lines of the list change sides, none the other way:

| Case | | Before | After | Printed | |
| --- | --- | ---: | ---: | ---: | --- |
| PM3-075, diagnostic | AlBr3 | −85.95 | −85.83 | −85.8 | Within the limit |
| PM3-113, holdout | SiBr4 | −108.08 | −107.92 | −107.9 | Within the limit, **counted as missed** |

The required cases stay at 96 of 96. The line of AlBr3 stays a diagnostic.

<a id="fixture-again"></a>
### The fixture again at its stored geometries

2027-01-02, after the review. The first fixture had positions rounded to ten decimals *after* everything had been calculated. All 250 entries were calculated again at the stored positions, without a search (`nddo_cases.py --at-stored-geometries`), the holdouts included, since this fixture serves the C++ tests; the table above was not touched. Positions now have all digits of the numbers used. Largest changes:

| Quantity | Change | Entry |
| --- | ---: | --- |
| Total energy, eV | 2.2e-10 | CH3O, PM3 |
| Electronic energy and core repulsion, eV | 3.4e-8, opposite | SF4, PM3 |
| Orbital energy, eV | 3.8e-9 | BrI, PM3 |
| Population of an s function | 6.0e-10 | CH3O, PM3 |
| Heat of formation beside the new atomic heats, kcal/mol | 5.1e-9 | CH3O, PM3 |

Every entry is in the same solution as before. `parameter_sha256` of the fixture names the present parameter files; `geometry_parameter_sha256` of an entry those of its search, for PM3 the former one. A partial run that would leave numbers of two parameter files in one fixture is refused.

The reference program also got a scaled overlap sum, checked against the closed form of 1s–1s from 60 to 500 bohr (1e-11, relative), and stops if a series does not converge or a number is not finite. PM3 for H–I at 167 Å gave no number before.

<a id="results-b2"></a>
## Results of part B, step 2: Slater overlap and two-electron function

2027-01-01 and, after the review, 2027-01-02, Pi, Claude Opus 5.6.

**Oracle.** [`slater-overlap-test-values.py`](../../tools/reference/slater-overlap-test-values.py) writes 156 pairs and seven values of functions.

| Pairs | Value from | Checked by |
| --- | --- | --- |
| 71: every pair of $n$; equal, nearly equal and very different exponents; 0.05 to 60 bohr | Quadrature, two rules equal to $10^{-88}$ of the integral of the absolute value | Expansion in $\xi$, $\eta$ with 400 digits, to the same limit; three pairs over the angle itself to $10^{-15}$ |
| 85 more: exponents 0.125 to 64, 0.05 to 60 bohr, by a fixed sequence of numbers | Expansion, 400 and 500 digits equal to $10^{-88}$ | Quadrature with fewer nodes, to $10^{-25}$ |

Not covered by it: $x=2|q|$ above 800, and exponents near the ends of the range of a type, which have tests of their own.

**Overlap**, largest errors over the 156 pairs, in $\varepsilon$:

| Type | Integral, limit 200 | Sum before the cutoff, relative to the sum of absolute values, limit 200 |
| --- | ---: | ---: |
| binary32 | 7 | 12.2 |
| binary64 | 8 | 9.0 |
| binary128 | 5.5 | 9.2 |
| MPFR, 256 bits | 6.5 | 12.1 |

Further tests: exchange of atoms, a turn that is not its own inverse, $R=0$ for all $n$, the bound never below the sum of absolute values, zero only below $\varepsilon^2$, every refusal. The review found two failures at the ends of the range, both corrected without a change of a limit:

- *Subnormal exponents.* The conversion to a scaled number squared a power of two beyond the range, and the overlap of a 6s function with itself was off by $512\varepsilon$ at the least positive exponent of binary32. Tested now: the least number, its small multiples, powers of two around the smallest normal number with both neighbours, equal and unequal shells, and subnormal distances.
- *Values of functions.* Normalization and exponential were separate numbers. With $\zeta=10^{20}$ and $\zeta r=110$ the value in binary32 was zero instead of $9.5\cdot10^{-19}$, with $10^{26}$ an error. The whole product is scaled now and is compared with $\zeta^{3/2}e^{-\zeta r}/\sqrt\pi$, and $\zeta r$ times that for 2p.

**Two-electron function of `scf`.** Old and new path agree in RHF and UHF, with 3/1 and 2/0 electrons, in energies, densities, orbital energies and $\langle S^2\rangle$, at most 5 % of the limit apart; one call for each step; each refusal alone; faults of the returned matrices found in the step where they occur ([`test_scf.cpp`](../../modules/scf/tests/test_scf.cpp)).

**No output of an existing program changed.** Before and after step 2, built in the same way (GCC, release, MPFR and binary128), side by side: 321 runs, 280 from regression inputs and 41 from samples, by the ten programs that link `scf`; 268 end with a result and 53 with an error document. All equal in every byte of JSON, messages, exit status and side-car files, apart from start time, wall time and the path of the tree. One build and one kernel; restarts as second runs were not compared. After the corrections of 2027-01-02 the thirteen programs were linked again with the same compiler and options: every executable is equal to the one before in every byte, so that the runs hold for them too.

**Planted faults.** Found in the overlap: $i$ and $j$ exchanged for $q<0$, the sign of $g_b$, a lost power of two of the series, signs kept in the cutoff bound, the cutoff at $\varepsilon$. In `scf`: the whole density in RHF, the alpha part for beta, only the first matrix checked, no compensation. After the review: no step for subnormal numbers, the exponential or the normalization as a number of the type. Not found, because nothing changes for the cases tested: a bound from the signed polynomial with absolute values taken afterwards, and the stopping rule of the series without the condition $m+1>x$. In the runner: a turned geometry stored for trans glyoxal and a partial run after a change of a parameter file are refused.

<a id="results-b3"></a>
## Results of part B, step 3: MNDO, AM1 and PM3 in C++

**Fixture, 2027-01-02.** At the stored geometries, [`test_molecules.cpp`](../../modules/nddo/tests/test_molecules.cpp) compares all 208 RHF and UHF entries in binary64. The default agrees on 203. PM3 AlN is higher than the fixture; the four named second solutions (AlF, AlCl, AlH and Al$^+$) are above the default result. Those five agree when started from the stored orbitals, as do the other entries with stored orbitals. The 42 half-electron entries are tested in C++ only at fixed densities. This compares implementations, not the printed heats or the frozen holdout score.

| Binary64 comparison | Limit used | Largest difference as a fraction of its limit |
| --- | --- | ---: |
| Total, electronic and core energies | $K\cdot100\varepsilon\max(1,\sum_A\lvert E_{\mathrm{at}}^A\rvert)$ on the method energy scale | 0.006 |
| Heat of formation | The eV budget times 24 for comparison in kcal/mol | 0.009 |
| Derived parameters | $100\varepsilon$, relative with a floor of 0.1 on the magnitude of the reference in its fixture units | 0.27 |
| Orbital energies | $1.5\cdot10^{-9}$ hartree | 0.094 |
| Net charges | $10^{-8}$ | 0.101 |
| $\langle\mathcal S^2\rangle$ | $1.5\cdot10^{-9}$ | 0.003 |

The $10^{-8}$ charge limit was set **after seeing the numbers**. The original $1.5\cdot10^{-9}$ limit had not failed and is retained for levels and spin as a fixture change detector, not a bound from the residual. With the reference program converged to $10^{-11}$ eV, the reviewer measured a change of $1.0\cdot10^{-9}$ in a charge of PM3 C2H4, $1.4\cdot10^{-10}$ hartree in a level of PM3 BrI, and $1.2\cdot10^{-11}$ in $\langle\mathcal S^2\rangle$ of AM1 C2H5. The small C2H4 difference thus comes from convergence in the fixture.

<a id="fixed-densities"></a>
### M8 at fixed densities

[`nddo_cases.py --fixed-densities`](../../tools/reference/nddo_cases.py) made the [fixed-density fixture](../../modules/nddo/tests/data/nddo-fixed-densities.json) before comparison, at the stored geometries and in the stored solutions of all 42 half-electron entries. The final orbitals give symmetric half-electron and determinant spin densities in basis order; the Python program checks their traces and that electronic energy plus correction and repulsion recovers the solution total. The file binds both input hashes and stores lower triangles by row, with equal spins stored once and energies in eV.

`nddo-molecules-densities` checks both hashes and all entries in binary64. At both sets of densities it compares every spin Fock element ([`NDO-EQ-003`](../formulation/nddo/nddo.md#ndo-eq-003)–[`NDO-EQ-006`](../formulation/nddo/nddo.md#ndo-eq-006)), the electronic energy ([`NDO-EQ-007`](../formulation/nddo/nddo.md#ndo-eq-007)), and the core repulsion, on the method's hartree scale. In Clang the largest fractions of the limits were 0.0100 for Fock matrices ($100\varepsilon N$) and 0.01862 for electronic energy and 0.00253 for core repulsion (both `energy_limit`). No half-electron SCF or correction is computed in C++.

<a id="module-starts"></a>
### Module starts

The [default](../design/nddo.md#starts) runs `core`, `atoms` and `shifted`, choosing the lowest solution and the first of equal solutions. It warns about different solutions, failed starts and ambiguity at the occupation boundary. The separate `shifted` start follows plain steps with occupied levels lowered by 3 eV until the commutator limit of $10^{-6}$ hartree (subject to the run threshold) or at most `min(max_iterations / 2, max_iterations - 2)` steps (integer division), then uses the ordinary iteration. The owner accepted the initial atomic Fock disturbance of at most $10^{-4}$ hartree on 2027-01-02, **before the examples of review 2 were known** ([U-07](../../UNDECIDABLES.md)). As [designed](../design/nddo.md#third-start), this heuristic can leave an unstable solution but need not. The disturbance follows function indices and depends on atom order and orientation. The same disturbance goes to both spins, so UHF with equal spin counts does not search for broken spin symmetry. Equal start energies and no warning are no proof of the lowest solution.

In fixture trials the commutator limit mattered more than the shift: at $10^{-3}$ hartree eight molecules ended too high; at $10^{-5}$ hartree or less only AlN did, for shifts tested from 0 to 4 eV. Without the disturbance, exactly straight C2F2 (MNDO and PM3) and C3O2 (AM1 and PM3) ended 200 to 250 kcal/mol too high from all three starts. The disturbance broke the symmetry of the wrong occupation; values from $10^{-5}$ to $10^{-3}$ hartree worked in these trials. The disturbance and numerical settings were chosen on fixture molecules after seeing the results, not verified on a separate set.

At the fixture geometries, binary64 results in kcal/mol above the lowest known solution:

| Molecule | `core` | `atoms` | `shifted` |
| --- | ---: | ---: | ---: |
| C2F2, MNDO / PM3 | 247.4 / 202.2 | 247.4 / 202.2 | 0 / 0 |
| C3O2, MNDO / AM1 / PM3 | 0 / 226.0 / 204.6 | 282.9 / not converged / 204.6 | 0 / 0 / 0 |
| AlI3, PM3 | not converged | not converged | 0 |
| AlN, PM3 | 55.2 | 40.8 | 40.8 |
| 13 others | 58 to 243 | 0 | 0 |
| 5 others | 0 | 112 to 287 | 0 |

Of the 208 fixture entries only, PM3 AlN is the one missed lowest known solution. The owner accepted the default result 40.8 kcal/mol above that solution on 2027-01-02, with the warning and the record in [U-07](../../UNDECIDABLES.md); no fourth start. A shift of 5 or 8 eV from the eigenvectors of $h$ reached the lower AlN solution in trials but missed about ten other molecules. In the binary64 fixture, 25 of 208 entries warn of differing solutions or failed starts. No test compares individual default starts with the fixture: their outcomes can depend on rounding.

<a id="review-2-examples"></a>
### Examples of review 2

Found by a search outside the fixture and not used to change the method. No shape here is claimed to be a minimum. The default was rerun at each shape (including both N4 orders); the lower solutions in the last three rows are from the reviewer. Energies are heats of formation in kcal/mol unless marked eV.

| Shape | Default | Lower solution known | Warning |
| --- | ---: | ---: | --- |
| N4, straight, 1.65 Å, AM1 | −805.01917 eV | −805.44319 eV, 9.8 kcal/mol lower; found by exchanging the two middle atoms in the input | **None** |
| O–C4–O, straight, all 1.65 Å, AM1 | 653.39 | 559.11 | Yes |
| N–C6–N, straight, all 1.65 Å, AM1 | 1029.27 | 955.47 | Yes |
| C8, regular ring, side 1.45 Å, MNDO | 649.18 or 653.62, by orientation, atom order or rounding | 617.41 | Yes |

For straight N–O–O–N (1.65 Å, MNDO), `shifted` alone ends at −1033.97953 eV and the other starts at −1034.41990 eV. Choosing the lowest protects the result here.

<a id="further-module-checks-and-faults"></a>
### Further module checks and faults

- [`nddo-components`](../../modules/nddo/tests/test_components.cpp): Table IV of MNDO within half a unit of its last digit except for $E_{\mathrm{at}}$ and $\rho_2$ of N, where the production $h_{\mathrm{pp}}$ is 0.695 eV rather than 0.70 eV. The historical 0.70 value recovers the printed $\rho_2$. Additive terms are checked at chosen roots with $D/\rho$ from 0.02 to 60 (0.02 omitted in MPFR, where the oracle has no extra digits); charge separations and free-atom determinants are also checked.
- In eight directions at 0.7 to 80 bohr, explicit two-center expressions without point charges or local axes ([`NDI-EQ-103`](../derivations/nddo/two-center-integrals.md#ndi-eq-103), [`NDI-EQ-104`](../derivations/nddo/two-center-integrals.md#ndi-eq-104), [`NDI-EQ-108`](../derivations/nddo/two-center-integrals.md#ndi-eq-108)) agree within 0.02 of the $100\varepsilon$ limit. For formamide, $h$ and the Fock matrices compared with the full array and `scf::spin_fock` are within 0.005 of the limit. The [shifted-step bound](scf.md#m14-steps-with-lowered-occupied-levels) is checked as well.
- Molecules: rotations, reflections, translations, reversed atoms and CO along and near the axes; H 300 Å from H2O; two HF at 200 Å in binary64 and 20000 Å in wide types against [`NDO-EQ-107`](../derivations/nddo/nddo.md#ndo-eq-107); RHF versus UHF; straight C2F2; H, H$^+$ and H$^-$. Four representative molecules are compared across scalar types and with the fixture. Refusals include 19 kinds of damaged or missing parameter files, invalid elements or electron counts, RHF for a triplet, iteration limits and invalid supplied orbitals. Heat is omitted if an atomic value is missing.
- Nine planted faults were all found, with an unchanged copy passing: square charges for $(p_xp_y|p_xp_y)$; total rather than spin density in interatomic exchange; the CODATA bohr in the integrals; the factor of [`MND-EQ-002`](../formulation/nddo/mndo-am1-pm3.md#mnd-eq-002) at H; the $h_{\mathrm{pp}}$ limit applied also in the Fock matrix; reversal of the bond direction in overlap; no disturbance; choosing the highest solution; and the wrong sign of the shift.

- After review 2: two PM3 protons test accepted and refused distance ranges and relative energy limits in binary32, binary64 and binary128. Signed damaged copies test an extra unit and `0e1` as an orbital exponent. Short H2 runs check iteration budgets, and C2F2 and the fixture check the selected count against the history. Synthetic energies check ties, different solutions and failed starts; the fixture checks the two warning conditions separately. Triplet carbon checks first-diagonalization ambiguity, with water and the two hydrogen ions as controls. Formamide checks the shifted-step bound also for RHF with both spins counted.
- Six further planted faults were found in scratch copies: `densities` alone caught total instead of spin density in interatomic exchange and omission of the one-center s–p exchange integral. The targeted checks caught omitted shifted steps in the reported count, an unset ambiguity flag, the old distance check and the old iteration budget.

### Parallel test groups (part B, step 5)

| Type | Molecule coverage before and after grouping | Slater overlap before and after grouping |
| --- | --- | --- |
| binary32 | Four representative fixture molecules, four molecules with all four transformations, CO near the axes, H separated from H2O in all three methods, starts, RHF vs UHF and hydrogen ions. No far HF pair because of cancellation. | All 156 fixture pairs and all other checks in both the ordinary and hostile environments. |
| binary64 | The same as binary32, plus all 208 RHF/UHF fixture entries (including supplied orbitals where present), derived parameters, hashes, refusals and the far HF pair at 200 Å. | Same as binary32. |
| binary128 | Four representative fixture molecules, two small molecules with all four transformations, CO near the axes, H separated from H2O in AM1, straight C2F2 with all three starts (no solo reruns), RHF vs UHF, hydrogen ions and the far HF pair at 20000 Å. | Same full grid and checks. |
| MPFR | Same as binary128. Now uses one calculation per representative molecule for its own fixture comparison and as the reference for the other types; no repeated MPFR calculation for a comparison with itself. | Same full grid and checks. |

The binary64 fixture is split into four disjoint groups; its results for the four representative molecules are reused for the scalar comparisons. Invariance, axis and start/separation checks are separate by type. In binary32 and binary64 the straight C2F2 test still reruns each converged start alone and compares it bit for bit.

Slater pairs are split by alternating rows in each environment; function values, range, symmetry and refusal checks run separately from the pair grid. As before, binary32 omits the function values at $\zeta r=760$; only binary32 and binary64 require that the grid exercise the zero cutoff. Subnormal-distance checks that need a representable subnormal are conditional on the type having one. No limit or binary64 check changed.

<a id="program-results"></a>
## Program for MNDO, AM1 and PM3 (part E, first step)

The [executable contract](../../apps/nddo/tests/test_mahoqc_nddo.py) checks the
common schema, valence counts, split energies and CODATA2022 conversions,
coefficient and density files including an empty beta density, and the scalar
representations in binary32, binary64, binary128 and MPFR (256 and 512 bits).
It exercises the data lookup and SHA-256 check on copied files, the missing-heat
case with a separate data set, every applicable or absent rule, and input and
calculation errors. Restart is checked at the same and changed geometries and
by replay, also in the wider types. Changed method, data digest, atom order,
charge, multiplicity, reference, occupations, payload and metric are refused.
The type and restart tests use a hostile locale and MPFR environment.

The capped PM3 P2 case exercises both different-solutions and failed-start
warnings: at a cap of 12, core and atoms differ by 0.237 hartree, and shifted
does not converge. At the ordinary cap the shifted start also reaches the
lower energy. This tests reporting and selection, not global minimality.

Pi, gpt-6.3-astra reviewed the program: **ACCEPT WITH MINOR CHANGES**. It
compared 39 distinct fixture entries through the executable in binary64 (12
MNDO, 12 AM1, 15 PM3, including UHF ethyl). Maximum absolute differences
were $3.42\cdot10^{-13}$ hartree for energy components, $1.24\cdot10^{-11}$
kcal/mol for heats, $6.00\cdot10^{-10}$ eV for levels, $4.37\cdot10^{-10}$
for net charges and $4.38\cdot10^{-12}$ for spin squared. Seven of those
entries were also checked in binary32, binary128 and MPFR-256 at fixture
precision, not against a wide-precision oracle. No external program was used.

The review fixes qualify both diagnostics in failed-start text, check the
inline and XYZ element locations, and document examples of missed lower
solutions. The binary64 contract compares both AM1 ethyl spin arrays with
the fixture and scales a nonzero AM1 water residual from the capped solver
diagnostic using the published conversion factors. The new checks caught
two independent faults: returning alpha levels for beta, and omitting the
history residual conversion.

The [new regression cases](../../regressions/M000014/README.md) compare three
closed-shell heats with values read on the page images: p. 3904, Table II of
[Dewar et al. (1985)](../references/bibliography.md#dewar-1985), and pp. 222
(conditions) and 234, Table I of [Stewart (1989 II)](../references/bibliography.md#stewart-1989-ii).
The geometries come from our part B reference fixture. These are selected
checks of the executable with print, not new holdouts. No part B holdout was
rerun or rescored. No other program comparison was made, and Slater-shell
symmetry detection was not examined.

| Case | Paper (kcal/mol) | Binary64 (kcal/mol) | Upper bound on difference across four scalar types (kcal/mol) |
| --- | ---: | ---: | ---: |
| MNDO H2 | 0.7 (experimental entry plus printed error) | 0.72405 | 0.025 |
| AM1 H2O | −59.2 | −59.23642 | 0.037 |
| PM3 P2 | 32.0 | 31.99656 | 0.006 |

All 12 paper comparisons passed using `compare-output.py`, with a half-unit
allowance for the last printed digit added by the harness. The PM6 request
returns the expected `unsupported` error in all four types. Provisional self
references from the modified worktree are change detectors only and are not
archived as references from a clean revision.

Four faults planted independently in scratch copies were found: accepting a
source with a different parameter SHA-256, reporting the Gaussian rule at an
isolated atom, leaving the SCF history in method hartree, and dropping the
start warnings. The corresponding unchanged contract tests passed. The
installation test passed in the full release build; both manual samples also
ran from an explicitly moved installation. The M14 tests excluding
regressions passed in all four build configurations: 34 each in `dev` and
`clang`, 57 each in `full` and `full-release`. In `build/full` the slowest
new executable test took below 3 s, with a 45 s limit.
