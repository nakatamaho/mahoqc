# M14 notes: MNDO, AM1, PM3 and PM6 for elements without d orbitals

Not normative. Made on 2027-01-01 (part A) by an AI agent, Pi with Claude Opus 5.6; reviewed by Pi with GPT 6.3 Astra and judged by Pi with Claude Opus 5.6 on that day. Results: [overlap](../../formulation/nddo/slater-overlap.md), [two-center integrals](../../formulation/nddo/two-center-integrals.md), [Fock matrices and energies](../../formulation/nddo/nddo.md), [MNDO, AM1 and PM3](../../formulation/nddo/mndo-am1-pm3.md), [PM6](../../formulation/nddo/pm6.md), [design](../../design/nddo.md), [verification plan](../../verification/nddo.md), [parts](../../../ROADMAP.md#m14-parts). **What the papers determine, for each method and element, is in [one table](#result).**

<a id="scope"></a>
## Scope and owner decisions of 2027-01-01

1. Total energy for every supported element. Heat of formation only if the atomic value of every element of the molecule is verified in the literature; otherwise it is left out and the reason is given.
2. Elements without d orbitals first. d orbitals and all 70 elements are a later part of M14.
3. Comparison with the official MOPAC binary as a black box, inputs and outputs only.
4. Pi with Claude Opus implements and judges, Pi with GPT Astra reviews.
5. MNDO, AM1 and PM3 are methods for users next to PM6. Their elements are those whose parameters are printed in the papers at hand: [Dewar and Thiel 1977a](../../references/bibliography.md#dewar-thiel-1977a), [Dewar et al. 1985](../../references/bibliography.md#dewar-1985), [Stewart 1989](../../references/bibliography.md#stewart-1989).

6. Further decisions of that day: the limit of 0.1 eV for PM3, atomic heats of Al, Si, P, S, Cl, Br and I with one decimal (later that day two decimals for the last five in PM3, [U-05](../../../UNDECIDABLES.md)), two starts by default with the lower solution and a warning if they differ (later that day three, U-07), the program for MNDO, AM1 and PM3 before PM6 is complete if useful, the parameters committed as data.
7. For now only the papers. No open point is settled with MOPAC, neither a choice between readings nor a number.

Gradients are M18.

<a id="sources"></a>
## Pages read

All as page images, except where the table says text.

| Source | Pages | For |
| --- | --- | --- |
| [Stewart 2007](../../references/bibliography.md#stewart-2007) | 1173–1184, 1185–1191, 1198, 1206–1212 | Approximations (1177–1179), quantum numbers, tables 3 and 4 for their labels, units and the signs and gaps named below. Pages 1192–1198 of table 4 were searched as text for missing pairs. Pages 1199–1205 and 1213 were not read |
| Its supplement | Tables S1, S2, as text | Heats of formation of atoms and molecules in PM6, PM3 and AM1; bond lengths of diatomic ions of rare gases and of some dimers |
| [Dewar and Thiel 1977a](../../references/bibliography.md#dewar-thiel-1977a) | 4899–4907 | Fock matrix, energies, resonance integrals, derived parameters; p. 4907 has the first page of their paper with the results |
| [Dewar and Thiel 1977b](../../references/bibliography.md#dewar-thiel-1977b) | 89–104, all | Point-charge model |
| [Dewar et al. 1985](../../references/bibliography.md#dewar-1985) | 3902–3906 | Gaussian terms, parameters and heats of AM1, errors of MNDO |
| [Stewart 1989](../../references/bibliography.md#stewart-1989) | 209–220, all | Energy expressions and parameters of PM3 |
| [Stewart 1989, part II](../../references/bibliography.md#stewart-1989-ii) | 222–224, 228, 229, 232, 238 | Printed heats of PM3, MNDO and AM1; the change of 1983 (p. 223); atomic heats of the halogens (p. 238). The other pages of table I through two transcriptions |
| [Bingham et al. 1975](../../references/bibliography.md#bingham-1975) | 1288–1290 | One-center integrals, half-electron method |
| [Oleari et al. 1966](../../references/bibliography.md#oleari-1966) | 99, 100, 102, 104, 105, 107 | One-center quantities and their definition |
| [Stewart 2013](../../references/bibliography.md#stewart-2013) | 11; 6–9 and 12 as text | Form of the pair term; half-electron methods |
| [Pople, Santry and Segal 1965](../../references/bibliography.md#pople-santry-segal-1965) | S129–S135, all | NDDO |
| [Thiel and Voityuk 1992](../../references/bibliography.md#thiel-voityuk-1992) | 392–401 | Replaced integral, unequal quantum numbers; plan of the d part |
| [Thiel and Voityuk 1996](../../references/bibliography.md#thiel-voityuk-1996) | 616–618 | Plan of the d part |

The parameter tables were transcribed twice by other runs, and both versions are equal. The experiments of 2027-01-01 from [here](#experiments) on use these transcriptions; the first ones used numbers entered separately.

Not at hand: the MNDO results of Dewar and Thiel (J. Am. Chem. Soc. 99, 4907) but for their first page, [Dewar and Lo 1972](../../references/bibliography.md#dewar-lo-1972), and the paper of Voityuk and Rösch (2000) that the PM6 paper cites for the pair term.

<a id="result"></a>
## What the papers determine

"Yes" means: the equations and numbers are printed, or are inferred from printed results that exclude the other readings **tried** by clearly more than their rounding. Inferred items carry a letter. They are choices of simple values and forms that the results support, not proofs of them. Nothing was fitted to get a yes. **A "Yes" in the column of heats says what the evidence supports. It does not authorize output:** PM6 gives no heat with an atomic value of one decimal until the owner accepts [point 9](#open-9), and Tl is the weakest case. The last column counts printed results met within 0.15 kcal/mol, or bond lengths within 0.03 Å.

| Method | Element | Total energy | Heat of formation | Tested by |
| --- | --- | --- | --- | --- |
| MNDO | H, C, N, O | Yes | Yes | 34 molecules, 14 radicals and triplets |
| | F | Yes | Yes | 12 molecules |
| | B | Yes | Yes | No printed heat at hand. Integrals and atom agree with the print |
| AM1 | H, C, N, O | Yes | Yes; the atomic values are those of MNDO | 34 molecules, 14 radicals and triplets |
| PM3 | H, C, N, O, F, Si, P, S, Br, I | Yes | Yes; one decimal for Si to I | More than 60 molecules (SF4 misses), 14 radicals and triplets (C2H3 misses) |
| | Al | Yes | Yes, one decimal | AlF3 and AlCl3, and higher SCF solutions of AlF, AlCl, AlH, Al$^+$ |
| | Cl | Yes, with L | Yes, one decimal | 17 molecules |
| PM6 | H, O | Yes, with T | Yes | Molecules with C, N, H |
| | C | Yes, with T and C | Yes, **but not** for molecules with C≡C or a cumulated short C–C bond: the printed heats differ by 6 to 24 and no page says why | The same |
| | N | Yes, with T | Yes, with A. What is a neighbour is not printed | 12 molecules with the term, more than 15 without it |
| | F, Be, Na, Mg, K, Ca, Ga, Sr, In, Hg | Yes, with T and L | Yes, one decimal (F two) | 3 to 12 molecules for each |
| | B | Yes, with T | Yes | 5 molecules; BF3 misses by 0.26 |
| | Li, Zn, Ge, Rb, Cd, Sn, Cs, Ba, Pb, Bi | Yes, with T | Yes, one decimal | 1 to 6 molecules for each |
| | Tl | Yes, with T and L | Yes, one decimal; weaker | Tl(CH3)3 59.5, printed 59.2; bond length of TlF |
| | He, Ne, Ar, Kr, Xe | Yes, with T and L | Atoms zero by definition; no neutral molecule is printed, so no value for one is verified | Bond lengths of 16 of 18 diatomic ions |
| | A pair without numbers in table 4 | No: the paper has none | No | 246 of 496 pairs; none with H, C, N, O or F |
| | The other 39 elements | Later part | Later part | |

T: [factor 2](#factor-two) of the pair term. L: [limit of 0.1 eV](#open-1). C: [form (9) for C–H](#open-2). A: [atoms with the nitrogen term](#open-7). Each is inferred and not printed.

Also inferred: the [Gaussian prefactor](#open-4), the [units of the inner-shell term](#open-6), [core charges and configurations](#open-8).

What stays open from the papers alone: the [alkynes](#alkynes); a [criterion for neighbours](#open-7) of nitrogen; [pairs without numbers](#open-5); why the energies of eight [atoms](#open-9) in table S1 differ; seven [heats of small metal compounds](#leftover); BF3.

<a id="comparison"></a>
## Comparison of the papers

| Subject | Dewar and Thiel 1977 | AM1 1985 | PM3 1989 | PM6 2007 |
| --- | --- | --- | --- | --- |
| One-center integrals | From atomic data | The same | Five fitted numbers | Five fitted numbers |
| Exponents of s and p | Equal | Different | Different | Different; for He, Ne, Ar, Kr, Xe also different $n$ |
| Short-range factor of the cores | One $\alpha$ for an element | The same | The same | $\alpha$ and $x$ for a pair |
| N–H, O–H | Factor $\hat R$ with the $\alpha$ of N or O only, (22) | Not mentioned | Refers to MNDO | $\hat R^2$ in the exponent, (9); quotes MNDO with a factor $\hat R$ at **both** exponentials, (8) |
| Gaussian terms | None | Up to four; inside the bracket with the integral | Two; with $\mathcal Z_A\mathcal Z_B/R$ | One for some elements; units and prefactor not given in the text |
| Inner shells | None | None | None | (7), all pairs |
| Exchange between two atoms | Factor $\tfrac12$ with $P$ | | No factor, (7) | |

<a id="three-methods"></a>
MNDO, AM1 and PM3 have one set of equations and differ in the Gaussian terms and in the numbers ([table](../../formulation/nddo/mndo-am1-pm3.md#shared)). Both later papers say so: AM1 (p. 3905) keeps the formalism of MNDO except for the repulsion between cores, and keeps the one-center integrals; PM3 (p. 212) names the Gaussians as the only difference between MNDO and AM1, and has 18 numbers for an element, 11 for H. In AM1 the widths of the Gaussians were not optimized, most are 5 Å$^{-2}$.

The general statement of the PM6 paper (p. 1177) is that all approximations not named are those of AM1 and PM3.

<a id="experiments"></a>
## Numerical experiments

Programs outside the repository, written from the formulation. They use only numbers printed in the papers. Every geometry was optimized; heats of formation are in kcal/mol, $23.0605$ kcal/mol per eV. "Printed" means the printed heat or the experimental value plus the printed error, which is uncertain by 0.1.

<a id="chno-experiments"></a>
### MNDO and AM1

With the integrals of [1975](../../formulation/nddo/mndo-am1-pm3.md#one-center), $h_{\mathrm{pp}}=0.695$ eV for N, and the printed values of [Dewar et al. 1985](../../references/bibliography.md#dewar-1985) or, marked *, of [part II of PM3](../../references/bibliography.md#stewart-1989-ii):

| Molecule | MNDO, ours | Printed | AM1, ours | Printed |
| --- | ---: | ---: | ---: | ---: |
| H2 | 0.72 | 0.7 | −5.18 | −5.2 |
| CH4 | −11.94 | −11.9 | −8.77 | −8.8 |
| C2H2 | 57.90 | 57.9 | 54.81 | 54.8 |
| C2H4 | 15.42 | 15.3* | 16.48 | 16.5 |
| C4H2 | 103.21 | 103.2 | 106.10 | 106.1 |
| N2 | 8.28 | 8.3 | 11.17 | 11.2 |
| NH3 | −6.37 | −6.4 | −7.28 | −7.3 |
| HCN | 35.33 | 35.3 | 31.01 | 31.0 |
| N2H4 | 14.18 | 14.2 | 13.68 | 13.7 |
| H2O | −60.94 | −60.9 | −59.24 | −59.2 |
| H2O2 | −38.24 | −38.2 | −35.32 | −35.3 |
| CO2 | −75.08 | −75.1 | −79.82 | −79.8 |
| HCOOH | −92.57 | −92.6 | −97.37 | −97.4 |
| HNO2 | −40.66 | −40.7 | −39.40 | −39.4 |
| HNO3 | −17.54 | −17.5* | −37.46 | −37.5* |
| O3 | 48.51 | 48.5 | 37.75 | 37.8 |

34 molecules with H, C, N, O were made. All agree within 0.12 (C2H4, MNDO) and 0.07 for AM1 with one of the two papers. For four values the papers differ, and the later one is met. MNDO: C2H4, error 3.1 in 1985 and 2.9 in 1989, 15.3 against our 15.42; formamide, 5.1 and 4.3, hence −39.4 and −40.2 against our −40.20; HNO3, −17.3 and −17.5 against −17.54. AM1: HNO3, −37.3 and −37.5 against −37.46. Why they differ is not said. Formamide was listed here as unexplained until the row of 1989 (p. 227) was read. 12 fluorine compounds in MNDO, from HF to C2F2, agree with part II within 0.12.

*The change of 1983.* Part II, p. 223, says that the conditions $h_{\mathrm{pp}}=\tfrac12(g_{\mathrm{pp}}-g_{\mathrm p2})$ and [`NDI-EQ-009`](../../formulation/nddo/two-center-integrals.md#ndi-eq-009) were not imposed in the first MNDO calculations. Both forms, calculated:

| | C2H2 | N2 | HCN | C2N2 | CO | C3O2 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| MNDO, neither condition, as in 1977 | 57.34 | 8.05 | 34.95 | 65.89 | −6.16 | −24.12 |
| MNDO, [`NDI-EQ-009`](../../formulation/nddo/two-center-integrals.md#ndi-eq-009) only, N with 0.70 | 57.90 | 8.42 | 35.39 | 66.75 | −5.92 | −23.48 |
| MNDO, both | 57.90 | 8.28 | 35.33 | 66.60 | −5.92 | −23.48 |
| Printed in 1985 | 57.9 | 8.3 | 35.3 | 66.6 | −5.9 | −23.5 |
| AM1, neither | 54.15 | 10.85 | 30.55 | 67.08 | −5.98 | −15.34 |
| AM1, both | 54.81 | 11.17 | 31.01 | 67.94 | −5.67 | −14.57 |
| AM1, printed in 1985 | 54.8 | 11.2 | 31.0 | 67.9 | −5.7 | −14.6 |

So AM1, and MNDO as the papers of 1985 and 1989 use it, have both conditions. The results of 1977 cannot be compared; their paper is not at hand.

<a id="nh-oh"></a>
### N–H and O–H in MNDO, AM1 and PM3

| Form of the factor | MNDO: NH3 | H2O | AM1: NH3 | H2O | N2H4 | PM3: NH3 | H2O | N2H4 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $\hat R$ at the exponential of N or O, [`MND-EQ-002`](../../formulation/nddo/mndo-am1-pm3.md#mnd-eq-002) | −6.37 | −60.94 | −7.28 | −59.24 | 13.68 | −3.06 | −53.42 | 20.66 |
| $\hat R$ at both, as the PM6 paper quotes it | −21.90 | −109.85 | −18.40 | −85.64 | 16.72 | −5.97 | −65.88 | 20.61 |
| No factor | −11.89 | −57.03 | −11.22 | −58.17 | −3.30 | −7.77 | −50.66 | 3.21 |
| Printed | −6.4 | −60.9 | −7.3 | −59.2 | 13.7 | −3.1 | −53.4 | 20.6 |

Result: one form fits all three methods, and each of the others misses by more than 1 in every method.

<a id="pm3-experiments"></a>
### PM3

Part I of PM3 prints no results for molecules. Table S1 in the supplement of the PM6 paper has a reference value and the error of PM3; their sum is the column "printed". Part II of 1989 prints the heats themselves. It gives the same values for these molecules within 0.1, so that they are those of 1989. RHF, the lowest of the solutions found from two starts (eigenvectors of $h$, densities of atoms); for P2 and Br2 only the second start finds the lowest one.

| Molecule | Ours | Printed | Molecule | Ours | Printed | Molecule | Ours | Printed |
| --- | ---: | ---: | --- | ---: | ---: | --- | ---: | ---: |
| H2 | −13.39 | −13.4 | CO2 | −85.03 | −85.1 | P2 | 32.06 | 32.0 |
| CH4 | −13.01 | −13.0 | CH2O | −34.07 | −34.2 | PN | 32.94 | 32.8 |
| C2H2 | 50.72 | 50.6 | HF | −62.77 | −62.7 | H2S | −0.91 | −0.9 |
| C2H4 | 16.64 | 16.7 | F2 | −21.75 | −21.7 | CS | 97.32 | 97.3 |
| N2 | 17.57 | 17.6 | CH3F | −53.83 | −53.8 | CS2 | 36.94 | 36.9 |
| HCN | 32.96 | 32.9 | CF4 | −225.20 | −225.1 | HBr | 5.27 | 5.3 |
| CO | −19.74 | −19.7 | SiH4 | 12.50 | 12.5 | Br2 | 4.85 | 4.9 |
| NH3 | −3.06 | −3.1 | SiF4 | −390.66 | −390.6 | HI | 28.79 | 28.8 |
| H2O | −53.42 | −53.4 | PH3 | 0.26 | 0.2 | AlF3 | −291.56 | −291.5 |

The largest differences are 0.14 (PN), 0.13 (CH2O) and 0.12 (C2H2). They are a little more than the rounding allows. Atomic heats with one decimal (P) and the unknown constants of that calculation can explain it ([point 3](#open-3)). Chlorine and small molecules of aluminium need more explanation; see [point 15](#chlorine) and [point 16](#aluminium).

Against the heats of part II 57 molecules were made, partly the same, among them HNO3, O3, COF2, SO3, SO2F2, POF3, SiCl4, PCl3 and CH3I. 56 agree within 0.1. Four more agree (AlN 75.47, printed 75.5; BrI 15.60, 15.6; C4H2 102.48, 102.5; CH3OH −51.87, −51.9), AlBr3 misses the limit of 0.15 by a little (−85.95, −85.8). SF4 is 7.2 below the print (−192.45, printed −185.3), not explained. Part II, p. 223, takes white phosphorus as the standard state, which moves heats by about 4.2 kcal/mol for each P atom. The atomic heat of P in table S1, 75.6, belongs to the same state, since P2, PH3, PN, POF3 and PCl3 agree with it.

Tested by this: the numbers, quantum numbers up to 5, unequal exponents. Different $n$ of s and p occurs only in PM6 and is tested there by [rare gases](#open-1).

<a id="open"></a>
## What the papers leave open

**Settled** means that the literature, a printed number or mathematics decides. **Inferred** marks what is printed nowhere: printed results single out one reading among those tried, and the others fail by clearly more than the rounding. This does not prove an exact constant or a rule for cases that were not tried; the owner has to accept it. The owner accepted points 1 (PM6), 2, 7 (atoms) and 17 on 2027-01-01. The states for the owner are in [`UNDECIDABLES.md`](../../../UNDECIDABLES.md). **Open** is not decided by the papers. The tests are in the [verification plan](../../verification/nddo.md#published-tests).

The agent that wrote this has probably met programs of this kind in its training. Where it seemed to remember how a program fills one of these gaps, this was not used as a reason. This holds above all for the limit of point 1 and the factor of point 17: the reader should rely on the numbers only. Another agent has [repeated](#repetition) them.

<a id="open-1"></a>
### 1. Additive term $\rho_2$ for $g_{\mathrm{pp}}<g_{\mathrm p2}$. Inferred

$\rho_2$ follows from $h_{\mathrm{pp}}=\tfrac12(g_{\mathrm{pp}}-g_{\mathrm p2})$, and [`NDI-EQ-008`](../../formulation/nddo/two-center-integrals.md#ndi-eq-008) has a solution only for $h_{\mathrm{pp}}>0$. Table 3 has $g_{\mathrm{pp}}<g_{\mathrm p2}$ for He, Be, F, Ne, Na, Mg, Ar, K, Ca, Ga, Kr, Sr, In, Xe, Hg and Tl, 16 of the 30 elements with p functions and no d functions. No paper read says what is then used. Three readings were calculated: a. no quadrupole terms; b. the absolute value of $h_{\mathrm{pp}}$; c. a smallest value, with the 0.1 eV that [chlorine in PM3](#chlorine) gives.

| | a | b | c, 0.1 eV | Printed |
| --- | ---: | ---: | ---: | ---: |
| HF | −68.75 | −65.46 | −63.63 | −63.6 |
| CH3F | −50.13 | −61.79 | −53.57 | −53.6 |
| CF4 | −223.30 | −255.05 | −219.17 | −219.1 |
| NF3 | −26.47 | −47.68 | −29.29 | −29.2 |
| BeH2 | 44.51 | 42.07 | 43.74 | 43.7 |
| NaOH | −45.41 | −75.25 | −46.92 | −47.0 |
| MgH2 | 50.42 | 24.10 | 46.89 | 46.9 |
| KOH | −44.81 | −145.20 | −46.33 | −46.3 |
| CaO | 28.45 | 25.79 | 26.11 | 26.1 |
| GaOH | −45.03 | −50.10 | −49.95 | −50.0 |
| SrO | 0.58 | −0.84 | −1.94 | −2.0 |
| InOH | −27.91 | −37.34 | −31.06 | −31.1 |
| Hg(CN)2 | 98.97 | 18.28 | 91.46 | 91.4 |
| Tl(CH3)3 | 85.4 | 76.7 | 59.5 | 59.2 |

The number was then left free for each molecule. Range that gives the print within 0.1 kcal/mol, in eV, in the branch near 0.1 (several molecules have a second branch elsewhere, which the others exclude):

| F | | Others | |
| --- | --- | --- | --- |
| CF4 | 0.0983–0.1004 | BeH2 | 0.093–0.116 |
| CHF3 | 0.0982–0.1011 | MgH2 | 0.096–0.103 |
| CH2F2 | 0.0963–0.1007 | KH | 0.076–0.110 |
| CH3F | 0.0970–0.1058 | CaO | 0.092–0.109 |
| NF3 | 0.0967–0.1002 | Ga2 | 0.098–0.104 |
| OF2 | 0.0939–0.1006 | SrO | 0.098–0.107 |
| BF | 0.0935–0.1062 | In2 | 0.096–0.103 |
| F2 | 0.0835–0.0995 | Hg(CH3)2 | 0.100–0.103 |
| BF3 | 0.0948–0.0977 | Na2O | 0.101–0.110 |

F2, BF3 and Na2O leave 0.1 out, by less than 0.003 eV, so that no single number meets all within 0.1 kcal/mol. 0.1 is the simple value near all ranges. Those of BF3 have the unexplained [0.26](#leftover).

*Rare gases.* Table S2 has bond lengths of diatomic ions. With c and the core charges of [point 8](#open-8), in Å, printed values in brackets: He–Li$^+$ 2.13 (2.15), He–Na$^+$ 2.27 (2.28), He–K$^+$ 2.89 (2.90), Ne–F$^-$ 3.30 (3.31), Ne–Na$^+$ 2.59 (2.60), Ne–K$^+$ 2.94 (2.94), Ar–Li$^+$ 2.51 (2.52), Ar–F$^-$ 3.30 (3.33), Ar–K$^+$ 3.62 (3.61), Kr–Li$^+$ 2.54 (2.53), Kr–F$^-$ 2.83 (2.82), Kr–Na$^+$ 3.01 (3.00), Kr–K$^+$ 3.48 (3.48), Xe–Li$^+$ 2.90 (2.91), Xe–Na$^+$ 3.26 (3.26), Xe–K$^+$ 3.80 (3.81). Reading a gives for instance Ne–Na$^+$ 2.84 and He–K$^+$ 3.60, b 1.88 and 2.64. Two do not agree: He–F$^-$ 3.62 (2.81) and Xe–F$^-$ 4.2 (1.91); other minima were not searched.

In [`NDO-EQ-008`](../../formulation/nddo/nddo.md#ndo-eq-008) a negative $h_{\mathrm{pp}}$ stays as it is; the results confirm this. No element of this part has $h_{\mathrm{pp}}$ between 0 and 0.1 eV in PM6, so that a rule for negative values and a maximum for all are the same here.

<a id="open-2"></a>
### 2. Short-range factor of C–H. Inferred

The paper gives (9), with $\hat R^2$, for O–H and N–H and (6) for all pairs not named. C–H is not named. Both forms, with the factor of [point 17](#factor-two):

| | CH4 | C2H6 | C2H4 | Allene | CH2O | CH3OH |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| (9) | −12.27 | −15.76 | 15.80 | 37.69 | −20.67 | −48.31 |
| (6) | −21.21 | 93.04 | 105.37 | 150.10 | −27.37 | −29.31 |
| Printed | −12.2 | −15.8 | 15.8 | 37.5 | −20.7 | −48.4 |

So the form of O–H and N–H is taken for C–H. The general form misses by 7 to 113. The factor of the term $9.28\exp(-5.98\hat R)$ of C–C is 1; with 2 ethane would be −13.0 and ethylene 25.0.

<a id="open-3"></a>
### 3. Conversion factors. Inferred for MNDO and AM1, assumed for PM3 and PM6

The PM6 paper prints no factor. In MNDO the separations $D_1$, $D_2$ of five elements (table IV, in Å) follow from the exponents (table III, in atomic units). Within the rounding of all ten values the bohr is between 0.5291665 and 0.5291672 Å. $\rho_0$ of carbon and $g_{\mathrm{ss}}=12.23$ eV then give a hartree between 27.20995 and 27.21003 eV. This means 0.529167 Å and 27.21 eV; the PM3 paper prints 27.21 in its (9) and no length.

With the CODATA 2022 values instead, AM1 heats at fixed geometry change by $-0.02$ kcal/mol for CH4 and $-0.03$ for C2H2. This is below the last digit printed for PM6, so that the published heats cannot decide for small molecules. Repeated in step 1c for ten molecules of PM6: changes of 0.01 to 0.05, no preference. In AM1 the heats of radicals are printed with two decimals: CH3, C2H3, NH2 and CH3NH are 31.260, 64.777, 38.418 and 34.128 with the constants of MNDO, 31.245, 64.749, 38.408 and 34.097 with CODATA, and 31.25, 64.78, 38.41 and 34.12 in print. So the constants of MNDO fit AM1 better than this one alternative. Both constants were changed together, and the conversion to kcal/mol moves the same digits, so that no factor is determined alone. For PM3 the change is 0.00 to $-0.05$ (CF4); it brings C2H2 and CH2O nearer to the print and CF4 farther from it.

The factor from eV to kcal/mol is not printed either. The heat of H$^+$ is $\Delta H_{\mathrm f}^{\mathrm H}-U_{\mathrm{ss}}$. Table S1 gives 311.4 for PM6 and 314.9 for AM1, each with an uncertainty of 0.1 by rounding, hence a factor between 23.051 and 23.064. The value from $N_{\mathrm A}e$, 23.0605 after rounding, is used. With 23.061 the four radicals would be 31.253, 64.768, 38.415 and 34.118; the print does not decide between the two.

<a id="open-4"></a>
### 4. Gaussian terms. Inferred

Three forms are possible: AM1 (1) multiplies them by $\mathcal Z_A\mathcal Z_B(\mathrm{ss}|\mathrm{ss})$, PM3 (4) by $\mathcal Z_A\mathcal Z_B/R$, and it is not said whether $1/R$ is an energy, with $e^2=14.4$ eV Å, or the plain number for $R$ in Å, read as eV. AM1 (1) also prints no minus sign in the exponent, with positive $L$. With the parameters printed for AM1:

| Form | H2 | CH4 | C2H2 |
| --- | ---: | ---: | ---: |
| With the integral | 6.2 | 368 | 263 |
| $1/R$ as an energy | 18.0 | 440 | 378 |
| $1/\hat R$ as a number of eV | −5.18 | −8.77 | 54.81 |
| Printed | −5.2 | −8.8 | 54.8 |

Only the third of these forms meets the print, and the exponent is negative. That of PM3 is printed; its unit is not. PM3 says the same with other numbers, at optimized geometries:

| Form | H2 | CH4 | C2H2 | N2 | CO |
| --- | ---: | ---: | ---: | ---: | ---: |
| With the integral | −5.5 | 584 | 553 | 106 | 285 |
| $1/R$ as an energy | 0.3 | 880 | 796 | 149 | 412 |
| $1/\hat R$ as a number of eV | −13.39 | −13.01 | 50.72 | 17.57 | −19.74 |
| Printed | −13.4 | −13.0 | 50.6 | 17.6 | −19.7 |

In PM6 the label of $a$ is "none". Since the paper says that its approximations are those of AM1 and PM3, the same form is taken.

<a id="open-5"></a>
### 5. Pairs without numbers in table 4. Open

Of the 496 pairs of the 31 elements, 246 have no entry, by the count of both transcriptions. None of them has H, C, N, O or F, and among H to Mg none is missing. The paper does not say whether such a pair has $\chi=0$, the older form (4), for which PM6 has no $\alpha$, or whether the method is not defined. Proposed: the molecule is refused and the pair is named, at any distance.

<a id="open-6"></a>
### 6. Inner-shell term (7). Inferred

- *Charge.* The sentence before it (p. 1178) speaks of the atomic number $Z_A$; the same letter in (4) to (6) means the core charge, our $\mathcal Z_A$. With the core charges the term of N2 would be 0.19 kcal/mol in place of 0.72, and the heat would miss by 0.5.
- *Power.* The sentence says that the size grows with the third power of the atomic number, the formula has the power 1/3. The formula is taken.
- *Units.* Not given. Å and eV are the units of the other core terms. They give 0.72 kcal/mol for N2 at 1.10 Å, 0.14 for a triple bond C–C at 1.20 Å and 0.007 for a single one. With $R$ in bohr all are below 0.01. Of these two Å fits: N2 40.59, with $R$ in bohr 39.99, printed 40.6; O2 41.73, 40.58, 41.7; O3 43.52, 42.31, 43.5; N2O 27.93, 27.00, 27.9; CO2 −84.77, −85.44, −84.9; CO −13.70, −14.16, −13.7; and five more. In kcal/mol instead of eV the term of N2 would be 0.03, in hartree 20; the first misses by 0.7, the second by 19. These numbers are for the fixed distance 1.10 Å.
- *Place.* "Added" to the interaction is read as a separate term, not inside the bracket.

<a id="open-7"></a>
### 7. Nitrogen term (12). Atoms inferred; neighbours open

The units follow from the text: radians by $2\pi$, and kcal/mol by the sentence that a planar atom gets 0.5. The heading says sp$^2$, the text secondary and tertiary amines and that primary amines were right without it. Readings: a. nitrogen with three neighbours of which at most one is H; b. every nitrogen with three neighbours; d. three neighbours, none of them H. Results with a planar nitrogen:

| | Neighbours that are H | Without the term | With it | Printed |
| --- | :---: | ---: | ---: | ---: |
| Formamide | 2 | −40.59 | −41.09 | −40.6 |
| Acetamide | 2 | −55.03 | −55.53 | −55.1 |
| Pyrazole | 1 | 43.48 | 42.98 | 42.8 |
| Imidazole | 1 | 34.65 | 34.15 | 34.1 |
| 1H-Tetrazole | 1 | 80.96 | 80.46 | 80.4 |
| Pyrrole | 1 | 26.44 | 25.94 | 25.7 |
| Succinimide | 1 | −91.13 | −91.63 | −91.9 |
| N-Methylpyrrole | 0 | 25.68 | 25.18 | 25.0 |
| Dimethylformamide | 0 | −40.42 | −40.91 | −41.0 |
| Nitromethane | 0 | −15.75 | −16.25 | −16.3 |
| Nitric acid | 0 | −36.51 | −37.01 | −37.1 |
| Methyl nitrate | 0 | −36.28 | −36.78 | −36.8 |
| NO3$^-$ | 0 | −89.70 | −90.20 | −90.3 |
| N2O4, two atoms | 0 | 10.53 | 9.53 | 9.5 |

For the azoles, succinimide, methyl nitrate, NO3$^-$ and N2O4 "with it" is the planar value minus 0.5 for each atom; for the others the term was in the optimization. NH2 groups exclude b, the rings with N–H exclude d. So a, among these three. The neighbours here are C, N, O and H only, and the atoms are planar. That the rule also holds for other neighbours is an assumption. Ammonia, amines and hydrazines have pyramidal nitrogen, where it is below 0.01, and agree: NH3 −3.13 (−3.1), CH3NH2 −2.37 (−2.4), dimethylamine −3.02 (−3.0), N2H4 15.25 (15.2). In four rings a difference of 0.18 to 0.27 remains, also in allene and cyclopropene (0.19, 0.17), where no nitrogen is present. N-Methylacetamide does not decide: two conformers give the print, one with the term and one without.

**Open:** when an atom is a neighbour, and hence what happens while a bond is made or broken, where the heat of formation is not continuous. *Proposed:* a criterion of our own, stated in the design and the output, for the heat of formation only; $E_{\mathrm{tot}}$ does not have the term.

<a id="open-8"></a>
### 8. Core charges and configurations. Inferred

They are not printed. "Number of valence electrons" (PM3, p. 211) and the functions of table 1 give 1, 2, 3, ... for the groups. For **Zn, Cd, Hg** the filled d shell is not in the basis, hence 2, and hence 3 to 5 for Ga to Bi. For **Ne, Ar, Kr, Xe** p. 1179 says that the valence functions were changed from $n$s, $n$p to $n$p, $(n+1)$s so that the atom can become slightly negative. So the $n$s electrons are not in the basis, the $(n+1)$s function is empty, the core charge is 6 and the configuration $\mathrm s^0\mathrm p^6$. With 8 all functions would be full, which p. 1179 wants to avoid. For He, with 1s and 2p, it is 2 and $\mathrm s^2$. Heats of formation agree with the charges of Zn, Cd, Hg and Ga to Bi. The [bond lengths](#open-1) of the ions were calculated with these charges and quantum numbers only; they agree, but no other charge was tried.

Configurations, by group: $\mathrm s^1$ for H and the alkali metals, $\mathrm s^2$ for He, Be to Ba, Zn, Cd and Hg, $\mathrm s^2\mathrm p^1$ to $\mathrm s^2\mathrm p^5$ for the others but the rare gases. These are the ground configurations of the atoms. The PM3 paper (p. 211) says that ground-state populations are used; the PM6 paper names only that of W.

For PM3 the valence electrons and the principal quantum numbers of the valence shells (3 for Al to Cl, 4 for Br, 5 for I) are confirmed by the heats [above](#pm3-experiments).

<a id="open-9"></a>
### 9. Heats of formation and energies of atoms. Partly open

$E_{\mathrm{at}}$: [`NDO-EQ-010`](../../formulation/nddo/nddo.md#ndo-eq-010) reproduces the printed value of carbon with every digit. Configurations: [point 8](#open-8).

$\Delta H_{\mathrm f}^A$: PM6 prints none. Table IV of MNDO has H 52.102, B 135.70, C 170.89, N 113.00, O 59.559 and F 18.86. Table S1 of PM6 lists the atoms with a reference value of one decimal and the error of PM6. For H, C, N, O and F it is the same value rounded, with error 0.0. So these five values are in the literature with the digits of MNDO. That PM6 uses these digits and not one decimal is a choice; the difference is below 0.05 for each atom.

- For B table S1 has the value 135.7 but an error of −5.5, and another line for the ground term of B with the heat 0.0 and the error 0.0. The same kind of error is there for Mg (−6.5), Ca (−27.0), Zn (−0.7), Ga (−5.9), Cd (−1.5), Ba (−28.1) and Tl (−40.4). The heats of **molecules** agree with the reference value and the ground configuration, and not with the reference value plus the error: BH3 32.77 (printed 32.8), MgH2 46.89 (46.9), CaO 26.11 (26.1), Zn(CH3)2 15.27 (15.2), GaH 46.76 (46.8), Cd(OH)2 −55.83 (−55.8), BaF2 −135.29 (−135.2), Tl(CH3)3 59.5 (59.2). So the energy listed for these atoms is another one than $E_{\mathrm{at}}$. The paper does not say which. For Tl the molecule misses the limit of our tests, so that its value is supported less.
- For He, Li, Be, Ne, Na, Ar, K, Ge, Kr, Rb, Sr, In, Sn, Xe, Cs, Hg, Pb and Bi the error is 0.0 and the value has one decimal only. The error 0.0 of an atom alone proves nothing: in [`NDO-EQ-012`](../../formulation/nddo/nddo.md#ndo-eq-012) the energy of the atom cancels, whatever it is. Molecules of Li, Be, Na, K, Ge, Rb, Sr, In, Sn, Cs, Hg, Pb and Bi [agree](#pm6-experiments).

<a id="atomic-heats"></a>
**MNDO, AM1, PM3.** The values of H, B, C, N, O and F are printed for MNDO. AM1 prints none; its heats of hydrocarbons and those of PM3 for H, C, N, O and F agree with them. For PM3 the values of table S1 with one decimal give the printed heats of SiH4, SiF4, PH3, H2S, CS, CS2, HBr, Br2, HI and AlF3 within 0.06, and so are confirmed for Al, Si, P, S, Br and I; that of Cl too, with [point 15](#chlorine). Part II, p. 238, read on the page image, gives in its text heats of atomization per atom of the halogens: F 18.9, Cl 29.0, Br 26.7 and I 25.5. They are the same numbers. It calls them experimental values, with a reference, and uses them for reactions of atoms with CO. It does not say that PM3 takes them as atomic values, but with the agreement of the molecules the values of Cl, Br and I are supported for PM3 with one decimal. The errors of PM3 for the **atoms** in table S1 are 0.0 except for Al ($-147.0$) and Si ($-2.9$). Our lowest UHF energy of the atom lies below $E_{\mathrm{at}}$ by 50.0 for Al, 72.4 for I and not at all for Si. So the atoms in that table are not simply UHF results, and they are no test.

The owner accepted one decimal for Al, Si, P, S, Cl, Br and I in PM3 on 2027-01-01. Proposed: the same for the elements of PM6, also for the eight with an error for the atom, since their molecules agree; with the digits of the source stored and named in the output. Until the owner accepts this, PM6 gives no heat with these elements.

<a id="open-10"></a>
### 10. Units of the numbers in the special forms. Settled

Table 4 gives $\alpha$ in Å$^{-1}$ for all pairs. In (9) it multiplies $R^2$ and must be Å$^{-2}$. The print stays as it is in the data, with this reading written beside it. The constants 0.0003, 9.28 and 5.98 have no units in the paper. "Similar values at 1 Å" and "about 3 Å" on p. 1177 and 1178 fit to Å only.

<a id="open-11"></a>
### 11. Derived parameters and the replaced integral. Settled

$D_1$ for different quantum numbers follows from the moment, [`NDI-EQ-002`](../../formulation/nddo/two-center-integrals.md#ndi-eq-002), and agrees with (7) and (12) of Thiel and Voityuk. $\rho_1$ and $\rho_2$ are roots of monotonic functions; the papers say only "iterative". Dewar and Thiel have square charges for $(p_xp_y|p_xp_y)$. Thiel and Voityuk, p. 393 to 395, say that [`NDI-EQ-009`](../../formulation/nddo/two-center-integrals.md#ndi-eq-009) is used instead in all standard methods of this kind, for the reason derived in [`NDI-EQ-107`](../../derivations/nddo/two-center-integrals.md#ndi-eq-107). PM6 takes the approximations of AM1 and PM3.

<a id="open-12"></a>
### 12. Open shells. Inferred as a pattern

*What the papers say.* MINDO/3 treats radicals and triplets with the half-electron method (Bingham et al., p. 1290). Part I of PM3, p. 213, mentions the correction for doublets where it speaks of ionization potentials. The paper on PM7, p. 7, says that half-electron methods exist for MNDO with RHF. None says it about its table of heats. So the energy was [derived](../../formulation/nddo/nddo.md#half-electron) and compared, as UHF / half-electron / printed:

| | MNDO | AM1 | PM3 | PM6 |
| --- | --- | --- | --- | --- |
| CH3 | 24.63 / 25.80 / 25.8 | 29.96 / 31.26 / 31.25 | 27.97 / 29.78 / 29.8 | |
| C2H3 | 59.02 / 63.80 / 63.7 | 60.47 / 64.78 / 64.78 | 57.82 / 62.99 / 63.3 | 55.30 / 57.46 / 57.4 |
| C2H5 | 10.56 / 12.84 / 12.8 | 15.50 / 18.15 / 15.48, 18.1 | 14.54 / 17.34 / 17.3 | – / 17.25 / 17.2 |
| NH2 | 36.40 / 37.02 / 37.1 | 37.74 / 38.42 / 38.41 | 35.21 / 35.42 / 35.4 | |
| OH | 0.23 / 0.51 / 0.5 | 0.64 / 0.92 / 1.07, 0.9 | 2.84 / 2.96 / 3.0 | 13.33 / 14.35 / 14.4 |
| CH3O | −5.82 / −0.15 / −0.2 | −9.27 / −3.69 / −3.54, −3.7 | −10.46 / −6.80 / −6.8 | 0.93 / 5.26 / 5.2 |
| HCO | −1.39 / −0.35 / −0.4 | −2.03 / −0.95 / −0.72, −1.0 | −10.21 / −9.26 / −9.3 | −3.94 / −3.56 / −3.6 |
| NO | −0.47 / −0.15 / −0.1 | 0.86 / 1.19 / 1.38, 1.2 | 14.70 / 14.75 / 14.8 | 27.74 / 28.02 / 28.0 |
| NO2 | −6.06 / −4.54 / −4.6 | −16.57 / −14.96 / −14.68, −15.0 | −1.85 / −1.00 / −1.0 | −9.51 / −8.06 / −8.1 |
| CN | 126.37 / 129.29 / 129.3 | 112.29 / 114.39 / 114.4 | 123.34 / 128.01 / 128.0 | 101.57 / 102.16 / 102.3 |
| N3 | – / 102.45 / 102.4 | – / 107.40 / 107.4 | 101.69 / 105.98 / 106.0 | 109.67 / 115.25 / 109.6 |
| CH2, triplet | 73.94 / 77.30 / 77.3 | 77.25 / 80.81 / 80.8 | 71.64 / 75.65 / 75.6 | 74.33 / 75.22 / 74.3 |
| O2, triplet | −15.99 / −15.34 / −15.3 | −27.72 / −27.05 / −27.0 | −4.18 / −4.17 / −4.2 | −17.42 / −16.73 / −16.7 |

CH3NH, half-electron / printed: MNDO 32.81 / 32.7, AM1 34.13 / 34.12, PM3 27.27 / 27.3. Where AM1 has two printed values, the first is of 1985, the second of 1989.

- **As a pattern the printed heats of the 12 radicals, CH3NH included, and two triplets agree with half-electron values.** The 1.2 to 1.3 kcal/mol of CH3 are this difference. Single species do not always decide: O2 and NO in PM3 have two values too close to decide, and N3 was not calculated with UHF in MNDO and AM1, nor C2H5 in PM6.
- C2H3 in PM3 misses by 0.31, not explained.
- Exceptions that agree with UHF, without a proof of how they were made: C2H5 in the AM1 paper (15.50 against 15.48), and N3 and triplet CH2 in the PM6 column of table S1. So that table mixes both, and a radical of it is a test only after the kind is known.
- The AM1 values of 1985 of radicals with oxygen are 0.15 to 0.28 above ours and above those of 1989, which we meet. Cause not known.
- CH2 and O2 test UHF only with the two exceptions above. N3 and CH2 in PM6 are two printed checks of UHF.

<a id="open-13"></a>
### 13. One-center integrals of MNDO and AM1. Settled

Table I of [Bingham et al. 1975](../../references/bibliography.md#bingham-1975) has them. All numbers that MNDO prints follow from them with every digit ([derivation](../../derivations/nddo/mndo-am1-pm3.md#bingham)), and the heats [above](#chno-experiments) agree. AM1 and PM3 name [Oleari et al. 1966](../../references/bibliography.md#oleari-1966) instead. That paper has other quantities, which contain half of the exchange integral, and no exchange integrals; its $g_{\mathrm p2}$ of oxygen leads to 12.335 eV and not 12.98. The fixed $U_{\mathrm s}$ of N and O in AM1, −71.86 and −97.83 eV, however, are numbers of 1966.

<a id="oxygen"></a>
### 14. $U_{\mathrm s}$ of oxygen in MNDO. Inferred

$-99.644309$ eV, where table III prints $-99.643.09$: [`MND-EQ-106`](../../derivations/nddo/mndo-am1-pm3.md#mnd-eq-106). The heats of ten molecules with oxygen agree.

<a id="chlorine"></a>
### 15. $\rho_2$ of chlorine in PM3. Inferred, accepted by the owner

Chlorine has $g_{\mathrm{pp}}=7.522215$ and $g_{\mathrm p2}=7.504154$ eV, hence $h_{\mathrm{pp}}=0.00903$ eV. [`NDI-EQ-007`](../../formulation/nddo/two-center-integrals.md#ndi-eq-007) has a solution, $\rho_2=2.410$ bohr, but the heats printed in table S1 are not obtained. Here only the value of $h_{\mathrm{pp}}$ in the condition for $\rho_2$ of chlorine was varied from 0.003 to 1 eV, with a new geometry for each:

| Molecule | $h_{\mathrm{pp}}=0.00903$ | 0.05 | 0.1 | 0.2 | Printed | Range of $h_{\mathrm{pp}}$ for the print $\pm0.1$ |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| HCl | −19.70 | −19.86 | −20.45 | −21.40 | −20.5 | 0.095 to 0.114 |
| Cl2 | −8.88 | −10.15 | −11.55 | −13.65 | −11.6 | 0.098 to 0.106 |
| ClF | −19.89 | −20.66 | −21.71 | −23.26 | −21.7 | 0.094 to 0.105 |
| CCl4 | −1.81 | −16.54 | −25.91 | −36.68 | −26.0 | 0.0999 to 0.1013 |
| AlCl3 | −118.32 | −119.82 | −122.04 | −125.24 | −122.1 | 0.099 to 0.104 |
| BrCl | −0.66 | −2.23 | −3.22 | −4.38 | −3.2 | 0.093 to 0.105 |
| ICl | 14.39 | 12.14 | 10.77 | 9.21 | 10.8 | 0.094 to 0.104 |

The seven ranges have 0.0999 to 0.1013 eV in common. The reading is a smallest value of 0.1 eV, [`MND-EQ-003`](../../formulation/nddo/mndo-am1-pm3.md#mnd-eq-003). A largest value of $\rho_2$ as a length, 1.372 bohr, would do the same for chlorine, but is excluded: aluminium, with $h_{\mathrm{pp}}=0.113$ eV, has $\rho_2=2.210$ bohr, and with 1.372 AlF3 gets −312.63 instead of −291.56 (printed −291.5). No other element of PM3 has $h_{\mathrm{pp}}<0.1$ eV.

*Independence.* The agent seemed to remember that a limit of this kind exists in programs. The number above is the result of the variation and uses only printed heats.

*Since 1989.* Part II prints the same heats for these seven molecules. Nine more of its chlorine compounds were calculated with 0.1 eV and agree within 0.1, among them COCl2 −49.05 (−49.1), OCl2 −16.22 (−16.2), PCl3 −88.41 (−88.5) and SiCl4 −156.35 (−156.4). [PM6](#open-1) needs the same number. The owner accepted the limit for PM3 on 2027-01-01 on the condition of an independent repetition. It was made on that day and [agrees](#repetition).

<a id="aluminium"></a>
### 16. Aluminium in PM3, and several RHF solutions. Found, not stated in any paper

AlF3 and, with point 15, AlCl3 agree with the print; AlF, AlCl and AlH do not if the lowest solution is taken. The RHF equations of PM3 have several solutions there. They were searched from 62 starts at fixed distances, and the **second** one has the printed heat and bond length:

| | Lowest solution | Second solution | Printed |
| --- | ---: | ---: | ---: |
| AlF | −77.6, 1.75 Å | −50.1, 1.65 Å | −50.1, 1.65 Å |
| AlCl, with point 15 | −52.2, 2.34 Å | −5.5, 1.95 Å | −5.5, 1.95 Å |
| AlH | 52.8, 1.59 Å | 70.1, 1.66 Å | 70.1 |
| Al$^+$, closed shells | 147.5, 3s$^2$ | 279.8, 3p$^2$ in one orbital | 279.8 |

In the second solution of AlF the s function of Al has 0.1 electrons instead of 2. So the numbers of aluminium and the equations are right, and the printed heats of these four belong to a solution that is not the lowest. AlCl is an eighth molecule that supports point 15.

Consequences: a printed heat is a test of the equations only together with the solution it belongs to. A start from the eigenvectors of $h$ is not enough: for P2 and Br2 it ends in a solution 120 and 67 kcal/mol too high. AlI, AlI3 and I2 have many solutions close to each other; they were not settled and are no tests. What the program does about this is a [decision of the design](../../design/nddo.md#scf).

<a id="factor-two"></a>
### 17. Factor 2 in the pair term of PM6. Inferred

(5), (6), (9) and (10) print $1+x_{AB}\exp(\dots)$, and (10) of the paper on PM7 repeats it. With this H2 collapses to −80.9 kcal/mol (printed −25.7) and CO2 to −585 (−84.9). A factor $k$ in front of $x_{AB}$ was varied, with a new geometry each time. The range of $k$ that gives the print within 0.1:

| | Printed | $k=1$ | $k=2$ | Range of $k$ |
| --- | ---: | ---: | ---: | --- |
| H2 | −25.7 | −80.9 | −25.73 | 1.9982–2.0032 |
| N2 | 40.6 | −219.3 | 40.59 | 1.9996–2.0006 |
| CO | −13.7 | −298.0 | −13.70 | 1.9994–2.0005 |
| H2O | −54.3 | −359.8 | −54.29 | 1.9994–2.0006 |
| NH3 | −3.1 | −318.1 | −3.13 | 1.9997–2.0006 |
| CO2 | −84.9 | −584.9 | −84.77 | 1.9993–1.9999 |

They cover the pairs H–H, N–N, C–O, O–H, O–O, N–H and both forms (6) and (9). CO2 leaves 2 out by 0.0001, so that five of the six ranges contain it. The simple value 2 is taken. It also has a plain meaning. The older form (4) has one exponential for each of the two atoms; for two equal atoms this is $1+2\exp(-\alpha R)$, and (5) replaces the two terms by one pair term, $x=1$ being the old form. All results of PM6 in these notes have this factor.

*Independence.* The agent had met this method before in its training and seemed to remember a factor. The evidence is the table alone. Another agent [repeated](#repetition) it.

<a id="alkynes"></a>
### 18. Short C–C bonds in PM6. Open

| | Ours | Printed | Difference | C–C of ours, Å |
| --- | ---: | ---: | ---: | --- |
| C2H2 | 44.88 | 56.7 | 11.8 | 1.203 |
| Propyne | 33.55 | 45.4 | 11.9 | 1.205 |
| 2-Butyne | 23.37 | 35.1 | 11.7 | 1.207 |
| Vinylacetylene | 57.36 | 69.1 | 11.7 | 1.207 |
| C4H2, two triple bonds | 87.16 | 110.8 | 23.6 | 1.208 |
| C4N2 | 116.43 | 128.2 | 11.8 | 1.211 |
| HCCF | 9.56 | 21.4 | 11.8 | 1.201 |
| C2F2 | −21.10 | −9.2 | 11.9 | 1.199 |
| LiCCH | 67.74 | 79.6 | 11.9 | 1.200 |
| C3H3$^+$, propargyl | 268.58 | 280.4 | 11.8 | 1.230 |
| C2H3$^+$ | 255.62 | 261.5 | 5.9 | 1.250 |
| C3 | 178.12 | 183.9 | 5.8 | 1.281 |
| C3O2 | −42.69 | −24.9 | 17.8 | 1.276 |
| Allene | 37.69 | 37.5 | −0.2 | 1.300 |
| Ketene | −18.39 | −18.5 | −0.1 | 1.304 |
| C2N2 | 74.24 | 74.2 | 0.0 | 1.398 |

The paper says on p. 1178 that yne groups came out too stable by about 10 kcal/mol and presents the added term of (10) as the remedy. (10) is in our values, and the [repetition](#repetition) finds nearly the same with it: 11.90, 11.86 and 11.84 for acetylene, propyne and 2-butyne, where the table has 11.82, 11.85 and 11.73. The printed heats have something more: about 5.9 times 1, 2, 3 or 4. It does not change with the bond length among the triple bonds, and the bond lengths of C2H2 and propyne agree with table S2. So it does not look like a further exponential in the distance; a step or a plateau is not excluded. No page read mentions it. No reading of the literature can be given, and no number is taken from the table.

Consequence: $E_{\mathrm{tot}}$ follows the printed equations. For molecules with such a bond our heat of formation would not be that of the published method. The owner decided on 2027-01-01 to leave it out and say why. This needs a limit for the C–C distance. 1.29 Å separates the molecules above; it is a rule for leaving out a number and says nothing about bonds. No correction is made and nothing is fitted.

<a id="pm6-experiments"></a>
<a id="leftover"></a>
### 19. All results of PM6, and differences without an explanation

139 molecules and radicals with 25 elements were calculated with one set of rules: factor 2, (9) for C–H, limit 0.1 eV, inner shells in eV and Å, no nitrogen term. 110 agree with table S1 within 0.15 kcal/mol ([each of them](../../verification/nddo.md#cases)), among them LiH, Li2O, BeF2, NaF, MgF2, CaF2, Ga2, GaF3, GeF4, RbF, SrF2, Cd(OH)2, In2, InF3, SnH4, SnF4, CsF, Ba(OH)2, BaF2, HgF2, PbH4, PbF2, BiH3 and BiF3. The other 29:

- 10 with [short C–C bonds](#alkynes), 2 that need the [nitrogen term](#open-7).
- 7 whose printed heat belongs to another solution or structure, which was found: Be2 144.7 and Na2 34.7, higher or collapsed solutions; K2 42.7 and Cs2 19.6, UHF triplets; NaCN 28.0, Na on the side of C; Ca(OH)2 −133.5 and Sr(OH)2 −132.2, linear structures that are not minima. KCN has K at C.
- 3 that miss by 0.17 to 0.26: allene, cyclopropene, BF3.
- 7 not explained: Li2 43.2 (printed 31.0), LiOH −58.8 (−58.1), Mg2 (67.5; our solution with the printed bond length of 1.70 Å has −80.8), Ca2 75.4 (73.3; one UHF solution has 73.2), Hg2 29.2 (27.0), GeF2 −131.5 (−127.6) and Rb2 83.4 (10.4). Six of the seven are not met by any of the solutions found from 10 to 30 starts. Elements Li, Ca, Hg, Ge, Rb and Mg have other molecules that agree, so that their numbers and equations are not in doubt.

Calculated for the nitrogen term and outside the 139, also missed: aniline 21.69 (22.1), urea −49.20 (−48.2), 1,2-dimethylhydrazine 14.51 (13.2). Other conformers or structures were not searched. Ethylamine, methylhydrazine and 1,1-dimethylhydrazine agree. Dimethylthallium cation falls apart in our calculation (71, printed 221.0); the [repetition](#repetition), from another start, finds the bound ion at 221.04.

Na2 shows that table S1 itself can be inconsistent: its heat is that of a structure with 1.22 Å, while table S2 has 3.05 Å.

<a id="repetition"></a>
### 20. Independent repetition of points 1, 2, 7, 15, 17 and 18

Made on 2027-01-01 by another AI agent (Pi, GPT 6.3 Astra) with a program of its own: overlaps by quadrature, charges placed one by one, other optimizers. It had the papers and copies of three formulation files and was told none of the numbers sought. The copies did mention that PM3 and PM6 have an inferred lower limit, without its value. **Both agents said before their calculations that 0.1 eV seemed familiar to them.** The targets for PM6 are mostly from a table of the supplement with two decimals, so that "rounding" means 0.005 there and 0.05 for PM3.

| Subject | Molecules | Common range within 0.1 kcal/mol | Within the rounding |
| --- | --- | --- | --- |
| $h_{\mathrm{pp}}$ of Cl in PM3 | HCl, Cl2, CH3Cl, CH2Cl2, CHCl3, CCl4 | 0.0999 to 0.1013 eV | 0.1002 to 0.1005; 0.1 misses the last digit of CCl4 |
| The same for F, Be, Na, Mg in PM6 | HF, CH3F, CF4, F2, BeH2, NaH, MgH2 | 0.0990 to 0.1011 eV | None; F2 disagrees with the other three of F |
| Factor $k$ of the pair term | H2, N2, O2, H2O, NH3, CO | 1.99992 to 2.00045 | 1.999985 to 2.000008 without O2, whose last digits are not met |
| $k$ with $\hat R^2$ for C–H | CH4, C2H4, C2H6 | None | None; with $k=2$ the heats are −12.29, 15.76, −15.80, printed −12.15, 15.71, −15.82 |

- Without the quadrupoles, or with the absolute value of $h_{\mathrm{pp}}$, the heats of these F, Be, Na and Mg compounds miss by 0.6 to 36. The general form for C–H misses by 9 to 109, the printed pair term by 55 to 340.
- **Second set**, the same agent and program, later on the same day, for K, Ca, Ga, Sr, In, Hg and Tl. With 0.1 eV the 13 heats of KH, KF, KOH, CaO, CaF2, GaH, GaF, SrO, SrF2, InH, InF, HgF2 and Hg(CH3)2 are met within 0.07, Tl(CH3)2$^+$ within 0.04, and Tl(CH3)3 misses by 0.19. All but the last have the common range 0.0994 to 0.1028 eV within 0.1 kcal/mol; Tl(CH3)3 alone gives 0.0979 to 0.0993. Within the rounding there is no common value. Without the quadrupoles the misses are 0.2 to 25. With the absolute value they reach 99, but for gallium, where $\tfrac12|g_{\mathrm{pp}}-g_{\mathrm p2}|=0.1045$ eV, the print does not separate the two readings. For **He, Ne, Ar, Kr and Xe** the limit rests on the run of the author only.
- *Nitrogen term*, 13 molecules. Without it formamide, acetamide, ammonia and dimethylamine are met, and dimethylformamide, nitromethane, nitric acid, N-methylpyrrole, pyrrole, imidazole and pyrazole miss by 0.49 to 0.60; with it these seven agree within 0.10, pyrrole within 0.104. This supports the rule of [point 7](#open-7) and excludes: all nitrogen atoms with three neighbours, amines only, two carbon neighbours, and no hydrogen. It does not prove the rule. A further condition that the atom be planar would fit as well, ammonia and dimethylamine do not decide, and trans and cis N-methylacetamide support opposite answers, the print naming neither.
- With (10) as printed but for the factor 2, acetylene, propyne and 2-butyne come out 11.90, 11.86 and 11.84 too low, HCN and N2 within 0.002. No further rule was found in the paper or the supplement.

So published numbers support, on these conditions and with these exceptions, the simple values 0.1 eV and 2 and the squared distance among the alternatives tried. They do not prove an exact constant.

<a id="d-part"></a>
## For the later part with d orbitals

Seen so far, not complete:

- Integrals with d functions use charges of other shape ($\tilde Q$ of Thiel and Voityuk), coefficients next to the charges, and no multipoles above the quadrupole. s and p functions keep the model of this part, also on an atom with d functions (1992, p. 395).
- One-center integrals: $F^0_{\mathrm{sd}}$ and $G^2_{\mathrm{sd}}$ are in table 3, the others follow from exponents $z_{\mathrm sn},z_{\mathrm pn},z_{\mathrm dn}$. Whether the printed $g$ of transition metals are data or results is to be settled.
- $\rho(\mathrm{core})$ is in table 3 for some elements, with the unit bohr$^{-1}$, though it is a length. What holds without an entry is to be settled.
- Table 4 has pairs with Gd, and tables 1 and 3 have no Gd.
- Si–O has a form of its own, (11). The factor 2 of [point 17](#factor-two) has to be tested for it, and for d elements.
- Transition metals have configurations that matter for $E_{\mathrm{at}}$; that of W is named on p. 1176.
- $h_{\mathrm{pp}}$ in table 3 against the limit of 0.1 eV, for each element.

<a id="misprints"></a>
## Places in the print that do not agree with our derivation

Working table for the [list of misprints](../../references/misprints.md). The first reader saw the places on the page images, but tables S1 and S2 as converted text. A second reader saw all of them as images on 2027-01-01. The list itself is kept there, with the classes and the later entries; an entry is no evidence for a rule inferred above.

| Source | Place | In the print | Ours | Evidence |
| --- | --- | --- | --- | --- |
| Dewar and Thiel 1977a | p. 4905, table III, $U_{\mathrm{ss}}$ of O | $-99.643.09$ | $-99.644309$ | [`MND-EQ-106`](../../derivations/nddo/mndo-am1-pm3.md#mnd-eq-106) |
| Dewar and Thiel 1977b | p. 92, (10) | Two of four factors under the root without a factorial sign | Four factorials | (12) of the paper |
| | p. 96, formula after (22), no number | $(D_2^A)^2$ | $(D_2^A)^4$ | Dimension; [`NDI-EQ-008`](../../formulation/nddo/two-center-integrals.md#ndi-eq-008) |
| | p. 95, (17) | Sum over charges without their signs | Signs of the charges | (25) of the paper |
| | p. 102, (57), last term | $(R-D_1^A+a_{11}^2]$ | $(R-D_1^A+D_1^B)^2+a_{11}^2]$ | (25) of the paper; [`NDI-EQ-103`](../../derivations/nddo/two-center-integrals.md#ndi-eq-103) |
| | p. 103, (65), last term | $-(-e^2/8)$ and $a_{zz}$ | $-e^2/8$ and $a_{22}$ | [`NDI-EQ-103`](../../derivations/nddo/two-center-integrals.md#ndi-eq-103); with the print the limit for large $R$ is wrong |
| Thiel and Voityuk 1992 | p. 393, (9) | Exponent $1/2$ of the bracket | $-1/2$ | (12) of Dewar and Thiel; [`NDI-EQ-105`](../../derivations/nddo/two-center-integrals.md#ndi-eq-105) |
| | p. 397, (22) to (26) | Exponents $1/2$ | $-1/2$ | Dimension; (17) of Dewar and Thiel |
| | p. 397, (24) to (26) | $D^2/2$ and $D^2$ | $D^2$ and $2D^2$ | [`NDI-EQ-007`](../../formulation/nddo/two-center-integrals.md#ndi-eq-007); numbers of carbon: 0.620 eV with ours, 0.267 with the print, 0.62 is given |
| | p. 397, (24) | $8h_{\mathrm{pp}}=4F^2/25$ | $24F^2/25$ | $h_{\mathrm{pp}}=3F^2/25$ |
| Dewar et al. 1985 | p. 3903, $F(A)$, $F(B)$ | $\exp[L(R-M)^2]$ with $L>0$ | Negative exponent | Our AM1 heats; (4) of PM3 |
| | p. 3903, (1) | Gaussians multiplied by the integral | By $1/\hat R$, in eV | Our AM1 heats; (4) of PM3 |
| Stewart 1989 | p. 211, (9) | $1/R$ under the root | $R^2$ | [`NDI-EQ-004`](../../formulation/nddo/two-center-integrals.md#ndi-eq-004); dimension; with the print the integral would not vanish for large $R$. The rest of (9) agrees |
| | p. 211, (6), (7) | Exchange without $\tfrac12$ | $\tfrac12$ with the full density | [`NDO-EQ-005`](../../formulation/nddo/nddo.md#ndo-eq-005), [`NDO-EQ-006`](../../formulation/nddo/nddo.md#ndo-eq-006) |
| | p. 214, (15) | $\langle\psi\vert H+F\vert\psi\rangle$ | $\langle\psi\vert F\vert\psi\rangle$ | [`NDO-EQ-002`](../../formulation/nddo/nddo.md#ndo-eq-002) |
| | p. 214, (17) and the text below | $\delta(\lambda,s_k)$ in the formula, $\phi(\lambda,s_k)$ in its explanation | One name | The text explains the symbol of (17) |
| | p. 218, range of $b$ | 2.0–6.0 Å | Å$^{-2}$ | (4) of the paper |
| Stewart 1989, part II | p. 228, "HS$^-$, hydrogen sulfide" | Negative charge | No charge | The row above is the ion HS$^-$ with another heat |
| | p. 229, CH3F, "trifluoromethane (+)" | Name | Fluoromethane (+) | The formula; CHF3 has its own row |
| Stewart 2013 | p. 11, (10) | $x_{AB}$ without a factor | To be tested with PM7 | The same expression as in PM6 |
| Dewar et al. 1985 | p. 3905, text | One-center integrals assigned by Oleari | Those of Bingham et al. 1975 | [Point 13](#open-13) |
| | p. 3904, table II, errors of MNDO for ethylene and formamide | 3.1; 5.1 | 2.9; 4.3 | Part II of Stewart (1989), and our heats |
| | p. 3905, table V, radicals with O, and C2H5 | 1.07, −3.54, −0.72, 1.38, −14.68; 15.48 | 0.92, −3.69, −0.95, 1.19, −14.96; 18.15 | [Point 12](#open-12); the values of 1989 agree with ours |
| Bingham et al. 1975 | p. 1290, table I, $g_{\mathrm{pp}'}$ of O | 12.98 | 12.335 from Oleari | [Comparison](../../derivations/nddo/mndo-am1-pm3.md#bingham). MNDO uses 12.98 |
| Stewart 2007 | p. 1178, sentence before (7) | "Third power" | Power 1/3 | (7) of the paper |
| | pp. 1177–1178, (5), (6), (9), (10) | $x_{AB}$ without a factor | $2x_{AB}$ | [Point 17](#factor-two) |
| | p. 1178, heading "O–H and N–H" | C–H not named | Also C–H | [Point 2](#open-2) |
| | Table S1, heats with C≡C | | Ours 11.8 lower | [Point 18](#alkynes) |
| | Tables S1, S2, Na2 | Heat of one structure, bond length of another | | [Point 19](#leftover) |
| | p. 1178, (8) | Factor $R$ at both exponentials | At that of N or O only | (22) of Dewar and Thiel 1977a, which it quotes |
| | Table 3 | Unit bohr$^{-1}$ of $\rho(\mathrm{core})$ | bohr | (33) of Thiel and Voityuk |
