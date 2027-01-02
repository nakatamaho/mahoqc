# Undecidables

What the published papers do not determine, and what MahoQC does about it. This
file lists gaps, contradictions and missing numbers in the definition of a
method. It defines no mathematics: the formulation stays in
[`docs/formulation/`](docs/formulation/README.md), and misprints with their
evidence stay in [`docs/references/misprints.md`](docs/references/misprints.md).

## Rules

- A gap is never filled silently, from memory, or from the source code or
  parameter files of another program
  ([`SOURCE_INDEPENDENCE.md`](SOURCE_INDEPENDENCE.md)).
- **Papers first** (owner decision, 2027-01-01). Until it is known how far the
  papers alone lead, no entry is settled with the output of another program.
- A reading counts as inferred only if published numbers exclude the other
  readings by clearly more than their rounding. It is then named as inferred in
  the manual and in the output of the program.
- What stays open is refused with an error that names the reason, or left out of
  the result with a stated reason.
- An entry is not deleted when it is settled. Its state changes, with the
  evidence and the date.

| State | Meaning |
| --- | --- |
| **Open** | The sources at hand do not decide |
| **Inferred** | No paper states it; published numbers single it out |
| **Settled** | A source at hand answers it |
| **Accepted** | The owner accepted a stated choice |

State of 2027-01-01. The evidence below is from trial calculations by AI agents,
reviewed and judged by AI agents. No method listed here is implemented yet. U-01,
U-08 in part, U-09 and U-20 were [determined a second
time](docs/notes/nddo/m14-pm6-notes.md#repetition) by another agent with its own
program, who was not told the numbers. Both agents said beforehand that the
0.1 eV of U-01 and U-08 seemed familiar, the first one also the factor of U-20.
The published numbers single out these simple values among the alternatives
tried; they do not prove an exact constant.

## MNDO, AM1 and PM3 (M14)

| ID | What is not determined | State | What MahoQC does |
| --- | --- | --- | --- |
| U-01 | PM3, chlorine: with the integrals as printed, seven molecules miss the published heats of formation by 0.8 to 24 kcal/mol. With a lower limit of 0.1 eV for $h_{\mathrm{pp}}=\tfrac12(g_{\mathrm{pp}}-g_{\mathrm{p2}})$ in the condition for the quadrupole term all seven agree within 0.1. CCl4 alone gives 0.0999 to 0.1013 eV. No paper at hand states such a limit | Accepted by the owner, 2027-01-01 | Uses the limit, named as inferred. The condition of the owner, an independent repetition, is met: six molecules give 0.0999 to 0.1013 eV for 0.1 kcal/mol. Within the rounding of the print the range is 0.1002 to 0.1005, so that the last digit of CCl4 is not met. Nine more chlorine compounds agree |
| U-02 | MNDO, $U_{\mathrm{ss}}$ of oxygen is printed as `-99.643.09`, with a stray point and a digit missing. The printed energy of the atom, with the one-center integrals of Bingham, Dewar and Lo (1975), gives −99.644309 eV. The same calculation returns the printed values of B, C, N and F with every digit | Inferred | Uses −99.644309 eV, named as inferred. Heats of molecules with oxygen agree |
| U-03 | AM1, N–H and O–H: the paper does not say whether the special form of MNDO is kept | Inferred, 2027-01-01 | The form of MNDO, with the factor at N or O only: NH3 −7.28, H2O −59.24 kcal/mol, printed −7.3 and −59.2; the other forms miss by 1 to 26 |
| U-04 | Open shells: no paper says how the published heats of radicals were calculated. For CH3, UHF is 1.2 (MNDO) and 1.3 kcal/mol (AM1) below the published values | Inferred as a pattern, 2027-01-01 | The half-electron energy meets the printed heats of 12 radicals and two triplets in up to four methods. Exceptions: N3 and CH2 in PM6 and C2H5 in AM1 (1985) agree with UHF instead, which does not prove how they were made; C2H3 in PM3 misses by 0.3; O2 and NO in PM3 do not decide. The program calculates UHF; the manual has to say that printed heats differ |
| U-05 | Atomic heats of formation of Al, Si, P, S, Cl, Br and I are known only with one decimal, from the supplement of the PM6 paper; part II of PM3 prints the same for Cl, Br and I | Accepted by the owner, 2027-01-01 | Uses them with the printed digits and names the source. The standard state of P is white phosphorus (part II, p. 223). Found later the same day: table S5 of that supplement prints two decimals for five of them, P 75.57, S 66.40, Cl 28.99, Br 26.74 and I 25.52 kcal/mol, not for Al and Si. With 26.74 for Br, SiBr4 and AlBr3 in PM3 are met. **The owner decided on 2027-01-01** to use the two-decimal values for these five in PM3; Al and Si keep one decimal. The choice was made after a holdout had been missed and [does not change their score](docs/verification/nddo.md#after-decision) |
| U-06 | MNDO, C2H4: 15.42 calculated, 15.64 from the error published in 1985, in kcal/mol | Settled, 2027-01-01 | Part II of PM3 (1989) prints an error that gives 15.3, which is met within 0.12. Why the two papers differ is not said |
| U-07 | Aluminium compounds (AlF, AlCl, AlH, Al$^+$): the published heats belong to higher self-consistent solutions, and no paper says so | Open | Three starts by default: from $h$, from atoms, and one with [lowered occupied levels](docs/design/nddo.md#third-start); the lowest solution is taken, with a warning if they differ (owner decisions, 2027-01-01). The owner accepted the disturbance of at most $10^{-4}$ hartree on 2027-01-02, **before the examples of review 2 were known**. Its settings were chosen after seeing results on fixture molecules. The [third start](docs/design/nddo.md#third-start) is a heuristic that can leave an unstable solution but need not. Its disturbance follows function indices, so it depends on atom order and orientation. Both spins get the same disturbance; UHF with equal spin counts does not search for broken spin symmetry. Equal energies and no warning are not proof of the lowest solution. At most `min(max_iterations / 2, max_iterations - 2)` shifted steps are taken (integer division). Of the 208 fixture entries only, PM3 AlN is the one missed lowest known solution, by 40.8 kcal/mol. The owner accepted that result on 2027-01-02 with the warning and this record; no fourth start. See the [module trials and review examples](docs/verification/nddo.md#module-starts). The reference program's [rescue](docs/verification/nddo.md#two-starts) inside a run is not a separate start. |
| U-25 | Published heats not met: SF4 (−192.45 calculated, −185.3 printed) and C2H3 (62.99, 63.3) in PM3, radicals with O in the AM1 paper of 1985 (0.15 to 0.28, those of 1989 are met). Formamide in MNDO is settled, 2027-01-01: −40.20 misses −39.4 of 1985 and meets −40.2 of 1989 | Open | Recorded as unexplained; diagnostics in the tests, never counted as passed. AlBr3, −85.95 with the first atomic heat of Br, is −85.83 with that of U-05 and no longer missed. HCCOH has its own entry, U-28 |
| U-28 | PM3, HCCOH: 14.0 kcal/mol calculated, 23.2 printed (part II of 1989, p. 226). The errors printed in the same row for MNDO and AM1 give 19.3 and 24.5; calculated are 12.5 and 18.9. So the three methods were compared for this row, and each is too low, by 9.2, 6.8 and 5.6. Straight C–O–H and two other isomers do not fit. Whether the row has an error, another structure or another solution is not known | Accepted by the owner, 2027-01-01, as unexplained | Recorded as a [difference of the print](docs/references/misprints.md#mis-stewart1989b-4), not as a proved error. The holdout PM3-103 is not met and is never counted as met; it does not keep part B open. No parameter or rule is changed for it |

## PM6 (M14)

| ID | What is not determined | State | What MahoQC does |
| --- | --- | --- | --- |
| U-08 | Quadrupole term for elements with $g_{\mathrm{pp}}<g_{\mathrm{p2}}$: the condition that defines it has no solution. Among the elements without d functions these are He, Be, F, Ne, Na, Mg, Ar, K, Ca, Ga, Kr, Sr, In, Xe, Hg and Tl | Inferred; accepted by the owner, 2027-01-01 | The limit of U-01 meets printed heats of molecules with ten of these elements within 0.1 kcal/mol, Tl(CH3)3 within 0.3, and bond lengths of ions of He, Ne, Ar, Kr and Xe. The [repetition](docs/notes/nddo/m14-pm6-notes.md#repetition) covers 11 elements: F, Be, Na and Mg give 0.0990 to 0.1011 eV for 0.1 kcal/mol, K, Ca, Ga, Sr, In, Hg and Tl(CH3)2$^+$ 0.0994 to 0.1028. Last digits of F2 and others are not met, Tl(CH3)3 misses by 0.19, and for Ga the absolute value fits nearly as well. He, Ne, Ar, Kr and Xe rest on the run of the author |
| U-09 | C–H: the text gives the general core–core form, but the printed pair parameters look like those of N–H and O–H, which have a form of their own | Inferred; accepted by the owner, 2027-01-01 | The form of N–H and O–H: CH4 −12.27, C2H4 15.80 kcal/mol, printed −12.2 and 15.8; the general form gives −21 and 105. The repetition agrees but misses the last digit of CH4, −12.29 against −12.15. |
| U-10 | Planar nitrogen correction: the paper does not define to which atoms it applies, or what counts as a bond | Atoms inferred and accepted by the owner, 2027-01-01; neighbours open | Nitrogen with three neighbours of which at most one is H, from 14 molecules with planar nitrogen and C, N, O and H as neighbours. The same rule for other neighbours, a criterion of MahoQC for a neighbour, and the term as part of the heat of formation only are choices, proposed. The repetition supports the atoms with 13 molecules (pyrrole by 0.104) but does not prove them: a further condition that the atom be planar would fit as well, and N-methylacetamide does not decide |
| U-11 | Element pairs without parameters in table 4 | Open | The molecule is refused and the pair is named |
| U-12 | Inner-shell repulsion term: the units are not stated, and the formula has the letter used for the core charge $\mathcal Z$ before, while the text speaks of the atomic number $Z$ | Inferred, 2027-01-01 | Atomic number, as the sentence before the formula says, ångström and eV. With bohr N2, O2, O3 and eight more miss by 0.3 to 1.2 kcal/mol; with core charges N2 would miss by 0.5, with kcal/mol for eV by 0.7 |
| U-13 | Conversion factors: PM6 and AM1 print none, PM3 27.21 eV but no length. MNDO used 0.529167 Å and 27.21 eV, recovered from its tables. No paper prints the factor from eV to kcal/mol | Open for PM6 and for the length of PM3; inferred for AM1, 2027-01-01 | The two factors of MNDO, and 23.0605 kcal/mol from the constants of the SI. AM1 heats of four radicals, printed with two decimals, agree within 0.01 and miss by up to 0.03 with CODATA values; the single factors are not determined. In PM6 the effect is below the print |
| U-14 | Atomic heats of formation: not printed. H, C, N, O and F agree with MNDO after rounding. The supplement gives one decimal for others, and is inconsistent for B, Mg, Ca, Zn, Ga, Cd, Ba and Tl | Inferred, 2027-01-01 | The digits of MNDO for H, C, N, O and F, a choice. Molecules of the eight elements agree with the reference value of the supplement and not with its line for the atom; Tl is supported less. One decimal; to be accepted by the owner, until then no heat |
| U-15 | Se and Te have d quantum numbers in table 1, but no d parameters in table 3 | Open | To be studied with the d functions |
| U-16 | Gd has 13 pairs in table 4, but no parameters of its own | Open | Gd is refused |
| U-20 | Pair term (5), (6), (9), (10): printed is $1+x\exp(\dots)$. With it the published heats are missed by 50 to 500 kcal/mol | Inferred; accepted by the owner, 2027-01-01 | Uses $2x$, named as inferred. Five of six printed heats contain 2 in their range for 0.1 kcal/mol, CO2 stops at 1.9999. The repetition gives 1.99998 to 2.00001 from H2, N2, CO, H2O and NH3 within the rounding, and 1.9999 to 2.0005 for 0.1 kcal/mol with O2, whose last digits are not met. |
| U-21 | Molecules with C≡C, and C3, C2H3$^+$, C3O2. The paper says (p. 1178) that alkynes came out about 10 kcal/mol too stable and presents the added C–C term of (10) as the remedy. With that term the published heats are still higher than the equations give: the repetition finds 11.90, 11.86 and 11.84 kcal/mol for acetylene, propyne and 2-butyne, the author 11.82, 11.85 and 11.73, and 6 or 18 for C3, C2H3$^+$ and C3O2. No page read states a further term | Open; omission decided by the owner, 2027-01-01 | Total energy as printed; no heat of formation, with the reason. No correction and no fit |
| U-22 | Published heats of Li2, LiOH, Mg2, Ca2, Hg2, GeF2 and Rb2 (0.7 to 148 kcal/mol) and BF3 (0.26) are not met, while other molecules of the same elements are. Nor are aniline, urea and 1,2-dimethylhydrazine (0.4 to 1.3), other structures not searched | Open | Recorded as unexplained differences |
| U-23 | Gaussian core terms of AM1, PM3 and PM6: prefactor and its unit. AM1 prints the integral as the factor, PM3 prints $1/R$ without a unit, PM6 refers to both | Inferred, 2027-01-01 | $\mathcal Z_A\mathcal Z_B$, the core charges, over the number of ångströms, as electron volts. The two other forms miss H2, CH4 and C2H2 by 8 to 900 kcal/mol in AM1 and PM3. For PM6 it is the same form by reference |
| U-24 | PM6, core charges $\mathcal Z$ and configurations of the atoms: not printed but for W | Inferred, 2027-01-01 | Valence electrons outside the filled d shell, ground configuration; for Ne, Ar, Kr and Xe 6 and $\mathrm s^0\mathrm p^6$, by the functions of table 1 and p. 1179. Heats and bond lengths agree; other charges were not tried |
| U-26 | Published bond lengths of He–F$^-$ (2.81 Å) and Xe–F$^-$ (1.91 Å) against 3.62 and 4.2 calculated | Open | Recorded; other minima were not searched |
| U-27 | For the part with d functions: whether (11) for Si–O and pairs of d elements need the factor of U-20, what holds without an entry for $\rho(\mathrm{core})$, and whether the printed $g$ of transition metals are data or results | Open | To be studied with the d functions |

## Expected in later milestones

Not studied yet; named so that they are not forgotten.

| ID | Subject |
| --- | --- |
| U-17 | M15, PM6-D3H4: the $C_6$ coefficients of the D3 dispersion model are referred to a home page, next to a program, not printed in the paper |
| U-18 | M16, PM7: the sources of its hydrogen-bond and dispersion terms (Korth 2010, PM6-DH+; Jurečka et al. 2007) are not at hand. Its (10) prints the pair term without the factor of U-20 |
| U-19 | M17, g-xTB: the preprint does not say where the element parameters are published |

## Sources

Oleari, Di Sipio and De Michelis 1966 (`10.1080/00268976600100161`); Dewar and
Thiel 1977 (`10.1021/ja00457a004`, `10.1007/BF00548085`); Bingham,
Dewar and Lo 1975 (`10.1021/ja00839a001`); Dewar, Zoebisch, Healy and Stewart
1985 (`10.1021/ja00299a024`); Stewart 1989 (`10.1002/jcc.540100208`,
`10.1002/jcc.540100209`); Stewart 2007 (`10.1007/s00894-007-0233-4`) with its
supplement.
