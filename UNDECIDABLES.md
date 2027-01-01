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
| **Accepted** | The owner accepted a stated choice |

State of 2027-01-01. The evidence below is from trial calculations by AI agents
that are not yet reviewed. No method listed here is implemented yet.

## MNDO, AM1 and PM3 (M14)

| ID | What is not determined | State | What MahoQC does |
| --- | --- | --- | --- |
| U-01 | PM3, chlorine: with the integrals as printed, seven molecules miss the published heats of formation by 0.8 to 24 kcal/mol. With a lower limit of 0.1 eV for $h_{\mathrm{pp}}=\tfrac12(g_{\mathrm{pp}}-g_{\mathrm{p2}})$ in the condition for the quadrupole term all seven agree within 0.1. CCl4 alone gives 0.0999 to 0.1013 eV. No paper at hand states such a limit | Inferred; accepted by the owner | Uses the limit, named as inferred. An independent repetition of the calculation is required first |
| U-02 | MNDO, $U_{\mathrm{ss}}$ of oxygen is printed as `-99.643.09`, with a stray point and a digit missing. The printed energy of the atom, with the one-center integrals of Bingham, Dewar and Lo (1975), gives −99.644309 eV. The same calculation returns the printed values of B, C, N and F with every digit | Inferred | Uses −99.644309 eV, named as inferred |
| U-03 | AM1, N–H and O–H: the paper does not say whether the special form of MNDO is kept | Open | To be tested with published heats |
| U-04 | Open shells: no paper says how the published heats of radicals were calculated. For CH3, UHF is 1.2 (MNDO) and 1.3 kcal/mol (AM1) below the published values. A half-electron calculation is likely, not proved | Open | Published heats of radicals are not used as strict references |
| U-05 | Atomic heats of formation of Al, Si, P, S, Cl, Br and I are known only with one decimal, from the supplement of the PM6 paper | Accepted by the owner | Uses them with the printed digits and names the source |
| U-06 | MNDO, C2H4: 15.42 calculated, 15.64 from the published error, in kcal/mol. AM1 agrees for the same molecule | Open | Recorded as an unexplained difference |
| U-07 | Aluminium compounds (AlF, AlCl, AlH, Al$^+$): the published heats belong to higher self-consistent solutions, and no paper says so | Open | Two starts by default, the lower solution is taken, a warning if they differ (owner decision, 2027-01-01) |

## PM6 (M14)

| ID | What is not determined | State | What MahoQC does |
| --- | --- | --- | --- |
| U-08 | Quadrupole term for elements with $g_{\mathrm{pp}}<g_{\mathrm{p2}}$: the condition that defines it has no solution. Among the elements without d functions these are He, Be, F, Ne, Na, Mg, Ar, K, Ca, Ga, Kr, Sr, In, Xe, Hg and Tl | Open | The limit of U-01 is tested, unchanged, with published heats. Refused until then |
| U-09 | C–H: the text gives the general core–core form, but the printed pair parameters look like those of N–H and O–H, which have a form of their own | Open | To be tested with published heats of hydrocarbons. Refused until then |
| U-10 | Planar nitrogen correction: the paper does not define to which atoms it applies, or what counts as a bond | Open | Not part of the energy; the output says so |
| U-11 | Element pairs without parameters in table 4 | Open | The molecule is refused and the pair is named |
| U-12 | Inner-shell repulsion term: the units and the meaning of $Z$ are not stated | Open | Atomic number, ångström and eV are proposed; to be tested with N2 and C2H2 |
| U-13 | Conversion factors: none is printed. MNDO used 0.529167 Å and 27.21 eV, recovered from its tables | Open | The same factors are assumed; the effect is about 0.03 kcal/mol in two small molecules |
| U-14 | Atomic heats of formation: not printed. H, C, N, O and F are verified. The supplement gives one decimal for others, and is inconsistent for B, Mg, Ca, Zn, Ga, Cd, Ba and Tl | Open | A heat of formation is given only for verified elements |
| U-15 | Se and Te have d quantum numbers in table 1, but no d parameters in table 3 | Open | To be studied with the d functions |
| U-16 | Gd has 13 pairs in table 4, but no parameters of its own | Open | Gd is refused |

## Expected in later milestones

Not studied yet; named so that they are not forgotten.

| ID | Subject |
| --- | --- |
| U-17 | M15, PM6-D3H4: the $C_6$ coefficients of the D3 dispersion model are referred to a home page, next to a program, not printed in the paper |
| U-18 | M16, PM7: the sources of its hydrogen-bond and dispersion terms (Korth 2010, PM6-DH+; Jurečka et al. 2007) are not at hand |
| U-19 | M17, g-xTB: the preprint does not say where the element parameters are published |

## Sources

Dewar and Thiel 1977 (`10.1021/ja00457a004`, `10.1007/BF00548085`); Bingham,
Dewar and Lo 1975 (`10.1021/ja00839a001`); Dewar, Zoebisch, Healy and Stewart
1985 (`10.1021/ja00299a024`); Stewart 1989 (`10.1002/jcc.540100208`,
`10.1002/jcc.540100209`); Stewart 2007 (`10.1007/s00894-007-0233-4`) with its
supplement.
