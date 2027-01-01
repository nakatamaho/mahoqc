# M11: CCSD and CCSD(T) gradients

One directory per input: `mahoqc-cc-gradient` (`cc-grad-*`), `mahoqc-optimize` (`cc-opt-*`) and `mahoqc-frequencies` (`cc-freq-*`), added in part F. Binary64, one thread and symmetry on if nothing else is said. After *alone* stands what no other case of the tree does. The program tests cover much of this too.

| Input | Calculation | Exercises |
| --- | --- | --- |
| [Water, core](cc-grad-rhf-water-core/input.json) | RHF CCSD(T), 6-31G, one frozen orbital | The equations of the closed shell with the converted source of the triples, frozen–active multipliers; the relaxed and the energy-weighted density as files |
| [NH2, UHF](cc-grad-uhf-nh2/input.json) | ${}^2B_1$, CCSD, 6-31G, all electrons, occupations given | Spin blocks without triples, the relaxed density of each spin as a file |
| [NH2, ROHF, core](cc-grad-rohf-nh2-core/input.json) | ${}^2B_1$, CCSD(T), 6-31G, one frozen orbital, order two | Semicanonical orbitals and the turn into the common ones. *Alone:* the matrix of order two with full weights of the triples in spin blocks as a file |
| [H4, types](cc-grad-rhf-h4-types/input.json) | RHF CCSD(T), STO-3G, no symmetry, order two with all six files; binary32, binary64, binary128, MPFR(256) | *Alone:* every type, digits lost in one type; the unrelaxed files, so that the sign of an element is seen; a large triples correction, $-2.7\cdot10^{-3}$ hartree |
| [Memory](cc-grad-memory/input.json) | Water, cc-pVDZ, two MiB, order two | *Alone:* expected error, the plan of a phase that `mahoqc-cc` does not have is refused before the first iteration |
| [Exhausted](cc-grad-exhausted/input.json) | Water, a threshold of the multipliers that binary64 cannot reach | *Alone:* expected error `not_converged` of the multipliers after amplitudes that have converged |
| [Water, optimization](cc-opt-rhf-water-core/input.json) | RHF CCSD(T), STO-3G, one frozen orbital, C2v | The path of the optimizer: corrected energies, frozen sets carried from point to point, rows |
| [NH2, optimization](cc-opt-uhf-nh2/input.json) | UHF CCSD, ${}^2B_1$, STO-3G, all electrons | The same for two spins, without a cut and without triples |
| [Water, frequencies](cc-freq-rhf-water-core/input.json) | RHF CCSD(T), STO-3G, one frozen orbital, at its optimized geometry | *Alone:* the stencil with coupled cluster: reference with symmetry, 18 displaced points without |

The planned optimization of F2 in cc-pVDZ is not here: it takes 41 s in Release and 476 s with sanitizers ([record](../../docs/verification/cc-gradients.md#part-f-f2-case)); by owner decision of 2027-01-01 it is the long check `cc-published-values-f2` instead. Its distances and those of HO2 are compared with [published values](../../docs/verification/cc-gradients.md#part-f-published) by [`cc-published-values.py`](../../tools/reference/cc-published-values.py), outside the suite.

*References.* Self references from clean `64bb648`, CODATA2022, kernel Haswell, are change detectors and no evidence. No case has an external reference: the energies of these models have theirs in [M9](../M000009/README.md), and gradients of another program do not exist here ([open points](../../docs/verification/cc-gradients.md#open)).

*Harness.* Besides the tolerances every output is checked [by itself and against the archive](../../docs/design/regression-harness.md#cc-gradient-checks): sums, signs, thresholds in effect, rows, plans, warnings, and the norm of each spin block of the packed files, whose orbitals have free phases. Iteration counts and residuals can change with rounding and are only checked for consistency.

*Tolerances.* `comparison.json` has the reason beside each: energies as in M9, corrected energies two energy-change thresholds, gradients 40 default thresholds ($6\cdot10^{-10}$ hartree/bohr in binary64), densities 64. That of the triples in binary32 was set after the first run, whose error was above the estimate.
