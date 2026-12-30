# M10: MP2 gradients

One directory per input: the [second-order energy](#energy) of ROHF and [gradients, optimization and frequencies](#gradients).

<a id="energy"></a>
## Second-order energy of ROHF

Part A0 adds the second-order energy of an ROHF determinant with `mahoqc-mp2`; see the
[manual](../../docs/manual/mahoqc-mp2.md#rohf-second-order-energy) and the [verification record](../../docs/verification/mp2.md#rohf-step-2-results). Unless noted a case is ROHF
in binary64 with one thread, symmetry on and all electrons correlated.

| Input | What distinguishes the case |
| --- | --- |
| [NH2](mp2-rohf-nh2-all/input.json), [frozen core](mp2-rohf-nh2-core/input.json) | ${}^2B_1$ in 6-31G at the geometry of Knowles et al.; occupations given, since automatic filling ends in ${}^2A_1$. The Hartree–Fock and the correlation energy with a frozen core are published |
| [O2](mp2-rohf-o2-core/input.json) | Triplet in 6-31G with two frozen orbitals of each spin; occupations given |
| [N](mp2-rohf-n-core/input.json) | An atom with degenerate species, 6-31G, one frozen orbital of each spin |
| [H2 triplet](mp2-rohf-h2-triplet/input.json) | No beta electron, cc-pVDZ |
| [Li](mp2-rohf-li/input.json) | 6-31G, also binary32, binary128 and MPFR(256). Symmetry off: when the case was made, binary32 with symmetry was refused for some OpenBLAS kernels because of a [lost product](../../docs/verification/mp2.md#rohf-step-2-binary32); since 2026-12-27 it [runs](../../docs/verification/mp2.md#m6-range) |
| [Water](mp2-rohf-water/input.json) | A closed shell given as ROHF, spherical STO-3G; the doubles are those of [`mp2-rhf-water`](../M000006/mp2-rhf-water/input.json), the singles of the size of the squared SCF residual |
| [O2, split core](mp2-rohf-split-core/input.json) | Expected error: six orbitals are whole copies for alpha, but cut the $\pi_u$ level of beta |
| [Memory limit](mp2-rohf-memory/input.json) | Expected error: the plan is above one MiB. An atom with five functions and numbers of 40960 bits, the only type of this case, since a larger basis takes too long with sanitizers |

The [harness](../../docs/design/regression-harness.md#mp2-checks) also checks each record by itself and the reference against the archive. Published values are applied with half a unit of
their last digit and $10^{-9}$ hartree ([rule and settings](../../docs/verification/mp2.md#rohf-published)); two other energies of the same paper
[do not agree](../../docs/verification/mp2.md#rohf-step-2-published) and are no references. The published energy of Li3 is no case, since a run takes 68 s with sanitizers; the
[long check](../../docs/verification/README.md#test-run-time) `cc-rohf-mp2-published-li3` tests it.

<a id="gradients"></a>
## Gradients, optimization and frequencies

Twelve cases of `mahoqc-mp2-gradient` (`mp2-grad-*`), `mahoqc-optimize` (`mp2-opt-*`) and `mahoqc-frequencies` (`mp2-freq-*`), added in part F. Binary64, one thread and symmetry on if nothing else is said. The last column says what a case exercises; after *alone* stands what no other case of the tree does. The program tests cover much of this too.

| Input | Calculation | Exercises |
| --- | --- | --- |
| [Water, core](mp2-grad-rhf-water-core/input.json) | RHF, 6-31G, one frozen orbital, order two. **External** energies | One spin-summed response with frozen–active multipliers, the energy-weighted density as a file. *Alone:* the matrix of order two for RHF as a file |
| [Water, dropped mode](mp2-grad-rhf-water-dropped/input.json) | RHF, 6-31G, cutoff 0.1 of the overlap, order two, symmetry off | The energy-weighted density as a file. *Alone:* the two terms `truncation`, which are zero in all other cases, and densities for fewer orbitals than functions |
| [Methane](mp2-grad-rhf-methane/input.json) | RHF, STO-3G, Td | *Alone:* degenerate species in the energy, the response and the gate of the covariance |
| [NH2, UHF](mp2-grad-uhf-nh2/input.json) | ${}^2B_1$, 6-31G, all electrons, occupations given. **External** energies | The response of two spins in blocks of symmetry |
| [NH2, UHF, types](mp2-grad-uhf-nh2-types/input.json) | ${}^2A_1$, STO-3G, one frozen orbital, order two with all six files, symmetry off; binary32, binary64, **binary128** | The energy-weighted density as a file. *Alone:* every type but MPFR, digits lost in one type; the unrelaxed files, so that the sign of an element is seen; three different spin blocks of order two for UHF |
| [NH2, ROHF, core](mp2-grad-rohf-nh2-core/input.json) | ${}^2B_1$, 6-31G, one frozen orbital, order two. **External** energies | Frozen semicanonical orbitals that are mixtures of the common ones. *Alone:* amplitudes turned into the common frame for the matrix of order two |
| [CH2, ROHF](mp2-grad-rohf-ch2/input.json) | Triplet, 6-31G*, all electrons. **External** energies | *Alone:* d functions in the contraction with the derivative integrals; two open orbitals |
| [Water, exhausted](mp2-grad-rhf-water-exhausted/input.json) | One step of the response allowed | *Alone:* expected error `not_converged`, an unfinished response gives no gradient |
| [Water, optimization](mp2-opt-rhf-water-core/input.json) | RHF, STO-3G, one frozen orbital, C2v | The path of the optimizer with MP2: corrected energies, frozen sets carried from point to point. The archive has a refused trial; the harness checks each row for consistency and not that a trial is refused |
| [NH2, optimization](mp2-opt-uhf-nh2/input.json) | UHF, ${}^2B_1$, STO-3G, all electrons | The same for two spins, and the form without a cut |
| [BCl, exchange](mp2-opt-rhf-bcl-exchange/input.json) | RHF, STO-3G, three frozen orbitals, from 5.4 bohr | *Alone:* expected error at evaluation 2, [frozen and active orbitals change places](../../docs/manual/mahoqc-optimize.md#exchange-of-frozen-orbitals) |
| [NH2, frequencies](mp2-freq-rohf-nh2-core/input.json) | ROHF, ${}^2B_1$, STO-3G, one frozen orbital, at its optimized geometry | *Alone:* the stencil with MP2: reference with symmetry, 18 displaced points without, frozen semicanonical orbitals between them |

*References.* Self references from clean `897a6c7`, CODATA2022, kernel Haswell: change detectors. The four **external** pairs are total energies of PySCF 2.15.1, of the determinant and with the second order, at the geometries that the [plan](../../docs/verification/mp2-gradients.md#rohf-forces-external) fixes for the comparison of the gradients.
Each `external/pyscf.json` is the input written for that program, with the basis data of this repository; [`mp2-total-energies.py`](../../tools/blackbox/mp2-total-energies.py) runs it from the start of that program itself. The harness stores single numbers of other programs and no arrays; the gradients were compared component by component in the [record](../../docs/verification/mp2-gradients.md#part-d-step-3).

*Tolerances.* `comparison.json` has the reason beside each. Energies and gradients carry those of the [M5](../M000005/README.md) and [M6](../M000006/README.md) cases. Densities over functions, natural occupations and whole traces have 64 residual thresholds of the response, $9\cdot10^{-10}$ in binary64.
Not compared are the elements of the packed files, whose orbitals have free phases; of each spin block the harness compares the [Frobenius norm](../../docs/design/regression-harness.md#mp2-gradient-files), and that of relaxed minus unrelaxed if both files exist. The response has steps and a residual that rounding can change, and the rows of an optimization likewise: they are only checked for consistency.
In binary32 a term of the correlation gradient, up to 0.07 hartree/bohr, has the tolerance 0.007, so that only a gross change is seen there.

NH2 of the types is the state in which the automatic filling ends. No case has a dropped mode with a core, MPFR, a restart or an optimization in a wide type; the [tests of the programs](../../docs/verification/mp2-gradients.md#part-e-step-2-tests) have them.
