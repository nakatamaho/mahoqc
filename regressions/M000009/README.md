# M9: coupled cluster

One directory per input. The names below follow the [verification record](../../docs/verification/cc.md#regressions). Unless
noted a case is CCSD(T) in binary64 with one thread; CCSD is part of the same output. See the [manual](../../docs/manual/mahoqc-cc.md).

| Cases | Runs |
| --- | --- |
| `cc-water-r-*`, `cc-water-2r-*` | cc-pVDZ at $R$ and $2R$: `-ccsd` (that model alone), `-triples` and `-blocks` (closed shell and spin orbitals), `-core` and `-core-blocks` (one frozen pair). Published CCSD energies, all electrons |
| `cc-ch2-triplet-uhf`, `-rohf`, `cc-ch2-singlet-rhf`, `-blocks` | 26 Cartesian functions given as inline shells, carbon 1s frozen. Published CCSD and CCSD(T) energies, and for ROHF and RHF the published SCF energy |
| `cc-nh2-uhf-*`, `cc-nh2-rohf-*` | A radical in 6-31G in its state ${}^2A_1$, where automatic filling ends, not in the ground state ${}^2B_1$; `-all` electrons and `-core`; for ROHF the occupied–virtual Fock elements are not zero |
| `cc-o2-rohf-core` | Triplet in 6-31G, two frozen pairs: the larger ROHF case, in which the Fock term of (T) for equal spins contributes $-7.6\cdot10^{-5}$ hartree. Also binary32, with 18 orbitals the case in which the [default of `cc_residual`](../../docs/design/cc.md#default-cc-residual) depends on their number |
| `cc-n2-rhf-core`, `cc-n-rohf-core` | A linear molecule and an atom, with degenerate species |
| `cc-h2-rhf-fci`, `cc-h2-uhf-triplet` | Two electrons in cc-pVDZ, the triplet without a beta electron, against the full CI cases `ci-h2-singlet-fci` and `ci-h2-triplet-fci` of `mahoqc-ci` |
| `cc-li-rohf-binary128` | Li in 6-31G, also binary32 and binary128 |
| `cc-lih-rhf-mpfr` | LiH in STO-3G, also MPFR-256 |
| `cc-acetylene-off` | Acetylene in 6-31G without symmetry, two frozen pairs; [metric step](../../docs/verification/scf.md#metric-cases) between M9 and M10. The program of M9 [refuses](../../docs/verification/cc.md#reference-metric) it with most OpenBLAS kernels |
| `cc-water-rhf-exhausted`, `cc-methane-split-core`, `cc-nh2-uhf-closed`, `cc-water-r-memory` | Expected errors only: `not_converged`, a core that splits a degenerate level, the closed-shell equations for UHF, a memory limit below the plan |

[Self references](../../docs/design/regression-harness.md#self-reference) from clean `2304e03`, CODATA2022, are change detectors only; those of `cc-o2-rohf-core` in binary32 and of `cc-acetylene-off` are from the later commits that they name.
The [external references](../../docs/design/regression-harness.md#external-reference) are the
[published values](../../docs/verification/cc.md#published-values); the singlet energies in Table I of Watts, Gauss and Bartlett are printed with the integer part $-38$ and
[read with $-39$](../../docs/verification/cc.md#published-ch2); the Hartree–Fock energy of the singlet, from Bauschlicher and Taylor, is used as printed. Besides the listed quantities the harness applies the
[CC checks](../../docs/design/regression-harness.md#cc-checks): the record of each run by itself, invariants against the archive, the two
formulations against each other, full CI, and the bound of the verification record for published values.
Amplitudes, the number of iterations and the rows of the history are not compared.

O2 and N2 give their occupations, because automatic filling from the core guess splits a degenerate level there and
descends to a subgroup.
