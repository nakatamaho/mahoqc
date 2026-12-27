# M10: MP2 gradients

One directory per input. Part A0 adds the second-order energy of an ROHF determinant with `mahoqc-mp2`; see the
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
