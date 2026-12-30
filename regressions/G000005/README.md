# G5: second-order energy with gausslets

Each case runs `mahoqc-gausslet-scf` with the input of its [reference case](../../docs/design/regression-harness.md#two-programs) of G4 first and then `mahoqc-gausslet-mp2`; the files of the reference are made in every run and not stored.

| Case | Reference case | Runs |
| --- | --- | --- |
| `gausslet-mp2-he-small` | `gausslet-he-small` | He, 14 functions cut to 9; binary32, binary64 |
| `gausslet-mp2-h2-small` | `gausslet-h2-small` | H2, functions at both nuclei; binary64 |
| `gausslet-mp2-be-frozen` | `gausslet-be-small` | Be with a frozen core; binary64 |
| `gausslet-mp2-he-sites` | `gausslet-he-sites` | He on 27 sites, with an active space, its integrals and files; binary64, binary128, MPFR with 256 bits. Its energy has no physical meaning |
| `gausslet-mp2-h2-refused` | `gausslet-he-sites` | Expected error in binary64: the reference belongs to another molecule |

Conditions and tolerances: [verification](../../docs/verification/gausslet-mp2.md#regressions). [Self references](../../docs/design/regression-harness.md#self-reference) are change detectors only. The random vectors are the same in every run, because the seed is fixed.
