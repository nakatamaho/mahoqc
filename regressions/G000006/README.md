# G6: coupled cluster with gausslets

Each case runs all programs before its own first: `mahoqc-gausslet-scf`, `mahoqc-gausslet-mp2` and `mahoqc-gausslet-cc`, by the chain of [reference cases](../../docs/design/regression-harness.md#two-programs). The files between them are made in every run and not taken from a stored one.

| Case | Reference case | Runs |
| --- | --- | --- |
| `gausslet-mp2-he-active` | `gausslet-he-small` | Second-order energy of He with 18 active orbitals asked for and their integrals; binary32, binary64 |
| `gausslet-mp2-be-active` | `gausslet-be-small` | The same for Be, all electrons, 13 active orbitals; binary64 |
| `gausslet-cc-he-small` | `gausslet-mp2-he-active` | CCSD with the defaults; binary32, binary64 |
| `gausslet-cc-be-triples` | `gausslet-mp2-be-active` | CCSD(T) with two occupied orbitals, another seed; binary64 |
| `gausslet-cc-he-sites` | `gausslet-mp2-he-sites` | He on 27 sites; binary64, binary128, MPFR with 256 bits. Its energy has no physical meaning |
| `gausslet-cc-be-refused` | `gausslet-mp2-be-frozen` | Expected error in binary64: the run before wrote no active space |

Conditions and tolerances: [verification](../../docs/verification/gausslet-cc.md#regressions). [Self references](../../docs/design/regression-harness.md#self-reference) are change detectors only. The random vectors are the same in every run, because the seeds are fixed.
