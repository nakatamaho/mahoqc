# G4: closed-shell Hartree–Fock with gausslets

| Case | Runs |
| --- | --- |
| `gausslet-he-small` | He, 1331 functions; binary32, binary64 |
| `gausslet-h2-small` | H2 at 1.4 bohr, two nuclei on sites, two sets of arrays; binary64 |
| `gausslet-be-small` | Be, two orbitals, 3375 functions; binary64 |
| `gausslet-he-sites` | He on 27 sites with dense matrices; binary64, binary128, MPFR with 256 bits. Its energy has no physical meaning |
| `gausslet-h-refused` | Expected error in binary64: one electron is no closed shell |

Conditions and tolerances: [verification](../../docs/verification/gausslet-executable.md#regressions-samples). [Self references](../../docs/design/regression-harness.md#self-reference) are change detectors only. Checksums, orbitals, error fields and histories are not compared, because they depend on the kernel of the BLAS library.
