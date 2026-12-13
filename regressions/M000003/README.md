# M3 Hartree–Fock regressions

The [M4 schema migration](../../docs/design/symmetry.md#coordinated-migration)
sets symmetry explicitly off for every M3 case and echo. `historical_off`
identifies migrated results without a new detection or any regenerated data.

All cases run `mahoqc-scf` in binary32, binary64, binary128 and MPFR-256
when the types are enabled. The success cases are neutral and use spherical AOs.

| Method | Cases |
| --- | --- |
| RHF | `scf-rhf-h2-sto3g`, `scf-rhf-h2-631g`, `scf-rhf-h2-ccpvdz`, `scf-rhf-water-sto3g`, `scf-rhf-water-631g`, `scf-rhf-water-ccpvdz` |
| UHF | `scf-uhf-oh-sto3g`, `scf-uhf-li-sto3g` |
| ROHF | `scf-rohf-oh-sto3g`, `scf-rohf-li-sto3g` |

Self references detect changes in energies, discrete counts, AO densities and
open-shell spin diagnostics, not in orbital signs or iteration history. They
are not independent verification. The separate check compares occupied spin
projectors across binary32 and binary64, including the OH azimuthal freedom.

Six expected-error cases store no outputs: `scf-rhf-h2-iteration-cap`,
`scf-rhf-h2-doublet`, `scf-uhf-h2-doublet`, `scf-uhf-li-singlet`,
`scf-rohf-h2-doublet`, and `scf-rohf-li-singlet`. They check cap exhaustion,
RHF rejection of a valid doublet, and invalid spin/electron parity.

See the [M3 verification record](../../docs/verification/scf.md#implementation-record-part-d)
for tolerances, cross-type and external checks, and speed measurements.
