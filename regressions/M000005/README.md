# M5 frequency regressions

Both cases run `mahoqc-frequencies` in binary64 with one thread, default
symmetry and step, and table masses. The shared geometries meet binary64
optimization tolerances, not exact stationarity at arbitrary precision.

| Case | Shared geometry provenance | Comparison | Self reference |
| --- | --- | --- | --- |
| [RHF singlet water / STO-3G](freq-rhf-water-sto3g/input.json) | [Water](../molecules/water-rhf-sto3g.provenance.json) | [Three vibrations](freq-rhf-water-sto3g/comparison.json) | [binary64](freq-rhf-water-sto3g/self-reference.binary64.json) |
| [UHF doublet OH / STO-3G](freq-uhf-oh-sto3g/input.json) | [OH](../molecules/oh-uhf-sto3g.provenance.json) | [One vibration](freq-uhf-oh-sto3g/comparison.json) | [binary64](freq-uhf-oh-sto3g/self-reference.binary64.json) |

The [self references](../../docs/design/regression-harness.md#self-reference)
record producer `05c01cf` and both side-cars. Compare the Cartesian Hessian,
wavenumbers and harmonic energies with [same-type margins](../../docs/verification/gradients.md#frequency-self-references)
and the displacement, external and imaginary counts exactly. The
[invariant tests](../../apps/frequencies/tests/test_frequencies.py) use these
inputs to check mode orthonormality without fixing column signs.
