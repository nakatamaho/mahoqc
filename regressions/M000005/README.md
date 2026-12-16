# M5 gradients, optimization and frequencies

## Gradients and optimization

One thread, binary64, spherical STO-3G. Start from the shared
[water](../molecules/water.provenance.json) and [OH](../molecules/oh.provenance.json)
geometries. Water is a singlet and OH a doublet. The gradient cases use
symmetry, including partial-shell descent on OH. Optimize water with
symmetry and OH without it. These are independent runs, not a pipeline.

| Input | Comparison | Self reference |
| --- | --- | --- |
| [RHF water](grad-rhf-water-sto3g/input.json) | [Gradient and terms](grad-rhf-water-sto3g/comparison.json) | [binary64](grad-rhf-water-sto3g/self-reference.binary64.json) |
| [UHF OH](grad-uhf-oh-sto3g/input.json) | [Gradient and terms](grad-uhf-oh-sto3g/comparison.json) | [binary64](grad-uhf-oh-sto3g/self-reference.binary64.json) |
| [ROHF OH](grad-rohf-oh-sto3g/input.json) | [Gradient and terms](grad-rohf-oh-sto3g/comparison.json) | [binary64](grad-rohf-oh-sto3g/self-reference.binary64.json) |
| [RHF water](opt-rhf-water-sto3g/input.json) | [Optimization](opt-rhf-water-sto3g/comparison.json) | [binary64](opt-rhf-water-sto3g/self-reference.binary64.json) |
| [UHF OH](opt-uhf-oh-sto3g/input.json) | [Optimization](opt-uhf-oh-sto3g/comparison.json) | [binary64](opt-uhf-oh-sto3g/self-reference.binary64.json) |

Producer `de5cb5b`, CODATA2022. Compare final energies, derivatives and
spin and dropped-mode counts, plus Cartesian positions for optimizations.
Do not fit geometries or require identical optimization histories. See
[part E](../../docs/verification/gradients.md#part-e) for margins and
independent checks. Self references detect changes; they are not oracles.

## Frequencies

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
