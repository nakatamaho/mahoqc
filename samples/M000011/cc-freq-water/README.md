# Water, harmonic frequencies with CCSD(T)

The geometry is the end of the [optimization](../cc-opt-water/README.md), with the same basis, `method` and `cc`. At a geometry optimized with another method the gradient would not vanish.

Run in a writable copy with the executables on `PATH`:

```bash
mahoqc-frequencies input.json > run.json
```

In `run.json` read:

- `results.wavenumbers`: three, in cm⁻¹. `results.imaginary_count` is 0: a minimum.
- `results.displacements`: a summary of the 18 displaced points. `cc` sums up their iterations; `cc.max_norm_changes` is small, below 1e-4: no sign of another solution at one of them.

See the [manual](../../../docs/manual/mahoqc-frequencies.md#frequencies-with-cc).
