# Water, harmonic frequencies with MP2

The geometry is the end of the [optimization](../mp2-opt-water/README.md), with the same basis, `method` and `mp2`. At a geometry optimized without MP2 the gradient would not vanish.

Run in a writable copy with the executables on `PATH`:

```bash
mahoqc-frequencies input.json > run.json
```

In `run.json` read:

- `results.wavenumbers`: three, in cm⁻¹. `results.imaginary_count` is 0: a minimum.
- `results.reference.energy.total`: compare it with `final_energy.total` of the optimization. For open shells this shows whether [the state is the same](../../../docs/manual/mahoqc-frequencies.md#state-of-an-open-shell).
- `results.displacements`: a summary of the displaced points and no list of them. `count` is 18; `mp2` sums up their response equations.

See the [manual](../../../docs/manual/mahoqc-frequencies.md#frequencies-with-mp2).
