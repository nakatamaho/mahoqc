# Water, geometry optimization with MP2

RHF in 6-31G with `"correlation": "mp2"` in `method`; the oxygen 1s orbital is not correlated.

Run in a writable copy with the executables on `PATH`:

```bash
mahoqc-optimize input.json > run.json
```

In `run.json` read:

- `results.final_geometry`, in bohr, and `results.final_energy.mp2_total`, the MP2 energy there. `final_energy.total` is that of Hartree–Fock.
- `results.iterations`: `energy` belongs to the gradient that the optimizer uses and is the [corrected one](../../../docs/manual/mahoqc-mp2-gradient.md#two-energies). `mp2.frozen_active_mixing` shows that the frozen orbital stayed the same.

The [frequencies](../mp2-freq-water/README.md) tell whether the result is a minimum. See the [manual](../../../docs/manual/mahoqc-optimize.md#optimization-with-mp2).
