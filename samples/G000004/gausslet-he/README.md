# Helium with measured settings

50653 functions. About half a minute, most of it for the integrals.

Run in a writable copy with the executables on `PATH`:

```bash
mahoqc-gausslet-scf input.json > run.json
```

The settings of `gausslet` are those for which the [errors were measured](../../../docs/manual/mahoqc-gausslet-scf.md#errors-of-the-energy) for He, H2, Be and LiH. They are an example and no default: for another system compare strengths, for example 0.35 with 0.28.

In `run.json` read `results.energy.total`, `results.error_estimates` for what the run can estimate, and `results.basis` for the grid.
