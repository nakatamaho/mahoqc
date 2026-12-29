# Helium in a coarse basis of gausslets

1331 functions, $11^3$ sites. One second; for a first look at input, output and files, not for an energy.

Run in a writable copy with the executables on `PATH`:

```bash
mahoqc-gausslet-scf input.json > run.json
```

In `run.json` read:

- `results.energy.total`: about 0.005 hartree above the limit of a complete basis. No number of the output says so; see `results.error_estimates.not_estimated`.
- `results.solver.updates`: the residual falls by a factor of about ten or more in each update.
- `results.hamiltonian`: the exported operators. A [short program](../../../docs/manual/mahoqc-gausslet-scf.md#reading-the-files) reads such files; replace `result.json` by `run.json` in it.
