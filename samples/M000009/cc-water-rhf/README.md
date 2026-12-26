# Water, CCSD(T) from an RHF reference

All electrons are correlated in cc-pVDZ, by the closed-shell equations.

Run in a writable copy with the executables on `PATH`:

```bash
mahoqc-cc input.json > run.json
```

In `run.json` read:

- `results.cc.ccsd.total` and `results.cc.triples.total`: the CCSD and the CCSD(T) energy. `results.energy.total` is still the Hartree–Fock energy.
- `results.cc.solver.history`: the residual and the energy change of every iteration. Both fell below their thresholds in the last row.
- `results.cc.amplitudes.t1_diagnostic` and `largest_doubles`: large values are signs that one determinant may not be enough, and (T) may then be unreliable. Small values do not prove that it is reliable.

Remove `"model"` for CCSD alone. See the [manual](../../../docs/manual/mahoqc-cc.md).
