# Water, geometry optimization with CCSD(T)

RHF in 6-31G with `"correlation": "ccsd(t)"` in `method`; the oxygen 1s orbital is not correlated.

Run in a writable copy with the executables on `PATH`:

```bash
mahoqc-optimize input.json > run.json
```

In `run.json` read:

- `results.final_geometry`, in bohr, and `results.final_energy.cc_total`, the CCSD(T) energy there. `final_energy.total` is that of Hartree–Fock.
- `results.iterations`: `energy` belongs to the gradient that the optimizer uses and is the [corrected one](../../../docs/manual/mahoqc-cc-gradient.md#two-energies). `cc.scf_total` and `cc.norms` change smoothly from row to row here; [what a jump means](../../../docs/manual/mahoqc-optimize.md#cc-another-solution).

The [frequencies](../cc-freq-water/README.md) tell whether the result is a minimum. See the [manual](../../../docs/manual/mahoqc-optimize.md#optimization-with-cc).
