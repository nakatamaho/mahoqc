# NH2, CCSD(T) from a UHF reference

An open shell: multiplicity 2 and `"name": "uhf"`. The spin-orbital equations are chosen by themselves.

Run in a writable copy with the executables on `PATH`:

```bash
mahoqc-cc input.json > run.json
```

In `run.json` read:

- `results.cc.formulation`: the equations that ran. `results.cc.ccsd.same_spin` and `opposite_spin`: the parts of the correlation energy.
- `results.spin_squared`: that of the reference determinant only. The warning says so; the coupled-cluster wave function is in general not a spin eigenfunction.
- `results.cc.alpha` and `beta`: the two spins have different numbers of correlated electrons and their own gaps.
- `results.cc.amplitudes.t1_diagnostic` is null: it is defined for RHF only.

Compare with the [ROHF reference](../cc-nh2-rohf/README.md) of the same molecule. See the [manual](../../../docs/manual/mahoqc-cc.md).
