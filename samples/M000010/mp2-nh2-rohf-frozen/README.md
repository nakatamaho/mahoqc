# NH2, ROHF second-order energy with a frozen core

The molecule of the [sample with all electrons](../mp2-nh2-rohf/README.md) with `"mp2": {"frozen_core": 1}`: the lowest orbital of each spin, the nitrogen 1s, is not correlated.

Run in a writable copy with the executables on `PATH`:

```bash
mahoqc-mp2 input.json > run.json
```

In `run.json` read:

- `results.mp2.alpha` and `beta`: `frozen` numbers the semicanonical orbitals of the spin, so that the two spins freeze slightly different orbitals. It does not number columns of the coefficient file.
- `results.mp2.correlation`: the RMP2 energy that [Knowles et al. (1991)](../../../docs/references/bibliography.md#knowles-1991) print in table 1 for the equilibrium geometry, and `results.energy.total` their Hartree–Fock energy. The row is labelled $E_0+E_2$ there, but its number is the second order alone.

`mahoqc-cc` freezes the same orbitals, `mahoqc-ci` others. See the [manual](../../../docs/manual/mahoqc-mp2.md#rohf-second-order-energy).
