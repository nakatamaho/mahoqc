# Water, CCSD(T) with a frozen core

`"frozen_core": 1` leaves the oxygen 1s orbital of each spin out of the correlation.

Run in a writable copy with the executables on `PATH`:

```bash
mahoqc-cc input.json > run.json
```

In `run.json` read `results.cc.alpha` and `beta`: `frozen` has the number of the frozen orbital, `active_occupied` what is left, and
`freeze_gap` how far the last frozen level is below the first correlated one. A cut through a degenerate level is refused.
The correlation energies are smaller in magnitude than those of [all electrons](../cc-water-rhf/README.md); the two must not be mixed in one energy difference.
`results.cc.memory.planned_bytes` is smaller as well.

See [frozen core](../../../docs/manual/mahoqc-cc.md#frozen-core) in the manual.
