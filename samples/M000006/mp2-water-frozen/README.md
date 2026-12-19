# Frozen-core RHF water

`mp2.frozen_core` removes the lowest occupied orbital in each spin from
the correlation calculation, not from HF. Inspect `results.mp2.alpha.frozen`
and `freeze_gap` and compare the active counts with the all-electron sample.

In a writable copy of this directory with `mahoqc-mp2` on `PATH`, run:

```bash
mahoqc-mp2 input.json > result.json
```

Keep the HF side-cars with the JSON. See the [MP2 manual](../../../docs/manual/mahoqc-mp2.md).
