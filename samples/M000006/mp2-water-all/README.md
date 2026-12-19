# All-electron RHF water

Omitting `mp2` correlates every occupied orbital. Compare the HF energy in
`results.energy.total` with the corrected `results.mp2.total`. The difference
is `results.mp2.correlation`, the sum of the same- and opposite-spin terms.

In a writable copy of this directory with `mahoqc-mp2` on `PATH`, run:

```bash
mahoqc-mp2 input.json > result.json
```

Keep the HF side-cars with the JSON. See the [MP2 manual](../../../docs/manual/mahoqc-mp2.md).
