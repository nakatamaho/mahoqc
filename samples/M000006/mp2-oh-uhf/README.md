# Unrestricted OH radical

Use a doublet UHF reference. Inspect `results.symmetry.descent` for the
change of working group when filling a partial multiplet. Read the two
sets of active counts in `results.mp2.alpha` and `results.mp2.beta`.

In a writable copy of this directory with `mahoqc-mp2` on `PATH`, run:

```bash
mahoqc-mp2 input.json > result.json
```

Keep the HF side-cars with the JSON. See the [MP2 manual](../../../docs/manual/mahoqc-mp2.md).
