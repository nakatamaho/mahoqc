# Symmetry blocks in RHF methane

Keep the full tetrahedral group. In `results.mp2.blocks`, compare
`candidates` with `transformed`: the difference counts forbidden ordered
species tuples, not individual integrals. The reported peak payload covers
additional four-index buffers, not all process memory.

In a writable copy of this directory with `mahoqc-mp2` on `PATH`, run:

```bash
mahoqc-mp2 input.json > result.json
```

Keep the HF side-cars with the JSON. See the [MP2 manual](../../../docs/manual/mahoqc-mp2.md).
