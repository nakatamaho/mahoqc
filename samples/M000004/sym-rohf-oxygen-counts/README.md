# sym-rohf-oxygen-counts

Run triplet restricted open-shell Hartree–Fock. Counts specify columns per spin, including the complete open pi pair. For a different system, first run `mahoqc-symmetry` without `method` or `symmetry` to discover the available blocks.

With `mahoqc-scf` on `PATH`, run in a writable copy of this directory:

```sh
mahoqc-scf input.json > output.json
```

Keep any binary side-cars alongside the JSON output.
