# sym-detect-methane

Detect the point group of tetrahedral methane without a basis or SCF calculation. Inspect `results.symmetry.detected` for site permutations.

With `mahoqc-symmetry` on `PATH`, run in a writable copy of this directory:

```sh
mahoqc-symmetry input.json > output.json
```

Keep any binary side-cars alongside the JSON output.
