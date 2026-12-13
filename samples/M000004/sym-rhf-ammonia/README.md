# sym-rhf-ammonia

Run restricted Hartree–Fock on pyramidal ammonia. The explicit distance in bohr covers the rounded hydrogen ring. Inspect the spatial labels for partners of each occupied copy.

With `mahoqc-scf` on `PATH`, run in a writable copy of this directory:

```sh
mahoqc-scf input.json > output.json
```

Keep any binary side-cars alongside the JSON output.
