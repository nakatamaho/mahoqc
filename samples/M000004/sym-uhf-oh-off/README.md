# sym-uhf-oh-off

Run unrestricted Hartree–Fock on a hydroxyl doublet. Detection is still reported, but the orbitals are unconstrained and the calculation uses the original coordinates.

With `mahoqc-scf` on `PATH`, run in a writable copy of this directory:

```sh
mahoqc-scf input.json > output.json
```

Keep any binary side-cars alongside the JSON output.
