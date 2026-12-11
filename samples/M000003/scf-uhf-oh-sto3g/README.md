# UHF OH in STO-3G

A neutral OH doublet with a bond length of 1.85 bohr. From a copy of this
directory, with `mahoqc-scf` on `PATH`, run:

```sh
mahoqc-scf input.json > result.json
```

The result includes independent alpha and beta AO densities and the
expectation of the squared total spin, `results.spin_squared`. The occupied
transverse direction can rotate about the bond axis without changing the energy.
