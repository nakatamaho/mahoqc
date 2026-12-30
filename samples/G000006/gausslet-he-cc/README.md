# Coupled cluster for helium

1331 functions of the coarse [helium basis](../../G000004/gausslet-he-small/README.md), 46 virtual functions with $\ell\le3$, 29 of their natural orbitals active. Four seconds and 1.4 MB.

Run in a writable copy with the executables on `PATH`:

```bash
mahoqc-gausslet-scf reference-input.json > reference.json
mahoqc-gausslet-mp2 space-input.json > space.json
mahoqc-gausslet-cc input.json > run.json
```

The third program reads `space.json` with the files beside it and, through it, `reference.json` with its files.

In `run.json` read in `results`:

- `energy.active_space`: the CCSD correlation energy with the active orbitals, without a random number. `active_space.active` is 29, although 30 were asked for: a set of equal occupations is not divided.
- `energy.outside`, `energy.singles_outside`: what all other functions of the basis add. `energy.correlation` is the sum.
- `ratio.value`: about 0.6. Outside of the active space CCSD brings only this part of what the second-order energy brings.
- `standard_deviation`: the correlation energy is a random number. This is an estimate and no bound; another `seed` gives another number.
- `left`: an estimate of what the correction leaves, 6 % of it.
- `not_estimated`: errors that no number shows. Here they are large, because the basis is coarse.
