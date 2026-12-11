# RHF water in STO-3G

A neutral water singlet in the spherical STO-3G basis. From a copy of this
directory, with `mahoqc-scf` on `PATH`, run:

```sh
mahoqc-scf input.json > result.json
```

The JSON gives the total energy and its components. The spatial coefficients
and spin-summed AO density are in the side-cars described by the JSON.
