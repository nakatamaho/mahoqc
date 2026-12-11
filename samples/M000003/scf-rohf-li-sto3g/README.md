# ROHF lithium in STO-3G

A neutral Li doublet in spherical STO-3G. From a copy of this directory,
with `mahoqc-scf` on `PATH`, run:

```sh
mahoqc-scf input.json > result.json
```

The common spatial orbitals contain a doubly occupied closed orbital and
one singly occupied open orbital. The alpha and beta AO density side-cars
are separate. The reported spin squared is that of a pure doublet.
