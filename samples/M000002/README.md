# Milestone M2 samples

The samples of milestone M2 ([`ROADMAP.md`](../../ROADMAP.md)), one directory per
sample, in the layout of [`../README.md`](../README.md). They are inputs of
`mahoqc-integrals`, which computes the overlap, kinetic-energy,
nuclear-attraction, and electron-repulsion integrals over a Gaussian basis
([`docs/design/integrals.md`](../../docs/design/integrals.md#the-executable-mahoqc-integrals)).

| Sample | Shows |
| --- | --- |
| [`water-sto3g-integrals`](water-sto3g-integrals/README.md) | A named basis set with an XYZ geometry; both kinds; side-car files in an output directory with a given prefix |
| [`h2-inline-d-shells`](h2-inline-d-shells/README.md) | Inline shells in bohr, solid-harmonic functions only, all arrays inline |
| [`water-ccpvdz-mpfr`](water-ccpvdz-mpfr/README.md) | `mpfr` at 256 bits with text side-car files |
