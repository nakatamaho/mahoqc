# Formulation

The normative mathematical specification of MahoQC. Implementation follows
formulation. One subdirectory per module; documents that apply to every module
stay at this level.

- [`notation.md`](notation.md): normative notation.
- [`system/molecular-system.md`](system/molecular-system.md): elements,
  geometry, nuclear repulsion energy, electron and spin counts (M1).
- [`basis/gaussian-basis.md`](basis/gaussian-basis.md): Gaussian basis
  functions, normalization, real solid harmonics, and the order of the
  functions (M2).
- [`integrals/molecular-integrals.md`](integrals/molecular-integrals.md):
  overlap, kinetic-energy, nuclear-attraction, and electron-repulsion
  integrals in McMurchie–Davidson form (M2).
- [`integrals/boys-function.md`](integrals/boys-function.md): the Boys
  function, its recursion, series, and asymptotic expansion (M2).
- [`scf/hartree-fock.md`](scf/hartree-fock.md): M3 Hartree–Fock, retained-space
  stationarity, and DIIS (M3).
- [`symmetry/point-groups.md`](symmetry/point-groups.md): molecular symmetry,
  projection, real species and Hartree–Fock blocks (M4, for review).
