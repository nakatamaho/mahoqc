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
  projection, real species and Hartree–Fock blocks (M4).
- [`gradients/derivative-integrals.md`](gradients/derivative-integrals.md):
  nuclear derivatives of the overlap, kinetic, attraction and repulsion
  integrals (M5).
- [`gradients/hartree-fock-gradients.md`](gradients/hartree-fock-gradients.md):
  analytic RHF, UHF and ROHF nuclear gradients in the retained space (M5).
- [`gradients/geometry-optimization.md`](gradients/geometry-optimization.md):
  Cartesian trust-region BFGS and its convergence test (M5).
- [`gradients/harmonic-frequencies.md`](gradients/harmonic-frequencies.md):
  finite-difference Hessian, mass weighting, projection and harmonic
  frequencies (M5).
- [`mp2/mp2.md`](mp2/mp2.md): conventional integral transformation,
  symmetry selection and spin-resolved RHF and UHF MP2 energy (M6).
- [`ci/ci.md`](ci/ci.md): determinant configuration interaction (CIS, CISD,
  CASCI, full CI) on RHF and ROHF orbitals, spin selection, Abelian blocking,
  angular-momentum labels and integral-file records (M7, reviewed and
  judged; awaiting owner approval).
- [`gausslet/gausslet.md`](gausslet/gausslet.md): ternary filters, uniform
  gausslets and continuous defects (G0).
- [`gausslet/mapped-integrals.md`](gausslet/mapped-integrals.md): coordinate map,
  mapped basis, one-dimensional integrals and Coulomb sum (G1, proposed).
