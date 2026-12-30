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
  symmetry selection and spin-resolved RHF and UHF MP2 energy (M6);
  second-order energy of an ROHF determinant (M10, part A0, implemented).
- [`mp2/mp2-densities.md`](mp2/mp2-densities.md): densities of the second-order energy without
  orbital response (M10, part A, implemented).
- [`mp2/mp2-density-matrices.md`](mp2/mp2-density-matrices.md): density matrices of orders one and two
  as derivatives of the second-order energy, natural occupations (M10, part D, implemented).
- [`gradients/orbital-response.md`](gradients/orbital-response.md): response equation, relaxed and
  energy-weighted density for RHF and UHF (M10, part B, implemented).
- [`gradients/rohf-response.md`](gradients/rohf-response.md): the same for ROHF, with one set of
  common rotations (M10, part B2, implemented).
- [`gradients/correlated-gradients.md`](gradients/correlated-gradients.md): gradient of a correlated
  energy over basis functions (M10, part C, implemented).
- [`gradients/correlated-paths.md`](gradients/correlated-paths.md): what an optimization or a Hessian needs from
  a correlated energy: exchange of frozen orbitals, errors of separate calculations (M10, part E, implemented).
- [`linalg/minimum-residuals.md`](linalg/minimum-residuals.md): solver for symmetric linear systems
  (M10, part B, implemented).
- [`ci/ci.md`](ci/ci.md): determinant configuration interaction (CIS, CISD,
  CASCI, full CI) on RHF and ROHF orbitals, spin selection, Abelian blocking,
  angular-momentum labels and integral-file records (M7, reviewed and
  judged, accepted by the owner on 2026-12-23).
- [`rdm/rdm.md`](rdm/rdm.md): 1- to 4-particle reduced density matrices of CI
  wave functions, contractions, expectation values and N-representability
  conditions (M8, accepted by the owner on 2026-12-23).
- [`cc/cc.md`](cc/cc.md): CCSD in spin orbitals, spin blocks and closed-shell form, and
  the triples correction for RHF, UHF and ROHF references (M9; formulation reviewed, judged, revised and rechecked by AI agents and accepted by the owner on 2026-12-24).
- [`cc/cc-gradient-conventions.md`](cc/cc-gradient-conventions.md): factors, signs, spin sums and the order of the
  hand-over for the CCSD and CCSD(T) gradient, at one place (M11, part A, accepted by the owner on 2026-12-30).
- [`cc/ccsd-multipliers.md`](cc/ccsd-multipliers.md): multipliers and densities of CCSD in spin orbitals, spin blocks
  and closed-shell form (M11, part A, accepted by the owner on 2026-12-30).
- [`cc/triples-gradient.md`](cc/triples-gradient.md): what the triples correction adds to a derivative (M11, part A, accepted by the owner on 2026-12-30).
- [`gradients/coupled-cluster-gradients.md`](gradients/coupled-cluster-gradients.md): gradient, corrected energy and
  density matrices of CCSD and CCSD(T) (M11, part A, accepted by the owner on 2026-12-30). The response with an occupied–virtual block is a
  [section](gradients/orbital-response.md#occupied-virtual-block) of the orbital response.
- [`gausslet/gausslet.md`](gausslet/gausslet.md): ternary filters, uniform
  gausslets and continuous defects (G0).
- [`gausslet/mapped-integrals.md`](gausslet/mapped-integrals.md): coordinate map,
  mapped basis, one-dimensional integrals and Coulomb sum (G1).
- [`gausslet/product-basis.md`](gausslet/product-basis.md): product basis, one-body matrix and
  two-index interaction in factored form (G2).
- [`gausslet/gausslet-rhf.md`](gausslet/gausslet-rhf.md): closed-shell energy, Fock action, solution in a
  trial space, shares of the error (G3).
- [`gausslet/gausslet-mp2.md`](gausslet/gausslet-mp2.md): second-order energy of the whole basis from a small virtual
  space and one step, active space, shares of the error (G5).
- [`gausslet/gausslet-cc.md`](gausslet/gausslet-cc.md): CCSD of an active space and the energy outside of it from the residual in the whole
  gausslet basis (G6).
