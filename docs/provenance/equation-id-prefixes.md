# Equation-ID prefixes

Equation identifiers are permanent MahoQC identifiers, not copies of source
equation numbers. The prefix meanings are centrally defined here.

| Prefix | Topic |
| --- | --- |
| `NOT` | Normative notation |
| `GEO` | Molecular system: geometry, nuclear repulsion, electron counts |
| `GBS` | Gaussian basis functions |
| `GPT` | Gaussian product theorem |
| `OVL` | Overlap integrals |
| `KIN` | Kinetic-energy integrals |
| `BOY` | Boys functions |
| `NAI` | Nuclear-attraction integrals |
| `HER` | Hermite Gaussians, their expansion coefficients, and Hermite Coulomb integrals |
| `HCR` | Core Hamiltonian |
| `ERI` | Electron-repulsion integrals |
| `RDM` | Reduced density matrices |
| `INT` | Assumptions shared by all integral topics (`INT-AS-*`); no equation carries this prefix |
| `SCF` | Shared Hartree–Fock definitions, retained-space stationarity and convergence |
| `RHF` | Restricted closed-shell Hartree–Fock |
| `UHF` | Unrestricted Hartree–Fock, shared spin-density energy and determinant spin |
| `ROH` | Restricted open-shell Hartree–Fock |
| `DII` | Direct inversion in the iterative subspace |
| `SYM` | Molecular point groups, geometry projection, representations, AO and SCF symmetry (M4, proposed) |
| `DRV` | Nuclear derivatives of Gaussian basis functions and of the molecular integrals (M5, proposed) |
| `GRD` | Hartree–Fock nuclear gradients: nuclear repulsion derivative, energy-weighted density, retained-space term, sum rules (M5, proposed) |
| `OPT` | Geometry optimization: search subspace, trust-region step, BFGS update, convergence test (M5, proposed) |
| `FRQ` | Finite-difference Hessian, mass weighting, projection of external motions, harmonic frequencies (M5, proposed) |
| `MP2` | Conventional four-index transformation, symmetry selection and second-order Møller–Plesset energy (M6, proposed) |

`MP2` is introduced for M6 (2026-12-17, proposed); see the
[M6 notes](../notes/mp2/m6-mp2-notes.md).

The five SCF prefixes are introduced by the M3 documentation (proposed).

An existing prefix MUST NOT be reassigned. New prefixes require a documented
meaning and a registry review.

`DRV`, `GRD`, `OPT` and `FRQ` are introduced by the M5 documentation
(2026-12-13, proposed); see the [M5 notes](../notes/gradients/m5-gradients-notes.md).
The derivative of the nuclear repulsion carries `GRD`, not `GEO`, because
it belongs to the gradient topic.

`HER` and `INT` were added for milestone M2 (2026-12-09); see the
[M2 notes](../notes/integrals/m2-integrals-notes.md#questions-settled-while-writing).
