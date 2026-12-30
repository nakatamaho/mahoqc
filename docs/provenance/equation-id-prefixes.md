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
| `CI` | Configuration-interaction models: active spaces, inactive folding, class sectors, CIS, CISD, CASCI, full CI, roots, cluster resolution, angular-momentum (full-group) labels, integral-file records (M7) |
| `DET` | Determinants and spin strings: phases, matrix elements, Hamiltonian action, diagonal, Abelian blocking (M7) |
| `SPN` | Many-electron spin in a determinant basis: spin operators, spin completeness, multiplet counts, spin projector (M7) |
| `DAV` | Subspace (Davidson-type) eigensolver: Ritz pairs, residual bounds, preconditioned correction, spin-averaged diagonal (M7) |
| `MPG` | Densities and density matrices of the second-order Møller–Plesset energy and what its derivatives take from the amplitudes (M10) |
| `RSP` | Response of the orbitals to a correlation energy: multipliers, relaxed density, energy-weighted density, their contraction with derivative integrals; independent of the method (M10) |
| `PTH` | Correlated energies and gradients of separate calculations along a path of geometries: exchange of frozen and active orbitals, errors that the tests of M5 cover (M10) |
| `MNR` | Linear solver for symmetric systems by minimum residuals; general numerical mathematics, like `DAV` (M10) |
| `CC` | Coupled cluster: CCSD energy and residuals, dressing, spin blocks, closed shell, triples correction, reference orbitals for them (M9) |
| `CCG` | Derivatives of the CCSD and CCSD(T) energies: multipliers, densities, contributions of the triples, hand-over to the response, density matrices (M11, proposed) |
| `TWV` | Ternary wavelet circuits, filters and discrete moments (G0) |
| `GLT` | Uniform one-dimensional gausslets, orthogonalization, refinement and continuous moments, with the error bounds of their measurements (G0) |
| `GCM` | Gausslet coordinate map, mapped basis, finite domain and their defects (G1) |
| `GIN` | One-dimensional integrals over mapped gausslets, their quadrature, and the integral diagonal approximation (G1) |
| `CGS` | Gaussian sum for the Coulomb kernel and its error bounds (G1) |
| `GPB` | Product basis of mapped gausslets in three dimensions: one-body matrix, factored interaction, propagation of errors, measured error of the diagonal rule, two-center reference (G2) |
| `GRH` | Closed-shell Hartree–Fock in the product basis of gausslets: energy, Fock action, trial space, error estimates, shares, and reference energies in separated coordinates (G3) |
| `GMP` | Second-order Møller–Plesset energy in the product basis of gausslets: pair functional, virtual space, remainder of the whole space, traces from random signs, shares, reference energies (G5) |
| `GCL` | Closed-shell coupled cluster in the product basis of gausslets: residual on the sites, energy outside of an active space, ratio from random signs, shares, reference energies of two electrons (G6) |

`MP2` is introduced for M6 (2026-12-17, proposed); see the
[M6 notes](../notes/mp2/m6-mp2-notes.md). The second-order energy of an ROHF
determinant (M10, part A0, proposed on 2026-12-26) keeps this prefix; see the
[M10 notes](../notes/mp2/m10-mp2-gradients-notes.md). `MPG` is introduced for
the gradient with the documents of part A (2026-12-26, proposed). `RSP` and `MNR` follow with the
documents of part B (2026-12-26, proposed); the solver has a prefix of its own, as the eigensolver of M7 has. `PTH` follows with the documents of part E
(2026-12-27, proposed); `OPT` and `FRQ` keep their equations and meanings.

`CI`, `DET`, `SPN` and `DAV` are introduced for M7 (2026-12-19; settled in
review, 2026-12-19); see the [M7 notes](../notes/ci/m7-ci-notes.md). `DAV`
covers the eigensolver mathematics only; the solver itself is general
numerical infrastructure. The rotation-generator and angular-momentum
label equations of the owner decision on full-group labels use `CI`.

`RDM` receives its first equations with M8 (accepted by the owner on 2026-12-23); see the
[M8 notes](../notes/rdm/m8-rdm-notes.md).

`CC` was introduced with the documents of M9, accepted on 2026-12-24; see the
[M9 notes](../notes/cc/m9-cc-notes.md).

`CCG` is introduced with the documents of M11, part A (2026-12-30, proposed), as `MPG` was for the second-order energy; see the
[M11 notes](../notes/cc/m11-cc-gradients-notes.md). The response of the orbitals to a density correction with an occupied–virtual block keeps `RSP`.

The five SCF prefixes are introduced by the M3 documentation (proposed).

An existing prefix MUST NOT be reassigned. New prefixes require a documented
meaning and a registry review.

`DRV`, `GRD`, `OPT` and `FRQ` are introduced by the M5 documentation
(2026-12-13, proposed); see the [M5 notes](../notes/gradients/m5-gradients-notes.md).
The derivative of the nuclear repulsion carries `GRD`, not `GEO`, because
it belongs to the gradient topic.

`HER` and `INT` were added for milestone M2 (2026-12-09); see the
[M2 notes](../notes/integrals/m2-integrals-notes.md#questions-settled-while-writing).
