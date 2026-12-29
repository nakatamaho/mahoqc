# The `scf_gradient`, `optimization` and `frequencies` modules, `mahoqc-scf-gradient`, `mahoqc-optimize` and `mahoqc-frequencies`

Status: Accepted by the owner on 2026-12-17 with milestone M5. The modules
and executables below implement it, and it is normative. The owner decisions of
2026-12-11 (Q1–Q9) and of 2026-12-13 (D1–D8) are binding and are marked
"owner". Every other choice, marked **(proposed)** when it was written, was
accepted with the milestone and is listed in
[Owner decisions and proposals](#owner-decisions-and-proposals). The
mathematics is defined in the formulation documents
[`derivative-integrals.md`](../formulation/gradients/derivative-integrals.md),
[`hartree-fock-gradients.md`](../formulation/gradients/hartree-fock-gradients.md),
[`geometry-optimization.md`](../formulation/gradients/geometry-optimization.md)
and [`harmonic-frequencies.md`](../formulation/gradients/harmonic-frequencies.md);
this document does not redefine it. Evidence to collect is in the
[verification plan](../verification/gradients.md).

<a id="parts"></a>
## Parts and order

| Part | Content | Depends on |
| --- | --- | --- |
| A | Derivative integrals ([`DRV-EQ-001`](../formulation/gradients/derivative-integrals.md#drv-eq-001)–[`DRV-EQ-008`](../formulation/gradients/derivative-integrals.md#drv-eq-008)) and the nuclear repulsion gradient ([`GRD-EQ-001`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-001)); independent Python reference | M1, M2 |
| B | RHF, UHF, ROHF gradients ([`GRD-EQ-002`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-002)–[`GRD-EQ-007`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-007)); `mahoqc-scf-gradient` | A, M3, M4 |
| C | `optimization` provider interface and trust-region BFGS ([`OPT-EQ-001`](../formulation/gradients/geometry-optimization.md#opt-eq-001)–[`OPT-EQ-006`](../formulation/gradients/geometry-optimization.md#opt-eq-006)); `mahoqc-optimize` | B |
| D | `frequencies` provider interface, finite-difference Hessian and harmonic analysis ([`FRQ-EQ-001`](../formulation/gradients/harmonic-frequencies.md#frq-eq-001)–[`FRQ-EQ-005`](../formulation/gradients/harmonic-frequencies.md#frq-eq-005)); isotope data format; `mahoqc-frequencies` | B; the rigid-motion vectors in `system` |
| E | Regression cases, samples, black-box comparison with PySCF (owner) | A–D |

Each part verifies its own layer before the next part freezes references,
as in M3. Parts C and D are independent of each other; each module defines
its own provider interface, and the rigid-motion vectors used by both are
added to `system` by whichever of the two parts is implemented first.

<a id="modules"></a>
## Modules and dependencies

Owner (2026-12-11): the Hartree–Fock gradient module is `scf_gradient`, in
layer 3 of the [architecture](architecture.md#modules). Owner (D2,
2026-12-13): geometry optimization and harmonic analysis are method
independent and live in two modules of layer 2, `optimization` (Cartesian
trust-region BFGS, used by `mahoqc-optimize`) and `frequencies`
(finite-difference Hessian of gradients, mass weighting, projection and
harmonic analysis, used by `mahoqc-frequencies`). They do not depend on
each other; each depends only on `core`, `linalg` and `system`. The
rigid-motion (translation and rotation) vectors used by both live in
`system`. Each module defines its own provider interface for what it needs
([below](#provider)): energy and gradient for `optimization`, gradient for
`frequencies`; `scf_gradient` supplies a Hartree–Fock adapter for each.
Judge decision of 2026-12-13 (J1): the `frequencies` provider returns the
energy as well as the gradient, both required, so that the branch checks
of part D always run; the overlap check runs whenever the provider
supplies `continuity` (always for HF). Judge decision of 2026-12-13 (J2): the
orthonormalization of the rigid-motion vectors is also in `system`, by
modified Gram–Schmidt on plain arrays, so that `system` keeps its
dependencies `core` and `io` and does not depend on `linalg`
([below](#rigid-motion-vectors)).
Later gradient milestones (M10, M11, M18, M20) supply their own adapters
and reuse both modules unchanged (`optimization` and `frequencies`; the evaluator in `scf_gradient` is
extended for M10, [part E](mp2-gradients.md#paths); its loop over derivative integrals serves the [weights of a correlation energy](mp2-gradients.md#contraction) as well since M10, part C, without a change of a bit of the Hartree–Fock gradient). Owner (D1, 2026-12-13): the
derivative-integral kernels are part of the public interface of
`integrals`, because the M2 Hermite machinery is private to that module and
a module may use another only through its public headers. The other
additions to existing modules are (proposed).

| Target | Direct dependencies | Role in M5 |
| --- | --- | --- |
| `integrals` (extended, owner D1) | unchanged: `core`, `linalg`, `system`, `basis` | Public derivative kernels for shell pairs and quartets (below) |
| `system` (extended; rigid-motion vectors owner D2, their orthonormalization judge J2, the rest proposed) | unchanged: `core`, `io` (no `linalg`; the M5 additions use plain arrays, judge J2) | Nuclear repulsion gradient; rigid-motion (translation and rotation) vectors of a geometry and their orthonormalization ([below](#rigid-motion-vectors)); reader of the isotope-mass data file |
| `scf` (extended, proposed) | unchanged: `core`, `linalg` | Public spin-Fock builder from given spin densities (the existing private contraction, no new mathematics) |
| `optimization` (new, layer 2, owner D2) | `core`, `linalg`, `system` | Energy-and-gradient provider interface; trust-region BFGS optimizer |
| `frequencies` (new, layer 2, owner D2) | `core`, `linalg`, `system` | Gradient provider interface; finite-difference Hessian with branch checks; mass resolution; mass weighting, projection and harmonic analysis |
| `scf_gradient` (layer 3) | `core`, `linalg`, `system`, `basis`, `integrals`, `symmetry`, `scf`, `optimization`, `frequencies` | HF gradient; Hartree–Fock adapters to the provider interfaces of `optimization` and `frequencies` on one common evaluator (carried-orbital guess, retained-rank and branch diagnostics, symmetry policy of each evaluation) |
| `mahoqc-scf-gradient` | `core`, `io`, `linalg`, `system`, `basis`, `integrals`, `symmetry`, `scf`, `scf_gradient` | JSON, side-cars, numerical context, data files, dispatch |
| `mahoqc-optimize` | the dependencies of `mahoqc-scf-gradient` and `optimization` | As above; build the HF adapter and the [symmetry constraint](#symmetry-constraint), run `optimization`, write its results |
| `mahoqc-frequencies` | the dependencies of `mahoqc-scf-gradient` and `frequencies` | As above; build the HF adapter and the [symmetry operations](#symmetry-constraint), run `frequencies`, write its results |

Neither `optimization` nor `frequencies` depends on `symmetry`, `integrals`,
`scf`, `io` or the other of the two. What each needs from a symmetric run is
passed to it as plain linear algebra
([symmetry constraint](#symmetry-constraint)); masses and the rigid-motion
vectors come from `system`.

<a id="derivative-integrals"></a>
## Derivative integrals (part A)

Owner: raising and lowering on the M2 McMurchie–Davidson route.

- **Kernels (public interface of `integrals`, owner D1; names and block
  layout proposed).** `integrals::one_electron_derivative_block<Real>`
  returns, for one shell pair, the overlap and kinetic derivatives at each of
  the two centers and the basis-function part of the attraction for every
  nucleus, for $\iota=x,y,z$; `integrals::attraction_center_derivative_block<Real>`
  returns the operator-center term [`DRV-EQ-006`](../formulation/gradients/derivative-integrals.md#drv-eq-006)
  for one shell pair and one nucleus; `integrals::repulsion_derivative_block<Real>`
  returns the derivatives at each of the four centers of one shell quartet.
  Blocks are in [M2 ordering](integrals.md#ordering) with two extra
  leading axes (center slot, direction) varying slowest. Cartesian blocks are
  formed first and transformed to solid harmonics on the original indices by
  [`GBS-EQ-016`](../formulation/basis/gaussian-basis.md#gbs-eq-016) and
  [`GBS-EQ-017`](../formulation/basis/gaussian-basis.md#gbs-eq-017).
- **Reuse.** Raised and lowered primitives use the existing
  coefficients $E$ (one more step of [`HER-EQ-005`](../formulation/integrals/molecular-integrals.md#her-eq-005)
  and [`HER-EQ-006`](../formulation/integrals/molecular-integrals.md#her-eq-006)),
  the existing Hermite Coulomb recurrences with one more order, and the
  existing Boys function at order $L+1$. No new recurrence is introduced.
- **All centers explicitly (proposed).** Every center derivative is
  evaluated, including the last center of each pair or quartet and the
  operator center. The translational sum rules
  [`DRV-EQ-008`](../formulation/gradients/derivative-integrals.md#drv-eq-008)
  are never used to obtain a derivative; they remain checks. Using them to
  save work is deferred.
- **No stored derivative tensors (proposed).** One-electron derivative
  matrices for all $3N_{\mathrm{nuc}}$ coordinates ($O(N_{\mathrm{nuc}}K^{2})$
  memory) may be stored. Derivative ERIs are never stored: `scf_gradient`
  loops over shell quartets in the M2 canonical order, requests the block and
  contracts it immediately with the HF two-particle weights of
  [`GRD-EQ-002`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-002)
  built from the densities. The full ERI tensor of M3 is still held for the
  SCF and for rebuilding the Fock matrices.
- **Permutational symmetry.** The quartet loop may visit only the canonical
  quartets of M2 and weight them by their multiplicity, because the HF
  weights have the same eight-fold symmetry as the integrals. This is a
  property of the contraction, not a new formula; the weight of each
  canonical quartet is checked against the full loop in tests.
- **Range.** The [M2 range rules](integrals.md#range-of-the-scalar-type) apply
  with $L$ increased by one. A derivative block that would overflow or
  underflow under those rules is reported in the same way as an M2 block.
  Exact rule (clarified in implementation, M5 part A, review A-01): the
  Hermite coefficient tables are formed rectangular to
  $(\ell_a+1,\ell_b+3)$ for the one-electron kernel and to
  $(\ell_a+1,\ell_b+1)$ for each pair of the repulsion kernel, and are
  range-checked as formed. This is one order beyond the minimal $L+1$ (the
  derivatives need at most $(\ell_a+1,\ell_b+2)$ and $(\ell_a,\ell_b+3)$,
  respectively $(\ell_a+1,\ell_b)$ and $(\ell_a,\ell_b+1)$), so binary32
  may refuse a block whose needed coefficients are in range. This is the safe
  direction: a refusal, never a wrong number.

<a id="part-a-clarifications"></a>
### Clarified in implementation, M5 part A

The kernels are declared in
[`integrals.hpp`](../../modules/integrals/include/mahoqc/integrals/integrals.hpp)
and defined in [`derivatives.hpp`](../../modules/integrals/src/derivatives.hpp);
the nuclear repulsion gradient is in
[`molecule.hpp`](../../modules/system/include/mahoqc/system/molecule.hpp).
The points below resolve what the bullets above leave open; none changes a
formula. Each has a test, named in the
[implementation record](../verification/gradients.md#part-a-implementation-record).

- **Signatures.** `one_electron_derivative_block(molecule, basis, i, j, kind)`,
  `attraction_center_derivative_block(molecule, basis, i, j, nucleus, kind)` and
  `repulsion_derivative_block(basis, i, j, k, l, kind)`, with shell indices
  of `basis`, `nucleus` a position in the molecule from 0, and `kind`
  `cartesian` or `spherical`. The shells are given by index, so that a range
  failure is reported with the shell indices and the location of the first
  shell, as an M2 block. The one-electron kernel returns
  `OneElectronDerivativeBlock` with the members `overlap`, `kinetic_energy`
  and `nuclear_attraction`; the other two return a vector. The shell indices
  may be in any order: no canonical order is required, so that the full loop
  and the canonical loop of part B use the same kernel.
- **Layout.** In a block over $n$ shells ($n=2$ or 4) the element
  $e=p+n_1(q+n_2(r+n_3s))$ of center slot $c$ and direction $\iota$ ($0,1,2$
  for $x,y,z$) is at offset $e+B(\iota+3c)$, $B=n_1n_2[n_3n_4]$ the size of
  the M2 block: center slot slowest, then direction, then the M2 order. Slot
  $c$ is the $c$-th shell of the call; its nucleus is the `atom_index` of
  that shell. The operator-center block has one slot. A derivative with
  respect to a nucleus is the sum over the slots on that nucleus
  ([`DRV-EQ-002`](../formulation/gradients/derivative-integrals.md#drv-eq-002)),
  plus, for the attraction, the operator-center term of that nucleus.
- **Attraction.** "The basis-function part of the attraction for every
  nucleus" is the basis-function part of the whole attraction operator of
  the molecule, $\sum_C$ of the first two terms of
  [`DRV-EQ-005`](../formulation/gradients/derivative-integrals.md#drv-eq-005),
  as the M2 matrix $V$ sums over the nuclei. The operator-center term is
  requested per nucleus. A per-nucleus basis-function part is not provided;
  part B needs only the sum.
- **Evaluation order of the one-electron kernel.** Per primitive pair, first
  shell outermost: the pair quantities with coefficients up to
  $a_{\max}=\ell_a+1$ and $b_{\max}=\ell_b+3$ for all three operators
  (the raised second function of the kinetic energy needs $b+3$), formed as
  one rectangular table to $(\ell_a+1,\ell_b+3)$ and range-checked as
  formed, including the coefficients that no derivative uses (see
  **Range**), the
  kinetic factors up to $b=\ell_b+1$, the Hermite Coulomb tables of every
  nucleus to $\ell_a+\ell_b+1$, the primitive factors $\bar D\bar D$, and
  $2\xi_a$, $2\xi_b$, each formed as `2 * xi` and checked as a pair quantity.
  For each component pair, slot and direction, the M2 cofactors $W$ of $S$,
  $T$ and $V$ at the raised power triple and, when the power $n$ is
  positive, at the lowered one, by the unchanged M2 functions; then
  [`DRV-EQ-004`](../formulation/gradients/derivative-integrals.md#drv-eq-004)
  per cofactor as $D=(2\xi W_+)-(n W_-)$, without the second term for $n=0$,
  checked as a primitive integral of one or two terms; then the M2
  contribution $Y\,\Xi$ with $Y=(\bar D\bar D)\,D$, with the M2 cofactor
  condition. After all primitives each element is multiplied by the
  component normalizations of its original indices, left to right, and must
  be finite.
- **Evaluation order of the operator-center term.** Per primitive pair: the
  pair quantities as in M2, the Hermite Coulomb table of the nucleus to
  $\ell_a+\ell_b+1$; per component pair the M2 products
  $\tilde E^{\mathbf a\mathbf b}_{tuv}$; per direction the sum
  $\sum_{tuv}\tilde E_{tuv}\mathcal R^{(0)}_{(tuv)+\mathbf 1_{\iota}}$
  ($t$ outermost, recursive summation, checked as a primitive integral),
  then $W=(Z_C\cdot\mathrm{sum})\cdot(2\pi/\zeta)$, each product checked; the
  minus signs of [`NAI-EQ-002`](../formulation/integrals/molecular-integrals.md#nai-eq-002)
  and [`DRV-EQ-105`](../derivations/gradients/derivative-integrals.md#drv-eq-105)
  cancel ([`DRV-EQ-106`](../derivations/gradients/derivative-integrals.md#drv-eq-106)).
  $2\pi/\zeta$ is the M2 pair quantity before its negation, kept in the pair
  data (no M2 value changes).
- **Evaluation order of the repulsion kernel.** The M2 order with these
  changes: the bra and ket pairs have coefficients up to $\ell+1$ in both
  powers (one rectangular table to $(\ell_a+1,\ell_b+1)$ per pair,
  range-checked as formed; see **Range**) and, besides the M2 products, the products of every component pair
  with the power of either function raised or lowered in each direction;
  the Hermite Coulomb table of a primitive quartet goes to $L+1$. For the
  slots of the bra, the inner sums of the unshifted ket are formed for bra
  Hermite indices up to $\ell_a+\ell_b+1$ and contracted with the shifted
  bra products; for the slots of the ket, the inner sums of the shifted ket
  products are formed for bra indices up to $\ell_a+\ell_b$ and contracted
  with the unshifted bra products. $D$, the contribution and the
  normalizations as in the one-electron kernel.
- **Solid harmonics.** Each (slot, direction) sub-block is transformed by
  the M2 transformation with its finiteness check (`finite_spherical_block`).
- **Errors.** A function kind other than `cartesian` or `spherical`, or a
  shell or nucleus index outside the basis or molecule, is `internal_error`.
  A range failure is `numerical_failure` at the location of the first shell
  of the call with the M2 message "The integrals of shells $i$, $j$[, $k$,
  $l$] leave the range of <type> at <quantity>; use a wider type" (for the
  operator-center term the two shells of the pair).
- **Boys order.** The Boys function is called to order $L+1$, at most 25 for
  a $(66|66)$ quartet. The M2 algorithm and its error analysis are
  parametric in $n_{\max}$; the M2 Boys references cover the orders up to 30
  ([`integrals.md`](../verification/integrals.md#boys-function-references)),
  so no new Boys test is needed.
- **Nuclear repulsion gradient.** `system::nuclear_repulsion_gradient(molecule)`
  returns `std::vector<std::array<Real, 3>>`, one element per nucleus in input
  order (judge decision J2). Evaluation: for each nucleus $A$ in input order,
  one accumulator per component from zero; for $B=0,\ldots,N_{\mathrm{nuc}}-1$,
  $B\ne A$, in input order: the squared distance $s$ of
  [`system.md`](system.md#evaluation) with the range checks of the energy
  (reported for the pair in increasing order, with the messages of the
  energy), $R=\sqrt s$, $t=Z_AZ_B/R$ as the energy term, $f=t/s$, and per
  component $g\leftarrow g-f\,(R_{A,\iota}-R_{B,\iota})$
  ([`GRD-EQ-001`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-001)).
  A term or accumulator that is not finite is `invalid_input` at
  `system.geometry`, "The nuclear repulsion gradient exceeds the range of
  <type>": in binary32, $f\approx Z_AZ_B/R^{3}$ overflows for nuclei closer
  than about $10^{-12}$ bohr, where the energy is still in range. In
  binary32 the size limit of the energy ([`system.md`](system.md#size-limit-of-binary32))
  is checked first, with the same error, because the gradient is always
  used with the energy.

Gaps of the [verification plan](../verification/gradients.md#oracles-a)
resolved for the tests of part A (clarified in implementation, M5 part A):

- **Oracle precision per type.** The plan's steps ($h$ between $10^{-12}$ and
  $10^{-10}$ bohr at 60 digits; MahoQC uses $h=2^{-34}$, dyadic so that the
  displaced coordinates are exact) give references to about $10^{-30}$
  relative, enough for binary32, binary64 and binary128. For mpfr at 256 bits
  the same difference formula is evaluated at 200 digits with $h=2^{-100}$,
  on a subset of the blocks. The reference is $D(h)$; the estimate
  $\lvert D(h)-D(h/2)\rvert$ is written with each value and twice it is
  added to the tolerance; it is not used to extrapolate. A value is written
  only if the estimate is below $10^{-25}$ (60 digits) or $10^{-85}$ (200
  digits) times the absolute companion of the element.
- **Tolerance of a kernel value.** That of the M2 tests
  ([`reference_support.hpp`](../../modules/integrals/tests/reference_support.hpp)):
  absolute companion and rounding, input and Boys coefficients from the M2
  bound evaluator applied to the evaluation order above, the absolute term
  $11\,t_{\min}N_{\mathrm{comb}}\Gamma$ with the $\Gamma$ of the original
  shells, plus the oracle estimate. A block whose range outcome the bound
  evaluator cannot decide (outcome E, for example an exact zero by
  cancellation that it cannot prove exact) may be refused only with one of
  the listed quantities; no block of the data is surely refused.
- **Sum-rule tolerance.** The plan scales the comparison by the sum of the
  magnitudes of the summed entries; the tests use the sum of the tolerances
  of the entries (each entry is within its tolerance of its exact value and
  the exact entries sum to zero) plus $2n\varepsilon_p$ times the sum of the
  magnitudes of the $n$ computed entries. The measured ratio
  $\lvert\sum\rvert/(\varepsilon_p\sum\lvert\cdot\rvert)$ is reported, as
  the plan's scale. Because this tolerance is implied by the element checks
  when the references satisfy the rule, a second, kernel-only sum rule
  (review A-04) is formed over every element of every evaluated block,
  sampled or not: per element and direction the recursive sum over the
  slots (for the attraction, then the operator-center terms of every
  nucleus in nucleus order) must satisfy
  $\lvert\sum\rvert\le c\,n_{\mathrm{terms}}\,\varepsilon_p\,\bar I$, with
  $n_{\mathrm{terms}}$ the number of summed values (2 for $S$ and $T$,
  $2+N_{\mathrm{nuc}}$ for the attraction, 4 for the repulsion), $\bar I$
  the largest absolute companion of the block's lines of that group in the
  data file (bound data, not reference values), and $c=16$, chosen from the
  measured ratios with margin (recorded in the
  [implementation record](../verification/gradients.md#part-a-implementation-record)).
- **Exact raising identity.** Done in the reference generator: for two
  single-primitive blocks the overlap and kinetic derivatives of every
  Cartesian element are computed exactly with SymPy (symbolic derivative of
  [`GBS-EQ-001`](../formulation/basis/gaussian-basis.md#gbs-eq-001) with
  respect to its center, integrated exactly) and must agree with the finite
  difference; the production values are compared with that difference.
- **Canonical-quartet weighting.** A basis of an $s$ shell (two primitives)
  and a $p$ shell (one primitive) on the oxygen atom and an $s$ shell on one
  hydrogen atom of a water-like molecule (review A-06: with a $p$ shell the
  element orders within the blocks of $(ij|ij)$, $(ii|jj)$ and the other
  orbits are exercised); weights $\Gamma_{\mu\nu\lambda\kappa}=P_{\mu\nu}P_{\lambda\kappa}-\tfrac14(P_{\mu\lambda}P_{\nu\kappa}+P_{\mu\kappa}P_{\nu\lambda})$
  over function indices with a symmetric dyadic $P$, which have the symmetry of
  [`ERI-EQ-005`](../formulation/integrals/molecular-integrals.md#eri-eq-005).
  The contraction over all 81 ordered shell quartets (each evaluated by the
  kernel, every element) and over the 21 canonical shell quartets, whole
  blocks, times their shell-level multiplicity are
  compared with each other and with the contraction of the references, each
  within the sum of $\lvert\Gamma\rvert$ times the element tolerances plus
  the rounding of the sums.
- **Range with $L+1$.** A binary32 shell with $\ell=6$ and one primitive of
  exponent 100, paired with itself: the M2 one-electron block needs
  $\tilde E^{6,8}_{14}=400^{-14}$, in range; the derivative block needs
  $\tilde E^{6,9}_{15}=400^{-15}$, below the range, and is refused at
  `Hermite coefficient` with the M2 message. The same shell with exponent 60:
  every needed coefficient is in range (the smallest,
  $\tilde E^{6,9}_{15}=240^{-15}\approx2.0\times10^{-36}$), but the
  formed, unneeded $\tilde E^{7,9}_{16}=240^{-16}\approx8.3\times10^{-39}$ is
  below the smallest normal binary32 number, and the block is refused with
  the same message (the safe direction of **Range**; review A-01). Both
  refusals are tested.

<a id="gradient"></a>
## Hartree–Fock gradient (part B)

**Typed API (proposed).** `scf_gradient::hf_gradient<Real>(const GradientProblem<Real>&)`
returns `Gradient<Real>`. `GradientProblem` holds views of the molecule,
the resolved basis (one function kind), the `scf::ScfResult` of the converged
determinant, the method, and the overlap cutoff in effect. `Gradient` holds
`total` and the five terms of [`GRD-EQ-005`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-005)
(`nuclear_repulsion`, `one_electron`, `two_electron`, `overlap`,
`truncation`) as $3\times N_{\mathrm{nuc}}$ matrices (direction fastest),
the energy-weighted density, and the diagnostics below. All arithmetic in
`Real` and the active numerical context; no `double` staging.

**Steps.**

1. Rebuild the physical spin Fock matrices $F^{\sigma}$ from the returned
   spin densities with the public `scf` builder (RHF: one Fock; ROHF: the two
   spin Focks, not $F_{\mathrm R}$).
2. Form $\Omega=\sum_{\sigma}P^{\sigma}F^{\sigma}P^{\sigma}$
   ([`GRD-EQ-003`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-003))
   with `linalg` products; symmetrize by triangle averaging.
3. Nuclear term from `system`; one-electron and overlap terms from the
   one-electron derivative matrices; two-electron term from the quartet loop.
4. If overlap modes were dropped, form the complement term
   [`GRD-EQ-004`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-004)
   from the overlap eigenvectors of [`SCF-EQ-002`](../formulation/scf/hartree-fock.md#scf-eq-002)
   (recomputed with `scf::reduce_overlap` in the same type, so that the
   retained and dropped sets are those of the SCF). Owner (D3, 2026-12-13):
   gradients are supported for truncated retained spaces through this term,
   and the gap failure is kept. If the gap
   $\min_{j\in\mathrm{ret},j'\in\mathrm{drop}}(s_j-s_{j'})$ is below
   $64e\max(1,s_{\max})$ (gate value proposed) the result is
   `numerical_failure`, because
   [`GRD-AS-002`](../derivations/gradients/hartree-fock-gradients.md#grd-as-002)
   cannot be resolved in the working precision. A warning is emitted whenever
   the term is nonzero.
5. Sum the terms in the fixed order nuclear, one-electron, two-electron,
   overlap, complement.

**Diagnostics (proposed).** The net force $\sum_A\mathbf g_A$ and net torque
$\sum_A(\mathbf R_A-\mathbf o)\times\mathbf g_A$ about the centroid are
reported with the term scale $g_{\mathrm{scale}}$, the largest absolute
component among the five terms. They are not used to correct the gradient.
A warning is emitted if the net force exceeds the gate $\tau_{\mathrm{sym}}$
of the [threshold table](#thresholds), or the net torque exceeds
$\tau_{\mathrm{sym}}\max(1,\max_A\lVert\mathbf R_A-\mathbf o\rVert)$
where the torque rule applies ([`GRD-EQ-006`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-006)).

**Convergence of the determinant.** The gradient uses the M3 thresholds in
effect; the gradient error is first order in the residual
([accuracy note](../derivations/gradients/hartree-fock-gradients.md#accuracy-at-finite-convergence)).
(proposed) No tighter default is introduced for the gradient executables;
the [verification plan](../verification/gradients.md#precision-per-type)
measures the resulting gradient error per type, and the force thresholds
below are required to exceed the orbital-gradient threshold.

<a id="part-b-clarifications"></a>
### Clarified in implementation, M5 part B

The module is [`scf_gradient.hpp`](../../modules/scf_gradient/include/mahoqc/scf_gradient/scf_gradient.hpp)
with [`scf_gradient.cpp`](../../modules/scf_gradient/src/scf_gradient.cpp); the
executable is [`apps/scf_gradient`](../../apps/scf_gradient/main.cpp), which
reuses the M3/M4 SCF driver shared with `mahoqc-scf`
([`scf_driver.hpp`](../../apps/common/scf_driver.hpp) and
[`scf_calculate.hpp`](../../apps/common/scf_calculate.hpp); B13). The
points below resolve what the part B text leaves open; none changes a
formula. Each has a test, named in the
[implementation record](../verification/gradients.md#part-b-implementation-record).

- **B1 Typed API.** `GradientProblem<Real>` holds, besides the members listed
  above, the function kind of the SCF (`cartesian` or `spherical`), a view of
  the SCF integrals (`scf::ScfProblem`, for the Fock rebuild of step 1 and the
  overlap reduction of step 4; its electron counts are not used), and the
  point group of the covariance check with a flag `enforce_symmetry`
  (symmetry enabled). `Gradient<Real>` holds the warnings as strings;
  `GradientDiagnostics` holds the net force, the net torque, `term_scale`,
  the gate $\tau_{\mathrm{sym}}$, the defect (optional), whether the torque
  rule applies, the dropped count, and the gap with its gate. Free functions
  `symmetry_defect(gradient, group)` and `gradient_symmetry_gate(term_scale)`
  are public. Inconsistent input (shapes, a method without its spin
  densities, a function kind other than one of the two, a retained count
  different from the SCF) is `internal_error`.
- **B2 Additions to `scf`.** `scf::spin_fock(problem, method, alpha, beta, compensated)`
  returns $F^{\alpha}$, $F^{\beta}$ and the electronic energy parts by the
  private SCF contraction (RHF: one Fock of the total density, returned
  twice; UHF and ROHF: the two physical spin Focks, never the Roothaan
  operator). `scf::Orthogonalization` gains `dropped`, the eigenvectors of
  the dropped index set (no columns at full rank). The gradient rebuilds the
  Fock matrices with the compensated summation of the symmetry-enabled SCF in
  every case.
- **B3 Densities and $\Omega$.** RHF uses $P^{\alpha}=P^{\beta}=P/2$ (exact
  halving). $\Omega$ is accumulated as $P^{\alpha}(F^{\alpha}P^{\alpha})$ then
  $P^{\beta}(F^{\beta}P^{\beta})$ with `linalg::multiply` and triangle-averaged.
- **B4 Contraction order.** One-electron and overlap terms: shell pairs
  $i\ge j$, $i$ outer, a pair with $i\ne j$ counted twice; per element the
  two center slots, then the operator-center terms of every nucleus in
  nucleus order. Two-electron term: the canonical shell quartets in the M2
  order ($ij=i(i+1)/2+j$ outer, $kl\le ij$ inner), whole blocks weighted by
  the shell-level multiplicity of part A (C12) with the symmetrized weight
  $\Gamma_{\mu\nu\lambda\kappa}=\tfrac12\big[P_{\mu\nu}P_{\lambda\kappa}-\tfrac12\sum_{\sigma}(P^{\sigma}_{\mu\lambda}P^{\sigma}_{\nu\kappa}+P^{\sigma}_{\mu\kappa}P^{\sigma}_{\nu\lambda})\big]$,
  which has the permutation symmetry of [`ERI-EQ-005`](../formulation/integrals/molecular-integrals.md#eri-eq-005)
  and gives the same contraction as [`GRD-EQ-002`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-002)
  over all ordered quartets. Each term accumulates per component in `Real`.
- **B5 Complement term.** When modes are dropped, the matrices
  $S^{(A\iota)}$ are assembled from the pair blocks; with $U_{\mathrm r}$ and
  $U_{\mathrm d}$ from `scf::reduce_overlap` (cutoff of the SCF, occupation
  capacity 0), $M=U_{\mathrm d}^{T}\big(\sum_{\sigma}F^{\sigma}P^{\sigma}\big)U_{\mathrm r}$
  is divided elementwise by $s_j-s_{j'}$ and contracted with
  $U_{\mathrm d}^{T}S^{(A\iota)}U_{\mathrm r}$, $j$ outer; the result is doubled.
  The gap gate is evaluated right after the Fock rebuild, before any
  derivative integral, as `gap >= gate` (a NaN fails). The message names the
  gap, the gate, the type and [`GRD-AS-002`](../derivations/gradients/hartree-fock-gradients.md#grd-as-002).
  The warning is emitted when any component of the term is nonzero.
- **B6 Diagnostics and warnings.** The torque is taken about the unweighted
  centroid; both warnings compare the largest absolute component. The torque
  rule applies when no mode is dropped or the functions are solid harmonics.
  (proposed, for owner review with the other thresholds; proposal 13) The
  torque gate is $\tau_{\mathrm{sym}}\max(1,\max_A\lVert\mathbf R_A-\mathbf o\rVert)+16r$
  with $r$ the residual of the accepted SCF iteration (hartree): the torque
  sum rule holds only at exact stationarity, and the evaluated torque is
  first order in the residual ([accuracy note](../derivations/gradients/hartree-fock-gradients.md#accuracy-at-finite-convergence)):
  for a rigid rotation with generator $A$ acting on the basis functions it is,
  schematically, a trace of $A$ against the residual, so its residual part
  does not scale with the extent of the molecule, whereas the rounding part
  of a sum of moments does. Measured basis (implementation record): the
  torque is at most 1.03 $r$ in every case and type, so the factor 16 is
  empirical with a margin of about 15, while the design gate
  $\tau_{\mathrm{sym}}\max(1,\text{extent})$ alone warned for every binary128
  and mpfr run. The gate only decides a warning. The force gate is
  unchanged. The factor 256 of $\tau_{\mathrm{sym}}$ is kept: the largest
  measured per-term force sum is 23 $e\,g_{\mathrm{scale}}$ and the largest
  symmetry defect 7.4 $e\,g_{\mathrm{scale}}$ (implementation record).
- **B7 Covariance of continuous groups.** For the defect of
  [`GRD-EQ-007`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-007)
  the generators of an axial group are the quarter turn about its axis and
  the mirror with its stored normal (both fixing every nucleus), and the
  inversion with the `reversal` permutation when the group has one; those of
  the orthogonal group of an atom are the quarter turns about its first and
  third axes and the inversion. A finite group uses all its operations. With
  symmetry enabled the working group is checked (after any descent); with
  symmetry disabled the detected group, when detection succeeded, and the
  defect is only reported.
- **B8 Executable.** The gradient is computed after the SCF and before any
  result member or side-car is written, so that a gradient failure leaves no
  partial result. `thresholds.gradient_symmetry` is always written (not null)
  by `mahoqc-scf-gradient`, because it gates the net-force warning; it follows
  the SCF and symmetry thresholds and is absent from an error document of a
  failure at or before the gradient. `gradient_diagnostics` ends with
  `overlap_gap` (the smallest retained minus the largest dropped overlap
  eigenvalue, `dimensionless`, null at full rank) and `overlap_gap_gate`
  ($64e\max(1,s_{\max})$, `dimensionless`, always written). `gradient` and
  every member of `gradient_terms`, `net_force` and `net_torque` are inline;
  `energy_weighted_density` is always a side-car. `geometry` has the inline
  M1 form `{"unit": "bohr", "atoms": [{"element", "position"}]}`. The gradient
  warnings follow the M3 warnings. Error messages of the M3 driver name the
  running program ("mahoqc-scf-gradient requires method").
- **B9 Restart.** The M3 restart source of `mahoqc-scf-gradient` is a success
  document of `mahoqc-scf` or of `mahoqc-scf-gradient` (its results begin with
  the same M3 members); `mahoqc-scf` still accepts only its own documents.
- **B10 Unit.** `hartree_per_bohr` is added to the
  [unit table](units-and-constants.md#unit-names).
- **B11 Dependencies.** In part B, `scf_gradient` links `core`, `linalg`,
  `system`, `basis`, `integrals`, `symmetry` and `scf`; `optimization` and
  `frequencies` are added with the adapters of parts C and D.
- **B12 Test geometry of the truncation case.** The plan's spacings 0.5,
  0.4 and 0.6 bohr with exponent 0.05 give a smallest retained overlap
  eigenvalue of $3\times10^{-4}$, with which the binary32 SCF does not
  converge and binary64 loses four digits; the constructed geometry is made
  dyadic and scaled by three (spacings 1.5, 1.125 and 1.875 bohr), with the
  cutoff $2.5\times10^{-3}$ between the eigenvalues $2.6\times10^{-4}$ and
  $2.4\times10^{-2}$; one mode is dropped, the gap is resolved and the SCF
  converges in every type. With symmetry enabled (the default), `mahoqc-scf`
  at the plan's geometry fails in M4 before any gradient is computed
  (observed again in the fix round, `Detected group: Cinfv;` prefix
  omitted): with the cutoff $10^{-5}$ (one mode dropped, smallest retained
  eigenvalue $3.3\times10^{-4}$) binary64 gives `numerical_failure` "Invalid
  retained metric rank=3 defect=4.7606700094580736e-14
  gate=2.842170943040403e-14" and binary128 the same message with
  defect $5.23\times10^{-32}$ and gate $2.47\times10^{-32}$; at full rank
  (default cutoff) binary64 gives "Invalid retained metric rank=4
  defect=7.803520415616165e-11 gate=2.842170943040403e-14" and binary128
  defect $1.07\times10^{-28}$, gate $2.47\times10^{-32}$; binary32 stops
  with `not_converged` after 200 iterations at both cutoffs; with the cutoff
  $10^{-3}$ (two modes dropped) all three succeed. (The part B record cited
  `Adapted metric failure` for this geometry; that message was not observed.)
  This is a limitation of M4 for ill-conditioned retained spaces, not of the
  gradient; it is recorded as an open item in the
  [symmetry design](symmetry.md#deferred-open-items). The calibrated geometry
  works with symmetry enabled and disabled. The [metric step](symmetry.md#metric-step)
  of 2026-12-26 is the remedy: with the cutoff $10^{-5}$ the geometry of the plan now runs in binary64 and binary128. The
  adapters hand on `Adaptation::invariance`, that of the optimization in
  [`blocked_frame.hpp`](../../modules/scf_gradient/src/blocked_frame.hpp). The term of the
  dropped modes uses the spectrum and the eigenvectors, which the step does not change;
  no equation or threshold of the gradient changes.
- **B13 Shared SCF driver (fix round of the part B review).** The M3/M4
  driver of `mahoqc-scf` is in `apps/common/`: [`scf_calculate.hpp`](../../apps/common/scf_calculate.hpp)
  (with [`scf_symmetry.hpp`](../../apps/common/scf_symmetry.hpp) and
  [`scf_symmetry_restart.hpp`](../../apps/common/scf_symmetry_restart.hpp),
  formerly `apps/scf/calculate.hpp`, `symmetry.hpp` and
  `symmetry_restart.hpp`) and [`scf_driver.hpp`](../../apps/common/scf_driver.hpp),
  the shared runtime setup, scalar-type dispatch and `main` program
  (`scf_driver_main`) parameterized by the program name, the restart source
  programs and an extension called after the SCF (`NoExtension` for
  `mahoqc-scf`, `GradientExtension` for `mahoqc-scf-gradient`; parts C and D
  reuse it). `mahoqc-scf` is unchanged in behaviour: its output, exit
  status, standard error and side-cars were compared with those of `bb48440`
  ([implementation record](../verification/gradients.md#part-b-implementation-record)).
  `hf_gradient` is split into the named steps of the design (spin densities,
  overlap reduction with the gap gate, energy-weighted density, nuclear,
  one-electron, two-electron and complement terms, total, diagnostics), with
  unchanged arithmetic.

<a id="provider"></a>
## Provider interfaces

Owner (D2, 2026-12-13): each of `optimization` and `frequencies` defines its
own provider interface for what it needs, energy and gradient for
`optimization` and gradient for `frequencies`; `scf_gradient` supplies the
adapters. The interfaces are method independent; the Hartree–Fock
specifics stay in `scf_gradient`. The types and members below are
(proposed).

<a id="provider-interface"></a>
### Interfaces in `optimization` and `frequencies` (proposed)

`optimization::Provider<Real>` and `frequencies::Provider<Real>` are value
types holding callbacks and constants; neither module sees how an energy or
a gradient is computed. The two types are declared separately, each in its
own module, with the members below, so that neither module depends on the
other.

- `evaluate(geometry, start)`: energy and gradient at a geometry, both from
  the same evaluation and both required, in either module (for
  `frequencies` by judge decision J1 of 2026-12-13; see the
  [branch checks](#branch-consistency)). `geometry` is a $3\times N_{\mathrm{nuc}}$ matrix in
  bohr in the atom order and frame of the input molecule; `start` is the
  index of an earlier evaluation from which the provider may carry its
  internal state, or none for the first evaluation. The optimizer passes
  the accepted point the step starts from; the Hessian driver passes the
  reference evaluation for every displaced point. Returns
  the module's own `Evaluation<Real>` with `energy` (hartree), `gradient`
  ($3\times N_{\mathrm{nuc}}$, hartree per bohr), `continuity` (optional
  value in $[0,1]$, the smallest overlap between the state found and the
  state carried from `start`; null when the method has none),
  `energy_scale` (hartree, $S\ge0$, the sum of the magnitudes of the
  components the energy is accumulated from; it sets the
  [energy resolution](#optimizer), [C18](#part-c-clarifications); a provider
  whose energy has no components returns $\lvert E\rvert$),
  `symmetry_defect` (optional, already checked by the provider),
  `inner_iterations` (integer work count, the SCF iterations for HF) and
  `warnings` (strings forwarded to the output). An error of the provider
  is an error of the run; the calling module adds the evaluation index and
  role to its message and does not retry.
- `gradient_noise`: the scale $\varepsilon_g$ of the noise in a gradient
  component (for HF the orbital-gradient threshold in effect). In
  `optimization` it is the floor of the force thresholds; in `frequencies`
  it enters the branch checks.
- `molecule`: the `system` molecule (elements, charge, multiplicity) whose
  geometry is varied; used by `optimization` for the nucleus-coincidence
  check and by `frequencies` for masses.

Both modules apply the gate $1/\sqrt2$ to `continuity` ([branch
diagnostic](#provider-hf) below) and are otherwise ignorant of its meaning.
Synthetic providers built from closed-form energies or gradients implement
the same interfaces for the typed tests
([verification](../verification/gradients.md#oracles-c)).

<a id="rigid-motion-vectors"></a>
### Rigid-motion vectors in `system`

Owner (D2, 2026-12-13): the translation and rotation vectors used by both
modules live in `system`. Judge decision of 2026-12-13 (J2): `system`
stays free of `linalg`, as [`system.md`](system.md) states; its M5
functions take and return plain arrays, in the form `system.md` uses for
positions. A stacked $3N_{\mathrm{nuc}}$ vector is a
`std::vector<std::array<Real, 3>>` with one element per nucleus in input
order; the caller converts to `linalg` containers at its boundary. The
same holds for the (proposed) nuclear repulsion gradient
[`GRD-EQ-001`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-001),
returned as a `std::vector<std::array<Real, 3>>`.

(proposed) `system::rigid_motion_vectors<Real>(positions, weights, origin)`,
with `positions` a `std::vector<std::array<Real, 3>>`, `weights` a
`std::vector<Real>` and `origin` a `std::array<Real, 3>`, returns the six
stacked vectors $(\mathsf t_{\iota})_A=c_A\mathbf e_{\iota}$
and $(\mathsf w_{\iota})_A=c_A\mathbf e_{\iota}\times(\mathbf R_A-\mathbf o)$
as a `std::array` of six stacked vectors, in the order
$\mathsf t_x,\mathsf t_y,\mathsf t_z,\mathsf w_x,\mathsf w_y,\mathsf w_z$,
with per-nucleus weights $c_A>0$ and
origin $\mathbf o$ given by the caller: unit weights and the centroid give
[`OPT-EQ-001`](../formulation/gradients/geometry-optimization.md#opt-eq-001)
for `optimization`; $c_A=\sqrt{M_A}$ and the center of mass give
[`FRQ-EQ-003`](../formulation/gradients/harmonic-frequencies.md#frq-eq-003)
for `frequencies`.

Judge decision of 2026-12-13 (J2): the orthonormalization is in `system`
as well, one implementation with one documented cutoff, called by
`optimization` and `frequencies` with their own weights and origin.
(proposed) `system::orthonormal_rigid_motion_basis<Real>(positions, weights, origin)`
forms the six vectors $\mathsf v_1,\ldots,\mathsf v_6$ above in the order
stated and applies modified Gram–Schmidt twice, with no eigendecomposition:

1. Set $\gamma=\max_j\lVert\mathsf v_j\rVert^{2}$ and the cutoff
   $\tau_{\mathrm{rm}}=64e\max(1,\gamma)$ (value proposed), $e$ the spacing
   at one of `Real` ([thresholds](#thresholds)).
2. For $j=1,\ldots,6$: copy $\mathsf r\leftarrow\mathsf v_j$; subtract,
   one accepted vector at a time, $\mathsf r\leftarrow\mathsf r-\mathsf q_i(\mathsf q_i^{T}\mathsf r)$
   for all accepted $\mathsf q_i$ in acceptance order; repeat this pass once
   (the second pass removes the components reintroduced by rounding in the
   first). If $\lVert\mathsf r\rVert^{2}>\tau_{\mathrm{rm}}$, accept
   $\mathsf q=\mathsf r/\lVert\mathsf r\rVert$; otherwise discard
   $\mathsf v_j$ and continue with the next vector.
3. Return the accepted vectors (a `std::vector` of stacked vectors) and
   their number $n_{\mathrm{ext}}$: 6 for a nonlinear geometry, 5 for a
   linear one, 3 for one nucleus (span and rank decision below).

No new mathematics is introduced in `system`.

**Span and rank decision.** This procedure replaces the earlier
description (eigendecomposition of the $6\times6$ Gram matrix $G$ of the
six vectors, keeping the eigenvalues above $64e\max(1,\gamma_{\max})$,
$\gamma_{\max}$ the largest eigenvalue). The two agree as follows.

- *Exact arithmetic.* Gram–Schmidt accepts $\mathsf v_j$ exactly when it
  is not in the span of $\mathsf v_1,\ldots,\mathsf v_{j-1}$, so the
  accepted vectors span $\operatorname{span}\{\mathsf v_j\}$ and their
  number is $\operatorname{rank}G$: the same span and the same rank.
- *Structure.* Both callers pass the $c_A^{2}$-weighted center as origin
  (the centroid for unit weights, the center of mass for $c_A=\sqrt{M_A}$),
  so $\sum_Ac_A^{2}(\mathbf R_A-\mathbf o)=\mathbf 0$ and every translation
  is orthogonal to every rotation. Then
  $G=\operatorname{diag}(\sigma\mathbf 1_3,\mathsf I)$ with
  $\sigma=\sum_Ac_A^{2}$ and the weighted inertia tensor
  $\mathsf I=\sum_Ac_A^{2}(\lvert\mathbf d_A\rvert^{2}\mathbf 1-\mathbf d_A\mathbf d_A^{T})$,
  $\mathbf d_A=\mathbf R_A-\mathbf o$. The translations are accepted with
  squared residual $\sigma$, an eigenvalue of $G$, in both descriptions.
  The squared rotation residuals are the pivots of the Cholesky
  factorization of $\mathsf I$ in the order $x,y,z$ (each pivot the squared
  distance of the rotation vector from the span of the earlier accepted
  ones). $\operatorname{rank}\mathsf I$ is 3 for a nonlinear geometry, 2
  for a linear one (null vector along the axis) and 0 for one nucleus, so
  $n_{\mathrm{ext}}=6$, 5, 3 under either description.
- *Scale.* $\gamma=\max(\sigma,\max_{\iota}\mathsf I_{\iota\iota})$ and
  $\gamma_{\max}=\max(\sigma,\lambda_{\max}(\mathsf I))$ with
  $\lambda_{\max}(\mathsf I)\le\operatorname{tr}\mathsf I$, hence
  $\gamma\le\gamma_{\max}\le3\gamma$: the two cutoffs differ by at most a
  factor 3.
- *Near the cutoff.* A squared distance from the span of other vectors is
  at least the smallest eigenvalue $\lambda_{\min}$ of their joint Gram
  matrix, and $\lambda_{\min}\ge\lambda_{\min}(\mathsf I)$ by eigenvalue
  interlacing. So a rotation discarded by Gram–Schmidt
  ($\text{pivot}\le64e\max(1,\gamma)$) implies
  $\lambda_{\min}(\mathsf I)\le64e\max(1,\gamma_{\max})$: the eigenvalue
  test discards a direction as well, and in the exact cases above the
  same number. The converse can fail only when
  $\lambda_{\min}(\mathsf I)$ lies at or below the eigenvalue cutoff while
  the pivot exceeds the Gram–Schmidt cutoff, that is, for a geometry that
  is linear to working precision relative to $\gamma$, where either rank
  is an acceptable numerical rank.

The verification checks the decision at a constructed nearly linear
geometry ([verification](../verification/gradients.md#implementation-correctness)).

<a id="symmetry-constraint"></a>
### Symmetry constraint (proposed)

Neither `optimization` nor `frequencies` depends on `symmetry`. When
symmetry is enabled the executable builds, with the public interface of
`symmetry`, the plain linear-algebra data of the fixed working group at the
projected starting geometry that its module needs. `mahoqc-optimize` passes
an `optimization::SymmetryConstraint<Real>`: the center $\mathbf o$ and the
orthogonal projector $\Pi_{\mathrm{sym}}$
($3N_{\mathrm{nuc}}\times3N_{\mathrm{nuc}}$) onto symmetric Cartesian
displacements. Fixed-action re-projection of a geometry
([`SYM-EQ-002`](../formulation/symmetry/point-groups.md#sym-eq-002)) is then
$\mathsf r\leftarrow\mathbf o+\Pi_{\mathrm{sym}}(\mathsf r-\mathbf o)$ in
stacked form, and gradient projection is $\Pi_{\mathrm{sym}}\mathsf g$.
`mahoqc-frequencies` passes `frequencies::SymmetryOperations<Real>`: the
Cartesian operations $T_g$ (atom permutation and $3\times3$ orthogonal
matrix; generators for continuous groups), used for the Hessian defect.
These are linear algebra on given matrices; no group theory is repeated in
either module. Without symmetry the data are absent.

<a id="provider-hf"></a>
### Hartree–Fock adapters in `scf_gradient` (proposed)

`scf_gradient::make_optimization_provider<Real>(...)` returns an
`optimization::Provider<Real>` and
`scf_gradient::make_frequencies_provider<Real>(...)` a
`frequencies::Provider<Real>`. Both adapt one common Hartree–Fock evaluator
(the "provider" below) that evaluates the SCF energy and gradient
at a geometry; the frequencies adapter always returns the energy as well,
so that every branch check of part D runs for Hartree–Fock. The evaluator
keeps basis, method, thresholds, symmetry policy and numerical context
fixed. It owns the integral evaluation at each geometry
and keeps the converged orbitals of each evaluation, keyed by index, for
later `start` arguments.

- **First evaluation.** Uses the input guess (core or a validated M3
  restart).
- **Energy scale.** Every evaluation returns
  $S=\lvert E_1\rvert+\lvert E_2\rvert+E_{\mathrm{nuc}}$ of its SCF result
  (`scf_gradient::energy_scale`): the one-electron energy, the
  two-electron energy and the nuclear repulsion, for UHF and ROHF the totals
  over the spins ([C18](#part-c-clarifications)).
- **Later evaluations (proposed).** Start from the occupied orbitals of
  evaluation `start`, carried to the new geometry: project each occupied
  block into the new retained span with $\Pi_S=XX^{T}S$ and orthonormalize it
  in the new metric by the symmetric (Löwdin) procedure,
  $C\leftarrow C(C^{T}SC)^{-1/2}$. For ROHF orthonormalize the closed block
  first, then remove its span from the open block and orthonormalize that,
  so that nesting is kept. UHF blocks are treated separately. This is an
  internal guess of the provider; the M3 file restart, which refuses repair,
  is unchanged. With symmetry enabled the carried orbitals keep their labels,
  because $\Pi_S$ and the metric are invariant under the fixed group.
- **Branch diagnostic (proposed).** After convergence the provider reports,
  for each spin, the smallest singular value $\varsigma_{\min}$ of
  $C_{\mathrm{new,occ}}^{T}SC_{\mathrm{guess,occ}}$ (both in the new metric).
  The smaller of the per-spin values is returned as `continuity`.
  When $\varsigma_{\min}<1/\sqrt2$, some occupied direction kept less than
  half its weight and the branch may have changed. In the optimizer this
  is a warning (a branch change between accepted points shows up in the
  energy and the ratio test). In the Hessian driver it is
  `numerical_failure` together with the
  [consistency checks](#branch-consistency) of part D, because a single
  column from another branch makes $\mathsf D$ a mixture of two surfaces
  and the frequencies wrong.
- **Retained rank (owner D3: failure kept).** If the retained or dropped
  count differs from the first evaluation, the result is
  `numerical_failure` with both counts, because the energy surface is
  discontinuous there
  ([`GRD-AS-002`](../derivations/gradients/hartree-fock-gradients.md#grd-as-002)).
- **Symmetry.** Each evaluation applies the symmetry policy of
  [symmetry interaction](#symmetry-interaction-proposed), checks the
  gradient symmetry defect against $\tau_{\mathrm{sym}}$ and returns it;
  detection of a strictly larger group at a later geometry is returned as a
  warning.

With M10, part E, the settings can hold the function of a method beyond Hartree–Fock and the scale of its
gradient noise ([evaluator with a method](mp2-gradients.md#path-evaluator)). `mahoqc-optimize` and `mahoqc-frequencies` give it
one with `method.correlation` `"mp2"`. Without a function the evaluator does what is stated above.

<a id="optimizer"></a>
## Optimizer (part C)

Owner: Cartesian BFGS with a trust region; convergence on the largest and
RMS force and displacement; no internal coordinates, constraints or
transition states; implemented in `optimization` (D2, 2026-12-13). All
parameters below are (proposed).

**Typed API (proposed).** `optimization::optimize<Real>(const Provider<Real>&, const OptimizationSettings<Real>&, const std::optional<SymmetryConstraint<Real>>&)`
returns `OptimizationResult<Real>` (iteration rows, final geometry, final
evaluation, trajectory, convergence measures, energy resolution, search
dimension, external count and warnings). The starting geometry is
that of the provider's molecule. `OptimizationSettings` holds the
thresholds of the [table](#thresholds), the trust-region constants, $k_0$
and the evaluation cap.

**Subspace.** At each accepted geometry build, with the
[rigid-motion vectors](#rigid-motion-vectors) of `system`, the external vectors of
[`OPT-EQ-001`](../formulation/gradients/geometry-optimization.md#opt-eq-001)
in orthonormal form (unit weights, centroid; the cutoff
$\tau_{\mathrm{rm}}$ is that of `system`), and form $\Pi$ of
[`OPT-EQ-002`](../formulation/gradients/geometry-optimization.md#opt-eq-002)
together with an orthonormal basis $Z$ of its range (eigenvectors of $\Pi$
with eigenvalue above $1/2$; the eigenvalues of the projector are 0 or 1
to rounding). All model computations use reduced
coordinates in $Z$. A single nucleus has an empty search space: the run
evaluates one gradient and returns converged at iteration 1.

**Initial matrix.** $\mathsf B_0=k_0I$ with $k_0=1/2$ hartree per bohr
squared, a magnitude typical of stretching and bending curvatures; the input
may override $k_0$. A scaled identity commutes with every group action, so
symmetric runs stay symmetric ([`OPT-EQ-106`](../derivations/gradients/geometry-optimization.md#opt-eq-106)).

**Step.** Diagonalize $Z^{T}\mathsf BZ$ with `linalg::symmetric_eigen`. If
the Newton step fits, take it; otherwise find $\eta$ of
[`OPT-EQ-101`](../derivations/gradients/geometry-optimization.md#opt-eq-101)
by bisection on $[0,\lVert\bar{\mathsf g}\rVert/\Delta]$ until the bracket
is below $8e$ times its upper end or 200 halvings, whichever is first, and
take the step of the upper end (which lies inside the ball). Fail with
`numerical_failure` if a reduced eigenvalue of $\mathsf B$ is not positive
(it cannot be in exact arithmetic).

**Ratio, acceptance and radius.** Let $\Delta E$ be the actual change and
$\Delta m<0$ the predicted change. Let
$\varepsilon_E=c_Ee\max(1,S)$ be the energy resolution, with the prefactor
$c_E=16$ and $S$ the provider's `energy_scale` of the current accepted
point, the point the step starts from (for HF
$S=\lvert E_1\rvert+\lvert E_2\rvert+E_{\mathrm{nuc}}$; owner decision of
2026-12-14 on review C-01, [C18](#part-c-clarifications)). The energy is a
sum of large terms of opposite sign, and the rounding error of a difference
of two energies grows with the magnitudes summed, not with $\lvert E\rvert$;
see [C18](#part-c-clarifications) for the empirical printed-energy proxy.
Rejection leaves the step-start scale unchanged. Output reports the final
accepted point's resolution, not the history of trial thresholds.
For binary32 water in STO-3G ($S\approx169$ hartree) $\varepsilon_E$
is about $3.2\times10^{-4}$ hartree, against a peak printed-energy proxy of
about $4.8\times10^{-5}$ hartree and $2.3\times10^{-3}$ for the earlier draft's
$256e\max(1,\lvert E\rvert)$, which disabled the ratio test long before
convergence. Let $\bar{\mathsf g}$ and
$\bar{\mathsf g}_{\mathrm{new}}$ be the projected gradients at the current and
the trial point, both projected with the current $\Pi$.

| Condition | Action |
| --- | --- |
| $\lvert\Delta m\rvert\le\varepsilon_E$ (energy unresolved) | Accept only if $\bar{\mathsf g}_{\mathrm{new}}^{T}\mathsf p\le0$ or $\lVert\bar{\mathsf g}_{\mathrm{new}}\rVert\le\lVert\bar{\mathsf g}\rVert$; otherwise reject and set $\Delta\leftarrow\lVert\mathsf p\rVert/4$. $\rho$ reported as `null`; radius unchanged on acceptance. The energy change is never used as the acceptance criterion in this regime |
| $\rho\le0$ (energy did not decrease) | Reject; $\Delta\leftarrow\lVert\mathsf p\rVert/4$ |
| $0<\rho<1/4$ | Accept; $\Delta\leftarrow\lVert\mathsf p\rVert/4$ |
| $1/4\le\rho\le3/4$, or $\rho>3/4$ with $\lVert\mathsf p\rVert<0.9\Delta$ | Accept; radius unchanged |
| $\rho>3/4$ and $\lVert\mathsf p\rVert\ge0.9\Delta$ | Accept; $\Delta\leftarrow\min(2\Delta,\Delta_{\max})$ |

Defaults: $\Delta_0=0.3$ bohr, $\Delta_{\max}=1$ bohr, both overridable. If
$\Delta$ falls below $\tau_{D,\max}/16$ while the force tests fail, the
result is `numerical_failure` ("trust radius collapsed"): the energy and the
gradient are then inconsistent at resolvable step lengths.

**Update.** After every evaluated trial point, accepted or rejected, form
$\mathsf s$ and $\mathsf y$ in the reduced coordinates of the point the step
started from and apply [`OPT-EQ-005`](../formulation/gradients/geometry-optimization.md#opt-eq-005)
when $\mathsf y^{T}\mathsf s>\sqrt e\lVert\mathsf y\rVert\lVert\mathsf s\rVert$;
otherwise skip and record `skipped`. $\mathsf B$ is stored in full Cartesian
form, $3N_{\mathrm{nuc}}\times3N_{\mathrm{nuc}}$, as $Z\mathsf B_{\mathrm{red}}Z^{T}$
plus $k_0(I-ZZ^{T})$, so that a change of $\Pi$ between geometries keeps a
positive-definite matrix on the new range.

**Symmetry projection.** With the [symmetry constraint](#symmetry-constraint),
as specified in [symmetry interaction](#symmetry-interaction-proposed).

**Convergence and cap.** [`OPT-EQ-006`](../formulation/gradients/geometry-optimization.md#opt-eq-006)
with the thresholds of the [table](#thresholds), evaluated after every
accepted point, with the predicted step computed from the current
$\mathsf B$ and $\Delta$. M5 accepts equality at each threshold; only the
four measures come from [Schlegel (1982)](../references/bibliography.md#schlegel-1982),
p. 216. The cap counts energy-and-gradient evaluations,
default 100 for every type. Exhausting it is `not_converged`.

<a id="part-c-clarifications"></a>
### Clarified in implementation, M5 part C

The module is [`optimization.hpp`](../../modules/optimization/include/mahoqc/optimization/optimization.hpp)
with [`optimization.cpp`](../../modules/optimization/src/optimization.cpp); the
rigid-motion vectors are in [`rigid_motion.hpp`](../../modules/system/include/mahoqc/system/rigid_motion.hpp);
the Hartree–Fock adapter and the symmetry constraint are in
[`optimization_provider.hpp`](../../modules/scf_gradient/include/mahoqc/scf_gradient/optimization_provider.hpp)
with [`optimization_provider.cpp`](../../modules/scf_gradient/src/optimization_provider.cpp);
the executable is [`apps/optimize`](../../apps/optimize/main.cpp)
([`optimize.hpp`](../../apps/optimize/optimize.hpp)), built on the shared SCF
driver of B13. The points below resolve what the part C text leaves open;
none changes a formula. Each has a test, named in the
[implementation record](../verification/gradients.md#part-c-implementation-record).

- **C1 Typed API.** `optimization::Provider<Real>` holds `evaluate`, a
  `std::function` of the geometry ($3\times N_{\mathrm{nuc}}$ `linalg::Matrix`)
  and `start`, `gradient_noise` and the `molecule` (by value). `start` is the
  number of the earlier evaluation, counted from 1 in the order of the calls,
  the same numbers as the `iteration` rows. `optimization::Evaluation<Real>`
  has the members of the [interface](#provider-interface).
  `OptimizationSettings<Real>` holds the four thresholds, $\Delta_0$,
  $\Delta_{\max}$, $k_0$, the evaluation cap `max_evaluations` and the energy
  resolution factor $c_E$; `default_settings<Real>()` gives the defaults.
  The parts of the algorithm (`search_subspace`, `trust_region_step`,
  `bfgs_update`, `measures`) are public for the tests. `OptimizationResult`
  reports `search_dimension` and `external_count` at the final point. Inconsistent settings
  (a nonpositive or nonfinite value, $\Delta_0>\Delta_{\max}$, a cap below 1, a
  force threshold below `gradient_noise`) and wrong shapes are
  `internal_error`: the executable validates its input first.
- **C2 Rows.** One row per evaluation, accepted or rejected, numbered from 1.
  `energy` is that of the evaluated point and `energy_change` its difference
  to the current accepted point (null in row 1). For row 1 and every accepted
  row the four measures are those of [`OPT-EQ-006`](../formulation/gradients/geometry-optimization.md#opt-eq-006)
  at the (new) accepted point, with the step predicted from the updated
  $\mathsf B$ and $\Delta$; for a rejected row they are the trial gradient
  projected with the current $\Pi$ and the rejected step. `trust_radius` is
  the radius after the decision of the row. `ratio` is null in row 1 and in
  the unresolved regime. `hessian_update` is `none` in row 1.
- **C3 Convergence.** The test runs on row 1 as well, so that a start at a
  stationary point stops without a step, and after every accepted point. An
  empty search space (rank of $\Pi$ zero: a single nucleus, or a symmetry
  constraint that leaves no internal displacement) converges at row 1 with
  zero measures.
- **C4 Boundary step.** The bisection stops when the bracket is below $8e$
  times its upper end or after 200 halvings. For mpfr at 256 bits or more the
  200 halvings come first, so a boundary step has $\lVert\mathsf p\rVert/\Delta$
  equal to one within about $2^{-200}$ instead of $8e$; the step is still
  inside the ball. The tests use the resolution $64\max(e,2^{-196})$.
- **C5 Update.** $\mathsf s$ is the actual displacement of the trial point,
  after the symmetry re-projection, and $\mathsf y$ the change of the raw
  gradient; both are reduced with $Z$ of the start point. A nonpositive
  $\mathsf s^{T}\mathsf B\mathsf s$ is `numerical_failure` (it cannot occur
  for a positive-definite reduced $\mathsf B$). The start geometry is not
  re-projected (the SCF driver has already projected it at fixed action);
  every trial geometry is.
- **C6 Collapse and coincidence.** The collapse test runs after every
  decision: $\Delta<\tau_{D,\max}/16$ while the force tests at the current
  point fail. Two nuclei coincide when all three trial coordinates are equal
  in the working type ("Nuclei $i$ and $j$ coincide after the step from
  evaluation $k$").
- **C7 Errors of the provider.** The message is prefixed with
  "Evaluation $k$ (initial point): " or "Evaluation $k$ (trial point from
  evaluation $j$): "; kind and location are kept. In `mahoqc-optimize` the
  first evaluation is the SCF of the driver: its `not_converged` and the
  errors of its gradient carry the prefix "Evaluation 1 (initial point): ";
  its validation, overlap and restart errors are those of M3 without prefix.
- **C8 Warnings.** The provider's warnings are forwarded once each, in order
  of first appearance. A `continuity` below $1/\sqrt2$ adds "Branch overlap
  $v$ below 1/sqrt(2) at evaluation $k$: the electronic state may have
  changed branch". `mahoqc-optimize` writes them after the warning of the
  symmetry stage (`Symmetry detection failed`, issued before the first SCF),
  then, with symmetry enabled, a working group other than C1 and a nonempty
  search space (`search_dimension` > 0, so not for a single atom),
  "Symmetric optimization: the result is a stationary point within the
  symmetric subspace; check its minimum character with frequencies", then
  the M3 warnings of the final SCF. (Review C-07: the condition on the
  search space was added.)
- **C9 Thresholds.** A user force threshold below the orbital-gradient
  threshold in effect is `invalid_input` at its key; a default force
  threshold below it (only possible with a raised `orbital_gradient`) is
  raised to it and reported. The displacement thresholds have no floor
  (judge decision on review C-06: no floor and no code change); a
  run with a displacement threshold below the scalar type's resolution can
  end in `not_converged` at the evaluation cap, as the manual states.
  `thresholds` lists the SCF and symmetry keys, then `max_force`,
  `rms_force`, `max_displacement`, `rms_displacement`, then
  `gradient_symmetry` (the gate of the final evaluation) and
  `energy_resolution` ($\varepsilon_E$ with the energy scale of the final
  evaluation, [C18](#part-c-clarifications)).
- **C10 Validation order.** The `optimization` section and the four
  thresholds are validated after the system, method, symmetry, basis and
  integral stages and before the first SCF solve. The overlap reduction and
  the restart checks run inside that solve, so an input with both an invalid
  M5 option and an invalid restart reports the M5 option.
- **C11 Input.** `initial_trust_radius` and `max_trust_radius` are
  `{"value", "unit"}` with unit `bohr` or `angstrom` (converted with the
  CODATA 2022 factor of the geometry reader), positive and finite;
  `initial_hessian_scale` has the unit `hartree_per_bohr_squared` only. Errors
  are at `optimization.<key>.value` or `.unit`; $\Delta_0>\Delta_{\max}$ at
  `optimization.initial_trust_radius`. `max_iterations` is the evaluation cap
  (every energy-and-gradient evaluation, the first and the rejected ones
  included). The echo holds the whole section with its defaults and the four
  thresholds in `numerics.thresholds`.
- **C12 Sections in the common reader.** `io::read_run_settings` and
  `io::read_input` take the optional sections that the calling executable
  owns; `mahoqc-optimize` passes `optimization`. Without it the key is
  unknown, so `mahoqc-scf` and `mahoqc-scf-gradient` refuse `optimization`
  (and `frequencies`) as before, and every other executable is unchanged.
- **C13 Output.** The M3 members are not written at the top level. `symmetry`
  is the M4 record of the first evaluation (its occupations by species from
  the first determinant) followed by `kept_group` (the working group, null
  when disabled) and `larger_group_detected` (the group found at the final
  geometry, or null). `final_scf` holds the M3 members of the final SCF in
  their order without `symmetry`, with the M3 side-car names. The last member,
  `trajectory`, is always a side-car, shape $[3,N_{\mathrm{nuc}},n_{\mathrm{acc}}]$ in
  bohr, direction fastest, the accepted geometries in order.
- **C14 Restart.** The restart sources of `mahoqc-optimize` are success
  documents of `mahoqc-scf` and `mahoqc-scf-gradient` at the same geometry.
  An output of `mahoqc-optimize` is refused (its SCF members are under
  `final_scf` and at another geometry); its `final_geometry` can start a new
  run.
- **C15 Evaluator.** The first evaluation is the SCF and gradient of the
  driver. A later one rebuilds the molecule with the new positions, the
  basis from the same input (named basis-set data read once from the data
  directory found by the same rule), the integrals and the overlap
  reduction; a retained or dropped count different from the first
  evaluation is `numerical_failure` before the SCF. The carried guess is
  orthonormalized by the symmetric procedure; a block whose metric
  $C^{T}SC$ has its smallest eigenvalue at or below $64e\max(1,\lambda_{\max})$
  is `numerical_failure`. With symmetry the occupied labels of evaluation
  `start` are carried, the fixed working group is adapted again at the new
  geometry, fixed occupations are applied again, and a
  descent requested at a later geometry is `numerical_failure` (the group is
  fixed for the run). The covariance check of the working group is enforced
  at every evaluation; with symmetry disabled no defect is computed (rows
  report null). The branch diagnostic uses the occupied block for RHF, the
  alpha and beta blocks for UHF, and the alpha block and the closed block for
  ROHF; it resolves singular values to about $e^{1/2}$ (eigenvalues of
  $M^{T}M$), which is far finer than the gate. The evaluator keeps the
  occupied orbitals and the record (molecule, SCF result, gradient) only of
  the start of the latest call and of the latest evaluation, the only
  possible later starts and final points; the others are released at each
  call (review C-10). The basis at a later geometry is built by the public
  `basis::make_basis_set_from_data` from the data read once (review C-09).
- **C16 Larger group.** "Strictly larger": the orthogonal group above axial
  groups above finite groups, finite groups by their order, compared with the
  group detected at the first evaluation, using the same detection distance;
  a detection failure at a later geometry is ignored. Because a converged
  point is symmetric only within the displacement thresholds (order
  $e^{1/2}$ bohr) and the default detection tolerance is of order $e^{3/4}$,
  the warning appears in practice only when the input raises
  `symmetry_distance`. Owner informed (review C-06, by the judge): a looser
  detection distance for this check only, or dropping the feature, is the
  owner's choice; the code is unchanged.
- **C17 Symmetry constraint.** Built by `scf_gradient::symmetry_constraint`
  from the working group, with the public `covariance_operations` (the
  generators of B7, formerly private): for a finite group the average of
  $T_g$; for a continuous group the projector onto the null space of
  $\sum_g(T_g-I)^{T}(T_g-I)$, whose other eigenvalues are at least 2
  (quarter turns, mirrors, inversion), with the cutoff 1.
- **C18 Energy resolution (owner decision 2026-12-14, option (b), review C-01).**
  $\varepsilon_E=16e\max(1,S)$ with $S$ the provider's `energy_scale`; the
  HF adapter returns
  $S=\lvert E_1\rvert+\lvert E_2\rvert+E_{\mathrm{nuc}}$ of each SCF
  result (`scf_gradient::energy_scale`; for UHF and ROHF the totals over the
  spins), synthetic providers their own scale. The step from the current
  accepted point is classified with $S$ of that point; the reported
  `energy_resolution` uses $S$ of the final evaluation, which is the last
  accepted point. A rejection does not refresh $S$. Here $e$ is spacing at one.
  The earlier [calibration](../verification/gradients.md#part-c-implementation-record)
  uses an empirical printed-energy proxy: [`optimization-energy-noise.py`](../../tools/reference/optimization-energy-noise.py)
  differences JSON decimals (including the references), not reconstructed
  working-type values or optimizer subtractions. Each line has 21 points
  $\mathsf r_j=\mathsf r_0+j\delta\mathsf d$, $j=0,\ldots,20$, parameter increment
  $\delta=2^{-10}$ bohr, non-unit integer direction $\mathsf d$ and Cartesian
  spacing $\delta\lVert\mathsf d\rVert$. With the first reference scale fixed
  per line, ratios to $e\max(1,S)$ were about 1.99–7.75; the smallest margins
  to 16 were about 2.1 (C2H4 binary32) and 2.8 (NH2 binary64). The earlier
  normalization by $e\max(1,\lvert E\rvert)$ gave ratios up to about 26.1.
  These observations are not bounds.
  For MP2 (M10, part E) the provider returns the energy corrected for the SCF residual and an $S$ with
  [more terms](mp2-gradients.md#path-evaluator); the formula and the factor stay, and the resolution covers rounding only.
- <a id="c19"></a> **C19 Soft modes.** Judge decision 2026-12-15, option A,
  supersedes owner option D of 2026-12-14. Keep the four tests, including at
  row 1, without a step-span warning, count or gate. The experimental warning
  missed the [synthetic triangle](../verification/gradients.md#part-c-implementation-record):
  full numerical span despite about 0.52 bohr absolute error in the 0–2 bond
  after 7 evaluations at binary32 defaults ($10^{-3}$ hartree/bohr² spring).
  A mixed step can complete the span without establishing soft curvature.
  Span does not identify unchanged entries of $\mathsf B$. An exact stiff
  start without steps would warn, and tiny asymmetric components of short
  steps can change the classification across precisions. There is no separate
  need for a rank diagnostic. See the [manual](../manual/mahoqc-optimize.md#limits-per-scalar-type)
  for checking geometry sensitivity.

<a id="hessian-and-frequencies"></a>
## Finite-difference Hessian and harmonic analysis (part D)

Owner: Hessian by finite differences of analytic gradients; mass-weighted
Hessian with translations and rotations projected out; masses of the most
abundant isotope (2026-12-11); neutral-atom masses (D4, 2026-12-13);
implemented in `frequencies` (D2, 2026-12-13).

**Typed API (proposed).** `frequencies::finite_difference_hessian<Real>(const Provider<Real>&, Real h, ...)`
performs steps 1–3 and returns the Hessian, the asymmetry, the reference
evaluation and the branch-check record;
`frequencies::harmonic_analysis<Real>(hessian, masses, geometry, ...)`
performs steps 4–5 and needs no provider, so that a Hessian from another
source (a later analytic Hessian) can be analysed by the same code.
`frequencies::resolve_masses<Real>(molecule, overrides, table)` applies
the per-atom overrides and the isotope table read by `system`.

0. (proposed) Resolve masses during input validation, before the
   reference evaluation: input override per atom, else the isotope table.
   The installed table is read only if some atom has no override. An
   uncovered element is `invalid_input` at `frequencies.masses` naming
   the atom and its element. No SCF runs before masses are
   resolved ([errors](#validation-and-errors)).
1. Evaluate the reference energy and gradient at the input geometry with
   the input's symmetry policy (projected geometry when enabled).
2. (proposed) Evaluate the $6N_{\mathrm{nuc}}$ displaced gradients in the
   fixed order: atom, then $x,y,z$, then $+h$ before $-h$, each with
   symmetry **disabled** and starting from the reference orbitals carried to
   the displaced geometry. No displaced evaluation uses another displaced
   result. Translational or point-group redundancy of displacements is not
   exploited (deferred).
3. Form $\mathsf D$, $\mathsf H$ and $a_{\mathsf H}$ of
   [`FRQ-EQ-001`](../formulation/gradients/harmonic-frequencies.md#frq-eq-001),
   and apply the [branch checks](#branch-consistency) below; a failed check
   is `numerical_failure`.
4. With the masses resolved in step 0, form
   $\mathsf H_{\mathrm{mw}}$, build, with the
   [rigid-motion vectors](#rigid-motion-vectors) of `system`, the external vectors of
   [`FRQ-EQ-003`](../formulation/gradients/harmonic-frequencies.md#frq-eq-003)
   in orthonormal form (weights $\sqrt{M_A}$, center of mass, the cutoff
   of `system`), and
   diagonalize $Z_{\mathrm{int}}^{T}\mathsf H_{\mathrm{mw}}Z_{\mathrm{int}}$.
5. Report $n_{\mathrm{ext}}$, the harmonic quanta and wavenumbers of
   [`FRQ-EQ-005`](../formulation/gradients/harmonic-frequencies.md#frq-eq-005)
   in ascending order of $\theta_k$, and the external residual
   $\lVert(I-\Pi^{\mathrm{mw}}_{\mathrm{ext}})\mathsf H_{\mathrm{mw}}\Pi^{\mathrm{mw}}_{\mathrm{ext}}\rVert_{\max}$
   together with $\max_k\lvert(\Pi^{\mathrm{mw}}_{\mathrm{ext}}\mathsf H_{\mathrm{mw}}\Pi^{\mathrm{mw}}_{\mathrm{ext}})\rvert$
   as diagnostics of residual external curvature.
6. (proposed) Warn when the projected reference gradient exceeds the default
   $\tau_{F,\max}$ ("frequencies at a non-stationary geometry") and when any
   $\theta_k<0$ (count of imaginary modes).
7. (proposed, part D; from the part B review, not implemented in part B)
   Warn when an overlap eigenvalue of the reference evaluation lies within
   the gap gate of the cutoff, $\min_j\lvert s_j-\tau_S\rvert<64e\max(1,s_{\max})$:
   the second half of [`GRD-AS-002`](../derivations/gradients/hartree-fock-gradients.md#grd-as-002)
   (no eigenvalue at the cutoff) is then not resolved, the energy need not be
   differentiable there, and a displacement of $\pm h$ can change the retained
   set (which the rank check then reports as `numerical_failure`). Part B
   reports only the retained/dropped gap and its gate (`overlap_gap`,
   `overlap_gap_gate`).

### Part D implementation choices (2026-12-15)

- Follow C1, C7, C8, C10, C12, C14 and C15 for consistent indexing,
  error context, warning deduplication, validation and restart. Evaluation
  1 is the reference; displaced calls always name 1, without labels or
  blocking. Pair checks name both signs because neither point alone is
  identifiable as the cause. Displacement counts exclude the reference.
- Use the J2 basis and diagonalize its complementary projector (select
  the known number of largest eigenvalues, separated by a unit gap) to
  avoid dividing by nearly dependent Cartesian pivots. Report both
  residuals as maximum absolute entries in full mass-weighted coordinates,
  unit `hartree_per_bohr_squared_per_electron_mass`. Test stationarity in
  Cartesian force units after removing rigid motion, not after mass scaling
  or restriction to a symmetry species, so isotope overrides cannot change
  the warning. A single atom has empty spectra and a zero-column side-car.
- The step is a scalar threshold in bohr. Echo the original token and kind
  if supplied; serialize the default and effective threshold in working precision.
  At each actual reference coordinate $x$ after projection, store both working
  endpoints $x_+=x+h$, $x_-=x-h$ before either evaluation. Require finite
  endpoints and finite positive lengths $d=x_+-x,x-x_-$ with
  $\lvert d-h\rvert\le h\sqrt e$ for each. Otherwise refuse with
  `numerical_failure`, null location, coordinate, sign and advice to recenter
  or increase precision. Use those endpoints and the original denominator.
  This screens relative distortion at the nominal default Hessian error scale
  of [`FRQ-EQ-106`](../derivations/gradients/harmonic-frequencies.md#frq-eq-106),
  not all finite-precision frame dependence or gradient errors. Echo an omitted mass list as
  empty to distinguish defaults from overrides. Resolve the installed
  table relative to the executable independently of basis overrides;
  `MAHOQC_ISOTOPE_DATA_DIR` overrides that directory with an absolute
  path for relocation, like the corresponding basis variable.
  Pin the reviewed digest in the reader as well as in provenance to detect
  replacement of both files. Only the data file enters runtime provenance.
- Evaluate energy differences about the reference to limit cancellation.
  Keep the proposed step, slope and noise factors. At 0.01 bohr the trial
  fourth-derivative scale of 1 rejected smooth H2 and OH (ratios 1.669
  and 1.406); use 4 for about a factor of two margin over the largest
  observed ratio in the truncation regime. This is not an error bound.

<a id="branch-consistency"></a>
### Branch checks of the displaced evaluations (proposed)

M3 re-occupies by aufbau at every iteration, and displaced evaluations run
without symmetry. If the reference determinant is not the aufbau state of
the unconstrained problem (for example a symmetry-blocked state with
per-species occupations), a displaced SCF can relax to another branch. We test
for inconsistency with numbers already computed: the energies
$E_0$, $E_{k}^{\pm}=E(\mathsf r_0\pm h\mathbf e_k)$ and the gradients
$\mathsf g_0$, $\mathsf g_k^{\pm}$. Let $\varepsilon_E$ be the energy
resolution defined for the [optimizer](#optimizer) (the same formula,
evaluated in `frequencies` with the `energy_scale` of the reference
evaluation), $\varepsilon_g$ the provider's
`gradient_noise` (for HF the orbital-gradient threshold in effect), and
$t_k=\lvert g^{+}_{k,k}-2g_{0,k}+g^{-}_{k,k}\rvert$, where $g^{\pm}_{k,k}$ is
component $k$ of $\mathsf g_k^{\pm}$, so that $t_k/h^{2}$ estimates the third
derivative of the energy along coordinate $k$. On one smooth branch Taylor
expansion gives the leading terms $h^{3}E'''/3$ and $h^{4}E''''/12$ of the
two residuals below. For every coordinate $k$:

- **Slope check.** $\lvert E_k^{+}-E_k^{-}-2hg_{0,k}\rvert\le\tfrac h2t_k+4\varepsilon_E+4h\varepsilon_g$.
- **Curvature check.** $\lvert E_k^{+}+E_k^{-}-2E_0-h^{2}\mathsf D_{kk}\rvert\le16\varepsilon_E+4h\varepsilon_g+\tfrac14K_4h^{4}$,
  with $K_4=4$ hartree per bohr⁴ (calibration above).
- **Overlap check.** `continuity` $\ge1/\sqrt2$ for every displaced
  evaluation whose provider returns it (for HF $\varsigma_{\min}$,
  [provider](#provider-hf)).

The slope and curvature checks need the energies. By judge decision J1 of
2026-12-13 the `frequencies` provider returns the energy as well as the
gradient, both required; the slope and curvature checks always run, and
there is no path that skips them. The overlap check runs whenever the
provider supplies `continuity` (always for HF).

The factors are calibrated on the part D examples. Longitudinal probes
and finite overlap cannot certify mixed derivatives or state identity.
Even on a smooth stiff surface the fourth-order residual can scale like the
curvature gate and exceed it over several steps. A failed consistency check
is fatal, not proof of switching. Keep the C18 reference scale and all J1
gates; no automatic retry, adaptive step or stronger state tracking. The output reports the largest ratio of each residual to
its gate. The alternative of refusing a reference occupation that is not
the unconstrained aufbau state was not chosen, because it would forbid
frequencies for legitimate symmetry-blocked states whose displaced runs
stay on the branch.

<a id="isotope-mass-data"></a>
### Isotope mass data

Owner (D4 and D5, 2026-12-13): the default mass of an element is the mass
of the neutral atom of its most abundant isotope. The repository stores, per
element, only the mass number of that isotope and its atomic mass from
[Wang et al. (2021)](../references/bibliography.md#wang-2021) (AME2020,
Table I and Table A), redistributed under CC BY 3.0 with attribution.
[Meija et al. (2016)](../references/bibliography.md#meija-2016) (CC BY-NC-ND
4.0) supplies the representative abundances (Table 1, Column 9). M5 selects
the largest and stores no abundance value. A tie between the two most abundant isotopes
is an error at import time; there is no fallback to Column 6. The 2026-12-15
owner-approved import uses two independent tool transcriptions of the same
PDF text layer, not two human readers. The data are **not human-checked**;
the owner requires no human page check. See the [AI image checks](../verification/gradients.md#part-d-implementation-record).

- **Location.** `modules/system/data/isotopes/most-abundant-isotopes.json`
  with a provenance record `most-abundant-isotopes.provenance.json` beside
  it, installed and found at run time like the
  [basis-set data directory](basis.md#data-directory), under
  `<datadir>/mahoqc/isotopes/`.
- **Data file.** A MahoQC JSON document with `format`
  (`{"name":"mahoqc-isotope-masses","version":1}`), `mass_unit`
  (`"micro_unified_atomic_mass_unit"`, as published) and `elements`, an
  array ordered by atomic number of objects with exactly `atomic_number`,
  `symbol`, `mass_number` and `atomic_mass` (decimal text exactly as
  printed, without digit-group spaces), and `attribution`, a text naming
  AME2020, Wang et al. (2021) with its DOI, the CC BY 3.0 licence, and
  stating that the selection of nuclides and the format are MahoQC's (owner
  D5). The Table I key (p. 030003-5) specifies one standard deviation for
  mass excess, not separately for atomic mass. The format assumes no
  atomic-mass uncertainty convention and stores no uncertainty, abundance
  or other value. Elements without
  a Column 9 entry are absent.
- **Provenance record.** References with DOI, the AME table (I or A) and
  page of each mass, the Meija et al. Column 9 page used for each choice
  (page only, no abundance value), transcription date, the person or tool
  that transcribed and the independent run (human checker null), every
  correction with its source, the SHA-256 of the data file, the CC BY 3.0
  attribution of AME2020 and the licence statement of Meija et al. The rules of
  [published parameter sets](../../SOURCE_INDEPENDENCE.md#published-parameter-sets)
  are applied by analogy: values as published, units as published, no
  values from another program, independent second transcription.
- **Import procedure.** (1) For each element with a Column 9 entry, choose
  the isotope with the largest representative abundance. If the two largest
  are equal, or are given as intervals that overlap so that the larger is
  not determined, the import stops with an error naming the element and
  writes no file (owner D4); resolving such an element needs a new owner
  decision. (2) Read the atomic mass of that nuclide from Table I in micro-u, or from
  Table A when it lists the nuclide with more digits; reject values marked
  `#`. (3) An independent AI run repeats steps 1–2 without seeing the first file;
  the two files must be identical. (4) A checker script compares the file
  against its provenance digest and checks ordering, uniqueness, the key
  grammar and that every mass number is consistent with the symbol.
- **Loading.** The reader converts micro-u to u by exact decimal scaling and
  then to electron masses with the existing factor "unified atomic mass unit
  to electron mass" of [`units-and-constants.md`](units-and-constants.md#derived-conversion-factors),
  in the working type. The data file is recorded in `provenance.data_files`
  with `kind` `isotope_masses`.
- **Masses of neutral atoms (owner D4).** AME tabulates the mass of the
  neutral atom; it is used as is, consistent with nuclei that carry their
  electrons in the Born–Oppenheimer picture. Nuclear masses are not
  formed.

<a id="symmetry-interaction-proposed"></a>
## Symmetry interaction (proposed)

Owner Q9 asked for a proposal; the default is kept simple.

- **Gradient.** The SCF runs with the input's [M4 symmetry policy](symmetry.md#input-and-catalogue-discovery)
  (enabled by default, geometry projected). The gradient itself is computed
  from AO quantities in the full basis, without symmetry blocking or
  symmetrization. With symmetry enabled, the covariance
  [`GRD-EQ-007`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-007)
  is checked: the defect
  $\delta_{\mathrm{sym}}=\max_{g,A}\lVert\mathbf g_{\pi_g(A)}-Q_g\mathbf g_A\rVert_{\infty}$
  over the operations (generators for continuous groups) of the working
  group is reported. A defect above the gate $\tau_{\mathrm{sym}}$ of the
  [threshold table](#thresholds) is `numerical_failure`, because invariant
  densities at a projected geometry imply covariance up to rounding, and a
  defect of the size of the force threshold would be a real error. With symmetry disabled the defect with
  respect to the detected group is reported when detection succeeds, and no
  failure or warning follows: a broken-symmetry branch is legitimate.
- **Optimization.** With symmetry enabled the working group and its action
  at the projected starting geometry are kept for the whole run and passed
  to `optimization` as the [symmetry constraint](#symmetry-constraint). Each
  gradient is reported raw and projected with $\Pi_{\mathrm{sym}}$; steps lie
  in the symmetric subspace, and each new geometry is re-projected at fixed
  action ([`SYM-EQ-002`](../formulation/symmetry/point-groups.md#sym-eq-002)).
  The SCF at every geometry uses that fixed working group (and any descent
  of the first evaluation is carried forward). A symmetry-breaking step
  therefore cannot occur. If detection at a later geometry finds a strictly
  larger group, a warning names it; the run does not switch groups. The
  output warns that a symmetric result is a stationary point whose minimum
  character must be checked by frequencies. To search for a broken-symmetry
  structure the user disables symmetry or requests a subgroup.
- **Frequencies.** The reference evaluation uses the input policy. Displaced
  evaluations run with symmetry disabled, since a Cartesian displacement
  breaks the group; failure of any [consistency check](#branch-consistency) is
  `numerical_failure`. The Hessian defect
  $\max_g\lVert T_g\mathsf HT_g^{T}-\mathsf H\rVert_{\max}$ over the working
  group is reported. Species labels of the normal modes are **deferred**:
  they need the M4 species of the displacement representation and a rule
  for degenerate modes, which can be added without changing the numbers.
  Using symmetry to reduce the number of displacements is deferred as well.

<a id="executables"></a>
## The executables

All three read `mahoqc-input` version 2 and write `mahoqc-output` version 3
(proposed: no version change). The new top-level input sections
`optimization` and `frequencies` are additions that do not change how any
document valid before is read; by the rule of
[schema identification](input-output-schema.md#schema-identification) this
needs no new version. The common reader learns the two section names; only
the executable that owns a section accepts it. Each executable echoes the
validated, defaulted input and writes JSON only on standard output.

<a id="input-documents"></a>
### Input documents

`system`, `basis`, `method`, `symmetry`, `numerics` and `output` are as for
[`mahoqc-scf`](scf.md#input-document), including `method.guess` for the first
evaluation. `numerics.thresholds` accepts the SCF keys, `symmetry_distance`,
and the M5 keys of each executable:

| Executable | Additional threshold keys | Additional section |
| --- | --- | --- |
| `mahoqc-scf-gradient` | none | none |
| `mahoqc-optimize` | `max_force`, `rms_force`, `max_displacement`, `rms_displacement` | `optimization` (optional) |
| `mahoqc-frequencies` | `finite_difference_step` | `frequencies` (optional) |

`optimization` members, all optional: `max_iterations` (integer at least 1,
default 100), `initial_trust_radius` and `max_trust_radius` (length
quantities, defaults 0.3 and 1 bohr, with $\Delta_0\le\Delta_{\max}$),
`initial_hessian_scale` (quantity in `hartree_per_bohr_squared`, default
0.5). `frequencies` member, optional: `masses`, an array of
`{"atom": <zero-based index>, "mass": {"value": …, "unit": "unified_atomic_mass_unit"}}`
objects, unique atoms, positive finite masses; atoms not listed use the data
table.

```json
{
  "schema": {"name": "mahoqc-input", "version": 2},
  "system": {"geometry": {"file": "water.xyz"}, "charge": 0, "multiplicity": 1},
  "basis": {"name": "sto-3g"},
  "method": {"name": "rhf"},
  "optimization": {"max_iterations": 50},
  "numerics": {"scalar_type": "binary64", "thresholds": {"max_force": "1e-6"}}
}
```

Each user force threshold must be at least the orbital-gradient threshold in
effect, otherwise `invalid_input` at that key: a force test below the
gradient noise cannot be resolved ([scalar rules](scalar-types.md#thresholds-and-tolerances)).
`finite_difference_step` must be at most 0.1 bohr (proposed upper bound to
keep the displacement harmonic) and at least $16\sqrt e$ bohr.

<a id="output-documents"></a>
### Output documents

Common version-3 envelopes and provenance. The top-level `thresholds` record
holds every threshold in effect, including the derived gates
`gradient_symmetry` (hartree per bohr, null when not applicable) and, for
the optimizer and `mahoqc-frequencies` (branch checks), `energy_resolution`.

`mahoqc-scf-gradient` `results`: the members of the
[M3 output](scf.md#output-document-proposed-field-choices) in their order,
followed by

| Member | Value |
| --- | --- |
| `geometry` | Inline M1 geometry in bohr actually used (projected when symmetry is enabled) |
| `gradient` | Quantity `[3, atom_count]` in `hartree_per_bohr`, direction fastest |
| `gradient_terms` | Object with `nuclear_repulsion`, `one_electron`, `two_electron`, `overlap`, `truncation`, each like `gradient` |
| `gradient_diagnostics` | `net_force` `[3]`, `net_torque` `[3]` (hartree), `term_scale` scalar, `symmetry_defect` scalar or null, `dropped_overlap_modes` integer, `overlap_gap` scalar (`dimensionless`) or null at full rank, `overlap_gap_gate` scalar (`dimensionless`) |
| `energy_weighted_density` | AO side-car `[ao_count, ao_count]` in hartree, quantity name `density_energy_weighted` |

`mahoqc-optimize` `results`:

| Member | Value |
| --- | --- |
| `iterations` | Inline rows: `iteration`, `energy`, `energy_change` (null first), `max_force`, `rms_force`, `max_displacement`, `rms_displacement`, `trust_radius`, `ratio` (null when not computed), `accepted` (Boolean), `hessian_update` (`"bfgs"`, `"skipped"` or `"none"`), `scf_iterations`, `symmetry_defect` (null off), `branch_overlap` (smallest singular value, null first) |
| `final_geometry` | Inline M1 geometry in bohr of the last accepted point |
| `final_energy`, `final_gradient` | As in `mahoqc-scf-gradient` (`energy` object and `gradient`) |
| `symmetry` | M4 record of the first evaluation plus `kept_group` and `larger_group_detected` (null or name) |
| `final_scf` | The M3 `results` members at the final geometry, with side-cars named as in M3 |
| `trajectory` | Side-car `[3, atom_count, accepted_count]` in bohr, quantity name `trajectory` |

`mahoqc-frequencies` `results`:

| Member | Value |
| --- | --- |
| `reference` | `geometry`, `energy`, `gradient`, `symmetry` of the reference evaluation |
| `masses` | Per atom: `atom`, `mass` (electron masses), `mass_input` (as given or as tabulated, in u), `source` (`"input"` or `"table"`), `mass_number` (null for input) |
| `hessian` | Side-car `[3*atom_count, 3*atom_count]` in `hartree_per_bohr_squared`, quantity name `hessian` (symmetric part) |
| `hessian_asymmetry` | Scalar $a_{\mathsf H}$ in `hartree_per_bohr_squared` |
| `external_modes` | `count`, `residual_coupling`, `residual_curvature` |
| `harmonic_energies` | Quantity `[n_vib]` in hartree, signed |
| `wavenumbers` | Quantity `[n_vib]` in `reciprocal_centimeter`, signed (additional unit, never a replacement) |
| `imaginary_count` | Integer |
| `normal_modes` | Side-car `[3*atom_count, n_vib]`, `dimensionless`, mass-weighted orthonormal columns |
| `displacements` | `count`, `total_scf_iterations`, `min_branch_overlap`, `max_slope_ratio`, `max_curvature_ratio` |
| `symmetry_defect` | Hessian defect or null |

New unit names (proposed, added to the [unit table](units-and-constants.md#unit-names)
when first written): `hartree_per_bohr`, `hartree_per_bohr_squared`,
`electron_mass`, `unified_atomic_mass_unit`, `reciprocal_centimeter`.
Mixed quantities in `net_torque` use `hartree`.

<a id="restart"></a>
### Restart (proposed)

M3 restart is accepted for the first evaluation only. Restarting an
optimization from its BFGS state, or reading a stored Hessian as the
initial matrix, is deferred; the final geometry of an optimization can be
used as the geometry of a new run. A frequencies run has no restart.

<a id="validation-and-errors"></a>
### Validation order and errors

After the M3/M4 stages system, method, symmetry controls, basis and
integrals, and before the first SCF solve, which performs the overlap
reduction and the restart checks; for `mahoqc-optimize` this order is fixed
by [C10](#part-c-clarifications) (an input with an invalid M5 option and an
invalid restart reports the M5 option):

| Condition | Error kind and location |
| --- | --- |
| Unknown or malformed M5 option, threshold below its floor, $\Delta_0>\Delta_{\max}$ | `invalid_input` at the offending key |
| Repeated or out-of-range atom in `frequencies.masses`; nonpositive mass | `invalid_input` at `frequencies.masses[i].atom` or `.mass` |
| Element without a tabulated mass and no input mass | `invalid_input` at `frequencies.masses`, naming the atom and element; raised during validation, before any SCF |
| Installed isotope data file unreadable or failing its digest (read only if some atom has no input mass) | `io_failure` or `invalid_input` at `frequencies.masses`, as for basis data |
| SCF nonconvergence at any geometry | `not_converged`, null location, message with evaluation index and displacement or iteration |
| Retained or dropped overlap count changes between geometries; retained/dropped gap unresolved | `numerical_failure`, null location |
| Gradient symmetry defect above the gate (symmetry enabled) | `numerical_failure`, null location |
| Branch check of a displaced evaluation failed in `mahoqc-frequencies` (overlap, slope or curvature) | `numerical_failure`, null location, message with the coordinate, the sign of the displacement and the failed check |
| Nonfinite energy, gradient, Hessian or model quantity; nonpositive reduced $\mathsf B$; trust radius collapse | `numerical_failure`, null location |
| Optimization cap exhausted | `not_converged`, null location, last four measures in the message |
| Two nuclei coincide after a step | `numerical_failure` (the step, not the input, produced it) |

Both clients reject insufficient initial rank as `invalid_input` at `basis`.
At displaced evaluations the overlap reduction compares rank to the initial
rank before carrying orbitals or solving. Any change, including zero or a
nonzero rank below occupancy, is `numerical_failure` with evaluation context
and null location. Invalid dimensions or cutoff remain input errors.

No partial results accompany an error. Validation and calculation failures
publish no success files, including restart archives. Late I/O failure can
leave a subset of complete files, replacing previous files: publication is
[per file](side-car-format.md), not transactional. Owner (D6, 2026-12-13): this holds for `not_converged` from
`mahoqc-optimize` as well; the error document carries no last geometry or
trajectory (the message states the last four measures, as above).

<a id="thresholds"></a>
## Thresholds and finite-difference step

Let $p$ be the precision in bits and $e=2^{1-p}$ the spacing at one, as in
[M3](scf.md#thresholds); powers are evaluated as in M3. All values are
defaults that the input may override within the stated floors.

| Key | Meaning | Default |
| --- | --- | --- |
| `max_force` | $\tau_{F,\max}$, hartree per bohr | $16e^{1/2}$ |
| `rms_force` | $\tau_{F,\mathrm{rms}}$, hartree per bohr | $8e^{1/2}$ |
| `max_displacement` | $\tau_{D,\max}$, bohr | $64e^{1/2}$ |
| `rms_displacement` | $\tau_{D,\mathrm{rms}}$, bohr | $32e^{1/2}$ |
| `finite_difference_step` | $h$, bohr | $2e^{1/4}$ |
| `gradient_symmetry` (derived, reported) | $\tau_{\mathrm{sym}}$, symmetry and sum-rule gate, hartree per bohr | $\min\big(256e\max(1,g_{\mathrm{scale}}),\ \tau_{F,\max}/4\big)$ |
| `energy_resolution` (derived, reported) | $\varepsilon_E$, hartree | $16e\max(1,S)$, $S=\lvert E_1\rvert+\lvert E_2\rvert+E_{\mathrm{nuc}}$ of the final accepted point for optimization (owner decision 2026-12-14, [C18](#part-c-clarifications)) |

| Type ($p$) | max force | RMS force | max displacement | RMS displacement | FD step $h$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| binary32 (24) | 5.52e-3 | 2.76e-3 | 2.21e-2 | 1.10e-2 | 3.72e-2 |
| binary64 (53) | 2.38e-7 | 1.19e-7 | 9.54e-7 | 4.77e-7 | 2.44e-4 |
| binary128 (113) | 2.22e-16 | 1.11e-16 | 8.88e-16 | 4.44e-16 | 7.45e-9 |
| MPFR (256) | 6.65e-38 | 3.32e-38 | 2.66e-37 | 1.33e-37 | 1.29e-19 |
| MPFR (512) | 1.95e-76 | 9.77e-77 | 7.82e-76 | 3.91e-76 | 6.99e-39 |

**Reasoning (heuristic, to be calibrated).** The M3 orbital-gradient
threshold $8e^{3/4}$ sets the gradient noise. The force thresholds are a
factor $2e^{-1/4}$ above it (more than 100 for binary32), so the force test
is resolvable; at $\tau_{F,\max}$ and curvatures of order one the remaining
displacement is of order $e^{1/2}$ bohr and the energy excess of order $e$
times a modest factor, matching the precision of the M3 energy. The
displacement thresholds are four times the force thresholds in bohr. Because
the predicted step uses $\mathsf B$, not the true Hessian, this makes the
displacement test binding for curvatures of $\mathsf B$ below about a quarter
of a hartree per bohr squared. With poor model curvature, small forces and a
small predicted next step need not imply small remaining displacement.
See [C19](#c19) for the decision and measured limitation.

The symmetry and sum-rule gate $\tau_{\mathrm{sym}}$ is a rounding-level
multiple of $e$ times the term scale, because the defect of a symmetric
determinant and the translational sums are rounding errors of the
contraction; it is capped at a quarter of the type's default $\tau_{F,\max}$
so that a defect of the size of the convergence threshold can never pass.
The factor 256 is calibrated in part B. The finite-difference
step balances truncation $h^{2}$ against noise $8e^{3/4}/h$
([`FRQ-EQ-106`](../derivations/gradients/harmonic-frequencies.md#frq-eq-106));
$h=2e^{1/4}$ is that balance for third derivatives of order one, giving a
Hessian error of order $e^{1/2}$. None of these are bounds; part C and part
D calibrate them on the regression set, and the binary32 behaviour is
measured, not assumed (owner). For binary32 a review measurement (binary32
SCF densities, derivative integrals in binary64, so indicative only) found
the default $h=3.72\times10^{-2}$ truncation dominated (Hessian error
$5.8\times10^{-4}$ against $8.6\times10^{-5}$ at $h=10^{-2}$); the rule is
not changed now, and part D measures $h\in\{10^{-2},2\times10^{-2},3.72\times10^{-2}\}$
bohr in binary32 so that the owner sees the trade-off
([verification plan](../verification/gradients.md#precision-per-type)).

<a id="determinism"></a>
## Determinism and reproducibility

Serial MahoQC loops in fixed orders: shell quartets in M2 canonical order,
coordinates atom-major with direction fastest, displacements as in part D,
terms summed in the fixed order of [part B](#gradient). The
[runtime reproducibility limits](runtime-model.md#reproducibility) and
[SCF branch limits](scf.md#reproducibility-and-deferred-work) apply:
eigenvector signs and degenerate rotations from the back end are reported as
returned. Normal-mode vectors of degenerate frequencies, and the
optimization trajectory, are not compared bitwise across back ends; final
geometries, energies, gradients and frequencies are compared with tolerances.

<a id="cost"></a>
## Cost

One gradient costs about one SCF plus a pass over the derivative ERIs
(twelve derivative components per quartet). An optimization costs one
gradient per evaluated point. A frequency run costs $6N_{\mathrm{nuc}}+1$
gradients; for MPFR this limits the regression set to small molecules.

<a id="deferred"></a>
## Deferred

Owner: transition states, constraints, IR intensities, thermochemistry,
analytic Hessian, internal coordinates. Proposed additionally deferred:
use of translational invariance or point-group symmetry to save derivative
integrals or displacements; optimizer restart and an initial Hessian from a
frequencies run; normal-mode species labels; isotopologue input beyond
per-atom masses; parallel evaluation of displacements; screening.

<a id="owner-decisions-and-proposals"></a>
## Owner decisions and proposals

Owner decisions of 2026-12-11 (Q1–Q9) are listed in the
[notes](../notes/gradients/m5-gradients-notes.md#scope).

<a id="owner-decisions-of-2026-12-13"></a>
### Owner decisions of 2026-12-13

Binding; they replace the corresponding proposals of the earlier draft.

- **D1 (derivative kernels).** The derivative-integral kernels are in the
  public interface of `integrals` ([part A](#derivative-integrals)).
- **D2 (`optimization` and `frequencies`).** Geometry optimization and
  harmonic analysis live in two method-independent modules of layer 2:
  `optimization` (Cartesian trust-region BFGS, used by `mahoqc-optimize`)
  and `frequencies` (finite-difference Hessian of gradients, mass
  weighting, projection and harmonic analysis, used by
  `mahoqc-frequencies`). They do not depend on each other; each depends
  only on `core`, `linalg` and `system`. The rigid-motion (translation and
  rotation) vectors used by both live in `system`. Each module defines its
  own provider interface for what it needs (energy and gradient for
  `optimization`, gradient for `frequencies`); `scf_gradient` supplies the
  adapters. Both are reusable by later gradient milestones
  ([modules](#modules), [provider](#provider),
  [rigid-motion vectors](#rigid-motion-vectors),
  [architecture](architecture.md#modules)). This form of D2, also of
  2026-12-13, replaces the single combined module recorded earlier that
  day.
  Judge decisions J1 and J2 of 2026-12-13 ([below](#judge-decisions-of-2026-12-13))
  refine the provider of `frequencies` and the content of `system`.
- **D3 (truncated retained spaces).** Gradients are supported for truncated
  retained spaces through
  [`GRD-EQ-004`](../formulation/gradients/hartree-fock-gradients.md#grd-eq-004);
  the failures for a change of the retained rank and for an unresolved
  retained/dropped gap are kept.
- **D4 (masses).** Masses of the neutral atom of the most abundant isotope;
  a tie between the two most abundant isotopes is an error at import time,
  with no fallback to Column 6 ([isotope data](#isotope-mass-data)).
- **D5 (isotope data).** Only the mass number of the most abundant isotope
  of each element and its AME2020 mass are stored (CC BY 3.0, with
  attribution); Meija et al. (2016) (CC BY-NC-ND 4.0) is cited as the basis
  of the choice and no abundance value is stored. No value is added to the
  repository by these documents.
- **D6 (`not_converged`).** An optimization that exhausts its cap follows
  the common error rule: no partial results
  ([errors](#validation-and-errors)).
- **D7 (constructed masses).** Constructed integer masses given as input
  overrides are allowed in regression cases; cases with physical masses are
  added after the import ([verification](../verification/gradients.md#regression-plan)).
- **D8 (PySCF limits).** Gradient components $10^{-8}$ hartree per bohr,
  Hessian entries $10^{-7}$ hartree per bohr squared, wavenumbers
  $10^{-2}$ cm⁻¹ above 100 cm⁻¹
  ([black-box plan](../verification/gradients.md#black-box-comparison-plan)).

<a id="judge-decisions-of-2026-12-13"></a>
### Judge decisions of 2026-12-13

Engineering choices within the owner decisions, binding.

- **J1 (`frequencies` provider).** The `frequencies` provider returns the
  gradient and the energy of the same evaluation, both required. The
  slope and curvature branch checks always run; there is no path that
  skips them or reports them as not applicable. The overlap check runs
  whenever the provider supplies `continuity`, which the Hartree–Fock
  provider always does ([provider](#provider),
  [branch checks](#branch-consistency)).
- **J2 (orthonormal rigid-motion vectors).** The orthonormalization of
  the rigid-motion vectors is in `system`, one implementation with one
  documented cutoff; `optimization` and `frequencies` call it with their
  weights and origin. `system` keeps its dependencies (`core`, `io`) and
  does not depend on `linalg`: the rigid-motion vectors and the nuclear
  repulsion gradient use plain arrays, and the orthonormalization is
  modified Gram–Schmidt applied twice, the cutoff deciding the rank 6, 5
  or 3, with no eigendecomposition. Span and rank agree with the earlier
  eigendecomposition description
  ([rigid-motion vectors](#rigid-motion-vectors)).

<a id="proposals-for-review"></a>
### Proposals for review

1. A public spin-Fock builder in `scf`; nuclear repulsion gradient and
   isotope reader in `system`; kernel names and block layout in
   `integrals`.
2. Provider interface members of `optimization` and `frequencies`, the
   symmetry data passed to each as linear algebra, the signatures of the
   rigid-motion vectors and their orthonormalization in `system`,
   the typed APIs of both modules, and the Hartree–Fock adapters in
   `scf_gradient`.
3. The retained/dropped gap gate $64e\max(1,s_{\max})$.
4. Energy-weighted density for ROHF from the two physical spin Focks,
   $\Omega=\sum_{\sigma}P^{\sigma}F^{\sigma}P^{\sigma}$ (a consequence of the
   derivation, recorded here because it differs from using $F_{\mathrm R}$).
5. Default thresholds, finite-difference step and floors in the
   [table](#thresholds); no tighter SCF default for gradients.
6. Initial matrix $k_0=1/2$; trust-region constants $\Delta_0=0.3$,
   $\Delta_{\max}=1$ bohr, quarter-step shrink, doubling at $\rho>3/4$ on
   the boundary, rejection when the energy does not decrease, energy
   resolution $16e\max(1,\lvert E_1\rvert+\lvert E_2\rvert+E_{\mathrm{nuc}})$ (owner decision 2026-12-14, C18) and gradient-based
   acceptance when the energy change is unresolved, collapse failure; BFGS skip margin $\sqrt e$; update on
   rejected points; convergence on the predicted next step; cap 100.
7. Carried-orbital guess with Löwdin re-orthonormalization from the
   evaluation named by `start`, and the branch diagnostic: a warning in the
   optimizer, `numerical_failure` with the slope and curvature checks in the
   Hessian driver.
8. Displaced evaluations without symmetry, in fixed order, from the
   reference orbitals; no use of redundancy.
9. Symmetry policy of [the section above](#symmetry-interaction-proposed),
   including the failure gate $\tau_{\mathrm{sym}}$ and the deferral of mode
   labels.
10. Input sections, threshold keys, output members, unit names and schema
    versions unchanged at input 2 and output 3.
11. Isotope data file layout and key names, location, import and checking
    procedure, attribution text; per-atom mass override in the input.
12. Error mapping of [the table above](#validation-and-errors).
13. The torque warning gate of part B,
    $\tau_{\mathrm{sym}}\max(1,\text{extent})+16r$ with $r$ the accepted SCF
    residual ([clarification B6](#part-b-clarifications)), with the factor 16
    measured, not derived.
