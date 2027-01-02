# The `integrals` module and `mahoqc-integrals`

Status: Accepted by the owner on 2026-12-11 with milestone M2. The
`integrals` module and `mahoqc-integrals` implement it, and it is normative.

This document maps the formulations
[`molecular-integrals.md`](../formulation/integrals/molecular-integrals.md) and
[`boys-function.md`](../formulation/integrals/boys-function.md) to the
`integrals` module and its executable `mahoqc-integrals`. It does not redefine
the mathematics. It follows [`architecture.md`](architecture.md),
[`scalar-types.md`](scalar-types.md), [`linear-algebra.md`](linear-algebra.md),
[`runtime-model.md`](runtime-model.md),
[`input-output-schema.md`](input-output-schema.md), and
[`side-car-format.md`](side-car-format.md). The basis functions come from
[`basis.md`](basis.md). Verification is planned in
[`integrals.md`](../verification/integrals.md). Working notes and open
questions are in [`m2-integrals-notes.md`](../notes/integrals/m2-integrals-notes.md).

Symbols follow [`notation.md`](../formulation/notation.md#gaussian-basis-functions-and-integrals).
This document writes $p$ for the precision of `Real` in bits and
$\varepsilon_p = 2^{-p}$ for its unit roundoff (the M1 documents write $u$,
which is a Hermite index here). Symbols local to this document are declared
where they are introduced.

## Responsibility and dependencies

`integrals` is a layer-2 module. For milestone M2 it evaluates

- the Boys function $F_n(w)$ for $0 \le n \le n_{\max}$
  ([`boys-function.md`](../formulation/integrals/boys-function.md));
- the overlap matrix $S_{\mu\nu}$ ([`OVL-EQ-001`](../formulation/integrals/molecular-integrals.md#ovl-eq-001)),
  the kinetic-energy matrix $T_{\mu\nu}$ ([`KIN-EQ-001`](../formulation/integrals/molecular-integrals.md#kin-eq-001)),
  the nuclear-attraction matrix $V_{\mu\nu}$ ([`NAI-EQ-001`](../formulation/integrals/molecular-integrals.md#nai-eq-001)),
  and the electron-repulsion tensor $(\mu\nu|\lambda\kappa)$
  ([`ERI-EQ-001`](../formulation/integrals/molecular-integrals.md#eri-eq-001)),
  over Cartesian functions by the McMurchie–Davidson expressions (owner
  decision 5), and over real solid-harmonic functions by
  [`GBS-EQ-016`](../formulation/basis/gaussian-basis.md#gbs-eq-016) and
  [`GBS-EQ-017`](../formulation/basis/gaussian-basis.md#gbs-eq-017) (owner
  decision 2).

No integral is screened in the stored calculation (owner decision 8,
[`INT-AS-003`](../formulation/integrals/molecular-integrals.md#int-as-003)).
**Proposed for M23:** part 2 adds a complete direct build, also unscreened;
optional screening belongs only to [part 3](larger-bases.md#later-parts-and-manual-hand-over),
not to `compute_integrals`. The core Hamiltonian is not formed. The library depends on `core`, `linalg`
(the containers `Matrix` and `Tensor4`; no BLAS or LAPACK operation is called),
`system`, and `basis`. It does not depend on `io`; the executable writes the
output.

## Scalar type

All quantities are real; templates are over `Real`, constrained by
`mahoqc::RealScalar`, with explicit instantiations for every enabled real type
([`system.md`](system.md), "Scalar type"). Every constant is formed at the working
precision: $\pi$ by `math::pi<Real>()`, $\sqrt{\pi}$ and $2\pi^{5/2}$ once per
run, the latter as `2 * (π * π) * sqrt(π)`, small integers by `Real(n)` or
`math::from_integer<Real>`. No floating-point literal appears
([`scalar-types.md`](scalar-types.md), "Rules for templated code", rule 2).

<a id="public-interface"></a>
## Public interface

The sketch fixes names, types, and contracts. Exact signatures may differ in
detail, but the contracts may not.

```cpp
namespace mahoqc::integrals {

// The algorithmic thresholds of the Boys function for the precision of Real
// (see "Boys function"); written to the output.
template <RealScalar Real> struct BoysThresholds {
    std::int64_t asymptotic_minimum_argument; // w_p
    Real series_relative_tolerance;           // 2^-(p+1)
};
template <RealScalar Real> BoysThresholds<Real> boys_thresholds();

// The thresholds of the range checks for Real (see "Range of the scalar
// type"); written to the output.
template <RealScalar Real> struct RangeThresholds {
    Real minimum_magnitude; // t_min
    Real cofactor_limit;    // 2^p
};
template <RealScalar Real> RangeThresholds<Real> range_thresholds();

// F_0(w), ..., F_nmax(w) for finite w >= 0 (BOY-EQ-001), by the algorithm
// below; values.size() becomes max_order + 1. Returns false, with the values
// unspecified, when a computed value is below t_min (see "Range of the scalar
// type"); the caller then reports numerical_failure. The caller checks w
// before the call, so a negative or non-finite w here is a defect of MahoQC
// and throws internal_error.
template <RealScalar Real>
[[nodiscard]] bool boys_function(int max_order, const Real& w, std::vector<Real>& values);

// Primitive integrals over unnormalized Cartesian Gaussians (GBS-EQ-001), for
// tests and for the oracle comparison. Powers are triples; centers in bohr.
// A range failure throws numerical_failure without a location.
template <RealScalar Real> struct Primitive { std::array<int, 3> powers; Real exponent; std::array<Real, 3> center; };
template <RealScalar Real> Real primitive_overlap(const Primitive<Real>& a, const Primitive<Real>& b);          // OVL-EQ-003
template <RealScalar Real> Real primitive_kinetic(const Primitive<Real>& a, const Primitive<Real>& b);          // KIN-EQ-003
template <RealScalar Real> Real primitive_nuclear_attraction(const Primitive<Real>& a, const Primitive<Real>& b,
                                                             const system::Molecule<Real>& nuclei);           // NAI-EQ-002
template <RealScalar Real> Real primitive_repulsion(const Primitive<Real>& a, const Primitive<Real>& b,
                                                   const Primitive<Real>& c, const Primitive<Real>& d);       // ERI-EQ-004

// Integrals over the basis functions of one kind (cartesian or spherical).
template <RealScalar Real> struct OneElectronIntegrals {
    linalg::Matrix<Real> overlap;             // S, K x K
    linalg::Matrix<Real> kinetic_energy;      // T
    linalg::Matrix<Real> nuclear_attraction;  // V
};
template <RealScalar Real> struct IntegralSet {
    OneElectronIntegrals<Real> one_electron;
    linalg::Tensor4<Real> electron_repulsion; // (mu nu|lambda kappa), K x K x K x K
};

// Computes the requested kinds (basis.requested()) in one pass over shell
// quartets. The result holds an empty IntegralSet for a kind not requested.
template <RealScalar Real> struct IntegralResult { IntegralSet<Real> cartesian, spherical; };
template <RealScalar Real>
IntegralResult<Real> compute_integrals(const system::Molecule<Real>& molecule, const basis::BasisSet<Real>& basis);

} // namespace mahoqc::integrals
```

**Implementation** (clarified in implementation, M2 part B). The interface is
[`integrals.hpp`](../../modules/integrals/include/mahoqc/integrals/integrals.hpp)
(with [`range.hpp`](../../modules/integrals/include/mahoqc/integrals/range.hpp)
for the checks and [`boys.hpp`](../../modules/integrals/include/mahoqc/integrals/boys.hpp));
the templates are defined in `src/mcmurchie_davidson.hpp` and instantiated in
the library for every enabled real type. Details the sketch leaves open:

- A range failure in a primitive function throws `numerical_failure` with the
  message `The primitive integral leaves the range of <type> at <quantity>; use
  a wider type`; a negative power or an exponent that is not
  positive and finite is a defect of the caller (`internal_error`).
- For the tests, `detail::one_electron_block` and `detail::repulsion_block`
  return the contracted Cartesian block of two or four shells after the
  component normalizations, `detail::spherical_block` its transformation, and
  `detail::canonical_quartets` and `detail::for_each_quartet_position` the
  quartets and the tensor positions that `compute_integrals` uses; the block
  functions throw `detail::RangeFailure`, which `compute_integrals` turns into
  the error of [Validation and errors](#validation-and-errors). After the
  review of M2 part B, the two final checks of `compute_integrals` are
  functions of their own, so that the tests reach them directly:
  `detail::finite_spherical_block` (the transformation with the finiteness
  check, `contracted integral`) and `detail::check_repulsion_written` (the
  NaN check of the fill, `internal_error`).
- The quantities that depend on the precision only are formed once per scalar
  type and run (part A review, item F9): the Boys thresholds, $2^{-(p+2)}$,
  and $\sqrt{\pi}$ (`detail::boys_constants`), the range thresholds
  (`detail::range_context`), and $\pi$, $2\pi$, $2\pi^{5/2}$, the component
  normalizations $\mathcal C_{\mathbf a}$, and the matrices
  $\mathsf U^{(\ell)}$ for $\ell \le 6$ (`detail::run_constants`). A process
  has one precision ([`runtime-model.md`](runtime-model.md#numerical-context)),
  so each is a function-local static formed on its first use, which follows
  the establishment of the numerical context.

<a id="ordering"></a>
## Ordering of functions and tensor indices

Basis functions are numbered from 0 in the order of
[`GBS-DEF-002`](../formulation/basis/gaussian-basis.md#gbs-def-002): by nucleus,
by shell, and within a shell by [`GBS-EQ-003`](../formulation/basis/gaussian-basis.md#gbs-eq-003)
(Cartesian) or [`GBS-EQ-012`](../formulation/basis/gaussian-basis.md#gbs-eq-012)
(solid-harmonic). Storage is column-major, first index fastest
([`linear-algebra.md`](linear-algebra.md), "Storage"):

- element $(\mu, \nu)$ of a $K \times K$ matrix is at offset $\mu + K\nu$;
- element $(\mu, \nu, \lambda, \kappa)$ of the repulsion tensor holds the
  chemists' integral $(\mu\nu|\lambda\kappa)$ of
  [`NOT-EQ-007`](../formulation/notation.md#not-eq-007), at offset
  $\mu + K(\nu + K(\lambda + K\kappa))$.

The side-car files and inline arrays of the output use the same order
([`side-car-format.md`](side-car-format.md), "Element order"). The number of
elements $K^4$ is formed in `Index` with an overflow check.

<a id="evaluation-order"></a>
## Evaluation order

All arithmetic is in `Real`, rounding to nearest, without contraction into
fused multiply-add. Every order below is fixed under the conditions of
[`runtime-model.md`](runtime-model.md#reproducibility). Every quantity named
below is checked in the reference evaluation as stated under
[Range of the scalar type](#range-of-the-scalar-type). The present evaluation
is serial. **Proposed for M23, part 2:** keep this order for each value in the
[common quartet evaluator](larger-bases.md#one-quartet-evaluator), with kept
pair data and a sufficient range test; distribute groups of repulsion quartets
without changing the bits of any integral.

**Pair quantities** of primitives $a$, $b$ (by
[`GPT-EQ-001`](../formulation/integrals/molecular-integrals.md#gpt-eq-001) to
[`GPT-EQ-005`](../formulation/integrals/molecular-integrals.md#gpt-eq-005) and
[`GPT-EQ-103`](../derivations/integrals/hermite-gaussians.md#gpt-eq-103)):
$\zeta = \xi_a + \xi_b$; $\xi_{ab} = (\xi_a \xi_b)/\zeta$; per direction
$X_{ab} = R_{a,x} - R_{b,x}$, $X_{Pa} = -((\xi_b/\zeta) \cdot X_{ab})$,
$X_{Pb} = (\xi_a/\zeta) \cdot X_{ab}$, and $P_x = R_{a,x} + X_{Pa}$; the same for
$y$ and $z$; $1/(2\zeta)$ once; and the prefactor
$\Xi_{ab} = \exp(-\xi_{ab} \cdot ((X_{ab} X_{ab} + Y_{ab} Y_{ab}) + Z_{ab} Z_{ab}))$.
For two primitives on the same center $X_{ab} = 0$, so $X_{Pa}$ and $X_{Pb}$
are exactly zero and $\mathbf P$ is exactly that center, and the coefficients
that vanish for this reason are exact zeros.

**Expansion coefficients** ([`HER-EQ-004`](../formulation/integrals/molecular-integrals.md#her-eq-004)
to [`HER-EQ-007`](../formulation/integrals/molecular-integrals.md#her-eq-007)).
The recurrences [`HER-EQ-005`](../formulation/integrals/molecular-integrals.md#her-eq-005)
and [`HER-EQ-006`](../formulation/integrals/molecular-integrals.md#her-eq-006)
are linear and homogeneous in the coefficients, so every coefficient is
$E^{a_x b_x}_t = \Xi^{x}_{ab} \tilde E^{a_x b_x}_t$, where $\tilde E$ (local to
this document) satisfies the same recurrences started from
$\tilde E^{00}_0 = 1$; by [`GPT-EQ-005`](../formulation/integrals/molecular-integrals.md#gpt-eq-005)
the three-dimensional coefficient is $E^{\mathbf a \mathbf b}_{tuv} = \Xi_{ab} \tilde E^{\mathbf a \mathbf b}_{tuv}$.
MahoQC evaluates $\tilde E$ and applies $\Xi_{ab}$ as the last factor of each
primitive contribution (see Contraction below), so that a prefactor below the
range of the type affects only one product. Per direction:
$\tilde E^{00}_0 = 1$; then $\tilde E^{i0}_t$ for $i = 1, \ldots, a_{\max}$ by
[`HER-EQ-005`](../formulation/integrals/molecular-integrals.md#her-eq-005);
then $\tilde E^{ij}_t$ for $j = 1, \ldots, b_{\max}$ from $\tilde E^{i,j-1}$ by
[`HER-EQ-006`](../formulation/integrals/molecular-integrals.md#her-eq-006), for
every $i$. Each value is evaluated as
`(E[t-1] * inv_two_zeta + X * E[t]) + Real(t + 1) * E[t+1]`, with absent terms
omitted. The coefficients are formed once per primitive pair, for all powers
of the shell pair at once (and for $b_x + 2$ for the kinetic energy).

**Hermite Coulomb integrals** ([`HER-EQ-010`](../formulation/integrals/molecular-integrals.md#her-eq-010)
to [`HER-EQ-013`](../formulation/integrals/molecular-integrals.md#her-eq-013)):
$w = \varpi \cdot ((X X + Y Y) + Z Z)$; $F_0, \ldots, F_L$ by the
[Boys function](#boys-function); $\mathcal R^{(n)}_{000} = (-2\varpi)^{n} \cdot F_n$,
with the powers formed by repeated multiplication by $-2\varpi$ from
$(-2\varpi)^{0} = 1$. Then, for total index $s = 1, \ldots, L$, for
$n = 0, \ldots, L - s$, for $(t, u, v)$ with $t + u + v = s$ in the order of
decreasing $t$, then decreasing $u$: if $t > 0$,
[`HER-EQ-011`](../formulation/integrals/molecular-integrals.md#her-eq-011);
otherwise if $u > 0$, [`HER-EQ-012`](../formulation/integrals/molecular-integrals.md#her-eq-012);
otherwise [`HER-EQ-013`](../formulation/integrals/molecular-integrals.md#her-eq-013).
By [`HER-EQ-154`](../derivations/integrals/one-electron-integrals.md#her-eq-154)
the order is a numerical, not a mathematical, choice.

**Primitive integrals without the prefactor.** Each primitive integral is
$\Xi_{ab} W$ (one-electron) or $\Xi_{ab} \Xi_{cd} W$ (repulsion), where $W$
(local to this document) is the following evaluation with $\tilde E$ in place
of $E$:

- overlap and kinetic energy: [`OVL-EQ-003`](../formulation/integrals/molecular-integrals.md#ovl-eq-003)
  and [`KIN-EQ-003`](../formulation/integrals/molecular-integrals.md#kin-eq-003),
  with $\sqrt{\pi/\zeta}$ formed once per pair and the three products and two
  additions in the order written in the formulation;
- nuclear attraction: for each nucleus $C$ in input order, with
  $\mathbf X_{PC} = \mathbf P - \mathbf R_C$, the sum
  $\sum_{t} \sum_{u} \sum_{v} \tilde E^{\mathbf a \mathbf b}_{tuv} \mathcal R^{(0)}_{tuv}$
  ($t$ outermost, $v$ innermost, recursive summation), multiplied by
  `from_integer(Z_C)` and added to an accumulator; the accumulator times
  $-2\pi/\zeta$ is $W$ ([`NAI-EQ-002`](../formulation/integrals/molecular-integrals.md#nai-eq-002));
- electron repulsion: for each $(t, u, v)$ of the bra (same order), the inner
  sum over $(t', u', v')$ of the ket of
  $(-1)^{t'+u'+v'} \tilde E^{\mathbf c \mathbf d}_{t'u'v'} \mathcal R^{(0)}_{t+t', u+u', v+v'}$,
  the sign applied by negation, then multiplied by $\tilde E^{\mathbf a \mathbf b}_{tuv}$
  and added to the outer sum; finally times $2\pi^{5/2}/(\zeta\eta\sqrt{\zeta + \eta})$
  ([`ERI-EQ-004`](../formulation/integrals/molecular-integrals.md#eri-eq-004)).

**Contraction** ([`GBS-EQ-020`](../formulation/basis/gaussian-basis.md#gbs-eq-020),
[`GBS-EQ-021`](../formulation/basis/gaussian-basis.md#gbs-eq-021)): for a block
of shells, the primitives are looped over with the first shell outermost. For
each primitive combination and component combination, the cofactor
$Y = (\bar D_{g_1} \bar D_{g_2}) \cdot W$, or
$Y = ((\bar D_{g_1} \bar D_{g_2}) (\bar D_{g_3} \bar D_{g_4})) \cdot W$ for
the repulsion, is formed with the primitive factors of
[`basis.md`](basis.md#public-interface); then the contribution
$Y \cdot \Xi_{ab}$, or $Y \cdot (\Xi_{ab} \Xi_{cd})$, is added to that
component's accumulator. After all primitives, each Cartesian element is
multiplied by its component normalizations
$\mathcal C_{\mathbf a} \mathcal C_{\mathbf b}$ (and
$\mathcal C_{\mathbf c} \mathcal C_{\mathbf d}$), left to right.

**Solid harmonics** ([`GBS-EQ-016`](../formulation/basis/gaussian-basis.md#gbs-eq-016),
[`GBS-EQ-017`](../formulation/basis/gaussian-basis.md#gbs-eq-017)): the
contracted Cartesian block is transformed one index at a time, first index
first; each one-index transformation sums over the Cartesian components in
increasing $\operatorname{pos}(\mathbf a)$ by recursive summation, skipping
exact zeros of $\mathsf U^{(\ell)}$.

**Shell blocks and symmetry.** One-electron blocks are computed for shell
pairs $(i, j)$ with $i \ge j$, $i$ outer, and the block $(j, i)$ is the
transpose of the block $(i, j)$. Repulsion blocks are computed for the
canonical quartets: shell pairs $ij$ with $i \ge j$, numbered
$ij = i(i+1)/2 + j$, and quartets $(ij, kl)$ with $ij \ge kl$, $ij$ outer. Each
computed block is written to all positions related by
[`ERI-EQ-005`](../formulation/integrals/molecular-integrals.md#eri-eq-005), so
the stored tensor is exactly symmetric under the eight permutations and every
element is computed once. This uses symmetry to avoid repeated work; it
neglects nothing, and the full tensor is stored (owner decision 7). The value of
a non-canonical quartet is that of the canonical one; an independent
evaluation of the permuted quartet differs by rounding only, which the
verification measures ([`integrals.md`](../verification/integrals.md#invariants)).
Before the evaluation every element of the tensor is set to a quiet NaN; after
it, an element that is still NaN is a position the copying missed and is
reported as `internal_error`, so that a missed position cannot pass unnoticed
because its true value happens to be zero.

**Details of the evaluation order** (clarified in implementation, M2 part B),
where the text above leaves a choice:

- *Hermite Coulomb integrals.* Each recurrence is evaluated as
  `(Real(k) * R[k-1]) + (X * R[k])`, with $k$ the index before the increment
  and the first term absent for $k = 0$; $\mathcal R^{(n)}_{000}$ is formed
  right after the power $(-2\varpi)^{n}$, for each $n$ in turn.
- *Overlap and kinetic energy.* $s^{x} = \tilde E^{a_x b_x}_0 \cdot \sqrt{\pi/\zeta}$;
  $d^{x} = (b(b-1) s_{a,b-2} - c_b s_{ab}) + c'_b s_{a,b+2}$ (without the first
  term for $b < 2$, where it is $(-(c_b s_{ab})) + \ldots$), with the factors
  $c_b$, formed as `from_integer(2(2b+1)) * ξ_b`, and $c'_b$, formed as
  `4 * (ξ_b * ξ_b)`, computed
  once per pair (local symbols); the products of three one-dimensional
  integrals left to right; $-\tfrac{1}{2}$ applied as the product with
  $\tfrac{1}{2}$ followed by a negation.
- *Repulsion.* The inner sum over $(t', u', v')$ does not depend on the bra
  components, so it is formed once per primitive quartet, ket component pair,
  and bra index $(t, u, v)$ with $t + u + v \le \ell_a + \ell_b$, and reused
  for every bra component; the operations and their order for each integral
  are those above, so the values are the same as when it is formed per
  component.
- *Order of the pair quantities.* In a repulsion block the pair quantities,
  expansion coefficients, and products $\tilde E^{\mathbf a \mathbf b}_{tuv}$
  of all primitive pairs of the bra and then of the ket are formed before the
  loop over primitive quartets; in a one-electron block they are formed per
  primitive pair. This changes no value, only which failing check is met
  first. The one-electron blocks are formed with the coefficients up to
  $b_{\max} + 2$ for all three operators; a repulsion block forms them up to
  $b_{\max}$.
- *Copying.* The elements written from a block are those that represent their
  orbit under the symmetries of the block: for a one-electron block with
  $i = j$ the elements with $p \ge q$, each written to $(\mu, \nu)$ and
  $(\nu, \mu)$; for a repulsion quartet the elements with $p \ge q$ if $i = j$,
  $r \ge s$ if $k = l$, and $(p, q) \ge (r, s)$ lexicographically if
  $(i, j) = (k, l)$, each written to its eight positions. Within a diagonal
  block, $(p, q)$ and $(q, p)$ are separate evaluations that may differ by
  rounding; writing one of them to both positions makes the stored matrices and
  tensor exactly symmetric, and every stored element is the value of one
  evaluation. $K^4$ is checked for every requested kind before anything is
  allocated.

<a id="boys-function"></a>
## Boys function

One algorithm for every scalar type (owner decision 6). Input: the highest
order $n_{\max}$ and a finite $w \ge 0$; output $F_0(w), \ldots, F_{n_{\max}}(w)$.
For the integrals $n_{\max} = L \le 24$ (owner decision 1).

**Thresholds.** Two algorithmic thresholds, functions of $p$ only
([`scalar-types.md`](scalar-types.md), "Thresholds and tolerances"):

- the series tolerance $2^{-(p+1)}$, formed exactly as a power of two;
- the asymptotic minimum argument
  $w_p = \lceil ((p + 3) \cdot 6932 + 14300) / 20000 \rceil$, an integer
  computed in `std::int64_t`. It is an upper bound of
  $((p + 3)\ln 2 + 2 - \tfrac{1}{2}\ln\pi)/2$, because
  $\ln 2 < 0.6932$ and $2 - \tfrac{1}{2}\ln\pi < 1.43$. Hence, by
  [`BOY-EQ-017`](../formulation/integrals/boys-function.md#boy-eq-017), for
  $w \ge w_p$ the bound $r_j(w)$ of
  [`BOY-EQ-013`](../formulation/integrals/boys-function.md#boy-eq-013) at
  $j = \lfloor w \rfloor$ is at most
  $(\mathrm{e}^2/\sqrt{\pi}) \exp(-2w) \le 2^{-(p+3)}$. Values: 11 for
  binary32, 21 for binary64, 41 for binary128, 91 for `mpfr` at 256 bits, 357
  at 1024 bits.

**Branch.** The asymptotic branch is used for the top order when
$w \ge \max(2n_{\max} + 1, w_p)$, compared exactly with the integer converted
by `from_integer`; otherwise the series branch. The condition
$w \ge 2n_{\max} + 1$ is the range of
[`BOY-EQ-014`](../formulation/integrals/boys-function.md#boy-eq-014).

**Series branch** ([`BOY-EQ-005`](../formulation/integrals/boys-function.md#boy-eq-005)
to [`BOY-EQ-007`](../formulation/integrals/boys-function.md#boy-eq-007)):
$f_0 = 1/(2n_{\max} + 1)$; $f_{\Sigma} = f_0$; for $k = 1, 2, \ldots$:
$f_k = (f_{k-1} \cdot (2w)) / (2n_{\max} + 2k + 1)$, $f_{\Sigma} = f_{\Sigma} + f_k$,
and stop after the first $k$ with $4w \le 2n_{\max} + 2k + 3$ and
$f_k \le 2^{-(p+1)} f_{\Sigma}$; this $k$ is $k_e$. Here $f_k$ is the computed
term $f_{n_{\max},k}(w)$ of [`BOY-EQ-006`](../formulation/integrals/boys-function.md#boy-eq-006)
and $f_{\Sigma}$ the partial sum. By
[`BOY-EQ-007`](../formulation/integrals/boys-function.md#boy-eq-007) the
neglected tail is at most $f_{k_e} \le 2^{-(p+1)} f_{\Sigma}$. Then
$F_{n_{\max}} = \exp(-w) \cdot f_{\Sigma}$. For $w = 0$ the loop stops at
$k = 1$ with $F_{n_{\max}} = 1/(2n_{\max} + 1)$ rounded.

**Asymptotic branch** ([`BOY-EQ-009`](../formulation/integrals/boys-function.md#boy-eq-009)
to [`BOY-EQ-013`](../formulation/integrals/boys-function.md#boy-eq-013)):
$\mathcal L_{n_{\max}} = ((\sqrt{\pi}/\sqrt{w})/2) \cdot \prod_{i=1}^{n_{\max}} ((2i - 1)/(2w))$,
the product left to right; $j$ is the smallest integer $\ge 0$ with
$\hat r_j \le 2^{-(p+2)}$, where $\hat r_0 = \exp(-w)/(\sqrt{\pi} \cdot \sqrt{w})$
and $\hat r_j = \hat r_{j-1} \cdot ((2j - 1)/(2w))$ are the values of $r_j(w)$
computed in `Real`; $J = n_{\max} + j$;
$c_{\Sigma} = \sum_{k=0}^{J-1} c_{n_{\max},k}$ by recursive summation with
$c_{n_{\max},k} = c_{n_{\max},k-1} \cdot ((2n_{\max} + 1 - 2k)/(2w))$; and
$F_{n_{\max}} = \mathcal L_{n_{\max}} - (\exp(-w)/(2w)) \cdot c_{\Sigma}$.
The loop for $j$ stops at some $j \le \lfloor w \rfloor$ (proved below);
reaching $j = \lfloor w \rfloor + 1$ is an `internal_error`.

**Proof of the loop bound and of the truncation error.** To first order in
$\varepsilon_p$, $\hat r_0$ carries at most 8 roundings (the exponential,
counted as 4 by the assumption $\varepsilon_E \le 4\varepsilon_p$ below, and
$\sqrt{\pi}$, $\sqrt{w}$, the product, and the quotient) and each later step
two (the quotient and the product; $2j - 1$ and $2w$ are exact). So, as long as
no value falls below the smallest normal number,
$\hat r_j \le r_j(w) (1 + (2j + 8)\varepsilon_p)$ and
$r_j(w) \le \hat r_j (1 + (2j + 8)\varepsilon_p)$; a computed value below the
smallest normal number is below $2^{-(p+2)}$ and stops the loop.
Let $w \ge w_p$ ($\ge 11$).

- If $w \ge (p + 3)\ln 2$, then $r_0(w) \le \exp(-w) \le 2^{-(p+3)}$, because
  $\pi w \ge 1$; hence $\hat r_0 \le 2 r_0(w) \le 2^{-(p+2)}$ and the loop stops
  at $j = 0$.
- If $w_p \le w < (p + 3)\ln 2$, let $j_0 = \lfloor w \rfloor$. The choice of
  $w_p$ above gives $r_{j_0}(w) \le 2^{-(p+3)}$, and $j_0 < p + 3$, so
  $(2j_0 + 8)\varepsilon_p < (2p + 14) 2^{-p} < 1$ for $p \ge 24$; hence
  $\hat r_{j_0} \le 2 r_{j_0}(w) \le 2^{-(p+2)}$, and the loop stops at some
  $j \le j_0$.

When the loop stops at $j$, $r_j(w) \le 2^{-(p+2)} (1 + (2j + 8)\varepsilon_p)$
(if it stops because $\hat r_j$ is below the smallest normal number, $r_j(w)$
is of that size and the inequality holds as well),
so by [`BOY-EQ-013`](../formulation/integrals/boys-function.md#boy-eq-013) and
[`BOY-EQ-014`](../formulation/integrals/boys-function.md#boy-eq-014) the
truncation error relative to $F_{n_{\max}}$ is at most
$2 r_j(w) \le 2^{-(p+1)} (1 + (2j + 8)\varepsilon_p)$, that is
$\varepsilon_p/2$ to first order. The loop target $2^{-(p+2)}$ and the
derivation of $w_p$ for $2^{-(p+3)}$ differ by the factor 2 that the proof
uses for the rounding of $\hat r_j$.

**Downward recursion** ([`BOY-EQ-004`](../formulation/integrals/boys-function.md#boy-eq-004)):
$\exp(-w)$ once; for $n = n_{\max} - 1, \ldots, 0$:
$F_n = ((2w) \cdot F_{n+1} + \exp(-w))/(2n + 1)$.

**Range.** After the recursion every value is compared with $t_{\min}$ of
[Range of the scalar type](#range-of-the-scalar-type); if any $\hat F_n$ is
below $t_{\min}$ or not finite, `boys_function` returns `false`. Because $F_n$
decreases with $n$, this is in practice the test of $\hat F_{n_{\max}}$. The
largest arguments that pass, for $n_{\max} = 24$, are in the table below.

**Cost.** For $n_{\max} \le 24$ the series stops at most at
$k_e = 73, 93, 142, 321$, and 1276 (that is, after $k_e + 1$ terms) at
$p = 24, 53, 113, 256, 1024$, and the asymptotic sum has at most
$J = 24, 24, 44, 85$, and 318 terms
([notes](../notes/integrals/m2-integrals-notes.md#checks-made-while-drafting),
check 6). This is the reference path; tabulated evaluation is deferred (owner
decision 6).

**Error analysis.** Write $\varepsilon_E$ for the relative error of the
computed $\exp(-w)$ and assume $\pi$ and the square root correct to
$\varepsilon_p$. In the range below the smallest normal number of an IEEE type
the computed $\exp(-w)$ is assumed to carry an absolute error of at most
$4\varepsilon_p t_{\min}$ (two units in the last place there). First order in
$\varepsilon_p$:

- *Series branch*, $k_e$ as above: each $f_k$ carries at most $2k + 1$
  roundings, the positive sum adds at most $k_e$, and the final product one:
  $\lvert \hat F_{n_{\max}} / F_{n_{\max}} - 1 \rvert \le (3k_e + 2)\varepsilon_p + \varepsilon_E + \varepsilon_p/2$,
  the last term being the truncation. No cancellation occurs. For
  $n_{\max} \le 24$ the branch is used only for $w < \max(49, w_p)$, where
  $\exp(-w)$ is a normal number in every supported type. A term $f_k$ below
  the smallest normal number occurs only for tiny $w$; it is added to
  $f_{\Sigma} \ge f_0 \ge 1/49$ with an absolute error of at most
  $\varepsilon_p t_{\min}$, which is negligible.
- *Asymptotic branch*: $\mathcal L_{n_{\max}}$ carries at most
  $2n_{\max} + 4$ roundings, and all its partial products are at least
  $\mathcal L_{n_{\max}} \ge F_{n_{\max}}$, so none falls below $t_{\min}$
  when the range check passes. The correction
  $\exp(-w) c_{\Sigma}/(2w)$ carries $3J + 3$ roundings and $\varepsilon_E$,
  relative to $\bar F - \mathcal L_{n_{\max}}$ with
  $\bar F \equiv \mathcal L_{n_{\max}} + (\exp(-w)/(2w)) \sum_{k<J} \lvert c_{n_{\max},k} \rvert$
  (local to this document); the final subtraction one more; the truncation
  is at most $\varepsilon_p/2$ relative (proved above). With
  $F_{n_{\max}} \ge \mathcal L_{n_{\max}}/2$ and
  $\bar F \le \tfrac{5}{4} \mathcal L_{n_{\max}}$ (each term of the sum
  bounded as in the derivation of [`BOY-EQ-013`](../formulation/integrals/boys-function.md#boy-eq-013),
  using $w \ge \max(2n_{\max} + 1, 11)$; measured: $\bar F \le 1.025 \mathcal L_{n_{\max}}$),
  $\lvert \hat F_{n_{\max}}/F_{n_{\max}} - 1 \rvert \le (4n_{\max} + 8)\varepsilon_p + ((3J + 3)\varepsilon_p + \varepsilon_E)/2 + 2\varepsilon_p$.
  When $\exp(-w)$ is below the smallest normal number (for $w > 87.3$ in
  binary32, $708.4$ in binary64, $11355$ in binary128), the correction gains
  an absolute error of at most $3\varepsilon_p t_{\min}$ (the exponential
  divided by $2w > 174$, and one rounding each for the quotient and the
  product, with $\lvert c_{\Sigma} \rvert \le 1.03$), which is at most
  $3\varepsilon_p F_{n_{\max}}$ once $\hat F_{n_{\max}} \ge t_{\min}$; the
  bound grows by $3\varepsilon_p$.
- *Downward recursion*: both terms of the numerator are nonnegative, so a
  relative error of $\varepsilon_{n+1}$ in $F_{n+1}$ and $\varepsilon_E$ in
  $\exp(-w)$ give $\varepsilon_n \le \max(\varepsilon_{n+1} + \varepsilon_p, \varepsilon_E) + 2\varepsilon_p$.
  Hence $\varepsilon_n \le \max(\varepsilon_{n_{\max}}, \varepsilon_E) + 3(n_{\max} - n)\varepsilon_p$:
  the recursion is stable for every $w$, with no amplification. When
  $\exp(-w)$ is below the smallest normal number, its absolute error
  $4\varepsilon_p t_{\min}$ is at most $(2/w)\varepsilon_p \le \varepsilon_p$
  relative to the numerator, which is at least
  $2w F_{n+1} \ge 2w t_{\min}$; $\varepsilon_E$ is then replaced by
  $\varepsilon_E + \varepsilon_p$.
- *Argument*: the relative condition number of $F_n$ with respect to $w$ is
  $w F_{n+1}(w)/F_n(w) \le 2n + 1$ (by $F_{n+1} \le F_n$ for $w < 2n + 1$, and
  by [`BOY-EQ-014`](../formulation/integrals/boys-function.md#boy-eq-014) with
  $F_{n+1} \le \mathcal L_{n+1}$ otherwise), so a relative error $\delta$ of
  the computed $w$ changes $F_n$ by at most $(2n + 1)\delta$.

| Type | $\varepsilon_p$ | $\varepsilon_E$ assumed | Bound for $F_0, \ldots, F_{24}$, series branch, excluding the argument | $t_{\min}$ | Largest $w$ with $F_{24}(w) \ge t_{\min}$ |
| --- | --- | --- | --- | --- | --- |
| binary32 | $6.0 \times 10^{-8}$ | $4\varepsilon_p$ (C library) | $(3 \cdot 73 + 75)\varepsilon_p + 8\varepsilon_p \approx 1.8 \times 10^{-5}$ | $2^{-126} \approx 1.2 \times 10^{-38}$ | 301 |
| binary64 | $1.1 \times 10^{-16}$ | $4\varepsilon_p$ (C library) | $(3 \cdot 93 + 75)\varepsilon_p + 8\varepsilon_p \approx 4.0 \times 10^{-14}$ | $2^{-1022} \approx 2.2 \times 10^{-308}$ | $3.1 \times 10^{13}$ |
| binary128 | $9.6 \times 10^{-35}$ | $4\varepsilon_p$ (C library) | $(3 \cdot 142 + 75)\varepsilon_p + 8\varepsilon_p \approx 4.9 \times 10^{-32}$ | $2^{-16382} \approx 3.4 \times 10^{-4932}$ | $1.6 \times 10^{202}$ |
| `mpfr`, 256 bits | $8.6 \times 10^{-78}$ | $\varepsilon_p$ (MPFR, correctly rounded) | $(3 \cdot 321 + 75)\varepsilon_p + 2\varepsilon_p \approx 8.9 \times 10^{-75}$ | $2^{256} n_{\min}$ of the numerical context | not reached by any `Real` argument |

These are worst-case first-order bounds; the asymptotic branch gives smaller
bounds. Each holds for the arguments at which the range check passes and is
not claimed for others: there `boys_function` returns `false`. In binary32,
for smaller top orders, the largest passing arguments are about $4.6 \times 10^{3}$
for $n_{\max} = 12$, $8.2 \times 10^{4}$ for 8, $4.0 \times 10^{8}$ for 4, and
$1.1 \times 10^{25}$ for 1; $F_0$ never falls below $t_{\min}$ for a finite
binary32 argument (notes, check 9). $\varepsilon_E \le 4\varepsilon_p$ (two
units in the last place) is an assumption about the C library in use, which
states its accuracy per function; the verification measures `exp` against
MPFR for each IEEE type, including arguments whose result is below the
smallest normal number, and fails if the assumption is violated
([`integrals.md`](../verification/integrals.md#boys-function-references)).

**Implementation** (clarified in implementation, M2 part A). The Boys
function, `boys_thresholds`, and `range_thresholds` are in
[`boys.hpp`](../../modules/integrals/include/mahoqc/integrals/boys.hpp), with
`boys_asymptotic_minimum_argument(p)` for $w_p$. The algorithm is
`detail::boys_function(max_order, w, values, trace)`, which `boys_function`
calls with a null trace; a non-null `detail::BoysTrace` receives the branch,
$k_e$, $j$, $J$, and whether $\exp(-w)$ is below the smallest normal number,
which the tests use for the loop bound, the term counts, and the tolerances
([`integrals.md`](../verification/integrals.md#boys-function-references)). The
loop bound $j \le \lfloor w \rfloor$ is checked as `from_integer(j) > w`,
which is equivalent for an integer $j$ and needs no conversion of $w$ to an
integer. A negative top order is a defect of the caller like a negative or
non-finite argument (`internal_error`, `Boys function: negative top order <n>`).

<a id="precision"></a>
## Precision of the integrals

The McMurchie–Davidson sums contain terms of both signs, so no bound relative
to the integral itself exists in general: an integral that vanishes by
symmetry is computed as a sum of nonzero terms. The bound is stated relative
to the *absolute companion* $\bar I$ of an integral: the value of the same
evaluation with every input replaced by its absolute value and every
subtraction by an addition (the Boys function values are positive and stay as
they are; $X_{Pa}$, $X_{PQ}$, and the coefficients enter with their absolute
values). For a fixed evaluation order in which every path from an input to
the result passes through at most $n_{\mathrm{rnd}}$ roundings, the standard
first-order analysis of sums and products gives, when no computed value lies
below $t_{\min}$,

$\lvert \hat I - I \rvert \le (n_{\mathrm{rnd}} \varepsilon_p + \varepsilon_{\mathrm{in}}) \bar I$,

where $\varepsilon_{\mathrm{in}}$ collects the relative errors of the inputs
of the sums: the Boys values ($\varepsilon_F$ above, plus $(2n + 1)$ times the
relative error of $w$), $\exp$ in $\Xi_{ab}$ (with an argument error of at most
$9\varepsilon_p$ relative, which contributes
$9\varepsilon_p \cdot \xi_{ab} \lVert \mathbf R_a - \mathbf R_b \rVert^2$), and
the normalization factors of [`basis.md`](basis.md#precision). With
$L = \ell_a + \ell_b + \ell_c + \ell_d$ and $n_{\mathrm{H}}$ the number of
Hermite terms of the bra or ket, $n_{\mathrm{rnd}}$ is at most about
$4(\ell_a + \ell_b) + 4(\ell_c + \ell_d) + 3L + 2 n_{\mathrm{H}}^{\mathrm{bra}} + 2 n_{\mathrm{H}}^{\mathrm{ket}} + 10$
for one primitive repulsion integral, plus the product of the four primitive
counts for the contraction and $4(2\ell_{\max} + 1)$ for the transformation;
the exact count follows the evaluation order above and is computed by the
verification tool. For $s$ functions $\bar I = I$, and the bound is relative.
When values below $t_{\min}$ occur, the bound becomes that of
[Range of the scalar type](#range-of-the-scalar-type), which the verification
uses in every case.

The ratio $\bar I / \lvert I \rvert$ grows with the angular momenta and with
the separation of the centers. The verification measures the errors of
binary32, binary64, and binary128 against `mpfr` at 512 bits and reports them
with this ratio ([`integrals.md`](../verification/integrals.md#precision-per-scalar-type);
measured for the regression cases on 2026-12-10,
[record](../verification/integrals.md#precision-record-2026-12-10)).
The accuracy criterion for binary32 integrals is the same bound: Decided by the owner on 2026-12-10: binary32 integrals are accepted when their errors are within the proved a priori bounds of the design; no
tighter number is set
([open question 4](../notes/integrals/m2-integrals-notes.md#open-questions)).

<a id="range-of-the-scalar-type"></a>
## Range of the scalar type

Intermediates of the McMurchie–Davidson evaluation can leave the range of a
type while the integral does not: the powers $(-2\varpi)^{n}$ and the Boys
values $F_n$ for $n \le L$, the coefficients $\tilde E^{a_x b_x}_t$, which
contain $(2\zeta)^{-t}$, and the Hermite Coulomb integrals, which multiply
these by powers of $X$, $Y$, $Z$. For example, with $L = 24$ the powers
$(2\varpi)^{24}$ overflow binary32 ($3.4 \times 10^{38}$) for $\varpi > 20$ and
fall below its smallest normal number for $\varpi < 0.013$; $F_{24}(w)$ falls
below it for $w > 301$; and $\tilde E^{a_x b_x}_{12} = (2\zeta)^{-12}$ falls
below it for $\zeta$ above about 720. A value that underflows and is then multiplied by
a large factor corrupts the result without producing an infinity: in binary32,
$\mathcal R^{(0)}_{12,0,0}$ with $\varpi = 100\ \mathrm{bohr}^{-2}$ and
$X = 10$ bohr, of size $4 \times 10^{-6}$, comes out with a relative error of
0.37 because $F_{12}$ is subnormal. In binary64 the corresponding limits are
beyond any exponent of published basis sets for $\ell \le 6$ (the powers
overflow for $\varpi > 3.5 \times 10^{12}$ at $L = 24$, and $F_{24}$ underflows
for $w > 3.1 \times 10^{13}$); in binary128 and `mpfr` they are not reached by
physical input. MahoQC detects these conditions and refuses the calculation
with `numerical_failure` (owner decision 1 of 2026-12-09); a scaled form of
the Hermite quantities is not part of M2. The rule below is the same for
every type; in practice it triggers only in binary32.

**Range minimum.** Let $n_{\min}$ be the smallest positive normal number of
`Real` (`scalar_traits<Real>::smallest_normal()`). The range minimum is
$t_{\min} = n_{\min}$ for the IEEE types, which round results below $n_{\min}$
to subnormal numbers with an absolute error of at most
$\varepsilon_p n_{\min}$, and $t_{\min} = 2^{p} n_{\min}$ for `mpfr`, which has
no subnormal numbers and rounds a result below $n_{\min}$ with an absolute
error of up to $n_{\min}$ ([`system.md`](system.md#range-of-the-scalar-type)).
In both cases a computed product or quotient whose result is below $t_{\min}$
carries an absolute error of at most $\varepsilon_p t_{\min}$, and one at or
above $t_{\min}$ a relative error of at most $\varepsilon_p$. $t_{\min}$ is
formed exactly by scaling with a power of two.

**Checked quantities.** Each of the following quantities is formed as a short
sum of *terms*, each term the product of a stored value and a factor (a
single product or quotient is one term). They are the *checked quantities*:

1. the pair and quartet quantities $\zeta$, $\eta$, $\zeta + \eta$,
   $\vartheta$, $\xi_{ab}$, $\xi_{cd}$, $1/(2\zeta)$, $1/(2\eta)$,
   $X_{ab}$, $X_{Pa}$, $X_{Pb}$, $P_x$, $X_{PC}$, $X_{PQ}$ (and their $y$ and
   $z$ components), the Boys argument $w$, and the constants $\sqrt{\pi/\zeta}$,
   $-2\pi/\zeta$, and $2\pi^{5/2}/(\zeta\eta\sqrt{\zeta + \eta})$;
2. the coefficients $\tilde E^{a_x b_x}_t$, and the one-dimensional integrals
   and products of the overlap and kinetic energy built from them;
3. the powers $(-2\varpi)^{n}$, the values $\mathcal R^{(n)}_{000}$, and every
   $\mathcal R^{(n)}_{tuv}$;
4. the sums of the nuclear attraction (over $t$, $u$, $v$, and over the
   nuclei) and of the repulsion (each inner sum and the outer sum), and $W$;
5. the cofactor $Y$.

**Rule.** Every checked quantity $q$ must be finite when it is formed, and if
its computed value satisfies $\lvert \hat q \rvert < n_q t_{\min}$, where
$n_q$ is the number of terms of $q$ (local symbol), then every term of $q$
must either have a factor that is exactly zero or have a computed magnitude of
at least $t_{\min}$. Otherwise `numerical_failure` is raised. In words: a term
may fall below the range only inside a quantity that stays well in it. A computed zero produced by an exactly zero factor (for example
$X_{Pa} = 0$ for two primitives on the same center, or $\mathbf X_{PC} = 0$ for
a nucleus at $\mathbf P$) is exact and allowed; an exact cancellation of terms
in range is allowed. The check costs one comparison per quantity; the terms
are inspected again only in the rare case $\lvert \hat q \rvert < n_q t_{\min}$.

**Terms and names** (clarified in implementation, M2 part B). Every rounded
operation that forms a checked quantity is checked, including the
intermediates of item 1: $\xi_a \xi_b$, $\xi_b/\zeta$, $\xi_a/\zeta$, $2\zeta$,
$\pi/\zeta$, $2\pi/\zeta$, $\zeta\eta$, $\sqrt{\zeta + \eta}$, and
$\zeta\eta\sqrt{\zeta + \eta}$ (named `pair quantity`, as are the kinetic
factors $c_b$ and $c'_b$ of the evaluation order); the sum $(XX + YY) + ZZ$
(three terms) and $w$ are named `Boys argument`; $2\varpi$ and the powers
`power of 2 varpi`; $\mathcal R^{(n)}_{000}$ and every
$\mathcal R^{(n)}_{tuv}$ `Hermite Coulomb integral`; the one-dimensional and
three-dimensional coefficients and the partial product
$\tilde E_t \tilde E_u$ `Hermite coefficient`; the one-dimensional integrals,
their products, the sums of item 4, and $W$ `primitive integral`; the
products of primitive factors $\bar D_{g_1} \bar D_{g_2}$ (and of the bra and
ket products) and the cofactor $Y$ `prefactor cofactor`. A term that is an
input (a coordinate or an exponent) is a term whose factor is itself: it is
admissible when it is exactly zero or at least $t_{\min}$ in magnitude. The
test $\lvert \hat q \rvert < n_q t_{\min}$ is preceded by a comparison with
$2^{32} t_{\min}$, above which it cannot hold for any quantity of the module
(at most $49^3$ terms), so that $n_q t_{\min}$ is formed only below it.

**Boys values.** $\hat F_n \ge t_{\min}$ and finite for $0 \le n \le L$, as
under [Boys function](#boys-function), whose error analysis covers the values
below $t_{\min}$ that may occur inside the Boys algorithm.

**Prefactors.** $\Xi_{ab}$, $\Xi_{cd}$, the product $\Xi_{ab} \Xi_{cd}$, the
contribution, the contracted accumulators, the multiplication by
$\mathcal C_{\mathbf a}$, and the solid-harmonic transformation are not
checked quantities: they may fall below $t_{\min}$, because the factors that
follow them are bounded by constants of the shell types. One condition
applies: if $\hat \Xi_{ab}$, $\hat \Xi_{cd}$, or their product is below
$t_{\min}$ (including zero), the cofactor must satisfy
$\lvert \hat Y \rvert \le 2^{p}$; otherwise `numerical_failure` is raised.
Two primitives with large exponents on distant centers, whose prefactor
underflows to zero, are therefore accepted, and their contribution is zero or
subnormal. Finally every element of a contracted block is checked to be
finite.

**Heavy-atom basis sets in binary32 (decided by the owner on 2026-12-10,
option 1).** The core shells of heavy atoms can have exponents large
enough that, for two such atoms at ordinary distances, the prefactor of a primitive
pair falls below $t_{\min}$ while the cofactor $Y$ exceeds $2^{p}$; binary32
then refuses the calculation with `numerical_failure` at
`prefactor cofactor` (for example two atoms 4.5 bohr apart with an $s$
exponent of $2 \times 10^{6}$, found in the review of M2 part B). This
refusal is the specification, not a defect: binary32 does not compute such a
basis, and a wider type is required. The rule is not relaxed for it, and no
scaled form of the prefactors is introduced. Regression cases check the
refusal ([verification plan](../verification/integrals.md#regression-cases-and-samples)).

**Error analysis.** Write a computed product or quotient as $r(1 + \delta) + \eta$
with $\lvert \delta \rvert \le \varepsilon_p$ and $\lvert \eta \rvert \le \varepsilon_p t_{\min}$,
where $\eta \ne 0$ only for a result below $t_{\min}$. In the IEEE types a sum
or difference whose result is below $n_{\min}$ is exact. In `mpfr` such a sum
is rounded with an error of up to $n_{\min}$, and the rule does not detect
it; for `mpfr` the bound below is therefore not claimed when a partial sum
falls below $n_{\min} = 2^{-1073741824}$, which no physical input comes near.
To first order, the error of the evaluation up to $W$ and $Y$ is
$\sum_k (\delta_k r_k + \eta_k) \, \partial I / \partial r_k$, and
$\lvert \partial I / \partial r_k \rvert$ is at most the derivative of
$\bar I$ with respect to $\lvert r_k \rvert$. The $\delta_k$ give
$n_{\mathrm{rnd}} \varepsilon_p \bar I$ as under [Precision](#precision). The
$\eta_k$ arise in terms of checked quantities. In a quantity $q$ with
$\lvert \hat q \rvert < n_q t_{\min}$ the rule admits no term below
$t_{\min}$, so none arises. In a quantity with
$\lvert \hat q \rvert \ge n_q t_{\min}$ at most $n_q$ arise, together at most
$n_q \varepsilon_p t_{\min} \le \varepsilon_p \lvert \hat q \rvert$, that is,
to first order, one more rounding of $q$. Each term has the sensitivity of
$q$, and $\lvert q \rvert$ times that sensitivity is at most the part of
$\bar I$ carried by the paths through $q$. A path passes through at most
$n_{\mathrm{rnd}}$ checked quantities, because forming a quantity rounds at
least once on every path through it, so the $\eta_k$ add at most
$n_{\mathrm{rnd}} \varepsilon_p \bar I$. The Boys values enter with the
relative errors of [Boys function](#boys-function). Overflow cannot pass
unnoticed, because every checked quantity is tested for finiteness where it is
formed, before it can divide or multiply another value.

After $Y$: the computed $\Xi_{ab}$ carries, besides its relative error
counted in $\varepsilon_{\mathrm{in}}$, an absolute error of at most
$4\varepsilon_p t_{\min}$ when it is below $t_{\min}$ (and $\Xi_{ab} \le 1$);
the product $\Xi_{ab}\Xi_{cd}$ and the product with $Y$ add at most
$\varepsilon_p t_{\min}$ each. With $\lvert \hat Y \rvert \le 2^{p}$ a
primitive contribution therefore carries an absolute error of at most
$(9 \cdot 2^{p} + 1)\varepsilon_p t_{\min} \le 10 t_{\min}$ beyond the
relative bound. The additions of the contraction add no such error in the IEEE
types, where a sum below $n_{\min}$ is exact, and at most
$\varepsilon_p t_{\min}$ each in `mpfr`; the at most $4$ normalization
products and $4 \cdot 28$ transformation products of an element add at most
$\varepsilon_p t_{\min}$ each. Since these are fewer than
$2^{p} N_{\mathrm{comb}}$ operations, they add less than
$t_{\min} N_{\mathrm{comb}}$ in all. These absolute errors are multiplied by at most
$\Gamma = \prod_i \gamma_{\ell_i}$ over the shells of the block, where
$\gamma_{\ell} = \max_{\mathbf a} \mathcal C_{\mathbf a}$ for Cartesian and
$\gamma_{\ell} = \max_m \sum_{\mathbf a} \lvert \mathsf S^{\ell m}_{\mathbf a} \rvert$
for solid-harmonic functions (by [`GBS-EQ-015`](../formulation/basis/gaussian-basis.md#gbs-eq-015),
$\mathsf U^{(\ell)}_{\mathbf a m} \mathcal C_{\mathbf a} = \mathsf S^{\ell m}_{\mathbf a}$);
for $\ell = 6$, $\gamma_6 = \sqrt{385} \approx 19.6$ (Cartesian) and
$\gamma_6 \approx 47.1$ (solid-harmonic) (notes, check 10). Altogether, when
the checks pass,

$\lvert \hat I - I \rvert \le (2 n_{\mathrm{rnd}} \varepsilon_p + \varepsilon_{\mathrm{in}}) \bar I + 11 \, t_{\min} N_{\mathrm{comb}} \Gamma$,

with $N_{\mathrm{comb}}$ the product of the primitive counts of the shells of
the block (local symbol). In binary32 the absolute term is below
$10^{-24}$ hartree even for four $\ell = 6$ solid-harmonic shells of 20
primitives each. This is the bound that binary32 guarantees: a calculation
that passes the checks satisfies it, and one that cannot be computed within
it is refused.

## Memory

`compute_integrals` holds the repulsion tensor in full: $K^4$ elements per requested kind, so
both kinds together need $((K^{\mathrm{cart}})^4 + (K^{\mathrm{sph}})^4)$
elements. For $K = 100$ that is $10^8$ elements, 800 MB in binary64. No limit
is set by MahoQC; an allocation that fails is reported as `internal_error`
"out of memory" ([`runtime-model.md`](runtime-model.md#errors)). Writing a
side-car file streams the elements in storage order.

**Proposed for M23, part 2:** the separate [direct builder](larger-bases.md#public-integral-interfaces)
uses no full tensor; see its [memory plan](larger-bases.md#groups-sums-memory-and-errors).
Stored integrals and their side-cars stay unpacked.

Working memory of the reference repulsion block (clarified after the review of M2 part B).
For each primitive pair of the bra and of the ket shell pair, the repulsion
keeps the pair quantities, the expansion coefficients
$\tilde E$ of the three directions, $3(\ell_a + 1)(\ell_b + 1)(\ell_a + \ell_b + 1)$
values, and the Hermite products of every component pair,
$\sum_{\mathbf a, \mathbf b} (a_x + b_x + 1)(a_y + b_y + 1)(a_z + b_z + 1)$
values ([Evaluation order](#evaluation-order)). For $\ell_a = \ell_b = 6$
these are 1,911 and 67,424 values (for $(4,4)$: 675 and 7,755; for $(2,2)$:
135 and 336). The pairs of the bra and of the ket are held at once, so this
part grows as $N_{\mathrm{prim}}^2$ of each shell pair: for a $(66|66)$ block
of shells with 6 primitives each, $2 \cdot 36 \cdot 69{,}335 \approx 5.0 \times 10^6$
values, 40 MB in binary64 and some hundreds of MB in `mpfr` at 256 bits,
whose values each hold their own limb array. A quartet of primitives adds the
Hermite Coulomb table, $(L + 1)(L + 1)(L + 2)(L + 3)/6$ values (73,125 for
$L = 24$), and the inner sums of every ket component pair,
$n_c n_d (L_{ab} + 1)(L_{ab} + 2)(L_{ab} + 3)/6$ values with
$L_{ab} = \ell_a + \ell_b$ (356,720 for $(66|66)$), both reused from quartet
to quartet. These amounts are independent of $K$ and small beside the tensor
for the bases of the regression cases; they are stated so that heavily
contracted high-$\ell$ shells in `mpfr` are not a surprise.

<a id="the-executable-mahoqc-integrals"></a>
## The executable `mahoqc-integrals`

`mahoqc-integrals` follows [`runtime-model.md`](runtime-model.md#executables)
and the layout of [`apps/README.md`](../../apps/README.md), as
`mahoqc-system` does ([`system.md`](system.md#the-executable-mahoqc-system)),
including the setting of the back-end thread count and the usage message.

### Steps

1. Read the document and the run settings (`io::load_input_document`,
   `io::read_run_settings`); set the back-end threads.
2. Establish the numerical context and select the instantiation.
3. Read the input (`io::read_input<Real>`), build the molecule
   (`system::make_molecule`), and build the basis (`basis::read_basis_input`,
   `basis::make_basis_set`).
4. Compute the integrals (`integrals::compute_integrals`).
5. Write the output document, with side-car files for the arrays above the
   inline limit (`io::success_document` and the side-car writer), or the error
   document.

<a id="input-document"></a>
### Input document

The `mahoqc-input` document, version 2. `schema`, `system`, `basis`, and
`numerics` are required for `mahoqc-integrals`; `output` is optional;
`method`, when present, is accepted and echoed as for `mahoqc-system`.
`numerics.thresholds`, when given, must be `{}`: the Boys and range thresholds
are functions of the precision and are not input options. The `basis` section
is:

| Key | Content | Default |
| --- | --- | --- |
| `name` | A basis-set name of [`basis.md`](basis.md#basis-set-data), for example `"sto-3g"` | none |
| `shells` | Inline shells, in place of `name`: a list of objects with `atom` (integer, position in the geometry from 0), `angular_momentum` (integer), `exponents` and `coefficients` (lists of decimal numbers, numbers or strings, of equal length; coefficients refer to normalized primitives) | none |
| `functions` | `"cartesian"`, `"spherical"`, or `"both"` | `"both"` |

Exactly one of `name` and `shells` is given. Inline shells are listed in
nondecreasing order of `atom`; an atom may have no shell. Examples:

```json
"basis": { "name": "sto-3g" }
```

```json
"basis": {
  "functions": "spherical",
  "shells": [
    { "atom": 0, "angular_momentum": 0, "exponents": ["1.0"], "coefficients": ["1.0"] },
    { "atom": 0, "angular_momentum": 6, "exponents": ["0.8", "2.5"], "coefficients": ["0.6", "0.5"] }
  ]
}
```

### Output document

`provenance.program` is `mahoqc-integrals`; `warnings` is empty; `thresholds`
is

```json
"thresholds": {
  "boys_asymptotic_minimum_argument": 21,
  "boys_series_relative_tolerance": 5.551115123125783e-17,
  "range_minimum_magnitude": 2.2250738585072014e-308,
  "range_cofactor_limit": 9.007199254740992e+15
}
```

for binary64: the integer $w_p$, and the real numbers $2^{-(p+1)}$,
$t_{\min}$, and $2^{p}$ in the form of
[`scalar-types.md`](scalar-types.md#output). `results` has these members, in
this order:

| Member | Content |
| --- | --- |
| `basis` | `name` (or `null` for inline shells); `data`, the provenance of the data used: `bse_name`, `bse_version`, `sha256` (or `null`); `function_kinds`, the list of computed kinds; `cartesian_function_count`, `spherical_function_count`; `shells`, one object per shell in order with `atom`, `angular_momentum`, `primitive_count`, `function_type`, `first_cartesian_function`, `first_spherical_function` |
| `cartesian` | Present when Cartesian functions are requested: `overlap`, `kinetic_energy`, `nuclear_attraction` ($K \times K$ arrays), `electron_repulsion` ($K \times K \times K \times K$) |
| `spherical` | Present when solid-harmonic functions are requested: the same four arrays |

In `results.basis.shells`, `primitive_count` is the number of primitives the
shell has after primitives whose coefficient text denotes zero are omitted
([`basis.md`](basis.md#shells-from-basis-set-data)), that is,
$N_{\mathrm{prim}}$ of the computation; `function_type` is the text of the
member `function_type` of the basis-set data entry the shell comes from,
unchanged, or `null` for inline shells and for entries without the member. It
records the convention of the published data, which the input's `functions`
choice does not follow ([`basis.md`](basis.md#source-and-format)).

Every array is an array quantity of
[`input-output-schema.md`](input-output-schema.md) ("Quantities"): inline when it
has at most `output.inline_limit` elements, otherwise a side-car description
with `symmetry` equal to `none`. Owner decision 7 ("full integral tensors in
side-car files") is read as requiring unpacked tensors; where they are written
follows the existing schema rule, so arrays up to the inline limit are inline
([Decisions made in drafting](#decisions-made-in-drafting)). Units:
`dimensionless` for the overlap
([Changes to other documents](#changes-to-other-documents)), `hartree` for the
others. The side-car quantity names are `cartesian_overlap`,
`cartesian_kinetic_energy`, `cartesian_nuclear_attraction`,
`cartesian_electron_repulsion`, and the same with `spherical_`, so that a file
is, for example, `water.spherical_electron_repulsion.bin`. For the default
inline limit of 1024 elements, matrices with $K \le 32$ are inline and the
repulsion tensor is inline only for $K \le 5$.

The exponents and coefficients used are identified by the echoed input (inline
shells) or by the data provenance (`sha256` of the embedded file), so the
output alone suffices to repeat the calculation.

<a id="validation-and-errors"></a>
### Validation and errors

In addition to the errors of `io`, `system`, and [`basis`](basis.md#validation-and-errors):

| Condition | Kind | Location | Message |
| --- | --- | --- | --- |
| `basis` section missing | `invalid_input` | `basis` | `mahoqc-integrals requires a "basis" section` |
| `numerics.thresholds` not empty | `invalid_input` | `numerics.thresholds` | `mahoqc-integrals defines no input thresholds` |
| A checked quantity, a Boys value, or a prefactor cofactor violates [Range of the scalar type](#range-of-the-scalar-type), including a Boys argument that is not finite | `numerical_failure` | the location of the first shell of the block (`basis.shells[s]`, or `basis.name`) | `The integrals of shells <i>, <j>, <k>, <l> leave the range of <type> at <quantity>; use a wider type` |
| An element of a contracted block not finite | `numerical_failure` | as above | as above, with `<quantity>` equal to `contracted integral` |
| $K^4$ beyond the range of `Index` | `invalid_input` | `basis` | `The basis has <K> functions; the repulsion tensor has more elements than can be indexed` |
| Boys loop beyond its bound; `boys_function` called with a negative or non-finite argument; a NaN left in the repulsion tensor | `internal_error` | `null` | `Boys function: <detail>`, or `Repulsion tensor element <offset> was not written` |

A one-electron block names two shells. `<quantity>` names the first checked
quantity that failed: `pair quantity` (item 1 of the checked quantities other than the Boys argument), `Boys argument`,
`Boys function`, `power of 2 varpi`, `Hermite coefficient`,
`Hermite Coulomb integral`, `primitive integral`, or `prefactor cofactor`.
Every condition that depends on the input is a `numerical_failure` with the
location of the shells it concerns: the argument of the Boys function, in
particular, is checked when it is formed, before `boys_function` is called.
The `internal_error` rows can arise only from a defect of MahoQC.

Amended after the review of M2 part B (2026-12-10): the refusal messages end
with `use a wider type`, not `use binary64 or a wider type`, because binary64
is refused too for some inputs (for example a $g$ and an $s$ shell with
exponent $10^{4}$ on atoms 3 bohr apart, refused at `prefactor cofactor`), and
the message must not name a type that may fail as well.

Clarified in implementation (M2 part B): `numerics.thresholds`, when it is a
nonempty object, is refused before `io` reads the run settings, so that the
message above is reported rather than that of an unknown key (a value that is
not an object is left to `io`); a missing `basis` section is reported after
the input is read and before the molecule is built, so that errors of the
document come before errors of the system. (Part C: `results.basis.data`
identifies the data file read from the data directory, with the values of its
entry of `provenance.data_files`, [`basis.md`](basis.md#output-record).)
`results.basis.data` is `null` for
inline shells. In a basis, exponents above half the largest finite number of
the type (for example $2 \times 10^{38}$ in binary32) are refused by the
normalization of the `basis` module, `invalid_input` at the shell
([`basis.md`](basis.md#validation-and-errors)), before any integral is
formed; the `pair quantity` refusal of their sum is reached through the
primitive functions only. The finiteness check of the contracted blocks
extends to their solid-harmonic transformation (`contracted integral`), so
that the only non-finite value that can remain in the repulsion tensor is the
NaN of the fill.

<a id="slater-overlap"></a>
## Overlap of Slater functions

M14, part B. The header
[`slater_overlap.hpp`](../../modules/integrals/include/mahoqc/integrals/slater_overlap.hpp)
is independent of the Gaussian integrals above and is used by no executable
yet. The choices of method are in [`nddo.md`](nddo.md#numerical-choices).

| Function | Result |
| --- | --- |
| `local_slater_overlap(kind, n_a, zeta_a, n_b, zeta_b, R)` | One of the five integrals of [`STO-EQ-004`](../formulation/nddo/slater-overlap.md#sto-eq-004); the first letter of `SlaterKind` belongs to atom $A$, $z$ points from $A$ to $B$ on both atoms |
| `slater_overlap(a, A, b, B)` | The block of two [shells](basis.md#slater-functions) in the molecular frame, [`STO-EQ-009`](../formulation/nddo/slater-overlap.md#sto-eq-009); rows belong to `a` |

- $R=0$ is allowed and gives the limit
  [`STO-EQ-108`](../derivations/nddo/slater-overlap.md#sto-eq-108), and exactly
  zero between s and p in the molecular frame. It is no rule for functions of one
  atom: those are orthonormal by definition in an NDDO method.
- Products are formed as [scaled numbers](scalar-types.md#scaled-numbers) of
  `core`, from 1 to below 2 with a 64-bit power of two. Subnormal exponents and
  distances are allowed.
- With the smaller exponent $\zeta_<$, $p+|q|=\zeta_<R+x$ and $x=2|q|$. $e^{-x}$ and $M$ use the
  same rounded $x$: their product changes slowly with $x$, while each factor
  alone would bring the relative error $x\varepsilon$.
- $e^{-y}$ is the product of powers of $e^{-64}$ and the exponential of an exact
  rest below 64, so that its relative error is about one spacing for each 64 in
  $y$.
- Result zero: the bound of [`nddo.md`](nddo.md#numerical-choices) is below $\varepsilon^2$.
- Accuracy: $200\varepsilon$, absolute ([limits](../verification/nddo.md#tolerances)).

| Condition | Error |
| --- | --- |
| A shell that [`check_slater_shell`](basis.md#slater-functions) refuses | As there |
| A distance that is negative or not finite, a coordinate that is not finite | `invalid_input` |
| The distance of two finite centers is above the range of the type | `numerical_failure` |
| $x>2^{16}$ and the result is not zero by the bound | `numerical_failure`, with exponents and distance; the series would need more than $x$ terms |

For exponents of atoms $x$ stays below some hundreds, so the last case is a
guard and not a limit of a method.

<a id="changes-to-other-documents"></a>
## Changes to other documents

Made in the implementation stage, each with its tests:

| Document | Change |
| --- | --- |
| [`units-and-constants.md`](units-and-constants.md#unit-names) | Add the unit name `dimensionless` for quantities without a unit that are written as quantities, such as the overlap matrix (owner decision 4 of 2026-12-09) |
| [`input-output-schema.md`](input-output-schema.md) | Specify the `basis` section by reference to [Input document](#input-document); `basis` is required by `mahoqc-integrals` and keeps its pass-through role for `mahoqc-system` |
| [`architecture.md`](architecture.md) | Record that `basis` depends on `system` and that `integrals` depends on `core`, `linalg`, `system`, `basis` |
| [`regression-harness.md`](regression-harness.md) | None expected: arrays and side-car files are already compared element by element |

## Tests

Module tests run for every enabled real type, in the plain and the hostile
environment. Their oracles and tolerances are in
[`integrals.md`](../verification/integrals.md).

## Deferred

- Screening is still deferred in the stored integral API; optional direct
  screening is proposed for M23 part 3. Packed storage of the repulsion tensor
  (owner decision 7) and the use of symmetry in its output format remain deferred.
- Tabulated or interpolated Boys function (owner decision 6).
- A scaled form of the Hermite quantities that would extend the range of
  binary32 (owner decision 1 of 2026-12-09: not now).
- Integral derivatives, multipole and other one-electron operators, the core
  Hamiltonian, and integrals in the molecular-orbital basis.
- Parallel evaluation and keeping pair data are proposed only for repulsion
  evaluation as described in the [M23 design](larger-bases.md#part-2-direct-and-stored-integrals).
  The horizontal recurrence and changes to the arithmetic order remain deferred.

<a id="decisions-made-in-drafting"></a>
## Decisions made in drafting

These went beyond the owner's decisions of 2026-12-08 and 2026-12-09; they
were accepted with milestone M2 on 2026-12-11.

| Topic | Decision | Alternative not taken |
| --- | --- | --- |
| Boys switching rule | Asymptotic for $w \ge \max(2n_{\max} + 1, w_p)$ with $w_p$ from [`BOY-EQ-017`](../formulation/integrals/boys-function.md#boy-eq-017) for the target $2^{-(p+3)}$, a factor 2 below the loop target $2^{-(p+2)}$, and rational bounds of $\ln 2$ | A switching point tuned for binary64 |
| Boys series | The positive-term series of [`BOY-EQ-005`](../formulation/integrals/boys-function.md#boy-eq-005) | The alternating Taylor series of MEST, Eq. (9.8.11) |
| Boys and range thresholds | Written to `thresholds`; not input options | Input options |
| Symmetry in evaluation | Canonical quartets computed once and copied to all eight positions, with a NaN fill that detects a missed position; one-electron blocks copied to the transpose | Every element evaluated independently |
| Kinds computed | Both by default (`functions: "both"`), in one pass over shell quartets | One kind per run |
| Range (owner decision 1 of 2026-12-09) | The rule of [Range of the scalar type](#range-of-the-scalar-type) for every type: no term of a checked quantity $q$ below $t_{\min}$ unless $q$ stays at or above $n_q t_{\min}$; prefactors exempt, with the cofactor limit $2^{p}$ | Refusing every value below $t_{\min}$, which would refuse any molecule in binary32 whose distant primitive pairs have prefactors that underflow |
| Order of factors | Prefactor $\Xi_{ab}$ factored out of the expansion coefficients and applied last; $X_{Pa}$, $X_{Pb}$ formed from $X_{ab}$ by [`GPT-EQ-103`](../derivations/integrals/hermite-gaussians.md#gpt-eq-103), so that they are exact zeros for primitives on one center | Prefactor in $E^{00}_0$; $X_{Pa} = P_x - R_{a,x}$ |
| Inline or side-car arrays | Owner decision 7 read as unpacked tensors; arrays up to `output.inline_limit` elements inline, side-car files above, as the existing schema specifies | All integral arrays in side-car files regardless of size |
| Unit of the overlap | New unit name `dimensionless` (owner decision 4 of 2026-12-09) | A plain JSON array without a unit |
| Nuclear repulsion energy | Not part of the output; it is the result of `mahoqc-system` | Repeated in `mahoqc-integrals` |
