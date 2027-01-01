# Coupled-cluster gradients: multipliers, triples, response and program

M11, part A. Proposed, [reviewed and judged](../verification/cc-gradients.md#review-a) on 2026-12-30 by AI agents; accepted by the owner on 2026-12-30. Parts B and C are implemented, reviewed and judged on 2026-12-30 by AI agents, [joined](#join), and accepted by the owner on the same day: B ([review](../verification/cc-gradients.md#review-b), [results](../verification/cc-gradients.md#part-b-results), [clarifications](#part-b-clarified)), C ([review](../verification/cc-gradients.md#review-c), [results](../verification/cc-gradients.md#part-c-results), [clarifications](#triples-implemented)). Part D, the library and its measurements, is implemented, [reviewed and judged](../verification/cc-gradients.md#review-d) on 2026-12-30 by AI agents and accepted by the owner on the same day, with the [constants of the noise](#noise) and the [factor of the two passes](#pass-factor) ([results](../verification/cc-gradients.md#part-d-results), [measurements](../verification/cc-gradients.md#part-d-measured), [clarifications](#part-d-clarified)). Part E, the [density matrices](#order-one) and [`mahoqc-cc-gradient`](#program), is implemented on 2026-12-30, [reviewed and judged](../verification/cc-gradients.md#review-e) by AI agents and accepted by the owner on 2026-12-31 ([results](../verification/cc-gradients.md#part-e-results), [clarifications](#part-e-clarified)). Of part F the [paths](#paths), the regression cases and the samples are implemented on 2026-12-31, [reviewed and judged](../verification/cc-gradients.md#review-f) on 2027-01-01 by AI agents, acceptance by the owner open ([results](../verification/cc-gradients.md#part-f-results), [clarifications](#part-f-clarified)); the [published values](../verification/cc-gradients.md#part-f-published) are compared, with two misses, which the owner accepted on 2027-01-01; the [closure record](../verification/cc-gradients.md#closure-run) says what is open. This document maps the formulation of M11 to software: [conventions](../formulation/cc/cc-gradient-conventions.md) (every factor, sign and hand-over), [CCSD](../formulation/cc/ccsd-multipliers.md), [triples](../formulation/cc/triples-gradient.md), [response](../formulation/gradients/orbital-response.md#occupied-virtual-block), [gradient and density matrices](../formulation/gradients/coupled-cluster-gradients.md). It defines no mathematics. It extends the designs of [M9](cc.md) and [M10](mp2-gradients.md); what they say holds unless it is replaced here. Scope: [owner decisions](../notes/cc/m11-cc-gradients-notes.md#scope). Parts B to F: [roadmap](../../ROADMAP.md#m11-parts), [plan](../verification/cc-gradients.md).

$o_\sigma$, $v_\sigma$ are active occupied and virtual orbitals of a spin, $x_\sigma=o_\sigma v_\sigma$, $m_\sigma=o_\sigma+v_\sigma$, $n$ basis functions, $n_{\mathrm r}$ retained orbitals, $e=2^{1-p}$. Statements about today's code were compared with the headers and sources at the tag `20261230-m010`.

<a id="unchanged"></a>
## What must not change

- `mahoqc-cc`: every bit of its output. `residual`, `solve`, `solve_with_triples` and `check_forbidden` keep interface, order of operations and texts.
- `mahoqc-mp2-gradient`, and `mahoqc-optimize` and `mahoqc-frequencies` without the new values of `method.correlation`: every bit of the output, every text, every order of errors.
- The rule of M9 for the CCSD path: no integral with three or four virtual indices is stored, not even for one hole at a time.

<a id="modules"></a>
## Modules

| Module | New in M11 | Part |
| --- | --- | --- |
| `cc` | [Two backend operations](#backend); [multipliers](#multipliers); [densities](#densities) and $\Theta$; [derivative of the triples](#triples); [full reference](#reference); [weight over basis functions](#stream); [plan of all phases](#memory); [filling](#order-two) of the matrix of order two | B, C, D, E |
| `posthf` | The general half of `Mp2DensityMatrices` gets a [neutral name](#order-one); nothing is calculated differently | E |
| `response_gradient` | An [occupied–virtual block](#response) for RHF and UHF | D |
| `scf_gradient` | The name of the method in two error texts | D |
| `rdm`, `linalg`, `optimization`, `frequencies`, `integrals`, `scf` | Nothing | – |
| `apps/common` | [Common run](#common-run) without MP2 names, then one run for coupled cluster | D, F |
| `apps/cc_gradient` | [`mahoqc-cc-gradient`](#program) | E |

Dependencies go one way. `cc` depends on `core`, `linalg`, `scf`, `symmetry`, `posthf` as today and from part E on `rdm`, which `posthf` uses already; the list in the [test of the module boundaries](../../modules/cc/tests/check_module_boundaries.py) and the sentence in the [M9 design](cc.md#modules) change with that part. `cc` knows neither `response_gradient` nor `scf_gradient`, and neither knows `cc`. The parts meet in `apps/common`, as in M10.

New headers in `mahoqc/cc/`: `multipliers.hpp`, `densities.hpp` (B), `triples_gradient.hpp` (C), `gradient_reference.hpp`, `pair_weights.hpp`, `gradient_plan.hpp`, `gradient_checks.hpp` (D), `density_matrices.hpp` (E). Every function is a template over the four real scalar types. Complex types are refused at compile time by `RealScalar`.

<a id="backend"></a>
## Backend operations (part B)

`fock`, `block`, `pair_ladder` and `hole_slice` of [`ContractionBackend`](../../modules/cc/include/mahoqc/cc/contraction.hpp) stay as they are. What M11 needs from each was compared with the code:

| Need | Operation |
| --- | --- |
| Transposed ladder [`CCG-EQ-022`](../formulation/cc/ccsd-multipliers.md#ccg-eq-022) | `pair_ladder` **unchanged**: amplitudes $\lambda_{ij}$; `right_1`, `right_2` are $X$ over virtual columns, tag `particle`; `left_1`, `left_2` have $Y$ over occupied columns, tag `hole`, and $C$ over virtual ones, tag `particle`. The tag names the class of the free index and not what is mixed into it. Pairs as in M9: $i<j$ for equal spins, all for $\alpha\beta$, $i\ge j$ for the closed shell |
| A free AO row from a ladder, for $\Theta$ | `pair_ladder` **unchanged** with the unit matrix as `left_1.particles` and no hole column there |
| $\lambda_i^c$ times an integral [`CCG-EQ-025`](../formulation/cc/ccsd-multipliers.md#ccg-eq-025) | `block` **unchanged** with the hole column $\sum_cX_{\mu c}\lambda_i^c$ |
| $\Phi$ of [`CCG-EQ-035`](../formulation/cc/ccsd-multipliers.md#ccg-eq-035) | **New** operation `two_electron`: `fock` always adds $h$, and $\Phi=(h+\Phi)-h$ would lose digits for small matrices |
| Transpose of `block` [`CCG-EQ-033`](../formulation/cc/ccsd-multipliers.md#ccg-eq-033) | **New** operation `free_row` |

```cpp
// Phi of CCG-EQ-035 for any pair of matrices, not symmetric. The argument is given as fock takes its
// density: element (kappa, lambda) is B(lambda, kappa), lambda being the creation index.
void two_electron(View b_alpha, View b_beta, MatrixView<Scalar> phi_alpha, MatrixView<Scalar> phi_beta,
                  std::span<Scalar> workspace) const;          // workspace: fock_workspace()

template <typename Scalar> struct FreeRowRequest {
    Spin sigma, tau;                       // of (mu nu| and |lambda kappa)
    ColumnShape free;                      // p: number of columns of the result, and their class
    Coefficient<Scalar> nu, lambda, kappa; // C2, C3, C4 of CCG-EQ-033
    std::size_t outer;                     // 0 to 3 for p, q, r, s: a hole index
    // w(p; q, r, s) for one value of the outer index, the three others in this order, first fastest.
    // Called once for each value, ascending. Valid until the next call.
    std::function<std::span<const Scalar>(Index)> weight;
    bool three_particles = false;          // only for the weights of the triples
};
Index free_row_workspace(const FreeRowShape& shape) const; // columns and tags of p, q, r, s, and `outer`
void free_row(const FreeRowRequest<Scalar>& request, linalg::MatrixView<Scalar> result, // n by p, overwritten
              std::span<Scalar> workspace) const;
```

- *Tests in the base class,* before a backend is called, as for the others: AO dimension, tags, the outer index exists and is a `hole`, size of every slice and of the result, workspace; at most two `particle` tags among the four, three only with `three_particles`. A violation is `internal_error`. Empty shapes give zeros at once.
- *AO backend.* Outer index $h$ among $q,r,s$: the slice is carried to basis functions in the two other places, then multiplied with $\sum C_{\cdot h}(\mu\nu\vert\lambda\kappa)$, one product of $n^4$ and one of $n^3n_p$ for each $h$. Outer index $p$: the slice is carried to basis functions in all three places and multiplied with the tensor, $n^4$ for each $h$. By the symmetry of the real tensor one routine serves all places, as `transform_hole` does for `block`.
  Workspace at most $2n^3$ elements: $\max(n^3,\text{first half})$ plus the array of $n_pn^2$; the slice belongs to the caller. The exact number follows from the shape, as for `block`.
- The backend for tests does both by direct sums over its dense tensor, complex numbers included, and counts requests.
- `fock` and `two_electron` share one private routine with a switch for $h$. The bits of `fock` do not change.

<a id="reference"></a>
## Full reference (part D)

The response needs all retained orbitals, the frozen columns, $F^\sigma$ and $P^\sigma$ over functions and for ROHF $U^\sigma$ and the common orbitals. `cc::make_reference` has all of this at hand and drops it: its private struct `Final` holds $C^\sigma$ and $f^\sigma$ over all orbitals, and `posthf::semicanonical_spin` returns the rotation, which `cc` does not keep.

```cpp
template <RealScalar Real> struct GradientReference {
    ScfReference<Real> active;              // as make_reference returns it, bit for bit
    posthf::SpinReference<Real> full;       // all orbitals; no new type for the parts that follow
};
template <RealScalar Real> GradientReference<Real> make_gradient_reference(/* arguments of make_reference */);
```

Both functions call one private builder; the full data are moved out of it only here. Order, limits and texts of the checks are those of [M9](cc.md#reference), with `cc.frozen_core` as location. No number is computed twice.

| Member of `posthf::SpinReference` | From |
| --- | --- |
| `spins` | One set for RHF, two otherwise. `coefficients`, `energies`, `labels`, `fock` ($C^TFC$, all blocks as computed), `density` ($P^\sigma$ of the SCF; half of it for RHF), `fock_ao`, `occupied`, `frozen`, `active` (**occupied** columns only; `ScfReference::orbitals[s].active` also lists virtual ones), `rotation` for ROHF |
| `common` | ROHF: orbitals, labels and class counts of the SCF |
| `measured.gap`, `measured.orbital_gradient` | $g$ and the limit of the orbital gradient in effect. The other members of `measured` are values of MP2 and stay zero; nothing of M11 reads them |

`spin_summed` is true for RHF in **both** formulations. With `spin_orbital` the CC part makes alpha and beta matrices; $D^{(0)}$ and $\Theta$ are added before the response, which is that of RHF. The two spins are not made equal first.

<a id="multipliers"></a>
## Multipliers (part B)

```cpp
template <RealScalar Real> struct MultiplierOptions {
    Real residual;                 // tau_lambda, hartree
    Index max_iterations;          // at least 1; default of SolverOptions: 300 for MPFR, else 100
    Index diis_size = 8;           // 0 to 8, as for the amplitudes
    Index memory_limit;            // bytes
};
template <RealScalar Real> struct MultiplierIteration { Index iteration; Real residual; Index diis_pairs; };
template <RealScalar Real> struct Multipliers {
    Amplitudes<Real> lambda;       // of the last evaluation, in the form of the space
    std::vector<MultiplierIteration<Real>> history;
    Index planned_bytes = 0, peak_bytes = 0;
};
// One evaluation of eta at any amplitudes and multipliers: CCG-EQ-020, 021, 024 or CCG-EQ-030, 031.
template <RealScalar Real>
Amplitudes<Real> multiplier_residual(const ReferenceSpace<Real>&, const ContractionBackend<Real>&,
                                     const Amplitudes<Real>& t, const Amplitudes<Real>& lambda,
                                     const Amplitudes<Real>* source);
template <RealScalar Real>
Multipliers<Real> solve_multipliers(const ReferenceSpace<Real>&, const ContractionBackend<Real>&,
                                    const Amplitudes<Real>& t, const Amplitudes<Real>* source,
                                    const MultiplierOptions<Real>&, Index held_bytes);
```

*Source.* Null for CCSD. Otherwise it has the form of the space and is **added** to $\eta$ with factor one. For the closed shell it is the converted source [`CCG-EQ-058`](../formulation/cc/triples-gradient.md#ccg-eq-058); the [triples](#triples) hand over nothing else, so that a sum over the spins cannot reach this function. `held_bytes` is what waits beside this phase.

**Fixed during the iteration.** $t$ does not change, so every dressed quantity is made once. This is the main difference from the amplitudes:

| Kept array | Content | Order |
| --- | --- | --- |
| $X$, $Y$, $\tilde f$ with $\mathcal F$ | [`CC-EQ-004`](../formulation/cc/cc.md#cc-eq-004), [`CC-EQ-006`](../formulation/cc/cc.md#cc-eq-006), [`CC-EQ-013`](../formulation/cc/cc.md#cc-eq-013) or [`CC-EQ-021`](../formulation/cc/cc.md#cc-eq-021). $\tilde f_{ia}$, $\tilde f_{ka}$ stay beside $\mathcal F$, whose blocks are the two diagonal ones | As M9 |
| $(kc\vert ld)$ | Undressed | $(k,c,l,d)$ |
| $(ki\vert lc)^{\sim}$ | Serves $(ik\vert jb)$, $(ij\vert kc)$, $(ic\vert kj)$ and $(ka\vert lj)$ | $(k,i,l,c)$ |
| $\mathcal W$ | [`CC-EQ-014`](../formulation/cc/cc.md#cc-eq-014) or the bracket of [`CCG-EQ-030`](../formulation/cc/ccsd-multipliers.md#ccg-eq-030), from $(ki\vert lj)^{\sim}$ in place and the ladder | $(k,i,l,j)$ |
| $\overline{\mathcal M}$, $\overline{\mathcal N}$, $\overline{\mathcal L}$ | [`CCG-EQ-019`](../formulation/cc/ccsd-multipliers.md#ccg-eq-019), [`CCG-EQ-029`](../formulation/cc/ccsd-multipliers.md#ccg-eq-029), formed **in place** of the blocks $(jb\vert ck)^{\sim}$ and $(jk\vert cb)^{\sim}$. In spin blocks the equal-spin $(jk\vert cb)^{\sim}$ is subtracted into $\overline{\mathcal M}$ and released before anything of the iteration is allocated | $(j,b,c,k)$; $(j,k,c,b)$ |
| $\mathcal Q$ | $(ik\vert bl)^{\sim}+w\,Q_{kl}(i,b)$, one array, because [`CCG-EQ-024`](../formulation/cc/ccsd-multipliers.md#ccg-eq-024) and [`CCG-EQ-031`](../formulation/cc/ccsd-multipliers.md#ccg-eq-031) contain both with the same factor $\lambda$. $Q$ comes from one more ladder call with $t$ ($w=\tfrac12$ for equal spins, one otherwise) | $(i,k,b,l)$ |

M9 stores neither the ladder projections nor these intermediates. They are made anew here by the functions of M9's residual where these can be called; the residual itself is not touched.

**One evaluation,** in this order: $\eta\leftarrow$ integrals, plus source; $d$ [`CCG-EQ-015`](../formulation/cc/ccsd-multipliers.md#ccg-eq-015) or [`CCG-EQ-027`](../formulation/cc/ccsd-multipliers.md#ccg-eq-027); $\mathfrak R$, $\mathfrak S$ [`CCG-EQ-016`](../formulation/cc/ccsd-multipliers.md#ccg-eq-016) or [`CCG-EQ-028`](../formulation/cc/ccsd-multipliers.md#ccg-eq-028); $c_{klij}$; one `two_electron` with $XdY^T$ for $\hat f-\tilde f$; `block` for $\mathcal U$; the transposed ladder, whose consumer adds $\bar Q(a,b)$ to the doubles and both mixed projections to the singles; terms with $\mathcal F$, $\mathcal W$, rings; the products with $c_{klij}$ and $d$; `free_row` for the terms with $(ba\vert kc)^{\sim}$ and $(ka\vert bc)^{\sim}$; the remaining singles.
Equal-spin doubles are made for $a<b$, $i<j$ and copied, those of the closed shell for $(ai)\ge(bj)$, as in M9, so that $\eta$ and $\lambda$ have their symmetry **exactly**.

| Requests per evaluation | Closed shell | Spin blocks |
| --- | ---: | ---: |
| `pair_ladder` | 1 | 3 |
| `block` | 1 | 4 |
| `free_row`, two virtual indices | 2 | 8 |
| `two_electron` | 1 | 1 |

An evaluation thus costs one ladder, like that of the amplitudes, and fewer transformations of order $on^4$ (3 against 6, and 12 against 21).

**Iteration.** The private `History`, `norm`, `for_each_denominator`, `product` and `complete` of [`src/solver.hpp`](../../modules/cc/src/solver.hpp) are used as they are, with the two forms of the amplitudes. `iterate` is not: it needs an energy and stops only with a small change of it. A second loop stands beside it:

1. $\lambda^{(1)}=t$.
2. Evaluation $m$: $\eta(\lambda^{(m)})$, finite; $\lVert\eta\rVert$ in the product [`CCG-EQ-001`](../formulation/cc/cc-gradient-conventions.md#ccg-eq-001); a history row.
3. Stop if $\lVert\eta\rVert<\tau_\lambda$, also for $m=1$. The returned $\lambda$ is the one whose residual was measured.
4. If $m$ is `max_iterations`: `not_converged`, "CC multipliers did not converge after *m* evaluations: residual …". No densities.
5. Step $\delta\lambda=\eta/\Delta$ in the storage of $\eta$, DIIS with $(\lambda+\delta\lambda,\delta\lambda)$, every rejection rule of M9.

*Without an excitation* $\lambda$ and the history are empty, the residual is zero, no iteration is made and the backend is asked for nothing, whatever the memory limit, as in M9.

*Defaults.* $\tau_\lambda$: `default_residual(n_r)`, that is $\max(8e^{3/4},32\,e\,n_{\mathrm r})$ hartree, the function of M9. The owner accepted it on 2026-12-30 after the [measurements](../verification/cc-gradients.md#part-b-measured) of part B. In a gradient run a looser request does not loosen anything: $\tau_r$, $\tau_\lambda$ and the threshold of the energy change in effect, formed by the program before it calls the [common run](#cc-run), are the smaller ones of request and default, because $\Omega$ and $\eta$ enter the gradient in first order.
Convergence is a stopping rule and no accuracy. Near a singular Jacobian a small $\lVert\eta\rVert$ proves nothing, and nothing here detects another root.

*Forbidden multipliers.* `check_forbidden` is called with $\lambda$; its limit is that of the amplitudes with $\lVert\lambda\rVert$. Its text would speak of forbidden singles and doubles without saying of what, so a private argument adds "multipliers" to it; the texts for amplitudes stay.

<a id="densities"></a>
## Densities and $\Theta$ (part B; $\Theta$ of the triples part C)

```cpp
template <RealScalar Real> struct ConnectedBlocks {  // one set for the closed shell
    /* the first four rows of the table below */
    Index bytes() const;
};
template <RealScalar Real> struct CorrelatedDensities {
    bool spin_summed;                                // closed shell: sums over the spins
    std::vector<linalg::Matrix<Real>> correction;    // D(0) over the ACTIVE orbitals of each set, exactly symmetric
    std::vector<linalg::Matrix<Real>> theta;         // n by active orbitals
};
template <RealScalar Real> ConnectedBlocks<Real> connected_blocks(space, t, lambda);
template <RealScalar Real> CorrelatedDensities<Real>
correlated_densities(space, backend, t, lambda, blocks, const TriplesDerivative<Real>* triples, limit, held_bytes);
// Zero rows and columns for the frozen orbitals; the numbering of the full reference. For RHF in spin blocks
// the sum of both spins.
template <RealScalar Real> CorrelatedDensities<Real> over_all_orbitals(densities, const posthf::SpinReference<Real>&);
```

- $D^{(0)}$ is [`CCG-EQ-013`](../formulation/cc/ccsd-multipliers.md#ccg-eq-013) from [`CCG-EQ-026`](../formulation/cc/ccsd-multipliers.md#ccg-eq-026) or [`CCG-EQ-032`](../formulation/cc/ccsd-multipliers.md#ccg-eq-032), plus $D^{(\mathrm T)}$. Each pair of elements gets the middle of its values, so that the test of `response_gradient` for exact symmetry passes.
- $\bar\Gamma_{\mathrm c}$ over orbitals is **never** formed for a gradient. Its parts are the held blocks, the products of $X$, $Y$, $\mathsf t$ and $\bar d$, and $\lambda$ with $t$ for $c_{abcd}$.
- Blocks are stored with the symmetry that the exchange of the electrons asks for, **exactly**: $c^{\sigma\sigma}_{klij}$, $c^{\sigma\sigma}_{klcd}$ and the closed-shell ones get the middle of the two values. $\mathfrak R^{\sigma\sigma}$ is one stored number for both orders. The reason is the [loss of digits](mp2-gradients.md#exchanged-pairs) that M10 found in nearly dependent bases.

| Array | Index order, first fastest | Owner |
| --- | --- | --- |
| $\mathfrak R^{\sigma\tau}_{kc,bj}$ | $(k,c,b,j)$, all four ordered pairs of spins or one set | `ConnectedBlocks` |
| $\mathfrak S^{\sigma}_{kj,bc}$; closed shell $\mathfrak S_{kc,bj}$ | $(k,j,b,c)$; $(k,c,b,j)$ | The same |
| $c_{klij}$, $c_{klcd}$ | $(k,i,l,j)$, $(k,c,l,d)$, blocks $\alpha\alpha$, $\beta\beta$, $\alpha\beta$ or one | The same |
| $\mathcal G^{\sigma\tau}_{bd,ci}$ | Averaged: $(\{b\ge d\},c,i)$, the pair packed by columns of the lower triangle. Full: $(b,d,c,i)$ | `TriplesWeights` |
| $\mathcal H^{\sigma\tau}_{lj,ka}$ | Averaged: $(\{l\ge j\},k,a)$. Full: $(l,j,k,a)$ | The same |
| $\mathcal K^{\sigma\tau}_{jb,kc}$ | $(j,b,k,c)$, blocks $\alpha\alpha$, $\beta\beta$, $\alpha\beta$; $\mathcal K^{\beta\alpha}_{kc,jb}=\mathcal K^{\alpha\beta}_{jb,kc}$ | The same |

<a id="empty-blocks"></a>
*Empty blocks.* In a space without an excitation every coefficient $c$ is zero, but the usual shapes would still have $o^4$ and $o_\sigma^2v_\tau^2$ elements. `connected_blocks` returns there blocks in the right form, closed shell or spin blocks, whose arrays are all empty, and allocates nothing. Every step that reads blocks accepts them before its test of the shapes, and tests that the **space** has no excitation: empty blocks in any other space, that is a contribution left out, and blocks with elements in a space without one are `internal_error`.

$t$ and $\lambda$ stay with `Solution` and `Multipliers` and are borrowed by every later step, which reads and never changes them. A matrix has its row index first. `limit` and `held_bytes` are bytes: what a phase may use, and what other owners hold meanwhile, both of the [plan](#memory).

**$\Theta$,** [`CCG-EQ-036`](../formulation/cc/ccsd-multipliers.md#ccg-eq-036) or [`CCG-EQ-037`](../formulation/cc/ccsd-multipliers.md#ccg-eq-037). With $\hat c$ for the closed shell and with $c^{\sigma\tau}$ for every $\sigma\tau$ otherwise:

| Part | By |
| --- | --- |
| $\Theta'_{\mu a}$: $(q,r,s)=(b,i,j)$, $(k,c,j)$, $(k,j,c)$ | `free_row`, $C^{(2)}=Y_r$, $C^{(3)}=X_q$, $C^{(4)}=Y_s$ |
| $\Theta'_{\mu k}$: $(l,i,j)$, $(l,i,c)$, $(l,c,i)$, $(l,c,d)$, $(b,c,j)$, $(b,j,c)$ | The same |
| $\Theta''_{\mu i}$: $(p,q,s)=(a,b,j)$, $(k,l,j)$, $(k,l,c)$, $(a,k,c)$, $(k,a,c)$ | `free_row`, $C^{(2)}=X_p$, $C^{(3)}=X_q$, $C^{(4)}=Y_s$ |
| $\Theta''_{\mu c}$: $(k,b,j)$, $(b,k,j)$, $(k,l,i)$, $(k,l,d)$; $(a,k,d)$ and $(k,a,d)$ with the hole column $\sum_aX_{\mu a}\lambda_i^a$ | The same |
| $c_{abcd}$, and in $\Theta'$ the blocks with $c_{akcd}$ | Two ladders per spin pair with a free AO row, one of $t$ and one of $\lambda$; the consumer contracts with $\lambda$, $t$ and $\lambda_1$ |
| Products with $\mathsf t$ and $\bar d$ | `two_electron` for $v$ and for $\mathsf t$, two calls; $\Phi[B^T]=\Phi[B]^T$ for real orbitals gives the others |
| $\Theta^{(\mathrm T)}$, [`CCG-EQ-053`](../formulation/cc/triples-gradient.md#ccg-eq-053) | `free_row`, the hole of the weight as outer index; with $\mathcal G$ three virtual indices, one slice of $v^3$ unpacked at a time |

These are 20 requests of `free_row` for the closed shell and 8 more for the triples, once, about the cost of a few iterations. Spin blocks have up to four times as many.

<a id="part-b-clarified"></a>
**Clarified in implementation (part B):**

- *Backend.* `FreeRowShape` is the number and the tag of $p,q,r,s$, `outer` and `three_particles`, so that the plan of a workspace is refused for the same shapes as the request. The base class tests the size of a slice when the backend asks for it. In the complex form of the test backend $C^{(3)}$ is conjugated, as the creation place of `block`.
- *Source and triples* are parameters from which no type is deduced, so that `nullptr` can be written.
- *Memory.* The slices of $\Theta$ with three holes were missing in the step of the densities; the row above has $q\,o_{\max}$ and $o_{\max}^3$ now. With $o\le v$, as in all numbers below, nothing changes.
- *$c$ held in the phase of the densities* are four arrays, $\mathfrak R$, $\mathfrak S$, $c_{klij}$, $c_{klcd}$, in the first three rows of the table. $d$ is not among them: each phase makes it again, at the cost of a ring product.
- *Ladders of $\Theta$.* With a free AO row the exchanged pair does not follow from the sent one. For the closed shell the pairs $i\ge j$ are sent and then $i<j$, so that no request has more pairs than in the iteration: four ladders, for spin blocks eight. The requests of `free_row` are 20 and 80.
- *Forbidden multipliers.* `check_forbidden_multipliers` in `forbidden.hpp`; its errors speak of "singles multipliers" and "doubles multipliers".
- *Limits.* `connected_blocks` has no limit of its own: its arrays are in the plan of the densities, which the common run compares before. Without an excitation that phase is zero and nothing is allocated.

<a id="join"></a>
**Joined with part C (2026-12-30):** `correlated_densities` adds $D^{(\mathrm T)}$ and $\Theta^{(\mathrm T)}$ of a `TriplesDerivative`.

- *Null is CCSD.* For CCSD(T) the pointer is given in every space. The function cannot see whether $\lambda$ contains the source.
- *Two rules for "empty".* The blocks of CCSD are empty without an **excitation**, the weights without a **triple**. A space with excitations and no triple has full blocks, empty weights and a density of zeros; its result has the bits of CCSD. Empty weights in a space with a triple, and weights, a source or a density that is not zero in a space without one, are `internal_error`, also if there is no excitation at all.
- *Tested before anything is allocated:* form, numbers of orbitals, shape and exact symmetry of the density, exact symmetry of $\mathcal K$, finite numbers.
- *Memory.* Weights and $D^{(\mathrm T)}$ are charged, the weights beside the elements of `plan_densities` as $W_{\mathrm T}$. $\Theta^{(\mathrm T)}$ is made after all arrays of CCSD are released. The source is not read here; the common run releases it before by assigning amplitudes without orbitals, and a caller that keeps it counts it in `held_bytes`.

<a id="triples"></a>
## Triples (part C)

```cpp
enum class WeightStorage { averaged, full };         // averaged: gradient only
template <RealScalar Real> struct TriplesDerivative {
    Real correction, connected, singles, fock;       // E(T) of pass 1, which is reported, and its parts
    Real second_energy;                              // E(T) of pass 2
    std::array<Real, 4> energy_limits;               // of a difference, for E(T) and each of its three parts
    Amplitudes<Real> source;                         // as solve_multipliers takes it: CCG-EQ-050 or CCG-EQ-058
    std::vector<linalg::Matrix<Real>> density;       // D(T) over the active orbitals; spin sum for the closed shell
    TriplesWeights<Real> weights;                    // G, H, K of CCG-EQ-052 or CCG-EQ-056
    std::optional<Real> smallest_denominator;        // least |Delta|, hartree; empty without a triple
    Index planned_bytes, peak_bytes;
};
template <RealScalar Real> TriplesDerivative<Real>
triples_derivative(space, backend, const Amplitudes<Real>& t, WeightStorage, Index memory_limit, held_bytes,
                   const Real& limit_factor); // pass_limit_factor, 1, in every program
```

*Errors* of the functions of `cc`, as in M9: shapes and forms that do not fit, and options out of range, `internal_error`; a plan above the limit `invalid_input` at `cc.memory_mib`; numbers that are not finite `numerical_failure`; nothing partial is returned. The amplitudes need not solve anything, so that the function can be tested with any. Shapes and the denominators against $-3g$ come first, by the private `check_space` and `check_triples_denominators` of M9, then the plan of this phase. `check_triples` is not called: it plans the two phases of M9 and has their error text. `solve_with_triples` stays the function of `mahoqc-cc`; the gradient run calls `solve`, `check_forbidden` and this one.

**Integrals.** Before the passes $(bd\vert ck)^{\sigma\tau}$ is made with `hole_slice` for each hole and packed over $b\ge d$, each pair as the middle of its two values. This replaces the repeated slices of M9: $on^4$ in place of about $\tfrac16o^3n^4$. Because of the packing and of the order of sums $E_{(\mathrm T)}$ **agrees** with that of `mahoqc-cc` within the [limit](../verification/cc-gradients.md#part-c), not bit for bit.

**Pass 1, holes.** The loops of M9: closed shell $i\ge j\ge k$ without $i=j=k$; equal spins $i<j<k$; mixed $i<j$, all $k$ of the other spin. For each triple, over **all** particles:

1. Numerators $W$ or $w$, and the two parts of $U$ or $z$, by the private routines of M9; energy and its parts as M9 sums them, with $a<b<c$ or $a<b$ in spin blocks. The sums for the limit of pass 2 are kept.
2. In place: $t_3=W/\Delta$, $q=(W+U)/\Delta$, $y=t_3+q$; for the closed shell $r[t_3]$ and $r[y]$ [`CCG-EQ-054`](../formulation/cc/triples-gradient.md#ccg-eq-054). The three arrays of the numerators suffice: $q$ and $r[t_3]$ give $D_{ab}$; then $y$ replaces $q$ and $r[y]$ the place of $t_3$.
3. Contributions to $s$, $\mathcal G$, $\mathcal H$, $\mathcal K$, $D_{ab}$, $D_{ia}$.

*Counting.* [`CCG-EQ-050`](../formulation/cc/triples-gradient.md#ccg-eq-050) to [`CCG-EQ-056`](../formulation/cc/triples-gradient.md#ccg-eq-056) sum over all ordered holes. Each ordered triple is visited exactly once:

| Block | Orders of a stored triple | Weight |
| --- | --- | --- |
| Closed shell, three different holes | All six simultaneous permutations of $(i,a)$, $(j,b)$, $(k,c)$ | 1 |
| Closed shell, two equal holes | All six, each ordered triple twice | $\tfrac12$ |
| Equal spins | All six permutations of the holes with their sign | 1 |
| Mixed, $\sigma\sigma\bar\sigma$ | Both orders of $i,j$ with sign; the blocks $\sigma\bar\sigma\sigma$ and $\bar\sigma\sigma\sigma$ by [`CCG-EQ-049`](../formulation/cc/triples-gradient.md#ccg-eq-049) | 1 |

Particles are never restricted in step 3, also where the energy restricts them.

**Pass 2, particles.** Closed shell $a\ge b\ge c$ without $a=b=c$; equal spins $a<b<c$; mixed $a<b$, all $c$. For each triple of particles $W$ and $U$ for **all** holes, by products of $o^2\times v$ with $v\times o$ and $o^2\times o$ with $o\times o$; $t_3$, $q$; the **whole** block $D_{ij}$, diagonal included, with the counting table above read for particles. Pass 1 forms no part of $D_{ij}$. The energy is summed again and compared with that of pass 1:

$$\lvert E^{(2)}-E^{(1)}\rvert\le n\,e\sum\frac{g}{\lvert\Delta\rvert}\Bigl[a_X\,\overline W+\rho\,a_W\lvert X\rvert+\Bigl(1+\frac{\Lambda}{\lvert\Delta\rvert}\Bigr)\overline W\,\lvert X\rvert\Bigr],\qquad X=W+U .$$

The sum runs over the triples of the energy with their weights $g$. In spin blocks $\overline W=\lvert W\rvert$ and $\rho=1$. For the closed shell $W$, $U$ are $w$, $z$; $\overline W$ is $r[\lvert w\rvert]$ with the magnitudes 4, 1, 1, 2, 2, 2 of the coefficients in [`CCG-EQ-054`](../formulation/cc/triples-gradient.md#ccg-eq-054), and $\rho=12$ is their sum. $\Lambda$ is the sum of the magnitudes of the six levels. $a_W$ and $a_X=a_W+a_{\mathrm s}+a_f$ are bounds of a numerator with the magnitude of every factor, $M$ the largest integral that the passes read:

| | Closed shell | Spin blocks (largest count, three equal spins) |
| --- | --- | --- |
| $a_W$ in units of $M\bigl[\max_{ija}\sum_d\lvert t_{ij}^{ad}\rvert+\max_{iab}\sum_l\lvert t_{il}^{ab}\rvert\bigr]$ | 6 | 18 |
| $a_{\mathrm s}$ in units of $M\max\lvert t_i^a\rvert$ | 3 | 18 |
| $a_f$ in units of $\max\lvert f_{ia}\rvert\max\lvert t_{ij}^{ab}\rvert$ | 3 | 9 |

This is the product rule for $WX/\Delta$: errors $n\,e$ of both numerators relative to $a$, of the denominator relative to $\Lambda$ and of the product. The two errors of the numerators do **not** combine to $\lvert y\rvert=\lvert W+X\rvert/\lvert\Delta\rvert$: for $U=-2W$ this is zero, while the energy $-\sum gW^2/\Delta$ and its rounding are not. The same formula with $X=W$, $U_{\mathrm s}$ or $U_f$ and $a_X=a_W$, $a_{\mathrm s}$ or $a_f$ is the scale of that part of the energy.
Every size in this formula is carried as a number of the type with an exponent beside it, the $mB^e$ of the `RangeSum` of M9, and is rounded to the type only as the finished limit. Thus no intermediate number leaves the range; a limit that is itself not finite is refused like any other number. A larger difference is `numerical_failure`, unless it is below the smallest normal number, where the energies have an absolute error that the formula does not contain; the second energy is never reported as a result. No bound is claimed.

<a id="pass-factor"></a>
*Factor.* The owner decided on 2026-12-30 for the factor **1** in place of 64, after the [calibration](../verification/cc-gradients.md#part-d-calibration): the largest share of this limit in the molecules measured is then $2.0\cdot10^{-3}$, a margin of 490, and with 64 the check saw nothing in binary32 for the larger ones. It is `cc::pass_limit_factor`, in one place. The rounding budgets of the tests keep their 64.

| Multiply–adds, closed shell, leading | $n=24$, $o=5$ | $n=60$, $o=8$ | $n=100$, $o=10$ |
| --- | ---: | ---: | ---: |
| Energy alone, contractions | 3.0e7 | 5.7e9 | 9.2e10 |
| Both passes | 1.3e8 | 2.4e10 | 4.0e11 |

Pass 2 multiplies many small matrices and will run at fewer operations per second; part C measures it. The method does not change without a new decision.

*Sums.* $D^{(\mathrm T)}$, small and sensitive, is compensated for each element over the triples; $s$ and the weights are plain sums in loop order. No divisor but $\Delta$ occurs. A spin block without a possible triple is skipped in both passes, and without any triple the result is exactly zero and asks the backend for nothing.
*Range.* The energy keeps the range rule of M9. Elsewhere a lost product counts as zero, the [rule of M10](mp2.md#lost-products); a result that is not finite is refused.

<a id="triples-implemented"></a>
**Implemented on 2026-12-30, [reviewed and judged](../verification/cc-gradients.md#review-c)** (part C): [`triples_gradient.hpp`](../../modules/cc/include/mahoqc/cc/triples_gradient.hpp), [results](../verification/cc-gradients.md#part-c-results). Clarified there:

- *Shared with M9.* The traversals, denominators, numerators for a triple of holes and the sum of the energy moved from the source of the energy into the private [`triples_kernel.hpp`](../../modules/cc/src/triples_kernel.hpp) without a change of an operation. Pass 1 gives them slices unpacked from $(bd\vert ck)$ in place of those of the backend.
- *Repeated indices.* An element of $t_3$, $q$ with two equal particles, or holes, of one spin is set to zero: it is no triple, its numerator vanishes up to rounding only, and its $\Delta$ was not tested.
- *Limit* ([`triples_limit.hpp`](../../modules/cc/src/triples_limit.hpp)). One sum of $g\overline W/\lvert\Delta\rvert$, multiplied by $a_X$ at the end, and for each part one of $\lvert X\rvert$ times $g[\rho\,a_W+\overline W(\lvert\Delta\rvert+\Lambda)/\lvert\Delta\rvert]/\lvert\Delta\rvert$, the same factor for all four. The sums are compensated over blocks of 64 terms, because in binary32 a plain sum stops growing at the sizes of this design. A number that is not finite is refused before it enters a sum.
- *Exact symmetry.* The source has that of the amplitudes, and $\mathcal K$ of equal spins or of the closed shell that of the two electrons.
- *Without a triple* `source` has no element. The caller hands a null source to `solve_multipliers`.
- *Memory.* `held_bytes` is added to the plan and to the peak. The plan contains $t$ itself.
- *$\Theta^{(\mathrm T)}$* is `triples_theta(space, backend, weights)`, for either storage; a private overload takes the counter of `correlated_densities`. Weights without a block are accepted only if the space has no triple. Eight requests of `free_row` for each ordered pair of spins, eight for the closed shell.

<a id="response"></a>
## Response (part D)

`response_gradient::relaxed_densities` accepts an occupied–virtual block for ROHF and refuses one for RHF and UHF: `check_form` demands zeros between the spaces there. The test becomes that for ROHF: elements of a frozen orbital are zero, others may be anything finite. The interface gets one option, `ResponseOptions::as_given`, false by default: with it the threshold is used also above the default. The [common run](#cc-run) sets it, because its caller forms the threshold in effect; MP2 keeps the smaller one of request and default.

**Which path.** `Equation` looks once at the blocks of all sets. If **every** element is exactly zero, or the method is ROHF, the code of today runs unchanged. Otherwise RHF and UHF take the general form:

| Step | Today, and for a zero block | General form |
| --- | --- | --- |
| $D'_{mi}$ | [`RSP-EQ-003`](../formulation/gradients/orbital-response.md#rsp-eq-003) | [`RSP-EQ-028`](../formulation/gradients/orbital-response.md#rsp-eq-028): the numerator gets $2\sum_af_{am}D^{(0)}_{ai}$, the branch that ROHF has |
| $\mathbf y$ | [`RSP-EQ-004`](../formulation/gradients/orbital-response.md#rsp-eq-004), [`RSP-EQ-006`](../formulation/gradients/orbital-response.md#rsp-eq-006) | [`RSP-EQ-029`](../formulation/gradients/orbital-response.md#rsp-eq-029), [`RSP-EQ-030`](../formulation/gradients/orbital-response.md#rsp-eq-030): the commutator with the physical $f$ is subtracted, the branch of ROHF; the factor two of RHF is already in what `scf::two_electron_part` gives for a summed density |
| Matrix, preconditioner, solver | | The same |
| $D_{ai}$ | $z_{ai}$ | $D^{(0)}_{ai}+z_{ai}$ |
| Check of the antisymmetric part | [`RSP-EQ-111`](../derivations/gradients/orbital-response.md#rsp-eq-111) | [`RSP-EQ-129`](../derivations/gradients/orbital-response.md#rsp-eq-129) |

- A zero block is the case of MP2, so that M10 keeps its bits. In coupled cluster it occurs if symmetry or an empty space makes $t_1$, $\lambda_1$ and $D^{(\mathrm T)}_{ia}$ vanish. The two forms then differ in first order of the SCF residual only, and both are right within the order that the [formulation](../formulation/gradients/orbital-response.md#occupied-virtual-block) states.
- For coupled cluster the relation [`MPG-EQ-005`](../formulation/mp2/mp2-densities.md#mpg-eq-005) holds for the total $\Theta$ and $D^{(0)}$ only as $\Omega,\eta\to0$. `asymmetry_defect` is then of the size of these residuals and not of rounding. It is reported without a limit, as today.
- `energy_correction` stays $2\sum zf$ or $2\sum zg$ with $z$ alone. $\langle\lambda,\Omega\rangle$ is added by the [common run](#cc-run).
- ROHF needs no change at all: its singles are the block.

<a id="stream"></a>
## Weight over basis functions (part D)

`cc::PairWeights<Real>` has the interface of `posthf::PairDensity` (`empty`, `plan`, `shells`, `begin(M)`, `fill(N, block)`) and gives [`CCG-EQ-065`](../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-065) or [`CCG-EQ-066`](../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-066), the whole nonseparable weight; the amplitude term of MP2 does not occur. `scf_gradient::correlated_gradient` and `PairStream` take it as it is. Only the texts "The MP2 … term of the gradient is not finite" and "The MP2 net force …" get the method from a new member `CorrelationWeights::method`, default "MP2".

For the whole phase once: the half-transformed $\sum_aX_{\mu a}\lambda_{ij}^{ab}$ and $\sum_cC_{\nu c}t_{ij}^{cd}$ for all $\mu$ and $\nu$, for each ordered pair of spins (for the closed shell $2t-t'$ in place of $t$, which gives the same sum as $\tilde\lambda$ with $t$). Then for each first shell $\mathrm M$:

1. `begin`: $B^\tau_{\mu\nu;qs}$ for $\mu\in\mathrm M$, all $\nu$ up to $\mathrm M$ and all active $q,s$ of $\tau$: the triples first, then the blocks of CCSD, both assignments of $\mu,\nu$, one block and one assignment after the other through one scratch array.
   - *Triples.* Their weights belong to **bare** coefficients $C$ at all four places, [`CCG-EQ-052`](../formulation/cc/triples-gradient.md#ccg-eq-052). They are added to the empty array in both roles, as electron one and as electron two, each with $\tfrac12$. Because `fill` uses $X$ and $Y$ for the second electron, each matrix $B_{\mu\nu}$ of spin $\tau$ is then turned in place into that frame, with $C_{\lambda a}=X_{\lambda a}+\sum_it_i^aX_{\lambda i}$ and $C_{\kappa i}=Y_{\kappa i}-\sum_at_i^aY_{\kappa a}$: first $B_{is}\mathrel{+}=\sum_at_i^aB_{as}$ for all $s$, then $B_{qa}\mathrel{-}=\sum_iB_{qi}t_i^a$ for all $q$. Sources and targets are different elements, so that no array is needed; the cost is of fifth order.
   - *Scratch of the triples.* One function $\mu$ at a time. If the lone pair $c,i$ of $\mathcal G_{bd,ci}$ belongs to electron one, $c\to\mu$ leaves $\tfrac12v_\sigma(v_\sigma+1)o_\tau$ numbers and $i\to\mu$, for the other assignment, $\tfrac12v_\sigma(v_\sigma+1)v_\tau$; the [plan](#memory) contains both. $\mathcal H$ and $\mathcal K$ need less.
   - *CCSD.* The held blocks of $c$ with $X$ for the creation and $Y$ for the annihilation index of the first electron. The parts $c_{abcd}$, $c_{kbcd}$ and $c_{klci}$ are added directly from the two half-transformed arrays: the first of them also holds $X_{\mu i}\lambda_j^b$, which gives $c_{kbcd}$ in the same product. Its array with one transformed index would have $v_\sigma v_\tau^2$ numbers, more than $u$.
2. `fill`: for each $\mu\nu$ one transformation $\sum_{qs}X_{\lambda q}B_{\mu\nu;qs}Y_{\kappa s}$, plus the products of the matrices $C\mathsf tC^T$ and $C\bar dC^T$ over functions, then the average over $\lambda,\kappa$.

The exchange inside the last pair $\lambda\kappa$ is exact by construction, that inside the first pair up to the rounding of the sums, since its two assignments are added one after the other. That of the two pairs rests on the [exactly symmetric blocks](#densities), on $\lambda$ and $t$ with exact symmetry and on the two halves of the triples; it then holds up to the rounding of the sums, as in M10. The cost is of fifth order but for $c_{abcd}$, which costs $n^2o^2v^2$.

<a id="energies"></a>
## Energies (part D)

| Name | Value | Where |
| --- | --- | --- |
| $E_{\mathrm{raw}}$ | Reference plus CCSD, plus $E_{(\mathrm T)}$ of pass 1 | Reported as the energy of the model |
| $\langle\lambda,\Omega\rangle$ | $\Omega$ formed **again** by `cc::residual` from the returned $t$, after the multipliers | `energy_correction.amplitudes` |
| $2\sum zf$, ROHF $2\sum zg$ | By the response | `energy_correction.orbitals` |
| $E_{\mathrm{rc}}$ | Sum of the three, [`CCG-EQ-067`](../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-067) | Belongs to the gradient; compared along a path |

`cc::residual` returns $\Omega$ and the energy of the same amplitudes; its norm must be below $\tau_r$ again, otherwise `internal_error`. Nothing is added to the gradient for the residuals.

<a id="memory"></a>
## Memory plan

One limit, `cc.memory_mib`, for **each phase**. All phases are planned after the reference exists and before the first CC iteration, the output of order two included. `cc::plan_gradient(reference, model, order, shells, diis_size)` returns the bytes of every phase. The limit accepts or refuses; it changes no number. No disk. No other way is taken if it is too small: the error names the phase that needs most and its bytes. The size of an element is [`stored_bytes`](scalar-types.md#stored-size): 4, 8, 16, and 72 or 104 bytes for MPFR with 256 or 512 bits; the numbers of elements do not depend on the type.

*Counted:* arrays of rank three and four, amplitude sets, the DIIS history, and matrices in the row "matrices". *Not counted,* as in M9 and M10: the AO tensor, SCF data, matrices of the response, of the contraction and of the reference that is waiting, vectors, metadata, workspace of BLAS. Every counted array is made through the `Counter` of M9; one beyond the plan is `internal_error`.

Abbreviations, in elements. $S=x_\alpha^2+x_\beta^2+x_\alpha x_\beta$; $q$, $b$, $n_{\mathrm D}$ as in the [M9 plan](cc.md#memory); $\binom{\bar v}2=\tfrac12v(v+1)$; $\mathcal P$ the ordered pairs $\sigma\tau$ that occur in a block with a triple ($\sigma\sigma$ for $\sigma\sigma\sigma$; $\sigma\sigma$, $\sigma\bar\sigma$, $\bar\sigma\sigma$ for $\sigma\sigma\bar\sigma$).

| Symbol | Array | Closed shell | Spin blocks |
| --- | --- | --- | --- |
| $A$ | One set $t$, $\lambda$, $\eta$, $s$ or $\Omega$ | $x+x^2$ | $x_\alpha+x_\beta+S$ |
| $H_{\mathrm D}$ | History, for $n_{\mathrm D}\ge2$ | $2n_{\mathrm D}[x+\tfrac12x(x+1)]$ | $2n_{\mathrm D}[x_\alpha+x_\beta+\sum_s\tbinom{o_s}2\tbinom{v_s}2+x_\alpha x_\beta]$ |
| $I$ | $(kc\vert ld)$ | $x^2$ | $S$ |
| $J_3$ | $(ki\vert lc)$; $\mathcal Q$ has the same size | $o^3v$ | $\sum_{su}o_s^2x_u$ |
| $J_4$ | $\mathcal W$; $c_{klij}$ has the same size | $o^4$ | $o_\alpha^4+o_\beta^4+o_\alpha^2o_\beta^2$ |
| $R$ | Ring intermediates; $\mathfrak R$ with $\mathfrak S$ have the same size | $2x^2$ | $(x_\alpha+x_\beta)^2+\sum_so_s^2v_{\bar s}^2$ |
| $V$ | Packed $(bd\vert ck)$ | $\tfrac12v(v+1)x$ | $\sum_{\mathcal P}\tfrac12v_\sigma(v_\sigma+1)x_\tau$ |
| $W_{\mathrm T}$ | $\mathcal G+\mathcal H+\mathcal K$, averaged; zero for CCSD | $V+\tfrac12o(o+1)x+x^2$ | $V+\sum_{\mathcal P}\tfrac12o_\sigma(o_\sigma+1)x_\tau+S$ |
| | $\mathcal G+\mathcal H+\mathcal K$, full, with order two | $v^2x+o^2x+x^2$ | $\sum_{\mathcal P}(v_\sigma^2+o_\sigma^2)x_\tau+S$ |
| $\Gamma_{\mathrm h}$ | Held blocks of $c$: $\mathfrak R$, $\mathfrak S$, $c_{klij}$, $c_{klcd}$ | $R+J_4+x^2$ | $R+J_4+S$ |
| $N$ | Unit of "matrices" | $n^2$ | $2n^2$ |

| Phase | Held through the phase | Largest inner step |
| --- | --- | --- |
| **Amplitudes** | [M9](cc.md#memory), unchanged | |
| **Triples** | $10N+A+I+J_3+V$ | The larger of: making $V$, $\max v^2_\sigma v_\tau+2n^3$; passes, $W_{\mathrm T}+A+\max(P_1,P_2)$ |
| **Multipliers** | $14N+3A+[A]_{(\mathrm T)}+H_{\mathrm D}+I+R+2J_3+J_4+R+J_4+W_{\mathrm T}$: $t$, $\lambda$, $\eta$, source, history, integrals, rings, $\mathcal Q$, $\mathcal W$, $\mathfrak R$, $\mathfrak S$, $c_{klij}$ | $\max(q^2+2n^3,\ 2bn^2,\ 3q^2)$: `block` or `free_row` with its array; ladder; rings |
| **Residual check** | The M9 plan with $n_{\mathrm D}=0$, plus $A$ for $\lambda$, plus $W_{\mathrm T}$ | |
| **Densities** | $20N+2A+\Gamma_{\mathrm h}+W_{\mathrm T}$ | $\max(3q^2,\ 2bn^2,\ 2n^3+\max(q\,v_{\max},q\,o_{\max},o_{\max}^3,[\max(v_\sigma,o_\sigma)^2v_\tau]_{(\mathrm T)}))$ |
| **Response** | $2A+\Gamma_{\mathrm h}+W_{\mathrm T}$ | Matrices only |
| **Contraction** | $10N+2A+\Gamma_{\mathrm h}+W_{\mathrm T}$ | The larger of $2q^2$, the buffers of the dressed density that is made first, and $\mathcal S+\max_{\mathrm M}[s_{\mathrm M}k_{\mathrm M}\sum_\tau m_\tau^2+\max(s_{\mathrm M}\,u,\ u_{\mathrm T},\ s_{\mathrm M}\max_{\mathrm N\le\mathrm M}s_{\mathrm N}\,k_{\mathrm M}^2)]$ |
| **Order two** | The packed matrix $\mathsf L_2$ of [M10](mp2-gradients.md#density-memory) | The larger of: filling, $10N+2A+\Gamma_{\mathrm h}+W_{\mathrm T}+n^3+\hat o^2\hat v$; checks, $n^3+n_{\mathrm r}n^2$ |

- $P_1$, the arrays of M9 for one hole triple: $6v^3$ for the closed shell; otherwise the largest of $6v_s^3$ and $2v_s^3+2v_sv_u^2+3v_s^2v_u+\max(v_s^3,v_sv_u^2,v_s^2v_u)$ over the blocks with a triple. $P_2=4\hat o^3+\hat o^2\hat v+\hat o\hat v+\hat o^2$ with $\hat o=\max o_\sigma$, $\hat v=\max v_\sigma$.
- $[\max(v_\sigma,o_\sigma)^2v_\tau]_{(\mathrm T)}$, the largest over $\mathcal P$, is the largest slice of $\mathcal G$, $\mathcal H$, $\mathcal K$ for $\Theta^{(\mathrm T)}$: $o_\sigma^2v_\tau$ is that of $\mathcal H$ with the hole $k$ outside, and $o_\sigma v_\sigma v_\tau$ lies between the two squares. It is `triples_theta_slice` in the code. The three terms before it are the slices of CCSD; $o_\sigma^2v_\tau\le q\,o_{\max}$, so that only the particles of the triples can add to them. The tables below do not change, since they have more particles than holes.
- $\mathcal S$, the half-transformed arrays: $2no^2v$, or $2n[\sum_so_s^2v_s+o_\alpha o_\beta(v_\alpha+v_\beta)]$.
- $u=\max_{\sigma\tau}\max(v_\sigma x_\tau,o_\sigma v_\tau^2,v_\sigma o_\tau^2,o_\sigma x_\tau,o_\sigma o_\tau^2)$, the scratch of one block; $u_{\mathrm T}=\max_{\mathcal P}\tfrac12v_\sigma(v_\sigma+1)v_\tau$, that of $\mathcal G$ with its hole transformed first, zero for CCSD; $s_{\mathrm M}$ and $k_{\mathrm M}$ as in the [M10 plan](mp2-gradients.md#contraction-memory).
- *Making the multipliers ready* never needs more than the iteration: $\lambda$, $\eta$, $\mathfrak R$, $\mathfrak S$, $c_{klij}$ and the history do not exist then, and they are larger than the equal-spin $(jk\vert cb)$ blocks that exist only there.
- *Order of release.* The history and all blocks of the amplitudes before the triples; $V$ after pass 2; source, history, intermediates of the multipliers at the end of their phase. $\Gamma_{\mathrm h}$ is made in the phase of the densities. After the contraction everything but what order two needs is released; after the filling all that remains but the packed matrix.
- *Without an excitation* all phases are zero but, with order two, $\mathsf L_2$ and its checks: `connected_blocks` holds [nothing](#empty-blocks), and $\Omega$ is not formed again, because `cc::residual` has no such short way and would allocate its plan. *Without a triple* $V$, $W_{\mathrm T}$ and the phase of the triples are zero and no source exists.

**MiB, binary64,** $n_{\mathrm D}=8$, all electrons active, no dropped mode, largest shell of 5 functions, UHF with $o$ holes in both spins. These are values of the formulas, by a script that first reproduces all numbers of the [M9 table](cc.md#memory), the unequal spins included, and the 568.5 MiB of M10. They are not measurements.

| | RHF 24, 5 | 60, 8 | 100, 10 | UHF 24, 5 | 60, 8 | 100, 10 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Amplitudes (M9) | 1.40 | 25.68 | 119.12 | 3.73 | 70.05 | 326.84 |
| *CCSD:* multipliers | 1.51 | 26.68 | 123.09 | 3.78 | 69.20 | 320.98 |
| Residual check | 0.90 | 16.36 | 75.70 | 2.40 | 43.72 | 202.30 |
| Densities | 0.66 | 11.15 | 51.05 | 1.45 | 24.97 | 114.54 |
| Response | 0.35 | 6.64 | 30.99 | 1.05 | 19.91 | 92.95 |
| Contraction | 1.21 | 19.03 | 86.72 | 3.00 | 49.95 | 228.79 |
| **CCSD, largest** | **1.51** | **26.68** | **123.09** | **3.78** | **70.05** | **326.84** |
| *CCSD(T):* triples | 0.94 | 21.06 | 116.17 | 2.55 | 61.25 | 349.41 |
| Multipliers | 1.80 | 33.81 | 163.96 | 4.78 | 95.07 | 472.06 |
| Residual check | 1.12 | 22.17 | 110.38 | 3.20 | 65.64 | 334.82 |
| Densities | 0.92 | 17.37 | 88.01 | 2.29 | 47.29 | 249.35 |
| Response | 0.57 | 12.45 | 65.66 | 1.85 | 41.82 | 225.48 |
| Contraction | 1.42 | 24.83 | 121.40 | 3.80 | 71.86 | 361.32 |
| **CCSD(T), largest** | **1.80** | **33.81** | **163.96** | **4.78** | **95.07** | **472.06** |
| *Order two:* CCSD | 2.35 | 81.96 | 607.93 | 3.10 | 95.50 | 670.66 |
| CCSD(T) | 2.70 | 92.06 | 670.42 | 4.42 | 134.60 | 914.42 |
| Multipliers then, CCSD(T), full weights | 1.93 | 38.11 | 191.77 | 5.31 | 112.26 | 583.29 |

Forces of an open shell with 100 functions and 10 holes in each spin fit into the default limit of 512 MiB; the estimate of the preparation, 539 MiB, had more arrays. Matrices of order two at this size do not fit for any reference. Exact bytes, for the tests of the planner, spin blocks, CCSD(T), order two, binary64, last shell of 5 functions, no frozen orbital:

| $n$, $o_\alpha$, $o_\beta$ | Triples | Multipliers | Residual check | Densities | Response | Contraction | Order two |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 60, 9, 7 | 82357024 | 118090424 | 88190816 | 68461600 | 61848904 | 93464944 | 141119008 |
| 24, 5, 4 | 3061880 | 4901520 | 3497824 | 2713360 | 2243856 | 4161936 | 4391632 |
| 24, 2, 0 | 0 | 537760 | 476704 | 495936 | 81216 | 1428288 | 2225760 |

<a id="order-one"></a>
## Density matrices of order one (part E)

`posthf::Mp2DensityMatrices` holds two things: functions that read only the reference, the integrals and the overlap reduction (`rotate_density`, `density_one`, `relax`, `occupations`, `check_occupations`, the trace check, the energy check of order two), and those that read MP2 amplitudes. The first group becomes the base class `posthf::EnergyDensityMatrices`, with neutral names for its records (`DensityCheck`, `Occupations`, `DensityKind`); today's names remain as aliases, and no arithmetic moves. `cc` derives a class `CcDensityMatrices` from the same base.

*Frame, container, layout:* as in [M10](mp2-gradients.md#density-matrices). All matrices refer to the orbitals that the run writes; for ROHF they are turned to the common ones. Unrelaxed is $D^{(0)}$, relaxed the $D$ of the response, [`CCG-EQ-061`](../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-061).

<a id="checks"></a>
**Checks** in every run, with the records and the rule of M10 (magnitude, finite, fails if greater):

| `check` | Value | Limit |
| --- | --- | --- |
| `trace` | $\lvert\sum D^\sigma_{\mu\nu}S_{\mu\nu}\rvert$, both $D$ | As M10 |
| `energy_one` | $\lvert\sum D^{(0)}f+\tfrac14\sum_p(C^T\Theta)_{pp}-(E_{\mathrm{raw}}-E_{\mathrm{ref}})-\langle\lambda,\Omega\rangle\rvert$, spins summed; relaxed: with $D$, and minus $2\sum zf$ | $64ne\bigl[\sum\lvert D\rvert\lvert f\rvert+\tfrac14\sum_{\mu p}\lvert C_{\mu p}\rvert\lvert\Theta_{\mu p}\rvert\bigr]+\theta_0(1+\lVert t\rVert_1)(\lVert t\rVert_1+\lVert\lambda\rVert_1)+\sum\lvert D\rvert\lvert f-\epsilon\rvert$, the last sum inside the spaces |
| `occupations` | As M10 | As M10 |
| `partial_trace`, `energy_two`, with order two | Difference from [`CCG-EQ-070`](../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-070); from $E_{\mathrm{raw}}+\langle\lambda,\Omega\rangle$ or $E_{\mathrm{rc}}$, [`CCG-EQ-062`](../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-062) | As M10, with the limit of `energy_one` above |

$\theta_0$ is that of the [M10 checks](mp2-gradients.md#density-checks), and $\lVert\cdot\rVert_1$ sums magnitudes over the unique amplitudes. `energy_one` is [`CCG-EQ-062`](../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-062) with $\sum_{PQRS}\langle PQ\Vert RS\rangle\Gamma_{\mathrm c}=\sum_P\Theta_{PP}$: an identity for **any** amplitudes and multipliers. It connects energy, $D^{(0)}$ and $\Theta$ of both models in every run at almost no cost. It does **not** test whether $\lambda$ or the source of the triples is right, because it holds for every $\lambda$; that rests on the residual $\eta$ and on the tests of the library. The limits are proposals of rounding and are calibrated in parts D and E; a limit is never widened to let a run pass. `theta_trace` of M10 has no counterpart. The elements of $D^{(0)}$ between inequivalent species are reported without a limit; $t$ and $\lambda$ have their own check.

<a id="order-two"></a>
## Matrix of order two (part E)

$n\wedge n+D\wedge n+n\wedge D$ is the code of M10 without its amplitudes. $\Gamma_{\mathrm c}$ is added to the packed matrix without ever being stored as a whole, and then the relaxed matrix follows by `relax` [`MPG-EQ-018`](../formulation/mp2/mp2-density-matrices.md#mpg-eq-018), which uses only $D$.

For each spin block and each annihilation orbital $r$ of the frame:

1. All blocks of $c$ contracted over their first annihilation index with the column $\hat Y_{r\cdot}$, $\hat Y=UY$ ($U$ the identity but for ROHF): at most $n^3$ numbers, and $\sum_ct_{ij}^{cd}\hat Y_{rc}$ in place of $c_{abcd}$.
2. For each $s$ (equal spins: $s>r$): the matrix over both creation indices, $c_{abcd}$ from the array of $t$ with $\lambda$; then $\hat X(\cdots)\hat X^T$ and the products with $\mathsf t$ and $\bar d$ in the frame.
3. **Half** of each number goes to its place $(pq,rs)$ and half to $(rs,pq)$, which is the symmetrization [`CCG-EQ-013`](../formulation/cc/ccsd-multipliers.md#ccg-eq-013) in packed storage; a diagonal place gets both.
4. The same for the full weights of the triples with $U$ alone, from [`CCG-EQ-052`](../formulation/cc/triples-gradient.md#ccg-eq-052) or [`CCG-EQ-069`](../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-069).

*Closed shell:* only $\alpha\beta$ is filled, from the bare $\lambda$, $t$ and $c$ of [`CCG-EQ-028`](../formulation/cc/ccsd-multipliers.md#ccg-eq-028) and the left column of [`CCG-EQ-069`](../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-069); $\Gamma^{\alpha\alpha}_{pq,rs}=\Gamma^{\alpha\beta}_{pq,rs}-\Gamma^{\alpha\beta}_{pq,sr}$ for the connected part, $\beta\beta$ equal to it. No element of a frozen orbital occurs in $C^\sigma$; in the common orbitals of ROHF it can.
Averaged weights must not reach this code: `TriplesWeights` carries its `WeightStorage`, and `averaged` is `internal_error` here. The cost is $n^5$ plus $n^2o^2v^2$.

<a id="part-e-clarified"></a>
**Clarified in implementation (part E):**

- *Files.* [`density_matrices.hpp`](../../modules/cc/include/mahoqc/cc/density_matrices.hpp) of `cc` with the energies that the checks need, which part D had in `gradient_checks.hpp`; the neutral class `EnergyDensityMatrices` in [`density_matrices.hpp`](../../modules/posthf/include/mahoqc/posthf/density_matrices.hpp) of `posthf`. `require_checks` takes the method for the text, "CC density check …"; "MP2" is the default.
- *Order of the sums.* $\Gamma_{\mathrm c}$ is added to a matrix of zeros and $n\wedge n+D\wedge n+n\wedge D$ comes last, so that the equal spins of the closed shell follow from the connected part of $\alpha\beta$ alone, and the halves of step 3 are not added to numbers of the size one.
- *Step 4* gives each weight to one of the two places of a pair of places, so that it enters with twice the element of [`CCG-EQ-045`](../formulation/cc/triples-gradient.md#ccg-eq-045): $\mathcal G$, $\mathcal H$, $2\mathcal K$, and twice the left column of [`CCG-EQ-069`](../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-069).
- *$d$ without ring buffers.* `dressed_density` of part B needs two arrays of $q^2$, more than $n^3+\hat o^2\hat v$ for a spin with many pairs. The filling takes the blocks of $d$ with two holes and two particles from traces of the held $\mathfrak R$ and $\mathfrak S$ in place of a term in the [plan](#memory), whose numbers stay: with [`CCG-EQ-015`](../formulation/cc/ccsd-multipliers.md#ccg-eq-015) and [`CCG-EQ-016`](../formulation/cc/ccsd-multipliers.md#ccg-eq-016), $d^{\sigma}_{bc}=\tfrac12\sum_k(\mathfrak R^{\sigma\sigma}_{kc,bk}+\mathfrak S^{\bar\sigma}_{kk,bc})$ and $d^{\sigma}_{kj}=-\tfrac12\sum_b(\mathfrak R^{\sigma\sigma}_{kb,bj}+\mathfrak S^{\sigma}_{kj,bb})$; for the closed shell $\tfrac12\mathfrak R+\mathfrak S$ of [`CCG-EQ-028`](../formulation/cc/ccsd-multipliers.md#ccg-eq-028) takes the place of both terms.
- *Partial traces.* The right side of [`CCG-EQ-070`](../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-070) needs $D^{(\mathrm T)}$. The run keeps it over all orbitals in the member for order two, one matrix for each set. The limit has the magnitude of $D^{(\mathrm T)}+D-D^{(0)}$ besides that of M10.
- *Limit.* `cc_order_two` gives the planned bytes of its phase as the limit, which the run has compared with that of the user.
- *Shared by both programs.* What `mahoqc-mp2-gradient` and `mahoqc-cc-gradient` read and print alike moved to [`correlated_report.hpp`](../../apps/common/correlated_report.hpp) and [`density_files.hpp`](../../apps/common/density_files.hpp), and the section `cc` with `results.cc` to [`cc_input.hpp`](../../apps/common/cc_input.hpp) and [`cc_report.hpp`](../../apps/common/cc_report.hpp).
- *Thresholds in effect.* The program forms all four, the default of `cc_residual` and `cc_multipliers` after the SCF; `thresholds` has the values in effect and `input` the request.
- *Order of the warnings:* the SCF, the spin of the reference, the gradient, the stability, the response, and last that no check identifies the solution.

<a id="common-run"></a>
## Common run (part D)

What is general in `mp2_gradient.hpp` moves to `apps/common/correlated_run.hpp` with neutral names: the point of a run (today `Mp2GradientPoint`), the view of a `posthf::SpinReference` for the response, `shell_ranges`, the comparison of two overlap reductions, the filling of `CorrelationWeights` and the call of `correlated_gradient` for any stream. Names of M10 stay as aliases; error texts take the word for the method as an argument with "MP2" where it stood. Part F does the same with `mp2_path.hpp` and `mp2_path_program.hpp`. The first commit of each step moves code only and shows equal outputs of the three programs over all regression and sample inputs.

<a id="cc-run"></a>
`cc_gradient_run(point, options, planned)` in `apps/common/cc_gradient.hpp` depends on nothing of the SCF driver. Order, and with it the order of errors:

1. One method for determinant and options; formulation; range of the core.
2. `make_gradient_reference`; the reduction against that of the SCF.
3. Denominators of singles, doubles and, for CCSD(T), triples, by the private functions of M9 that `check_triples` calls, without its plan; then the plan of all phases, `plan_gradient`, against the limit; then `planned`, the place for the checks of a path.
4. `solve`; `check_forbidden(t)`.
5. CCSD(T): `triples_derivative`, with the comparison of its two energies.
6. `solve_multipliers`; `check_forbidden(λ)`.
7. $\Omega$ again and $\langle\lambda,\Omega\rangle$; without an excitation both are zero and `cc::residual` is not called.
8. `connected_blocks`, `correlated_densities`, also without an excitation, where the blocks are [empty](#empty-blocks); checks of the unrelaxed matrix.
9. Response; $E_{\mathrm{rc}}$; checks of the relaxed matrix, occupations of both.
10. Contraction. With order one $\lambda$, $t$ and all blocks are then released.

The result has two parts:

- *Always:* the reference; energies and their parts; histories, last residuals and norms of $t$ and $\lambda$; for the triples second energy, limit and smallest denominator; $D^{(0)}$, the relaxed $D$, records of the response, checks, occupations, `CorrelatedGradient`, both corrections, the plan.
- *Only if order two follows:* one optional member with $t$, $\lambda$, the held blocks and the full weights. It is empty after step 10 otherwise. No other member points into it.

The source, $D^{(\mathrm T)}$ and $\Theta$ are not returned; they are released as the [plan](#memory) says. `cc_order_two(point, run, use)` takes the optional member, empties it after the filling and has the contract of `mp2_order_two`.

*Two errors at once.* The list above decides, also between kinds of errors: energies of the two passes that disagree end the run in step 5, before a multiplier is calculated, although multipliers that do not converge are another kind. The thresholds and the factor of the pass limit are options of this function, used as they are given; programs and paths form the thresholds in effect and never change the factor. Tests and measurements call the function directly.

<a id="part-d-clarified"></a>
**Clarified in implementation (part D):**

- *Files.* [`gradient_reference.hpp`](../../modules/cc/include/mahoqc/cc/gradient_reference.hpp), [`pair_weights.hpp`](../../modules/cc/include/mahoqc/cc/pair_weights.hpp), [`gradient_plan.hpp`](../../modules/cc/include/mahoqc/cc/gradient_plan.hpp) and one header more than planned, [`gradient_checks.hpp`](../../modules/cc/include/mahoqc/cc/gradient_checks.hpp): the denominators of step 3, $\Omega$ formed again with $\langle\lambda,\Omega\rangle$, $\lVert\cdot\rVert_1$, and the records `trace` and `energy_one`. They need private parts of `cc`. The model is `cc::GradientModel`. [`correlated_run.hpp`](../../apps/common/correlated_run.hpp), [`cc_gradient.hpp`](../../apps/common/cc_gradient.hpp).
- *Hooks.* `posthf::Mp2DensityMatrices` got `check_trace`, `fock_sum` without amplitudes, and $\theta_0$; part E gives this half its neutral name. `CorrelationWeights` got `method` and `amplitude_residuals`.
- *Plan.* Making the dressed density needs $2q^2$ numbers before the half-transformed arrays exist. For a high spin with more holes than particles this is the largest step of the contraction; the [table](#memory) has the term now, and none of its numbers changes. $W_{\mathrm T}$ counts $\mathcal K$ with the size of the doubles also where a block of equal spins has no triple; `PairWeights` counts the weights as they are held, so that its own plan can be smaller than that of the run. A size that `Index` cannot hold is `unsupported`.
- *$\lVert\cdot\rVert_1$* runs over the unique **spin-orbital** amplitudes, so that both forms of a closed shell have the same limit.
- *Source of the triples.* The run gives it to `solve_multipliers` whenever the weights have an element, that is whenever the space has a triple. Nothing behind this step could see that it is missing; a [test](../verification/cc-gradients.md#part-d-results) does.
- *Options.* The limit is in bytes. Evaluations of the multipliers are an option of their own; the program sets both numbers from `cc.max_iterations`.
- *Without an excitation* the stream is empty, as without doubles in M10, and the gradient is that of Hartree–Fock bit for bit.

<a id="noise"></a>
**Noise of the gradient.** $\varepsilon_g=c_{\mathrm S}\tau_{\mathrm S}+c_{\mathrm R}\tau_{\mathrm R}+c_t\tau_r+c_\lambda\tau_\lambda$ in hartree/bohr with the thresholds in effect. $c_{\mathrm S}=2$ and $c_{\mathrm R}=5$ per bohr are those of M10. $c_t=c_\lambda=1$ per bohr by **owner decision** of 2026-12-30, after the [measurement](../verification/cc-gradients.md#part-d-noise) of part D: largest ratios 0.15 and 0.12 for ordinary molecules, 2.7 and 0.48 for N2 at 1.3 times its distance, there from an [excited determinant](../verification/cc-gradients.md#n2-determinant), for runs that reach the same solution. They are `amplitude_noise` and `multiplier_noise` in [`cc_path.hpp`](../../apps/common/cc_path.hpp), used on paths only. The gate of the covariance keeps $c_{\mathrm R}s_z$: the residuals of $t$ and $\lambda$ do not enter it, since the defect does not grow with them ([measured](../verification/cc-gradients.md#part-d-covariance)). The force and torque gates are those of M10; the torque gate gets $\lVert\Omega\rVert+\lVert\eta\rVert$ beside $r+s_z$ through a new member of `CorrelationWeights` that is zero by default, and, as there, it decides about a warning only.

<a id="program"></a>
## `mahoqc-cc-gradient` (part E)

The SCF of `mahoqc-scf`, then `cc_gradient_run`. JSON on standard output only, `--version`, input version 2 and output version 3; all additions are optional members.

| Key | Type, default | Allowed |
| --- | --- | --- |
| `system`, `basis`, `method`, `symmetry`, `numerics`, `output` | As `mahoqc-scf` | `rhf`, `uhf`, `rohf`; four real types; restart from `mahoqc-scf` or `mahoqc-scf-gradient` |
| `cc.model`, `cc.formulation`, `cc.frozen_core`, `cc.diis_size`, `cc.memory_mib` | As [`mahoqc-cc`](cc.md#executable-contract) | The limit counts for each phase |
| `cc.max_iterations` | As `mahoqc-cc` | Evaluations of the amplitudes, and of the multipliers, each |
| `cc_gradient.max_iterations` | Integer, 200 | At least 1; steps of the response |
| `cc_gradient.density.max_order` | Integer, 1 | 1 or 2 |
| `cc_gradient.density.write` | Array, empty | The six names of [M10](mp2-gradients.md#mp2-gradient-files); one of order two needs `max_order` 2 |
| `numerics.thresholds.cc_residual`, `cc_energy_change` | As `mahoqc-cc` | A larger request than the default does not loosen a run; the value in effect is printed |
| `numerics.thresholds.cc_multipliers` | Decimal, $\max(8e^{3/4},32\,e\,n_{\mathrm r})$ hartree | The same rule. The default is completed after the SCF, as that of `cc_residual` |
| `numerics.thresholds.cc_response` | Decimal, $8e^{3/4}$ hartree | The same rule |

That no request loosens one of these four was confirmed by the owner on 2026-12-31, with the consequence for [nearly dependent bases](../verification/cc-gradients.md#part-d-chain).

```json
{
  "schema": {"name": "mahoqc-input", "version": 2},
  "system": {"geometry": {"file": "water.xyz"}, "charge": 0, "multiplicity": 1},
  "basis": {"name": "sto-3g"},
  "method": {"name": "rhf"},
  "cc": {"model": "ccsd(t)", "frozen_core": 1},
  "cc_gradient": {"density": {"max_order": 2, "write": ["relaxed_mo"]}},
  "numerics": {"scalar_type": "binary64"}
}
```

`results`: the members of `mahoqc-scf`; `cc`, the member of `mahoqc-cc` with the same names (its `memory` holds the two phases that this program has too, `triples` with the bytes of the triples **here**); `geometry`, `gradient`, `gradient_terms` and `gradient_diagnostics` as `mahoqc-mp2-gradient`; `cc_gradient`:

| Member | Content, unit |
| --- | --- |
| `energy_correction` | `amplitudes`, `orbitals`, `total`, hartree |
| `corrected_energy` | $E_{\mathrm{rc}}$, hartree |
| `amplitude_residual` | $\lVert\Omega\rVert$ formed again, hartree |
| `multipliers` | `iterations`, `residual` (hartree), `history` (`iteration`, `residual`, `diis_pairs`), `singles_norm`, `doubles_norm`, `forbidden_singles`, `forbidden_doubles` (null without symmetry) |
| `triples` | Null for `ccsd`; `second_pass_difference` and its `limit` (hartree), `smallest_denominator` (magnitude, hartree; null without a triple) |
| `condition_residual`, `response` | As M10, `stability` always `"not_tested"` |
| `density` | As M10, without `species` records; `species_defect` is reported |
| `memory` | `phases` with `amplitudes`, `triples`, `multipliers`, `residual_check`, `densities`, `response`, `contraction`, `order_two`: planned bytes; `peak_bytes`, the largest; `limit_bytes` |

`thresholds` gets those of `mahoqc-cc`, then `gradient_symmetry`, `cc_multipliers`, `cc_multipliers_forbidden`, `cc_response`, `cc_response_resolution`, `cc_density`.

**Files** as in [M10](mp2-gradients.md#mp2-gradient-files), quantities `cc_rdm1_unrelaxed`, `cc_rdm1_relaxed`, `density_cc_relaxed_total` (`_alpha`, `_beta`), `density_cc_energy_weighted`, `cc_rdm2_unrelaxed`, `cc_rdm2_relaxed`. Publication, echo and replay are those of M10: all checks and all staging come before the first final name, and from then on only each file by itself is replaced as a whole, not the set. The output is no restart source.

**Warnings:** those of the SCF, of `mahoqc-cc` (spin of the reference), of the gradient, that stability was not tested (every run), and the two of the response. New, every run: "The coupled-cluster solution was reached from zero amplitudes; no check identifies it among several solutions."

**Errors,** exit status 1, no `results`, no new file:

The order between the steps is that of the [common run](#cc-run); this table is sorted by kind and gives no order.

| Steps | Condition | Kind and location |
| --- | --- | --- |
| Before the SCF | Input, in the order of `mahoqc-cc`; then `cc_gradient` with its keys; then `cc_multipliers`, `cc_response` | `invalid_input` at the key |
| SCF, 1, 2 | SCF, reference, gaps, core | As [M9](cc.md#failure-order), `cc.frozen_core` |
| 3 | Denominators | `numerical_failure`, null |
| 3 | Size not representable; plan above the limit: "CC *phase* phase needs *n* bytes and the limit is *m*" | `unsupported`; `invalid_input` at `cc.memory_mib` |
| 4, 6, 9 | Amplitudes, multipliers or response not converged | `not_converged`, null |
| 4 to 10 | Forbidden amplitudes (4) or multipliers (6); energies of the two passes (5); density checks (8, 9, order two); covariance (10); numbers that are not finite, where they arise | `numerical_failure`, null |
| After the run | Staging and publication of files | As M10 |

<a id="paths"></a>
## Optimization and frequencies (part F)

`method.correlation` in `mahoqc-optimize` and `mahoqc-frequencies` accepts `"ccsd"` and `"ccsd(t)"` besides `"none"` and `"mp2"`. The mechanism is that of [M10](mp2-gradients.md#paths): one function for evaluation 1 and all later ones, carried orbital sets, the exchange of frozen orbitals, one store for a run.

- *Keys.* With these values the sections `cc` and `cc_gradient` and the four thresholds are allowed, otherwise they are unknown keys as today; `mp2` and `mp2_gradient` are then unknown. `cc.model` is refused, `invalid_input` at `cc.model`: `method.correlation` names the model. `cc_gradient.density` is refused as `mp2_gradient.density` is.
- *Energies.* $E_{\mathrm{rc}}$ is compared, $E_{\mathrm{raw}}$ reported. The scale of the energy is $\lvert E_1\rvert+\lvert E_2\rvert+E_{\mathrm{nuc}}$ plus the magnitudes of the parts of the CCSD energy, of the three parts of the triples, of the terms of $\langle\lambda,\Omega\rangle$ and of $2zf$.
- *Start.* Amplitudes start from zero and multipliers from $t$ at **every** geometry, so that a point does not depend on another one.
- *Force floors.* $\varepsilon_g$ contains $\tau_r$ and $\tau_\lambda$, whose defaults need the number of retained orbitals. Today `mahoqc-optimize` reads `max_force` and `rms_force` and compares them with the noise **before** the SCF. With coupled cluster this comparison is made there with the first term of the defaults, and once more, with the echo completed, directly after the first SCF. The two differ only where $32\,e\,n_{\mathrm r}>8e^{3/4}$, in binary32 from 14 orbitals on.
- *Rows.* The columns of M10, and `ccsd_total`, `amplitude_iterations`, `amplitude_residual`, `multiplier_iterations`, `multiplier_residual`, and the norms of $t_1$, $t_2$, $\lambda_1$, $\lambda_2$. No number of them identifies a root; a jump to another solution is found only if the slope test of the optimizer or a gate of the frequencies sees it.
- *Memory.* Displaced points of the frequencies run without symmetry. The plans here know no species, so that the plan of evaluation 1 is that of all points.

<a id="part-f-clarified"></a>
**Clarified in implementation (part F):**

- *Files.* [`correlated_path.hpp`](../../apps/common/correlated_path.hpp) has the function of the path, the store, the rows and the sets for any method. A method is a class of static functions, `Mp2PathModel` in [`mp2_path.hpp`](../../apps/common/mp2_path.hpp) and `CcPathModel` in [`cc_path.hpp`](../../apps/common/cc_path.hpp): options, run, reference, $S$, what evaluation 1 tests for the later ones, additions to a row. Names of M10 stay as aliases, and error texts take the name of the method. The programs know a method through the class `PathProgram` of [`path_program.hpp`](../../apps/common/path_program.hpp) alone. Input and records of `cc_gradient` moved to [`cc_gradient_input.hpp`](../../apps/common/cc_gradient_input.hpp) and [`cc_gradient_report.hpp`](../../apps/common/cc_gradient_report.hpp).
- *Members.* Where M10 has `mp2` in a name these paths have `cc`: `iterations[].cc`, `final_cc`, `final_cc_gradient`, `reference.cc`, `reference.cc_gradient`, `displacements.cc`, `cc_total` ($E_{\mathrm{raw}}$ of the model) and `cc_corrected`.
- *Rows.* `energy_correction` is the sum of both corrections. `amplitude_residual` is the one formed again. The four norms are the object `norms`: `amplitude_singles`, `amplitude_doubles`, `multiplier_singles`, `multiplier_doubles`.
- *Displaced points* have no rows. `displacements.cc` has the members of M10 and before them the sums of both iterations, both largest residuals, and `max_norm_changes`, the largest change of each norm **from the reference**: a largest norm would not show a jump to a smaller one.
- *Echo.* `cc` stands in it without `model`, because the program would refuse its own echo. `cc.model` is refused after the unknown keys and before every other value of `cc`; "method.correlation names the model".
- *Thresholds.* `cc_residual` and `cc_energy_change` follow those of the SCF, since the reader of `cc` writes them, then those of M5, then the others in the order of `mahoqc-cc-gradient`.
- *Force floors.* Before the SCF the noise has the requests, capped by the first terms of the defaults; directly after it, before evaluation 1, the values in effect. The error of the second test is one of the input: it has no prefix of the evaluation. A default that was raised is written again, in `thresholds` and in the echo.
- *Warnings.* In the order of `mahoqc-cc-gradient`; the last one is for a path: "The coupled-cluster solution was reached from zero amplitudes at every evaluation; no check identifies it among several solutions or shows that all evaluations follow the same one." It is the same at every point and appears once.
- *$S$* takes the sum of the magnitudes of the terms of $\langle\lambda,\Omega\rangle$ from `cc::ResidualTerm`. `CcGradientOptions` with `max_order` 2 is refused, as in M10.
- *Texts of errors* are those of the common run after the prefix of the evaluation, "CC path: nonfinite scale of the energy", and the exchange of M10.

<a id="numerics"></a>
## Numerical strategy

- *Order of sums.* Fixed loops, one thread of our own; no batch, block size or order depends on the memory limit. Results repeat bit for bit under the conditions of the [runtime model](runtime-model.md#reproducibility).
- *Compensated:* energies and their parts, $\langle\lambda,\Omega\rangle$, $D^{(\mathrm T)}$ over the triples; Fock builds of the response as in the SCF of the run. *Plain:* everything else.
- *Symmetry before weight.* Every stored block has the symmetry under the exchange of the electrons exactly, from the start ([above](#densities)).
- *Two residuals* are formed from the numbers that are returned, that of $\lambda$ in its last evaluation, that of $t$ once more.
- *Divisors:* $\Delta$ of singles, doubles and triples, tested against $-g$, $-2g$, $-3g$ of the reference; $\epsilon_i-\epsilon_m$ at the core; those of the response solver. No difference of two active occupied or two virtual levels. $D^{(\mathrm T)}$ and the weights contain $1/\Delta^2$, so that a small gap between the spaces costs digits there before it does in the energy; the smallest $\lvert\Delta\rvert$ is printed.
- *binary32.* $\tau_r$ and $\tau_\lambda$ grow with $n_{\mathrm r}$ and reach $4\cdot10^{-4}$ hartree at 100 orbitals; with the constants of the [noise](#noise) the gradient can have an error of this order. The type runs for tests and small systems, the manual says so, and no gate is loosened for it.

<a id="refused"></a>
## What is refused

Complex orbitals (compile time) and complex scalar types (`unsupported`); `closed_shell` with UHF or ROHF; frozen virtual orbitals (no key); a core that splits a symmetry copy or has no gap; any plan above the limit; amplitudes, multipliers or a response that did not converge, without partial results; density matrices of order three and four, and any density key on a path; restart from an output of the CC programs; amplitude and multiplier files (none are written); a different frozen core at another geometry, as in M10.
Not refused but stated in the output: an unstable determinant, a nearly singular response, another CC root.

<a id="manual"></a>
## Manual pages

| Part | Page |
| --- | --- |
| B, C, D | None: no program changes for a user |
| E | New `mahoqc-cc-gradient.md`; [`README.md`](../manual/README.md), [`input-document.md`](../manual/input-document.md), [`outputs.md`](../manual/outputs.md), [`precision.md`](../manual/precision.md); a pointer in [`mahoqc-cc.md`](../manual/mahoqc-cc.md) |
| F | [`mahoqc-optimize.md`](../manual/mahoqc-optimize.md), [`mahoqc-frequencies.md`](../manual/mahoqc-frequencies.md); every page at closure |

The new page says besides keys, members and errors: which energy is differentiated and which one belongs to the gradient; the two meanings of relaxed and unrelaxed, with the [trace rule](../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-070) and where it is that of a state, though no pair is one: for CCSD without relaxation, and with it if no core is frozen; that thresholds are stopping rules and both residuals enter the forces in first order; that nothing identifies the root or tests stability; the memory table; that the energy of the triples agrees with `mahoqc-cc` within rounding and not in every bit; what binary32 gives.

<a id="parts"></a>
## Parts and hand-over

| Part | Gives | Ready when |
| --- | --- | --- |
| B | `free_row`, `two_electron`; `multiplier_residual`, `solve_multipliers`; `connected_blocks`, `correlated_densities` for CCSD; plan of these phases | [Plan B](../verification/cc-gradients.md#part-b) |
| C | `triples_derivative`, $\Theta^{(\mathrm T)}$; plan of its phase. Needs `free_row` for $\Theta$ only; until B exists its dense form in the test backend | [Plan C](../verification/cc-gradients.md#part-c) |
| D | `make_gradient_reference`, response with a block, `PairWeights`, `correlated_run.hpp`, `cc_gradient_run`, the whole plan, $c_t$, $c_\lambda$ | [Plan D](../verification/cc-gradients.md#part-d) |
| E | `CcDensityMatrices`, `cc_order_two`, `mahoqc-cc-gradient`, its page | [Plan E](../verification/cc-gradients.md#part-e) |
| F | Paths, regression cases, samples, published values, closure | [Plan F](../verification/cc-gradients.md#part-f) |

B and C touch different files but for `contraction.hpp`, both backends and `CMakeLists.txt`, which belong to B. The fixture has the sources, so that B can be tested for CCSD(T) without C, and C without B.

<a id="choices"></a>
**Choices without a literature source:** module boundaries, interfaces and names; the two backend operations; making the dressed intermediates once and in place; start, stopping rule and defaults of the multipliers; the counting and the two passes as loops (the formulation follows from the equations); the limit of the second energy; the rule for a zero block; the schedule of the stream and of the matrix of order two; all checks and limits; memory phases; names of keys and members.
