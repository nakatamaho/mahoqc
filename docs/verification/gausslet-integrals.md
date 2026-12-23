# Verification of G1: mapped basis, integrals and Coulomb sum

Plan of 2026-12-24 (reviewed 2026-12-24). Nothing has been measured with
production code. The ceilings below are proposed before any such measurement; once
accepted, a change needs a stated cause and a review.
[Notes](../notes/gausslet/g1-mapped-integrals-notes.md),
[derivations](../derivations/gausslet/mapped-integrals.md),
[formulation](../formulation/gausslet/mapped-integrals.md),
[design](../design/gausslet-integrals.md). The uniform line is covered by the
[G0 record](gausslet.md).

## Correctness questions

**Source fidelity.** A second reader compares the map, the Jacobian factor and the
diagonal rule with the [sources in the notes](../notes/gausslet/g1-mapped-integrals-notes.md#sources-read).
Three of them were read only as preprints; the published versions should be
compared when available.

**Mathematics.** A new program `tools/symbolic/verify_mapped_gausslet.py` (part A,
extended in later parts) checks with exact algebra:
[`GIN-EQ-101`](../derivations/gausslet/mapped-integrals.md#gin-eq-101) to
[`GIN-EQ-102`](../derivations/gausslet/mapped-integrals.md#gin-eq-102) for an undetermined
density; the cancellation in
[`GCM-EQ-106`](../derivations/gausslet/mapped-integrals.md#gcm-eq-106); the
separated equation behind [`GCM-EQ-103`](../derivations/gausslet/mapped-integrals.md#gcm-eq-103);
the geometric series of [`CGS-EQ-103`](../derivations/gausslet/mapped-integrals.md#cgs-eq-103)
and [`CGS-EQ-105`](../derivations/gausslet/mapped-integrals.md#cgs-eq-105); the
integral of [`GCM-EQ-108`](../derivations/gausslet/mapped-integrals.md#gcm-eq-108).
Inequalities are tested numerically on random admissible maps, and are labeled so.
The two-leg expansion behind the
[diagonal error](../derivations/gausslet/mapped-integrals.md#both-legs) is checked as a bilinear identity.

**Implementation.** By an independent checker, analytic cases and mutations, below.

## Independent checker

Two programs with `mpmath` read the exact dyadic inputs and outputs of C++ probes:
`tools/symbolic/map_gausslet.py` for the map (part A) and `tools/symbolic/integrate_gausslet.py`
for the sum (part B) and the integrals (from part C on). They must differ from production in derivation, not only in
precision:

| Quantity | Production | Checker |
| --- | --- | --- |
| Returned $x(u)$ and its radius | safeguarded Newton steps in the type of the evaluation | part A: own bracket and bisection of the forward map in high precision |
| $x(u)$ inside integrals | the same | not needed: integrates in $x$, where only $u(x)$ occurs |
| $\kappa$, $\kappa'$, $\kappa''$ | closed forms | high-precision numerical differentiation of $u(x)$ |
| Smooth integrals | equal steps in $u$ | Gauss–Legendre panels in $x$, breakpoints at sites, nuclei and midpoints between sites |
| $T$ | [`GIN-EQ-002`](../formulation/gausslet/mapped-integrals.md#gin-eq-002) | $\frac12\int\chi_i'\chi_j'\,\mathrm{d}x$ directly, and [`GIN-EQ-102`](../derivations/gausslet/mapped-integrals.md#gin-eq-102) |
| Sharp Gaussian factor | rule V | the same panels, refined at the center |
| $P$ | nested sums | sharp: the series [`GIN-EQ-106`](../derivations/gausslet/mapped-integrals.md#gin-eq-106) with its remainder; otherwise two-dimensional panels in $x+x'$ and $x-x'$ |
| Coulomb sum | closed form in `Real` | exact nodes in high precision, comparison with $1/r$ |

**Checker uncertainty.** The checker extends its range until the absolute amplitudes outside are
below one sixteenth of the allowed uncertainty. It halves the panels until two successive changes are below that value, and
repeats one case with shifted panels and with 64 more bits. The uncertainty is four times the largest of these changes
plus the tail. It is a convergence estimate, not a proof. A case whose uncertainty stays above one eighth of the
ceiling is **unresolved**, neither passed nor failed. For $P$ from the series, the series is used only
where its remainder is below that limit. Its leading term is the overlap of the **stored** functions.

**Common inputs.** The checker shares with production the amplitudes and the Gaussian width of the line, the definition of the
map and the request. An error there is invisible to it. The amplitudes were checked in
[G0](gausslet.md), with common inputs of those checks that G1 does not remove. The map is guarded by the analytic problems below.

## Error budget and ceilings

Shares of the pilot target, in mEh per closed-shell system (owner decision for the
first three rows; the division of the last is proposed):

| Source | Share | Controlled by |
| --- | --- | --- |
| Basis and box | 0.4 | $\gamma$, bank, $B$, $\ell$ |
| Diagonal rule | 0.4 | the same; measured in G2 and G3 |
| Everything else | 0.2 | Coulomb sum 0.01, integrals 0.01, line and transfer 0.01, SCF 0.01, reserve 0.16 |

<a id="attribution"></a>
**Attribution.** For each system the absolute error of each of the three shares **plus the uncertainty of its reference** must be within that
share. Errors of opposite sign are never added to pass a gate, and a total energy is not evidence for any share.

- *Basis and box:* the difference between the minimum in the finite space with the complete interaction, and an independent
  reference for the same physical problem. For one electron these are full one-body matrices.
- *Diagonal rule:* the interaction energies of the **same computed orbitals** with and without the replacement, both legs, Coulomb and
  exchange ([derivation](../derivations/gausslet/mapped-integrals.md#both-legs)). The change of the orbitals is
  either reported separately, or included by comparing the two self-consistent minima in the same space.
  The formula $\frac58Z$ belongs to the exact 1s function. Its difference from the value for a computed orbital mixes basis and
  diagonal error.
- *Rest:* the energy change when the sum tolerance and range, the integral steps, halo and window, and the transfer budget are
  refined one at a time. It includes the signed densities of the diagonal rule and the charge outside $R_{\max}$. The ceilings below for
  single elements do not prove the 0.01 mEh shares, because a division by weights and a sum over many elements come in between.

If no affordable independent reference exists for a share of a system, that share is recorded as **unresolved**, and no default is
promoted on it.

**Ceilings** for each compared element, as the difference from the checker plus the
checker's own uncertainty. They are relative to the [scale of the array](../design/gausslet-integrals.md#error-control), which is
set per exponent and has an absolute floor.

| Quantity | binary32 | binary64 | binary128, MPFR-256 (goal $2^{-80}$) |
| --- | --- | --- | --- |
| Evaluation part $\theta$ of the [returned position](#returned-position) | $2^{-49}$ (evaluated in binary64) | $2^{-49}$ | $2^{-100}$ |
| $u(x)$, $\kappa$, $\kappa'$, $\kappa''$, scaled as below | $2^{-20}$ | $2^{-49}$ | $2^{-100}$ |
| Raw overlap minus identity | $2^{-12}$ | $2^{-40}$ | $2^{-80}$ |
| $w$, $T$, $Q$ to $m=2$, $I$, $P$ | $2^{-12}$ | $2^{-40}$ | $2^{-80}$ |
| Asymmetry of $P$ | $2^{-12}$ | $2^{-40}$ | $2^{-80}$ |
| Coulomb sum beyond its proved bound (evaluation) | $2^{-16}$ | $2^{-44}$ | $2^{-80}$ |

The binary32 column refers to values prepared in binary64.

<a id="returned-position"></a>
**Returned position.** All quantities belong to the one [stored map](../design/gausslet-integrals.md#stored-map), and the checker evaluates them in high
precision. Let $x$ be the returned number in the output type, $t$ the target, $x_{\rm t}$ the exact root, and $A(x)$ one plus the sum of the
**absolute** terms of $u(x)$, offset included. Let $d$ be half the **larger** of the two distances from $x$ to its neighbors in
the output type, and $K$ the maximum of $\kappa$ on $[x-d,x+d]$. For $K$ the checker takes the sum of the maxima of the single terms, which is not
smaller. Accept if

- the residual $|u(x)-t|$ is at most $L=\theta A(x)+dK$, with $\theta$ from the table;
- the reported radius is at least $|x-x_{\rm t}|$, and at most $8L/\kappa(x)$, so that a uselessly large radius fails.

$\theta A$ is the evaluation error and accounts for cancellation at large offsets. $dK$ is the
effect of representing the result at all; no algorithm can avoid it. For binary32 the conversion is in $dK$, so
$\theta$ is that of the binary64 evaluation and the same error is not allowed twice.

*A correctly rounded result passes.* The root then lies between $x$ and a neighbor, not farther than half their distance, so
$|x-x_{\rm t}|\le d$. The residual is the integral of $\kappa$ between $x_{\rm t}$ and $x$, thus at most $dK\le L$. This holds for every map, type and target
in the range of the type, without any assumption on production.

*A wrong result fails.* Let $\kappa_{\min}$ be the minimum of $\kappa$ between $x_{\rm t}$ and $x$. The residual is at least
$\kappa_{\min}|x-x_{\rm t}|$, so every result with $|x-x_{\rm t}|>\theta A/\kappa_{\min}+dK/\kappa_{\min}$ fails. The first part is the stated evaluation error as a
distance. The second is half a spacing as long as $\kappa$ hardly changes over these distances, which holds in all cases below. The test
moves each correctly rounded result both ways by 1.01 times the first part plus two spacings; every one must be rejected.

A private check of this rule in high-precision arithmetic, with rounding to each type simulated and no production code, covered the maps
below except the close pair, with 56 to 141 targets each, in binary32, binary64, binary128 and MPFR-256. All correctly rounded results passed and all moved
ones failed. The largest ratio of residual to $L$ for a correctly rounded result was 0.999 in binary32 and 0.605 in binary64 (Shifted). Without the term
$dK$ up to 15 of 97 correctly rounded binary64 results of the Shifted case fail, site 1 (target $u=1$) among them. This confirms the criterion, not an implementation. In binary128 and MPFR
$\theta=2^{-100}$ is far above one spacing; the test is only that sharp there.

**Forward values.** The errors of $u$, $\kappa$, $\kappa'$ and $\kappa''$ are divided by $A(x)$ and by the bounds $m! \gamma^{-1}\sum_A\varrho_A^{-(m+1)}$ of
[`GCM-EQ-101`](../derivations/gausslet/mapped-integrals.md#gcm-eq-101) for $m=0$, 1, 2, with $1/\ell$ added for $m=0$. Without centers
the derivatives must be exactly zero. The points include unsymmetric ones, where neither derivative vanishes.

Each production estimate must be at least the observed error, or the observed
error must be below one eighth of the ceiling, where rounding dominates. These ceilings are trial goals for the geometries listed
here. A case that misses one is a failure to be explained, not a reason to change the number.

**Expected limits.** Expected from the mechanisms before running; none is proved as a law for every case:

- wide banks (W872, W660, Type I six) need a larger halo and may exceed the
  certified domain of their line; a refusal is then the correct result;
- polynomials in $x$ are not reproduced to the uniform accuracy. The defect is measured on a bounded
  interval and only as a diagnostic; no power of $\gamma$ is predicted;
- in the hydrogenic cusp model, energies converge about as the third power of
  the spacing at the nucleus, and more slowly for a bank of low order;
- in the same way the one-dimensional delta potential should converge about with the
  first power.

## Tests

**Analytic, one dimension.** Smallest eigenvalue of $T$ plus a full potential
matrix. Unless stated: W652, one stage, unit width, $u_0=0$ with a center at zero, so the center is on a site.

| Problem | Potential | Exact | Map | $B$ |
| --- | --- | --- | --- | --- |
| Harmonic oscillator | $\frac12x^2$ from the matrix of $x^2$ | $\frac12$, $\frac32$, $\frac52$ | $c=2$, $\ell=3$ | 9 |
| Soft Coulomb | $-1/\sqrt{x^2+2}$ | $-\frac12$ | $c=1.4$, $\ell=10$ | 25 |
| Delta | $-\delta(x)$, matrix $-\chi_i(0)\chi_j(0)$ | $-\frac12$ | $c=\gamma$, $\ell=10$ | 20 |

The function $(1+\sqrt{x^2+2})e^{-\sqrt{x^2+2}}$ solves the soft Coulomb problem
exactly, as substitution shows. Its potential comes from
[`CGS-EQ-001`](../formulation/gausslet/mapped-integrals.md#cgs-eq-001) with
$r^2=x^2+2$, $R_{\max}=30$, $\tau_{\max}=10^3$ and tolerance $10^{-10}$, so map, $T$, Gaussian factors and sum are tested together.
*Hydrogen* in three dimensions waits for the product basis of G2.

| Error, W652 | $\gamma=0.5$ | 0.35 | Accept |
| --- | --- | --- | --- |
| Harmonic oscillator, ground state | $7.1\times10^{-4}$ | $1.1\times10^{-4}$ | within a factor of two |
| Soft Coulomb | $3.3\times10^{-5}$ | $3.4\times10^{-6}$ | within a factor of two |
| Delta | 0.031 | 0.016 | within a factor of two |

These expectations come from private binary64 probes with their own quadrature and were seen before this
plan. The tests thus confirm reproducibility and are not blind predictions.

At a **fixed map** and for the same exact operator, added sites cannot raise the lowest eigenvalue. Computed values must obey this up to the sum of their
error estimates. They need not decrease strictly, and they approach the value of the complete map, which still has a resolution error at fixed $\gamma$.
For the soft Coulomb problem the operator is the Gaussian sum, whose bound at $r\ge\sqrt2$ is added before comparing with $-\frac12$.
No order is required between energies of different $\gamma$, $\ell$ or $c$.

**Convergence.** Sweep one parameter with the others at $\gamma=0.35$, $B$ and $\ell$ of the table:
$\gamma=0.7$, 0.5, 0.35, 0.25; margin times 0.4, 0.6, 0.8, 1; $\ell=3$, 10, 30; core size times 0.7, 1,
1.5; center on a site and at one quarter and one half. The change with the box is compared with the complete form bound
[`GCM-EQ-107`](../derivations/gausslet/mapped-integrals.md#gcm-eq-107), whose coefficients are computed. An exponential fit is a diagnostic.
A sweep stops being evidence where its changes fall below the error estimates.

**Maps.** All lengths in bohr, $\gamma_0=0.28$, $\ell=10$, $B=10$ unless stated:

| Case | Centers | Core sizes |
| --- | --- | --- |
| One | 0 | 0.07 |
| Two equal | $\pm0.7$ | 0.28 each |
| Two unequal | $-1.5$, 1.515 | 0.28/3, 0.28 |
| Three | $-2$, 0.3, 5 | 0.07, 0.28, 0.14 |
| Close | 0, $10^{-3}$ | 0.07 each |
| Far | $-20$, 0 | 0.07, 0.28 |
| Shifted | $10^3$, $10^3+1.4$ | 0.28 each |
| No center | explicit box $-6$ to 5 | none, $\ell=0.5$ |

Compare aligned sites with
[`GCM-EQ-003`](../formulation/gausslet/mapped-integrals.md#gcm-eq-003). For the unequal pair the longitudinal strength must agree with
that formula (about 0.2712) with the core sizes **unchanged**; the transverse strength stays 0.28. The close pair must be refused by alignment
and accepted without it. The site counts at $B=10$ must be 37 for one center with $c=0.14$, 43 for $c=0.07$, 66 and 76 for the two pairs along the
axis. Add cases with $u$ at a box end exactly an integer and one unit of rounding on each side.
The aligned centers must lie on their sites: $|u(X)-j|$ of the stored map is at most sixteen unit roundoffs of `Real` times $A(X)$.
The increase of $\gamma$ after a tie is tested against $3e\gamma_0/(n-R/\ell)$ plus one rounding to `Real` on pairs whose $t$ is an integer up to rounding.
The [returned position](#returned-position) is tested at all kept sites, at sites and quadrature nodes to the far end of the enlarged halo, at targets that are exact roots, at bracket ends,
next to nuclei and at large offsets. Site 1 of the shifted case (target $u=1$) is a test of its own.

*Integer decisions.* Every row of the [decision table](../design/gausslet-integrals.md#integer-decisions) is tested, on the decision function itself with given $t$ and $e$
where no map reaches the row. The checker computes the true $t$. The estimate $e$ must be at least the error of the computed $t$; an
*inside* result must equal the exact ceiling or floor; a *tie* must have $|t_{\rm true}-m|\le2e$ and keep $m$. The ends of the
box without centers, $-6$ and 5, are the exact sites $-12$ and 10. Move each end by one spacing of `Real` both ways:

| Type | End on the integer | Moved by one spacing | Moved by 1024 spacings |
| --- | --- | --- | --- |
| binary64, binary128, MPFR | tie, site kept | tie, site kept, **also** when the exact box excludes it | inside, exact result |
| binary32 (evaluated in binary64) | tie, site kept | inside, exact result: $-11$ or 9 when moved inward | inside, exact result |

The arithmetic at these ends is exact, but the estimate does not know that, so the neighbors are ties by convention. With centers
choose $u_0$ so that $u$ at the upper end is an integer up to rounding; there the status must follow from the recorded computed $t$ and $e$, and the verifier checks the true $t$
independently against the interval and, for a tie, against $2e$.

**Bounds of the map.** Random admissible maps with one to five centers from a fixed recorded seed.
[`GCM-EQ-103`](../derivations/gausslet/mapped-integrals.md#gcm-eq-103) is tested for
$0\le q<\frac12$ only.

**Exponents.** Cover every term of the sum for $Z=4$, the switch at $\sigma=1/5$ from both
sides, $\zeta$ from $10^{-6}$ to $10^{10}$, and centers on sites, at quarter and half sites, at half a quadrature step, at 3 bohr from the nucleus and outside
the kept range. The switch is also tested inside the inner integral of $P$.

**Tails.** For $w$, $Q$ to $m=2$, $T$, $I$ and $P$ separately: enlarge the halo by four and by twelve sites, and the window of rule V
by four and by twelve nodes. Both sums of $P$ are enlarged one at a time. The change must be within the production estimate.

**Invariants.** Translation and reflection of the whole geometry; scaling of all
lengths; symmetry; positive semidefinite $T$, $I$ and $P$ up to the estimated error; charge: a
constant potential makes
[`GCM-EQ-106`](../derivations/gausslet/mapped-integrals.md#gcm-eq-106) vanish; subsets of sites
give submatrices.

**Coulomb sum.** Test points and checks:

- Both signs of
  [`CGS-EQ-002`](../formulation/gausslet/mapped-integrals.md#cgs-eq-002) at 400 logarithmic
  distances from $1/(\sqrt2\tau_+)$ to $R_{\max}$, with the three errors listed apart.
- The **alias error alone**: in high precision, extend the ideal sum on both sides until the omitted parts are far below the alias
  bound. Sample 64 equally spaced phases of $\ln r$ over one period $h$. The largest relative error must be at most the bound and
  at least 0.99 of the leading alias amplitude computed from [`CGS-EQ-102`](../derivations/gausslet/mapped-integrals.md#cgs-eq-102).
  The finite, rounded sum need not reach any fraction of its bound.
- The integers $q_\pm$, the counts of the [design table](../design/gausslet-integrals.md#accuracy-goals), and $K=94$ for
  $R_{\max}=55$, $\tau_{\max}=4\times10^4$ and $10^{-10}$ per component; the last node at least $\tau_{\max}$ and below $e^h\tau_{\max}$.
- Beyond $R_{\max}$ to $10R_{\max}$ compare with [`CGS-EQ-103`](../derivations/gausslet/mapped-integrals.md#cgs-eq-103).
- The integral [`CGS-EQ-105`](../derivations/gausslet/mapped-integrals.md#cgs-eq-105) of the large nodes, and the
  energy bounds [`CGS-EQ-106`](../derivations/gausslet/mapped-integrals.md#cgs-eq-106) for a
  normalized 1s density at $Z=1$ and 4. In closed form the attraction to the charge $Z$ has the magnitude $Z^2$, the self-repulsion integral is
  $\frac58Z$ and the Hartree energy $\frac5{16}Z$. These test the formulas for one shell; they promise nothing for other densities.
- Each type is tested at goals that it can represent: $10^{-6}$ in all types, $10^{-10}$ from binary64, $10^{-25}$ in
  binary128 and MPFR. These are tested goals, not limits of what is accepted. Refusal is tested just below four times the unit roundoff of the type, and
  acceptance just above it. The counts of the design table at tighter tolerances are checked in sufficient precision by the
  checker, independently of what production supports in a type.
- Refusal of a nonpositive or nonfinite tolerance, $R_{\max}$ or $\tau_{\max}$, and of requests where only the merged term or only the rounded-up last
  node leaves the range of the type.

**Failure cases.** Each refusal of the [design](../design/gausslet-integrals.md#errors-and-determinism) has a test. Signed centers, offsets and site labels must be
accepted. Vanishing odd moments and factors far outside the box are tested against the absolute floor of their scale. A goal that needs
a second halving must raise the error and not return data.

## Mutations

| Mutation | Required failing check |
| --- | --- |
| Inverse map discards a root on a bracket end | residual and position at exact roots |
| Position radius from the computed residual only, or without the conversion to binary32 | radius against the checker's root |
| Density returns zero for both derivatives | differentiation of the forward map at unsymmetric points |
| Ceiling and floor without the estimate | box end without centers moved inward by one spacing, binary64 |
| Drop $\sqrt\kappa$, or use $\kappa$ | weights against panels; delta potential |
| Drop the term with $\kappa'$ in $T$, or its square | checker's direct $T$ |
| Core sizes recomputed after alignment | second nucleus on its site |
| Rounding instead of ceiling and floor for the sites | site counts, box-end cases |
| Rule chosen by the spacing at the nucleus | $P$ in the outer region |
| Rule V used at $\sigma=0.4$ off a nucleus | $I$ against panels |
| **Halo fixed at ten sites** | both $w$ **and** $P$ at $\zeta=10^{-3}$ in binary64, by the checker and by the enlargement check |
| Halo from the filter length instead of the amplitudes | raw overlap at $2^{-80}$ |
| Rule V window fixed at 25 nodes with $h_v=0.35$ | sharp $I$ in binary64; window enlargement |
| Independent step refinement disabled, $D^2$ alone | Gaussian centered at half a step |
| Even and odd sums without the double weight | definition of $D$ on a synthetic Gaussian with known sums |
| Merged term omitted, or with the exponent of its first node | sum at $R_{\max}$ |
| Step $h$ larger by 5 % | isolated alias error |
| $\tau_+$ one node too low | integral over the omitted nodes; last node against $\tau_{\max}$ |
| Weight replaced by its absolute value | a synthetic table with negated amplitudes, which has negative weights |
| Weight replaced by $\bar w/\sqrt\kappa$ | weights against panels at $\gamma=0.7$ |
| $P$ divided by weights | row of $P$ against the series |
| Narrowing through binary64 | bitwise comparison of a high-precision element |

No negative weight is known among the candidate cases probed, so they cannot be relied on to catch the lost sign. The synthetic table is a test
input of the integration kernel.

By rule U the raw overlap is $\eta\sum_pG_i(u_p)G_j(u_p)$. It contains neither $x(u_p)$ nor $\kappa$. It checks the line, the halo and the
step, and **not** the inverse map or the Jacobian factor. In the historical probe an overlap did reveal an inverse error; that is no property of this algorithm.

<a id="promotion"></a>
## Promotion of a default

**Status: limits frozen before part A by owner decision of 2026-12-24; no default exists.** The caller must name bank, width
and map explicitly. A default is considered only after the closed-shell tests of G3 and is again an owner decision.

**Definitions.** $\delta=1/\kappa$ at the nucleus. For one center with $Z=4$, $\gamma=0.28$, $c=0.07$ and $\ell=10$ it is
0.01956 bohr. The cusp coefficient is $C=\Delta E/[Z^2(Z\delta)^3]$, where $\Delta E$ is the error of the hydrogenic ground state at **this**
point with full one-body matrices, this bank and $B=10$. Values at other $Z$ or $\gamma$ are not substituted.

| Criterion | Limit | Meaning | Where measured |
| --- | --- | --- | --- |
| Locality: squared norm beyond 8 sites | at most $10^{-10}$ | screen for compactness; not a halo rule | G1 |
| Weights: smallest $w_j\sqrt\kappa/\bar w$ | at least 0.9 | safety check only; no candidate case probed is near it | G1 |
| Terms of the sum | at most 100 | cost; only for the binary64 pilot request $R_{\max}=55$, $\tau_{\max}=4\times10^4$, $10^{-10}$ per component, which needs 94; no cap for refinement or higher precision | G1 |
| Cusp coefficient $C$ | at most 0.020 | screen; two 1s electrons then use up to 0.3066 mEh | G2 |
| Doubling the margin; $\ell=3$ instead of 10 | at most 0.02 mEh each | screen, by absolute change | G2 |
| Functions for LiH | at most $1.5\times10^5$ | cost; only for the pilot geometry and settings, no cap for refinement | G2 |
| **Basis and box, complete** | sum of absolute parts and uncertainties at most 0.4 mEh | gate of the share | G2 for one electron, G3 for the systems |
| **Diagonal rule** | absolute error and uncertainty at most 0.4 mEh | gate of the share | G2 where a full comparison is affordable, G3 for the systems |
| **Rest** | absolute error and uncertainty at most 0.2 mEh | gate of the share | G3 |
| Smoothness: change of the energies from $\gamma=0.35$ to 0.28 | reported | diagnostic only | G3 |

The complete basis gate is a **sum**: cusp, margin, outer spacing, resolution of valence and bonding orbitals, and all remaining
residuals. At the caps of the screens, $0.3066+0.02+0.02$ mEh are used and 0.0534 mEh are left for the rest. This arithmetic does not prove the gate:
a parameter change is not an error, and the hydrogenic model contains no screening and no valence shell. An additional margin of 0.1 mEh for each of two screens
would already exceed the share.

Smoothness is no gate, because totals may hide opposite errors. If an error followed a pure sixth power of $\gamma$, the error left at 0.28 would be
$1/(1.25^6-1)=0.355$ times the observed change from 0.35. Whether that power holds is not known.

**What the probes show.** The numbers in the [notes](../notes/gausslet/g1-mapped-integrals-notes.md#drafting-checks) were known when these limits were
chosen, so the limits are not blind. The probes used other site ranges, windows and rules than this design. W872 fails the
locality screen by a wide margin. For W432 and W872 the probes contain a cusp comparison for hydrogen only; no statement at $Z=4$ follows from it. For W652 the probe
value at the defined point corresponds to $C\approx0.018$. The valence part of the basis share, the diagonal rule for the same
orbitals and the shares of Be and LiH have **not** been measured. No candidate has passed all rows.

**Candidate.** W652, one stage, unit width, $\gamma=0.28$, $c_A=\gamma_0/Z_A$, $\ell=10$ and
$B=10$ is the first candidate to test (owner decision of 2026-12-24). It is no default. A strength of 0.30 would be cheaper with less margin for Be.

**Stages.** G1 gives the one-dimensional screens. G2 adds the one-electron controls in the product basis and, for small bases, a comparison with the full
two-electron integrals. G2 needs no Hartree–Fock. G3 gives the closed-shell tests. A decision before G3 could therefore rest on limited diagnostics only
and would not validate closed-shell energies. All choices therefore stay explicit until the G3 tests exist (owner decision of 2026-12-24).
Data that are missing count as unresolved and never as passed.

<a id="parts"></a>
## Parts and acceptance

Each part has its own implementation, review, record and commit. Only its own tests and those
of changed existing code run; the whole suite runs at the end of G1.

- **A, map and sites.** `map.hpp`, the symbolic program, the map checker, map tests, all precisions.
  Accept: [returned positions and radii](#returned-position) against the checker's own root, density and both derivatives against
  differentiation of the forward map, bounds of
  [`GCM-EQ-101`](../derivations/gausslet/mapped-integrals.md#gcm-eq-101)–[`GCM-EQ-103`](../derivations/gausslet/mapped-integrals.md#gcm-eq-103)
  on random maps, alignment, integer decisions and site ranges, refusals, mutants of the inverse, the radius, the derivatives and the decisions.
- **B, Coulomb sum.** `coulomb_sum.hpp`, independent of A. Accept: bounds and counts in every
  precision at the goals of its type, isolated alias error, energies of the 1s density, sum mutants.
- **C, one-body integrals.** `mapped.hpp`, `one_body.hpp`, the integral checker. The **evaluation pilot comes first**: time per
  certified value of $G_0$ at general points and in the table, table size and memory, in each precision. Accept: ceilings,
  estimates, tails, invariants and the three analytic one-dimensional problems.
- **D, pair factors.** `pair.hpp`. The **cost pilot comes first**: count and time the evaluations of rule V, the mixture of both rules, the products and one retry
  for $n=9$, 21, 43 and 76 in binary64 and for $n=5$ and 9 in binary128 and
  MPFR-256. Stop for review if the extrapolated time for LiH in binary64 is above 5 minutes on one
  thread, or the high-precision test above 30 minutes. A shared interpolation table with its own
  error bound is a possible fallback, to be designed then. Accept: ceilings, asymmetry, series, tails and outer-region checks.
- **E, closure.** Bank comparison for W432, W652 and W872 on the G1 rows of the
  [promotion table](#promotion), full suites, exit review. Closure of G1 promotes nothing.

**Carried from G0.** A successful run on a second host and in CI is still missing for some G0 records; G1 states for each result where it ran. The
amendments for the G numbers are due before the first G regression, sample or executable; G1 adds none of these.

## Test time

These are targets; the pilots must confirm them.

- Default tests: binary64 with two centers, 9 to 15 sites and the exponents of a short sum; the
  other precisions with 5 sites and six exponents. Each test at most about 30 s in every
  configuration, measured per configuration.
- Label `long`: bank sweeps, parameter sweeps, the full checker grid, the sanitizer runs of $P$, and high-precision $P$; at most 30
  minutes and 2 GiB each. Slower grids are split into separate tests.
- Local runs use at most three threads in total, including those of BLAS and OpenMP and of all jobs at the same time.
- The checker's reference values for default tests are regenerated in the test
  when that takes less than ten seconds. Otherwise they are stored as exact dyadics with their uncertainty and the command that
  made them, produced independently of production.
- A build without MPFR tests binary32 and binary64 on stored [complete line data](../design/gausslet-integrals.md#without-mpfr).
