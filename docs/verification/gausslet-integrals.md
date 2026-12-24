# Verification of G1: mapped basis, integrals and Coulomb sum

Plan of 2026-12-24 (reviewed 2026-12-24). Parts A and B are measured, see their records
([A](#part-a-record), [B](#part-b-record)); the rest has not been measured with production code.
The ceilings below were proposed before any such measurement; once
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

*Unrounded position* (clarified in implementation (G1 part A)). The same rule is applied to the unrounded position and its radius in the type of the evaluation, with $d$, $K$ and $L$ formed for
that type. The rounded position must be exactly one rounding of the unrounded one, ties to even, with the gradual underflow of the IEEE types; no size of the value is exempt. Each
radius must also reach the [stated form](../design/gausslet-integrals.md#stored-map) $E/[\kappa(1-\gamma E)]$ with $E$ the evaluation estimate alone, reduced by $2^8\epsilon_{\rm p}$ for
roundings. This lower limit shows a lost estimate or a lost factor $1-\gamma\varrho$. Both radii remain tested estimates.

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
- The **signed alias error** of the stored sum at 16 phases from $R_{\max}/1000$ on, against the first two harmonics of
  [CGS-TR-001](../derivations/gausslet/mapped-integrals.md#cgs-eq-102); this detects nodes moved by a part of a step (clarified in implementation (G1 part B)).
- The **alias error alone**: in high precision, extend the ideal sum on both sides until the omitted parts are far below the alias
  bound. Sample 64 equally spaced phases of $\ln r$ over one period $h$. The largest relative error must be at most the requested tolerance (clarified in implementation (G1 part B)) and the bound, and
  at least 0.99 of the leading alias amplitude computed from [`CGS-EQ-102`](../derivations/gausslet/mapped-integrals.md#cgs-eq-102).
  The finite, rounded sum need not reach any fraction of its bound.
- The integers $q_\pm$, the counts of the [design table](../design/gausslet-integrals.md#accuracy-goals), and $K=94$ for
  $R_{\max}=55$, $\tau_{\max}=4\times10^4$ and $10^{-10}$ per component; the last node at least $\tau_{\max}$ and below $e^h\tau_{\max}$.
- The omitted large nodes also against $\pi/\tau_{\max}^2$ with the **requested** $\tau_{\max}$, so that a consistent loss of the last node fails; steps of many units with both signs of
  $q$; a distance at which $r^2$ overflows although the sum counts (clarified in implementation (G1 part B)).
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

<a id="mutations"></a>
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

<a id="part-a-record"></a>
## Part A record

2026-12-24, AI assistance: Pi, Claude Opus 5.6. The
[probe](../../modules/gausslet/tests/test_map.cpp) evaluates the
[map](../../modules/gausslet/include/mahoqc/gausslet/map.hpp); the
[checker](../../tools/symbolic/map_gausslet.py) owns all expected values. It uses the standard library and `mpmath` and shares no
helper with earlier checkers. The [symbolic program](../../tools/symbolic/verify_mapped_gausslet.py)
covers the equations of the map only; the other items of the list above follow with their parts.

Scratch builds with GCC on the development host, at low priority on a shared host. No ceiling was changed since the checker's first run. The default tests of the map and the
tests of `core` were run with the final code. Release with MPFR: 17 of 17, none skipped, the map tests at most 8.4 s each. Debug with sanitizers, without MPFR: 16 of 16, none
skipped, at most 16.4 s each. So no test is `long`. The four ordinary configurations then
passed the core and part A tests (GCC Debug with sanitizers 15 of 15, the same with all types 17 of 17, Clang Release 15 of 15, GCC
Release with all types 17 of 17; at most 34 s, for MPFR with sanitizers), and the whole tree was built in the two Release ones because the
scalar requirements gained `asinh`. No regression run and no CI run yet. The table shows the Release run; the sanitizer run printed the same numbers.

| Quantity, largest ratio | binary32 | binary64 | binary128 | MPFR-256 | Limit |
| --- | --- | --- | --- | --- | --- |
| Residual of the rounded [returned position](#returned-position) / $L$ | 1.0 (ties of subnormal results) | 0.680 | 0.00477 | $4.1\times10^{-46}$ | 1 |
| Error of the rounded position / its radius | 1.0 (the same) | 0.596 | 0.602 | 0.595 | 1 |
| Radius of the rounded position / $(8L/\kappa)$ | 0.250 | 0.408 | $9.9\times10^{-4}$ | $8.6\times10^{-47}$ | 1 |
| Residual of the unrounded position / $L$ of the evaluation | 0.702 | 0.680 | 0.00477 | $4.1\times10^{-46}$ | 1 |
| Error of the unrounded position / its radius | 0.593 | 0.596 | 0.602 | 0.595 | 1 |
| Radius of the unrounded position / $(8L/\kappa)$ | 0.403 | 0.408 | $9.9\times10^{-4}$ | $8.6\times10^{-47}$ | 1 |
| Error of $u$ / (ceiling times $A$) | $1.7\times10^{-10}$ | 0.107 | $2.9\times10^{-4}$ | $2.4\times10^{-47}$ | 1 |
| Error of $\kappa$ / ceiling | $3.3\times10^{-10}$ | 0.183 | $3.0\times10^{-4}$ | $2.6\times10^{-47}$ | 1 |
| Error of $\kappa'$ / ceiling | $5.0\times10^{-10}$ | 0.283 | $5.7\times10^{-4}$ | $8.2\times10^{-47}$ | 1 |
| Error of $\kappa''$ / ceiling | $8.8\times10^{-10}$ | 0.534 | $9.5\times10^{-4}$ | $1.1\times10^{-46}$ | 1 |
| The same three far from a center, largest | $2.2\times10^{-10}$ | 0.116 | $2.0\times10^{-4}$ | $3.1\times10^{-47}$ | 1 |
| Error of $u$ / evaluation estimate | 0.0834 | 0.0712 | 0.0926 | 0.101 | 1 |
| Error of $t$ / $e$ in decisions | 0.0708 | 0.0623 | 0.0743 | 0.0808 | 1 |
| First center from site zero / (16 unit roundoffs times $A$) | 0.0193 | 0.0390 | 0.0336 | 0.0343 | 1 |
| Second center from its site / (same) | 0.0530 | 0.0847 | 0.0946 | 0.0663 | 1 |

- *Coverage.* Twelve map geometries: the eight of the table, one center with $c=0.14$, the unequal pair in reverse order, and offsets of
  $\pm10^6$ with one center. Targets are all kept sites, 24 more on each side, twelfths of a site at the center and at both far ends, and points
  at and next to nuclei. In addition 20 random maps with one to five centers, exact roots on bracket ends, a map with $\gamma=2^{-10}$, and offsets close to the limit of the radius with and
  without a center.
- *Criterion.* Every correctly rounded root was accepted and every moved one rejected, in all types.
- *Two positions.* A map with $c=\gamma=\ell=1$ shows for binary32 that the rounded number, used in place of the unrounded one, fails both the residual and the radius. The rounding itself is
  compared exactly, for binary32 also at ties and for subnormal results.
- *Site counts* 37, 43, 66 and 76 as planned. The strength of the unequal pair agrees with 0.2712 to four digits, the core sizes are unchanged. The close pair is
  refused by alignment and accepted without it.
- *Ties.* Of 40 pairs whose strength was chosen for an integer count, 24 were ties in each type from binary64 on and none in binary32. There the
  strength is rounded to binary32, which moves $t$ by more than $e$.
- *Denominator.* $3e/(n-R/\ell)$ was placed within a factor of two on each side of $2^{-10}$; the larger is refused, the smaller accepted.
- *Box ends* follow the table above in every type. A range of one site at $2^{63}-1$ is accepted from binary128 on, a count of $2^{63}$ refused.
- *Distances* lie in $[0,\frac12]$, also for a center on an odd site above $2^{p-1}$.
- *Far from a center*, at $|x-X|/c$ from $\frac78$ of $1/(2\epsilon_{\rm p})$ to 320 times that value, $\kappa$ and its derivatives are compared with their hyperbolic form.
- *Range.* The [range rules](../design/gausslet-integrals.md#map-range) are tested at their limits. In all types but binary32: a strength at the limit and next below it, requested and as the
  result of an alignment (the result in the IEEE types only); an infinite distance in the density with a finite neighbor. In MPFR-256: a difference of distinct numbers that vanishes, in the map, the density and the alignment. In
  binary32: a subnormal strength that the conversion would change, and a representable one. An overflow of an unused derivative refuses the inverse map, as designed.
- *Inverse hyperbolic sine.* On 60000 points each, $2^{-30}$ to $2^{31}$ in magnitude, the largest error against `mpmath` was 0.50 units in the last place in binary32 and binary64 and 2.91 in binary128;
  on 10000 points in MPFR-256 it was 0.50 (private probe, glibc 2.43). In unit roundoffs relative to the value these are 0.99, 1.00, 4.13 and 0.99. These are samples of one library, not bounds. They agree with the
  [assumptions](../design/gausslet-integrals.md#stored-map) of one and three units; the second has little room.
- *Bounds.* On 60 random maps [`GCM-EQ-101`](../derivations/gausslet/mapped-integrals.md#gcm-eq-101) was reached to 0.955,
  [`GCM-EQ-102`](../derivations/gausslet/mapped-integrals.md#gcm-eq-102) to 0.959 and
  [`GCM-EQ-103`](../derivations/gausslet/mapped-integrals.md#gcm-eq-103) to 0.985 for the position and 0.963 for the spacing.

**Mutations.** 124 changed copies of the final sources were compiled and run: 112 of the map, one of the probe and 11 of the inverse hyperbolic sine in `core`. 117 failed, each at an assertion about the changed quantity.
They cover every row of the decision table, every refusal of the map, the inverse, the alignment and the site ranges, the range rules above, sign and coefficient of both derivatives, a lost second center, core sizes
recomputed after alignment, sign and precision of the inverse hyperbolic sine, the limit of the denominator, and each part of both radii: residual, estimate, factor $1-\gamma\varrho$, displacement, upward rounding. All mutations of the [list](#mutations) that concern the map are among them.

Seven survive, because no stated requirement depends on them:

- Three change the choice of steps in the inverse map (Newton steps only, bisection only, Newton steps outside the bracket). The result obeys the same rule.
- One stops only at a zero residual. The bracket then closes to neighbors.
- Two drop corrections of a few unit roundoffs in the radius, the factor of $\kappa_-$ and the enlargement. The lower limit of the checker allows $2^8\epsilon_{\rm p}$.
- One drops the test of the stored strength in the alignment. The map constructed right after it makes the same test with the same error.

**Not reached.** For an accurate count above $2^{62}$ sites binary32 and binary64 stop earlier with an ambiguous decision, so the
refusal of an overflowing count is tested in the wider types only. A density outside the range of the type cannot occur for binary32
input, which is evaluated in binary64. The range examples of the design that lose a derivative are documented, not tested. The checker shows errors on the tested maps; it does not prove the
estimates for others.

**Defects of the checker found on the way.** The first bracket of the root was too coarse for binary32 and gave one false failure of the radius. The rounding was not compared below $2^{-100}$, only the rounded position had a radius,
and the lower limit of the radius lacked the factor $1-\gamma\varrho$; the present checks replace these. No ceiling was changed.

<a id="part-b-record"></a>
## Part B record

2026-12-24, AI assistance: Pi, Claude Opus 5.6. The
[probe](../../modules/gausslet/tests/test_coulomb_sum.cpp) evaluates the
[sum](../../modules/gausslet/include/mahoqc/gausslet/coulomb_sum.hpp); the
[checker](../../tools/symbolic/integrate_gausslet.py) owns all expected values. It uses the standard library and `mpmath` and shares no
helper with other checkers. It finds the step by bisection of the bound and the integers by search over exact nodes, where production uses closed forms
and logarithms. The [symbolic program](../../tools/symbolic/verify_mapped_gausslet.py) now also covers the exact steps of
[`CGS-EQ-101`](../derivations/gausslet/mapped-integrals.md#cgs-eq-101) to
[`CGS-EQ-105`](../derivations/gausslet/mapped-integrals.md#cgs-eq-105) and the two 1s energies. The Fourier transform and the gamma function
of CGS-TR-001 are checked numerically at five points; this is not a proof.

Scratch builds with GCC on the development host, at low priority on a shared host. No ceiling was changed since the checker's first run; the rounding limits are the
[re-derived counts](../design/gausslet-integrals.md#sum-evaluation), all below those used first. Release with MPFR: the four precisions took 18, 23, 36 and 41 s with
three tests at a time. Debug with sanitizers, without MPFR: 17, 23 and 29 s. MPFR-256 with sanitizers took 62 s alone; it is therefore a `long` test there and a
default test otherwise. The four ordinary configurations then passed the core, map and sum tests and the symbolic program: GCC Debug with
sanitizers 17 of 17, the same with all types 20 of 20, Clang Release 17 of 17, GCC Release with all types 21 of 21. On the loaded host the sum tests took up to 47 s
wall. The whole tree was built in the two Release ones because the scalar requirements gained `expm1` and `log1p`. No regression run and no CI run yet. The table shows the Release run; the sanitizer runs printed the same ratios.

| Quantity, largest ratio to its limit | binary32 | binary64 | binary128 | MPFR-256 |
| --- | --- | --- | --- | --- |
| Direct evaluation beyond the bounds of [`CGS-EQ-002`](../formulation/gausslet/mapped-integrals.md#cgs-eq-002) / ceiling | 0.0091 | 0.0060 | $3.9\times10^{-10}$ | $9.9\times10^{-53}$ |
| Direct evaluation minus ideal sum / ceiling | 0.014 | 0.011 | $9.9\times10^{-10}$ | $1.1\times10^{-52}$ |
| The same / its estimate | 0.121 | 0.057 | 0.049 | 0.050 |
| Stored terms minus ideal sum / estimate | 0.320 | 0.062 | 0.026 | 0.037 |
| Ideal sum above $1/r$ / $\varepsilon_a$ | 0.99998 | 1.0 | 1.0 | 1.0 |
| Ideal sum below $1/r$ / the three bounds | 1.0 | 1.0 | 1.0 | 1.0 |
| Isolated alias error / $\varepsilon_a$ | 0.9999 | 0.99993 | 0.99993 | 0.99993 |
| Signed alias error of the stored sum / limit | 0.061 | 0.0073 | 0.437 | 0.443 |
| Merged term against [`CGS-EQ-103`](../derivations/gausslet/mapped-integrals.md#cgs-eq-103), to $10R_{\max}$ | 0.424 | 0.437 | 0.443 | 0.443 |
| Omitted large nodes against [`CGS-EQ-105`](../derivations/gausslet/mapped-integrals.md#cgs-eq-105) | 0.704 | 0.809 | 0.918 | 0.918 |
| The same against the requested $\pi/\tau_{\max}^2$ | 0.659 | 0.782 | 0.894 | 0.894 |
| 1s attraction against [`CGS-EQ-106`](../derivations/gausslet/mapped-integrals.md#cgs-eq-106) | 0.046 | 0.808 | 0.918 | 0.918 |
| 1s Hartree energy against the same | 0.0061 | 0.805 | 0.918 | 0.918 |
| Regular exponents, weights / rounding limit | 0.927, 0.968 | 0.277, 0.252 | 0.265, 0.280 | 0.277, 0.294 |
| Merged exponent, weight / rounding limit | 0.900, 0.893 | 0.102, 0.166 | 0.157, 0.124 | 0.152, 0.142 |
| Reported $\varepsilon_a$, $\varepsilon_l$ / rounding limit | 0.700, 0.946 | 0.268, 0.170 | 0.286, 0.164 | 0.338, 0.166 |
| Reported $\tau_+$ / rounding limit | 0.886 | 0.167 | 0.173 | 0.226 |

The values printed as 1.0 are below one; the comparison is made in high precision. These bounds are nearly attained, as the derivation predicts. In binary32 the limit is essentially
the one rounding of the storage.

- *Counts.* All ten counts and five steps of the [design table](../design/gausslet-integrals.md#accuracy-goals) are reproduced by the checker, and by
  production where the type is tested at that tolerance. The pilot request gives $q$ from $-40$ to 52 and $K=94$.
- *Requests.* The goals of each type at three pairs of $R_{\max}$ and $\tau_{\max}$; four unit roundoffs and the next number above; tolerance one; two far scales; twelve random
  requests. The ceiling is not applied at tolerance one and above, where the sum itself is wrong by the size of the kernel.
- *Large steps.* Random requests with tolerances from 1 to 300 and $R_{\max}$ over the range of the type, with $q$ of both signs; accepted or refused as the exact terms and merged
  bound demand. In MPFR they reach $10^{\pm2465}$ only. Two binary64 requests are fixed. $(79.5,2\times10^{61},2)$ has the nodes 0 and 1 and $\varepsilon_l=76.857$; an earlier version
  overflowed in between and chose $-1$. The other, near $(28.7,2.2\times10^{136},4.2\times10^{-94})$, lost digits in the argument $5h$.
- *Integers.* Requests at the rounded node or threshold of $R_{\max}$, at the next number of the type on both sides, and beyond the rounding on both sides. In binary32 and binary64 this covers
  every $q$ from $-13$ to 40 (last) and from $-40$ to 20 (first), in the wide types every third and zero. At the last node 1, exact in every type, the
  result is known also for equality. Three tolerances put the threshold next to a power of two, where the two neighbors have different distances. Equality of the computed **merged bound** with the tolerance
  did not occur in a test, so its acceptance is by design only. The correction by one and its refusal are tested on integers alone.
- *Refusals.* Each has a test, with acceptance next to its limit. Only the merged term, or only the last node, leaves the range in separate cases. In binary32 a request
  is refused for the reported merged bound alone, while the checker shows that all terms fit. Legal arguments at the ends of the type are refused with
  each of the [three reasons](../design/gausslet-integrals.md#sum-evaluation). Too many terms can be reached by a
  request in MPFR-256 only; the limit itself is tested on integers in every type.
- *Redundant range checks.* Exponents grow with $q$, so checking both ends before the allocation covers all of them, and the check of each stored exponent repeats it. The
  weights cannot leave the range alone. With its exponent $\zeta$ a regular weight is $2h\sqrt{\zeta/\pi}$, the merged one this times $\sqrt{e^{2h}+e^h+1}/(e^h-1)$, a factor between 1 and $3+3/h$.
  $\sqrt\zeta$ takes up half of the range of exponents of the type; $h$ is above 0.02 for every accepted tolerance and, by the check of $e^{2h}$, below 6000 in the IEEE types and $4\times10^8$ in `mpfr`,
  which cannot use up the other half. The check of $e^{2h}$ itself repeats later ones in all tests. They are kept as defense.
- *Defects found.* In MPFR-256 the first version accepted a merged exponent that underflow had rounded up to the smallest number, wrong by 44 %; the
  [range rule](../design/gausslet-integrals.md#sum-evaluation) was corrected. A review found the two cases under *Large steps*, a probe that squared $r$ and lost a sum that counts,
  and an estimate check too coarse for the wide types.

**Mutations.** Changed copies of the final header were compiled and run against the final checker; the unchanged header passed. Only a failure at the named assertion counts.

- *Killed, 93.* The rows of the [list](#mutations) for the sum, each at its own assertion with the earlier ones left out: merged term zero, or with the first node's exponent, at $R_{\max}$; step 5 % larger at the
  isolated alias error; last index, node and terms all one lower at the requested integral (ratio 1.178) and at the last node. Further: one term less or more at each end, factors of
  step, weights, exponents and bounds, changed counts, missing bounds and estimates, half a step, narrowing of terms and of both estimates, each refusal and integer decision, and the two former forms of the merged bound.
- *Plain differences.* $e^x-1$ and $\ln(1+x)$ in place of the two functions, with nothing else changed. In $\varepsilon_a$ this fails in the three types tried. In the step it fails in binary128 only,
  in the merged weight in MPFR-256 only. In the merged bound it survives in all three: $1-e^{-5h}$ loses few digits at the steps in use.
- *Other survivors.* The redundant checks above and those of the reported node and $\varepsilon_a$; strict comparison of the merged bound; another order of its factors, equivalent since $b$ is moderate
  at the decision; the step without its safety margin, which fails only at large steps in binary64 and binary128 and never in MPFR-256. The margin covers the worst case of the count, which no test reaches.
