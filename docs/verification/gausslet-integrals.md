# Verification of G1: mapped basis, integrals and Coulomb sum

Plan of 2026-12-24 (reviewed 2026-12-24). Parts A to E are measured, see their records
([A](#part-a-record), [B](#part-b-record), [C](#part-c-record), [D](#part-d-record), [E](#part-e-record)); the rows of the [promotion table](#promotion) for G2 and G3 are not. Part D also has a [plan and a cost pilot](#part-d-plan) with prototypes, part E a [plan](#part-e-plan) and the [exit criteria](#exit-criteria).
The ceilings below were proposed before any such measurement; once
accepted, a change needs a stated cause and a review.
[Notes](../notes/gausslet/g1-mapped-integrals-notes.md),
[derivations](../derivations/gausslet/mapped-integrals.md),
[formulation](../formulation/gausslet/mapped-integrals.md),
[design](../design/gausslet-integrals.md). The uniform line is covered by the
[G0 record](gausslet.md).

<a id="correctness-questions"></a>
## Correctness questions

**Source fidelity.** A second reader compares the map, the Jacobian factor and the
diagonal rule with the [sources in the notes](../notes/gausslet/g1-mapped-integrals-notes.md#sources-read).
Three of them were drafted from preprints; the second reader opened the published versions.

<a id="second-reading"></a>
**Second reading, 2026-12-26.** By an AI reader (Pi, GPT 6.3 astra) that did not draft the documents and is another
model than the drafter and implementer, but the same model as the reviewer of parts D and E; not human sign-off. It opened
the published versions of the six papers on which the map, the Jacobian factor, the diagonal rule and the Coulomb sum rest, at the cited places and not from cover to cover:
White (2017), White and Stoudenmire (2019), Qiu and White (2021), White and Lindsey (2023), White (2026), and Beylkin and Monzón (2010).
The two papers of 2005 that serve only for comparison were not read again.
The orchestrator checked the cited numbers and the corrected statements in the papers.

The reading found no error in an equation of G1. It corrected what our documents said about the papers:

- the numbers of White and Lindsey are now those of the published version; the floor of the density is in the text after their Eq. (A1), and
  their Coulomb sum has equal steps in another variable than ours;
- their alternative evaluation of integrals ends with an orthonormal basis; our notes had said that its metric is not exact;
- Qiu and White adjust the cores of a molecule, which G1 does not;
- Eqs. (1)–(3) of White (2026) describe the screening, not the error of the diagonal rule;
- Beylkin and Monzón already have the form for Gaussians and the matching of moments for small exponents. Our claim is now limited to our own bounds and the merger of all small nodes.

Eq. (2) of Qiu and White prints $f(x_j)/w_j$ for the integral of $\chi_jf$ with $w_j=\int\chi_j$. For $f=1$ this would give $1/w_j$ in place of $w_j$, so we take it
for a misprint ([entry](../references/misprints.md#mis-qiu2021-1)). [`GCM-EQ-105`](../derivations/gausslet/mapped-integrals.md#gcm-eq-105) has the factor $w_j$, as has Eq. (16) of White (2017).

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

Three programs with `mpmath` read the exact dyadic inputs and outputs of C++ probes:
`tools/symbolic/map_gausslet.py` for the map (part A), `tools/symbolic/integrate_gausslet.py`
for the sum (part B) and the one-body integrals (part C), and `tools/symbolic/pair_gausslet.py` for the pair factors (part D). They must differ from production in derivation, not only in
precision:

| Quantity | Production | Checker |
| --- | --- | --- |
| Returned $x(u)$ and its radius | safeguarded Newton steps in the type of the evaluation | part A: own bracket and bisection of the forward map in high precision |
| $x(u)$ inside integrals | the same | not needed: integrates in $x$, where only $u(x)$ occurs |
| $\kappa$, $\kappa'$, $\kappa''$ | closed forms | high-precision numerical differentiation of $u(x)$ |
| Smooth integrals | equal steps in $u$ | Gauss–Legendre panels in $x$, breakpoints at sites, nuclei and midpoints between sites |
| $T$ | [`GIN-EQ-002`](../formulation/gausslet/mapped-integrals.md#gin-eq-002) | $\frac12\int\chi_i'\chi_j'\,\mathrm{d}x$ directly, and [`GIN-EQ-102`](../derivations/gausslet/mapped-integrals.md#gin-eq-102) |
| Sharp Gaussian factor | rule V | the same panels, refined at the center |
| $P$ | nested sums | sharp: the series [`GIN-EQ-106`](../derivations/gausslet/mapped-integrals.md#gin-eq-106) with its remainder; otherwise two-dimensional panels, in $x$ and $x'$ or, where the Gaussian is narrow, in $x$ and $\sqrt\zeta(x'-x)$ |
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

<a id="ceilings"></a>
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

<a id="tests"></a>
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
by four and by twelve nodes. Both sums of $P$ are enlarged one at a time. The change must be within the production estimate; for $P$ the [plan of part D](#part-d-plan) says how it is formed.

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

<a id="tests-lost"></a>
**Lost positions and hidden peaks** (added in the correction of part C, fixed before its code). One representative for each kind; the values that must not be returned are those of the first version.

| Request, binary64 | Required |
| --- | --- |
| No center, $\ell=1$, site 0 alone, $u_0=A=t$ (bohr); $\zeta=2$ (rule U) and $\zeta=50$ (rule V) as separate requests; $t=0$, 1024 at the goal $2^{-20}$, and $2^{60}$ | accepted at 0 and 1024 and equal within the estimates; at $2^{60}$ each one refused, or equal within the estimates |
| One center at 0, $c=10^{-10}$, $\gamma=10^6$, $\ell=1$, $u_0=1/32$, site 0, goal $2^{-12}$ | basis refused before any sum; strengths 4 and 5 keep their halving and refusal |
| $\gamma=1$, $c=10^{-5}$, $\ell=10$, site 0, $A=1$, $\sigma(A)=0.155$, rule V | refused at the goal $2^{-24}$, since the factor is about $1.16\times10^{-11}$ and the nodes see $3\times10^{-16}$; with $\gamma=0.7$ accepted at $2^{-32}$ (goals added when the test was written; at $2^{-40}$ the second is refused too) |

An amplitude bound at a displaced argument beyond the last cell, and a Gaussian that is zero at the computed node only, are covered by these requests at $2^{60}$ and by the mutations.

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
  error bound is a possible fallback, to be designed then. Accept: ceilings, asymmetry, series, tails and outer-region checks. The pilot is done, no limit was reached, and the
  [detailed plan](#part-d-plan) fixes the tests.
- **E, closure.** Bank comparison for W432, W652 and W872 on the G1 rows of the
  [promotion table](#promotion), full suites, exit review. Closure of G1 promotes nothing.

**Carried from G0.** A successful run on a second host and in CI is still missing for some G0 records; G1 states for each result where it ran. The
amendments for the G numbers are due before the first G regression, sample or executable; G1 adds none of these.

<a id="test-time"></a>
## Test time

These are targets; the pilots must confirm them.

- Default tests: binary64 with two centers, 9 to 15 sites and the exponents of a short sum; the
  other precisions with 5 sites and six exponents. Each test at most about 30 s in every
  configuration, measured per configuration.
- Label `long`: bank sweeps, parameter sweeps, the full checker grid, the sanitizer runs of $P$, and high-precision $P$; at most 30
  minutes and 2 GiB each. Slower grids are split into separate tests.
- The `long` grids of G0 run in Release only, now and in later milestones, and get no separate limit for sanitizers (owner decision of 2026-12-26).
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

<a id="part-c-record"></a>
## Part C record

This record has two parts: the first version of 2026-12-24 and its [correction](#part-c-correction) of 2026-12-25, which describes the present code and the present tests. Statements about runs and mutations before
the correction hold for the first version only.

2026-12-24, AI assistance: Pi, Claude Opus 5.6. The [probe](../../modules/gausslet/tests/test_one_body.cpp) evaluates the
[basis](../../modules/gausslet/include/mahoqc/gausslet/mapped.hpp) and the [integrals](../../modules/gausslet/include/mahoqc/gausslet/one_body.hpp); the
[checker](../../tools/symbolic/integrate_gausslet.py) owns all expected values. It integrates in $x$ over Gauss–Legendre panels in fixed-point integers, takes the density from numerical
derivatives of $u(x)$ and $T$ from the products of the derivatives. It shares the line data, the map and the request with production, nothing else.
The [symbolic program](../../tools/symbolic/verify_mapped_gausslet.py) now covers [`GIN-EQ-101`](../derivations/gausslet/mapped-integrals.md#gin-eq-101),
[`GIN-EQ-102`](../derivations/gausslet/mapped-integrals.md#gin-eq-102), the sums in [`GIN-EQ-103`](../derivations/gausslet/mapped-integrals.md#gin-eq-103),
[`GIN-EQ-104`](../derivations/gausslet/mapped-integrals.md#gin-eq-104), the even and odd nodes and the coefficients of the position error. The bound
[`GIN-EQ-103`](../derivations/gausslet/mapped-integrals.md#gin-eq-103) itself is checked numerically on six Gaussian sums; this is not a proof.

**Evaluation pilot**, measured before the production code was written, with private code. W652, one stage, unit width, one thread, development host at low priority; one center with $c=0.07$, $\gamma=0.28$; the 94 exponents of the binary64 sum at the nucleus,
34 of them by rule V. Checks and refinement are not included.

| | binary64 | binary128 | MPFR-256 |
| --- | --- | --- | --- |
| $G_0$, two derivatives and bounds at one general point | 11 µs | 1.5 ms | 6.4 ms |
| Largest bounds of value, first, second derivative | $1.5\times10^{-15}$, $3.7\times10^{-15}$, $1.0\times10^{-14}$ | $1.2\times10^{-33}$, $2.6\times10^{-33}$, $9.2\times10^{-33}$ | $1.4\times10^{-76}$, $3.3\times10^{-76}$, $1.0\times10^{-75}$ |
| Steps per site, halo, nodes in $v$ | 12, 26, 33 | 12, 45, 47 | 12, 45, 47 |
| Table of $G_0$ and $G_0'$ at $n=21$ | 1105 values, 18 kB | 1561, 50 kB | 1561, 100 kB |
| One-body set, $n=9$ | 0.14 s | 21 s | 164 s |
| $n=21$ | 0.30 s | 46 s | 435 s |
| $n=43$ | 0.67 s | not run | not run |
| $n=76$ | 1.32 s | not run | not run |

General points dominate. At this speed the upper limit of $1.5\times10^8$ points for the pair factors in the [design](../design/gausslet-integrals.md#costs) would take about 1600 s in binary64, before any check.

**Runs of the first version.** Scratch builds with GCC on the development host, at low priority on a shared host, three tests at a time. Release with MPFR: 66 of 66 tests. Debug with sanitizers, without MPFR and thus with
[line data of the checker](../design/gausslet-integrals.md#without-mpfr): 54 of 54. This is the one-body integrals, the Coulomb sum, whose checker is the same file, and the symbolic program, `long` tests included. No ceiling was changed since the checker's
first run. Both builds gave the same largest ratios to three digits, except where rounding dominates. Afterwards types were written out in place of deduced ones, for the scalar rules.
The Release probe then had the same instructions as before, apart from addresses and names; the default tests and the sweeps were repeated in Release (31 of 31 with the sum, symbolic program and line data) and all 54 in the sanitizer build.
Default tests took at most 27 s in Release and 41 s in the sanitizer build, both for the smallest case of binary128. The second time was measured beside other tests, not alone. In MPFR-256 only the decision is a default test. No run in the four ordinary configurations, no regression run and no CI run yet.

Largest ratio to the limit, Release, first version. Errors include the uncertainty of the checker. This uncertainty must stay below one eighth of the ceiling; its ratio is to that eighth. The changes of the lower part are compared with the estimates of the two results. The
MPFR-256 column has fewer cases.

| Quantity | binary32 | binary64 | binary128 | MPFR-256 | Limit |
| --- | --- | --- | --- | --- | --- |
| $w$, error | 0.0079 | 0.0275 | 0.0044 | 0.0044 | 1 |
| $w$, checker uncertainty | 0.062 | 0.217 | 0.035 | 0.035 | 1 |
| Smallest weight ratio, error | $2.4\times10^{-5}$ | 0.00046 | $1.9\times10^{-6}$ | $1.9\times10^{-6}$ | 1 |
| Raw overlap minus identity | $3.0\times10^{-13}$ | 0.00049 | $8.5\times10^{-12}$ | $6.8\times10^{-36}$ | 1 |
| $Q$, $m=0$, error | $3.0\times10^{-5}$ | 0.0058 | 0.00088 | 0.00088 | 1 |
| $Q$, $m=1$, error | 0.0058 | 0.0040 | 0.0047 | 0.0047 | 1 |
| $Q$, $m=2$, error | 0.0078 | 0.0077 | 0.0044 | 0.0044 | 1 |
| $Q$, checker uncertainty, all $m$ | 0.062 | 0.061 | 0.038 | 0.038 | 1 |
| $T$, error | 0.0045 | 0.0344 | 0.0331 | 0.0331 | 1 |
| $T$, checker uncertainty | 0.035 | 0.031 | 0.264 | 0.264 | 1 |
| $I$ by rule U, error | 0.0066 | 0.0155 | 0.00091 | 0.00091 | 1 |
| $I$ by rule V, error | 0.0066 | 0.0284 | $2.5\times10^{-5}$ | $2.5\times10^{-5}$ | 1 |
| $I$, checker uncertainty | 0.053 | 0.220 | 0.0072 | 0.0072 | 1 |
| $I$, terms of a sum, error | 0.00021 | 0.0237 | – | – | 1 |
| $T$, direct form against [`GIN-EQ-102`](../derivations/gausslet/mapped-integrals.md#gin-eq-102), both by the checker | $2.0\times10^{-12}$ | 0.00055 | – | – | 1 |
| Panels shifted, and 64 more bits | $6.7\times10^{-5}$ | 0.00015 | – | – | 1 |
| Halo larger by 4 or 12 sites | $4.5\times10^{-11}$ | 0.0014 | 0.00013 | 0.00013 | 1 |
| Window larger by 4 or 12 nodes | 0 | 0 | 0.026 | 0.026 | 1 |
| Translation | $3.8\times10^{-5}$ | 0.0025 | 0.0024 | $5.3\times10^{-31}$ | 1 |
| Reflection | $1.8\times10^{-11}$ | 0.0023 | 0.0026 | $4.2\times10^{-30}$ | 1 |
| Scaling by a power of two | 0 | 0 | 0 | 0 | 1 |
| Subset of the sites | $2.9\times10^{-12}$ | 0.0013 | $4.3\times10^{-5}$ | $4.3\times10^{-5}$ | 1 |
| Negative eigenvalue of $T$ or $I$ | $4.0\times10^{-10}$ | $9.7\times10^{-11}$ | $1.2\times10^{-22}$ | 0 | 1 |
| One amplitude moved by its stated error | 0.9994 | 0.977 | 1.0 | 1.0 | 1 |

In most rows the measured error is the uncertainty of the checker, not of production; the production estimates, mostly its rounding count, are far larger than both. The last row is close to one by construction: only one
amplitude moves and its Gaussian has one sign, so the bound of the weights and overlaps is almost attained.

**Analytic problems**, binary64; binary128 gave the same digits in the first version. The correction repeated binary64 with the same digits.

| Error, W652 | $\gamma=0.7$ | 0.5 | 0.35 | 0.25 |
| --- | --- | --- | --- | --- |
| Harmonic oscillator | $3.21\times10^{-3}$ | $7.13\times10^{-4}$ | $1.09\times10^{-4}$ | $1.52\times10^{-5}$ |
| Soft Coulomb | $1.78\times10^{-4}$ | $3.27\times10^{-5}$ | $3.37\times10^{-6}$ | $3.17\times10^{-7}$ |
| Delta | 0.0559 | 0.0306 | 0.0155 | 0.0081 |

All agree with the [expected values](#tests) at $\gamma=0.5$ and 0.35 well within the factor of two. As stated there, these expectations were not blind. Every point of the sweeps, including margin, outer spacing, core size and position of the center,
lies above the exact value and below the bound [`GCM-EQ-107`](../derivations/gausslet/mapped-integrals.md#gcm-eq-107), which is 1.001 to 1.17 times the error. A larger margin never raised the
eigenvalue beyond the estimates. The delta problem converges about with the first power. Its error doubles when the center moves to the middle between two sites (0.0155, 0.0246, 0.0335 at 0, one quarter, one half).

- *Maps.* All eight maps of the plan in binary32 and binary64, and two outside it with strengths 0.7 and 1.5. The wide types use one or two centers with three to five sites.
- *Exponents* from $10^{-6}$ to $10^{10}$, the 94 terms of the binary64 sum for $Z=4$ (47 at the nucleus and the 47 others at a third of a site; the looser binary32 sum has fewer), the switch from both sides, centers on sites, at quarter and half sites, at half a quadrature step, at 3 bohr, and 500 bohr outside.
- *Records.* First steps, halo, window, half step, order of the matrices and choice of the sampled exponents are compared with the checker's own. The omitted terms are summed by the checker on three maps and compared with the reported tail.
  The position error is compared at 0 and 1000 bohr.
- *Decision.* The acceptance is tested on given sums with known $D$, scale, refinement and estimates, on both sides of each condition.
- *Refusals.* Each has a test, next to an accepted neighbor; the scale and the overflow not in MPFR-256, whose range is out of reach. Not reached by input: a halo or window that never suffices, since the estimates vanish; such refusals were removed.
- *Refused as designed.* Factors with $\zeta=10^3$ at 1000 bohr miss the goal in binary64, because the positions are known to about $2^{-43}$ bohr only. With strength 1.5 a factor near the switch at 3 bohr misses it because its
  tail reaches the peak of the density at the nucleus. This is not limited to steep maps: with $\gamma=0.7$, $c=0.1$, $\ell=10$, sites $-3$ to 3, $A=1$ and $\zeta=20.09$ the chosen rule U has converged ($D^2=5.2\times10^{-33}$), but rule V with the step
  0.175 still differs by $8.5\times10^{-10}$, and the factor is refused at $2^{-40}$. See the [design](../design/gausslet-integrals.md#error-control). Strength 4 needs half the step for $T$ at $2^{-12}$ and is refused at $2^{-80}$.
- *binary32* is the binary64 result rounded once. All ratios are therefore far below one and say little about binary32 arithmetic.

**Defects found.** Two in production, both before the final runs: $T$ charged the position error to $G'$, which belongs to the exact $u$, and refused the shifted pair; the tail of $Q$ overflowed in $x^m$ where the amplitudes vanish, and refused a legal request.
One in the test data without MPFR: amplitudes down to $2^{-300}$ made the halo and the rounding too large, so that two refusal tests failed in the sanitizer build. The checker had
sites to 40 bits only and gave a false failure of the weight ratio at 1000 bohr. Several first choices of its test settings were also wrong and were replaced: goals or parameters at which the fault to be shown did not occur, or at which production rightly refused. No ceiling and no expected value of the plan was changed.

**Mutations of the first version.** 126 changed copies of its headers were compiled and run, each against one group of the final checker; the unchanged headers passed.

- *Killed at the named assertion, 101.* They cover the [list](#mutations) for the one-body integrals: lost $\sqrt\kappa$ and other powers of $\kappa$, lost Jacobian factors in both rules, every term of $T$, its sign and its half, weights by their
  leading value or absolute value, a halo of ten sites or from the filter length, a window of 25 nodes, the switch inverted, moved or taken at zero, a center shifted by half a step, odd sums ignored, single weights, no refinement,
  narrowing through binary32 and binary64, each part of the estimate, each part of the position error, the tails, both enlargements, the order of the matrices, and each refusal.
- *Stopped by another check, 11.* Seven are refused by production before the comparison: $w$ with $\kappa$ (two types), rule V without $\kappa$ or $\zeta^{-1/2}$, the ten sites and the 25 nodes with tail and enlargement lost, and the old tail of $Q$. Three fail
  in the same test of the decision, one line earlier than named. In the last, a lost density bound in the window, the enlargement exceeds the tail.
- *Survived in the group chosen first, 14.* The same faults (comparison of the rules, sampling, first step, window, enlargements, position errors, order of the matrices) had no visible effect in that group. Each is caught in another one, mostly
  that of the records, which was written for this reason. No fault survives all groups it was tried in.
- *Checker alone.* With **all** checks of production removed as well, the panels reject the ten sites with an error in $w$ of 65000 times the ceiling, and the 25 nodes with 460 times the ceiling in a sharp factor.

**Not tested.** Banks other than W652 against panels; more than nine sites against panels (the 94 terms of the larger sets are checked by their records only); rule V beyond a shortened certificate for more than one domain; the outer steps, the rounding of rule V by its form, the exchange at many nodes and the tails in the wide types, where only formulas, values and records run;
the refusals for underflow, for too many terms and for the search of the window by a complete request; the argument for the number and size of the underflows, which is a count in the design and no measurement.

<a id="part-c-correction"></a>
**Correction**, 2026-12-25, AI assistance: Pi, Claude Opus 5.6, after an AI-assisted review and judgement. The first version returned wrong values without a warning:

- *Lost positions.* The two factors of the [table](#tests-lost) at $2^{60}$ gave 1 and 0.3178 in place of 0.8438 and 0.3040, with stated errors below $6\times10^{-13}$. All nodes had collapsed onto a point where the derivative vanishes.
- *Hidden peaks, rule U.* With $c=10^{-10}$ and $\gamma=10^6$ the kinetic energy was 1.81, where the peak between two nodes contributes about $10^{12}$.
- *Hidden peaks, rule V*, found while the guard was derived. With $\gamma=1$, $c=10^{-5}$ and a sharp factor at 1 bohr the value $3\times10^{-16}$ replaced $1.16\times10^{-11}$. This error, $1.35\times10^{-8}$ of the scale, exceeded the stated one
  for goals $2^{-24}$ to $2^{-40}$. At $\gamma=1.5$ and the goal $2^{-16}$ an error of $5.7\times10^{-3}$ was accepted with an estimate of $7\times10^{-6}$.
- The probe computed with a number of its input before checking it, which was a signed overflow for the smallest integer.

The [finite displacements](../design/gausslet-integrals.md#finite-displacements) and the [resolution of the density](../design/gausslet-integrals.md#resolution-of-the-density) now cover these. All of these requests are refused.
The guards are safeguards with the limits stated there, not proofs.

*No effect on ordinary requests.* For He, Be, H$_2$, LiH and Li$_2$ maps with $c_A=\gamma/Z_A$, $\gamma=0.28$ and 0.35, $B=\ell=10$, no alignment of the second nucleus, all 94 exponents one by one at each nucleus and at three other positions, and $T$: no request was refused by the first version or
by the corrected one at $2^{-40}$, and all values are identical. This comparison ran once, with private code.

*Tests now registered.* binary64 covers the method. binary32 covers small cases, records, decisions, amplitudes and its own range; the wide types one factor of each rule on two sites, records, decisions, amplitudes, and as `long` one small case with the switch
and $T$; binary128 also its range. Removed for these types: the repetition of the larger maps, invariants, tails and analytic problems. The rows for them in the table above therefore belong to the first version. The parameter sweeps
run in builds without sanitizers only, and the walk over the whole certified domain was removed. Added: the number of nodes, step, halo and window of every accepted record against the
checker's own numbers; one miss that halves the step for all exponents of one center and not of the other; the density bound itself; omitted nodes for cores of 0.03 and 0.7 bohr; malformed input.

*Runs.* Scratch builds on the development host at low priority, `long` included, three tests at a time: Release with MPFR 46 of 46, Debug with sanitizers and without MPFR 35 of 35. The largest ratios to the limits equal those of the table where the
same cases remain. New: 0.061 for the density bound; 0.0021 for the factors moved by 1024 bohr. The four ordinary configurations then
passed the default tests of parts B and C and the symbolic program: GCC Debug with sanitizers 14 of 14, the same with all types 19 of 19, Clang Release 16 of 16,
GCC Release with all types 26 of 26, at most 29 s for one test. No regression run and no CI run yet.

| Time in s | Release, alone | Sanitizers, alone | Longest beside two other tests |
| --- | --- | --- | --- |
| binary32, each group | at most 3 | at most 5 | 13 |
| binary64, default groups | at most 15 | at most 26 (sum of parts) | 49 |
| binary64, refusals | 1.4 | 91 (`long`) | 79 |
| binary64, larger maps, terms, repeated panels | 18 to 123 | not measured | 249 |
| binary64, sweeps | 104, 129, 120 | not run | 178 |
| binary128, smallest factors, default without sanitizers | 26 | 31 (`long`) | 59 |
| binary128, records, amplitudes, range | 18, 23, 21 | 38, not measured, not measured | 64 |
| binary128, one small case and $T$, `long` | 47, 63 | not measured | 101 |
| MPFR-256, `long` groups | 62 to 133 | not run | 164 |

*Mutations of the correction.* 30 changed copies of the headers and of the probe, each with one fault, ran against binary64 groups. Both unchanged controls passed.

- *Stopped at the intended assertion, 22:* the finite displacement in rule U (absent, or linear only), the limit for the uncertain density, both guards for hidden peaks, overflow and narrowing in the probe, a density bound from the last core only, the number of nodes, a retry
  of single exponents, cross term, sign and half of $T$, the switch, the order of the exponents, an ignored enlargement of the window, the tails of $T$ and of rule V, the charges for amplitudes, positions and rounding, and the floor of the scale.
  The faults in the density bound and in the tail of rule V were first refused by production; the test of the bound was moved to sites far from the nuclei, and the second fault was made smaller.
- *Stopped by another assertion, 2:* a wrong factor in rule U by the scaling, and an ignored comparison of the rules by the refusal that did not occur.
- *Refused by production, 3:* rule V with a constant density, a halo shorter by two sites, and even nodes in place of the odd ones. These do not show that the checker would find the wrong value.
- *Survived, 3:* the curvature of $G_0$ in rule V, the displacement beyond the last cell, and a fourfold limit for $\gamma\Delta u$ without the limit for $\Delta u$. For lost positions the check of $\Delta u$ refuses before the first two are needed. With this check removed as well, the
  lack of the curvature lets the wrong value through and is found; the lack of the displacement beyond the last cell still has no visible effect, so that charge is **untested**. The last fault only moves a conservative limit.

<a id="part-d-plan"></a>
## Part D plan

Fixed on 2026-12-25, AI assistance: Pi, Claude Opus 5.6, after the pilot and an independent AI-assisted check of it, before any production code of part D. It follows the
[owner decisions](../design/gausslet-integrals.md#pair-decisions) P1 to P4. The [ceilings](#ceilings) for $P$ and its asymmetry stay as they are. Outcomes below are expectations fixed now; a different outcome is a result to be explained, not a reason to change the number.

<a id="pair-pilot"></a>
### Pilot record

*Conditions.* 2026-12-25, private prototypes, no production code. W652, one stage, unit width, $\gamma_0=0.28$ (LiH 0.2712 after alignment), $B=\ell=10$. All 94 exponents of `coulomb_sum` for the tolerance $10^{-10}$, $R_{\max}=55$ and $\tau_{\max}=4\times10^4$, indexed from 0 to 93. He and Be lie at 0 with the core sizes 0.14 and 0.07 and the sites $-4..4$, $-10..10$ and $-21..21$;
LiH has $X=(0, 3.015)$ bohr, core sizes $0.28/3$ and 0.28 before alignment and the sites of `sites(map, 10)`. $1/\eta=12$, $h_v=0.35$, goal $2^{-40}$; in high precision $1/\eta=14$,
$h_v=0.282$, goal $2^{-80}$ and six exponents, every sixteenth. GCC with `-O3`, no option for the processor, one BLAS thread, low priority, cores 3 to 5 of a shared development host with a load of 1.2 to 2.6 from other work. Single runs. An earlier run at a load of 4 to 9 was up to 1.8 times slower and is not used.

| Time in s | Set with step refinement | With a forced retry | Limit |
| --- | --- | --- | --- |
| binary64: He 9, He 21, Be 43, LiH 76 | 2.7, 3.8, 6.6, 15 | 9.7, 14, 23, 53 | 300 for LiH |
| binary128: $n=5$, 9, basis included | 47, 54 | not run | 1800 |
| MPFR-256: $n=5$, 9, basis included | 167, 190 | not run; about 660 for $n=9$ by scaling | 1800 |

The times contain the products for the estimates in binary64, but not the comparison near the switch nor the enlargement; the MPFR-256 times contain no error products for rule U. The production code must be timed again. LiH used 29 MB.

*Accuracy.* Against separate Gauss–Legendre panels in $x$ in binary128, which share only amplitudes, map and exponents: at most $7.4\times10^{-16}$ of the scale for He with $n=9$ (12 exponents, 180 elements) and $1.3\times10^{-15}$ for LiH (4 exponents, 60 elements). The change by refinement was at most
$3.3\times10^{-15}$ and the asymmetry $8.0\times10^{-15}$ over all terms. Be and the high precisions had no independent value.

*Rules near the switch.* At strengths 0.28 and 0.35 no single weighted difference of the two rules was above the pilot's threshold; the sum over the nodes was not tested there. At 0.7 they differed at 10 of 2198 nodes for He and 42 of 2248 for Be with the first steps, and always because of the rule that was not chosen. After one halving none was left there.

<a id="pair-budget"></a>
### Prototype error budget

This is a **prototype budget, not a bound for the proposed implementation**. A second prototype evaluates the charges of the [design](../design/gausslet-integrals.md#pair-factors) in binary64 over all 94 exponents: the finite displacements, cells of $1/16$ with samples of all amplitudes, products executed in blocks of 128, the comparison of the rules, step
differences before cancellation, the omitted outer nodes with computed magnitudes and their errors, and the inner omission as a separate maximum. It has **no** observed enlargement, no charge for hidden peaks (no pair of nodes in LiH should need one), a simplified preparation of $G_0$, and not the factor $1+2^{-30}$. Rules that the design gained after it are not in it either: the full weights beyond the halo, the exact choice of the cell, the cross terms and the rounding of the means.

| Largest total for one exponent, goal $9.09\times10^{-13}$ | He 9 | He 21 | Be 43 | LiH 76 |
| --- | --- | --- | --- | --- |
| Map estimate [`GCM-EQ-109`](../derivations/gausslet/mapped-integrals.md#gcm-eq-109) | $1.6\times10^{-13}$ | $1.4\times10^{-13}$ | $2.0\times10^{-13}$ | $3.7\times10^{-13}$ |
| In units of the goal | 0.17 | 0.15 | 0.22 | **0.40** |

LiH line by line, at its worst exponent $\zeta=7.77$ (index 46) and its worst element, the zero-based array entry (74, 74), which is the last site but one; and the largest value of each line over all exponents and elements. The lines of the last column belong to different places and must not be added.

| LiH, relative to the scale | Worst total | Largest of the line |
| --- | --- | --- |
| Position of the outer nodes | $1.5\times10^{-13}$ | $1.5\times10^{-13}$ |
| Position of the inner nodes, rule U | $1.5\times10^{-13}$ | $1.5\times10^{-13}$ |
| $u$ at shifted points, rule V | $3.2\times10^{-15}$ | $6.7\times10^{-14}$ |
| Preparation and table of $G_0$ | $2.7\times10^{-15}$ | $8.2\times10^{-15}$ |
| Functions and primitives | $4.9\times10^{-15}$ | $9.6\times10^{-15}$ |
| Dropped amplitudes, primitives and Gaussians | $4\times10^{-18}$ | $2\times10^{-17}$ |
| Rounding of the inner sums | $7.8\times10^{-15}$ | $2.9\times10^{-14}$ |
| Rounding of the outer sum | $1.6\times10^{-14}$ | $2.2\times10^{-14}$ |
| Element estimate | $3.4\times10^{-13}$ | $3.4\times10^{-13}$ |
| Steps: larger of $D^2$, refinement and comparison of the rules | $1.1\times10^{-14}$ | $1.7\times10^{-14}$ |
| Omitted: inner nodes, outer nodes and window, separate maxima | $1.8\times10^{-14}$ | $5.7\times10^{-14}$ |
| **Total** | $3.7\times10^{-13}$ | $3.7\times10^{-13}$ |

Half of the limit for the omitted part, $1.1\times10^{-13}$, is thus used at small $\zeta$; its larger share is the inner omission, $4.8\times10^{-14}$. With $\lambda=3$ in place of 1 in the map estimate the total at the worst exponent is $4.9\times10^{-13}$, 0.53 times the goal. With the older map estimate the first version of this prototype gave 1.2 times the goal, so that LiH would be
refused although the largest measured error is several hundred times smaller. The final code must produce its own budget.

*High precision.* At $n=5$ and the first steps, $D^2$ before cancellation is 11.5 times the goal $8.3\times10^{-25}$ at index 62 ($\zeta=5.5\times10^3$, the last exponent with both rules) and 225 times at index 63 (the first with rule V at all outer nodes); at $n=9$ it is 21 and 213 times. The change by half of $h_v$ is only
$7\times10^{-30}$. With **only $h_v$ halved**, $D^2$ is at most $5.4\times10^{-28}$. These two exponents are therefore expected to use their one retry. The retry of the design halves $\eta$ as well. That, the outer refinement, the comparison of the rules and the complete budget in high precision are predictions and not measured.

### Tests

He 5 means the sites $-2..2$ of the He map above, and LiH 9 the sites $-4..4$ of the LiH map, the latter with `Accuracy.more_sites = 1` (stated on 2026-12-25 with the implementation; [reason](#pair-small-sets)). Exponents are named by their index in the 94-term request.

| Group | Content | Required |
| --- | --- | --- |
| Map and one-body, repeated | `ctest -R '^(symbolic-mapped-gausslet\|gausslet-map-(24\|53\|113\|256)\|gausslet-one-body-.*)$'` with the `long` groups; `^gausslet-coulomb-sum-` too if its checker changes. The probe output is compared directly with the version before | Positions, $\gamma$, $u_0$, sites, $t$, $e$ and status bit-identical, for both overloads of `sites`; one-body values identical where steps, halo and window are the same; every other changed decision listed; all refusals for range and ambiguity remain |
| Map estimate, new | Forward values with $N=0$ to 5, with and without target, offsets to $10^6$; each term of the formula large on its own | Estimate at least the error; formula reproduced by the checker from its own sums |
| Exchanged against uncut sum | Same nodes and weights, each $G_k$ evaluated without cuts, one and two stages, index 50 and 93. binary64: 60 outer nodes. binary128: one point for each phase ($f=0$, $\pm\frac12$, next to $\pm\frac12$, tail) | Difference within the charges for dropping and rounding, and at most $2^{-44}$ of the scale in binary64, $2^{-84}$ in binary128 |
| Nearest integer | $y$ injected directly, the largest number below $\frac12$ included | For that number $m_0=0$ and $f=y$; $\lvert f\rvert\le\frac12$ and $y=m_0+f$ exactly, both in the checker |
| Cuts made visible | $K$ and $M$ lowered until the change is $10^{-8}$ to $10^{-4}$, unsymmetric amplitudes, $f=\frac12$ | Change at most [`GIN-EQ-110`](../derivations/gausslet/mapped-integrals.md#gin-eq-110), and at least $10^{-3}$ of it. At a forced cut the sum of the dropped amplitudes on each side and $\beta$, each compared with an independent value |
| Cell bounds | $G$, $G'$, $G''$ at 1000 random points and all cell ends; amplitudes made so that the slope is largest between two samples | Never above [`GIN-EQ-113`](../derivations/gausslet/mapped-integrals.md#gin-eq-113); the curvature term equals the checker's |
| Displacements | Each line of the charges on its own: node, shifted point and $u$ moved by the full radius with $G$ fixed or $x$ fixed; at an ordinary point, at a **maximum of the density**, at $y=0$ and for a skipped Gaussian with $\delta_y>y_-$ | Change at most the charge for that line; at least 0.1 of it in one constructed case for each line |
| Values against panels, binary64 | He 5 and LiH 9, indices 0, 37, 50, 62, 63, 93, all elements | Ceilings of $P$; estimate at least the error or the error below one eighth of the ceiling |
| Series, binary64 | He 5 and LiH 9, index 93 | Ceilings, with the overlap of the stored functions; remainder of [`GIN-EQ-106`](../derivations/gausslet/mapped-integrals.md#gin-eq-106) below one eighth of the ceiling |
| Outer region | Site $e=-4$ of LiH 9 with $\zeta=12.5\,\kappa(x_e)^2$, thus $\sigma\approx\frac15$ there | Panels; both rules in the record; rule at each node from the probe, compared with the checker's choice for the exponent **as rounded**; no exact tie is assumed |
| Asymmetry | All cases, before the mean | At most the ceiling, the goal and twice the total; not zero for at least one exponent of LiH 9 |
| Tails | Halo of the outer sum, halo of the inner sum and window enlarged by 12, one at a time; halo cut by hand. The checker adds only the **added terms**, in higher precision, on nested grids with the same choice of rules, steps and other cuts | Their sum and the checker's uncertainty within the charge for that tail. The difference of two rounded results is not compared with this charge |
| Records | Accepted $\eta$ and $h_v$, window of the first step, halo, outer nodes without $F$ and checks, asymmetry, both differences | Checker's own numbers |
| Retry | Injected records with goal $2^{-40}$ and all other charges zero: $D=2^{-19}$ then $2^{-21}$; $2^{-19}$ twice | One retry with both steps halved, accepted; refused without data |
| Invariants | Reflection, translation, subset of sites, one exponent alone; lengths times two with $\zeta/4$, which gives $2P$; smallest eigenvalue; order of the same exponents | Equal within both estimates; eigenvalue at least $-n$ times scale and total; only the order exact |
| Lost positions and peaks | The [requests](#tests-lost) for one function with $\zeta=2$ and 50 at $u_0=2^{60}$ and at 1024; $\gamma=1$, $c=10^{-5}$ with a forced unresolved interval of rule V | At $2^{60}$ refused or right within the estimate; at 1024 accepted at $2^{-20}$; the interval has a **nonzero charge**, whatever the end status |
| Refusals | Each of the [design](../design/gausslet-integrals.md#pair-guards), next to an accepted neighbor; $\sqrt\zeta=2^{128}$ included | No array returned |

**binary32** runs He 5 with the six indices, the exponents rounded, at the goal $2^{-12}$.

**High precision** uses the smallest set that reaches each kind of term: He 5 at the goal $2^{-80}$ with the indices 0 (merged), 62 and 63 (both sides of the point from which rule V serves all outer nodes) and 93 (sharpest). Panels check 0, 63 and 93. For 93 they integrate over $\sqrt\zeta(x-x')$; their uncertainty must be below one eighth of the ceiling.
The series is **not** used here. From $\chi_0(0)=5.70$ the squared norm $\lVert\chi_0^{(3)}\rVert^2$ is at least $1.2\times10^9$, while the ceiling allows $2.4\times10^5$ at index 93, so that its remainder bound cannot certify the value. In binary64 the limit is $2.7\times10^{17}$. We considered an extra term at $\zeta=10^{12}$ for the series, and left it out because panels are needed anyway.

**Expected acceptance.** At the unchanged goal $2^{-40}$ in binary64 all 94 terms of He 9, He 21, Be 43 and LiH 76 are accepted **without a retry**, with totals at most 0.3, 0.3, 0.4 and 0.6 of the goal, asymmetry at most $2^{-44}$ and no pair of nodes that needs a charge for a hidden peak. In high precision 0 and 93 are accepted without a retry, 62 and 63 with one.

**What is independent.** The checker's panels do not use the exchange, the cut or the cells. The uncut sum shares the nodes and the map with production. It therefore tests the exchange only and is no evidence for the quadrature.

**Times.** Each default test about 30 s, each `long` test about 5 minutes when it runs alone. For part D this replaces the 30 minutes, and the four exponents of He 5 the six exponents, under [test time](#test-time). Default: binary64 with 5 and 9 sites, binary32, all tests of single formulas. `long`: every run of all 94 terms (He 9, He 21, Be 43, LiH 76), in binary64 and without sanitizers only; sanitizer runs of $P$;
binary128 and MPFR-256, where each of the four exponents is its own test if together they take longer. Panels that take longer than ten seconds are stored as exact dyadics with their uncertainty and command. A test that exceeds its time by a factor of two is split, and no term is dropped silently.

<a id="pair-mutations"></a>
### Mutations

One fault in each row, in order of risk: first those that leave a plausible value with a wrong estimate. Each must fail at the named check, and the check must pass without the fault; a refusal by production alone does not count.

| | Mutation | Required failing check |
| --- | --- | --- |
| 1 | Inner step difference taken from the matrices | Constructed cancellation over the outer nodes |
| 2 | Radius of the outer node left out in the inner integral | Displacements, outer node |
| 3 | Radius of the inner node left out in rule U | Displacements, inner node |
| 4 | Evaluation estimate of $u$ left out at shifted points | Displacements, $u$ |
| 5 | $B$ replaced by the linear term with $\kappa'$ | Displacements, maximum of the density |
| 6 | Displaced Gaussian linear only | Displacements, $y=0$ |
| 7 | Distance of a skipped Gaussian not clamped at zero | Displacements, $\delta_y>y_-$ |
| 8 | Slope from samples without the curvature term | Cell bounds, maximum between samples |
| 9 | Map estimate without $2\lambda$ | Formula of the estimate |
| 10 | New estimate used in the integer decisions | Bitwise comparison of $e$ and status |
| 11 | Rounding of $C^{\mathsf T}S$ charged with $\lvert J\rvert$ | Constructed inner cancellation |
| 12 | Amplitudes of the last mask in place of the composed ones | Exchanged against uncut sum, two stages |
| 13 | Stride 3 fixed | The same |
| 14 | One dropped side of the amplitudes not charged | Cuts made visible, sum of each side at the forced cut |
| 15 | $\beta$ taken at $K+1$ | Cuts made visible, value of $\beta$ at the forced cut |
| 16 | $m_0=\lfloor y+\frac12\rfloor$ | Nearest integer: $m_0=0$ and $f=y$ for the largest $y<\frac12$ |
| 17 | $\sqrt\kappa$ taken at $x_p$ in place of $x_{pn}$ | Panels, index 50 |
| 18 | Rule chosen from $\kappa$ at site 0 | Rule at each node, outer region |
| 19 | Hidden peak between nodes of rule V not charged | Charge of the forced interval |
| 20 | Comparison near the switch ignored | Injected inner values with one wrong rule |
| 21 | Asymmetry measured after the mean | Asymmetry not zero for at least one exponent of LiH 9 |
| 22 | Omitted outer nodes not charged | Tails, outer halo cut by hand |
| 23 | Omitted inner nodes of rule U not charged | Tails, inner halo cut by hand, index 0 |
| 24 | Odd nodes with single weight | Panels |
| 25 | $P$ divided by the weights | Panels; series |
| 26 | Limits of the range removed | Refusal of $\sqrt\zeta=2^{128}$ |
| 27 | Retry halves $h_v$ only | Steps and counts of the retry |
| 28 | Second miss returns data | Retry, refusal |
| 29 | Cross term of the inner sum of rule U left out: error of the inner factor by its position times the Gaussian | Displacements, factor of an inner node, alone and carried to $P$ |
| 30 | Error of the outer factor by its position left out in $P$ | Displacements, outer factor carried to $P$ |
| 27b | Retry halves $\eta$ only, in the sums | Inner values of rule V on the halved grid |
| 31 | Outer alternation reported as zero | Outer steps from the printed factors and inner values |
| 32 | Outer refinement reported as zero | The same |
| 33 | Half of the asymmetry reported | The same |
| 34 | Total before the symmetrization formed with the estimates after it | The same |
| 35 | Dropped amplitudes compared with their limit without the factor $1+2^{-30}$ | Injected amplitudes next to the limit |
| 36 | The same for $q\le\frac12$ | Injected $q$ next to the limit |
| 37 | The same for $\Delta u$ and $\gamma\Delta u$ | Injected interval next to the limits |
| 38 | The same for the charge of the window | Injected charge next to the limit |
| 39 | Inner omission from the end that is nearer before the radii are subtracted | Injected distances with two different radii |

Rows 29 and 30 were added on 2026-12-25 with the implementation. In LiH each of these two lines is only about 2 % of the position charge at the worst element, and all tests of values, records, totals and invariants pass without them.

Rows 27b and 31 to 39 were added on 2026-12-26 after a review of the implementation. It had found that no test formed the steps of the outer sum, the asymmetry and the total before the symmetrization on its own, that decisions were made without the factor of the design, and that the faults first used for the rows 11, 12 and 27 were weaker than the rows. No expectation, ceiling or tolerance of the plan was changed.

**Accept part D** if all tests above pass in the required configurations, no required mutant survives, the budget of the final code for LiH is listed line by line like the one above, and the times are measured.

<a id="part-d-record"></a>
## Part D record

2026-12-25, corrected on 2026-12-26, AI assistance: Pi, Claude Opus 5.6. This is the second implementation; a first one of the same day was lost before it was committed, and none of its code, tests or numbers is used here. The [probe](../../modules/gausslet/tests/test_pair.cpp) prints numbers and records of
[`pair.hpp`](../../modules/gausslet/include/mahoqc/gausslet/pair.hpp) and [`primitives.hpp`](../../modules/gausslet/include/mahoqc/gausslet/primitives.hpp); the
[checker](../../tools/symbolic/pair_gausslet.py) owns all expected values. The [symbolic program](../../tools/symbolic/verify_mapped_gausslet.py) now covers the exact steps of
[`GCM-EQ-109`](../derivations/gausslet/mapped-integrals.md#gcm-eq-109) against the older estimate and of
[`GIN-EQ-106`](../derivations/gausslet/mapped-integrals.md#gin-eq-106) to [`GIN-EQ-114`](../derivations/gausslet/mapped-integrals.md#gin-eq-114), and the two integrals in
[`GIN-EQ-117`](../derivations/gausslet/mapped-integrals.md#gin-eq-117). The counts of roundings, [`GIN-EQ-115`](../derivations/gausslet/mapped-integrals.md#gin-eq-115) and
[`GIN-EQ-116`](../derivations/gausslet/mapped-integrals.md#gin-eq-116) are not symbolic checks. No ceiling and no expected outcome of the plan was changed.

<a id="pair-correction"></a>
**Correction after a review.** An AI-assisted review of the first version found no wrong matrix value, but gaps in the guards and in the evidence. The numbers of this record are those of the corrected version, unless a line says otherwise.

| Gap | What covers it now |
| --- | --- |
| Limits were compared with bounds that lacked the factor $1+2^{-30}$; a distance less its displacement could be too large by a rounding; the inner omission used the radius of the wrong end | Decisions and distances of the [design](../design/gausslet-integrals.md#pair-implementation), each tested with injected numbers on both sides of its limit, in binary64, binary128 and MPFR-256 |
| The searches for $K$ and for the window did not end for goals far beyond the types | Refusal by name: 792 bits accepted and 793 refused at $\rho_s=1$; 793 accepted and 848, 849 and 4095 refused at $\rho_s=16$; 993 refused. Every such call has a time limit of 60 s |
| No test formed the steps of the outer sum, the asymmetry and the total before the symmetrization | [Outer steps](#pair-outer-steps) |
| Mutants 11, 12 and 27 were weaker than their rows | Real mutants, the rounding of rule V by its form, and inner values on the halved grid |
| Cell bounds in every ninth cell; exchange at 20 nodes against all charges; tails only at a halo cut by hand | Every cell and every end; 60 nodes for each exponent against `amplitude` and `rounding` alone; the ordinary halo |

*Before and after.* Both programs were run side by side on all 94 terms of the four systems, on He 5 and LiH 9 at the six indices in binary64, on He 5 in binary32, and on He 5 at the four indices in binary128. All matrices, steps, halos, windows, node counts and retries are bit-identical. The estimates differ by at most $1.2\times10^{-14}$ of their value. One refusal has another message of the same kind: a function
at $2^{50}$ bohr or farther with rule V is now refused as too uncertain, because its points may be wrong by more than one site, and not only at the end.

**Map estimate.** The probes of the map and of the one-body integrals were run beside those built from `e73dddc`, with every command that their checkers send.

- *Map*, 2730 to 2744 rows in each of the four types: positions, $\gamma$, $u_0$, sites, $t$, $e$, status and all other refusals are bit-identical. Only the estimate of `reference` and the radii differ. One decision changed in each type: with one center and the offset $2^{p-2}$ the radius is now bounded
  ($\gamma\varrho<1$) and the position is returned. The test of this refusal now uses the offset $2^p$.
- *One-body integrals*, all groups of tests in the four types: every value, step, halo, window and node count is bit-identical, and only `amplitude`, `position` and the totals are smaller. No request changed between accepted and refused.
- *Estimate against the error.* The largest ratio of the error of $u$ to its estimate is 0.51, 0.51, 0.48 and 0.63 in the four types, where the older estimate gave at most 0.10; position errors reach 0.95 of the radius. The formula is reproduced by the checker from its own sums, for zero to five
  centers, with each term once above three quarters of the total. The term $\lvert f\rvert$ is a rounding of the residual that the radius contains anyway; no test can show its loss.

**Values.** Largest ratio to the limit. An error includes the uncertainty of the checker.

| Quantity | binary32 | binary64 | binary128 | MPFR-256 | Limit |
| --- | --- | --- | --- | --- | --- |
| $P$ against panels, error | 0.00095 | 0.0039 | $8.9\times10^{-4}$ | $8.9\times10^{-4}$ | 1 |
| $P$, uncertainty of the checker, to one eighth of the ceiling | 0.0076 | 0.0076 | 0.0071 | 0.0071 | 1 |
| $P$ at index 93 against [`GIN-EQ-106`](../derivations/gausslet/mapped-integrals.md#gin-eq-106) | – | 0.0027 | – | – | 1 |
| Largest total of these cases, to the goal | 0.111 | 0.203 | 0.081 | 0.081 | 1 |
| Asymmetry, to the ceiling | $4.9\times10^{-7}$ | 0.0034 | $6.4\times10^{-10}$ | $1.5\times10^{-13}$ | 1 |
| Exchanged against uncut sum, to the charges for functions and rounding alone; one stage, two stages | – | 0.027, 0.031 | – | – | 1 |
| The same, to $2^{-44}$ of the scale | – | 0.0075, 0.0050 | – | – | 1 |
| One point for each phase, to charges and $2^{-44}$ or $2^{-84}$ | – | 0.085 | $4.8\times10^{-5}$ | $1.9\times10^{-7}$ | 1 |
| Forced cut, to [`GIN-EQ-110`](../derivations/gausslet/mapped-integrals.md#gin-eq-110) | – | 0.26 | 0.26 | 0.26 | 1 |
| Weights beyond 1 to 24 sites, to their bound | – | 0.21 | 0.21 | 0.21 | 1 |
| Nodes beyond a halo cut at 12 sites: outer, inner | – | $4.1\times10^{-5}$, $3.1\times10^{-5}$ | – | – | 1 |
| Twelve sites beyond the ordinary halo of 41, with the uncertainty of the checker: outer, inner | – | 0.0011, $1.9\times10^{-4}$ | – | – | 1 |
| Position of every node of the four sets of nodes for three maps, to its radius | – | 0.46 | – | – | 1 |
| Inner values on the halved grid by rule V, to their estimate | – | 0.041 | – | – | 1 |
| Twelve nodes beyond the window | – | 0.058 | – | – | 1 |
| Translation, reflection, lengths times two | – | 0.0078, 0.0027, 0.0013 | – | – | 1 |
| Negative eigenvalue | – | $5.5\times10^{-4}$ | – | – | 1 |

The binary64 values are those of He 5 and LiH 9 at the six indices and of the exponent with the switch at the site $-4$, all elements. The estimates are 47 to 340 times larger than the distances; the largest distance from the panels is $3.1\times10^{-15}$ of the scale.
Panels were computed with three orders of Gauss–Legendre rules on half sites, and in $\sqrt\zeta(x'-x)$ where $\sigma<\frac14$. On 27 cores they took 16 s for binary32, 340 s for binary64 and 360 and 350 s for the wide types, and are stored with exact dyadics, uncertainty, request and exponent
in [`pair_panels.json`](../../modules/gausslet/tests/pair_panels.json). The command is `pair_gausslet.py PROBE --precisions P --line FILE --binary64 FILE --stored FILE --panels --jobs N`. The test refuses a stored panel whose request differs from the one that is sent.

In the comparison with the uncut sum the checker evaluates $u$ exactly, so the rounding of $u$ in production is part of the difference, and it still fits. `amplitude` contains the preparation of the line as well, which this comparison does not test. The nodes of rule V at index 50 all lie beyond the sites, where the functions are small; index 93 tests the values among them.

<a id="pair-outer-steps"></a>
**Outer steps.** The checker multiplies the printed factors of the outer sum with the printed inner values, on the first and on the halved grid, and forms both differences, the asymmetry before the mean, the largest element estimate before the symmetrization by [`GIN-EQ-111`](../derivations/gausslet/mapped-integrals.md#gin-eq-111), the mean, and the decision.
Its tolerance is the count of [`GIN-EQ-115`](../derivations/gausslet/mapped-integrals.md#gin-eq-115) for the outer sums, about $10^{-14}$ of the scale, plus $2^{-20}$ of the number. In ordinary cases the differences are themselves at this level and cannot be told from zero. Three attempts with the goal $2^{-4}$, the sites $-1..1$, the core size 0.02 and $\ell=10$ make them visible; they need not be accepted.

| Largest of the three attempts, to the scale | First steps | Half of all steps |
| --- | --- | --- |
| Outer alternation | $1.3\times10^{-3}$ | $1.2\times10^{-4}$ |
| Outer refinement | $1.8\times10^{-3}$ | $9.3\times10^{-5}$ |
| Asymmetry | $2.5\times10^{-3}$ | $1.3\times10^{-4}$ |

The strengths and exponents are 3 with 100, 2 with 3, and 3 with 3000. A second test makes the same checks for He 5 at the goals $2^{-12}$ and $2^{-40}$, LiH 9 and the map of strength 0.7, with both outcomes of the decision. In all of these the largest estimate is on the diagonal, so that the mean does not change it; one attempt with a declared radius of the outer nodes separates the two.
On the halved grid the inner values of both rules are compared with sums of the checker with half of $h_v$ and with the three sets of nodes for half of $\eta$. For rule U the largest ratio to the estimate is 1.0, rounded and below one: at some far node every Gaussian is left out and the whole value is the charge.

*Rounding of rule V.* The field `rounding` equals the checker's value from uncut absolute amplitudes, $\lvert C\rvert^{\mathsf T}\lvert S\rvert$ with the counts of both stages and the mean, within the dropped terms and $2^{-20}$. Among the sites $\lvert J\rvert$ is there down to 0.001 of the absolute sum.

**Displacements.** Largest ratio of the true change to the charge of its line. The displacement is made by the checker; the radius is declared to production for this position alone, all others zero.

| Line | Change / charge |
| --- | --- |
| Factor $1/\sqrt\kappa$ at the largest density, $q=0.45$ | above 0.1 |
| Factor of the inner nodes of rule U, in $J$ | 0.28 |
| The same, carried to one element of $P$ | 0.20 |
| Factor of the outer nodes, carried to one element of $P$ | 0.20 |
| Inner node in the Gaussian of rule U | 1.0 (rounded, below one) |
| Outer node in the Gaussian of rule U | 0.72 |
| Outer node in rule V | 0.84 |
| Evaluation of $u$ at shifted points | 0.77 |
| Rounding of the shifted point, nucleus at 1000 bohr | 0.90 |

The factors are isolated with $\zeta=2^{-60}$, where the Gaussian does not notice the move. Both sums and their factors use the same table in production, so each line needs its own declared radius.

**All terms of the sum**, binary64, goal $2^{-40}$, no retry in any of the 376 matrices, no hidden peak.

| | He 9 | He 21 | Be 43 | LiH 76 |
| --- | --- | --- | --- | --- |
| Largest total, to the goal; plan | 0.174; at most 0.3 | 0.149; 0.3 | 0.219; 0.4 | 0.411; 0.6 |
| Prototype | 0.17 | 0.15 | 0.22 | 0.40 |
| At the index, element | 0, (8, 8) | 0, (20, 20) | 43, (0, 0) | 46, (74, 74) |
| Largest asymmetry, to $2^{-44}$ | 0.022 | 0.016 | 0.057 | 0.141 |
| Largest omitted part, to one eighth of the goal | 0.73 | 0.56 | 0.38 | 0.50 |
| Halo per side; outer nodes | 41; 1081 | 40; 1201 | 39; 1441 | 39; 1837 |
| Time in s, Release, one thread, test with its checker | 12.3 | 14.8 | 20.9 | 36.2 |

**LiH budget of the final code**, measured again after the correction with the same digits, in the form of the [prototype budget](#pair-budget), relative to the scale. The lines were separated with a scratch copy in which all charges but one are zero. The first column is the worst exponent, $\zeta=7.77$ (index 46), and its worst element, the zero-based entry (74, 74); the second the largest value of the line over all exponents and
elements, which belong to different places and must not be added.

| LiH 76 | Worst total | Largest of the line |
| --- | --- | --- |
| Position of the outer nodes | $1.54\times10^{-13}$ | $1.54\times10^{-13}$ |
| Position of the inner nodes, rule U | $1.50\times10^{-13}$ | $1.51\times10^{-13}$ |
| $u$ at shifted points, rule V, and rounding of $y$, rule U | $3.5\times10^{-15}$ | $6.7\times10^{-14}$ |
| Preparation and table of $G_0$ | $2.7\times10^{-15}$ | $8.2\times10^{-15}$ |
| Functions and primitives | $4.9\times10^{-15}$ | $9.7\times10^{-15}$ |
| Dropped amplitudes, primitives and Gaussians | $1.1\times10^{-18}$ | $1.1\times10^{-17}$ |
| Rounding of the inner sums | $1.57\times10^{-14}$ | $2.88\times10^{-14}$ |
| Rounding of the outer sum, the means and the symmetrization | $1.51\times10^{-14}$ | $2.10\times10^{-14}$ |
| Element estimate | $3.46\times10^{-13}$ | $3.46\times10^{-13}$ |
| Steps: larger of $D^2$, refinement and comparison of the rules | $1.09\times10^{-14}$ | $1.71\times10^{-14}$ |
| Omitted: inner nodes, outer nodes and window, separate maxima | $1.64\times10^{-14}$ | $5.64\times10^{-14}$ |
| Enlargement, observed (not added) | $1.1\times10^{-20}$ | $3.3\times10^{-18}$ |
| **Total** | $3.74\times10^{-13}$ | $3.74\times10^{-13}$ |

The eight lines add up to the element estimate; cross terms are below its last digit. The conversion is exact in binary64. The total agrees with the prototype within 2 %. The larger rounding of the inner sums at the worst element is the full count of
[`GIN-EQ-115`](../derivations/gausslet/mapped-integrals.md#gin-eq-115) with the means, which the prototype did not have.

**High precision.** He 5 at the goal $2^{-80}$, both wide types with the same digits:

| Index | Total, to the goal | Steps | Nodes by rule U, V, both |
| --- | --- | --- | --- |
| 0 | 0.081 | first | 2241, 0, 0 |
| 62 | 0.0020 | one retry | 131, 4350, 199 |
| 63 | 0.0020 | one retry | 0, 4481, 137 |
| 93 | 0.0085 | first | 0, 2241, 0 |

These are the predicted outcomes. Index 62 has no panel; its record, steps and acceptance are tested.

<a id="pair-small-sets"></a>
**Small sets of sites.** LiH 9 is refused at the index 0 with the halo of the basis, 41 sites: the omitted part is $1.23\times10^{-13}$, above one eighth of the goal, $1.14\times10^{-13}$, although the total is 0.22 of the goal. The halo is chosen without $P$ (decision P3). With `Accuracy.more_sites = 1` all terms tested are accepted;
the tests of LiH 9 state this, and the refusal without it is a test of its own.

- *Records.* Nodes, steps, halo, window, nodes by rule and the three inner differences before cancellation are recomputed from the request, the nodes and the single changes, also for a map of strength 0.7 at $\zeta=300$ that needs its one retry in binary64. `largest` is compared like every other number in `Work`.
- *Outer region.* With $\zeta=12.5\,\kappa(x_{-4})^2$ in LiH 9, 97 outer nodes use rule U and 1008 rule V. The rule of every node, those beyond the halo included, agrees with the checker's.
- *Lost positions.* One function at $2^{60}$ is refused for both rules; at 1024 bohr and the goal $2^{-20}$ it is accepted and agrees with the origin.
- *Hidden peaks.* With $\gamma=1$, $c=10^{-5}$ each charge of a single node equals the checker's formula. One charged node has rule V chosen and both rules compared ($x=0.880$); nodes with rule U chosen have no charge, also where the compared rule V does not resolve the peak ($x=0.646$ and 0.755). This is the reading of
  [decision P9](../design/gausslet-integrals.md#pair-decisions-1226).
- *Refusals.* Each has a test next to an accepted neighbor. The allowance for underflow, the sum of its losses, the limit $2^{20}$ for the terms and the search of the window are tested as decisions of production with injected numbers, not by a complete request. For a point of rule V beyond the certificate, the accepted neighbor is the full domain.

**Mutations.** All rows of the [table](#pair-mutations) were applied to scratch copies of the final headers, binary64, with the final checker. The unchanged control passed in every group that was used. Each mutant failed at the named check.

| | Failing check | | Failing check |
| --- | --- | --- | --- |
| 1 | records, inner alternation before cancellation | 20 | injected values with one wrong rule |
| 2 | displacements, outer node in the Gaussian; in rule V (two mutants) | 21 | asymmetry before the mean |
| 3 | displacements, inner node in the Gaussian | 22 | nodes beyond a cut halo, outer |
| 4 | displacements, evaluation of $u$ | 23 | nodes beyond a cut halo, inner |
| 5 | displaced factor at the largest density | 24 | panels (refusals of the goal switched off) |
| 6 | displaced Gaussian at $y=0$ | 25 | panels; series (two runs) |
| 7 | Gaussian with $\delta_y>y_-$ | 26 | refusal of $\sqrt\zeta=2^{128}$ |
| 8 | cell bounds, slope between two samples | 27 | outer alternation after a retry; with the outer sum alone the same, with rule U alone the inner values on the halved grid |
| 9 | form of the estimate | 27b | inner values of rule V on the halved grid |
| 10 | stated form of $e$ in the site range | 28 | second miss |
| 11 | rounding of rule V by its form | 29, 30 | displacements, factor of an inner node; outer factor in $P$ |
| 12, 13 | exchanged against uncut sum, two stages | 31, 32 | outer steps, alternation; refinement |
| 14 | forced cut, sum of the dropped amplitudes | 33 | outer steps, asymmetry |
| 15 | forced cut, $K$ and $\beta$ | 34 | outer steps, estimate before the symmetrization |
| 16 | nearest integer, largest $y<\frac12$ | 35 | dropped amplitudes next to the limit |
| 17 | panels, index 50 (refusals of the goal switched off) | 36 | $q$ next to one half |
| 18 | rule at a single node, outer region | 37, 38 | interval; window next to the limit |
| 19 | charge of a hidden peak | 39 | distance from both ends |

- *Row 11* replaces the charge at its call by the same counts times $\lvert C^{\mathsf T}S\rvert$. *Row 12* uses the amplitudes of the one-stage line of the bank that is applied last. In *row 27* the halved grid is made of the nodes of the first step, with half of their factors, in the sums themselves, while steps and counts are reported as in production; row 27b does the same for $h_v$.
- The faults first used for these rows were *proxies* and stay as such: the sign of $S$ dropped inside the function of the charge, every third composed amplitude, and only the reported step and node count of a retry. They fail as well.
- *Which check alone sees them.* The groups of panels and records as they were before the correction were run against 1, 11, 27, 27b and 31 to 34. The panels miss all eight. The records see 1 and 27, both by the inner alternation, and miss the other six.
- With 29 and 30 all other groups of tests that were tried with the first version (panels, outer region, records, asymmetry, invariants) passed, so that only the constructed displacements see them.
- Two more faults were tried: distances without the correction for rounding, and the search for $K$ without its two refusals. Both fail in the tests of formulas.

**Runs.** Development host with other load, private image with Ubuntu 26.04, OpenBLAS with one thread, low priority, 16 tests at a time. The names are those of the map, one-body, pair and sum tests and the symbolic program. The regression suite and the whole suite were not run, and there is no CI run yet.

| Build | Tests passed | Longest |
| --- | --- | --- |
| GCC Release, all types, with `long` | 81 of 81 | 157 s (`gausslet-pair-256-term-63`) |
| GCC Debug with sanitizers, all types, with `long`, without the tests of the map, the one-body integrals and the sum in MPFR-256 | 66 of 66 | 2499 s (`gausslet-pair-256-term-63`) |
| Clang Release, binary32 and binary64 | 35 of 35 | 30 s (`gausslet-pair-53-series`) |
| GCC Debug, binary32 and binary64 | 35 of 35 | 54 s (`gausslet-pair-53-ordinary-steps`) |

These are the runs of the corrected version. *From the run before the correction* come the sanitizer results of `gausslet-map-256`, `gausslet-coulomb-sum-256` and the `gausslet-one-body-256` tests: they passed then, as part of 71 of 71, and were not repeated, because no code that they run has changed. The correction touches only the two headers of the pair factors, their probe and checker, and the registration of their tests.

| Time of the new tests in s | Release | Sanitizers |
| --- | --- | --- |
| binary64: formulas | 10 | 17 |
| exchanged sums, two stages, displacements | 3, 3, 6 | 30, 18, 93 |
| values, records, invariants, lost positions, refusals | 4, 9, 5, 3, 6 | 117, 155, 176, 90, 191 |
| outer steps: constructed cases, ordinary cases | 11, 19 | 157, 239 |
| series, tails at a cut halo, tails at the ordinary halo (mostly the checker) | 31, 30, 25 | 46, 67, 49 |
| binary32: values, refusals | 0.4, 2 | 7, 32 |
| binary128: formulas; indices 0, 62, 63, 93 | 23; 23, 31, 32, 10 | 44; 80, 99, 99, 35 |
| MPFR-256: formulas; indices 0, 62, 63, 93 | 131; 106, 156, 157, 59 | 618; 1416, 2482, 2499, 947 |

With sanitizers every test of $P$ except the formulas in binary64 is a `long` test. In Release all stay within the planned times. In the Debug build without sanitizers the steps of the outer sum took 89 s as one test and were split into the constructed and the ordinary cases; the longer one takes 54 s there. MPFR-256 with sanitizers exceeds the plan: one exponent takes 16 to 42 minutes there, like the one-body tests of part C in the same build (12 to 39 minutes). One exponent cannot be split further, and none was dropped.
All tests ran once per build with the final headers, probe and checker. An earlier complete run of the three builds without sanitizers, before a stated return type in the probe and the split of that test, had passed as well.

**Defects found on the way**, all in the first version of the checker or the probe and none in the sums or charges of production:
the panels in $\sqrt\zeta(x'-x)$ skipped a tiny interval between a nucleus and the numerically located site on it, which their own uncertainty showed in the wide types ($3\times10^{-17}$ in place of $10^{-25}$; all panels were computed again, and the tests of the values repeated); a check of the outer tail accepted a negative charge; a check of the asymmetry of the stored array hid the panels in mutant 25; the probe began a row before a refusal. The correction above changed production itself, but no value. In the wide types the tests need the binary64 line too, because the terms of the sum
are always those of binary64.

**Not tested.** Banks other than W652 against panels; more than nine sites against panels (the 94 terms of the larger sets are checked by their records only); rule V beyond a shortened certificate for more than one domain.

<a id="part-e-plan"></a>
## Part E plan

2026-12-26, AI assistance: Pi, Claude Opus 5.6. Written before any measurement of part E. It covers the three rows of the [promotion table](#promotion) that belong to G1, for W432, W652 and W872 with one stage and unit width,
in binary64. No default is chosen, and passing these screens says nothing about energies: the rows of G2 and G3 stay open for every bank.

The numbers in "Expected" are those of the probes in the [notes](../notes/gausslet/g1-mapped-integrals-notes.md#drafting-checks), where there are any, so this comparison is not blind. An outcome that differs is reported and explained; neither a limit nor an expectation is changed for it.

| Row | What is measured | With which tool | Expected |
| --- | --- | --- | --- |
| Locality, at most $10^{-10}$ | Squared norm of $G_0$ at $\lvert u\rvert\ge8$. By [`GCM-EQ-002`](../formulation/gausslet/mapped-integrals.md#gcm-eq-002) it is the same for each mapped function, with 8 counted in sites, and does not depend on the map | Two ways. The masses of the [G0 checker](../../tools/symbolic/measure_gausslet.py), by quadrature of its own reference line; it was used up to the radius for $2^{-20}$ so far. And the sum over all pairs of the **delivered** amplitudes, with the complementary error function, in high precision | W432 $2.6\times10^{-12}$, passes; W652 $1.6\times10^{-12}$, passes; W872 $3.4\times10^{-7}$, **fails**. Each within a factor of two |
| Weights, at least 0.9 | `weight_ratio()` of the mapped basis, the smallest over all kept sites, for the six maps below | [Production](../../modules/gausslet/include/mahoqc/gausslet/mapped.hpp), against the panels of the [checker of part C](../../tools/symbolic/integrate_gausslet.py) for all sites of the map | All three pass on every map. The notes give no number. W872 may need a larger halo or be refused; a refusal is recorded as **unresolved**, not as passed |
| Terms, at most 100 | Number of terms for $R_{\max}=55$, $\tau_{\max}=4\times10^4$ and $10^{-10}$ per component | [Production](../../modules/gausslet/include/mahoqc/gausslet/coulomb_sum.hpp), against the checker's own step and search for the last nodes | 94, passes. The sum contains no bank, so the row is the same for all three |

*Maps.* The candidate setting $\gamma_0=0.28$, $c_A=\gamma_0/Z_A$, $\ell=B=10$ bohr for the systems of the notes. The product basis has one map for each axis, so the axes across a molecule count as well. Such an axis has one center with the smallest core size, [as formulated](../formulation/gausslet/mapped-integrals.md#gcm-eq-001).

| Map | Centers | Core sizes | Kept sites |
| --- | --- | --- | --- |
| He | 0 | 0.14 | 37 |
| Be | 0 | 0.07 | 43 |
| H$_2$ along | 0 and 1.4 | 0.28 each | 66 |
| H$_2$ across | 0 | 0.28 | 33 |
| LiH along | 0 and 3.015 | 0.28/3 and 0.28 | 76 |
| LiH across | 0 | 0.28/3 | 41 |

Along a molecule the strength is that of the alignment, [`GCM-EQ-003`](../formulation/gausslet/mapped-integrals.md#gcm-eq-003).

*Correction of the plan during the first run.* The first text of this plan put both nuclei at zero for an axis across a molecule. The formulation demands that such centers are merged. The check of the planned number of sites stopped these maps before any
integral, with 63 and 71 sites in place of 33 and 41. The two rows were then corrected; the other results of that run were already known. No limit, expected outcome or number of sites was changed.

*Agreement of the two values.* Locality: the two ways may differ by $10^{-6}$ of the limit $10^{-10}$ plus $10^{-9}$ of the value. Weights: production and checker may differ by $2^{-39}(1+\lvert r\rvert)$ with $r$ the ratio, the uncertainty of the checker included, as in part C. The screen itself is decided on the value with its uncertainty added to the unfavorable side.

*Tests.* The new checker is `tools/symbolic/compare_gausslet.py`; there is no new production code. The tests `gausslet-closure-*` run once for each bank and fail if a value does not agree or if an outcome is not the expected one, the failure of W872 included. They are `long` where they need more than about 30 s.

*Not part of G1.* The cusp coefficient, the margin and outer spacing, the number of functions and the three shares belong to G2 and G3.

<a id="part-e-record"></a>
## Part E record

2026-12-26, AI assistance: Pi, Claude Opus 5.6. The [checker](../../tools/symbolic/compare_gausslet.py) compares the banks. It uses the [probe](../../modules/gausslet/tests/test_one_body.cpp) and the panels of part C and the reference line of G0. No production code was changed or added,
and no default is chosen.

**Bank comparison**, binary64, one stage, unit width. All outcomes are the planned ones.

| Row, limit | W432 | W652 | W872 | Planned |
| --- | --- | --- | --- | --- |
| Squared norm beyond 8 sites, at most $10^{-10}$ | $2.559\times10^{-12}$, passed | $1.627\times10^{-12}$, passed | $3.451\times10^{-7}$, **failed** | $2.6\times10^{-12}$, $1.6\times10^{-12}$, $3.4\times10^{-7}$ (failure) |
| Smallest weight ratio of the six maps, at least 0.9 | $1-1.7\times10^{-7}$, passed | $1-2\times10^{-8}$, passed | $1-7\times10^{-8}$, passed | all pass, no number |
| Terms of the pilot request, at most 100 | 94, passed | 94, passed | 94, passed | 94 |
| **All three rows of G1** | passed | passed | **failed** | as planned |

W872 exceeds the locality limit by a factor of 3451. W432 and W652 use 2.6 % and 1.6 % of it. Passing says nothing about the rows of G2 and G3. For W432 the notes report an error of hydrogen that falls more slowly than for W652; that is not measured here.

- *Locality.* The two ways agree to $2\times10^{-56}$ with the line data of the builds with MPFR and to $4\times10^{-44}$ with those of the checker. These data carry more digits than binary64; the later rounding of the amplitudes to binary64 is not in this number. The sum leaves out pairs of primitives with an overlap below $2^{-320}$; this changes a mass by less than $10^{-93}$. Beyond 4 sites the masses are $1.73\times10^{-9}$, $3.32\times10^{-7}$ and $1.26\times10^{-3}$, those of the
  [G0 record](gausslet.md#part-d-record).
- *Weights.* For all 18 pairs of map and bank the smallest ratio of production agrees with the smallest ratio of the panels within $9\times10^{-14}$, the uncertainty of the checker included; the limit is $3.6\times10^{-12}$. The panels cover all kept sites of each map, up to 76, but the comparison is that of the smallest ratio, not one for each site. The largest ratios are values of the panels only; they are above one by $4\times10^{-7}$ for W432, by less than $5\times10^{-8}$ for W652 and by $1\times10^{-7}$ for W872. No basis was refused, W872 included.
- *Terms.* The checker's own search gives the nodes $-40$ to 52, with the merged term 94 terms, and production has the same number. That production uses these nodes is checked for the same request by the [checker of part B](../../tools/symbolic/integrate_gausslet.py), in the tests of the sum.

| Smallest ratio, as $1-r$ in $10^{-8}$; kept sites; halo | W432 | W652 | W872 |
| --- | --- | --- | --- |
| He, 37 sites | 17 | 2 | 7 |
| Be, 43 sites | 17 | 2 | 7 |
| H$_2$ along, 66 sites | 10 | 1 | 2 |
| H$_2$ across, 33 sites | 17 | 2 | 7 |
| LiH along, 76 sites | 15 | 1 | 4 |
| LiH across, 41 sites | 17 | 2 | 7 |
| Halo per side, all maps | 40 | 39 | 47 |

**Where and how long.** Development host, private image with Ubuntu 26.04, low priority, up to 16 tests at a time. The owner allowed up to 32 cores for this line, which replaces the three threads under [test time](#test-time) for these local runs.

| Tests, time in s | GCC Release, all types | GCC Debug, sanitizers, all types | Clang Release | GCC Debug |
| --- | --- | --- | --- | --- |
| `gausslet-closure-line-W432`, `-W872` | 1.4, 1.4 | 2.3, 2.7 | 14, 14 | 14, 13 |
| `gausslet-closure-locality-*`, each bank | 15 | 15 | 15 | 15 |
| `gausslet-closure-weights-*`, each bank, `long` | 58 to 65 | 77 to 86 | not registered | not registered |
| `gausslet-closure-terms` | 0.1 | 0.2 | 0.1 | 0.1 |

These are times of a run of the closure tests alone. In the [runs for the exit](#part-e-runs), among other tests, the tests of the weights took 61 to 235 s in Release and 82 to 91 s with sanitizers.

The printed values are the same in all four builds, apart from the difference of the two masses named above.

**Negative controls.** Seven faults were declared to the final checker in a scratch run; each failed at the intended check. The line of W432 under the name of W652: the two masses differ. W872 planned as passed: not the planned outcome. Seven sites in place of eight: not within a factor of two. Two nuclei at the same place without merging: number of sites.
Panels of W432 against the basis of W652: weight ratio. A weight limit of one: weight screen. 93 planned terms: number of terms.

**Exact checks added.** The [symbolic program](../../tools/symbolic/verify_mapped_gausslet.py) lacked three items of the [plan](#correctness-questions) that no part had taken up. It now covers the cancellation in [`GCM-EQ-106`](../derivations/gausslet/mapped-integrals.md#gcm-eq-106), with zero for a constant potential and for a constant partner;
the [two-leg expansion](../derivations/gausslet/mapped-integrals.md#both-legs), for densities with two components and any kernel; and the integral of [`GCM-EQ-108`](../derivations/gausslet/mapped-integrals.md#gcm-eq-108). Four changed copies, one fault each, failed at the intended line. The program takes 11 s.
[`GCM-EQ-104`](../derivations/gausslet/mapped-integrals.md#gcm-eq-104) has no exact check, and [`GCM-EQ-107`](../derivations/gausslet/mapped-integrals.md#gcm-eq-107) is tested only numerically, in the [sweeps of part C](#part-c-record).

<a id="exit-criteria"></a>
### Exit criteria of G1

The numbers are those of the [ROADMAP](../../ROADMAP.md). The exit review of 2026-12-26 (Pi, GPT 6.3 astra) accepted part E with minor changes, which are made, and found G1 not ready because of two items: the second reading, and the decision of the owner on criteria 6 and 8. Both have been settled since. The owner accepted G1 on 2026-12-26.

| Criterion | State | Evidence or gap |
| --- | --- | --- |
| 1. References | met | The [sources of the notes](../notes/gausslet/g1-mapped-integrals-notes.md#sources-read) are in the [bibliography](../references/bibliography.md) with checked identifiers. The published versions of the three papers first read as preprints have been [compared](#second-reading) |
| 2. Derivations and formulation | met | [Derivations](../derivations/gausslet/mapped-integrals.md), [formulation](../formulation/gausslet/mapped-integrals.md); all identifiers `GCM`, `GIN` and `CGS` registered |
| 3. Design | met | [G1 design](../design/gausslet-integrals.md) |
| 4. Implementation for every scalar type | met | binary32, binary64, binary128 and MPFR-256 with GCC, binary32 and binary64 with Clang; see the [runs](#part-e-runs) |
| 5. Verification evidence | met | Records of [A](#part-a-record), [B](#part-b-record), [C](#part-c-record), [D](#part-d-record) and E; [second reading](#second-reading) of the sources, made after the exit review |
| 6. Regressions | earlier milestones: met; own cases: do not apply | The regressions of the earlier milestones pass, see the [runs](#part-e-runs). G1 is a library without executable and has no case of its own. The [decision on the G numbers](../notes/gausslet/g0-gausslet-notes.md#g-numbers) puts registered checks in place of cases. It names G0; by owner decision of 2026-12-26 it holds for G1 too |
| 7. Provenance | met | [Derivation map](../provenance/derivation-map.md) |
| 8. Manual | does not apply | G1 adds no executable, input key, output, warning or error of a program. The criterion does not apply for this reason, as for G0 (owner decision of 2026-12-26) |

*Also open:* the tests labelled `long` have run on the development host only. The amendments for the G numbers are still due before the first G regression, sample or executable.

<a id="ci-run"></a>
**CI run of 2026-12-26.** CI starts for pushes to `main` and for pull requests, not for this branch. By owner decision a draft pull request was opened for it before the acceptance. Run 51900220855 tested commit `5d5e702`, which contains G1 and the main line up to M9, on hosted runners with Ubuntu 26.04. Every job that ran succeeded:

| Job | Tests passed | of these named `gausslet-*` | Time of the tests (s) |
| --- | ---: | ---: | ---: |
| `checks` (binary32 and binary64) | 594 of 594 | 60 | 1918 |
| `clang` (binary32 and binary64) | 594 of 594 | 60 | 1133 |
| `full` (all scalar types, sanitizers) | 797 of 797 | 60 | 7763 |
| `full-release` (all scalar types) | 841 of 841 | 104 | 1155 |

The slowest `gausslet-*` test of `full` took 36 s. The whole job took 138 min of its limit of 180 min. The job `long` does not run for pull requests and was skipped, so no `long` test of G1 has a second host. 44 of the `gausslet-*` tests of `full-release` are not among those of `full`; for the pair factors `full` ran 2 tests and `full-release` 18. The other checks of the pair factors with sanitizers are those of the [development host](#part-e-runs).

<a id="handoff-g2"></a>
*Carried to G2:*

- the rows of the [promotion table](#promotion) for G2 and G3; no bank is a default;
- the diagonal rule [`GIN-EQ-005`](../formulation/gausslet/mapped-integrals.md#gin-eq-005), which is formulated but not implemented, and its error with [both legs](../derivations/gausslet/mapped-integrals.md#both-legs);
- the refusal to divide by a weight that is not safely away from zero; G1 only [reports](../design/gausslet-integrals.md#errors-and-determinism) such a weight;
- one convention for the error field that receives the cross term of a product, [decision P8](../design/gausslet-integrals.md#pair-decisions-1226).

<a id="part-e-runs"></a>
### Runs for the exit

Development host with other load, the image and the priority of the bank comparison, 16 tests at a time. Each run came after the last change of code before the exit review. The corrections after the review changed comments and printed text of the two programs of part E, and no computation. The tests that run these programs were then repeated, `symbolic-mapped-gausslet` and `gausslet-closure-*` with the test that prepares a line for them: 8 of 8 passed in each of the first two builds of the table and 11 of 11 in each of the two others.

| Build | Selection | Passed | Wall time in s |
| --- | --- | --- | --- |
| Clang Release, binary32 and binary64 | whole suite | 401 of 401 | 63 |
| GCC Debug, binary32 and binary64 | whole suite | 401 of 401 | 140 |
| GCC Release, all types | whole suite with `long` | 944 of 944 | 3967 |
| GCC Debug with sanitizers, all types | tests without `long` | 569 of 569 | 568 |
| the same | 73 `long` tests, see below, and the 6 tests that prepare their line data | 79 of 79 | 2713 |

The regressions of the lower milestones are part of every whole suite and of the 569 tests. In the runs of the table no test failed or was skipped. The longest test took 1344 s in Release (`scf-symmetry-benzene-512`) and 2699 s with sanitizers (`gausslet-pair-256-term-63`).

*Selection with sanitizers.* The 73 `long` tests are the union of two sets, which share 23 tests:

- the 44 tests that carry the label only in the build with sanitizers;
- the 52 `long` tests of G1, among them the four exponents of $P$ in MPFR-256. The other 31 of the 83 tests of G1 are in the 569. The tests of G1 are `symbolic-mapped-gausslet` and those named `gausslet-map-*`, `gausslet-coulomb-sum-*`, `gausslet-one-body-*`, `gausslet-pair-*` and `gausslet-closure-*`.

The other 295 `long` tests ran in Release only:

- 249 of G0. By owner decision of 2026-12-26 the `long` grids of G0 run in Release only, now and in later milestones, and get no separate limit for sanitizers. They ran so at the [exit of G0](gausslet.md#g0-closure) too. The 21 tests of G0 that are `long` only with sanitizers are not among them: they are part of the 44 above and ran with sanitizers.
- 46 of other modules. By owner decision of 2026-12-26 Release is enough for them in G1. G1 changed no code of these modules; of the modules they use it changed only `core`, by `asinh`, `expm1` and `log1p`. Their tests without the label `long` ran with sanitizers.

An earlier attempt to run every `long` test with sanitizers was stopped before its end, after ten grids of G0 had reached their limit of 1800 s. It is not one of the runs of the table, and none of its results is used.
