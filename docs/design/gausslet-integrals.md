# G1 design: mapped basis, integrals and Coulomb sum in `gausslet`

2026-12-24 (reviewed 2026-12-24; accepted by the owner with G1 on 2026-12-26; part A is
implemented in [`map.hpp`](../../modules/gausslet/include/mahoqc/gausslet/map.hpp), part B in
[`coulomb_sum.hpp`](../../modules/gausslet/include/mahoqc/gausslet/coulomb_sum.hpp), part C in
[`mapped.hpp`](../../modules/gausslet/include/mahoqc/gausslet/mapped.hpp) and
[`one_body.hpp`](../../modules/gausslet/include/mahoqc/gausslet/one_body.hpp) and part D in
[`primitives.hpp`](../../modules/gausslet/include/mahoqc/gausslet/primitives.hpp) and
[`pair.hpp`](../../modules/gausslet/include/mahoqc/gausslet/pair.hpp), see the records of [A](../verification/gausslet-integrals.md#part-a-record),
[B](../verification/gausslet-integrals.md#part-b-record), [C](../verification/gausslet-integrals.md#part-c-record) and [D](../verification/gausslet-integrals.md#part-d-record); the
design of the pair factors of 2026-12-25 follows the [owner decisions](#pair-decisions) of that day). [Notes](../notes/gausslet/g1-mapped-integrals-notes.md),
[formulation](../formulation/gausslet/mapped-integrals.md),
[derivations](../derivations/gausslet/mapped-integrals.md),
[verification](../verification/gausslet-integrals.md). It extends the
[G0 design](gausslet.md), whose contracts on ownership, checked sizes and
precision stay in force.

## Module and layering

G1 extends the module `gausslet`. Everything here is one-dimensional
mathematics of the same functions, needs the internals of the certified line,
and depends only on `core` and `linalg`. A second module would have to publish
those internals or repeat them.

Nuclei enter as plain numbers: positions on the axis in bohr and positive core
sizes. The module knows no element, charge, molecule or unit conversion. G2
needs `system` for these, so the three-dimensional basis belongs to a new module
in a higher layer, to be fixed in G2. No shared module changes in G1.

## Data types and API

All in `mahoqc::gausslet`, headers under `modules/gausslet/include/mahoqc/gausslet/`.
Names are proposals.

| Header | Content | Part |
| --- | --- | --- |
| [`map.hpp`](../../modules/gausslet/include/mahoqc/gausslet/map.hpp) | `MapSpec<Real>` (centers, core sizes, $\gamma$, $\ell$, $u_0$; without centers there is no $\gamma$); `CoordinateMap<Real, Work>` with `reference(x)`, `density(x)` (value and two derivatives), `position(u)` with an estimated error radius; `align(...)` for [`GCM-EQ-003`](../formulation/gausslet/mapped-integrals.md#gcm-eq-003); `sites(map, margin)` with centers and `sites(map, lower, upper)` without, for [`GCM-EQ-004`](../formulation/gausslet/mapped-integrals.md#gcm-eq-004) | A |
| [`coulomb_sum.hpp`](../../modules/gausslet/include/mahoqc/gausslet/coulomb_sum.hpp) | `SumRequest<Real>` (tolerance per component, $R_{\max}$, least last node $\tau_{\max}$); `coulomb_sum<Work>(request)`; `GaussianSum<Real>` with exponents, weights, step, node range, computed $\varepsilon_a$, $\varepsilon_l$, $\tau_+$, and [two estimates](#sum-evaluation) of the rounding error | B |
| [`mapped.hpp`](../../modules/gausslet/include/mahoqc/gausslet/mapped.hpp) | `Accuracy` (goal in bits, optional extra halo and window); `MappedBasis<Real, Work>`: immutable, owns a line at unit spacing, a map and a consecutive site range; sites, weights, tabulated nodes; `Quadrature<Work>` | C |
| [`one_body.hpp`](../../modules/gausslet/include/mahoqc/gausslet/one_body.hpp) | `kinetic(basis)`, `position_power(basis, m)` for $m\le2$, `gaussian_factors(basis, exponents, centers)`, each returning `OneBody<Real, Work>` | C |
| [`pair.hpp`](../../modules/gausslet/include/mahoqc/gausslet/pair.hpp) | `pair_factors(basis, exponents)`, returning `PairFactors<Real, Work>` ([design](#pair-factors)) | D |
| [`primitives.hpp`](../../modules/gausslet/include/mahoqc/gausslet/primitives.hpp) | Internal to `pair.hpp`: the stored line as one sum of equal primitives, its cuts, its local bounds and its weights beyond a halo | D |

- `Work` is the [preparation type](#accuracy-goals): binary64 for binary32, otherwise `Real` itself. Any other
  choice does not compile. `reference` returns $u$ with its evaluation estimate and the coarser decision estimate (G1 part D), `position` the rounded
  position, the unrounded position in `Work`, and a radius for each. `align<Work>(...)` returns the stored map, the
  site of the second center, the decision with $t$ and $e$, and the distances (clarified in implementation (G1 part A)).
- Results are column-major arrays owned by the caller's value type. Factors for
  several exponents are one array with the exponent as last index. The merged
  term of the sum is its first term, so callers treat all terms alike.
- Every integral result carries a `Quadrature` record: steps, node counts,
  halo and window, the even/odd difference, the separate estimates of the
  [error table](#error-control), whether the step was halved, the largest entry before the conversion to `Real` and the scale. All its numbers are in `Work`.
- *One-body results* (clarified in implementation (G1 part C)). The basis owns its line and the goal, so all integrals of one basis share both. Matrices are
  stored complete, not as triangles: the upper triangle is computed and copied, so the symmetry is exact. There is one record for each matrix, in `Work`.
  With several centers the exponent runs faster than the center. Each number is rounded once to `Real`; the rounding is in the estimate.
- Weights are signed. `MappedBasis` reports them and the smallest ratio of a
  weight to its leading value. Pair factors are returned **without** division by
  the weights; G2 divides after its own check.
- The basis and all integrals are real. Orbitals may be complex later: G1 returns
  matrices over `Real` that act on complex coefficients without change.
- Quadrature works on arbitrary consecutive site ranges and any center, so
  several atoms per axis, off-site nuclei and later point charges need no new
  interface.

## Algorithms

<a id="stored-map"></a>
**One stored map.** The map is defined by its centers, core sizes, $\gamma$, $\ell$ and $u_0$ as stored in `Real`.
All later evaluations, and the checker, take exactly these numbers. For binary32 they are
evaluated in the [preparation type](#accuracy-goals) binary64, for the other types in `Real`. Below, $\epsilon_{\rm p}=2^{-p}$ is the unit
roundoff of the type of the evaluation with $p$ significand bits, $N$ the number of centers, and
$A(x)$ is one plus the sum of the absolute terms of $u(x)$: $|x|/\ell$, each
$|\operatorname{arsinh}|/\gamma$ and $|u_0|$. The **evaluation estimate** of a computed $u(x)$, also after subtraction of a target, is
$2(4N+5)\epsilon_{\rm p}A(x)$, always in this form, also where the arithmetic happens to be exact.

*Sharper estimate* (G1 part D, [owner decision](#pair-decisions) of 2026-12-25). The evaluation estimate becomes
[`GCM-EQ-109`](../derivations/gausslet/mapped-integrals.md#gcm-eq-109), which counts the roundings of each term separately. The formula above stays in use for all
[integer decisions](#integer-decisions), under the name *decision estimate*: in both overloads of `sites`, with the movement of the window, and in the alignment count. The terms of the new estimate are multiplied by $\epsilon_{\rm p}$ before they are added, so that the bracket cannot overflow. What changes and what does not, for normal cases inside the limits of the equation:

| Quantity | Change |
| --- | --- |
| Estimate returned by `reference`, both radii of `position` | smaller; new formula with $\lvert f\rvert$ at a target |
| Positions, rounded and unrounded | bit-identical: the stop $4\epsilon_{\rm p}A(x)$, the bracket and the steps do not use the estimate |
| $\kappa_-$, with its factor $1-2(4N+5)\epsilon_{\rm p}$, and the enlargement of the radii | unchanged |
| $t$, $e$ and status of alignment and site ranges, thus $\gamma$, $u_0$ and all sites | bit-identical |
| Position and amplitude estimates of part C | smaller; values bit-identical where the steps, the halo and the window are the same. A request that was refused or halved only because of these estimates may now pass |

The assumption on $\lambda$ is unchanged: 1 in binary64, 3 in binary128, $\frac12$ in `mpfr`. The older formula had room for more than 6 units with one center; the new one has none beyond $\lambda$. The assumption thus
carries more weight, and the samples in the [record](../verification/gausslet-integrals.md#part-a-record) reach 0.50, 2.91 and 0.50 units.

*Basis of the estimate* (clarified in implementation (G1 part A)). The inverse hyperbolic sine is that of
[`core`](scalar-types.md). Nothing guarantees its accuracy except for `mpfr`, where it is correctly rounded. The estimate is therefore
**conditional**: assume an error of at most $\lambda$ units in the last place. For a normal result that is a relative error of at most $2\lambda\epsilon_{\rm p}$.
The working assumption is $\lambda=1$ in binary64 and $\lambda=3$ in binary128; correct rounding is $\lambda=\frac12$. To first order in $\epsilon_{\rm p}$, on the
longest path to the result:

| Contribution | Units of $\epsilon_{\rm p}$ |
| --- | --- |
| $x-X_A$ and division by $c_A$; the relative condition number of $\operatorname{arsinh}$ is at most one | 2 |
| $\operatorname{arsinh}$ | $2\lambda$ |
| sum over the centers | $N-1$ |
| division by $\gamma$, addition of $x/\ell$, subtraction of $u_0$ | 3 |
| Total | $N+4+2\lambda$ |

This is at most $8N+10$ for $\lambda\le(7N+6)/2$, thus for up to 6.5 units with one center; at $\lambda=3$ it is $N+10$. Without centers three
operations remain. The rounding errors of $A(x)$ itself are of second order. The subtraction of a target rounds the small
residual only and adds one unit of the residual. The target counts as an exact number of the type of the evaluation. If the caller has rounded it before, that error
is the caller's and is not in the estimate, however large the target is.

<a id="map-range"></a>
*Range* (clarified in implementation (G1 part A)). Let $\eta$ be the smallest positive number of the type of the evaluation. An operation whose
result underflows is wrong by at most $\eta/2$. Before the division by $\gamma$ this error is harmful, because $1/\gamma$ magnifies it. The function therefore refuses
$\gamma<\eta/(2\epsilon_{\rm p})$, for the requested strength, for the stored one, and before either is used. In the IEEE types the limit is the smallest
normal number. `mpfr` has no subnormal numbers, and the limit is $2^{p-1}$ times the smallest number. A strength at or above the limit magnifies each such error to at
most $\epsilon_{\rm p}$: one unit for the division by $c_A$, $2\lambda$ for a subnormal $\operatorname{arsinh}$, one for a sum in `mpfr`. These are at most $N(2\lambda+2)$ units, they
belong to the one in $A(x)$, and the estimate covers them for $\lambda\le3$. An underflow in $x/\ell$ or after the division by $\gamma$ is not magnified. For
binary32 the limit is that of binary64, so subnormal strengths of binary32 are allowed.

A difference $x-X_A$ is exact where it is subnormal. In `mpfr` it can vanish or be rounded to $\eta$ although the numbers differ, and the division by $c_A$ can
magnify that to any size. A difference of magnitude at most $\eta$ is refused unless it is exact; zero at a center is exact. An overflow anywhere is a
numerical failure, never a zero contribution: this includes the distance $\rho$ in the density, which is tested before its reciprocal is formed. Nothing is rescaled.

The relative accuracy of $\kappa'$ and $\kappa''$ holds only if no intermediate result underflows. For example binary64 with $x=c=2^{400}$, $\gamma=2^{-1000}$ and
$X=0$ returns zero for $\kappa''\approx1.1\times10^{-61}$, because $\rho^{-3}$ underflows before the division by $\gamma$. Conversely an overflow of a derivative that the caller does not
need is refused as well. The inverse map uses only $\kappa$ but the same function, so a first center with $c=2^{-400}$ is refused by it in binary64. No use in G1 comes near these sizes.

**Map input.** Core sizes, $\gamma$ and $\ell$ are positive; centers, offset and
site labels may have any sign. A builder sets $c_A=\gamma_0/Z_A$ outside this module.
`align` keeps the core sizes and lowers only the $\gamma$ of the axis through the two
nuclei ([`GCM-EQ-003`](../formulation/gausslet/mapped-integrals.md#gcm-eq-003));
transverse axes keep $\gamma_0$. Its details:

- $u_0$ puts the first center on site zero. For one center, and for more than two, $\gamma=\gamma_0$.
- For two centers $R=|X_2-X_1|$ is formed from the stored centers. The count $n$ follows from
  $t=R/\ell+\Lambda/\gamma_0$ and the [decision table](#integer-decisions) with the estimate
  $e=26\epsilon_{\rm p}(1+t)$; then $\gamma=\Lambda/(n-R/\ell)$. The longest path to $t$ has the difference, the division by $c_A$, the inverse hyperbolic sine, and
  one sum, one division and one sum: $5+2\lambda$ units, 11 at $\lambda=3$, and at most $2(2\lambda+1)=14$ units from underflow (clarified in implementation (G1 part A)).
- After a tie the true $t$ can exceed $n$ by up to $2e$. Since $\gamma/\gamma_0=(t-R/\ell)/(n-R/\ell)$, $\gamma$ can then exceed
  $\gamma_0$ by up to $2e\gamma_0/(n-R/\ell)$. This is not $e$: it grows as the denominator shrinks. With the rounding of
  the division we allow $3e\gamma_0/(n-R/\ell)$ and one rounding to `Real`. The function refuses if the computed $n-R/\ell$ is not
  positive or if $3e/(n-R/\ell)>2^{-10}$ (a proposed limit).
- If the result is below $\frac34\gamma_0$ the function refuses. This happens when the nuclei
  are only a few sites apart, and the caller must choose another $\gamma_0$ (a proposed limit).
- It returns the map with $\gamma$ and $u_0$ rounded to `Real`, the site $n$ or $-n$ of the second center, the status of the decision, and for every
  other center the distance from its nearest site in units of sites. Unless there are exactly two centers the returned site is zero and has no meaning (clarified in implementation (G1 part A)).
- The one rounding of $\gamma$ to `Real` must stay within the unit roundoff of `Real` relative to $\gamma$. A subnormal binary32 result can break this and move the second center off
  its site; it is then refused before use. A subnormal strength that is representable passes (clarified in implementation (G1 part A)).
- The distance is the smaller of the distances of the computed $u$ to its floor and to its ceiling, so it lies in $[0,\frac12]$ for every size of $u$ (clarified in implementation (G1 part A)).

**Site range.** The lowest site is the ceiling of $u$ at the lower end, the highest the floor of
$u$ at the upper end, both by the decision table with $t=u$ and $e$ the evaluation estimate. With centers the
end $\min_AX_A-B$ or $\max_AX_A+B$ is itself rounded, so $\epsilon_{\rm p}\kappa|x|$ at that end is added to $e$. Without centers the caller gives the
two ends, which are exact. A map with centers takes a margin and a map without centers takes two
ends; the other combinations are refused. A range without a site is refused, and so is a count of
sites that the site type cannot hold. An end that overflows is a numerical failure.

<a id="integer-decisions"></a>
**Integer decisions.** A computed $t$ with estimate $e$ stands for the interval from $t-e$ to $t+e$. The
integers in it decide. The first row that applies, read from the top, is used:

| Integers in the interval | Condition | Outcome | Alignment count | Lower end | Upper end |
| --- | --- | --- | --- | --- | --- |
| any | $t$ or $e$ not finite, or the result outside the range of the site type | refused | none | none | none |
| none | none | inside | ceiling of $t$ | ceiling of $t$ | floor of $t$ |
| one, $m$ | $e<\frac14$ | tie | $m$ | $m$, site kept | $m$, site kept |
| one | $e\ge\frac14$ | ambiguous | error | error | error |
| two or more | none | ambiguous | error | error | error |

Without an integer in the interval the ceiling and floor of the true value are certain, provided the estimate holds. For a tie
$|t_{\rm true}-m|\le2e<\frac12$, so $m$ is the nearest integer. To keep the site then is a **convention**. It does not follow
from the closed box of [`GCM-EQ-004`](../formulation/gausslet/mapped-integrals.md#gcm-eq-004), because the true value may
lie just outside. The record states inside or tie for each decision, with $t$ and $e$. An ambiguous decision is not refined; the function fails
and reports $t$ and $e$, and the caller may use a wider type. The interval is closed, so a distance equal to $e$ is a tie.
A negative $e$ is refused like one that is not finite. The site type is symmetric: its smallest number is not used (clarified in implementation (G1 part A)).
The refusals of alignment after this step (denominator, $\frac34\gamma_0$)
and of an empty range are separate.

**Inverse map.** Solve $u(x)=u$ by Newton steps within a bracket, with a bisection
at least every third step. The iterate with the smallest residual is kept, so a
root exactly on a bracket end is not lost. The first bracket grows by doubling around the first center, or around
zero without centers; its ends count as iterates. Stop when

1. the smallest computed residual is at most $4\epsilon_{\rm p}A(x)$, or
2. the ends of the bracket are neighbors in the type of the evaluation.

The stopping residual is counted separately from the evaluation estimate (clarified in implementation (G1 part A)). The first case leaves a computed residual of
at most $4\epsilon_{\rm p}A(x)$, and with the table above a true residual of at most $(N+8+2\lambda)\epsilon_{\rm p}A(x)$ to first order. The
[verification plan](../verification/gausslet-integrals.md#returned-position) allows $16\epsilon_{\rm p}A(x)$ in binary64. The count stays within it for up to six centers at $\lambda=1$
and for up to two at $\lambda=3$; beyond that it neither proves nor excludes that the limit is kept, and the trial maps are measured. In binary128 the limit is
$2^{13}\epsilon_{\rm p}A(x)$, far above the count. The verifier tests the true residual on its own. The second case is normal, not a failure. Between neighbors $u$ changes by the spacing of the numbers times $\kappa$, which at a
large $|x|$ can be far above the rounding error of $u$; adjacent positions can then straddle the root with neither residual small. After $4p+64$ steps without
either case the function fails. The first bracket has the width $1/\kappa$ at its start and doubles. The doublings count as steps, so a root farther than
about $2^{4p+64}$ such widths is refused, and a nearer one may be if too few steps are left (clarified in implementation (G1 part A)). The result is rounded **once** to `Real`.

Let $\varrho$ be an upper bound of the
**true** residual and $\kappa_-$ a lower bound of the density at the result, with
$\gamma\varrho<1$; without centers $\gamma\varrho$ is zero. By [`GCM-EQ-102`](../derivations/gausslet/mapped-integrals.md#gcm-eq-102)
the position is then wrong by at most $\varrho/[\kappa_-(1-\gamma\varrho)]$.

A computed residual, even a computed zero, is not $\varrho$. $\varrho$ must contain the errors of
the inverse hyperbolic sine, of the sum with its cancellation at large $|u_0|$, and of the subtraction. G0
encloses arithmetic and roots but not this function. We propose for $\varrho$ the computed absolute residual plus the
evaluation estimate above, and for $\kappa_-$ the computed density times $1-2(4N+5)\epsilon_{\rm p}$. A position or
radius outside the range of `Real` is a numerical failure.

*Two positions, two radii* (clarified in implementation (G1 part A)). `position` returns the unrounded $x$ in the type of the evaluation with the radius
$\varrho/[\kappa_-(1-\gamma\varrho)]$, and $x$ rounded to `Real` with that radius **plus** the displacement of the rounding, rounded upward to `Real`. Both are enlarged by a few roundings and
one step to the next number, which also covers an underflow. A caller charges the radius of the number it uses: nodes of later parts use the
unrounded position and its radius, stored or reported positions the other pair. For binary32 the two radii differ by many orders of magnitude; otherwise the positions are equal. A radius
is a **computed estimate**, not an enclosure,
and is called so in the interface. The checker tests it against higher precision. A certified radius
would need an enclosure of the inverse hyperbolic sine and is not needed for the pilot.

**Reference table.** Rule U uses nodes $p\eta$ with $1/\eta$ an integer, so one
table of $G_0$ and $G_0'$ at the multiples of $\eta$ serves all sites by shifting. It is
computed once by the certified evaluator and carries its error bounds. It must cover the
halo below; the domain of the line is chosen accordingly.

**One-body integrals.** $T$ by [`GIN-EQ-002`](../formulation/gausslet/mapped-integrals.md#gin-eq-002),
powers and weights by [`GIN-EQ-001`](../formulation/gausslet/mapped-integrals.md#gin-eq-001),
Gaussian factors by rule U if $\sigma=\kappa(A)/\sqrt{2\zeta}\ge1/5$ and by
rule V otherwise. Each is a sum of outer products over the nodes, computed by the
matrix product of `linalg`, with the weights applied to one factor. Rule V evaluates
$G_0$ at general points. The powers are $m=0$, 1, 2. Higher powers are refused in G1,
because their tails, scales and overflow have not been analyzed.

*Form of the sums* (clarified in implementation (G1 part C)). $T$ is half the sum of $B_iB_j$ with $B=\kappa G'+\kappa'G/(2\kappa)$, which is
[`GIN-EQ-002`](../formulation/gausslet/mapped-integrals.md#gin-eq-002) unchanged and makes $T$ positive semidefinite up to rounding. In each matrix the errors of
all elements are bounded together: with weights $w_p$, functions $f_i$ and their errors $e_i$ the Cauchy–Schwarz inequality gives at most $2\sqrt{SE}+E$, where $S$ and $E$ are the largest
column sums of $|w|f^2$ and $|w|e^2$. A rule with step $\eta$, its half and its quarter are made of four sets of nodes, each a complete rule with step $2\eta$ or, for the
midpoints, $\eta$ and $\eta/2$. Averages of them give the finer rules, so no node is evaluated twice; the fourth set is made only when a halved rule is checked.

**Pair factors.** [`GIN-EQ-105`](../derivations/gausslet/mapped-integrals.md#gin-eq-105): the
outer sum by rule U, the inner by rule U or V according to the width **at each
outer node**. The absolute outer weights times the estimated inner error are charged to the result.
The asymmetry before symmetrization is recorded and limited; a symmetric matrix alone proves nothing. The rest of the method is in the [next section](#pair-factors).

<a id="pair-factors"></a>
## Pair factors: method and estimate

Design of 2026-12-25 for [`pair.hpp`](../../modules/gausslet/include/mahoqc/gausslet/pair.hpp), after the [cost pilot](../verification/gausslet-integrals.md#pair-pilot). What the implementation
decided where this text was silent is listed [below](#pair-implementation).

**Result.** `PairFactors<Real, Work>` holds the complete $n\times n$ matrices as one column-major array with the exponent as last index, in the order of the request. These are one-dimensional factors: LiH needs
$94\cdot76^2$ numbers, 4.3 MB in binary64. They are **not** divided by the weights. The value is the mean of $P_{ik}$ and $P_{ki}$, rounded once to `Real`, and the upper triangle is copied, so symmetry is exact. The largest $|P_{ik}-P_{ki}|$ before the mean, divided by the scale, is the
*asymmetry*.

Each exponent has a record in `Work`: a `Quadrature`, and in addition the accepted $h_v$, the inner and the outer difference, the inner and the outer refinement, the comparison of the rules, the asymmetry, and the numbers of accepted outer nodes with rule U, with rule V and in the comparison.
In the `Quadrature`, `step` is the accepted $\eta$ of both levels, `window` the count $n_v$ for the first $h_v$, `halo` that of the basis, and `nodes` the number of accepted main outer nodes, without $F$ and without the checks.
The rule at each node is visible to the test probe only.

**Rule V** uses the exchanged sums [`GIN-EQ-108`](../derivations/gausslet/mapped-integrals.md#gin-eq-108) with the composed amplitudes for any number of stages. For each outer node:

1. Form the points $x_{pn}=x_p+v_n/\sqrt\zeta$; no inverse map is needed. Evaluate $u$ and $\kappa$ there once for all sites.
2. Form $y=L_su$, then $\lfloor|y|\rfloor$ and the remainder $|y|-\lfloor|y|\rfloor$, both exact. If the remainder is above $\frac12$, add one to the integer and subtract one from the remainder, again exact. Restore the sign. This gives $m_0$ and $f$. Adding $\frac12$ first and then rounding down is wrong just below a half integer.
3. Add the primitives $m_0-K$ to $m_0+K$ to the column $S_{\cdot p}$ by [`GIN-EQ-109`](../derivations/gausslet/mapped-integrals.md#gin-eq-109). Rows outside the stored range are skipped.
4. After all nodes, one product with $\mathcal Ac^s_{m-L_sk}$ gives $J$ for all sites.

With a goal of $b$ bits, $K$ is the smallest integer with $\beta\le2^{-(b+17)}$, and $M$ the smallest radius for which the absolute sum of the dropped amplitudes on both sides is at most $2^{-(b+17)}$; [`GIN-EQ-110`](../derivations/gausslet/mapped-integrals.md#gin-eq-110) is charged in every case.
For W652, one stage, at $2^{-40}$ this gives $K=9$, thus 19 primitives. This count belongs to that line only. There is no interpolation table.

**Rule U and the outer sum.** The Gaussian is evaluated between each outer node and the inner nodes with $|y|\le Y$, $Y^2=(b+20)\ln2$; the rest is charged. Inner nodes, outer nodes and their factors $X$ come from the table that the basis already has.

**Blocks.** The contracted dimension of $C^{\mathsf T}S$, of the inner product of rule U and of the outer product is cut at 128. Each block product is formed from zero by `linalg` and then added. Handing the running sum to the next product does not give the count of
[`GIN-EQ-115`](../derivations/gausslet/mapped-integrals.md#gin-eq-115).

**Estimate for each element.** Next to $J$ the function builds **one** matrix $e^J$ with everything below, and forms [`GIN-EQ-111`](../derivations/gausslet/mapped-integrals.md#gin-eq-111) by further products. $\lambda_\kappa=N+12$ is the count of the density for $N$ centers.

| Charge | Rule V | Rule U |
| --- | --- | --- |
| Outer position $r_p$ | in $\delta_x$ of [`GIN-EQ-112`](../derivations/gausslet/mapped-integrals.md#gin-eq-112) and in $e^X$ | in $\delta_y$ of [`GIN-EQ-114`](../derivations/gausslet/mapped-integrals.md#gin-eq-114) and in $e^X$ |
| Inner position $r_q$ | none | in $\delta_y$ and in the inner $e^X$ |
| $u(x_{pn})$, shift, local fraction | $E$, $\delta_{\rm s}=\epsilon_{\rm p}(\lvert x_{pn}\rvert+5\lvert v_n\rvert/\sqrt\zeta)$, $\delta_{\rm y}=\epsilon_{\rm p}\lvert u\rvert$ | none |
| Preparation of $G_0$ | $\mathcal A^+(w_0+\sum_m r_m)+(r_{\mathcal A}+\epsilon_{\rm p}\mathcal A^+)\sum_m\lvert c^s_m\rvert$ with $w_0=$ `weighted[0]`, the storage radii $r_m$ of the amplitudes, the radius $r_{\mathcal A}$ and the upper value $\mathcal A^+$ of $\mathcal A$ | error bounds of the table, grid argument included |
| Functions | $4v^2+2\lambda_{\rm e}+6+\lambda_\kappa$ units of an upper bound of $\lvert G_k\rvert$ that includes its error; primitives by the [count](../derivations/gausslet/mapped-integrals.md#gin-eq-110) | $y^2+1+2\lambda_{\rm e}$ units of the Gaussian, times $\lvert\hat X\rvert+e^X$; $\lambda_\kappa+4$ units in $e^X$ |
| Dropped | [`GIN-EQ-110`](../derivations/gausslet/mapped-integrals.md#gin-eq-110) | Gaussians beyond $Y$ |
| Rounding | $S$, and $C^{\mathsf T}S$ in blocks; means of even and odd nodes | inner product in blocks; the same means |

Errors that belong to $v_n$ are weighted with $(h_v/\sqrt\zeta)e^{-v_n^2}\sqrt\kappa$ and added over $n$ without sign. The slope and size of $G_k$ come from the [proved cell bounds](../derivations/gausslet/mapped-integrals.md#gin-eq-113), made once for the basis: cells of $1/16$, samples at distance $1/128$, evaluated with all stored
amplitudes and charged with their evaluation errors.

- *Which cell.* The one with the index $\lfloor16y/L_s\rfloor-16k$, with the exact quotient of the computed $y$ by the stride. Find the floor by exact integer and remainder arithmetic, or take the largest bounds over all cells that are possible.
- A rounded $u-k$ or $y/L_s$ alone does not decide. The motion of the point alone needs [no adjacent cell](../derivations/gausslet/mapped-integrals.md#gin-eq-112).

*Rules for the charges.*

- $\lambda_{\rm e}$ is the [assumption for `exp`](../derivations/gausslet/mapped-integrals.md#gin-as-002): 1, 3 and $\frac12$ units in the last place for binary64, binary128 and `mpfr`, separate from $\lambda$ of $\operatorname{arsinh}$. First-order counts are estimates.
- A product of computed factors $a$, $b$ with errors $e_a$, $e_b$ is charged with $|a|e_b+e_a(|b|+e_b)$, plus its own rounding unless the count of the sum contains it.
- Every mean averages the errors of its two operands and adds $\epsilon_{\rm p}$ times the mean of their absolute values for the addition. An inexact halving is charged separately. The means of even and odd inner nodes enter $e^J$; those of the outer nodes and the symmetrization enter the element estimate.
- $\nu\epsilon_{\rm p}<1$ in [`GIN-EQ-115`](../derivations/gausslet/mapped-integrals.md#gin-eq-115) is required.

*Arithmetic of the bounds.* Bounds are held in binary64 for every `Work`. These rules cover the arithmetic on the estimates, not the validity of first-order models.

| Subject | Rule |
| --- | --- |
| Range of the request | $\sqrt\zeta$, all $\kappa$ and $\ell$ lie in $[2^{-127},2^{127}]$, otherwise refusal |
| Before the conversion | Signed differences, arguments of exponentials, distances, denominators and scales are formed in `Work` |
| Density | $B$ in its second form, without cancellation; $q=0$ without centers. $q$ and the displacement use an upper $\kappa$ that contains the error of the density. $q\le\frac12$ is tested before use |
| Direction | Lower bounds for positive denominators, and for distances in decreasing bounds. $1-e^{-t}$ is formed with `expm1` |
| Decisions | Guards, cuts and window are decided on conservative inputs. A later inflated total does not repair an earlier branch |
| Inflation | One factor $1+2^{-30}$ before a comparison or a report, for normal nonnegative binary64 arithmetic |
| Its condition | Fewer than $2^{22}$ equivalent binary64 roundings, so that their relative effect is below $2^{-30}$. Otherwise wider or directed arithmetic, or refusal |
| How to count | With multiplicity, not depth: the larger count for a sum, the sum of the counts for a product, plus one for the operation. Conversions and the evaluation errors of the inputs count too |
| Intermediates | All finite. Conversions to integers are exact, $i^2$ included |
| Powers | Base, ratio, reciprocal, powers and table of [`GIN-EQ-109`](../derivations/gausslet/mapped-integrals.md#gin-eq-109) stay in the safe range. Otherwise the Gaussians are evaluated directly with their error charged, or the request is refused |
| Underflow | Never dropped silently, in a value or in a bound: bound the lost amount at that operation and carry it through the later factors, or use wider arithmetic, or refuse. One absolute allowance may cover many losses if the sum of their carried bounds fits into it |

For $p\le256$ the scale times $\epsilon_{\rm p}$ is at least $2^{-391}$, which leaves room for such an allowance. This must not be assumed for a higher precision. The conversion of the result to `Real` is separate, see below.

**Element estimate.** It is the sum of [`GIN-EQ-111`](../derivations/gausslet/mapped-integrals.md#gin-eq-111), the means and the conversion to `Real`. All numbers are relative to the [scale](#error-control).

- The conversion is charged **once**: zero if it is exact, otherwise at most half the larger of the two gaps between neighbors of `Real` at the result, also for subnormal results.
- The largest element estimate counts. Its parts at that element are the fields of the record; they need to be formed for this element only:

| Field | Charges |
| --- | --- |
| `position` | displacement of nodes, shifted points and $u$ |
| `amplitude` | preparation and table, functions, dropped terms |
| `rounding` | accumulation, means, conversion |

- The cross term $e_ae_b$ of a product belongs to the field of $e_a$; in [`GIN-EQ-111`](../derivations/gausslet/mapped-integrals.md#gin-eq-111) $a$ is $X$.
- The estimates before the symmetrization are kept for the check of the asymmetry.

**Omitted terms.** `omitted` is the sum of three separate maxima: the inner omission of rule U together with the charges for hidden peaks; the outer nodes; the window of rule V. None of them is also in the element estimate. On the main grid the first and the third are carried through the outer sum with $|\hat X|+e^X$.

- *Weights beyond a halo.* `weight_tail` leaves out small terms and ends at the last cell. For $P$ it is replaced by the [full bound](../derivations/gausslet/mapped-integrals.md#gin-eq-117): $W$ beyond $U+4$ sites for the outer sum, $W_0$ beyond $U$ sites for the inner one, each for both sides together.
- *Outer nodes.* The charge is [`GIN-EQ-117`](../derivations/gausslet/mapped-integrals.md#gin-eq-117). On $F$ it uses $|\hat X|+e^X$ and the local absolute estimate of the inner value at each $k$ and $p$: magnitude, error, omissions, and the largest of half the parity difference, the half-step change and the comparison of the rules if it applies.
- *Window.* $n_v$ is the smallest integer with $n_vh_v\ge1$ whose [charge](../derivations/gausslet/mapped-integrals.md#gin-eq-117), times $\max_i\sum_p(|\hat X_{pi}|+e^X_{pi})$ on the first grid, is at most $2^{-8}M_0/8$ times the goal. `Accuracy.more_nodes` is added to it before any test. All refinements keep the length in $v$. The charge is computed again on the accepted grid.

**Observed enlargements.** `enlargement` is the largest of the changes that apply to the exponent, relative to its own scale, and zero if none applies. All are observed with the first steps and kept for a retry:

| Enlarged alone | By | Exponents |
| --- | --- | --- |
| Halo of the outer sum | four sites on each side | the smallest one requested, with its duplicates |
| Halo of the inner sum | four sites on each side | the same |
| Window | four nodes of the first $h_v$ on each side | every one that uses rule V |

**Acceptance.** The total is that of `Quadrature`. Accept if it is below the goal, the larger of `omitted` and `enlargement` is at most one eighth of the goal, $D^2\le10^{-3}$, and the asymmetry is at most the goal and at most twice the total. For this last test the total contains the largest element estimate before the symmetrization.

**Steps.** The first steps are those that the basis already uses, on **both** levels. Above 48 bits these are the steps for two gausslets at the ends of the range of comparison, $\sigma=4/25$ for rule U and $\sigma=1/4$ for rule V. The checks are made for **every** exponent and not for a sample.

- Inner step: the difference of even and odd nodes and the change by half the step, both by [`GIN-EQ-116`](../derivations/gausslet/mapped-integrals.md#gin-eq-116), thus before cancellation over the outer nodes. The outer rule is fixed.
- Outer step: the same two numbers from the matrices, with the inner rule fixed at each node.
- $D$ is the larger of the two differences, and the refinement the larger of the two changes. Neither replaces the other.
- Both rules are compared at every accepted outer node with $4/25\le\sigma_p\le1/4$. The absolute difference times $|X|$ is added over these nodes and counts as a refinement. It does not replace the charge for hidden peaks.

If an exponent is not accepted, $\eta$ on both levels and $h_v$ are halved once for it, with all checks; if it fails again, the function refuses. A failed check does not change the halo of the basis. This is the common retry of G1 without change. It does not refine only the rule that was **not** chosen until the two agree:
both rules can carry the same alias, so that a refined unused rule would confirm a wrong value of the used one.

<a id="pair-guards"></a>
**Guards at shifted points.** $q\le\frac12$ in [`GIN-EQ-112`](../derivations/gausslet/mapped-integrals.md#gin-eq-112) is tested at every $x_{pn}$ with its own upper $\kappa$ and $\delta_x$, and at every node of the table; otherwise the exponent is refused. This finite bound replaces, for $P$ only, the linear charge and the limit $q^2\le\epsilon_{\rm p}$ of
[part C](#finite-displacements): a large but allowed $q$ gives a large charge. The [resolution of the density](#resolution-of-the-density) holds as in part C: $\gamma\eta\le1$ for the basis; for neighbors of rule V $\Delta u\le\frac14$ and $\gamma\Delta u\le1$, with the errors of both $u$ added to $\Delta u$.
For another pair the charge to $J_k$ is $\sqrt\ell\,e^{-v^2}\Delta u$ at the smaller $|v|$ plus half the absolute terms of both nodes, all with the largest $|G|$; the first part follows from
$\int\sqrt\kappa\,\mathrm{d}x=\int\kappa^{-1/2}\,\mathrm{d}u$. It is made wherever rule V is **used**, also where the rules are compared. In LiH at the usual strength no pair needs one.

**Refusals**, in addition to those [below](#errors-and-determinism): an exponent not accepted after one retry, naming the exponent, the element, both estimates and the goal; $q>\frac12$; $\nu\epsilon_{\rm p}\ge1$; a number outside the range above, or a condition of the arithmetic that is not met; an index that is not representable; a window or halo beyond the certified domain; an empty list or an exponent that is not positive and finite.
A refusal returns no array, also if other exponents have passed.

<a id="pair-implementation"></a>
**Clarified in implementation (G1 part D).**

- *Record.* `PairRecord` contains the `Quadrature` as `sum` and, besides the fields named above, the total before the symmetrization, the number of intervals of rule V that were charged as hidden peaks, and the element with the largest estimate.
  All numbers are in `Work`. This includes `largest` and `scale`: they are formed before the conversion to `Real`, so for binary32 `largest` is not the largest stored element but agrees with it up to one rounding. A check gives them no
  wider allowance than any other number in `Work`.
- *Window.* $n_v$ is chosen for every exponent, with the outer weights of all nodes of the first grid. The record gives it only if at least one accepted outer node evaluates rule V, for its value or for the comparison, and zero otherwise.
- *Fields.* `position`, `amplitude` and `rounding` come from the functions that form the total, called again for the one element with one source selected. There is no second formula for them. The cross term $e_ae_b$ of a product is in the field of $e_a$, as in the rule above.
  The rounding of the scaled distance in rule U, $3\epsilon_{\rm p}\lvert y\rvert$, and the errors of the shift and of $u$ in rule V are displacements and belong there too.
- *Cut of rule U.* The inner nodes are taken in the blocks of the product. A block that lies beyond $Y$ as a whole is charged once with its verified distance. In all other blocks each single Gaussian beyond $Y$ is set to zero and charged alone.
- *Comparison.* The other rule is evaluated with the accepted steps. We read "used" in the [guard for hidden peaks](#pair-guards) as in **Steps** above: the rule that was chosen for the node. A hidden peak is therefore charged where rule V gives the value, also if both rules are compared there, and not where rule V is only the comparison for rule U.
  The reason: the charge is an omission of the accepted value. Where rule U is chosen its nodes see the peak, since $\gamma\eta\le1$, and a wrong value of rule V enters the comparison in full. This reading is [decision P9](#pair-decisions-1226). The other one, a charge at every compared node, was measured with all 94 terms in binary64: ten exponents of He 9, eight of He 21 and 13 of Be 43 get a charge, none of LiH 76;
  Be 43 needs its retry at the indices 55 and 56. The largest totals do not change.
- *Enlargements.* The two halos and the window are observed one at a time, and the largest change counts. It is kept as an absolute number and divided by the scale of the accepted attempt.
- *Decisions.* A bound is multiplied by $1+2^{-30}$ where it is compared with a limit: the dropped amplitudes for $M$, $\beta$ for $K$, $a(K+1)^2$, $q$, $\Delta u$ and $\gamma\Delta u$, the charge of the window, $\nu\epsilon_{\rm p}$ and the allowance for underflow. The factor belongs to the comparison and is not carried into the charge;
  each number of the record gets its own single factor before it is reported. Production may thus keep one amplitude more than the exact limit needs, never one less.
- *Distances.* A distance $y$ less its displacement $\delta$ is formed as $\max(y(1-2^{-48})-\delta(1+2^{-48}),0)$. This covers the conversion of both numbers to binary64 and the roundings of $\delta$, which are fewer than 16 for each term. For the inner omission both ends of the inner nodes are corrected, each with its own radius, and the smaller result counts; it is zero if the node lies beyond one end.
- *Underflow.* One allowance of $2^{-800}$ for each element stands for all underflows, in the element estimate and in the omitted part. The request is refused if it is above $2^{-60}$ of the goal times the scale. Why it is enough:
  - *Number.* Let $t$ be the number of terms defined under the next point. An outer node, an inner node and a row of $S$ make at most $t^3/27$ triples. The powers of one primitive lose an amount at each step. For the smaller neighbor each is carried by at most $e^{-ai^2}$, for the larger one by at most $e^{-ai(i-1)}$, because $\lvert f\rvert\le\frac12$. After $i$ steps this makes at most
    $ie^{-ai(i-1)}$ losses of full size, which is below 700 for $\rho_s\le1024$, the largest width that a line can have. With both neighbors and the fewer than 64 other operations of a triple in values, charges and means there are fewer than $27\cdot64$ losses.
  - *Size.* Each loses less than $2^{-1022}$, also if subnormal numbers were replaced by zero. A sum that has a normal term of ordinary size loses only a relative amount far below a rounding. This holds for $\delta_u\ge\epsilon_{\rm p}$, for the cell bounds, and for $\epsilon_{\rm drop}$ with the errors of preparation and primitives.
  - *Factor.* What is left to multiply a lost amount is a factor of the outer sum, at most $F_1=\max(1,16\sqrt\ell\,g)$, and a factor of the inner sum, at most $F_1$ in rule U and $16\sup\sqrt\kappa\,g/\sqrt\zeta$ in rule V. Here $g=1+\mathcal A\sum_m\lvert c^s_m\rvert(1+s+1/s)^2$ is above $\lvert G\rvert$, $\lvert G'\rvert$, $\lvert G''\rvert$ and $\int\lvert G\rvert$; steps are below one, and 16 covers the errors of the factors.
    The last needs $\delta_u\le1$, so a point of rule V that may be wrong by more than one site is refused.
  - *Sum.* The function tests $64t^3F\le2^{222}$ for every exponent, with $F$ the product of $F_1$ and the larger factor of the inner sum, and refuses the exponent otherwise. The sum of the losses is then below $2^{-1022}\cdot2^{222}=2^{-800}$. For LiH 76 the left side is below $2^{90}$.
- *Number of roundings.* $t$ is the sum of: four times the step count times the sites with both halos and $F$, which are the outer and the inner nodes after a retry; the rows of $S$; the stored amplitudes and the cells of one site in the bounds; and all points of rule V on one node after a retry. The request is refused for $t\ge2^{20}$. All but the points of rule V are tested before the composed amplitudes are allocated, factor by factor, so that no product of integers can overflow.
  The deepest bound is the outer sum over the inner sum over the amplitudes. Counted with multiplicity it has one addition for each term, together fewer than $t$. A path contains at most four exponentials or complementary error functions, of $v^2$, of $y^2$, of a primitive and of a cell. Each argument is at most 700 and has fewer than ten roundings, which the exponential enlarges to fewer than $700\cdot2\cdot10+1<2^{14}$.
  The rounding of the primitives is a sum over $2K+1<2^{17}$ neighbors, since $a(K+1)^2\le600$ and $\rho_s\le1024$. Products, conversions, means, sources and the factor before the report add fewer than $2^{10}$. The sum is below $2^{20}+2^{17}+2^{16}+2^{10}<2^{21}$ and thus below the $2^{22}$ of the condition on the inflation. The samples of the cells are not in it: their own error is added to them.
- *Primitives.* A line is refused if $a(K+1)^2>600$, because the powers of [`GIN-EQ-109`](../derivations/gausslet/mapped-integrals.md#gin-eq-109) could then leave the safe range. For the goal $2^{-40}$ this concerns $\rho_s$ below about $1/35$. The search for $K$ tests this at every step and therefore ends. A goal of $b\ge849$ bits is refused before the search:
  $a(K+\frac12)^2\ge(b+17)\ln2$ and $a(K+1)^2\le600$ exclude each other for $(b+17)\ln2>600$. Close below, the width decides: with $\rho_s=1$ the goal of 792 bits is accepted and 793 refused, with $\rho_s=16$ also 793 is accepted. The limit follows from bounds in binary64 and is far above every planned goal.
- *Search of the window.* It is refused by name for $v^2>600$, where the exponential of the charge is close to the end of its range, so that it ends for every input.
- *Certificate.* Rule V does not call the evaluator of the line, and its amplitudes are complete. It is still refused if a point lies farther from a site than the certified domain and nearer than the end of the cells, as in the one-body factors.
- *Declared roles.* The internal class accepts for each of the two sums a shorter halo and one radius for all positions. Only the tests use this, to make single charges visible. `pair_factors` does not.
- *Small sets of sites.* The halo of the basis is chosen without $P$ ([decision P3](#pair-decisions)). For nine sites of LiH at the smallest exponent of the Coulomb sum, and for three sites around one nucleus at still smaller ones, the omission is then slightly above one eighth of the goal,
  and the exponent is refused. `Accuracy.more_sites = 1` is enough in both cases. With 9, 21, 43 and 76 sites of the He, Be and LiH maps no enlargement was needed.

<a id="pair-decisions"></a>
**Owner decisions of 2026-12-25.**

| | Decided | Rejected alternative |
| --- | --- | --- |
| P1 | The sharper map estimate; the goal $2^{-40}$ stays | With the older estimate LiH is refused at $2^{-40}$. A wider goal for $P$, or evaluation of the map in higher precision, would be needed |
| P2 | Exchanged sums; no interpolation table | Point by point the time limit is exceeded; a table would need its own error analysis |
| P3 | Common retry and refusal unchanged | A retry of single nodes, with a rule for mixed steps and its own tests |
| P4 | Tests in high precision, in both wide types: He with $n=5$, indices 0, 62, 63, 93 | Tests of all terms, within a new time limit |

<a id="pair-decisions-1226"></a>
**Owner decisions of 2026-12-26**, after the review of part D, each as recommended by the review record.

| | Decided | Rejected alternative |
| --- | --- | --- |
| P5 | The halo of the basis stays chosen without $P$; where a small set of sites needs more, the caller sets `Accuracy.more_sites` | A halo chosen with $P$, which enlarges every basis for the pair factors |
| P6 | The four MPFR-256 tests of the pair factors with sanitizers stay and run for every change of the pair factors | Keeping only index 62, or none |
| P7 | A point of rule V beyond the certified domain is refused, as in the one-body factors | Accepting it, since rule V does not call the evaluator of the line |
| P8 | The cross term of a product stays in the field of its first factor; one convention for all fields is decided with G2. *Decided on 2026-12-26:* it stays with the earlier factor, see the [G2 design](gausslet-product.md#cross-terms) | A new convention now |
| P9 | A hidden peak is charged where rule V gives the value, not where it is only the comparison for rule U | A charge at every compared node |
| P10 | Goals of 849 bits and more are refused for $P$ by name | A wider range of the bounds |

<a id="error-control"></a>
## Error control

An integral has several errors, and each needs its own control:

| Error | Control |
| --- | --- |
| Step on an infinite line | refinement, below |
| Omitted nodes in $u$ (halo) and in $v$ (window) | absolute tail estimate and enlargement |
| Finite and rounded amplitudes of the line; evaluation of $G_0$ | G0 bounds times absolute node weights |
| Inverse map | position radius times the derivative of the integrand at fixed $u$ |
| Inner integral of $P$ | absolute outer weights times the inner error |
| Interpolation, if ever used | its own bound and test |
| Primitives and amplitudes dropped in $P$ | [`GIN-EQ-110`](../derivations/gausslet/mapped-integrals.md#gin-eq-110) times absolute weights |
| Rounding of the sums | operation count times absolute term sums |

The sum of the estimates must be below the goal. None of them covers another.

*Position error* (clarified in implementation (G1 part C)). In rule U the node $u_p$ is exact up to its own rounding, and $G$ and $G'$ belong to it. Only the factors that are functions of
$x$ change with the position: $\kappa^{-1/2}$, $x^m$, the Gaussian, and in $T$ the two coefficients $\kappa$ and $\kappa'/(2\kappa)$. A first version also charged $\kappa^2G''$ in $T$ and
refused the shifted pair at $10^3$ bohr without reason. The rounding of the node itself is added to the radius for the functions of $x$ and to the table for $G$ and $G'$. In rule V the position is the given number and the evaluation
estimate of $u(x)$ is charged to $G$. For $T$ and rule V these errors enter the squared function, so the record counts them in `amplitude`; `position` holds the errors of the other factor.

<a id="finite-displacements"></a>
*Finite displacements* (clarified in implementation (G1 part C)). A derivative at the computed point is no estimate if the point may be wrong by more than the length over which the function changes:
all nodes can collapse onto a point where the derivative vanishes, and every refinement repeats this. The estimates therefore hold for a finite displacement, or the array is refused. All tests use local dimensionless
numbers and never the size of a coordinate.

- *Gaussian in rule U.* Let $y=\sqrt\zeta(x_p-A)$ and let $\delta$ be $\sqrt\zeta$ times the radius of the node. For $|s|\le\delta$ the exponent changes by at most $a=\delta(2|y|+\delta)$. The change of the factor
  is thus at most $e^{-y^2}(e^a-1)$, and also at most its largest value $e^{-\max(|y|-\delta,0)^2}$ on the interval. The first form is used for $a\le1$, the second one otherwise, so that a computed factor of zero
  does not hide a large one.
- *Gausslet in rule V.* Let $\delta_u$ be the estimate of $u(x)$ plus $\kappa$ times the rounding of $x$ plus that of $u-j$. The charge is $|G_0'|\delta_u+\frac12C\delta_u^2$ with
  $C=\max|G_0''|$ bounded by the absolute amplitudes, since $|(y^2-1)e^{-y^2/2}|\le1$. An argument beyond the last cell is replaced by zero. Its charge is the largest amplitude bound at all distances
  from $|u-j|-\delta_u$ on, not only the remainder beyond the last cell.
- *Density in both rules.* With $q=\gamma\kappa(x)\delta_x$ for a radius $\delta_x$ the bounds [`GCM-EQ-101`](../derivations/gausslet/mapped-integrals.md#gcm-eq-101), summed as a geometric series, leave a remainder of at most
  $\kappa q^2/(1-q)$ after the linear term. The linear charge is used only if $q^2$ is at most one unit roundoff of `Work`; otherwise the position is refused as too uncertain. The neglected remainders are
  then of the size of the rounding. Without centers $q=0$.

**Scale.** Goals are relative to a scale set for each matrix, and for each exponent separately.
Let $M$ be the largest computed element and $M_0$ the natural size below. The scale is
the larger of $M$ and $2^{-8}M_0$. An odd matrix that vanishes by symmetry, or a factor whose
center lies far outside the kept sites, is thus tested absolutely and not divided by zero.

| Array | Natural size $M_0$, with maxima over the kept sites |
| --- | --- |
| $w$ | $\max\kappa^{-1/2}$ |
| $Q^{(m)}$ | $\max\lvert x_j\rvert^m$, but at least $\ell^m$ for $m>0$ |
| $T$ | $\max\kappa^2$ |
| $I(\zeta,A)$ | the smaller of 1 and $\kappa(A)\zeta^{-1/2}$ |
| $P(\zeta)$ | the smaller of $\max\kappa^{-1}$ and $\zeta^{-1/2}$ |

If the scale times the goal is below the smallest normal number of the type, the array is refused.
Elements that underflow below that product are accepted as zero.
A number that is not finite is refused as well, in the sums, the scale and the tails. In the tail of $Q$ the amplitudes are multiplied first, because $x^m$ alone can overflow where they
vanish (clarified in implementation (G1 part C)).

**Steps.** Initial steps follow from the accuracy goal of $b$ bits:

| Goal $b$ | $1/\eta$ | $h_v$ |
| --- | --- | --- |
| up to 16 | 8 | 0.5 |
| up to 48 | 12 | 0.35 |
| above | the smallest even integer, or the largest step, whose exponent in [`GIN-EQ-104`](../derivations/gausslet/mapped-integrals.md#gin-eq-104) reaches $b+4$ bits | as left |

These laws only choose the starting point. For $P$ the steps of the basis are used on **both** levels, including the ends of the comparison $\sigma=4/25$ for rule U and $\sigma=1/4$ for rule V above 48 bits.
The law for one gausslet explains the rate of the inner integral only. The [section on pair factors](#pair-factors) replaces, for $P$, three rules given below:

- *Sampling.* Every exponent is checked.
- *Comparison.* Every unresolved interval of a used rule V is charged, also where both rules are compared.
- *Halo.* Both levels use the halo of the basis, and a failed check of $P$ does not change it.

Accumulate the sums $E$ over even and $O$ over odd nodes, **each with twice the weight** of the
fine rule, so the result is $(E+O)/2$. Let $D$ be the largest $|E-O|/2$ divided by the scale.
$D^2$ is used as a quick estimate if $D^2\le10^{-3}$; otherwise the rule is unresolved.
It is a [heuristic](../derivations/gausslet/mapped-integrals.md#gin-eq-103), not a bound: a narrow Gaussian
centered half a step from the nodes gives $E=O$ and a wrong sum. Therefore:

1. A sample of terms is computed again with half the step. It contains the smallest and the largest exponent,
   those next to the switch on both sides, and the center with the most unfavorable position between nodes. The
   difference must be below the goal, whatever $D^2$ says.
2. For $P$ the outer step is halved with the inner rule fixed, and the inner step with the outer rule fixed.
3. Near $\sigma=1/5$ rules U and V are compared for the same integral, also inside the inner integral.

If a check misses the goal, the step of the whole array is halved once. If it is missed again, the
function fails with an error that states the matrix, the exponent, both estimates and the goal. It never returns an
unresolved array with a warning.

*What is sampled* (clarified in implementation (G1 part C)). Weights, powers and $T$ are single arrays and are always computed with half the step too. For the Gaussian factors
the sampled exponents are the widest, the sharpest, the two next to the switch, and every one with $\sigma$ between 4/25 and 1/4, where both rules are compared. This is done at **every** requested center, because
the unfavorable one is not known in advance. The array that is halved consists of all exponents at one center. A matrix is accepted if $D^2\le10^{-3}$, the omitted part and the change by
enlargement are each at most one eighth of the goal, and the total is below the goal. The total contains the larger of the omitted part and the enlargement, and the **larger** of $D^2$ and the refinement, not their sum.
The enlargement is always observed with the first step, also when the array is halved. Just below the
switch, rule V off the nuclei needed the half step at the binary64 goal in several test maps. That is a normal result of the check, not a failure.

*Comparison near the switch* (clarified in implementation (G1 part C)). A difference of the two rules does not tell which one is wrong. Off the nuclei the rule that was **not** chosen can miss the goal while the chosen one meets it; then the array
is refused although its value is good. This occurs at strength 0.7 already ([record](../verification/gausslet-integrals.md#part-c-record)). The difference is neither ignored nor weighted by the $D^2$ of the other rule, because a rule can
alias unnoticed. Part D meets inner centers at arbitrary positions. It keeps the refusal ([reason](#pair-factors)): at the strengths 0.28 and 0.35 the [pilot](../verification/gausslet-integrals.md#pair-pilot) found no node whose weighted difference was above its threshold.

<a id="resolution-of-the-density"></a>
*Resolution of the density* (clarified in implementation (G1 part C)). Even nodes, odd nodes and midpoints can all miss a peak of $\kappa$ that is much narrower than the step. All checks above then agree on a wrong value. Two
conditions are therefore tested before the sums are trusted.

- *Rule U.* By [`GCM-EQ-102`](../derivations/gausslet/mapped-integrals.md#gcm-eq-102) $\ln\kappa$ changes by at most $\gamma\eta$ between neighboring nodes. A basis with $\gamma\eta>1$ for the first step is refused. A peak at a nucleus
  has a width of about $1/\gamma$ in $u$, so nodes then lie on it. The reason for the limit is a model: for the peak $\operatorname{sech}^2(\gamma u)$ the leading relative error of the sum at $\gamma\eta=1$ is
  $4\pi^2e^{-\pi^2}\approx2\times10^{-3}$ times the cosine of the phase of the nodes. $D$ varies with half this phase, so $D$ and the change by half the step cannot both vanish. The trial maps have $\gamma\eta\le0.09$.
- *Rule V.* Its nodes are equally spaced in $x$, and a nucleus away from $A$ may lie between two of them. The integral of $\kappa$ from one node to the next is the difference $\Delta u$ of the reference coordinates, which contains
  every hidden peak. A pair of neighbors counts as resolved if $\Delta u\le\frac14$ and $\gamma\Delta u\le1$. In an affine map $\Delta u=\sqrt2\sigma h_v\le0.142$ at the switch. For every other pair, with $g$ the largest amplitude,
  $g^2e^{-v^2}\Delta u$ at the smaller $|v|$ bounds the integral between them; half the terms of the two nodes, with $g^2$ in place of $G_iG_j$, bound their share of the sum. The sum of these charges is added to the omitted part, with the step of
  the accepted sum, so that half the step may resolve the pair. Where both rules are compared a one-body factor does not need the charge: rule U sees the peak. For $P$ it is always made.

These conditions are numerical safeguards, not proofs of convergence. They refuse some integrals that are correct, for example with large $\gamma$ and large core sizes, or with rule V where the functions vanish at the hidden peak.

**Halo.** With $U$ extra sites on each side, the omitted nodes of rule U are bounded by sums of
absolute amplitudes times Gaussians, with the weights that the integrand needs: $\kappa^{-1/2}$ for
$w$ and $J$, $|x|^m$ for $Q$, and both $G_0$ and $G_0'$ with their $\kappa$ factors for $T$. Outside the
kept sites $\kappa^{-1/2}\le\sqrt\ell$, and $|x|$ grows by at most $\ell$ per site. $U$ is the smallest integer for
which each of these estimates, **relative to its own scale**, is below one eighth of the goal. $P$ takes no part in
this choice. Its outer and its inner sum use the same $U$, and their omitted nodes are charged separately at every exponent ([design](#pair-factors)). Then the arrays that are linear in the tail are computed again with four more sites on each side: $w$, and $P$ at the
smallest exponent, there for one sum at a time. A change above
one eighth of the goal is an error.

*Selection* (clarified in implementation (G1 part C)). The estimates use the largest absolute amplitude sum on each cell between two integers. The largest elements are not known before the
quadrature. The selection uses half of $M_0$ for $w$ and the floor $2^{-8}M_0$ for the matrices, with 1/5 as the least $M_0$ of a factor by rule U. This can only
make the halo larger; the accepted arrays are tested again with their own scale. The matrices are quadratic in the tail, so in part C only $w$ is enlarged. Density and $\kappa'$ in the tail of $T$ are bounded over the
whole line by [`GCM-EQ-101`](../derivations/gausslet/mapped-integrals.md#gcm-eq-101).

The squared norm beyond some distance is a measure of locality. It does not control these linear
tails. In an independent binary64 probe for W652 (43 sites, twelve steps per site), ten extra sites left relative errors of
$2.7\times10^{-8}$ in $w$ and $1.1\times10^{-8}$ in $P$ at $\zeta=10^{-3}$, far above the goal
of $2^{-40}\approx9.1\times10^{-13}$. With 22 sites $w$ was still at $1.5\times10^{-12}$; 26 sites were enough there.
These numbers are examples. No halo is written into the code.

**Window of rule V.** Nodes are $nh_v$ with $|n|\le n_v$. The omitted part is estimated by the
[tail of the Gaussian](../derivations/gausslet/mapped-integrals.md#gin-eq-104) times the largest amplitude over the
omitted range, which for $\kappa G_iG_j$ may exceed the value at the center. $n_v$ is the smallest integer for which
this is below one eighth of the goal. The sample terms, for $P$ all that use rule V, are repeated with four more nodes on each side.
The largest amplitude is taken over the whole line and not only over the omitted range, and $n_vh_v$ is at least one, so that the sum of the falling Gaussian is below its integral
(clarified in implementation (G1 part C)).
For a constant amplitude and $h_v=0.35$, 25 nodes lose a fraction
$4.2\times10^{-10}$, which misses the binary64 goal, and 33 nodes lose $1.7\times10^{-16}$. Again these are examples and not
constants of the code.

**Coulomb sum.** For a tolerance $\varepsilon$ the alias bound $\varepsilon_a$ and the merged-term
bound $\varepsilon_l$ are **each** at most $\varepsilon$, so these two together cost at most $2\varepsilon$. The complementary error function is a third
error, governed by $\tau_+$. For $1/(\sqrt2\tau_+)\le r\le R_{\max}$ the relative error of the ideal sum is thus at most
$2\varepsilon+\operatorname{erfc}(r\tau_+)$ in magnitude, and the last term is 0.317 at the lower end. Beyond $R_{\max}$ the bound of the merged term
grows; there [`CGS-EQ-002`](../formulation/gausslet/mapped-integrals.md#cgs-eq-002) and the rule for charge outside the domain apply. The step comes from the alias bound. $q_-$ is the floor of
the logarithm of the first node over $h$, and $q_+$ is the ceiling of $\ln(\tau_{\max})/h$. The largest node $\tau_+$ is
therefore at least the requested minimum $\tau_{\max}$. A rounded logarithm can miss an integer boundary, so the selected integers are
checked against the conditions on the nodes and components, corrected by one where a condition fails, and refused if that does not settle it.
$q_-<q_+$ is required. The reported
values are recomputed from the integers and steps used, by
[`CGS-EQ-002`](../formulation/gausslet/mapped-integrals.md#cgs-eq-002). They are computed values of the bounds of the ideal sum, [rounded](#sum-evaluation); the
evaluation error is reported apart. $h$ and the nodes are
evaluated directly from $q$, never by repeated multiplication. Terms are ordered by increasing exponent.

<a id="sum-evaluation"></a>
The following points were clarified in implementation (G1 part B). $\epsilon_{\rm p}$ is the unit roundoff of `Work`, $\epsilon$ that of `Real`. The counts are
to first order and assume $\lambda\le3$ units in the last place, that is $6\epsilon_{\rm p}$, for `exp`, `expm1` and `log1p`, as [above](#stored-map). They are estimates
under this assumption, not proved bounds.

- *Step.* $h=\pi^2/(2\ln(1+2\sqrt2/\varepsilon))$ with `log1p`. Its evaluation costs at most $13\epsilon_{\rm p}$. It is lowered by $64\epsilon_{\rm p}$ and
  rounded **down** to `Real`. The sum is the one of exactly this stored step: nodes, weights and bounds are formed from it in `Work` and rounded once.
- *Nodes.* With $x$ the rounded product $qh$, `exp(x)` alone would have the error $|x|\epsilon_{\rm p}$ of its argument. The difference $qh-x$ is exact with `fma`, and
  $e^{qh}$ is formed as $e^x(1+(qh-x))$. This costs $8\epsilon_{\rm p}$ for every $q$. Exponents $\tau_q^2$ are formed in the same way from $2q$.
- *Differences.* $e^h-1$ in the merged weight and the alias bound use `expm1`. The merged exponent
  needs no difference: $(e^h-1)/(e^{3h}-1)=1/(e^{2h}+e^h+1)$.
- *Merged bound.* With $b=R_{\max}e^{(q-1)h}$ the bound at $R_{\max}$ is $sb^5$, $s=h/(\sqrt\pi\,(1-e^{-5h}))$. This is the
  [stated bound](../derivations/gausslet/mapped-integrals.md#cgs-eq-103) with $e^{5h}$ taken out of both parts of the quotient. $s$ is at least $1/(5\sqrt\pi)$, so no factor is large or small
  unless the result is. The rounded argument $5h$ costs at most $5h/(e^{5h}-1)\le1$ unit here, but would cost $5h$ units in $e^{5h}-1$. The products are formed as $((bs)b^2)b^2$: they
  only grow or only fall, so they leave the range only if the result does, and then on the right side of $\varepsilon$.
- *Integers.* $q_-$ is the last integer whose computed merged bound is at most $\varepsilon$, and $q_+$ the first whose computed node is at least $\tau_{\max}$.
  The first guess takes the logarithms of $\varepsilon$, $s$ and $R_{\max}$ one by one, since their quotient may overflow. Equality is accepted. A request within the rounding of a boundary may therefore get
  either neighbor: the exact value may exceed $\varepsilon$, or miss $\tau_{\max}$, by the errors in the table. The computed ones never do.
- *Number of terms.* More than $2^{20}$ terms, the merged one included, are refused.
- *Range.* The smallest normal number of `Work` is refused as well. `mpfr` has no gradual underflow and rounds every result down to half of
  that number up to it, so such a value can be wrong by a factor of two and still look normal. A step with $e^{2h}$ outside the range of `Work` is refused
  before the integers: the exponents of three terms span at least $e^{4h}$, more than the range has. A node $e^{(q_--1)h}$ out of range could mislead the decision, but its square is
  at least the merged exponent and below the next one, so that such a sum is refused too.
- *Refused although the terms fit.* The two reported bounds and $\tau_+$ must be positive normal numbers as well. At large tolerances the step is so large that
  the merged bound can be far below $\varepsilon$: in binary32 the request $(\varepsilon,R_{\max},\tau_{\max})=(14.7,1.135,21.76)$ is refused only for this reason, and $(14.7,65536,21)$ is accepted.
- *Extreme requests.* If a neighbor of the wanted node leaves the range of `Work`, the integers may not settle, or the range $q_-<q_+$ may be empty. The error then names that
  reason and not the range of the type, and its kind differs accordingly. It is a refusal in every case.

| Quantity | Error of the evaluation in `Work`, units $\epsilon_{\rm p}$ | Count |
| --- | --- | --- |
| Node, regular exponent | 8 | function 6, correction 1, product 1 |
| Regular weight $2h\tau_q/\sqrt\pi$ | 12 | $\sqrt\pi$ 1.5, quotient 1, node 8, product 1 |
| Merged exponent | 24 | first exponent 8; $e^{2h}+e^h+1$ 15, of which 12 from $e^h$; quotient 1 |
| Merged weight | 19 | as regular 11.5, `expm1` 6, quotient 1 |
| $\varepsilon_a$ | $4y+12$, $y=\pi^2/(2h)$ | argument $4(y+1)$, `expm1` 6, $\sqrt8$ and quotient 2 |
| $\varepsilon_l$ | 61 | $b^5$ 45, products 5, $s$ 10.5 |
| $\tau_+$ | 8 | node |

Storage in `Real` adds one $\epsilon$ to each. $\varepsilon_a$, $\varepsilon_l$ and $\tau_+$ are therefore **computed values** of the bounds and of the last node, rounded to nearest, and may lie below the exact ones by these
amounts. The exact ones belong to the stored step and integers.

- *Two estimates.* Both are relative to $1/r$. An error of $\zeta$ enters with $\zeta r^2e^{-\zeta r^2}\le(2/e)e^{-\zeta r^2/2}$,
  whose weighted sum is at most $(2\sqrt2/e)(1+\varepsilon_a)$. With the largest counts, $24(2\sqrt2/e)+19<44$, the stored terms have the error `rounding`
  $=(1+\varepsilon_a)(44\epsilon_{\rm p}+3\epsilon)$ at every distance. This one applies to integrals and energies with the stored terms; the arithmetic of the integrals is not in it.
- `evaluation` adds $(K+9)\epsilon(1+\varepsilon_a)$ for summing $K$ terms $\omega e^{-(\zeta r)r}$ one after the other in `Real`: argument $2\cdot1.05$, function 6, and at most $K$ for products and sums.
  It is not to be charged to integrals. $\zeta r$ is formed first. It overflows only when the term vanishes, and underflows only for $r<1$, when $\zeta r^2$ is negligible; $r^2$ could overflow for a term that counts.
  The estimate leaves out the underflow of single terms, at most $K$ times $r$ times the smallest number. For every accepted sum this is negligible up to $10R_{\max}$.

<a id="accuracy-goals"></a>
## Accuracy goals and precisions

The goal is separate from the working precision. Goals of the integrals are relative to the scale above:

| Scalar | Sum: tolerance per component | Integrals: goal |
| --- | --- | --- |
| binary32 | $10^{-6}$ | $2^{-12}$ |
| binary64 | $10^{-10}$ | $2^{-40}$ |
| binary128, MPFR | on request; tested to $10^{-25}$ | on request; tested to $2^{-80}$ |

These are trial goals for the tested geometries, not promises for every map. The binary64 row is expected
to be more than an energy at 1 mEh needs. That expectation is no evidence:
the energy changes caused by each share are measured in G2 and G3. The goals for the
high precisions apply to small cases; large systems aim at the binary64 row (owner decision of 2026-12-24).

| Tolerance per component | Step $h$ | Terms for $R_{\max}=30$, $\tau_{\max}=10^4$ | $10^5$ |
| --- | --- | --- | --- |
| $10^{-6}$ | 0.332 | 47 | 54 |
| $10^{-10}$ | 0.205 | 84 | 96 |
| $10^{-14}$ | 0.148 | 128 | 143 |
| $10^{-32}$ | 0.066 | 410 | 445 |
| $10^{-70}$ | 0.030 | 1462 | 1538 |

The counts include the merged term. They belong to the ideal sum and do not say that every type supports the tolerance usefully: at
$10^{-14}$ in binary64 the evaluation error is as large as the tolerance and is reported apart. $R_{\max}$ is at least the diagonal of the box. For the four G3 systems with
$B=10$ bohr this is 34.6 to 36.5 bohr. The examples below use the padded value 55 and
$\tau_{\max}=10^4\max_AZ_A=4\times10^4$. At $10^{-10}$ this gives $h=0.205$, $q$ from $-40$ to 52, and with the
merged term $K=94$. Functions reach beyond the box; the charge outside is charged as in
[`CGS-EQ-106`](../derivations/gausslet/mapped-integrals.md#cgs-eq-106). For a doubly occupied hydrogenic 1s
shell the omitted large nodes contribute at most $2Z^2\times10^{-8}$ Eh to the attraction. This is one
model shell; a system uses the maximum of its own density.

**Scalar preparation.** binary32 results are prepared in binary64 and rounded once, because the table and the
inverse map lose too much in binary32. This needs a binary64 line at the same width, not a widened binary32 line.
The other types are computed in their own precision. The preparation type is an explicit template
argument, so that no narrow type is used silently.

<a id="without-mpfr"></a>
**Without MPFR.** The amplitudes of a line come from the MPFR preparation of G0.
The code after the transfer needs no MPFR. `receive` and `assemble` exist in every
build, but dyadic amplitudes alone are not enough for them. The caller must supply:

- the amplitudes with their storage radii;
- the weighted norms of the preparation error;
- a fine overlap table for the same width and precision;
- the spacing with its error, the budgets, and a domain that covers sites, halo and enlargement.
  The table of rule U needs the largest difference of two **kept** sites plus halo and enlargement; a shorter domain is refused with the basis. Rule V evaluates in addition every $|u(x)-j|$ below the last cell of the amplitudes, at the
  nodes of its enlargement and of a comparison too; if the domain ends earlier, that factor is refused (clarified in implementation (G1 part C)).

The amplitudes should be cut where the precision allows and the rest charged to the preparation error. Amplitudes kept down to $2^{-300}$ are correct, but made the binary64 line about eight times slower and the
halo wider, and the added rounding missed the goal in one refusal test (clarified in implementation (G1 part C)).

A missing or incompatible part is refused. G1 supplies such complete sets to its tests, with the command that made them. A
production bundle with checksums and provenance comes with G4 (owner decision of 2026-12-24); the module itself reads no file.

<a id="errors-and-determinism"></a>
## Errors and determinism

Reject before any allocation: nonfinite input; nonpositive core sizes, $\gamma$, $\ell$ or margin; coinciding
centers; no center and no explicit box; empty or overflowing site ranges; sites, halo or enlargement beyond the certified
domain of the line; powers other than 0, 1 and 2; nonpositive or nonfinite exponents; a
tolerance, $R_{\max}$ or $\tau_{\max}$ of the sum that is not positive and finite; a tolerance below four times the unit
roundoff of `Real`; an integer range of the sum without $q_-<q_+$ or too large; and any **actual** exponent or weight of the sum, those of the merged term and of the
rounded-up last node included, that is not a positive normal number of `Real`; and the same for the reported bounds of the sum ([details](#sum-evaluation)). Numerical failures are errors, never warnings: inverse not
converged, $\gamma\varrho\ge1$, $\gamma\eta>1$, a position [too uncertain](#finite-displacements) for the density, an evaluation of the map outside the range of the type, integer decision ambiguous, alignment refused, rule unresolved, goal missed after one retry, asymmetry of a pair factor above its limit, scale too small, raw overlap not equal to the identity
within the goal. A zero or negative weight is reported, not refused; G2 must refuse to divide by a weight
that is not safely away from zero.

There is no random state, cache or environment input. Loops over exponents may run in
parallel later since each writes its own slice. Fixed summation order is intended to make
results repeat bit for bit for the same build, library and thread count.

<a id="costs"></a>
## Costs

All numbers in this section are operation counts or estimates, not measurements of this module, except the
[pilot of part C](../verification/gausslet-integrals.md#part-c-record).
The example takes $1/\eta=12$, an **illustrative** halo $U=26$, 33 nodes in $v$ and $K=94$, with
$N_u=12(n-1+2U)+1$ nodes. The real halo and window come from the rules above.

| Step | Operations | Be, $n=43$, $N_u=1129$ | LiH axis, $n=76$, $N_u=1525$ |
| --- | --- | --- | --- |
| $T$, powers | $N_un^2$ each | $2.1\times10^6$ | $8.8\times10^6$ |
| Weights | $N_un$ | $4.9\times10^4$ | $1.2\times10^5$ |
| Gaussian factors by rule U | $KN_un^2$ | $2.0\times10^8$ | $8.3\times10^8$ |
| Pair factors, products | $K(N_u^2n+N_un^2)$ | $5.3\times10^9$ | $1.7\times10^{10}$ |
| Pair factors, evaluations of $G_0$ at general points | at most $33KN_un$ | $1.5\times10^8$ | $3.6\times10^8$ |

The last row assumes rule V everywhere and is an upper limit for these settings. A halo beyond the ends of the site
range does not shorten the inner loop over the sites. If only the $2U+1=53$ sites around each node were
evaluated, the LiH axis would need $2.5\times10^8$; the discarded amplitudes would then need their own
estimate, which this design does not have. Each evaluation takes about 20 primitive Gaussians, plus the error
bound. This can dominate: one microsecond each would cost 150 to 360 s before any check. Refinement, enlargement and a possible retry with
half the steps, which costs about four times as much for the products and evaluations of $P$, come in addition. The pilot of part C therefore times the evaluation at
general points and the table (done: 11 microseconds in binary64, see the record), and that of part D the mixture of both rules, **before** the pair factors are written.

*Measured* (pilot of part D, prototype with exchanged sums, one thread; [conditions](../verification/gausslet-integrals.md#pair-pilot)). The halo and window of the real rules are larger than in the example above.

| 94 terms, binary64 | He, $n=9$ | He, $n=21$ | Be, $n=43$ | LiH, $n=76$ |
| --- | --- | --- | --- | --- |
| Halo per side; outer nodes | 41; 1081 | 40; 1201 | 39; 1441 | 39; 1837 |
| Points of rule V | $1.9\times10^6$ | $2.1\times10^6$ | $2.6\times10^6$ | $3.1\times10^6$ |
| Values of $G_0$ that point-by-point evaluation needs | $1.7\times10^7$ | $4.4\times10^7$ | $1.1\times10^8$ | $2.3\times10^8$ |
| Their time at 11 µs, extrapolated | 3 min | 8 min | 21 min | 42 min |
| Exchanged sums, with all step refinements | 2.7 s | 3.8 s | 6.6 s | 15 s |
| The same and a forced retry of all terms | 9.7 s | 14 s | 23 s | 53 s |

A refined set costs three times, a retry twelve times the grid work of the first set. With the error matrices, the comparison near the switch and the four sites beyond the halo a second prototype took 27 s for LiH, without a retry and without the observed enlargements. Rule U, not rule V, is then the largest part.
The production code with all of this needs 36 s for LiH, 21 s for Be and 12 and 15 s for He with 9 and 21 sites, the start of the test and its checker included ([record](../verification/gausslet-integrals.md#part-d-record)).
In 256-bit arithmetic every operation is slower by a factor that must be measured. A goal near full 256-bit accuracy
also multiplies nodes on both levels, halo and terms, and is not planned for these sizes.

| G3 system, $B=10$, $\ell=10$, $\gamma_0=0.28$ | Sites per axis | $N$ | $N^2$ in binary64 |
| --- | --- | --- | --- |
| He | 37, 37, 37 | 50653 | 20.5 GB |
| H2, 1.4 bohr | 33, 33, 66 | 71874 | 41 GB |
| Be | 43, 43, 43 | 79507 | 51 GB |
| LiH, 3.015 bohr | 41, 41, 76 | 127756 | 131 GB |

H2 and LiH use the aligned longitudinal strengths 0.274 and 0.271. The sizes follow from
[`GCM-EQ-004`](../formulation/gausslet/mapped-integrals.md#gcm-eq-004); the private probes had slightly different boxes.

**Why factors and not matrices.** Both the interaction and the nuclear attraction, which is just as dense, would need
$N^2$ numbers. The three factor sets of LiH for one operator are 6.9 MB, for both about 14 MB. For the nuclear attraction this
assumes that the two nuclei on the line share their transverse factors and that their longitudinal factors, times the charges, are added into one set. A vector has 1 MB. Applying one
operator axis by axis costs $KN(n_x+n_y+n_z)$ multiply-adds, for LiH $1.9\times10^9$. A dense density, Fock or orbital
matrix of size $N\times N$ would destroy this advantage, so G3 would have to keep occupied orbitals and a few trial vectors only.

The number of applications must be counted honestly. For $n_o$ real occupied orbitals the Coulomb and exchange action on them needs
$n_o(n_o+1)/2$ pair potentials, and the nuclear attraction $n_o$ more applications. Each further trial vector needs $n_o$ for exchange and one for the nuclei. For LiH
with two orbitals that is five applications per update and three per trial vector, and eight trial vectors make 29 in total. The total
time of an SCF depends on the number of updates, inner steps and the memory speed. It belongs to
the design of G3 and is not promised here. G1 only delivers the factors; it has no three-dimensional
solver and no export.

## What stays open for later milestones

Several centers on a line are covered. Centers off a common line need one map per
axis with the projected nuclei, which this interface allows but G1 does not test.
Projected nuclei that coincide must be merged by the caller.
Other kernels need only another list of exponents and weights. Nested bases need contracted factors
and other operators, and hybrid bases need mixed integrals; both are later options
([comparison](../notes/gausslet/g1-mapped-integrals-notes.md#nested-alternative)). A later coupled-cluster
calculation cannot use $10^5$ functions as its orbital space. That reduction needs its own plan and error
budget and is not prepared here.
