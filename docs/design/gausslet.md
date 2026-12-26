# G0 design: the `gausslet` module

2026-12-21; reviewed 2026-12-24, accepted by the owner on 2026-12-24. Parts A to D
implement the circuit, refinement, certified line, evaluator and approximation
measurements. [Notes](../notes/gausslet/g0-gausslet-notes.md),
[derivations](../derivations/gausslet/gausslet.md), [specification](../formulation/gausslet/gausslet.md),
[verification](../verification/gausslet.md). This is the uniform reference
construction; no particular published coefficient vector is the target.

## Layer and ownership

A layer-1 basis library alongside `basis` under the
[dependency rule](architecture.md#modules), using only public `core` and
`linalg`. No changes to shared modules, data imports, file handling,
executable, mapped integrals, SCF or export in G0. The eventual G4 driver
owns interchange. Store signed offsets and sizes as checked `Index` values;
check powers of three, products, endpoints, offsets and allocation sizes
before use. Dense matrices are zero-based and column-major. Results own
their arrays; evaluation takes immutable views and call-local work space.
No ambient cache, parameter file or random state.

## Data types and API

The interfaces as built. The paragraphs marked *clarified in implementation*
give the details and take precedence. This list replaces the first proposal of
2026-12-21, whose names and `Request` fields were not all built.

- Filters: `FilterClass` ([`discovery.hpp`](../../modules/gausslet/include/mahoqc/gausslet/discovery.hpp))
  names a class and fixes depth, counts and channel set. `replay(family, record)`
  repeats the v1 search in MPFR and returns a candidate, not a certificate.
  `synthesize<Real>(angles)` ([`circuit.hpp`](../../modules/gausslet/include/mahoqc/gausslet/circuit.hpp)) returns
  a `Bank<Real>`: owned angles and three contiguous sequences with signed
  origins, without claiming a solved bank.
- `refine(family, center, exponent, target_bits, trace)`
  ([`refinement.hpp`](../../modules/gausslet/include/mahoqc/gausslet/refinement.hpp)), MPFR only and no template,
  returns the bank with tangents, singular values, residuals and radii.
- `LineSpec` ([`cascade.hpp`](../../modules/gausslet/include/mahoqc/gausslet/cascade.hpp)): stages from fine to
  coarse, each a class with its exact pinned box, never a rounded bank, and
  the exact width ratio. It has no spacing and no sites. `Request`: accuracy
  in bits, highest centered moment order, radius and sample caps. A retry
  changes only the work precision.
- `prepare(spec, request)`, MPFR only and no template, returns a `Preparation`:
  even inverse-root taps, flattened amplitudes and error shares, or an
  estimate of the work bits with a reason. `fine_table` is a separate call.
- `assemble<Real>(spacing, expansion, weighted, table, budgets, domain)`
  ([`line.hpp`](../../modules/gausslet/include/mahoqc/gausslet/line.hpp)) joins the transferred data at the
  destination. Spacing, [scaled budgets](../verification/gausslet.md#precision)
  and domain enter here. The returned `Line<Real>` owns them, the **actual
  flattened amplitudes**, the fine overlaps and the Gram row. Translate by
  site label. Queries outside the domain or the certified order are refused;
  a higher order needs a new preparation.
- `evaluate(line,j,t)` returns value, first and second physical derivatives;
  `moment(line,j,m)` integrates the centered power for nonnegative integer
  order, `integral(line,j)` is order zero, `overlap(line,j,l)` integrates
  the actual represented pair. All return absolute numerical error bounds
  with units of the result. Arbitrary potential integrals belong to G1.
- Geometry and filter construction use `Real`. Synthesis of amplitude
  vectors uses `Scalar` and its associated real type; analysis is the
  adjoint. Keep conjugation on bra coefficients, real abscissae, weights
  and norms, no ordering of complex values. No complex eigensolver needed.

Each channel has finite support in a declared integer interval (possibly
empty), with signed origin separate from zero-based storage. Extend by
zero. For every input index $j$ and channel $y$ include $3j$ plus its
entire [support envelope](../formulation/gausslet/gausslet.md#twv-eq-002)
in the output interval hull, including intervening zeros and any requested
halo (empty input gives empty output). Accumulate $y_{n-3j}$ times the
input. Analysis on these same sets sums over the full output with
$y_{n-3j}^{\ast}$; reject mismatched ranges. No wrap or implicit crop.
Analysis after synthesis is identity in exact arithmetic; the other order
is the range projector. Rings belong only to the verifier.

**Part A interface (clarified in implementation (G0 part A)).** In
`mahoqc::gausslet`, `synthesize<Real>(span)` takes angles in radians and
returns an unsolved `Bank<Real>` with owned angles and columns. `Sequence`
stores `first` and contiguous `values`; `Range` stores `first` and `count`.
Arrays are always in scaling, edge sum, left-positive difference order.
`synthesize(bank, channels, halo)` and `analyze(bank, ranges, output, halo)`
use a symmetric nonnegative halo counted in fine sites, default zero, and
canonical empty output starting at zero. Analysis uses the original channel
ranges, including the origins of empty channels. No complex filter taps:
the adjoint uses the same real multiplier on both components. The maps
check the bank layout and finite data, not moment constraints or a branch.

Carry actual finite coefficients, grid and branch, signed weights, derivative
and metric uncertainties forward. Neither finite-box identity nor mapped
weights follow automatically. Preserve stable site order, units, precision,
spin convention, full Hermitian $h$, real symmetric two-index interaction
$\mathcal V$ including diagonal, nuclear energy, orbitals and approximation
metadata for later work.

<a id="solver"></a>
## Regenerating a bank

Generate the three impulses of [`TWV-EQ-001`](../formulation/gausslet/gausslet.md#twv-eq-001)
on the full support envelope with zero cells outside. Apply the rotation
to complete triples, and simultaneous disjoint exchanges only between
layers. Propagate one tangent per angle through the same linear maps,
adding the differentiated rotation times its input at that angle. Check
reflected partners **before** any enforcement of parity.

Assemble [`TWV-EQ-003`](../formulation/gausslet/gausslet.md#twv-eq-003)
and its Jacobian by contracting columns and tangents with identical
weights. In increasing degree keep alternating choices of ordinary detail
(sum for even, difference for odd), then even alternating-frequency center
rows and, if requested, odd alternating-frequency edge sum rows. Divide
powers by $(3N)^m$ to limit dynamic range; verify unscaled rows separately.

### B0: bounded discovery v1 (frozen 2026-12-21)

Freeze that orientation, row order, scaling and the following search for
maximal depths 2, 4, 6, mixed 2, 4, 6, 8, 10 and type I six. No requested
line, moment, destination precision or locality enters it.

1. Solve all rows and variables of each square system. Use the depth-two
   [closed forms](../derivations/gausslet/gausslet.md#twv-eq-103) as
   controls, never seeds. Start 0 has equal angles summing to
   $\operatorname{atan2}(\sqrt{2},1)$. For ordinals 1 through 255 in order,
   reverse the ordinal's digits across the radix point in the first $N-1$
   prime bases in order, mapping each fraction linearly to $[-\pi,\pi)$.
   Set the last angle by the same sum modulo $2\pi$. Use continuous lifts
   thereafter; never split a box at the cut. No literature seeds.
2. At each stored iterate enclose the scaled Euclidean residual and
   Jacobian. Use public [thin SVD](linear-algebra.md) for Newton, applying
   both frames and reciprocal singular values. Bound singular-value errors
   by reconstruction and input errors in spectral norm (Frobenius upper
   bounds suffice). Include frame errors: for each frame with Gram defect
   $e<1$ its polar correction costs at most $e/(1+\sqrt{1-e})$ in operator
   norm by its singular values; propagate both corrections through the
   product. Reject the start for ratio smallest/largest at or below
   $2^{-32}$ (also reject a proved zero matrix). This reserves 224 nominal
   bits at 256 before other losses. Unresolved rank or invalid frames block
   selection. Enclose step error by the linear residual divided by the
   certified smallest singular value, plus update rounding.
3. Stop before testing decrease when residual is at most $2^{-96}$:
   allowing 32 bits of relative conditioning loss aims at about 64 bits
   on unit scale, not a proof. Reject proved negative scaling mass;
   otherwise require strict positivity and independent isolation. Above
   threshold try Newton steps scaled by $2^{-k}$ for $k=0,\ldots,16$ in
   order. Accept first residual norm strictly below $(1-2^{-k-10})$ times
   the old one. This demands resolvable progress even at the last trial.
   Exact equality fails the decrease test. Reject for stagnation (no
   qualifying trial or unchanged stored update), or after 64 updates
   including a final stop check. These limits bound work, not basins.
4. Enclose decisions at stored arguments. Any undecidable comparison,
   including a possible tie, uncertain sign, failed enclosure or exhausted
   search blocks discovery, not permission to skip a start. Replay from
   scratch in separate 256- and 512-bit MPFR processes. Require identical
   decisive prefix dispositions (ordinal and reason through first acceptance),
   not equal step counts, and both candidates in the same independently
   certified isolating box after periodic alignment. Disagreement blocks B.
   Keep class, conventions, version and exact dyadic box as identity;
   ordinal and logs as evidence. Record squared-tap second moment, outer
   mass and frequency response. A poor first root remains a control;
   changing selection needs review and a new version. Depth-ten success
   is unknown; failure proves no absence.

**Replay boundary (clarified in implementation (G0 part B0)).** The MPFR
module routine produces one ordered prefix, not a certified bank. Supply a
trace sink; the test driver alone serializes the evidence. Evaluate starts
with nearest operations, using integer digit reversals, subtracting the
angles in order and wrapping the last into the principal interval. The
stored arguments define the search. Take midpoints of directed moment and
Jacobian enclosures for SVD and the right-hand side; enclose reconstruction
directly against the interval Jacobian (so its input error is included).
Use the largest returned singular value times the sum and product of the
two polar correction bounds in addition to that defect. Log the common
error and singular values, thus enclosing every one. Check rank even on
the final stop. At a candidate report scaling squared-tap second moment,
squared mass beyond half the support radius and real response at zero,
half Nyquist and Nyquist, not selection criteria.

Independent development verification joins the two processes and alone
issues the B0 certificate. Store one JSON object in
`modules/gausslet/tests/isolators.json`: common version and conventions,
then by class the 256-bit `center` vector and negative binary radius
`exponent`. Dyadics are signed hexadecimal integers times two to a signed
decimal exponent (separator `p`). Keep the second candidate (`replay`)
and ordered disposition strings (`prefix`, indexed from zero) as evidence,
not identity. Exhaustion stores only the 256 reasons, never a box. No
coefficient file is loaded by the library. Pin the reviewed JSON content
(including both evidence vectors) by a formatting-independent checksum.
Validate the significand lengths after removing trailing binary zeros.
Fresh searches must reproduce the prefix and land in the **stored** box;
recertify that box without recentering. For regeneration in the original
[runtime environment](runtime-model.md#reproducibility), additionally use
`--exact-regeneration` to compare both vectors exactly; this last check is
not a cross-host requirement.

The test driver leaves `discovery-default` or `discovery-long` traces in
the test working directory, one per class and precision. Records start with
ordinal, update count, trial index (−1 before trials), event. Point vectors
are exact; bounds are alternating lower and upper endpoints. `rows` and
`jacobian` follow equation order, flattening one row at a time for the
trace only. After `sigma`, `frames` gives the left matrix then the
transposed right matrix, both in row order. `rank` gives reconstruction,
left and right polar costs, total radius, smallest and largest singular
intervals and the floor margin
(smallest minus scaled largest). `linear` gives linear residual and step
error norm bounds after `step`; `trial-rows` follows each trial point.
Check both frame defects and reconstruction against exact dyadics, norms
against interval rows, and the linear residual against the interval system.
Check the nearest ties-even trial coordinates and include their actual
rounding distance in the bound. `decrease` gives the scaled step error
including update rounding, trial norm and required target. `response` gives DC, half Nyquist,
Nyquist, squared-tap second moment and outer mass. The final `time` line
reports wall nanoseconds, CPU ticks and ticks per second.

**Scope (owner decision 2026-12-22).** Require the eight certified v1
classes only. W1092 is extended and unresolved. Reproduce its entire v1
exhaustion as evidence alongside the eight successful replays; even a new
success fails reproduction. Promotion and design of a v2 search are separate
later items.

### B: refinement

Use the [independent certificate](../verification/gausslet.md#isolation)
for the pinned box. Starting at its center, refine with Newton, halving up
to 16 times to stay inside and reduce the certified error bound, at most
32 updates per context. For fixed inverse approximation $Y$ and contraction
bound $q<1$, the fixed-point triangle inequality bounds angle infinity
error at any enclosed iterate $x$ by $\|YR(x)\|_\infty/(1-q)$ with outward
operations. Propagate this radius through interval rotations and the actual
requested cascade until budgets hold, or retry/fail. Neither a residual
condition estimate nor box membership suffices. No rediscovery. Native
solve checks at low precision may use a wider neighborhood certified
contractive around the same root if rounding exceeds the pinned box;
they are diagnostics, not branch refinement or line preparation.

**Interface (clarified in implementation (G0 part B)).** The caller checks
v1 identity and the independent certificate, then supplies class, exact
center and radius. The MPFR worker rechecks inclusion and positive mass
using a fixed dyadic SVD inverse at the center and interval synthesis
on the box (expand each trig enclosure by the argument radius since
both derivatives have magnitude at most one). Compare successive outward
upper bounds strictly. Return the bank, final singular values and residual
enclosures, angle bound and column and tangent enclosures over that bound.
For standalone bank checks request an angle error below $2^{-p-48}$,
reserving 48 bits for interval growth; verify actual propagated errors.
Transfer angles, columns and tangents separately by exact dyadic rounding.
Some unwrapped lifts are hundreds of radians from zero; their nearest
single-scalar spacing can exceed the absolute angle ceiling. Preserve each
lift as an exact nearest integer number of radians and a separately rounded
signed remainder (ties to even). Compare their exact sum, never wrap or
recombine at target precision for transfer. The depth-two native diagnostic
alone adds the two parts as a stopping proxy, checked independently against
the guarded root. `Refined.bank.angles` holds work values, not the split
transfer pair. Report single-scalar loss separately. This
is branch metadata, not input to a new synthesis of the transferred taps.
Without MPFR the test harness supplies independent guarded dyadics for
consumer tests only. Native depth-two diagnostics use the analytic
rotation derivatives and thin SVD, stopping against the guarded reference;
no claim of isolation at native precision. The two-angle correction is
private test support, not a general solver.

**Independent B audit (clarified in implementation (G0 part B)).** Use
polynomial analysis at each solve point for the frame and linear checks.
Compare returned residual intervals with that system, singular values with
the last solve, and every origin with the support envelope. Check the
emitted inverse against the full pinned box independently of the worker's
interval extension. Taylor-expand each Jacobian entry at the center.
In any one angle it is a constant plus a first harmonic by
[`TWV-EQ-001`](../formulation/gausslet/gausslet.md#twv-eq-001), so half the
difference at offsets $+\pi/2$ and $-\pi/2$ gives its exact derivative.
Contract each derivative with the fixed inverse before taking magnitudes.
Each mixed second derivative of a Jacobian entry acts on a unit impulse
through exchanges and ordinary or differentiated rotations of norm at most
one, even for repeated indices. Scaled row weights have magnitude at most
one on at most $6N$ sites. Thus Cauchy–Schwarz and the directional Taylor
remainder give at most $\sqrt{6N}(Nr)^2/2$ per entry for box radius $r$.
Charge this through absolute inverse row sums. Require the resulting maximum
row sum, including center defect and linear variation, not to exceed $q$.

## From the grid to the evaluator

For [`GLT-EQ-002`](../formulation/gausslet/gausslet.md#glt-eq-002), sample
$S^{-1/2}$ on an equally spaced full period and use direct cosine sums.
Start at radius 16 and 64 samples; double both within the request limits.
Evaluate $S$ by the positive image sum of
[`GLT-EQ-101`](../derivations/gausslet/gausslet.md#glt-eq-101), pairing
images about the nearest one. Bound a discarded Gaussian series by its
first omitted term divided by one minus an upper bound below one on
successive ratios, separately on either side. Compute each real pair once
and mirror exactly in storage; charge any symmetrization to error. A sampled
inverse on a ring is **not** the desired inverse on the line.

For the highest requested polynomial weight $m$ use the sequence norm
$\|v\|_m=\sum_n(1+|n|)^m |v_n|$. The weight is submultiplicative by the
triangle inequality. With candidate $q'$ form the linear convolution
$r=\delta-q'\ast S\ast q'$ using the Gram **sequence**. Include an
upper bound on the omitted Gram norm times $\|q'\|_m^2$ and arithmetic
error in $u\ge\|r\|_m$. For the positive tail beyond $n$, the successive
ratio is $((n+2)/(n+1))^m\exp[-(2n+1)/(4\rho^2)]$; go beyond the maximum
before using the geometric bound. Require outward $u<1$ and a strictly
positive lower bound on $\sum_n q'_n$. The real continuous candidate
symbol then cannot cross zero. The binomial series for $(1-r)^{-1/2}$
corrects to the specified root, with norm error at most
$\|q'\|_m u/[\sqrt{1-u}(1+\sqrt{1-u})]$. This includes sampling
alias, image truncation and tap cutoff, not just the last observed tap.

Convolve with each mask dilated by $3^{r-1}$ in increasing stage order
([`GLT-EQ-103`](../derivations/gausslet/gausslet.md#glt-eq-103)). Propagate
norm error by submultiplication, including mask errors; do not trim small
interior coefficients. Use dimensionless offsets from $ja$ before applying
physical scale factors. For each primitive let $y=(t-ja-nd)/s$. Multiply
its value by $-y/s$ and $(y^2-1)/s^2$ for the derivatives. For centered
moments of that primitive use its area and first moment $nd$ times area;
integration by parts gives the next from $nd$ times the current plus
$m s^2$ times the preceding moment at current order $m$. Pair overlaps
contract both coefficient arrays against the shifted fine Gram sequence,
not the identity. Sum in fixed index order with pairwise reduction. Keep
unprojected odd residuals for checks.

Bound the effect of omitted amplitudes by the propagated norm error times
a primitive supremum (also for derivatives), or for order $m$ by the
supremum of the absolute primitive moment divided by $(1+|n|)^m$; expanding
$(|nd|+|t-ja-nd|)^m$ reduces this to centered absolute Gaussian integrals.
For overlaps use $|S_n|\le1$ and include both linear error terms and their
product. For a whole row sum use $\sum_n S_n$ instead, since the shifted
lags sample a subset of that positive series.

**Interface (clarified in implementation (G0 part C)).** The MPFR worker
`prepare(LineSpec, Request)` in
[`cascade.hpp`](../../modules/gausslet/include/mahoqc/gausslet/cascade.hpp)
returns the even inverse-root taps, flattened amplitudes, shares by source
and order and operation counts, or an estimate of the necessary work bits
and a reason without a line. Everything is in units of the fine spacing;
the spacing in bohr enters with the evaluator. The width ratio is a pair of
positive integers not above 1024. Stages carry the filter class, the exact
dyadic branch center and its box exponent. A center that does not fit the
work precision without rounding is refused, and there is no entry for a
rounded bank.

- For each doubling, old samples of $S^{-1/2}$ are the even ones of the new
  period; only the odd ones are evaluated. The period is four times the
  radius. Sums, the autocorrelation and stage convolutions use fused
  products in fixed order. The sampled values and their rounding need no
  separate bound: the certificate evaluates the residual of the taps as
  they are, for every order from zero to the requested one.
- Discarded Gram terms are charged by the first omitted weighted term over
  one minus the successive ratio, only after that ratio falls below one half.
- The exact masks are even. Their nonnegative side with the tap radius of
  the refinement is therefore a valid enclosure of both sides; reject a
  pair further apart than twice that radius.
- Each share is one quarter of $2^{-p}$. Geometry has none to spend here
  and stays unused. Order-$m$ errors are scaled by the primitive absolute
  moment: $(|n|+\rho|v|)^m/(1+|n|)^m$ is at most the larger of one and
  $\rho^m|v|^m$, and the normalized Gaussian mean of $|v|^m$ is at most
  $(m-1)!!$. Order zero also covers the three derivative suprema and both
  legs of the Gram row with their product.
- A failed mask or convolution share, stagnating refinement or an estimated
  tap rounding above the root share asks for more bits. The last estimate
  only chooses between more taps and more bits. Reaching a radius or sample
  cap is an error, not a retry.

[`transfer.hpp`](../../modules/gausslet/include/mahoqc/gausslet/transfer.hpp)
exchanges signed base-two significands and rounds once, returning a bound
of the difference. [`gram.hpp`](../../modules/gausslet/include/mahoqc/gausslet/gram.hpp)
joins the transferred amplitudes and forms the Gram row in the destination
type. Storage differences stay separate for each tap; the preparation bound
is known only as a one-norm.

**Destination row (clarified in implementation (G0 part C)).** The proof is
the [verification error model](../verification/gausslet.md#gram-error-model)
for the overlaps of [`GLT-EQ-101`](../derivations/gausslet/gausslet.md#glt-eq-101)
and the stride of [`GLT-EQ-103`](../derivations/gausslet/gausslet.md#glt-eq-103).

- `fine_table(width, bits)` is a separate MPFR worker operation for one
  exact width ratio and one destination precision, with at least 64 guard
  bits. It returns exact dyadic endpoints of $S_n$, the count, the first
  omitted term and an outward tail of both sides. A table is never reused
  for another precision. The caller starts the worker at $\max(256,2p)$ bits.
- `receive_fine` accepts the table only for the same width and precision,
  with complete arrays, ordered endpoints and one common nearest-even
  rounding per entry. It never evaluates an exponential, so builds without
  MPFR consume tables made elsewhere. The weighted Gram sequence of the
  preparation certificate stays separate, with its own cost.
- `gram_row` keeps the index order and the pairwise trees. Each node carries
  its value, the sum of absolute computed nodes and the inherited radius.
  Bounds are inflated for their own counted roundings and underflow.
- `receive` keeps one radius per stored tap and the preparation bound apart.
  A line from `prepare` has zero storage radii and its whole error in the
  norm bound. Missing or inconsistent radii are refused.
- Arithmetic, omitted and transfer terms together must not exceed the
  requested budget; otherwise no row is returned. The row defect and the
  operation counts are diagnostics and decide nothing.

**Evaluator (clarified in implementation (G0 part D)).**
[`ball.hpp`](../../modules/gausslet/include/mahoqc/gausslet/ball.hpp) and
[`line.hpp`](../../modules/gausslet/include/mahoqc/gausslet/line.hpp) are the
evaluator infrastructure. The other headers of this part, listed under
Measurements, are tools of the G0 measurement and no interface for G1.
A ball is a destination number with a radius. Each operation adds its exact
rounding residual and the propagated radii, inflated outward for the
arithmetic of the bound itself. Exponential, cosine, sine and the
complementary error function are Taylor sums with a geometric remainder. So no
accuracy statement of a mathematical library is used, except the rounding of
basic operations, square root, fused product and the constant $\pi$.

- *Quotient and root.* Below, $\omega$ is the least normal number and $u$ the
  half unit. For the rounded quotient $z$ of $x$ and $y$ with radii $r_x$,
  $r_y$ and $q=|y|-r_y>0$ the radius is at least $(|x-zy|+r_x+|z|r_y)/q$. The
  residual and the product may underflow, also to zero. An absolute loss in
  the numerator is magnified by $1/q$, so $3\omega/\min(q,1)$ is added at the
  scale of the quotient, whenever the numerator is not proved to be exactly
  zero. For a root $z$ the radius is at least $(r_x+|x-z^2|)/z$. The same
  rule adds $4\omega/\min(z,1)$ unless $r_x$ and the residual are zero and
  the residual cannot underflow. The minimum matters for large $z$: there the
  quotient itself, and also $\omega/z$, can fall below the range.
- *Exponential.* After exact halvings the series gives
  $E=e^t-1$, not $e^t$. A halving is undone by $E\leftarrow E(2+E)$, which
  keeps the relative error of a small $E$. Once $|E|>1/4$ the sum $S=1+E$ is
  formed and squared for the remaining steps. One is added exactly once.
  Squaring from the start would double the absolute rounding error of $1+E$
  with every halving. The truncated series is charged with twice the first
  omitted term; an uncertain argument with $S(r+r^2)$, $r\le1$. Phases still
  square a cosine and a sine and pay that factor.
- *Position.* With the ball $D=t-ja$ (center $d$, radius $r_d$), the spacing
  ball $A$ (center $a$, radius $r_a$) and the exact stride $s$, let $q$ and $y$
  be the rounded $d/a$ and $qs$. Then $sD/A=y+T+s(D-qA)/A$ with $T=qs-y$. The
  two residuals $d-qa$ and $T$ come from fused products with their own
  rounding radius; $D-qA$ has the additional radius $r_d+|q|r_a$ and is divided
  by the whole ball $A$. The nearest site is subtracted from $y$ before the
  small terms are added. What remains uncertain is one common shift of all
  Gaussians. It is charged once through the next two derivatives. Neither the
  rounding of the quotient nor that of the product stays in it.
- `assemble` joins spacing, transferred taps, the weighted preparation norms
  by order, the fine table, budgets and a domain (largest site label and
  largest $|t|/a$, both at most 4096). It forms the Gram row and refuses the
  line if the row misses its budget. `evaluate`, `moment`, `integral` and
  `overlap` return a value and an absolute bound in units of the result.
  A bound above its budget is an error, never a returned value.
- One exponential of the offset, its powers and the squares of the certified
  overlaps $S_k$ of
  [`GLT-EQ-101`](../derivations/gausslet/gausslet.md#glt-eq-101) give all
  Gaussians.
- Charges kept apart: arithmetic, stored taps, preparation norm of the order
  in question, spacing, fine overlaps and omitted Gaussians.
- Order $m$ needs the preparation bound of order $m$; a line certified
  through order $M$ refuses larger moments and polynomial degrees.

<a id="kernel-cut"></a>
*Kernel cut.* For offsets up to $f_0=33/64$ the majorant
$H_l=(1+l^2/\rho^2)\exp((f_0l-l^2/2)/\rho^2)$ bounds the value and two
derivatives at both sites $\pm l$. The kernel stops before the first $l$ with
$H_l$ below the cut and $H_{l+1}/H_l<1/4$; the rest on both sides is at most
$4H_l$. A weight of polynomial degree is accepted if its growth times this
ratio is at most one half. The evaluator cuts at $\epsilon/16$ with
$\epsilon=2u$. The measurements cut at $2^{-40}\epsilon$, because moments of
the site sum and the coefficients multiply the omitted part. The kernel needs
the certified fine table. At 24 bits and widths $3/4$ and $1$ that table ends
before this cut can be shown. Then the last $l$ is used whose ratio is still
available, but only if $H_l<\epsilon/256$ and all ratio checks hold;
otherwise the call fails. The table is not extended. Such kernels are
counted, and a cut given by the caller is never relaxed.

<a id="measurements"></a>
**Measurements (clarified in implementation (G0 part D)).** They depend on the
line and the width ratio only, not on $a$.
[`measure.hpp`](../../modules/gausslet/include/mahoqc/gausslet/measure.hpp)
has polynomial records 1–3, [`fit.hpp`](../../modules/gausslet/include/mahoqc/gausslet/fit.hpp)
record 4, [`smooth.hpp`](../../modules/gausslet/include/mahoqc/gausslet/smooth.hpp)
the sampling and action defects and
[`locality.hpp`](../../modules/gausslet/include/mahoqc/gausslet/locality.hpp)
the norms, masses and the Fourier share.

- Sums over all sites are exact finite sums over the stored taps for each
  fine site; there is no site halo to converge. Omitted Gaussians and the
  preparation error are charged with the polynomial weight.
- The fit uses the thin singular value decomposition of `linalg`. Its
  defects (orthogonality of both factors, residual) are measured afterwards
  and enter the bound. The caller may supply approximate thin factors instead;
  wholly empty ones are computed. Supplied factors must have the prescribed
  dimensions and finite entries, and nonnegative, nonincreasing singular values
  with a positive first one
  ([GLT-AS-002](../derivations/gausslet/gausslet.md#glt-as-002)). This is
  checked before any element is used and refused as `invalid_input`, because no
  measured defect reveals a wrong order. An empty kept set, possible only for
  a zero matrix, an unresolved cutoff and an unresolved kept space are
  `numerical_failure`. The cutoff follows the accuracy goal, also in a wider working type. Record 4
  is the defect of the delivered coefficients; their distance from the exact
  truncated solution is a separate number.
- *Distance of the fit*
  ([`GLT-EQ-108`](../derivations/gausslet/gausslet.md#glt-eq-108)). Let $\eta$ bound the matrix radius, the residual of
  the factors and both corrections to orthonormal factors, $s$ be the last
  kept and $n$ the first rejected singular value plus $\eta$, $l$ and $r$ the
  orthogonality gaps, $b$ the norm of the target and $e$ the norm of its
  remainder. With $\theta=\eta/(s-n)$, $\tau=\theta+\eta/s$ and
  $v=v_0+(l+r+lr)b/s$, where $v_0$ is the rounding radius of the coefficients
  of norm $c$, the distance is at most
  $(\theta(e+(\theta+2l+l^2)b)/s+\tau(c+v))/(1-\tau)+v$. For a nonpositive gap
  or $\tau\ge1$ this estimate gives no bound, and the fit is refused.
- The Fourier share is one minus the integral below $\pi/a$, by
  Clenshaw–Curtis quadrature with a bound from an ellipse of analyticity
  ([`GLT-EQ-109`](../derivations/gausslet/gausslet.md#glt-eq-109)).
  The $n$ intervals ($n+1$ nodes), the quadrature remainder and the dropped taps
  are reported.
- *Arguments outside the supported range.* A negative position shift, a
  derivative order other than 0 to 2, a negative polynomial degree and an
  amplitude range that is not centered are `invalid_input`. Positions and sites
  whose fine index could overflow, overflowing index differences, Chebyshev or
  binomial coefficients, and binary exponents beyond twice the transfer limit
  are `unsupported`. The checks precede the arithmetic they protect.

<a id="precision"></a>
## Precision and failure contract

Follow [scalar rules](scalar-types.md) and [one precision per process](runtime-model.md#numerical-context).
Use the same templates for binary32, binary64, binary128 and MPFR; no fixed
floating type, bare floating literals, implicit widening, deduced arithmetic
results or host-precision trigonometry. Use exact small integers, checked
larger conversions, `math` constants and functions, and traits for precision
and range. Never promote rounded angles to manufacture precision.

- Allocate one unit $2^{-p}$ per scaled observable **after propagation**,
  divided equally among all masks together, inverse-root error, geometry
  and convolution arithmetic (split mask and convolution shares equally
  among stages). Multiply incoming errors by upper norms of later dilated
  factors, including their errors, and by observable sensitivities. Include
  cross terms, both legs of overlaps and all terms of sums. Tighten shares
  proportionally for smaller budgets. This excludes physical alias defects.
- Caller/test driver starts guarded work at MPFR $\max(256,2p)$; double
  in fresh processes at most three times, never beyond request limits.
  Retry from exact spec for insufficient work bits (rounding-dominated
  residuals, refinement stagnation or propagation). Signal retry by a
  work estimate and reason in the preparation report, without a line.
  Exhaustion is terminal. Discovery ambiguity, unsupported destination
  accuracy, range, unknown elementary error or storage loss cannot be
  waived by more producer bits.
- At a legal same-context boundary use explicit `math::convert`; across
  contexts transfer signed integer significands and binary exponents exactly,
  rounding once to nearest ties-even by retained and discarded bits including
  subnormal spacing. Reject overflow. Ordinary same-type round-trip decimal
  text is insufficient. Transfer bound endpoints exactly or widen outward.
  Charge actual geometry and amplitude conversion differences including
  computed tails rounded to zero (not nonzero decimal inputs underflowing).
  Never reflatten rounded banks. Recheck ranges, symmetry, positive DC and
  destination budgets; the weighted correction certificate concerns the
  work candidate, not a claim of exact correction by its rounded copy.
  Charge storage, conversion and destination arithmetic separately from
  preparation, using the actual stored expansion.
- Use the [verification error model](../verification/gausslet.md#precision)
  including cancellation and underflow. Report work and target bits, bounds,
  condition estimates, cutoffs, branch and residuals. Determinism has the
  [runtime scope](runtime-model.md#reproducibility).

Throw `mahoqc::Error` without printing: `invalid_input` for malformed
specifications, nonfinite input, nonpositive scales or invalid orders;
`unsupported` for unavailable types, unsupported classes or size limits;
`not_converged` for exhausted searches or cutoffs; `numerical_failure` for
unresolved conditioning, branch ambiguity, range breakdown or failed
bounds; `internal_error` for violated internal invariants. Do not return a
partially certified line. See [parts and gates](../verification/gausslet.md#parts).
