# G0 verification plan: one-dimensional gausslets

Proposed, 2026-12-21. No implementation, verifier, test result or scientific
approval is claimed. [Notes](../notes/gausslet/g0-gausslet-notes.md),
[derivation](../derivations/gausslet/gausslet.md), [formulation](../formulation/gausslet/gausslet.md),
[design](../design/gausslet.md).

## Source fidelity

Read [Evenbly and White (2018)](../references/bibliography.md#evenbly-white-2018),
Eq. (1), Fig. 5 and Eqs. (38)–(45), on columns. Number (1,2,3), (4,5,6)
left to right, subtract two. Check input 2 at zero, 3 and 4 on (1,2):
the $\pi/4$ gate gives left-positive difference and sum respectively,
opposite the literal residues of (45). Test the gate and caption convention,
edge center $3/2$, first rotation then exchange then second rotation, no
terminal exchange. Check connectedness within the reflection-commuting
subgroup. Distinguish (47) and (48). Check the
[family interpretation](../notes/gausslet/g0-gausslet-notes.md) against
[White (2017)](../references/bibliography.md#white-2017), Secs. III–V and
Eqs. (10)–(14), (16)–(25), including the point-order observation on
p. 244102-5. Record physical dilation, full versus partial correction and
branch selection separately. Printed-angle comparisons are private only;
no published angle enters a seed, threshold, fixture or public record.

## Independent verifier and mathematical checks

Plan a separate Python development verifier using exact rationals and
symbolic radicals for identities, outward intervals for certificates and
high-precision numerics for convergence studies. Derive inputs from the
equations, not production expansions. Record assumptions, bounds, residual
maxima and offending indices. Repeating production at more bits is not an oracle.

**A — columns and boundary.** On verifier rings divisible by three and
longer than twice the support span assemble the dense transform independently
in outer sum/difference coordinates. Check both products exactly for
rational circle points (cosine $(1-v^2)/(1+v^2)$, sine $2v/(1+v^2)$),
including different angles per layer. Check depths one and two symbolically,
including [`TWV-EQ-103`](../derivations/gausslet/gausslet.md#twv-eq-103).
Compare actual line columns, every channel pair and overlapping stride,
first disjoint shifts, support endpoints, parity and translation for zero,
right angles and nonspecial angles (layer $k$ at $(-1)^k k/7$ radians,
depths 1, 2, 4, 10). Use unequal signed channel intervals starting at
−3, 0 and 2 with lengths 4, 2 and 3, plus empty and single-channel cases.
Check full output and two extra halo cells per side, complex inner products,
analysis after synthesis and the reverse projector on an extra halo impulse.

<a id="isolation"></a>
**B0 — independent isolation.** For every [v1 search](../design/gausslet.md#solver)
propagate polynomial inputs on three residues through **analysis**, shifting
the cell variable across exchanges and tracking the alternating sign per
cell. Extract centered rows at cell zero and differentiate these polynomial
operations independently. Cross-check with independent root iterations
from the accepted neighborhood and the analytic depth-two controls.
Use the scaled system $R$ and its Jacobian $J$ in an unwrapped chart;
align replays by integer periods with enclosed $\pi$. Around the first
256-bit candidate $x$ try closed infinity balls $B$ of radii $2^{-40}$,
$2^{-48},\ldots,2^{-96}$ in order. Require both candidates inside and
positive scaling sum throughout. Freeze a dyadic approximate inverse $Y$
of $J(x)$ per attempt. Use outward interval operations starting at 512 bits,
doubling to 4096 on unresolved tests, including constants, trig endpoints
and interior extrema, $R(x)$, $J(B)$, inverse applications and norms.
Require $q=\sup\|I-YJ(B)\|_\infty<1$ by interval row sums and strict
inclusion of $x-YR(x)+(I-YJ(B))(B-x)$ inside $B$. This proves $Y$
nonsingular and contraction into the box, hence one root there only.
Keep the first certified common box or block B. For B re-enclose these
operations at the needed precision and use the [distance bound](../design/gausslet.md#solver)
at each refined iterate, not the original box radius.

**B — branch and discrete exactness.** For all nine systems compare
unwrapped solutions, all three columns and tangents, original unscaled
centered and uncentered sums, parity-forced rows, positive mass, alternating
zeros by differentiation at $\pi$ and first unconstrained orders (include
next nonautomatic row per channel). Record zeros, resolved failures and
unresolved orders distinctly. Check [`TWV-EQ-004`](../formulation/gausslet/gausslet.md#twv-eq-004)
by reconstructing monomials on every residue at origins 0 and 1, through
one degree beyond the guarantee. Check every scaling moment below twice
the minimum count and the next even term against squared leading details
in [`TWV-EQ-105`](../derivations/gausslet/gausslet.md#twv-eq-105).
Only an actual first failed detail order fixes the exact doubled order.

**C — continuous oracle.** Recheck the [image-strip proof](../derivations/gausslet/gausslet.md#glt-eq-102)
including bin endpoints and both tails. For order 18 and weighted tail
below $2^{-320}$ (64 bits beyond MPFR-256), substituting the first
omitted index one above radii 1620, 2990, 4820 at widths $3/4,1,5/4$
respectively gives conservative planning estimates. Recompute outward;
these are tap estimates, not propagated budgets or production cutoffs.
For scale, rounding 4820 up to production radius 8192 with 32768 samples
would mean about 268 million cosine terms even with mirrored taps, plus
about 268 million products for direct full tap autocorrelation alone.
The weighted correction and multiple stages may demand still more work.
Pilot the cost before committing to this baseline, not just the bulk oracle.

- Transform the **real-space Gram series** in bulk with independent
  high-precision Fourier transforms. Bound both Gaussian tails geometrically,
  require a positive lower endpoint before inversion, and enclose transform
  arithmetic including twiddles. For period length $P>2K$ and retained
  radius $K$, aliases into these taps come from disjoint indices of
  magnitude at least $P-K$; use the strip tail there with the same or larger
  weights. Double from the next power of two above $2K$ until propagation
  passes. Check taps 0, 1, half radius (floor) and endpoint by adaptive
  quadrature of [`GLT-EQ-002`](../formulation/gausslet/gausslet.md#glt-eq-002),
  splitting near the minimum and at cosine zeros. Growing nonperiodic
  eigensolves (sizes 17, 33, 65) are small central cross-checks only.
- Cache translated **function samples** by stage, integer shift and offset;
  sum the preceding stage at child sites, not flattened masks. Compare
  [`GLT-EQ-003`](../formulation/gausslet/gausslet.md#glt-eq-003) and the
  dimensionless dilation independently; include repeated and reversed
  mixed masks. Use differentiated samples and numerical differentiation
  as cross-checks. C may use verifier evaluation before D.
- Form the entire Gram row independently: start with the fine Gram sequence,
  correlate with the verifier tap autocorrelation, then at each stage sum
  shifted previous overlaps weighted by mask pairs and subsample by three.
  Compare the actual finite row too, via zero-padded linear autocorrelation
  of the delivered amplitudes against Gaussian overlaps. Cover at least all
  lags with intersecting center envelopes; extend until the omitted absolute
  row sum passes. For amplitude radius $K'$ and lag $j$ beyond intersection,
  bound by squared amplitude one-norm times $S_{3^R|j|-2K'}$, summing
  both tails by decreasing ratios. Add omitted-tap and mask errors. Check
  lags 0, 1, 2 and last retained by split product quadrature. Outside
  retained centers use absolute coefficients and complementary Gaussian
  integrals, including polynomial factors for derivatives and moments.

## Approximation measurements (D)

First converge arithmetic and cutoffs at fixed branch. Extended grid:
$a=1,1/2,1/4$ bohr, $\rho=1,3/4,5/4$, each bank singly, mixed depths
4→4, 4→6, 6→4, 8→6→4 and 4→6→8. These are controls, not defaults.
Use $x=t/a$, sites $j=-1,0,1$, offsets $x-j=0,\pm1/6,\pm1/2,\pm1,\pm4,\pm8$;
add both ends of the first sign-changing interval on the positive
$1/32$ mesh through 8 if present. Check translation, parity and physical
scaling of values and both derivatives. Integrate signed area and centered
moments through $2L$ ($L$ the smallest stage count), compare with
[`GLT-EQ-004`](../formulation/gausslet/gausslet.md#glt-eq-004) and derivatives
of [`GLT-EQ-104`](../derivations/gausslet/gausslet.md#glt-eq-104); report
$w_j/\sqrt a-1$, signed $\eta_m$ and odd residuals separately from norm.

**Polynomial tests.** For degrees 0 through $L+1$ use $(x/10)^m$ and
$T_m(x/10)$. Keep four distinct records:

1. Differentiate the fine comb [`GLT-EQ-105`](../derivations/gausslet/gausslet.md#glt-eq-105)
   for every degree. Bound noncentral images by summing absolute polynomial
   contributions (replace $t$ by $t+2\pi\mathrm i k s^2/d$ in each power)
   times the image Gaussian, using increasing absolute-power majorants and
   a geometric remainder after their successive ratios fall below one.
2. Transform the constructed coefficients by $\sqrt S$ convolution and
   successive analysis, dropping details. **Only degrees below $L$** must
   satisfy the image plus numerical bound on coarse synthesis. Above that
   report the coarse discrepancy without this bound. Require a resolved
   linear detail for the analytic W212 control; no halo cures its loss.
3. Measure sampled [`GLT-EQ-005`](../formulation/gausslet/gausslet.md#glt-eq-005)
   separately. Above its degree range evaluate the identical sum with
   coefficients $w_j P(ja)$ solely as a diagnostic.
4. Independently fit by equal-weight least squares, never replacing samples.
   Use exactly sites −12 through 12, 257 equispaced nodes including both
   ends of $[-4,4]$, and truncated SVD retaining singular values strictly
   above $2^{-\lfloor p/2\rfloor}$ times the largest (reserve half the
   bits against amplification). Report rank and coefficient uncertainty;
   unresolved cutoff separation fails. This finite fit has no implicit
   outside sites; repeat with −16 through 16 to measure window sensitivity.

For infinite sums start with centers through $|x|=16$ and double the halo
until the omitted polynomial-weighted sum meets its share. Bound translated
shapes by the strip envelope convolved with absolute finite masks and
Gaussians: split at half the distance to the observation interval, using
exponential tap tails on one side and Gaussian decay on the other. Sum
polynomial times exponential majorants by decreasing ratios. For every
record use 256 disjoint holdout midpoints of equal bins on $[-1/2,1/2]$
and uniform integrated RMS there (square root of mean squared error).
Report sampled maximum, **not** a continuum bound; propagate point radii
through max and integrate squared-error intervals before square rooting.

**Sampling and locality.** Use constant one, $\cos((x-c)/s_0)$ and
$\exp[-(x-c)^2/(2s_0^2)]$ for both $f$ and multiplier $U$, all pairs at
common scales $s_0=1,2,4,8$ and independent offsets $c=0,1/3$.
Compare $E_j(f)/w_j$ and $[I_j(Uf)-I_j(U)I_j(f)/w_j]/w_j$ with direct
quadrature and check the [Taylor and product bounds](../derivations/gausslet/gausslet.md#glt-eq-106)
using absolute moments at orders 2 and 4. Record $a^r\|G_0^{(r)}\|_2$
for $r=1,2$, squared mass outside $|t|\le 4a$, least integer radius in
units of $a$ with omitted squared mass at most $2^{-20}$ (a fixed one-part-
per-million diagnostic), and fraction of Fourier squared norm above
$|\omega|=\pi/a$ by Gaussian transform and Parseval. Include tail and
integration uncertainty. A mask zero does not guarantee resolution.
After pilots and **before** G1 promotion require reviewed quantitative
locality, resolution, sampling and cost thresholds and independent
confirmation on the proposed branch. No G0 physical accuracy promise;
retain full small-basis comparisons at G2.

<a id="precision"></a>
## Precision and tolerances

Use [the numerical contract](../design/gausslet.md#precision). For $p$ bits
let $u=2^{-p}$. In normal range bound a chain of $k$ rounded operations by
$ku/(1-ku)$ times the sum of absolute contributions when $ku<1$; count
products and pairwise tree depth, not just output length. Propagate radii
by addition and products by both linear terms plus their product. Enclose
argument sensitivity over the entire interval. Use half-ulp correctly
rounded MPFR functions in normal range; for each binary32, binary64 and
binary128 library require recorded version and documented per-function
ulp maxima over the used domain, including constants, or independently
enclose each actual call by a directed MPFR interval on exact arguments
in a separate process and charge its discrepancy. No unbounded libm path.
Use exact dyadic or outward-inflated arithmetic for bounds themselves,
including absolute underflow allowances, cancellation, subnormal spacing,
range and positive denominator checks. A vacuous count, zero-containing
divisor or unknown error fails; do not silently increase producer bits.

**Fixed numerical ceilings (proposed).** Compare absolute errors in the
following units. Set $C=\min(2^b u,2^{-8})$ per row. The exponents reserve
8 bits for short bank reductions, four more for long sums and area, two
more per derivative for fine-scale amplification, and up to 20 for signed
cancellation or two-leg contractions. The absolute cap preserves at least
eight fractional bits even at binary32. These are required accuracy floors,
not roundoff estimates or limits on the size of physical defects.

| Observable | Dimensionless comparison | $b$ |
| --- | --- | --- |
| Bank | max column, angle in radians, stride, row divided by $(3N)^m$, lattice reconstruction on powers scaled by $(6N)^m$ near the origin | 8 |
| Gram | absolute row sum of errors including omitted lags | 20 |
| Value, first and second derivatives | multiply by $a^{r+1/2}$, $r=0,1,2$ | 12, 14, 16 |
| Signed area | divide by $\sqrt a$ | 12 |
| Signed moments | divide by $a^{m+1/2}$; also check $\eta_m$ | 20 |
| Reconstruction | point, sampled maximum and RMS errors on scaled polynomials | 18 |
| Samples and smooth action | weight-normalized defects above | 18 |

Require propagated preparation $\le u$ total, destination (including
storage) $\le C/2$, independent reference $<C/4$, and agreement within
the **sum of actual budgets**, also below $C$. Compare original unscaled
rows with the corresponding rescaled absolute budgets. Tighten all shares
proportionally for tighter requests. Apply the same rules to native bank
checks with no preparation credit. Use reference bits starting at
$\max(512,2p+64)$, double at least once, up to 4096. For quadrature halve
panels and double order from 16, at most eight refinements; require two
successive changes below $C/32$ and estimated uncertainty (four times
larger change plus tails and arithmetic) below $C/4$. Record this only as
convergence evidence. For a certified bound require interval integration
or an analytic remainder, not mesh agreement. Guard-only tiny defects
require separate absolute uncertainty below one eighth of a resolved
nonzero magnitude (also satisfy the fixed diagnostic ceilings below);
require parity zeros by absolute bounds. Do not require nonzero target
digits below storage noise. Resolve the signed area defect and second
moment of W432 at each width at guard precision, not by subtracting two
already rounded target results.

**Budget examples, not results.** For binary32 area $p=24$, $C=2^{-12}$:
preparation gets four shares of $2^{-26}$, destination $2^{-13}$ and
reference less than $2^{-14}$. For signed order 18, $C=2^{-8}$ at 24 bits
and $2^{-236}$ at MPFR-256; preparation shares are respectively $2^{-26}$
and $2^{-258}$, destination ceilings $2^{-9}$ and $2^{-237}$, reference
below $2^{-10}$ and $2^{-238}$. For example a 64-operation path with
absolute term sum $2^{12}$ already costs at least $2^{18}u$ under the
chain bound, before storage: insufficient at 24 bits, within the 256-bit
destination allocation only if remaining charges fit. Demonstrate a
capability limit with the actual breakdown, never infer success from this
example or tune ceilings after seeing data.

<a id="parts"></a>
## Implementation parts and acceptance

Each checkpoint needs independent evidence, review and provenance before
advancing. None has passed. Proposed default and extended matrices:

- **A:** default exact small cases, depth-two nonspecial and finite complex
  checks; extended all rotations and shifts above. **B0:** default replay
  one depth-two start and verify stored isolators; extended fresh v1 dual
  searches for all nine including depth ten. Record every start disposition,
  accepted steps, backtracks, rank margins, comparisons, enclosures and
  time by class. At most 256 starts × 64 updates × 17 trials per class per
  precision. Failure blocks B pending reviewed redesign, never a smaller set.
- **B:** default both depth-two and mixed four, extended all nine. Require
  certified branches and discrete checks for every bank, every target.
  Separately require successful native Newton correction from the certified
  center displaced by $2^{-8}$ in the first angle for both depth-two banks
  (iterate to bank ceiling); record native conditioning and compare with
  guarded bank consumption, not discovery at low precision.
- **C:** before acceptance pilot the largest predicted radii by width,
  order and precision including order 18 and longest mixed cascades. Cost
  production cosine sums, weighted residual convolutions, guard retries,
  transfers and independent transforms, sample reuse and Gram checks.
  Cap each radius at 16384 fine sites, transforms at 131072 samples and
  translate halo at 4096 final sites. Record predicted and actual operation
  counts, peak storage, timings and achieved propagated errors. Default
  one W212, repeated mixed four and 8→6→4 with sparse oracle checkpoints;
  extended all widths and stage orders, full rows and oracle regeneration.
- **D:** default W212 and W432 at $a=1/2$, unit width, site zero, offsets
  0 and 1/2, lags 0 and 1 plus row bound, moments 0–2, constant and linear
  polynomial records, cosine and displaced Gaussian at scale 2, locality
  diagnostics and rejection samples. Extended full D grid. Require default
  successes A, B, C (through order two) and D for binary32, binary64,
  binary128 and MPFR-256, including actual guarded transfer. Compare
  binary128 directly with MPFR-256 and repeat at MPFR-512, same geometry
  and branch, within summed errors as well as against independent references.
  Require full extended C and D diagnostics including highest moments at
  a fixed **256-bit accuracy goal** (use $p=256$ in the ceiling table).
  Evaluate these separately in MPFR-512 and repeat at 1024 bits, including
  geometry, storage and arithmetic at those precisions, with independently
  guarded preparation. This leaves guard digits for cancellation instead of
  moving the goal with work precision. It is not a pass for consumption of
  a 256-bit line. Run all four target paths and record any additional
  demonstrated capability limits against their own ceilings. No
  unresolved required result passes. Require fresh-process reproducibility
  and explicit rejection of nonfinite inputs, bad ranges, over-order calls,
  insufficient destination budget, forced cutoff and retry exhaustion.

**Mutation witnesses.** Require the named numerical or contract failure,
not a timeout:

| Mutation | Required failing check |
| --- | --- |
| Reverse layers, omit swap, wrong edge phase, sign or reflection | A ordered signed impulse columns, edge parity and translated endpoints |
| Crop or wrap, omit conjugation in complex inner product | A halo impulse and complex adjoint identity |
| Drop last order or change alternating channel | B independent row inventory and unscaled analysis moments |
| Wrong tangent sign; substitute another root | B independent Jacobian; B0 common box and B pinned identity |
| Gram inverse, wrapped tails, understated radius or suppressed cutoff | C weighted residual, independent tap tail and actual range audit |
| Missing stride, doubled normalization, reversed mixed stages | C translated 8→6→4 samples against ordered reference and reverse control |
| Missing derivative width; norm for area | D nonunit derivative scaling; signed area at half spacing |
| Identity shortcut | C raw finite contraction of a shortened array containing only amplitude 2 on one normalized Gaussian; direct squared norm 4 (not a certified line) |
| Narrow through binary64 or binary128 | D exact transfer of $1+2^{-90}$ to binary128 and $1+2^{-180}$ to MPFR-256, bitwise and digit-sensitive off-center values |
| Substitute fitted coefficients for samples | D direct weighted-sample sum and W212 linear diagnostic |

Follow [test run time](README.md#test-run-time): representative combinations
of every case type by default, including mutation witnesses and compact
independent reference slices (about 1 MB per module). Each test about
30 s maximum; fit remaining suite headroom against about two minutes at
`-j8` including Debug sanitizers, respecting existing exceptions. Expensive
replays, regeneration and full grids require `MAHOQC_ENABLE_LONG_TESTS=ON`,
label `long`, before pushes, at milestones and weekly/manual CI. Propose
one thread, 512 MiB per default test, 2 GiB and 30 minutes per extended
checkpoint including pilots, work cap 4096 bits. These are planning limits,
not approved host exceptions. At every checkpoint record host, build,
libraries, threads, CPU and wall time, peak memory, precisions, radii,
failures, mutation evidence and suite headroom. If impractical stop for
review; do not hide missing coverage or relax thresholds.
