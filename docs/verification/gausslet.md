# G0 verification plan: one-dimensional gausslets

Proposed, 2026-12-21. The [part A record](#part-a-record) and
[B0 record](#part-b0-record), [B record](#part-b-record) and [C record](#part-c-record) report executed checks. Scientific review is pending. [Notes](../notes/gausslet/g0-gausslet-notes.md),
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

<a id="part-a-record"></a>
### Part A record

The [integer verifier](../../tools/symbolic/verify_gausslet.py) passed both
exact Gram products, reflection and support on 15- and 27-site rings. It
pulls rows back through the rotations, then through the edge gate. Clearing
the squared circle denominators leaves degree at most four per parameter;
the five-point tensor grid therefore verifies identities, not just samples.
The three [depth-two reductions](../derivations/gausslet/gausslet.md#twv-eq-103)
passed, retaining the starting-cell term until imposing zero detail mass.

2026-12-21, AI assistance: Pi, GPT 6.3 astra. The focused GCC Debug
sanitizer build passed `gausslet-finite`, `gausslet-circuit` and
`gausslet-circuit-long` (0.28, 18.38 and 73.11 s wall respectively;
combined 73.50 s wall, 10.07 s CPU, peak child RSS 50656 KiB at `-j2`).
The [C++ probe](../../modules/gausslet/tests/test_circuit.cpp) exercised
full and padded complex maps, signed translations, empty and single
channels, adjoint and projector, nonfinite and malformed inputs and index
limits. Two fresh processes emitted identical exact dyadics for each grid.

On the 48-case extended grid the largest absolute column and stride
errors in units of $u$ were, respectively, 2.452 and 9.662 (binary32),
3.863 and 16.791 (binary64), 3.570 and 12.970 (binary128), 3.478 and
12.183 (MPFR-256), rounded up. Reflection residuals were zero. The
largest stride defect was the zero-shift difference-channel norm at
depth ten, nonspecial binary64. These are direct checks of delivered
coefficients, not forward estimates for arbitrary angles. The verifier
contracts the emitted dyadics exactly at each stride. It bounds each
reference sine and cosine by summing individually floored rational Taylor
terms and charging one last place per term plus the alternating remainder;
the right-angle target is exact, with a separate alternating arctangent
check of the argument. It composes rotation errors in operator norm,
including products, and bounds the final radical by integer square root.
The largest reference radius was below $5\times10^{-94}u$ across 512 and
1024 bits (576 and 1152 for MPFR). The bank destination limit was $128u$,
without preparation credit. An additional separate directed MPFR 4.2.2
check at 1152 bits bracketed square root, sine and cosine on the probe's
exact arguments and pi for right angles (524 checks, maximum discrepancy
below $1.467u$ including pi). No global libm accuracy is inferred.

Private mutation builds failed at depth two, binary32, general angles:
reversing the center coupling sign failed the ordered scaling impulse at
−3; shifting the swap one site, omitting it, dropping the final layer and
reversing the angle order each failed that impulse at −4. Interchanging
edge residues failed sum reflection at −4; reversing the difference
sequence failed its signed impulse at −4. Cropping the padded range failed
`Halo endpoints`; removing bra conjugation failed `Conjugated complex norm`.
The mutation driver initially expected the residue exchange to reach the
signed comparison first; the earlier reflection failure was retained.

After review, the focused four-type GCC Debug sanitizer run passed 3/3.
The scalar checker then flagged a deduced arithmetic index in the test.
With the index type explicit, all three checks passed again (finite 0.03 s,
circuit 0.78 s, long 5.53 s; combined 5.55 s wall, 6.35 s CPU, peak child
RSS 51332 KiB). In each channel, extending
the real impulse at $j=-2$ by a preceding zero added three leading zero
sites without moving the taps. Analysis recovered the two slots and kept
an empty channel at origin 7. Rebuilt C++ mutants reversing slot indices
in both maps, reversing only real analysis, or resetting empty origins
failed `Ordered real impulse`, `Ordered real analysis` and
`Empty channel origin`, respectively. Against the configured default grid, removing
binary128, MPFR or both, or adding a 257-bit label failed the grid check.
Repeating the MPFR case failed the duplicate check. Omitting binary32
from the configured list failed the native-type requirement.

Host: Intel Core i5-9600, GCC 15.2.0 or Clang 21.1.8, glibc 2.43,
OpenBLAS ILP64 0.3.32 (one thread), full builds with MPLAPACK `f1575f6`,
GMP 6.3.0, MPFR 4.2.2 and MPC 1.3.1. Builds used Ninja `-j4`, tests
`-j2` at low scheduling priority. Suite measurements below give wall and
summed CPU seconds, then peak child RSS in KiB. They do not establish
`-j8` suite headroom.

- GCC Debug sanitizers, two types: 341/342 (5766.47, 3768.45, 734920).
  All 22 samples passed. The only failure was the existing binary64 water
  STO-3G RHF frequency regression, wall timeout at 300.21 s; not rerun.
- Clang Release, two types: 342/342 (1014.31, 644.58, 175444), including
  that regression in 2.40 s. Clang initially rejected implicit signed
  storage conversions. After correcting them, the focused GCC checks
  passed again (two types 2/2; all types with long 3/3, unchanged maxima).
- GCC Debug sanitizers, four types, regressions excluded: 302/302
  (3302.64, 5771.13, 783548), including all 24 samples.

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

<a id="part-b0-record"></a>
### Part B0 record

2026-12-21, AI assistance: Pi, GPT 6.3 astra. **B blocked.** W1092
exhausted v1 at both precisions. The other eight classes have
[common boxes](../../modules/gausslet/tests/isolators.json). No absence
claim and no change of starts, thresholds or class set.

The [checker](../../tools/symbolic/isolate_gausslet.py) uses integer
interval endpoints on a binary grid. It translates centered powers by
binomial expansion, changes cell sign for alternating input, and replaces
one transposed rotation at a time by its derivative. It encloses pi by
alternating arctangent series, radicals by integer square root and trig
endpoints by halving, alternating series with next-term bounds and angle
doubling. It includes possible interior extrema. Integer elimination only
proposes the fixed inverse; row sums and strict inclusion are checked
outward. Three independent fixed-inverse iterations remained inside each
box with final scaled residual components below $2^{-160}$; both small
positive depth-two controls passed at the same bound.

Scratch GCC Release, same host and four-type libraries as A, one BLAS
thread. Default replay and stored-box checks passed together in 0.24 s
wall, 0.31 s CPU, peak child RSS 22604 KiB at `-j2`. The fresh `long`
check **failed** at the W1092 gate after running all nine (108.70 s wall,
108.58 s CPU, 22540 KiB). The [probe](../../modules/gausslet/tests/test_discovery.cpp)
wrote separate exact-dyadic event streams by class and work precision.
Both precisions agreed on every disposition through first acceptance or
exhaustion. Counts below are per precision over that prefix. CPU columns
are 256/512-bit replay seconds, excluding checker CPU. Wall includes both
and the checker. Each certificate used 512-bit fractional endpoints and
radius $2^{-40}$; $q$ and image radius were strictly below the powers of
two with the listed exponents.

| Class | Ordinal | Updates | Backtracks | CPU 256 / 512 | Wall (s) | q / image exponents |
| --- | --- | --- | --- | --- | --- | --- |
| W220 | 0 | 5 | 0 | 0.0027 / 0.0032 | 0.035 | −36 / −76 |
| W440 | 0 | 7 | 3 | 0.0212 / 0.0367 | 0.114 | −27 / −67 |
| W660 | 1 | 35 | 246 | 0.2877 / 0.4424 | 0.887 | −20 / −60 |
| W212 | 0 | 4 | 0 | 0.0022 / 0.0027 | 0.031 | −38 / −78 |
| W432 | 0 | 25 | 54 | 0.0644 / 0.0922 | 0.234 | −28 / −68 |
| W652 | 3 | 53 | 295 | 0.4307 / 0.6395 | 1.261 | −19 / −59 |
| W872 | 4 | 152 | 1556 | 2.6941 / 3.8399 | 7.066 | −15 / −55 |
| W1092 | none | 1414 | 9917 | 38.2491 / 55.9200 | 98.032 | none |
| Type I six | 1 | 44 | 198 | 0.3327 / 0.4813 | 0.978 | −24 / −64 |

W1092: 219 conditioning rejections, 29 stagnations and 8 update caps
per process. At 256 bits the nearest passing lower rank margin exceeded
$3.84\times10^{-11}$ and the nearest rejecting upper margin was below
$-9.21\times10^{-12}$. No marginal comparison was bypassed. The branch
record has the full failure prefix and **no** W1092 box. The default test
checks the recorded evidence; only the extended test attempts the full
acceptance gate. The measured default test times do not establish suite
headroom at `-j8`.

Private trace mutations reversed one tangent interval (independent
Jacobian entry 0), changed the first ordinal (start ordinal order),
dropped the right polar correction from the singular radius (missing
frame correction), and recomputed margins at $2^{-33}$ (conditioning
floor). Checker input mutations substituted the other W212 difference-angle
branch (substituted branch identity), moved one replay outside the box
(common box membership), forced a zero inverse (contraction q at least
one), and changed one precision's disposition (256/512 mismatch). Each
failed at the indicated assertion, not by timeout.

All four ordinary builds passed at `-j4`. Non-regression CTest runs at
`-j2`, once each, on the same host and library versions as A (wall and
summed CPU seconds, peak child RSS in KiB):

- GCC Debug sanitizers, two types: 226/226 (928.91, 1862.30, 749156).
- Clang Release, two types: 226/226 (135.58, 275.75, 175768).
- GCC Debug sanitizers, four types: 304/304 (1954.48, 3913.88, 795524).
- GCC Release, four types: 304/304 (258.29, 521.93, 177484).

Stored isolators took 0.22 s in each run. The paired W220 replay took
0.18 s Debug and 0.09 s Release in MPFR-enabled builds. No regression
cases ran. These results do not override the failed extended gate.

### B0 review verification

Pi, GPT 6.3 astra. The four-build figures above precede the review fixes.
In a focused four-type GCC Release build with long tests enabled, same
host and back ends, `-j4` build and `-j2` tests, the four default gausslet
checks passed (0.97 s wall, 1.20 s CPU, peak child RSS 22464 KiB). Paired
W220 and W440 together took 0.24 s; W440 exercised three backtracks at
each precision. The single fresh `gausslet-discovery-long` run **failed**
only at the final W1092 gate (156.58 s wall, 156.53 s CPU, 22504 KiB;
268 MiB of traces). All nine paired prefixes and all eight pairs of
candidate vectors matched the stored evidence exactly. All eight original
boxes certified again at 512 bits and radius $2^{-40}$. W1092 repeated
219 condition, 29 stagnation and 8 cap rejections at each precision,
with 1414 updates and 9917 backtracks each. No new search was selected.

The trace audit checked every frame pair, including rank rejections. For
square frames, row and column Gram defects have the same Frobenius norm
by cyclicity of trace. The checker used row products on cleared dyadics
and tested the polar cost by squaring the equivalent inequality for a
cost below one. It also checked reconstruction against the full Jacobian
box, linear residuals and both error endpoints, nearest-even coordinates
and actual rounding distances for every trial, and iterate and trial
norms against their respective interval rows. This checks the arithmetic
on the reported systems; independent polynomial comparisons remain at
the first iterate and candidate stops, not every trial.

Scratch C++ mutants failed as follows:

- Omitting either polar calculation failed that frame's cost; dropping
  either addend from the radius failed `missing frame correction`.
  Zero reconstruction failed `reconstruction cost`.
- Zero linear residual or a corrupted step failed `linear residual`;
  zero step error, division by the largest singular interval or raising
  the lower endpoint to the upper failed `step error`.
- Full steps on backtracks or a one-place trial perturbation failed
  `scaled trial point`. Dropping rounding or the scaled error, scaling
  the error twice, zeroing the bound or raising its lower endpoint failed
  `update error`. Zeroing either norm failed the corresponding row check;
  changing the decrease factor failed `decrease factor`.
- Reversing the cosine tangent, loosening the floor, shifting the ordinal
  and adding a period to the equal-angle sum failed the independent
  Jacobian, floor, radical-inverse and unwrapped-start checks respectively.
  A binary32 trace sink was rejected at compile time.

Input mutations caught missing or misordered records, wrong dimensions,
reversed endpoints, unsorted singular values, a wrong trial index,
premature or repeated timing and a W440 stream without a backtrack.
Malformed and overprecision dyadics failed parsing. Substituting either
stored vector for the other failed the record checksum and, separately,
exact regeneration. Either fresh vector outside the pinned box failed
membership. A different in-box second vector passed the portable check.

### Scope (owner decision 2026-12-22)

The historical B0 block above is superseded. Require the eight certified
classes. `gausslet-v1-reproduction-long` must reproduce both ordered
prefixes at 256 and 512 bits for all nine fresh searches, recertify the
eight pinned boxes with both fresh candidates and reproduce precisely the
recorded W1092 exhaustion. Even a W1092 success fails pending review.
This is evidence of exhaustion, not absence. Extended W1092 promotion
remains unresolved and unregistered: require a reviewed successful paired
search and common certificate before promotion. A v2 search is a separate
later design item.

The [weekly/manual long job](../../.github/workflows/ci.yml) enables long
checks but not MPFR, which defaults off. It does **not** register this
[discovery test](../../CMakeLists.txt). Green results there do not cover
B0 replay or guarded B production.

### Discrete verification

**B — branch and discrete exactness.** For all eight certified systems compare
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

<a id="part-b-record"></a>
### Part B record

2026-12-22, AI assistance: Pi, GPT 6.3 astra. Scratch GCC Release,
four types, same host and libraries as A, two pinned cores, low priority,
one BLAS thread, `-j2`. The fresh v1 reproduction passed in 177.66 s wall
(188.51 wall, 180.55 CPU, peak child RSS 39000 KiB including configure
and incremental build). Both complete prefixes matched for every search;
the eight boxes recertified. W1092 again exhausted 256 starts with 1414
updates and 9917 backtracks per precision. No promotion.

The [B checker](../../tools/symbolic/refine_gausslet.py) and
[probe](../../modules/gausslet/tests/test_bank.cpp) passed `gausslet-bank-long`
(8.10 s wall, 8.14 CPU, peak child RSS 30032 KiB including CTest).
Independent polynomial iteration checked inclusion at 576 and 1152
fractional bits, intersected the resulting angle enclosures and used the
finer one for transposed ring analysis with each differentiated layer.
The checker audited the work inverse against reported interval Jacobians,
residual enclosures against polynomial analysis, every stored point against
the pinned lift, and the norm and denominator with exact fractions. All
actual updates were full steps. The first fixed six-iteration reference
pilot failed its precision test for W220 and W432; continuing by the
outward distance criterion within 32 iterations passed both.

Angle infinity bounds below are rounded up in radians. The 24- and
53-bit targets both stopped at the center, 113 took one update (all
three at 256 work bits). The 256-bit target used 512 work bits; its
update count is listed. Times include all targets and the independent
checker. Maxima in units of destination $u$ include guarded transfer,
columns, tangents, stride, moments and reconstruction, not native solves.

| Bank | 24 / 53 | 113 | 256 | Updates | Max / u | Wall / CPU (s) |
| --- | --- | --- | --- | --- | --- | --- |
| W220 | 3.63e−46 | 5.90e−77 | 1.87e−92 | 1 | 2.37 | 0.36 / 0.36 |
| W440 | 2.98e−41 | 1.60e−75 | 1.54e−152 | 2 | 2.78 | 0.62 / 0.63 |
| W660 | 6.12e−48 | 8.65e−73 | 1.86e−95 | 1 | 5.54 | 1.22 / 1.23 |
| W212 | 3.05e−35 | 4.62e−77 | 3.79e−104 | 1 | 2.47 | 0.35 / 0.36 |
| W432 | 5.06e−41 | 5.18e−75 | 4.37e−152 | 2 | 3.54 | 0.63 / 0.63 |
| W652 | 7.08e−38 | 1.31e−73 | 1.37e−149 | 2 | 4.47 | 1.29 / 1.30 |
| W872 | 1.34e−45 | 9.70e−73 | 7.42e−150 | 2 | 4.33 | 2.24 / 2.26 |
| Type I six | 7.68e−41 | 8.14e−74 | 7.66e−151 | 2 | 6.53 | 1.30 / 1.31 |

**Storage limit (clarified in implementation (G0 part B)).** A single
rounded unwrapped angle exceeded the $128u$ allocation in W660 and W652
at every precision (maxima 405.81 and 222.35 units, rounded up). The
[split lift](../design/gausslet.md#solver) passed without changing the
ceiling. Columns and tangents were rounded independently from work;
no resynthesis from rounded angles. Native W220 and W212 took respectively
1, 2, 3, 4 updates each at 24, 53, 113, 256 bits after the first-angle
displacement. W220 condition estimates went from about 4.15728 to
4.15732; W212 remained within 0.000001 of one. Including native checks,
maxima were below 5.49 and 4.47 units respectively. The checker tested
singular invariants, linear residuals and elementary values on the actual
arguments, not a general library accuracy assertion.

**Discrete outcomes.** All masses positive. Every required centered and
uncentered zero and each parity-forced centered zero passed. For all eight,
the first nonzero ordinary sum-detail order was the first even degree at
least $L$, the difference-detail order the first odd degree at least $L$.
Scaling orders 1 through $2L-1$ vanished and the resolved order $2L$
agreed with the signed squared-detail prediction. At Nyquist the first
nonzeros (scaling, sum, difference) were (0,1,0) for maximal, (2,1,0)
for mixed, (4,3,0) for type I six. The initial interval classification
alone did not resolve the type I six alternating difference orders 2 and
4. Both are forced zeros: the scaling and sum responses vanish to at least
third order at Nyquist, so by the energy identity in
[`TWV-EQ-105`](../derivations/gausslet/gausslet.md#twv-eq-105) the squared
difference magnitude is $3+O(z^6)$ at offset $z$. The centered alternating
difference is real even and nonzero at zero offset, so its second and
fourth coefficients vanish. Polynomial synthesis passed through $L-1$ at
both origins. Degree $L$ failed on every residue for maximal, on 1 and 2
for mixed and type I six. For the latter classes $L$ is odd: at residue
zero and origin zero opposite terms cancel by even scaling symmetry.
Changing the origin adds only reproduced lower powers by
[`TWV-EQ-004`](../formulation/gausslet/gausslet.md#twv-eq-004).

**Mutation evidence.** At the paired replay gate, changing the last
W1092 disposition in both prefixes failed `changed prefix`; changing the
W220 certificate radius failed `changed isolator`. Ten separate C++
mutation builds failed on W220 (28.70 s wall, 28.00 CPU for the mutation
run). Quartering steps, permitting update 33 and bypassing the box guard
failed `Halving schedule`, `Update cap` and `Outside pinned box` on the
bounded controller. Removing the contraction denominator failed
`fixed-point distance denominator`. Reversing the refined difference sign
failed `propagated preparation`. Omitting the forced constant difference
row failed `row inventory`; shifting the reconstruction residue failed
`monomial residue`; zeroing the first free sum row failed `centered row`
at degree two. Using degree three instead of two in the energy prediction
failed `squared leading details`. Moving the displacement to the second
angle failed `first-angle displacement`.

**Ordinary suites.** Same host and toolchains as A, two pinned cores,
`-j2`, one non-regression run per configuration. Build and test columns
are wall / summed CPU seconds; peak child RSS is for CTest. No timeouts.
The slowest default B test was 3.26 s; no `-j8` headroom claim.

| Configuration | Build | Passed | Tests | KiB |
| --- | --- | --- | --- | --- |
| GCC Debug sanitizers, two types | 28.07 / 32.80 | 229/229 | 1151.28 / 2247.59 | 749544 |
| Clang Release, two types | 21.15 / 19.28 | 229/229 | 164.51 / 313.84 | 175748 |
| GCC Debug sanitizers, four types | 44.30 / 63.55 | 307/307 | 2551.41 / 4697.53 | 792700 |
| GCC Release, four types | 25.44 / 30.74 | 307/307 | 280.56 / 546.28 | 177344 |

### Part B review verification

Pi, GPT 6.3 astra. The ordinary-suite figures above precede these fixes.
Scratch GCC Release, same four types, two pinned cores and one BLAS thread:
configure and focused build `-j4` took 34.29 s wall / 46.75 CPU. At `-j2`
the seven defaults passed (1.66 s wall / 3.00 CPU, peak child 25372 KiB)
and the affected `gausslet-bank-long` passed (10.64 s wall / 10.67 CPU,
30528 KiB including CTest). All eight banks passed the predicted zero
inclusions and resolved first Nyquist and polynomial failures. No unresolved
orders remained in the reported rows. No fresh long discovery run here.

The [independent Taylor bound](../design/gausslet.md#solver) passed with
each emitted inverse at all four targets. At target 24 it was approximately
$2.57244\times10^{-13}$ for W220 and $4.47769\times10^{-11}$ for W432.
A C++ mutant using only 1/1024 of the radius for the box evaluation
reported $q$ about $8.19867\times10^{-15}$ and $1.36773\times10^{-12}$,
respectively; both failed `full-box contraction`. W212 alone did not
reject that mutant: its $q$ still covered the independent bound
(about $6.79428\times10^{-15}$ versus $6.61745\times10^{-24}$ at 24).
This tests the contraction claim, not equality of interval extensions.

On W220, rebuilt mutants omitting either polar cost or either correction
from the combined radius failed the corresponding polar or frame check.
Zero reconstruction, zero linear intervals and zero step error failed
`reconstruction cost`, `linear residual` and `step error` against independent
point systems. Returning unit residuals or zero radii failed `returned
residual enclosure`. Removing the distance denominator and quartering
steps failed the denominator and schedule checks. W440 replay mutants
omitting rounding or scaled step error failed `update error`; full steps
on backtracks failed `scaled trial point`. Checker input mutations caught
an understated inclusion margin, reordered solve or returned spectra,
shifted column or tangent origins, perturbed type I six alternating
orders 2 and 4, each missing first Nyquist failure, a broken odd-degree
residue-zero identity and an unresolved degree-$L$ failure on residue 1.

<a id="part-c-record"></a>
### Part C record

2026-12-22 and 2026-12-23, AI assistance: implementation and fixes Pi,
Claude Opus 5.6; review judgement Pi, GPT 6.3 astra. Scratch GCC 15.2.0
Release, four types, same host and libraries as A, two pinned cores at low
priority under heavy outside load, one BLAS thread. The probe
([source](../../modules/gausslet/tests/test_line.cpp)) runs one fresh
process per preparation attempt, fine table and consumption. The
[checker](../../tools/symbolic/orthogonalize_gausslet.py) uses integers with
tracked error units, the standard library and `mpmath` elementary functions.

*Final run.* One build ran all twelve `long` groups once: 12 of 12 passed,
9118 CPU s, 2:51:44 wall at `-j2`, peak RSS 267284 KiB, slowest group
2692 s wall. The longest single row (W660, width $5/4$, target 256), with
both guard runs, took 274 CPU s. After that run only a comment in
`cascade.hpp` and one line break in the checker changed, and later the
contract fixtures described under the mutation evidence were added; the
production code and the row checks are those of the run.
The matrix is sixteen lines (eight classes, five mixed or repeated
sequences, three at order 18), widths $3/4,1,5/4$ and targets 24, 53, 113
and 256: 192 native rows, each once. Orders are twice the smallest low count
unless stated. All 192 preparations met every budget. Of the native rows
183 passed and nine were refused, exactly the set fixed in the
[error model](#gram-error-model) before the run. All 48 preparations at
target 256 also passed the 256-bit goal at 512 and at 1024 bits. Of the
preparations 103 needed no retry, 64 one and 25 two.

*Earlier runs, superseded.* The first implementation used the chain rule
for the whole row, refused 22 native rows and compared a refusal only with
its own terms, so it could not notice a new one. Its groups had also run on
three states of the code. Review rejected that evidence. The fine table,
running bounds, localized transfer and literal outcomes replace it.

*Manual evidence only.* The weekly and manual CI configuration with long
tests has no MPFR, so it does not run this matrix.

**Cost pilot.** Predictions used the outward strip envelope of
[`GLT-EQ-102`](../derivations/gausslet/gausslet.md#glt-eq-102) before any
production run. Recomputed first omitted indices at order 18 agree with
the planning radii 1620, 2990 and 4820. The largest predicted case was
radius 8192 with 32768 samples and 1024 work bits (order 18, two
three-stage sequences, width 5/4, target 256), inside every cap. No
measured radius exceeded its prediction, no case reached a cap, and none
used the last allowed doubling. Measured CPU includes heavy outside load. In an
earlier build with the same arithmetic the largest preparation (three
stages, order 18, width 5/4, target 256) peaked at 15976 KiB, against
26.2 MiB predicted for its larger radius.

Predicted / measured at target 256; operations in millions, all attempts
included in the measured counts.

| Line, order, width | Radius | Work bits | Cosines | Products | CPU s |
| --- | --- | --- | --- | --- | --- |
| W212, 2, 3/4 | 512 / 512 | 512 / 512 | 0.5 / 0.7 | 0.5 / 0.5 | 0.3 / 0.5 |
| W212, 2, 1 | 1024 / 1024 | 512 / 512 | 2.1 / 2.8 | 2.1 / 1.7 | 1.0 / 1.2 |
| W212, 2, 5/4 | 2048 / 2048 | 512 / 512 | 8.4 / 11.2 | 8.4 / 6.4 | 3.4 / 3.4 |
| W872, 14, 3/4 | 1024 / 1024 | 1024 / 1024 | 2.1 / 2.8 | 2.1 / 1.8 | 1.5 / 3.5 |
| W872, 14, 1 | 2048 / 2048 | 1024 / 1024 | 8.4 / 11.2 | 8.4 / 6.7 | 5.2 / 8.8 |
| W872, 14, 5/4 | 4096 / 4096 | 1024 / 1024 | 33.6 / 44.8 | 33.6 / 25.0 | 18.7 / 30.3 |
| W872, 18, 3/4 | 2048 / 1024 | 1024 / 1024 | 8.4 / 2.8 | 8.4 / 1.8 | 5.2 / 3.4 |
| W872, 18, 1 | 4096 / 2048 | 1024 / 1024 | 33.6 / 11.2 | 33.6 / 6.7 | 18.7 / 8.0 |
| W872, 18, 5/4 | 4096 / 4096 | 1024 / 1024 | 33.6 / 44.8 | 33.6 / 25.0 | 18.7 / 27.5 |
| W872 → W652 → W432, 18, 3/4 | 2048 / 2048 | 1024 / 1024 | 8.4 / 11.2 | 8.4 / 6.7 | 5.2 / 9.7 |
| W872 → W652 → W432, 18, 1 | 4096 / 4096 | 1024 / 1024 | 33.6 / 44.8 | 33.6 / 25.0 | 18.7 / 27.3 |
| W872 → W652 → W432, 18, 5/4 | 8192 / 4096 | 1024 / 1024 | 134.0 / 44.8 | 134.0 / 25.4 | 71.0 / 23.8 |
| W432 → W652 → W872, 18, 3/4 | 2048 / 2048 | 1024 / 1024 | 8.4 / 11.2 | 8.4 / 6.7 | 5.2 / 12.1 |
| W432 → W652 → W872, 18, 1 | 4096 / 4096 | 1024 / 1024 | 33.6 / 44.8 | 33.6 / 25.0 | 18.7 / 26.4 |
| W432 → W652 → W872, 18, 5/4 | 8192 / 4096 | 1024 / 1024 | 134.0 / 44.8 | 134.0 / 25.4 | 71.0 / 25.4 |

**Widths and targets.** Root radius / final radius, samples and work bits
at target 256. The last column is the certified unweighted one-norm error
of the delivered line, largest over the widths. Every root, mask and
convolution share met its budget; the largest used fraction was 0.196.

| Line, order | $3/4$ | $1$ | $5/4$ | Largest bound |
| --- | --- | --- | --- | --- |
| W432 → W432, 6 | 1024 / 1064; 4096; 512 | 1024 / 1064; 4096; 512 | 2048 / 2088; 8192; 512 | $1.1\times10^{-109}$ |
| W220, 4 | 512 / 516; 2048; 512 | 1024 / 1028; 4096; 512 | 2048 / 2052; 8192; 512 | $2.8\times10^{-99}$ |
| W440, 8 | 1024 / 1034; 4096; 512 | 2048 / 2058; 8192; 512 | 2048 / 2058; 8192; 512 | $5.0\times10^{-139}$ |
| W432 → W652, 6 | 1024 / 1082; 4096; 512 | 1024 / 1082; 4096; 512 | 2048 / 2106; 8192; 512 | $1.2\times10^{-109}$ |
| W652 → W432, 6 | 1024 / 1070; 4096; 512 | 1024 / 1070; 4096; 512 | 2048 / 2094; 8192; 512 | $1.2\times10^{-109}$ |
| W660, 12 | 1024 / 1040; 4096; 1024 | 2048 / 2064; 8192; 1024 | 4096 / 4112; 16384; 1024 | $5.4\times10^{-198}$ |
| W872 → W652 → W432, 6 | 1024 / 1184; 4096; 512 | 2048 / 2208; 8192; 512 | 2048 / 2208; 8192; 512 | $3.1\times10^{-138}$ |
| W212, 2 | 512 / 516; 2048; 512 | 1024 / 1028; 4096; 512 | 2048 / 2052; 8192; 512 | $2.7\times10^{-99}$ |
| W432 → W652 → W872, 6 | 1024 / 1280; 4096; 512 | 2048 / 2304; 8192; 512 | 2048 / 2304; 8192; 512 | $3.1\times10^{-138}$ |
| W432, 6 | 1024 / 1034; 4096; 512 | 1024 / 1034; 4096; 512 | 2048 / 2058; 8192; 512 | $4.8\times10^{-110}$ |
| W652, 10 | 1024 / 1040; 4096; 512 | 2048 / 2064; 8192; 512 | 2048 / 2064; 8192; 1024 | $5.0\times10^{-139}$ |
| W872, 18 | 1024 / 1046; 4096; 1024 | 2048 / 2070; 8192; 1024 | 4096 / 4118; 16384; 1024 | $3.7\times10^{-198}$ |
| W872 → W652 → W432, 18 | 2048 / 2208; 8192; 1024 | 4096 / 4256; 16384; 1024 | 4096 / 4256; 16384; 1024 | $1.1\times10^{-280}$ |
| W872, 14 | 1024 / 1046; 4096; 1024 | 2048 / 2070; 8192; 1024 | 4096 / 4118; 16384; 1024 | $3.7\times10^{-198}$ |
| W432 → W652 → W872, 18 | 2048 / 2304; 8192; 1024 | 4096 / 4352; 16384; 1024 | 4096 / 4352; 16384; 1024 | $1.1\times10^{-280}$ |
| TypeI6, 6 | 1024 / 1040; 4096; 512 | 1024 / 1040; 4096; 512 | 2048 / 2064; 8192; 512 | $7.9\times10^{-110}$ |

**Destination limits.** The certified Gram row bound has a ceiling $C/2$.
Fractions below are of that ceiling at the native target: absolute row
defect of the computed row / certified total bound. The checker sums both
signs of the lag from the emitted dyadics. R marks a row that production
refused with `Gram budget`; it was evaluated again with a wide budget only
to measure it. Rows not listed stay below 0.05.

| Line, width, order | 24 | 53 | 113 | 256 |
| --- | --- | --- | --- | --- |
| W660, 1, 12 | 0.0131 / 0.396 | 0.00107 / 0.0249 | 0.00123 / 0.0275 | 0.00137 / 0.0296 |
| TypeI6, 5/4, 6 | 0.133 / 1.6 R | 0.00606 / 0.101 | 0.00333 / 0.108 | 0.00628 / 0.115 |
| W220, 5/4, 4 | 0.607 / 7.74 R | 0.0362 / 0.479 | 0.0118 / 0.505 | 0.0199 / 0.561 |
| W440, 5/4, 8 | 1.06 / 8.42 R | 0.0021 / 0.519 | 0.0132 / 0.547 | 0.00693 / 0.608 |
| W660, 5/4, 12 | 7.71 / 97.2 R | 0.404 / 5.96 R | 0.0414 / 6.26 R | 0.178 / 6.99 R |
| W872, 5/4, 14 | 0.22 / 5.07 R | 0.0104 / 0.314 | 0.00694 / 0.332 | 0.0191 / 0.365 |
| W872, 5/4, 18 | 0.22 / 5.07 R | 0.0104 / 0.314 | 0.00695 / 0.332 | 0.0191 / 0.365 |

All refusals are at width $5/4$. Their parts, and three defects of the same
stored taps: with exact overlaps (independent autocorrelation), with the
rounded overlaps in exact arithmetic, and as computed.

| Line, order, target | Arithmetic | Omitted | Transfer | Exact $S$ | Rounded $S$ | Computed |
| --- | --- | --- | --- | --- | --- | --- |
| TypeI6, 6, 24 | 1.6 | $3.5\times10^{-9}$ | 0.00306 | 0.000812 | 0.0947 | 0.133 |
| W220, 4, 24 | 7.74 | $1.8\times10^{-8}$ | 0.00766 | 0.00267 | 0.74 | 0.607 |
| W440, 8, 24 | 8.41 | $1.9\times10^{-8}$ | 0.00987 | 0.00222 | 0.804 | 1.06 |
| W660, 12, 24 | 97.2 | $2.3\times10^{-7}$ | 0.0394 | 0.0105 | 9.36 | 7.71 |
| W660, 12, 53 | 5.96 | $7.6\times10^{-18}$ | 0.00279 | 0.000758 | 0.316 | 0.404 |
| W660, 12, 113 | 6.26 | $2.6\times10^{-37}$ | 0.00232 | 0.00102 | 0.15 | 0.0414 |
| W660, 12, 256 | 6.98 | $3.3\times10^{-83}$ | 0.0016 | 0.000542 | 0.0445 | 0.178 |
| W872, 14, 24 | 5.06 | $1.2\times10^{-8}$ | 0.00698 | 0.00258 | 0.315 | 0.22 |
| W872, 18, 24 | 5.06 | $1.2\times10^{-8}$ | 0.00698 | 0.00258 | 0.315 | 0.22 |

A refusal means that the bound exceeds the ceiling, not that the error
does. The computed defect itself exceeds it only for W440 and W660 at 24
bits; elsewhere the bound is conservative. The stored taps alone are far
below the ceiling in every refused row, so the limit belongs to rounding
the overlaps and to the two cancelling products in the native type.
This does not show that native evaluation is impossible by another method.
The arithmetic term dominates each limit. It scales with the squared
amplitude one-norm (219.6 for W872 at width $5/4$). No line of two or three
stages was refused. At the fixed 256-bit goal the largest bound was
$8.5\times10^{-27}$ of the ceiling.

**Independent checks per line.**

- Root taps and flattened amplitudes against integer transforms on a period
  whose alias is bounded by the strip envelope, for every weight up to the
  order; the same reference at twice the bits stayed inside its tracked
  errors. Largest actual error over certified bound: 0.353 for root
  taps and 0.127 for final amplitudes.
- The weighted residual was evaluated again from the delivered taps. W212
  taps 0, 1, half radius and endpoint agreed with quadrature of
  [`GLT-EQ-002`](../formulation/gausslet/gausslet.md#glt-eq-002) split at
  cosine zeros (targets 53 and 113; defaults use taps 0 and 1).
- Function samples by stage at child sites against the flattened
  amplitudes, with a reversed-order control for mixed sequences.
- Every retained lag of the finite Gram row against zero-padded
  autocorrelation, plus a stage-by-stage overlap recursion without
  flattening; both omitted tails were summed. Quadrature of lags 0, 1, 2
  and the last retained one ran at targets 24, 53 and 113 (default: 53).
  It did **not** run at 256 or for the three lines at order 18; those rows
  rest on the two sequence methods.
- Every transferred scalar equals one ties-to-even rounding of the exact
  dyadic. Every fine table is checked against deeper Gaussians: count,
  enclosures, each rounding and radius, and both tails, refused rows too.
- Lower floors for every charge: root, each mask and each convolution with
  dilated weights and later factors, omitted overlaps and the whole
  transfer term with both lag signs. Exact replay of both rounded trees
  and brackets of all radii run on small raw rows.
- The native outcome must equal the literal set in both directions, and
  each group asserts its own inventory, so a missing or repeated row fails.
- Central eigensolves of sizes 17, 33 and 65 converged toward the line
  taps (cross-check only).

**What is independent.** The checker shares no code with production, but it
does share code with the B0 and B verifiers: the pinned isolators and their
reader, $\pi$ and trigonometric integers, bank reference and pullback, and
dyadic conversion. An error in those would not be seen here. Branch centers
are pinned inputs, not found again. Operation counts, work bits and retry
reasons are reported by production and are not verified, except that each
line must meet its budgets at the reported work bits.

**Defects found and fixed.** In the first implementation: the positivity
check charged one unit per tap instead of the pairwise depth plus the line
error and refused W660 at width $5/4$, target 24; the certificate read past
the candidate at small radii; transfer of the least MPFR normal number did
not end. In the review: the refusal evidence above, unprotected charges for
masks, convolutions, certificate rounding, Gram mass and overlap radii, and
a budget that could double unnoticed. In the fix run, the checker's upper
limit of the preparation bound lacked destination underflow, found in a
trial before the final run. The first start of the default tests failed
because CMake had chosen a Python without `mpmath`; the scratch build was
configured again with another interpreter. The underflow allowance is two
least normal numbers; no ceiling, share or expected outcome was changed after
a result.

**Mutation evidence.** On the final code four unmodified controls passed and
37 rebuilt C++ mutants failed by a named assertion. Where a new floor failed
first, the intended older witness also failed with that floor disabled.

| Mutant | Failed check |
| --- | --- |
| Sampled ring inverse accepted as the line inverse | `independent tap tail, inverse root` |
| Aliased lags left out of the residual | refusal of a 64-site ring candidate |
| Autocorrelation cut at the tap radius | `residual of a ring candidate` |
| Omitted Gram terms uncharged | `certificate Gram cost`; `residual of a ring candidate` |
| Weight $|n|$ for $1+|n|$ | `weighted tap norm` |
| Stages reversed; mask one site off; small interior sums zeroed | `independent tap tail, cascade` |
| Bank rounded to binary64 and promoted | `mask input`; `independent tap tail, cascade` |
| Identity for the fine Gram sequence | `fixed pairwise trees`; `raw squared norm` |
| Cross term dropped; one leg dropped | `transfer floor`; `overlap error legs and product` |
| Residual norm of one accepted | refusal of the bare delta or ring candidate |
| Ties away from even; stored difference zero | `transfer rounding`; `transfer error` |
| Gram legs missing from the shares | `observable scale` |
| Mask error, or its dilated radius norm, uncharged; later factors dropped | `mask share floor` |
| Convolution rounding uncharged; mask norm not dilated | `convolution share floor` |
| Certificate rounding uncharged; its Gram radii uncharged | `certificate Gram cost` |
| Gram mass or localized part missing from the transfer; one lag sign only | `transfer floor` |
| Fine radii, smoothing radii, additions or products uncharged | `running radius floor` |
| Omitted overlaps uncharged | `omitted floor` |
| Fine radius zero; tail halved; early cutoff; endpoints not compared | fine table checks |
| Budget doubled | refusal just below a row's own total |
| Radii 65536 times too large, W212, width 1, 24 bits, `long` mode | `unexpected native refusal` |

The reverse error, an expected refusal that succeeds, is checked on the
outcome gate itself.

*Single terms.* A second review found six terms of the row bound that could
be left out while the contracts passed. Small raw rows with declared
overlaps and tail bounds now make each visible. The production code is
unchanged and passed at all four targets. Each mutant was rebuilt and run
at one target at a time; it failed by the named assertion at 24, 53, 113 and
256 bits, except as noted.

| Mutant | Failed check |
| --- | --- |
| Counted underflow allowance zero (24, 53 and 113 bits only) | `underflow allowance` |
| Budget comparison without its inflation | `accepted budget below the exact sum of bounds` |
| Stored error times omitted tail dropped | `stored error times omitted tail floor` |
| Smoothing radius left out where the smoothed value is positive; negative | `smoothing radius at a positive value floor`; `... negative value floor` |
| Omitted tail missing from the Gram mass | `omitted tail in the Gram mass floor` |
| Received tail without rounding error and inflation; without inflation only | `received tail floor` |

The underflow reference is the counted allowance of item 2 of the error
model, not an observed error: with gradual underflow the actual loss is far
smaller. At 256 bits that mutant passes, since the least normal MPFR number
is outside the exchanged range; there the allowance is verified by
derivation only. The other references are exact fractions of the declared
inputs and of the replayed trees. In the budget case the budget equals the
row's omitted bound, and an independent positive floor of the arithmetic
error proves that the sum exceeds it.

**Refusals.** Exact kinds were checked for radius and sample caps, retry
exhaustion, negative order, W1092, an insufficient destination budget, an
overlong halo, a vacuous budget, an asymmetric or invalid line and
transfer range. Two fresh processes returned identical dyadics.

A build without MPFR passed the 24- and 53-bit contracts with a table made
by the checker from exact exponential series.

**Default tests.** 13 of 13 passed on the final build: 138.8 CPU s,
165.5 s wall at `-j2`, peak 72304 KiB. W872 → W652 → W432 took 25.6 CPU s
(44.2 s wall) at 53 bits and 18.4 (30.6) at 256. No test used 30 CPU
seconds, but under this load six exceeded 30 s wall (largest 56.9 s,
W432 → W432 at 53 bits). A quiet host and sanitizers remain to be measured.
With the single-term fixtures 13 of 13 passed again (133.6 CPU s, 72588 KiB);
the contracts at all four targets took 4.8 CPU s.

**Ordinary suites.** Same toolchains as B, three pinned cores, `-j3`, one
non-regression run per configuration on the production code of the final run,
before the single-term contract fixtures were added. No failure or timeout.

| Configuration | Passed | Wall s | Slowest gausslet test, wall s |
| --- | --- | --- | --- |
| GCC Debug, sanitizers | 230/230 | 2124 | 11.1 (gausslet-line-contracts) |
| Clang Release | 230/230 | 354 | 5.4 (gausslet-line-contracts) |
| GCC Debug, sanitizers, all types | 320/320 | 3607 | 75.4 (gausslet-line-W872-W652-W432-256) |
| GCC Release, all types | 320/320 | 621 | 26.8 (gausslet-line-W872-W652-W432-53) |

The host carried heavy outside load, so these wall times are upper values;
six line tests exceed the 30 s target in the all-types sanitizer build. Timing
on a quiet host, and a split that keeps the coverage if it is still needed, remain
open before milestone closure.

### Remaining verification plan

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
  passes. Check taps 0, 1, half radius (floor) and endpoint (by default taps 0
  and 1, clarified in implementation (G0 part C)) by adaptive quadrature of [`GLT-EQ-002`](../formulation/gausslet/gausslet.md#glt-eq-002),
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

<a id="gram-error-model"></a>
**Destination Gram row (clarified in implementation (G0 part C)).** This is
the numerical bound of the finite row for
[`GLT-EQ-001`](../formulation/gausslet/gausslet.md#glt-eq-001),
[`GLT-EQ-002`](../formulation/gausslet/gausslet.md#glt-eq-002) and
[`GLT-EQ-003`](../formulation/gausslet/gausslet.md#glt-eq-003), with the fine
overlaps of [`GLT-EQ-101`](../derivations/gausslet/gausslet.md#glt-eq-101) and
the stride of [`GLT-EQ-103`](../derivations/gausslet/gausslet.md#glt-eq-103).
It adds no equation. The chain rule above stays in force elsewhere,
including preparation. A small measured error is never used as a bound.

Notation: $u=2^{-p}$, $\alpha=u/(1-u)$; $d_i$ are the stored taps, taken as
exact; $D=\sum_i|d_i|$; $L=3^R$; $\omega$ is the least normal number.

1. *Fine table.* For the exact width ratio and the actual destination
   precision a guarded MPFR process encloses each $S_n$ by directed
   operations on exact integers. The cutoff is the first $h>0$ with upper
   $S_h<4^{1-p}$ and upper ratio $r_h=e^{-(2h+1)/(4\rho^2)}<1/2$. Ratios
   fall with $n$, so both omitted sides together are at most
   $T\ge2S_h/(1-r_h)$. Both endpoints must round to the same nearest-even
   number $s_n$; rounding is monotone, so this is the rounded exact value.
   The radius $b_n$ is the larger endpoint distance and thus includes the
   interval width. $S_0=1$ is exact.
2. *One rounded operation.* If $z$ is the rounded value of $t$, then
   $|z-t|\le u|t|+\omega$, hence $|z-t|\le\alpha|z|+2\omega$ for $u\le1/2$. The cost
   uses the **computed** node, not its operands.
3. *Fixed trees.* Local addition errors telescope: the error of a pairwise
   sum of rounded products is at most the propagated input radii plus
   $\alpha$ times the sum of $|z|$ over all product and addition nodes, plus
   underflow. For the first product $v_k$ of $d$ with the retained $s_n$
   this gives $B_k\ge\sum_i|d_i|b_{|k-i|}+\alpha\sum|z|+$ underflow. For
   lag $j$ of the second, $A_j\ge\sum_i|d_i|B_{i-Lj}+\alpha\sum|z|+$
   underflow: the error of $v$ is multiplied by the exact $d_i$, not by the
   cancelled result. Outside the retained convolution $v$ is exactly zero.
   The row arithmetic is at least $A_0+2\sum_{j>0}A_j$.
4. *Omitted overlaps.* Shifted lags sample a subset of the positive series,
   so the whole row loses at most $D^2T$.
5. *Transfer.* The exact line is $d$ minus a stored part with known
   $e_i$ (tails rounded to zero included) minus a preparation part known
   only by its one-norm $P$, possibly off the support. Expand the row about
   $d$. Reversing the lag maps one linear term to the other. With
   $E\ge P+\sum_ie_i$ and $M\ge T+\sum_{|n|<h}(s_{|n|}+b_{|n|})$,
   the defect of the row is at most the sum of
   $2\sum_ie_i\sum_{j\in\mathbb Z}(|v_{i-Lj}|+B_{i-Lj})$,
   $2DT\sum_ie_i$, $2PDM$ and $E^2M$.
   The first two cover stored errors with retained and missing overlaps, the
   third all preparation errors, the last both products. Absolute values
   are taken after smoothing, on both signs of the lag; no symmetry of $e$
   is assumed. A line that knows only a norm bound charges all of it as $P$.
6. *Bounds of bounds.* Every bound is formed from nonnegative numbers. If
   at most $k$ roundings lie on any path, the exact value is at most the
   computed one over $(1-u)^k\ge1-ku$. For $4(k+3)u\le1$ that factor is at
   most $1+2ku$, and the rounded evaluation of
   $x+(2(k+3)u\,x+\omega)$ stays above $(1+2ku)x$. The factor
   $1/(1-u)$ in $\alpha$ counts as one more rounding. Lost underflow is added
   as counted multiples of $\omega$ before the inflation. The last
   comparison with the budget is inflated in the same way. A larger count
   is refused.

The tests are fixed before the implementation. *Table:* cutoff, every
rounding and radius, and both tails against deeper Gaussians for each
consumed table, refused rows included; malformed, truncated, mismatched and
unresolved tables are refused. *Trees:* exact replay of both rounded trees
for small positive taps, with every radius bracketed by the formulas above.
*Transfer:* bracketed for a pure norm bound at width $5/4$, and for
inexact stored taps with both lag signs; its floor is also checked for every
line. *Budget:* refusal just below and success just above a row's own total.
*Single terms (added after review):* one raw row for each charge that is
negligible in genuine rows, with declared overlaps and tail bounds.
*Outcome:* the native refusals are a literal set of nine keys, checked in
both directions, all at width $5/4$ with one stage: TypeI6 (order 6), W220
(4), W440 (8) and W872 (14 and 18) at 24 bits, and W660 (12) at 24, 53, 113
and 256 bits. A refused row is replayed with a wide budget for evidence
only. *Preparation:* the certificate cost, each mask charge and each
convolution charge have independent floors with dilated weights and later
factors. Every changed charge needs a rebuilt mutant that fails, except the
counted underflow allowance at MPFR targets, which is verified by derivation
only.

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
  one depth-two start, exercise W440 backtracking and verify stored isolators;
  extended fresh v1 dual
  searches for all nine including depth ten. Record every start disposition,
  accepted steps, backtracks, rank margins, comparisons, enclosures and
  time by class. At most 256 starts × 64 updates × 17 trials per class per
  precision. Any departure from the reviewed v1 record blocks acceptance.
- **B:** default both depth-two and mixed four, extended all eight. Require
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
not a timeout. Boundary and conjugation witnesses (clarified in implementation (G0 part A)):
keep the separate complex adjoint check. With
real taps the bilinear identity also holds, so that check alone cannot
detect a missing conjugation.

| Mutation | Required failing check |
| --- | --- |
| Reverse layers, omit swap, wrong edge phase, sign or reflection | A ordered signed impulse columns, edge parity and translated endpoints |
| Crop or wrap | A halo endpoints, padded values or halo impulse projection |
| Omit bra conjugation | A known Hermitian squared norm |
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
