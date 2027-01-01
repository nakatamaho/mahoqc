# Gausslet line: working notes

Non-normative, 2026-12-21. Written before the implementation. See the [derivation](../../derivations/gausslet/gausslet.md),
[specification](../../formulation/gausslet/gausslet.md), [design](../../design/gausslet.md)
and [verification](../../verification/gausslet.md).

<a id="scope"></a>
## Scope

The owner started `gausslet` at `6daab4a` (M7 part B), separately from the
M milestones. The main line has priority on the shared host. G0 changes
none of `core`, `linalg`, `io`, `system` or `scf`. The owner requires RHF
only at first, and H, He, H2, LiH and Be as test systems. Preserve real
orthonormal sites and the two-index representation across binary32,
binary64, binary128 and MPFR: the later Gausslet coupled-cluster project,
after M9, should not have to reconstruct four-index integrals from G4.

## Gausslet line

The [roadmap](../../../ROADMAP.md#gausslet-line) controls status. Only G0
has a mathematical specification here.

| ID | Intended result |
| --- | --- |
| G0 | Regenerate a one-dimensional gausslet from filter conditions and a uniform Gaussian grid; establish what it reproduces. |
| G1 | A one-dimensional coordinate map for nuclear resolution; identity overlap, kinetic, position and Gaussian-factor integrals; control the Gaussian sum for $1/r$ at each precision. |
| G2 | Three-dimensional products for one then several centers, full $h=T+V_{\mathrm{nuc}}$, two-index interaction with measured error, nuclear repulsion from `system`, export of both matrices. |
| G3 | RHF with identity metric and Coulomb and exchange from the two-index interaction. Compare the five systems with Gaussian-basis MahoQC and published HF limits, subject to the H question below. |
| G4 | Executable, manual, export of $h$, two-index interaction, $E_{\mathrm{nuc}}$ and orbitals. |
| G5 | Optional hybrid Gaussian augmentation or nested gausslets. |

## Why use these sites?

A gausslet combines equal-width Gaussian translates with a filter that
retains smooth variation while discarding two detail channels. The result
is smooth, localized and sign-changing. Orthogonal translates make the
integral against a basis function an expansion coefficient. Cancellation
of its centered moments makes that coefficient close to a weighted sample
on smooth inputs. Neither fact means that the basis is cardinal or that
neighboring products are pointwise small.

For a smooth orbital and multiplier, compare the projected product with
the product of their separate weighted samples, dividing once by the
weight. Applying that idea at both coordinates motivates, in
[chemist's order](../../formulation/notation.md#not-eq-007),
$(\mu\nu|\lambda\kappa)\approx\delta_{\mu\nu}\delta_{\lambda\kappa}\mathcal V_{\mu\lambda}$.
For real three-dimensional sites $\phi_\mu$ with nonzero signed integrals
$w_\mu$, the intended integral average is

$$
\mathcal V_{\mu\lambda}\approx
\frac{1}{w_\mu w_\lambda}\iint
\frac{\phi_\mu(\mathbf r_1)\phi_\lambda(\mathbf r_2)}{r_{12}}
\,\mathrm{d}\mathbf r_1\,\mathrm{d}\mathbf r_2 .
$$

This uses **one** site at each coordinate. It neither
samples a singular self-interaction nor uses the two squared sites of a
retained diagonal ERI. This reduces storage to quadratic, not the error
to zero. The smooth argument does not cover the Coulomb singularity or a
nuclear cusp. G2 must compare actions on resolved states and energies
against full small-grid integrals at fixed basis and kernel accuracy,
then vary resolution, box and kernel separately. Keep the one-body matrix
full. No diagonal approximation is made in G0.

## Sources consulted and family identification

- [Evenbly and White (2018)](../../references/bibliography.md#evenbly-white-2018),
  Eq. (1), pp. 052314-7–10, Fig. 5, Eqs. (38)–(48): number cells
  (1,2,3), (4,5,6) from left to right and subtract two from site labels.
  On the shared pair the columns of the $\pi/4$ gate send input 3 to
  the left-positive difference and 4 to the sum. Follow Fig. 5 and that
  gate, not the opposite literal residue assignment of Eq. (45). Table IV concerns maximal ordinary moments. The type I example
  of Tables V–VI imposes **three** low orders on both details and **three**
  alternating orders on the scaling and middle channels at depth six.
  It is not White's W652. Types II and III change the scaling channel.
- [White (2017)](../../references/bibliography.md#white-2017), pp. 244102-4–6,
  Eqs. (6)–(14), Secs. III–V, and p. 244102-8, Eqs. (15)–(25).
  Read the label as depth, number of low orders, number of alternating
  **scaling** orders. Use degrees starting at zero and strictly below the
  count, consistent with Eq. (12) and Fig. 4, not the ambiguous degree
  wording on p. 244102-5. The last two digits give the counts even when
  depth has two digits.
- [White and Stoudenmire (2019)](../../references/bibliography.md#white-stoudenmire-2019),
  p. 081110-1(R), motivation for mapped products, not a choice of map.
  [Beylkin and Monzón (2010)](../../references/bibliography.md#beylkin-monzon-2010),
  Sec. 4, pp. 140–141, Eq. (48) and Theorem 12: distinguish control on a
  radial interval from integrated error inside its inner radius. Later
  source review must address noncompact basis tails too.

W220 is depth two with two ordinary orders and no alternating constraint.
W212 instead trades the linear detail condition for a scaling zero at the
Nyquist frequency. W432, W652, W872 and W1092 make the same trade at
respectively four, six, eight and ten layers: three, five, seven and nine
ordinary orders, respectively, and two alternating orders each. Only the
last four underlie White's basic gausslets of orders 4, 6, 8 and 10. The
second alternating order costs nothing by symmetry. These are constraint
classes, not unique roots. The papers do not specify a reproducible global
root selection, or enough of the compact partial orthogonalizer search to
define a unique result. No printed parameters are inputs, seeds or fixtures.

White (p. 244102-5) reports different point orders at identical labels.
We do not infer the reason. Distinguish minimum counts from the actual
first failed detail order in the [flatness argument](../../derivations/gausslet/gausslet.md#twv-eq-105).
White (p. 244102-6) optimizes a partial fine correction for a specific
transform with restarts, then corrects the remaining coarse overlap by an
inverse square root. Full fine orthogonalization before discarding details
can select a different coarse space, with longer tails. The text below his
Eq. (14) names the overlap of the transformed functions for the full vector,
but states that the fine functions become orthonormal. We take the inverse
root of the fine overlap, as in Eq. (8). At fixed width
ratio even uniform rescaling leaves the relative comb ripple unchanged.
Reassess extent, derivative cost, resolution and the map Jacobian in G1;
carry actual signed weights, not a rule for mapped weights.

## Checks made while drafting

- Counted nonautomatic rows with the edge origin halfway between sites;
  translating the origin mixes lower orders but not their common zeros.
  Derived the depth-two branches independently, checked their angle sums
  and evaluated their closed forms at 45 decimal digits. No higher-depth
  solve or scientific test run is claimed.
- Checked the dilation by changing variables in the squared norm: a unit
  discrete column alone loses a factor of three in the norm squared on
  rescaling. Keeping physical fine-grid normalization avoids that loss.
- For width equal to spacing the first pair of reciprocal images of a
  normalized Gaussian comb contributes $2\exp(-2\pi^2)$, about $5.35\times10^{-9}$
  in relative amplitude. More arithmetic bits cannot remove this ripple.
  This is a comb estimate, not a measured final gausslet error.

## Decisions and open questions

- (adopted in G0) Use the full symmetric fine-grid inverse square root before
  any transform. Accept longer tails for a unique reference; name it by
  construction, not as a reproduction of White's compact coefficients.
- (adopted in G0) Start with width/spacing one; vary width and cascade length
  independently. **Scope (owner decision 2026-12-22):** require the eight
  certified systems (maximal two, four and six, mixed two through eight
  at even depths, and type I six). W1092 is extended and unresolved;
  retain v1 exhaustion as evidence, not impossibility. A v2 search is a
  separate later design item. The
  independent image-strip tail cost was checked before accepting cascades, see
  the [cost pilot](../../verification/gausslet.md#part-c-record). Only
  below the minimum low count can we transfer the fine comb guarantee.
  Open: review root and localization evidence before selecting any G1 default.
- (adopted in G0) Use a layer-1 `gausslet` library, deterministic root search
  and separate precision runs for ill-conditioned preparation. The
  original [fixed ceilings](../../verification/gausslet.md#precision) predate the
  implementation. Record 4 retains the plain comparison but uses the later
  owner-approved acceptance rule weighted with the coefficients, see the
  [part D record](../../verification/gausslet.md#measured-quantities).
- (owner, decided 2026-12-21) A particular published branch or compactness
  is not required. Independently regenerated, certified members identified
  by construction and branch are acceptable; the full fine-grid inverse
  root at width ratio one is the reference. Only a member that passes
  reviewed locality, kinetic-resolution, sampling and cost thresholds is
  promoted; if none does, the construction is revisited, never replaced by
  a borrowed table or a renamed basis.
- (owner, decided 2026-12-21) Neutral H is a one-electron eigenvalue and
  occupied-spin self-interaction check ($J-K$ on that spin orbital, not
  $2J-K$), never a paired RHF state or a new SCF mode. He, H2, LiH and Be
  are the closed-shell RHF comparisons.
<a id="g-numbers"></a>
- (owner, decided 2026-12-21) Gausslet-line regressions and samples use the
  names G000000, G000001, ..., introduced by prospective amendments of
  AGENTS.md, the ROADMAP exit criteria, the directory rules, the regression
  harness and the manual checker before first use, each stating its
  predecessor and the shared M coverage; no M slot or M verification stamp
  is used, and library-only G0 relies on registered scientific checks. Pilot
  accuracy goal: 1 mEh per resolved closed-shell system, split 0.4 basis and
  box, 0.4 integral diagonal approximation, 0.2 all other errors including
  reference uncertainty, without relying on cancellation; geometries and
  targets are frozen before the work they govern.
