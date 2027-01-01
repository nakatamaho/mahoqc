# G2 notes: product basis and Hamiltonian

Non-normative notes, 2026-12-26. Drafted by Pi, Claude Opus 5.6; reviewed in four rounds by Pi, GPT 6.3 Astra;
the findings were judged and the corrections entered by Pi, Claude Opus 5.6. Accepted by the owner on 2026-12-26 with nine [decisions](#owner-decisions). They follow the [G1 notes](g1-mapped-integrals-notes.md). Results are in the
[formulation](../../formulation/gausslet/product-basis.md) and the
[derivations](../../derivations/gausslet/product-basis.md); see also the
[design](../../design/gausslet-product.md) and the [verification plan](../../verification/gausslet-product.md).

## Scope

One then several centers, the complete one-body matrix, the two-index interaction with a measured error, the nuclear repulsion from `system`, and the content of the export.
No orbitals from a self-consistent calculation (G3), no executable, input key or file format (G4). The owner decisions of [G1](g1-mapped-integrals-notes.md) stay as they are.

<a id="sources-read"></a>
## Sources read

Opened by the AI drafter on 2026-12-26 at the cited places, in the published versions. This is not human sign-off.

| Source | Used for |
| --- | --- |
| [White (2017)](../../references/bibliography.md#white-2017) | p. 244102-8, Eqs. (20), (23), (24) and the text after Eq. (25): integral rule for the interaction, complete matrices for the one-electron terms |
| [White (2026)](../../references/bibliography.md#white-2026) | p. 234101-3, Eqs. (4)–(6): the same choice in three dimensions, and the self-interaction term; p. 234101-2: errors from treating attraction and repulsion differently; pp. 234101-6 to 7, Table I: separate direct and exchange errors for He |

Everything else follows from G1 and elementary analysis. No program source, table of coefficients or pseudocode was used. The factorization of a sum of products over axes is the distributive law, and the separation of the two-center problem is derived here from the coordinates.

## Choices and rejected alternatives

| Choice | Rejected, and why |
| --- | --- |
| New module `gausslet_product` in layer 2 | Extending `gausslet`: it would need `system` and lose its one-dimensional scope. Placing it in `scf`: that module takes matrices and knows no basis |
| Refuse a weight whose ratio to its leading value is below $\frac12$ | The screen 0.9 as refusal: a safety limit and a quality limit are different things; all kept sites of the G1 maps have $1-r<2\times10^{-7}$. Dividing by any nonzero weight: errors grow without limit. The absolute value of a negative weight: hides a broken table. Falling back to complete integrals at such sites: destroys the factored form |
| Merge projected centers closer than a quarter of the larger core | Only bitwise equal ones: a molecule rotated by a rounding error would get twice the sites near a nucleus. A mean position: the sharpest nucleus would lose its site |
| Attraction with the true positions, one product for each group of nuclei | Positions of the merged centers: a wrong operator. Always one product for each nucleus: twice the cost for LiH |
| $P$ stored undivided, division in the action | Divided factors: saves the divisions, but gives one array two meanings. The plan counted $2N$ of them for one application, with the divided input kept; the [implementation](../../design/gausslet-product.md#implementation-b) forms it again for each of the $K$ terms, which makes $(K+1)N$ |
| Cross term of a product in the field of the **earlier** factor, in a fixed order | A field of its own: small numbers without a cause. Half to each: more code, no information. Any choice gives the same total |
| Serial module | Parallel loop over terms: not needed at 0.1 s for one application |
| Complete integrals through products of primitives | Four-index integrals of small sets only: they say nothing about the bases that will be used. A grid for the density: sharp Gaussians of the sum need their own rule there, and it is not exact |
| $(T+\tau_0)^{-1}$ in the module | A diagonal preconditioner in `linalg::davidson`: the diagonal of $h$ is a poor model of the kinetic energy between sites of very different spacing. This is an expectation; we did not measure it |

*Order of the errors.* The large weights $\omega_q$ of the sharp terms, up to about $10^4$, look dangerous: a uniform element error of $2^{-40}$ times their sum, times the number of sites, would be near $10^{-5}$ hartree. The factors of these terms are small, and G1 bounds errors relative to a scale that
falls with them. The product of three traces falls as $\tau^{-3}$, so terms beyond the density of sites at the nucleus contribute little. [`GPB-EQ-103`](../../derivations/gausslet/product-basis.md#gpb-eq-103) keeps this.

*Error from the sum at short range.* The pointwise relative bound ends at $r=1/(\sqrt2\tau_+)$. The omitted large nodes act like a contact term of strength $\pi/\tau_+^2$. For an orbital this is harmless. For the whole space it is multiplied by the largest square of a normalized function,
about the density of sites cubed, $2.9\times10^5$ bohr$^{-3}$ for Be at $\gamma=0.28$. The bound for the worst vector is then 2 mEh, against $1.6\times10^{-7}$ hartree for one electron in the 1s orbital. The largest square was sampled, so this is an estimate.
Orbitals of low energy do not come near it. A method that uses the whole space should raise $\tau_{\max}$: a factor of two costs three or four terms and divides this bound by four.

<a id="prototype"></a>
## Prototype

Private C++ program, **not** in the repository and **no** verification evidence, by the drafter of the design. It uses the G1 headers of commit `5d5e702` for map, sites, $T$, $I$, $P$ and the sum, with
W652, one stage, unit width, binary64, goal $2^{-40}$, $\ell=B=10$ unless stated, sum with $10^{-10}$, $R_{\max}=75$, $\tau_{\max}=4\times10^4$ (95 terms). GCC Release, up to 16 threads, shared host with other load.

**One electron.** The lowest root of the complete $h$ needed 9 to 10 applications with the shifted inverse of $T$ as preconditioner, for every $Z$ and size. All energies are in the
[verification plan](../../verification/gausslet-product.md#known-numbers). They repeat the G1 probes: 0.137 mEh for $Z=4$ at $\gamma=0.28$. A core 0.7 times as large there gave 0.0812 mEh with 45 sites per axis.

**Interaction.** Closed-shell energies with the diagonal rule, and the error of the rule for the same self-consistent orbitals, by [`GPB-EQ-009`](../../formulation/gausslet/product-basis.md#gpb-eq-009) and [`GPB-EQ-010`](../../formulation/gausslet/product-basis.md#gpb-eq-010):

| System | $\gamma$ | Energy, hartree | Coulomb part, mEh | Exchange part, mEh | Error of the rule, mEh |
| --- | --- | --- | --- | --- | --- |
| He | 0.5 | −2.86021137 | 0.00934 | −0.00467 | 0.0047 |
| He | 0.35 | −2.86151462 | 0.00032 | −0.00016 | 0.00016 |
| He | 0.28 | −2.86163743 | 0.00004 | −0.00002 | 0.00002 |
| H2, 1.4 bohr | 0.35 | −1.13356559 | 0.00015 | −0.00007 | 0.00007 |
| H2, 1.4 bohr | 0.28 | −1.13361225 | 0.00002 | −0.00001 | 0.00001 |
| Be | 0.35 | −14.57206058 | 0.00095 | −0.00064 | about 0.0003 |
| Be | 0.28 | −14.57278327 | 0.00012 | −0.00008 | 0.00004 |
| LiH, 3.015 bohr | 0.35 | −7.98691993 | 0.00054 | −0.00026 | about 0.0003 |
| LiH, 3.015 bohr | 0.28 | −7.98724346 | 0.00008 | −0.00003 | 0.00004 |

The amplitudes were cut at 60 primitives. By [`GPB-EQ-113`](../../derivations/gausslet/product-basis.md#gpb-eq-113), here with unit matrices for $S$ and $\tilde S$ and without the last term (about $10^{-4}$ of the others), this can change $(1s1s|1s1s)$ by $2.6\times10^{-5}$ mEh for He and $5.2\times10^{-5}$ mEh for Be, and the sums for two orbitals by a few times as much. The rows at 0.28 therefore give an order of magnitude only.
The change observed in the pilot with a cut at 80 was about thirty times smaller.

The energies agree with the table of the [G1 notes](g1-mapped-integrals-notes.md#drafting-checks) within $10^{-6}$ hartree at 0.28 and $10^{-5}$ at 0.35, where the box ends were chosen differently. Conclusions, all provisional:

- In these product bases the error of the diagonal rule is far below its share of 0.4 mEh.
- The G1 diagnostic (−0.074 and −0.039 mEh) compared computed 1s orbitals with $\frac58Z$. The table above has other orbitals and cannot split it, and the settings of that probe are not given in the G1 notes. The [pilot](#pilot) repeats the comparison on computed 1s orbitals with known settings: there the diagonal rule makes up less than 1 % of it. The rest contains the errors of basis and orbital, the kernel and the arithmetic, which the pilot did not separate; that the basis dominates is plausible.
  That the same holds for the two numbers of G1 is likely but not shown.
- The basis error decides. It is what a smaller $\gamma$, another bank or core size has to improve.
- Moving part of the 0.4 mEh from the diagonal rule to the basis would be tempting. The shares are settled, and these numbers come from a prototype. We propose no change.

White (2026), Table I, has larger errors for He: −2.09, 0.087 and −0.025 mEh in total. These are the values of the **unscreened** Hamiltonian at the **fixed** reference determinant embedded in the basis, not those after relaxation, and they are relative to a finite Gaussian reference (cc-pV6Z, $l\le1$). The bases are nested with added Gaussians, 482 to 1428 functions and core spacings from 0.20 to 0.12 bohr. Ours have 24389 and 50653 functions and spacings of 0.061 and 0.039 bohr. Bases and references differ: ours compares two interactions in one basis. So this is no test and no validation of G2.

**Cost.** One application takes 0.03 to 0.1 s on one thread, see the [design](../../design/gausslet-product.md#costs).

**Two centers.** The reference energies of [`GPB-EQ-112`](../../derivations/gausslet/product-basis.md#gpb-eq-112), electronic part in hartree, did not change in 17 digits between two sizes of the matrices:
−1.10263421449494646 ($Z=1,1$, $R=2$ bohr), −1.2842692423424997 ($R=1.4$) and −4.8320317598164227 ($Z=3,1$, $R=3.015$).

<a id="bounds-pilot"></a>
**Bounds pilot.** [`GPB-EQ-103`](../../derivations/gausslet/product-basis.md#gpb-eq-103) and [`GPB-EQ-106`](../../derivations/gausslet/product-basis.md#gpb-eq-106) with the full goal $2^{-40}$ in place of the smaller recorded estimates, and with the traces of the computed factors without an allowance for their errors. For Be $7\times10^{-8}$ hartree in the operator norm of the attraction and $1.7\times10^{-7}$ in the form of the closed-shell density;
for LiH $6\times10^{-8}$ and $7\times10^{-8}$. The inputs $\|y\|^2$ were rounded values of the closed-shell densities of the SCF runs above, 8.1 for Be and 3.2 for LiH. These are planning estimates for two operators. They say nothing about a margin for total energies, for which exchange, the kinetic part and the weights
are missing. The largest recorded totals of $P$ were 0.22 and 0.41 of the goal.

<a id="pilot"></a>
## Pilot of the complete integrals

A second private program, written for the judgement of the review, 2026-12-26: same G1 headers, W652, settings and host as the prototype, up to 16 threads. One evaluation of $(ff|ff)$ for the lowest one-electron orbital $f$ of the complete $h$. It differs from the prototype in these points: orbitals even in $x$ and $y$ are folded to a quarter; the density is one array, contracted
in blocks of 16 slices, with a matrix $G_{zz'}$ for the last axis; and there is a second rule for $\hat P$ with Gauss–Legendre panels of half a site in both variables and another switch (0.45 in place of 0.25 of a site).

| Orbital | $\gamma$ | $(ff\vert ff)_{\rm d}-(ff\vert ff)$, mEh | $(ff\vert ff)_{\rm d}-\frac58Z$, mEh |
| --- | --- | --- | --- |
| $Z=1$ | 0.35; 0.28 | 0.00009; 0.00001 | −0.0547; −0.0132 |
| $Z=2$ | 0.35; 0.28 | 0.00021; 0.00002 | −0.1210; −0.0286 |
| $Z=4$ | 0.35; 0.28 | 0.00046; 0.00005 | −0.2541; −0.0592 |
| H2, 1.4 bohr | 0.28 | 0.00001 | – |
| LiH, 3.015 bohr | 0.28 | 0.00003 | – |

- *Quadrature.* For $Z=2$, $\gamma=0.35$ both rules, each with two sizes, agree in 14 decimals, and so do folded and complete arrays. For LiH at 0.28 with a cut at 80 the two rules differ by $2\times10^{-14}$ hartree.
- *Cut.* From 60 to 80 primitives together with the change of rule the integrals changed by 1 to $2\times10^{-9}$ hartree. [`GPB-EQ-113`](../../derivations/gausslet/product-basis.md#gpb-eq-113), evaluated as above, gives $1.6\times10^{-8}$ to $5.2\times10^{-8}$ hartree at 60 and at most $3\times10^{-10}$ at 80. At $\gamma=0.28$ the signed loss of charge was $6\times10^{-10}$ to $1.6\times10^{-9}$ at 60.
- *Size.* With a cut at 80 there are $6n+315$ product functions on an axis, 561, 561 and 771 for LiH. Complete arrays would need 1.9 GB each. The folded density needs 0.49 GB. Peak memory for LiH: 1.2 GiB with 16 threads and the larger panel rule, 0.73 GiB with one thread and equal steps.
- *Time* for LiH, cut at 80: 66 s with 16 threads, 8 minutes with one thread, orbital included. A closed shell of two orbitals needs four evaluations for each run of the quadrature.

Not covered: exchange densities, the second orbitals, complete arrays for LiH, and the comparison of single elements with high-precision panels.

*Severe cuts.* A third private program compared [`GPB-EQ-113`](../../derivations/gausslet/product-basis.md#gpb-eq-113) with actual changes: three orbitals on $3\times4\times5$ sites, all 21 integrals, a positive sum of 14 terms, own quadrature. With W652 amplitudes cut at 3 the norms **rose** by 13 to 18 %, $(aa|aa)$ from 3.82 to 7.59 hartree,
and the largest quotient of change and allowance was 0.18. All 18 cuts, also of pairs and of artificial amplitudes, stayed below the allowance. Without the term $\Lambda'$ a cut of pairs at 4 exceeded it by a factor of 1.3.

<a id="owner-decisions"></a>
## Owner decisions of 2026-12-26

1. **(owner)** A new module `gausslet_product` in layer 2.
2. **(owner)** The interaction is refused when a weight is below one half of its regular value. The screen of 0.9 stays a condition for promotion.
3. **(owner)** The cross term of an error belongs to the earlier factor. This closes P8 of G1 and changes no number of G1.
4. **(owner)** Nuclei whose projections on an axis are closer than a quarter of the larger core share a center of the map. The operator uses the true positions.
5. **(owner)** "Several centers" means energies for one and two nuclei, and only operators and elements for three or more.
6. **(owner)** The inverse of the shifted kinetic energy is part of the library, in part A.
7. **(owner)** The limits of G1, 2 GiB and 30 minutes, hold for the large tests of part C. If the pilot exceeds them, work stops and the owner is asked.
8. **(owner)** ROADMAP exit criteria 6 and 8 are treated as for G0 and G1, because G2 has no executable.
9. **(owner)** An error of the diagonal rule is quoted as a value only if its uncertainty is at most half of it, otherwise as an estimated upper magnitude. The gate of 0.4 mEh is unchanged.

<a id="open-questions"></a>
## Open questions

List of 2026-12-26, before the implementation; additions are dated. What goes on to G3 is in the [verification record](../../verification/gausslet-product.md#handoff-g3).

- Nuclei off the sites: only the first of three or more nuclei is aligned. The size of the error for real molecules is not known, and no gate of G2 covers it.
- Rotations: the energy of a molecule off the axes differs by the basis error. H2+ along a diagonal is a cheap diagnostic after part A.
- W432 and W872 have no three-dimensional number of ours at $Z=4$. *2026-12-27:* part D has [measured W432](../../verification/gausslet-product.md#d-rows); it fails the rows for the cusp, the outer spacing and the basis. W872 is still not measured.
- The number of products falls if terms whose Gaussian is much sharper than the spacing are merged, because their factors tend to one fixed matrix. Not needed now.
- The upper end of [`GPB-EQ-109`](../../derivations/gausslet/product-basis.md#gpb-eq-109) needs orbitals of the complete interaction. G3 can decide whether the estimate by the lower end is enough.
