# G1 notes: mapped gausslets, one-dimensional integrals, Coulomb sum

Non-normative notes, 2026-12-24. Drafted by Pi, Claude Opus 5.6, and corrected by the same
model after an AI review, a separate AI judgement and an AI recheck; not reviewed by a person.
They follow the [G0 notes](g0-gausslet-notes.md). Results are in the
[formulation](../../formulation/gausslet/mapped-integrals.md) and the
[derivations](../../derivations/gausslet/mapped-integrals.md); see also the
[design](../../design/gausslet-integrals.md) and the
[verification plan](../../verification/gausslet-integrals.md).
Marks: **(owner)** already decided by the owner, **(proposed)** decided in this
draft and open to review.

## Scope

G1 delivers the one-dimensional pieces from which G2 builds the Hamiltonian:
the map, the mapped functions, their integrals and the Gaussian sum. It has no
three-dimensional array, no energy, no executable, input key or file format.

- **(owner)** The pilot target is 1 mEh for each closed-shell system, divided
  into 0.4 for basis and box, 0.4 for the diagonal rule and 0.2 for the rest.
- **(owner)** All four real precisions; reference data are our own.
- **(owner)** No published coefficient table is used. A filter bank becomes a
  default only after reviewed thresholds on locality, resolution, sampling
  and cost are met.
- **(owner)** W1092 stays unresolved.

<a id="sources-read"></a>
## Sources read

Opened by the AI drafter for G1. This is not human sign-off. Three papers were read as arXiv v1. An
AI [second reader](../../verification/gausslet-integrals.md#second-reading) opened the published versions on
2026-12-26; the pages and equation numbers below are those of the published versions.

| Source | Version | Used for |
| --- | --- | --- |
| [White (2017)](../../references/bibliography.md#white-2017) | published | p. 244102-8, Eqs. (16), (17) (sampling: a point value times a weight), Eq. (20) (diagonal form of a one-body potential, motivation only), Eqs. (23), (24) (diagonal form of the interaction) |
| [White and Stoudenmire (2019)](../../references/bibliography.md#white-stoudenmire-2019) | published | p. 081110-2, mapped function with the square root of the Jacobian; use of products |
| [Qiu and White (2021)](../../references/bibliography.md#qiu-white-2021) | arXiv v1; published by the second reader | p. 184107-3, Eq. (3) and the text after it, logarithmic map; sum over atoms with adjusted cores |
| [White and Lindsey (2023)](../../references/bibliography.md#white-lindsey-2023) | arXiv v1; published by the second reader | p. 234112-11, Eq. (A1) and the text after it, map with a floor; p. 234112-12, Eqs. (B1)–(B3), Gaussian sum with equal steps in the variable of a sinh map; Sec. V (pp. 234112-6 to 7), alternative evaluation of integrals; pp. 234112-7 to 10 with Figs. 7, 9 and 10, sizes and errors of nested bases (comparison only) |
| [White (2026)](../../references/bibliography.md#white-2026) | arXiv v1; published by the second reader | pp. 234101-2 to 3, text on the error of the diagonal rule for heavier atoms; Eqs. (1)–(3), screening by a reference density; Eq. (5), the unscreened rule; p. 234101-9, Table IV, measured reduction |
| [Beylkin and Monzón (2010)](../../references/bibliography.md#beylkin-monzon-2010) | published | Theorem 3 (p. 134) with Eq. (16), bound of the relative error of the infinite sum, uniform in the distance; p. 135: Lemma 4, upper bound of a truncated sum, Theorem 5, finite sums on a finite range, Theorem 6, the same for Gaussians; Sec. 3 (pp. 138–139), fewer terms with small exponents by matched moments |
| [Beylkin and Monzón (2005)](../../references/bibliography.md#beylkin-monzon-2005) | published | near-optimal exponential sums, Theorem 9 (p. 40, comparison only) |
| [Braess and Hackbusch (2005)](../../references/bibliography.md#braess-hackbusch-2005) | published | p. 685, (1.1): best sums for $1/x$; the rate for the infinite range is a conjecture there, p. 693 (comparison only) |

No program source, table of coefficients or pseudocode was used.

## Choices and rejected alternatives

**Map (proposed).** The density of sites is a constant plus one term per
nucleus, so $u(x)$ is elementary and all derivative bounds hold for every
geometry with the one parameter $\gamma$. Not chosen: a map defined by a table or
an ordinary differential equation (needs its own error analysis); a switch
between atoms (derivatives depend on the geometry). Multislicing, where the map
of one axis depends on the site of another, can use fewer functions, but the
Hamiltonian is then no longer a short sum of products. It is a later topic.

A product of three one-dimensional maps also refines regions far from the
nucleus where only one coordinate is small. This costs functions, and it keeps every
operator in product form.

<a id="nested-alternative"></a>
**Nested bases as an alternative.** The roadmap foresees a product basis for the pilot. White and
Lindsey contract product functions on nested shells instead. In their Fig. 7 (H2+, no added Gaussians) the
error at the same number of functions is nearly ten times smaller than with a product map. For the atoms C and Ne they use
about 2600 to 12800 functions, in bases with **added** atomic Gaussians. Our product bases have 50653 to 127756 for
He to LiH. The systems, the accuracy and the added functions differ, so this is no measured ratio of sizes at equal
accuracy, and no ratio of run times. The price is that contracted operators are no longer short sums of
products, and the contraction and possible Gaussian additions bring errors of their own. The added Gaussians are
an option of a nested basis, not a requirement. We keep the product basis for the pilot as planned. If it misses its target or
its cost, the choice should be examined again; nothing is decided about it here.

**Core size (proposed).** $c_A=\gamma_0/Z_A$ with the **requested** strength $\gamma_0$, so that the spacing at the nucleus is
about $\gamma_0^2/Z_A$ and one number controls the resolution. The cores stay fixed when the strength along a molecular
axis is lowered to put two nuclei on sites. Qiu and White instead adjust the cores of a molecule for each atom and direction, so that
the spacing at a nucleus stays as prescribed although the maps overlap. We do not: the terms of the other nuclei only make
the spacing smaller than $\gamma c_A$. For helium,
at $\gamma=0.35$, a core 0.7 times as large changed the energy by $-0.07$ mEh
with two more sites per axis, and one 1.5 times as large by $+0.24$ mEh with
four fewer.

**Nuclei on sites (proposed).** See the measurement below. The offset and a small
reduction of $\gamma$ along the axis do this for one or two nuclei, at the cost of at most one more
site between them.

**Overlap (proposed).** For the infinite gausslet sums it is the identity by construction. The
stored, finite functions deviate from it by the G0 metric defect. Production never
computes it to use it, only to check the line and the quadrature. Computed in the reference coordinate it says nothing about the inverse map.

**Quadrature (proposed).** Equal steps in the reference coordinate for all smooth
integrands, and equal steps in the scaled variable of the Gaussian where that is
sharper than about one fifth of a site. The first converges faster than any power of the step; the
second does so too, but its guaranteed strip can be small for centers away from the nuclei. Finite halos and windows are
separate errors.
Not chosen: Gauss–Legendre panels (more parameters; we kept them for the checker); analytic integration as
in Sec. V of White and Lindsey. They replace each distorted Gaussian by an undistorted one, which loses orthonormality, and then
orthogonalize and diagonalize the coordinate again. The final basis is orthonormal, but it is another basis than the
mapped functions, and it needs this additional step.

**Coulomb sum (proposed).** Equal steps in the logarithm of the node. It has closed-form nodes and weights
and explicit bounds. It uses more terms than a best sum for the same finite range; we did not measure
how many. Not chosen: the
best sums studied by Braess and Hackbusch, which must be computed numerically for each number of terms and
range; reduction in the manner of Beylkin and Monzón (2005), a possible later saving.
White and Lindsey use equal steps too, but in the variable of a sinh map of the node.
A bound of the relative error of the infinite sum that is uniform in the distance is **not** new: it is Theorem 3, Eq. (16), of Beylkin and Monzón
(2010). Neither are the form for Gaussians, which contains $1/r$ (Theorem 6), and the matching of moments for terms with small
exponents (Sec. 3, for a finite number of terms). Our part is the bound from the exact modulus of the gamma function at
$\frac12+\mathrm it$, the closed moments of **all** small nodes in one merged Gaussian, and the bound of its error at every distance.

**What is certified and what is estimated (proposed).** G0 certified every
number of the uniform line. An energy at 1 mEh does not need this for G1.

| Quantity | Treatment | Reason |
| --- | --- | --- |
| Uniform gausslet, its overlap and moments | rigorous, from G0 | all else inherits it |
| Orthonormality of a finite set | exact statement for the infinite sums; measured for stored functions | change of variables |
| Coulomb sum | rigorous bound of the ideal sum, plus an estimated evaluation error | closed form |
| Inverse map | computed estimate of the radius, checked independently | the inverse hyperbolic sine has no enclosure in G0 |
| $T$, $Q$, $I$, $P$, weights | verified estimate | the constant in the bound is large; steps, tails, inner errors, transfer and rounding are estimated apart |
| Diagonal rule, box, resolution | measured | approximations of the model, not numerical errors |

<a id="drafting-checks"></a>
## Drafting checks

Private binary64 probes, not part of the repository and **not** verification
evidence. They are kept as history of how the parameters were found. Unless stated: bank
W652, one stage at unit width, $\ell=10$ bohr, box margin 10 bohr, Coulomb sum at
relative tolerance $10^{-9}$.

The probes do not follow the present design. They rounded the ends of the box to the nearest site instead of using
ceiling and floor. They used other halos and windows, another switch between the rules for the one-body factors, other
end nodes of the sum and an interpolation table. Their results therefore do not confirm the design, and their last digits
have no stated uncertainty.

**Bounds.** Over random maps with one to four centers the derivative bound, the
strip bound for $x$ and that for $1/\kappa$ were reached to at most 0.77, 0.97 and
0.94. The upper bound of the Coulomb sum was reached to 0.9999, and the lower one
to more than 0.999, so the constants are nearly reached in these samples. The identity for the
diagonal defect and the two forms of the kinetic energy agreed to rounding.

**Cusp.** The error of the one-electron ground state follows
$C Z^2(Z\delta)^3$ approximately, with $\delta$ the spacing at the nucleus. For W652, $C$ was
between 0.017 and 0.022 for $Z=1$, 2 and 4 and $\gamma$ from 0.28 to 0.5. For W432
the error falls more slowly, with a power of about 1.5.

| Bank | Error of H at $\gamma=0.7$, 0.5, 0.35 (mEh) |
| --- | --- |
| W432 | 4.5, 2.1, 0.76 |
| W652 | 1.7, 0.27, 0.031 |
| W872 | 8.0, 1.2, 0.14 |

W220 is far worse (117 mEh for one electron of He at $\gamma=0.4$) and W440 is
2.7 mEh there. More vanishing moments do not help by themselves: W872 is less
compact. The table is for hydrogen only and says nothing direct about $Z=4$.

**Locality.** The squared norm beyond 8 sites was about $2.6\times10^{-12}$ for W432, $1.6\times10^{-12}$ for W652 and
$3.4\times10^{-7}$ for W872 in the judge's independent probe. W872 thus misses the proposed screen of $10^{-10}$.

<a id="nucleus-position"></a>
**Position of the nucleus.** For H and W652 at $\gamma=0.4$ the error was 0.070 mEh
with the nucleus on a site, 0.19 a quarter of a site away and 0.30 half way
between sites. At $\gamma=0.5$ and for W432 the order was the same. This is a small sample, not a
general property.

**Closed shells.** Restricted Hartree–Fock with the diagonal rule for the
interaction and full one-body matrices; two nuclei are on sites. $\gamma$ is the
requested strength. Energies in Eh. $N$ is the number of functions of the probe at 0.28, with its rounded box ends:

| System | 0.5 | 0.4 | 0.35 | 0.3 | 0.28 | $N$ |
| --- | --- | --- | --- | --- | --- | --- |
| He | −2.860211 | −2.861305 | −2.861515 | −2.861615 | −2.861637 | 59319 |
| H2, 1.4 bohr | −1.133099 | −1.133484 | −1.133566 | −1.133604 | −1.133612 | 71874 |
| Be | −14.564072 | −14.570810 | −14.572069 | −14.572660 | −14.572783 | 79507 |
| LiH, 3.015 bohr | −7.983652 | −7.986395 | −7.986927 | −7.987184 | −7.987243 | 127756 |

The helium probe had 39 sites per axis. By [`GCM-EQ-004`](../../formulation/gausslet/mapped-integrals.md#gcm-eq-004) the same
box has 37, thus 50653 functions; the other three sizes are unchanged.

The last step changes the energies by at most 0.13 mEh. These totals contain basis and diagonal errors together and
are no evidence for either share. For one electron at $Z=4$ the basis error was 0.21 mEh at 0.3 and
0.137 at 0.28, so $C\approx0.018$ at both. If two 1s electrons of Be are counted twice, this is 0.42 and 0.27 of the 0.4 mEh share,
before any valence error. This is the reason to propose 0.28 as a candidate instead of 0.3.

A further diagnostic was −0.074 and −0.039 mEh. It is the self-repulsion of the **computed** 1s orbital with the diagonal
rule minus $\frac58Z$, the value for the exact orbital. It therefore **mixes** the diagonal error with the basis error of the
orbital and is not a measurement of the diagonal rule. The two parts have not been separated. The required measurement uses the
same orbital twice, see the [verification plan](../../verification/gausslet-integrals.md#attribution).

**Box and outer spacing.** For He a margin of 6 bohr or more gave the same energy to
$10^{-7}$ Eh; 4 bohr changed it by 0.004 mEh. The more diffuse valence shells of Be
and LiH need the larger margin of 10. The proposed $\ell=10$ is loose. A value of 3
changed the energy by less than 0.1 mEh with four more sites per axis.

**Quadrature.** In binary64, twelve steps per site gave rounding accuracy when the
Gaussian was wider than 0.15 of a site, and a step of 0.35 in the scaled variable
when it was narrower than 0.2, also for centers away from the nuclei. The
second rule loses its accuracy quickly for wider Gaussians away from a nucleus
(errors of $10^{-6}$ at 0.4), so the choice must use the spacing **at the
center**. A first version of the pair factors chose the rule from the spacing at
the nucleus and was wrong in the outer region.

**Halo and window.** Ten extra sites, used in the first cost estimate, are not enough for the binary64 goal in weights and
broad pair factors, although the squared norm beyond 8 sites is tiny. The
[design](../../design/gausslet-integrals.md#error-control) gives the numbers and the rule that replaces a fixed halo.

**Error estimate.** Half the difference of the sums over even and odd nodes
estimates the error of the doubled step. Its square, relative to the largest
element, was an upper estimate for the error of the actual step in 71 of 72 cases.
The exception was a rule that did not resolve the Gaussian at all. The square is only a heuristic: for a narrow
Gaussian centered half a step from the nodes both sums agree and are both wrong.

**An error worth remembering.** One set of LiH energies was wrong by up to 97 mEh,
and another lay below its neighbors. The cause was the numerical inverse of the
map: a safeguarded Newton step moved a converged point away when it lay
on the end of its bracket, and a later form of the safeguard could stall. Only a few nodes were
affected. The overlap of the mapped functions, off by 0.08, showed it at once in that probe.
The proposed algorithm would not show it this way: its overlap is a sum in the reference coordinate in which the inverse does not
occur. From this follow two rules: the residual and the position of the inverse are checked on their own,
and the raw overlap is still compared with the identity for every map, as a check of the line and the quadrature.

## Items carried over from G0

| Item | Treatment in G1 |
| --- | --- |
| Thresholds before a default is promoted | proposed in the [verification plan](../../verification/gausslet-integrals.md#promotion); limits frozen before part A, no default before the G3 tests (owner, 2026-12-24) |
| Long tail of the full orthogonalizer | the halo of the quadrature is set from linear tail estimates of the computed amplitudes, neither from the filter length nor from the squared norm |
| Preparation needs MPFR | unchanged; see [design](../../design/gausslet-integrals.md#without-mpfr) |
| Measurement headers are no interface | G1 uses the line, Gram row and ball arithmetic only |
| CI limits | G1 default tests target the common time limits, to be confirmed per configuration; high precisions run on small grids |
| Tails outside the range of the $1/r$ sum | the merged term is bounded at every distance; the charge outside must still be estimated |
| Rounding and storage bounds of G0 part D | already derived in G0, [`GLT-EQ-108`](../../derivations/gausslet/gausslet.md#glt-eq-108) and [`GLT-EQ-109`](../../derivations/gausslet/gausslet.md#glt-eq-109); no new work |
| Common inputs of checker and production | the G1 checker shares the amplitudes and the map definition; listed in the plan |
| Second host and CI for MPFR runs | still missing for the G0 records; G1 states where each result ran |
| Rules for G numbers | the amendments are due before the first G regression, sample or executable; G1 adds none |

## Owner decisions of 2026-12-24

1. **(owner)** W652, one stage, unit width, $\gamma=0.28$ is the first **candidate** to test, not a default.
2. **(owner)** Bank, width and map stay explicit inputs. A default is considered only after the
   closed-shell tests of G3.
3. **(owner)** The corrected screens and the summed basis gate of the verification plan are frozen before
   part A. Each share is judged on its own by absolute value with its uncertainty; cancellation earns nothing.
4. **(owner)** The two-index interaction (about 20 to 130 GB in binary64 for these systems) and other large
   operators are kept, applied and exported as one-dimensional factors. A dense matrix is made only on
   request for small systems.
5. **(owner)** Without MPFR the caller supplies complete verified line data. A checked bundle comes with G4.
6. **(owner)** High precision is tested on small cases, the sum to $10^{-25}$ and integrals to $2^{-80}$. Large
   systems aim at the binary64 goals.

Later options, without a decision here: a coupled-cluster calculation needs a reduced orbital space with its own error budget.
For nuclei with $Z>4$ we expect the cusp and the diagonal rule to dominate. The
reference-density method of White (2026) and Gaussian additions are not part of G1 either.
