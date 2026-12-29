# G3 notes: closed-shell Hartree–Fock in the product basis

Non-normative notes, 2026-12-28, accepted by the owner the same day ([owner decisions](#owner-decisions)). Drafted by Pi, Claude Opus 5.6; reviewed four times by Pi, GPT 6.3 Astra; judged and corrected after the first three by Pi, Claude Opus 5.6, in other sessions, and after the last, which asked for wording only, by the orchestrating agent, Claude Opus 5.6. They follow the [G2 notes](g2-product-basis-notes.md). Results are in the
[formulation](../../formulation/gausslet/gausslet-rhf.md) and the
[derivations](../../derivations/gausslet/gausslet-rhf.md); see also the
[design](../../design/gausslet-rhf.md) and the [verification plan](../../verification/gausslet-rhf.md).

## Scope

Closed shells of He, Be, H2 and LiH with the operators of G2, the errors of their energies by [shares](../../verification/gausslet-integrals.md#attribution), and neutral H as a control with one occupied spin orbital.
No executable, input key or file (G4), no open-shell method, correlation, gradient or added Gaussians. What G2 [hands over](../../verification/gausslet-product.md#handoff-g3) and the earlier owner decisions stay as they are.

<a id="sources-read"></a>
## Sources read

Opened by the AI drafter on 2026-12-28 at the cited places, as text extracts of the published papers; the reviewer read the same places in extracts of its own. This is no human sign-off.

| Source | Used for |
| --- | --- |
| [White (2026)](../../references/bibliography.md#white-2026) | p. 234101-3, Eqs. (4)–(7): complete one-electron matrices, two-index interaction, self-interaction term. p. 234101-7 with Table I: direct and exchange errors for He at a fixed determinant, and the error of the total RHF energy at this determinant and after relaxation. pp. 234101-9 and 10 with Table IV: false states far below the reference for Cr2 in a basis with added Gaussians |
| [White and Lindsey (2023)](../../references/bibliography.md#white-lindsey-2023) | pp. 234112-9 and 10: Hartree–Fock tests with two-index interactions; energies of He and Be that the paper **quotes** from others (caption of Fig. 8, text above Fig. 12) |
| [Hartree–Fock of M3](../../formulation/scf/hartree-fock.md), [design](../../design/scf.md) | own work: closed-shell equations, solver of small problems |

The energy functional, its derivatives, the method of solution, the error estimates and both reference programs are derived here from these and from G2. No program source, pseudocode or table of coefficients was used.

<a id="published-sources"></a>
**Published limits.** The owner supplied these papers on 2026-12-28, after the first draft and its review. The orchestrating agent (Claude Opus 5.6) and later the judge read only the cited tables and the text next to them, those of Ivanov, Mitin and Laaksonen et al. on page images. The orchestrator compared the identifiers with Crossref; authors, titles and journals were compared with the title pages. No method or program of these papers is used.

| Source | Used for |
| --- | --- |
| [Cinal (2020)](../../references/bibliography.md#cinal-2020) | Table 3: RHF energies of He and Be with 25 digits |
| [Ivanov (1998)](../../references/bibliography.md#ivanov-1998) | Energies of Be in hartree; p. 73 defines the conditions. Table 1, p. 74, is unrestricted: column (B) with parity, −14.573025(7); column (A) without, −14.573359(6), a lower solution with broken symmetry. A second calculation, p. 79: restricted −14.573025(1), without this condition −14.573353(2). G3 has the restricted symmetric state |
| [Mitin (2000)](../../references/bibliography.md#mitin-2000) | H2 at 1.4 bohr: p. 010501-3, his own extrapolated energy −1.133629571463 hartree; p. 010501-4, two values he quotes: finite elements, −1.1336295717(2), his reference 32, and finite differences, extrapolated, −1.1336295715, his references 33 and 31. Parentheses give the uncertainty in the last place |
| [Laaksonen, Pyykkö and Sundholm (1986)](../../references/bibliography.md#laaksonen-1986) | p. 335, Table 7, H2 at 1.4 bohr; p. 336, Table 8, LiH at 3.015 bohr. The authors flag the final digit of each energy as uncertain, without a bound |
| [Laaksonen, Pyykkö and Sundholm (1983)](../../references/bibliography.md#laaksonen-1983) | p. 2, Table 2: LiH, −7.987354 hartree, earlier and with fewer digits |

## Choices and rejected alternatives

| Choice | Rejected, and why |
| --- | --- |
| A growing space of trial vectors, in which `scf` solves the closed-shell problem ([`GRH-EQ-006`](../../formulation/gausslet/gausslet-rhf.md#grh-eq-006)) | *A frozen Fock operator, its lowest roots, then an update:* two nested loops with two thresholds, and all work of the inner one belongs to an old operator. *Extrapolation of Fock matrices* as in M3: they do not exist here. *Extrapolation of orbitals:* needs a rule to align them, and no property of the energy. In the chosen form a lower point [exists](../../formulation/gausslet/gausslet-rhf.md#grh-eq-007) in the extended space if the small problem is stationary and the residual is not zero, a rise of the energy is seen at once, and the small problem is that of M3 |
| Preconditioner $(T+\tau_a)^{-1}$ for each orbital | A diagonal one, as in `linalg::davidson`: the diagonal of $h$ says little between sites of very different spacing. One shift for all orbitals: for LiH the two orbital energies differ by a factor of 8 |
| Start from simple functions at the sites | Lowest roots of $h$: for Be the levels 2s and 2p of the bare nucleus coincide, so the start could have the wrong symmetry. Orbitals of a Gaussian calculation: would need `basis` and `integrals` |
| New module `gausslet_scf` in layer 3 | An extension of `gausslet_product` or of `scf`: each would have to depend on the other, and both are in layer 2 |
| $E_{\rm ref}$ from own programs by two routes, published numbers as a further check | One program whose parameters are changed: such changes do not show an error that is common to all runs. Published numbers alone: most of them state no uncertainty, and that of LiH ends at $10^{-7}$ hartree. Extrapolation in $\gamma$: assumes the law that is to be tested. Gaussian Hartree–Fock as the reference: for LiH its own error is a fourteenth of that of the gausslets, not known without another reference |
| Relaxation estimated by [`GRH-EQ-108`](../../derivations/gausslet/gausslet-rhf.md#grh-eq-108) from one evaluation of the complete Fock operator | A second self-consistent calculation with complete integrals: about ten such evaluations. No estimate at all: the lower end alone is not shown to be enough |
| $\lambda_1$ and the relaxation in the tests, not in the library | In the library: no result needs them, and G4 has not asked for them |

*False states.* In [White (2026)](../../references/bibliography.md#white-2026), Table IV, for Cr2 at 3.175 bohr with added Gaussians, the unscreened calculation with $q=5$ and without the Fock correction starts 1.889 hartree below the UHF reference and relaxes to a false state about 23.44 hartree below it. If no element of $\mathcal V$ is negative, [`GRH-EQ-105`](../../derivations/gausslet/gausslet-rhf.md#grh-eq-105) gives the energy of independent electrons as a floor. That is no protection against a false state above the floor. The prototype found no negative element in 400 rows for He, which is a screen only.

<a id="prototype"></a>
## Prototype

Private C++ programs, **not** in the repository and **no** verification evidence, by the drafter. Headers of G1 and G2 at commit `df7efaf`, `scf` of the same commit, W652 with one stage and unit width, $\ell=B=10$, 95 terms unless stated, binary64, GCC with `-O3`, one thread for each calculation, up to 12 at a time on a shared host (load average 20 to 30).
Every number below is planning data. It was known when the [plan](../../verification/gausslet-rhf.md) was written.

<a id="sizes"></a>
**Sizes and cost** at $\gamma=0.28$. *One Fock application* is $F_C$ on all occupied orbitals: $n_o$ times $h$ and $n_o(n_o+1)/2$ times $\mathcal V$. *To converge* means $\|\mathcal R\|\le10^{-6}$ hartree. Starts: s functions with the exponents 2, 1 (He), 4, 2, 1 (Be), 1 on each nucleus (H2), 3, 1 on Li and 1 on H (LiH); $\tau_{\min}=0.125$ hartree; default thresholds of `scf` for binary64; no limit of the space. The time of the solution begins after the integrals of the starting space.

| System | $N$ | Factors, MB | One vector, MB | $h$; $\mathcal V$ once, s | One Fock application, s | Updates | $h$; $\mathcal V$ to converge | Trial vectors | Solution, s | Preparation, s |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| He | 50653 | 2.1 | 0.41 | 0.032; 0.034 | 0.07 | 7 | 15; 43 | 8 | 1.8 | 20 |
| H2, 1.4 bohr | 71874 | 15 | 0.57 | 0.052; 0.053 | 0.11 | 8 | 17; 53 | 9 | 3.6 | 51 |
| Be | 79507 | 2.8 | 0.64 | 0.059; 0.062 | 0.30 | 7 | 29; 141 | 15 | 11 | 21 |
| LiH, 3.015 bohr | 127756 | 20 | 1.0 | 0.099; 0.101 | 0.50 | 10 | 41; 261 | 21 | 34 | 57 |

With $m_0$ starting vectors and $k$ updates there are $m=m_0+(k-1)n_o$ trial vectors, $m+kn_o$ applications of $h$ and $\frac12m(m+1)+\frac12kn_o(n_o+1)$ of $\mathcal V$. Memory: $2m$ vectors for the space and its images, 43 MB for LiH. With at most 6 trial vectors LiH needed 17 updates in place of 13 to $10^{-9}$, Be 11 in place of 9. The preparation takes longer than the solution.

**Convergence.** With each update the residual fell by a factor between 2 (first updates of H2 and LiH) and 50, down to $10^{-10}$ hartree. The printed energies fell too, except for changes of up to $2\times10^{-12}$ hartree both ways after convergence, which are rounding. The energy error was compared with both estimates of [`GRH-EQ-009`](../../formulation/gausslet/gausslet-rhf.md#grh-eq-009):

| System | $\lambda_1$, hartree | $\lVert\mathcal R\rVert$ | Energy error, hartree | $\eta_{\rm c}$ | $2\lVert\mathcal R\rVert^2/\lambda_1$ |
| --- | --- | --- | --- | --- | --- |
| He | 0.789 | $2.6\times10^{-4}$ | $2.8\times10^{-10}$ | $2.2\times10^{-10}$ | $1.7\times10^{-7}$ |
| Be | 0.221 | $1.0\times10^{-3}$ | $1.6\times10^{-9}$ | $1.4\times10^{-9}$ | $9.4\times10^{-6}$ |
| LiH | 0.158 | $6.7\times10^{-4}$ | $2.7\times10^{-9}$ | $2.1\times10^{-9}$ | $5.7\times10^{-6}$ |

$\eta_{\rm c}$ was 0.6 to 0.9 of the error, so it is an estimate and no limit; the last column is three orders too large. $\lambda_1$ for H2 is 0.485. These values come from an iteration with one start vector, so they show no sign of an instability and prove no minimum.

<a id="prototype-energies"></a>
**Energies**, in hartree; the errors in mEh against the references below.

| System | $\gamma$ | $E_{\rm d}$ | $E_{\rm d}-E_{\rm ref}$ | $B=20$ | $\ell=3$ | Finer sum | $-V/T$ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| He | 0.28 | −2.861637430 | 0.0426 | $-3\times10^{-8}$ | −0.0038 | $-9\times10^{-6}$ | 2.000032 |
| He | 0.35 | −2.861514618 | 0.1654 | | | | 2.000111 |
| H2, 1.4 bohr | 0.28 | −1.133612254 | 0.0173 | $-2\times10^{-6}$ | −0.0018 | $-1\times10^{-6}$ | |
| H2, 1.4 bohr | 0.35 | −1.133565594 | 0.0640 | | | | |
| Be | 0.28 | −14.572783270 | 0.2399 | −0.0036 | −0.0050 | $-1.8\times10^{-4}$ | 2.000027 |
| Be | 0.35 | −14.572060584 | 0.9626 | | | | 2.000099 |
| Be | 0.25 | −14.572903170 | 0.1200 | | | | 2.000013 |
| LiH, 3.015 bohr | 0.28 | −7.987243461 | 0.1088 | −0.0015 | 0.0005 | $-5\times10^{-5}$ | |
| LiH, 3.015 bohr | 0.35 | −7.986919930 | 0.4323 | | | | |
| LiH, 3.015 bohr | 0.25 | −7.987283329 | 0.0689 | | | | |

The columns for the box, the spacing and the sum (131 terms, $10^{-12}$, 150 bohr, $1.6\times10^5$) are changes. At 0.28 and 0.35 the energies agree with the table of the [G2 prototype](g2-product-basis-notes.md#prototype), another program, in its eight decimals. Provisional conclusions: the candidate would meet all three shares for all four systems, with Be at 0.25 of 0.4 mEh; at $\gamma=0.35$ Be and LiH miss the share of the basis; from 0.35 to 0.28 the error falls by 3.7 to 4.0, as for one electron.

**Estimates of the factors** at the self-consistent orbitals, [`GRH-EQ-107`](../../derivations/gausslet/gausslet-rhf.md#grh-eq-107): one-body $3.9\times10^{-7}$, interaction and weights $5\times10^{-9}$ hartree for LiH; He smaller. *Metric*, normalization and kinetic form, in $10^{-10}$ hartree: He 0.3 and 0.5, H2 0.3 and 0.3, Be 2.1 and 3.1, LiH 1.6 and 2.3, with $\delta_{\mathcal S}$ between 1.7 and $2.9\times10^{-11}$. The [estimates of the rounding](../../design/gausslet-rhf.md#rounding) are up to $2.7\times10^{-7}$ hartree for the energy and $1.3\times10^{-7}$ for the residual (Be and LiH); the kinetic terms cause nearly all of it.

<a id="relaxation-pilot"></a>
**Diagonal rule and relaxation**, with the complete integrals of the G2 [tests](../../design/gausslet-product.md#implementation-c), rule (a) in its smaller size, cut at 80, and the open function of [`GRH-EQ-109`](../../derivations/gausslet/gausslet-rhf.md#grh-eq-109). In mEh:

| System | $\gamma$ | Coulomb | Exchange | $\Delta E_{\rm d}$ | $\sum_a\lVert\delta_a\rVert^2$, hartree$^2$ | $2\sum_a\lVert\delta_a\rVert^2/\lambda_1$ | With $(T+\tau_a)^{-1}$ for $\mathcal H^{-1}$ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| He | 0.28 | $3.61\times10^{-5}$ | $-1.81\times10^{-5}$ | $1.81\times10^{-5}$ | $2.1\times10^{-12}$ | $5.4\times10^{-9}$ | $3.2\times10^{-10}$ |
| He | 0.35 | $3.22\times10^{-4}$ | $-1.61\times10^{-4}$ | $1.61\times10^{-4}$ | $9.5\times10^{-11}$ | $2.4\times10^{-7}$ | $1.4\times10^{-8}$ |
| H2 | 0.28 | $1.63\times10^{-5}$ | $-8.2\times10^{-6}$ | $8.2\times10^{-6}$ | $7.7\times10^{-13}$ | $3.2\times10^{-9}$ | $2.3\times10^{-10}$ |
| H2 | 0.35 | $1.46\times10^{-4}$ | $-7.3\times10^{-5}$ | $7.3\times10^{-5}$ | $3.2\times10^{-11}$ | $1.3\times10^{-7}$ | $9.4\times10^{-9}$ |
| Be | 0.28 | $1.03\times10^{-4}$ | $-7.4\times10^{-5}$ | $2.9\times10^{-5}$ | $3.0\times10^{-11}$ | $2.8\times10^{-7}$ | $5.2\times10^{-9}$ |
| Be | 0.35 | $9.38\times10^{-4}$ | $-6.42\times10^{-4}$ | $2.96\times10^{-4}$ | $1.3\times10^{-9}$ | $1.1\times10^{-5}$ | $1.6\times10^{-7}$ |
| LiH | 0.28 | $5.8\times10^{-5}$ | $-2.8\times10^{-5}$ | $3.0\times10^{-5}$ | $6.7\times10^{-12}$ | $8.5\times10^{-8}$ | $1.3\times10^{-9}$ |
| LiH | 0.35 | $5.35\times10^{-4}$ | $-2.56\times10^{-4}$ | $2.79\times10^{-4}$ | $3.0\times10^{-10}$ | $3.7\times10^{-6}$ | $4.9\times10^{-8}$ |

Even with the factor $2/\lambda_1$ the estimated relaxation is at most 4 % of the error of the rule (Be at 0.35), and at most 1 % at 0.28. The plan uses $\varrho_+$ with $\|\mathcal R\|$ added and $\frac12\lambda_1$, a larger number that decides: at most $8\times10^{-7}$ mEh at 0.28. So the lower end of [`GPB-EQ-109`](../../derivations/gausslet/product-basis.md#gpb-eq-109) would be enough, *if* the plan confirms these numbers. $\delta$ was not compared with another size of the rule. The last column is a model and decides nothing.
With the finer sum of 131 terms the errors of the rule for He, H2 and Be at 0.28 are the same in all printed digits, while the energies change by $9\times10^{-6}$, $1\times10^{-6}$ and $1.8\times10^{-4}$ mEh. This shows one of the two parts of [`GRH-EQ-011`](../../formulation/gausslet/gausslet-rhf.md#grh-eq-011) that are not measured, and not for LiH; the difference between the finer sum and $1/r$ stays an estimate.

<a id="reference-pilot"></a>
**References.** *Route 1*, by the drafter: programs for [`GRH-EQ-111`](../../derivations/gausslet/gausslet-rhf.md#grh-eq-111) to [`GRH-EQ-113`](../../derivations/gausslet/gausslet-rhf.md#grh-eq-113) with Laguerre functions in $r$ or $\xi$ and Legendre polynomials in $\eta$. *Route 2*, by the judge in another session, from [`GRH-EQ-114`](../../derivations/gausslet/gausslet-rhf.md#grh-eq-114) and without the code of route 1. Seconds to 1.6 minutes each. In hartree, sizes of the [plan](../../verification/gausslet-rhf.md#references):

| System | Route 1 | Change between the two largest sizes | Route 2 | Its change from the smaller size | Route 2 less route 1 |
| --- | --- | --- | --- | --- | --- |
| He | −2.8616799956122 | $3\times10^{-12}$ (24 and 32 functions, binary128) | −2.8616799956120 | $-7\times10^{-12}$ | $2\times10^{-13}$ |
| Be | −14.5730231678030 | $2.3\times10^{-8}$ (24 and 32 functions, binary128) | −14.5730231683162 | $-6\times10^{-12}$ | $-5\times10^{-10}$ |
| H2, 1.4 bohr | −1.1336295714685 | $10^{-13}$ (16 by 14 and 20 by 14) | −1.1336295714684 | $-2\times10^{-12}$ | $10^{-13}$ |
| LiH, 3.015 bohr | −7.9873522372174 | $4\times10^{-11}$ (30 by 20 with $\alpha=2.4$) | −7.9873522372328 | $-1.2\times10^{-11}$ | $-1.5\times10^{-11}$ |

- The reviewer (Pi, GPT 6.3 Astra) solved He and H2 before with a program of its own, also with a weak Poisson equation; they agree with route 1 within $7\times10^{-12}$ and $3\times10^{-13}$ hartree.
- The first route 2 had too few Gauss nodes: 64 for 64 radial functions did not make the stiffness exact, and 77 for 80 made its part with $l=0$ rank deficient, which was first taken for a limit of binary64. The table has the [exact orders](../../derivations/gausslet/gausslet-rhf.md#grh-eq-114); 8 more nodes change nothing in 13 decimals (Be and LiH, smaller sizes only).
- The repulsion of $a^2-b^2$, 1s densities with exponents 1 and 2.7 at the two foci, agrees with closed forms within $10^{-13}$ hartree for all four values of $R$.
- *An error on the way.* The first program dropped the potential beyond the last node for $l\ge1$. The energy of LiH was then too high by 0.08 mEh and still agreed in ten digits between sizes, because these runs had the same outer end. Another decay constant, which moves the end, showed it. Hence the warning at [`GRH-EQ-113`](../../derivations/gausslet/gausslet-rhf.md#grh-eq-113), and the plan varies **every** parameter of the reference and compares integrals with closed forms.

**Gaussian Hartree–Fock** with `mahoqc-scf` and the sets of the [plan](../../verification/gausslet-rhf.md#gaussian), which has the differences from $E_{\rm ref}$: −2.861679958 (He), −14.573022141 (Be), −1.133624816 (H2) and −7.987344687 hartree (LiH, 26 s and 1.4 GB). 146 functions for H2 come down to 0.0016 mEh above $E_{\rm ref}$ and need 3.6 GB.
For Be the residual stayed at $1.3\times10^{-10}$ hartree, above the default threshold, because the steep functions make large elements. With $10^{-7}$ all cases converge.

**H control.** One electron at $\gamma=0.28$: error 0.0079 mEh, as in G2. $Jc$ and $Kc$ were equal in every bit, $(cc|cc)_{\rm d}=0.6249868$ hartree.

<a id="steps-pilot"></a>
**Finer preparation of the integrals**, by the judge. Another goal changes halo, windows, cuts and, with binary128, the arithmetic and the line together with the steps: a [joint row](../../verification/gausslet-rhf.md#steps) of the plan. He, $\gamma=0.28$, 95 terms, 10 processes, the arrays rounded once to binary64:

| Preparation | Nodes for each site; step in the scaled distance | Halo; window | Time in all, s |
| --- | --- | --- | --- |
| Production, binary64, goal $2^{-40}$ | 12; 0.35 | 39; 18 | 19 |
| Binary128, $2^{-68}$ | 14; 0.305, for 28 terms of $I$ and 20 of $P$ half of it | 64; 25 | 2900 |

The energy changes by $-2.5\times10^{-13}$ hartree, less than the estimated rounding of the solution; the cause was not isolated. A third preparation between the two, with the halo of the second (1400 s), split this into $-2.3$ and $-0.2\times10^{-13}$, both joint changes again, and was dropped. A long axis of LiH takes about 90 s for each term with $2^{-68}$.
*Line.* The binary128 line cannot be read as a line of binary64 as a whole; its table of fine overlaps is refused. Its amplitudes in the binary64 line are accepted: halo, windows and steps stay the same, and the energy of He does not change in any digit.

<a id="open-questions"></a>
## Open questions

- Nuclei off the sites and molecules off the axes: still no energy. G3 does not need them; G4 will meet them.
- Is [GRH-AS-001](../../derivations/gausslet/gausslet-rhf.md#grh-as-001) true for other maps, for instance with a wide spacing? Tested only where it is used.
- Another, lower closed-shell determinant is excluded neither by $\lambda_1>0$ nor by several starts.
- Is $\mathcal H$ of the diagonal rule close enough to that of the complete interaction for the relaxation? Assumed with a factor of 2, tested on a small set only.
- The difference between the finer sum and $1/r$, and the change of the error of the rule with the sum, are estimated and not measured. The lower UHF energy of Be in [White and Lindsey (2023)](../../references/bibliography.md#white-lindsey-2023), p. 234112-10, is a different method and no contradiction.
- How the number of updates grows with $n_o$ is not known beyond two orbitals.
- Whether $\gamma=0.28$ or a smaller core for Be becomes a default is an owner decision after G3.

<a id="owner-decisions"></a>
## Owner decisions of 2026-12-28

The owner accepted the documents with these nine decisions, all as recommended.

1. The module `gausslet_scf` in layer 3, which depends on `gausslet_product` **and** `scf` ([design](../../design/gausslet-rhf.md#module)).
2. The method of the growing trial space, whose result has a small computed residual and is no proved minimum ([design](../../design/gausslet-rhf.md#solver)).
3. Own references by two routes decide the share of the basis; published numbers are a further check ([plan](../../verification/gausslet-rhf.md#references)).
4. The basis share is the **sum** of [`GRH-EQ-011`](../../formulation/gausslet/gausslet-rhf.md#grh-eq-011), with margin and spacing added to a measured error that contains them, as for one electron in G2.
5. No default for the threshold; tests use $10^{-6}$ hartree. Full systems in binary64 only.
6. Stability ($\lambda_1$) and relaxation are test code.
7. **One joint row for the finer integrals.** Their steps cannot be refined alone through the interface of G1. The owner approved a departure from the frozen rule "one at a time" for this row: the net change with a [finer preparation](../../verification/gausslet-rhf.md#steps), about 8 hours of processor time. "Rest" therefore means: small when all of this is refined together; cancellation inside is possible. Not taken: a test evaluator that changes only the steps, which is new code with its own verification, and leaving "rest" unresolved.
8. Exit criteria 6 and 8 as for G0 to G2: registered checks in place of regression cases, no manual page, because G3 has no executable.
9. The relaxation enters the diagonal share as an estimate, not as a bound, with the limit of 0.04 mEh above which work stops ([plan](../../verification/gausslet-rhf.md#relaxation)).

**Part A**, the same day, all as recommended:

1. The fields for the rounding are withheld by the stricter [rule](../../design/gausslet-rhf.md#rounding): loss by underflow compared with the energy and the residual, and no field for nuclei nearer than the limit of the arithmetic.
2. The small sets D1 and D2 do not run with MPFR-256 and sanitizers together, as in part B of G2.
3. In binary64 the tests of D1 and D2 are `long` in Debug builds and default in Release.

**Part B, start S3 of Be**, the same day, 18:15 JST, before the runs of the new list:

- For Be the start S3 is a fixed list of five disturbed starts, the draws 5, 6, 7, 8 and 9 of the existing scheme, with the same functions and the same five at both $\gamma$. All are run, always. Each that converges takes part in the choice; one that stalls is recorded and has no further effect; if none converges, or if one ends in any other way, the energy is unresolved. The draws 0 to 4 stay as evidence and take no part. All other starts keep the accepted plan. The rules in full are in the [plan](../../verification/gausslet-rhf.md#be-list).
- *Reason.* S3 looks for solutions that the s functions do not reach. For Be the solver often [stalls](../../verification/gausslet-rhf.md#be-2p) near 1s²2p², where the small problem ends at a saddle point; one draw then decides by chance whether the energy exists. A rule made after the outcome of the draws is known, as in the first version of part B, proves nothing, hence new draws and rules fixed before.
- *Reservation.* Draw 5 at $\gamma=0.35$ had been run by the implementer before the decision and not reported ([plan](../../verification/gausslet-rhf.md#be-list)). The owner did not know this when deciding, was told after the runs, and confirmed the list with this knowledge the same day.

**Part B, accepted with its commit**, the same day, all as recommended:

1. `closed_shell_sizes` takes the molecule and the line as further arguments ([design](../../design/gausslet-rhf.md#implementation-b)).
2. The four systems do not run with sanitizers; the small sets do, and He in full size with few terms.
3. In binary32 the test of D2 against the dense program is `long` in Debug builds, as already in binary64.

<a id="decisions-c"></a>
**Part C, accepted with its commit** on 2026-12-29, all as recommended:

1. Gaussian LiH does not run with sanitizers: it needs more than 2.0 GiB there, above the admission of 1.5 GiB, and cannot be divided. It runs in Release.
2. The error of route 1 is estimated from runs with each parameter changed in both directions and from two runs with all parameters changed together.
3. The kinetic energies of H2 and LiH are reported without a limit.
4. $E_{\rm ref}$ of Be stays the value of route 1.

**Decided the same day for finished parts:**

5. The rule of the solver for a rising energy takes the rounding of the energy into account. The reason is a failure in CI in binary32, where the rounding depends on the kernel of the linear algebra library.
6. The provenance of G2 and G3 names the sessions without a record that all [required documents](../../../AGENTS.md) were read in full. A later session that has read them compares the finished parts with them.
7. The CI job with all scalar types gets a limit of four hours in place of three.
8. The history of the solver keeps its field `noise`, the estimate of the rounding of the energy in each row.
9. The energy threshold of [`scf`](../../design/scf.md) does not know the size of the energy either. That is a matter for the main line and is not changed here.

<a id="decisions-d"></a>
**Part D, accepted with its commit** on 2026-12-29, all as recommended:

1. The [plan](../../verification/gausslet-rhf.md#parts) asks part D for verdicts and forms no share before part E. Part D gives the error, its uncertainty, the relaxation and the class of each value; the sum, its gate and the test of the farther weights against the gate belong to E. The plan gets a dated note when E starts.
2. The sums were formed and told to the owner on 2026-12-29, before E. So this row is not blind in E. That is accepted and [recorded](../../verification/gausslet-rhf.md#d-share).
3. Part D runs the starts of part B once more, with records that say what they belong to. For E the checker of part B writes this itself.
4. The tests of G2 that a total needs keep the limits accepted in G2, 30 minutes and 2 GiB.
5. The probe of G2 reads outside an array for a set with one site on $x$ and several functions. It is corrected, together with marks for the sizes of two more pieces, at the next change of that file, because every change makes its 104 measurements void.
6. The division into 180 tests and the added checks, some with limits set after numbers had been seen, are accepted.

<a id="decisions-qa"></a>
**Part E: rules for the checks**, decided by the owner on 2026-12-29 while part E ran, for the gausslet line:

1. Computation and judgement are separate. A record of a long run is bound to the computing program, its inputs and settings, not to the checker. If these are unchanged, only the judgement is repeated.
2. One review and one fix run for each part. A second look only for findings on a computed result or the library, and only these are major.
3. About 20 mutations for each part, those that could hide a wrong result. No test of the list of tests. Records are protected against mix-ups, not against forgery.
4. During a part tests run in GCC Release only; once on the final code there and with sanitizers. The builds with binary32 and 64 only are left to the CI.
5. At the closure the long tests that the CI cannot run are run locally; the CI does the rest. One exit review.
6. Records are short: what was computed, by which rules, results, limits, what is not covered.

From G4 on:

7. Small cases first, then review and fix run, then the long runs once with reviewed code, then the judgement. Before the review only a pilot of the cost.
8. A part that changes a library or a program gets all of this; one that only measures needs an independent method, one review and a few mutations; one with documents only the automatic checks and a reading.
9. Library code is tested in all four scalar types on the same small cases, with errors that follow the precision. Differences between compilers get no test of their own.
