# M9 working notes: CCSD and CCSD(T)

Non-normative; proposed, reviewed, judged, revised and rechecked on 2026-12-24 by AI agents; accepted by the owner on 2026-12-24. Documentation only.
Follow the [derivation](../../derivations/cc/cc.md),
[formulation](../../formulation/cc/cc.md), [design](../../design/cc.md) and
[verification plan](../../verification/cc.md).

<a id="scope"></a>
## Scope

Owner decisions of 2026-12-24 (binding):

1. **References.** RHF, UHF and ROHF. ROHF means ROHF orbitals with
   spin-orbital amplitudes; a spin-adapted open-shell theory is out of scope.
2. **Frozen core.** As in MP2: one integer, default 0, whole symmetry copies,
   a resolved gap at the cut, no frozen virtual orbitals. For ROHF, decided later the same day: the
   semicanonical step comes **before** the freezing. For each spin its physical Fock matrix is diagonalized over the full
   occupied and the full virtual space, and the lowest occupied semicanonical orbitals of that spin are frozen, as M6 does for
   UHF. The frozen spatial orbitals of the two spins may differ. This replaces the earlier rule, a common core
   of ROHF orbitals frozen before the step. RHF and UHF do not change.
3. **Formulations.** Two: spin orbitals, stored in spin blocks, and a separate
   closed-shell form. RHF uses the closed-shell form by default and can be run
   with the other one on request.
4. **Interface.** New module `cc`, new executable `mahoqc-cc`.
5. **Integrals.** Contractions are requested through an interface that other
   integral representations can implement (density fitting, Gausslet integrals).
   M9 implements only the conventional AO tensor.
6. **Size.** No orbital limit, only a memory limit; no disk. Amplitudes are
   not stored in symmetry blocks.
7. **Version text.** Every executable gets `--version`.
8. **Portability.** macOS and Windows (GCC, MinGW-w64) follow M9: no new
   system-specific calls, no assumption that `long` has 64 bits, binary128
   functions only through `core`.
9. **Sources.** MEST was available initially; the owner supplied the original
   papers later the same day, and they were [compared](#papers) with the draft.

Earlier owner requirements of 2026-12-17 that apply here: no obligation to store
integrals with three or four virtual indices; the residual is separate from the
solver; its terms can be differentiated for a later EOM-CC; a small independent
determinant verifier; nothing that prevents complex orbitals, with
conjugations written; ordinary Gaussian bases first. The [design](../../design/cc.md#requirements)
says where each is met.

The [roadmap](../../../ROADMAP.md) places density matrices, the Lambda equations
and gradients in M11, methods beyond CCSD(T) in M19 and EOM-CC in M20.

<a id="sources-consulted"></a>
## Sources consulted

Read by the AI implementer on 2026-12-24 from a local copy, unless marked otherwise. Equations were read on page images, because the
text extraction loses them. Page numbers are the printed ones; external
equation numbers belong to the source.

[MEST](../../references/bibliography.md#helgaker-jorgensen-olsen-mest), same printing as earlier milestones:

- Chapter 5, pp. 168 and 189, tables 5.5 and 5.11: energies of water in the
  cc-pVDZ basis.
- Section 13.2, pp. 654, 655, 659 and 661–662, (13.2.5)–(13.2.10), (13.2.26)–(13.2.28),
  (13.2.36)–(13.2.42): cluster operator, projected equations, equivalence of the linked and
  unlinked forms, amplitude equations of degree at most four.
- Section 13.3, from p. 665: separability of the energy.
- Section 13.4, pp. 672–673, (13.4.8)–(13.4.13) and table 13.2: quasi-Newton step
  and DIIS, converged CCSD energies of water. (13.4.5)–(13.4.7) are printed on p. 671, which is among the pages of the second reading below.
- Section 13.7, pp. 687–698, (13.7.20)–(13.7.40), (13.7.46)–(13.7.60), (13.7.69)–(13.7.109):
  dressing by the singles, projection basis, closed-shell singles and
  doubles, the ladder from AO integrals.
- Section 13.9, from p. 704: high-spin open-shell theory; spin contamination and cost of the
  spin-unrestricted form.
- Section 14.6.3, pp. 793–795, (14.6.49)–(14.6.64); also figure 14.10 in Section 14.6.4: the triples
  correction and its closed-shell form.
- Read by the AI fixer in the revision, page images: Section 14.4.4, pp. 766–769, (14.4.53)–(14.4.83), closed-shell energies to fourth order with
  their singles, doubles, triples and quadruples parts; Sections 14.6.1–14.6.4, pp. 783–796, (14.6.1)–(14.6.64) and tables 14.5–14.7,
  orders of the coupled-cluster hierarchy, iterative and noniterative triples. This was a reading for the order arguments and the closed-shell
  triples.
- Second reading by a separate AI reader (Pi, GPT 6.3 Astra) on page images, later on 2026-12-24: pp. 166, 168 and 189; Section 13.2, pp. 654–665; Section 13.4, pp. 670–674;
  Section 13.7, pp. 685–698; Section 13.9, pp. 704–711; Section 14.4.4, pp. 766–769; Sections 14.6.1–14.6.3, pp. 784–795, and figure 14.10. Not every
  intermediate step was derived again. The page numbers above are corrected from it.
- Not read by anyone for M9: Sections 14.4.1–14.4.3. The M9 equations do not rest on them.

<a id="papers"></a>
**Original papers.** They became available on 2026-12-24, after the derivation. The second reader compared them with the documents on page images, separately
from the determinant checks. The AI fixer then opened the pages marked "fixer".

| Paper | Second reader | Fixer |
| --- | --- | --- |
| [Purvis and Bartlett (1982)](../../references/bibliography.md#purvis-bartlett-1982) | pp. 1910–1914; the examples in the text of pp. 1915–1917; reference 27. The program listing (table IV) was not read | pp. 1910–1914 |
| [Raghavachari et al. (1989)](../../references/bibliography.md#raghavachari-1989) | pp. 479–483 | pp. 480–483 |
| [Watts, Gauss and Bartlett (1993)](../../references/bibliography.md#watts-1993) | pp. 8718–8722, 8724–8730 and 8732 | pp. 8719–8722, 8724–8727 and 8729 |
| [Koch et al. (1996)](../../references/bibliography.md#koch-1996) | pp. 4157–4162 | pp. 4158–4162 |
| [Stanton et al. (1991)](../../references/bibliography.md#stanton-1991) | pp. 4335–4336, 4341–4342; note 41 on p. 4345 | pp. 4335, 4336 and 4342 |
| [Scuseria, Janssen and Schaefer (1988)](../../references/bibliography.md#scuseria-1988) | pp. 7383–7387 | pp. 7383–7384 |
| [Rittby and Bartlett (1988)](../../references/bibliography.md#rittby-1988) | pp. 3033–3036 | pp. 3034–3035 |
| [Scuseria, Lee and Schaefer (1986)](../../references/bibliography.md#scuseria-1986) | pp. 236–239 | pp. 236, 237 and 239 |
| [Rendell, Lee and Komornicki (1991)](../../references/bibliography.md#rendell-1991) | pp. 462–468; references on p. 470 | pp. 463–465 |
| [Lee and Taylor (1989)](../../references/bibliography.md#lee-taylor-1989) | pp. 199–207 | pp. 199, 200, 202, 203 and 205 |
| [Jayatilaka and Lee (1993)](../../references/bibliography.md#jayatilaka-1993) | not read | pp. 9737–9739 |
| [Bauschlicher and Taylor (1986)](../../references/bibliography.md#bauschlicher-taylor-1986) | not read | pp. 6510–6511 |

The last eight were supplied after the first four, on the same day. The second reader compared six of them in a further reading of page images. This source comparison is separate from the determinant tests and from any numerical reproduction.

The derivation stays independent of them. The complete spin blocks, the complex forms, the folded operator, the norm of the convergence test and the
ladder with four projections are MahoQC choices and are not attributed to these papers.

<a id="t1-notes"></a>
**The $\mathcal T_1$ diagnostic.** We use Lee and Taylor (1), p. 200, with the spatial closed-shell singles and the actual number of correlated electrons: [`CC-EQ-036`](../../formulation/cc/cc.md#cc-eq-036). Two conventions are ours.

- *Each spatial amplitude is counted once.* Lee and Taylor print the norm without components and speak of the singles vector of the closed-shell wave function; one coefficient per spatial excitation, as in Scuseria, Janssen and Schaefer (4)–(6), is our reading of it.
  The papers in which the diagnostic was first proposed have not been read.
- *All correlated electrons are counted.* Their calculations correlate valence electrons only, and they leave open what to count if the core is correlated (p. 202). An all-electron value is therefore not calibrated by their study.

They used RHF orbitals. Separate rotations inside the active occupied and the virtual space leave the value unchanged. A value above 0.02 was an empirical warning about single-reference results of high accuracy in their study, not a pass/fail test; M9 issues no warning or error from this number.
Jayatilaka and Lee (50), p. 9739, define an open-shell diagnostic for the amplitudes of their own symmetric spin-orbital theory, without the spin-flip singles; it does not carry over to our ROHF amplitudes, because its form (51) for ordinary amplitudes rests on relations that they call approximate for their model and
adds alpha and beta amplitudes of common spatial orbitals, which the semicanonical step no longer provides. M9 reports null for UHF and ROHF.

<a id="comparison"></a>
## Comparison with MEST

MEST: $i,j,k,l$ occupied and $a,b,c,d$ virtual orbitals as here;
$g_{pqrs}=(pq|rs)$; $t_{ij}^{ab}$ belongs to $\tfrac12\sum t_{ij}^{ab}E_{ai}E_{bj}$, which is our
$t_{ij}^{ab}=t_{ij}^{ab,\alpha\beta}$; $L_{pqrs}=2g_{pqrs}-g_{psrq}=\bar L_{pqrs}$; ${}^{\mathrm I}\tilde F$ is
$\tilde F$; $P_{ij}^{ab}$ adds the term with both pairs exchanged. All of MEST here is for real orbitals.

| MEST | MahoQC | Result |
| --- | --- | --- |
| (13.7.26)–(13.7.34), matrices $x$, $y$ | [`CC-EQ-004`](../../formulation/cc/cc.md#cc-eq-004), [`CC-EQ-005`](../../formulation/cc/cc.md#cc-eq-005) | Agrees; $x$ transforms creation and $y$ annihilation indices. The complex form is ours |
| (13.7.39), (13.7.40) | Unchanged $(kc\vert ld)$ and $h_{kc}$ in [`CC-EQ-005`](../../formulation/cc/cc.md#cc-eq-005) | Agrees |
| (13.7.80)–(13.7.84) | [`CC-EQ-019`](../../formulation/cc/cc.md#cc-eq-019) | Agrees term by term; $u$ is the same |
| (13.7.100)–(13.7.105) | [`CC-EQ-020`](../../formulation/cc/cc.md#cc-eq-020), [`CC-EQ-021`](../../formulation/cc/cc.md#cc-eq-021) | Agrees term by term. $\Lambda_{ij}^{ab}+\Lambda_{ji}^{ba}$ is $P_{ij}^{ab}$ of C2, D2 and E2 |
| (13.7.106)–(13.7.109) | [`CC-EQ-035`](../../formulation/cc/cc.md#cc-eq-035) | The projection on $ab$ agrees. MEST adds $(ai\vert bj)^{\sim}$ to the same contraction; the other three projections are ours, MEST only says that other terms can be treated in a similar way |
| (13.4.10)–(13.4.13) | [`CC-EQ-023`](../../formulation/cc/cc.md#cc-eq-023) | Same quasi-Newton step, and the scaled one of the two error vectors named there. The scalar product [`CC-EQ-022`](../../formulation/cc/cc.md#cc-eq-022) is ours |
| (14.6.58)–(14.6.60) | [`CC-EQ-033`](../../formulation/cc/cc.md#cc-eq-033), first line | $w=-\Delta\,{}^{\ast}t$ with $\Delta$ of MEST virtual minus occupied, that is, our $w$ divided by our denominator is their amplitude |
| (14.6.6)–(14.6.9), ranks allowed in each commutator | Rank arguments before [`CC-EQ-110`](../../derivations/cc/cc.md#cc-eq-110) and [`CC-EQ-121`](../../derivations/cc/cc.md#cc-eq-121) | Agrees: for the triples projection the linear term needs a cluster operator of rank two or more, for quadruples of rank three or more, or two doubles. MEST assumes a Brillouin reference; the parts with $\hat F_{\mathrm{ov}}$ and $\hat F_{\mathrm{vo}}$ are ours |
| (14.4.65)–(14.4.68), parts $S,D,T,Q$ of the fourth-order energy | Orders in [`CC-EQ-111`](../../derivations/cc/cc.md#cc-eq-111) | $\hat\Phi$ there is the fluctuation potential, for a canonical reference our $\hat H_1$. $T$ (14.4.71) is the first term of [`CC-EQ-111`](../../derivations/cc/cc.md#cc-eq-111) with first-order doubles. $Q$ is a product of doubles and is contained in CCSD; it is not the connected $\hat T_4$ |
| (14.4.59), (14.4.81) | [`CC-EQ-034`](../../formulation/cc/cc.md#cc-eq-034) | $\tilde t$ is a weighted multiplier there, not a dressed quantity. (14.4.81) has the form of (14.6.64) with second-order triples |
| (14.6.61)–(14.6.64) | [`CC-EQ-034`](../../formulation/cc/cc.md#cc-eq-034) | Same energy for $f_{ai}=0$, checked exactly. We derived $r$ by spin summation; for $f_{ai}=0$ it also follows from Rendell, Lee and Komornicki ([below](#paper-comparison)). The Fock terms in $z$ do not come from that paper |

Values used for comparison, in hartree: CCSD/cc-pVDZ of water at $R_{\mathrm{ref}}=1.84345\,a_0$ and $2R_{\mathrm{ref}}$ with 110.565°,
all electrons correlated, $-76.238116$ and $-75.929633$ (p. 673). For CCSD(T) MEST gives a figure
only; no digits are taken from it.

<a id="paper-comparison"></a>
## Comparison with the original papers

The result: the coefficients and index orders of M9 stay as derived. For real orbitals and all electrons correlated, the ROHF method is the generalized CCSD(T) of Watts,
Gauss and Bartlett, compared as operators and as an energy. The order of semicanonical step and freezing is theirs too (last table). External equation numbers belong to each paper.

**Purvis and Bartlett.** Their lower-case labels are spin orbitals, our $I,J,A,B$; sums are over ordered pairs, ours unrestricted with $\tfrac14$ or $\tfrac12$.

| Paper | MahoQC | Result |
| --- | --- | --- |
| (3), (4), (9) | [`CC-EQ-002`](../../formulation/cc/cc.md#cc-eq-002) | Same operators; the different order of the operators in the doubles costs no sign |
| (11)–(14) | [`CC-EQ-003`](../../formulation/cc/cc.md#cc-eq-003) | Unlinked projections; same solutions as the linked form, different residual vectors away from them |
| (15) | [`CC-EQ-011`](../../formulation/cc/cc.md#cc-eq-011) | Same energy, $f_{IA}t_I^A$ included |
| Tables I–III | [`CC-EQ-008`](../../formulation/cc/cc.md#cc-eq-008)–[`CC-EQ-010`](../../formulation/cc/cc.md#cc-eq-010) | The classes of contractions agree. The intermediates are arranged differently and do not correspond one by one; this was a reading, not a machine check |
| (17)–(19) | [`CC-EQ-023`](../../formulation/cc/cc.md#cc-eq-023) | Same diagonal step, shown there for the singles |

**Raghavachari et al.** Canonical Hartree–Fock reference; $a$ are converged amplitudes, $s,t,u$ run over substitutions, $E_0-E_t$ is our $\Delta$.

| Paper | MahoQC | Result |
| --- | --- | --- |
| (8)–(10) | [`CC-EQ-003`](../../formulation/cc/cc.md#cc-eq-003) | Same projections, unlinked |
| (14) | [`CC-EQ-029`](../../formulation/cc/cc.md#cc-eq-029), [`CC-EQ-112`](../../derivations/cc/cc.md#cc-eq-112) | Agrees for $f_{IA}=0$: singles and doubles on the left, doubles on the right, the singles with factor one |
| Table 1 | [`CC-EQ-111`](../../derivations/cc/cc.md#cc-eq-111) | Consistent: complete to fourth order; some fifth-order terms are absent or partial |

**Watts, Gauss and Bartlett.** Real spin orbitals, the physical spin Fock matrix as here. Their $W_N$ is our $\hat V$, **not** our numerator $W$.

| Paper | MahoQC | Result |
| --- | --- | --- |
| (3)–(7) | [`CC-EQ-023`](../../formulation/cc/cc.md#cc-eq-023), [`CC-EQ-028`](../../formulation/cc/cc.md#cc-eq-028), [`CC-EQ-029`](../../formulation/cc/cc.md#cc-eq-029) | Same sign of the denominators, same permutation operators |
| Semicanonical orbitals, p. 8720 | [`CC-EQ-027`](../../formulation/cc/cc.md#cc-eq-027) | Same prescription for a fixed space: occupied and virtual blocks of each spin, the occupied–virtual block kept |
| (55), (63) | [`CC-EQ-026`](../../formulation/cc/cc.md#cc-eq-026), [`CC-EQ-027`](../../formulation/cc/cc.md#cc-eq-027) | Same three conditions and the same mixing of the classes |
| (24) | [`CC-EQ-029`](../../formulation/cc/cc.md#cc-eq-029), [`CC-EQ-111`](../../derivations/cc/cc.md#cc-eq-111) | Their three terms are our connected, singles and Fock terms, the last with the factor $\tfrac14$ of the contraction with $t_{JK}^{BC}$ |
| (25)–(27) | [`CC-EQ-028`](../../formulation/cc/cc.md#cc-eq-028), [`CC-EQ-029`](../../formulation/cc/cc.md#cc-eq-029) | $W$ and $U$ over $\Delta$, same energy. The hole term as printed differs in sign, see the [derivation](../../derivations/cc/cc.md#cc-eq-110) |
| (28), (29) | [`CC-EQ-030`](../../formulation/cc/cc.md#cc-eq-030) | Same energy, different unknown: they solve for the sum of both sources and contract with the connected one, we solve for the connected one |

**Koch et al.** Spatial orbitals; their projections are twice ours for singles and doubles, the amplitudes are the same. A hat on their integrals is our tilde.

| Paper | MahoQC | Result |
| --- | --- | --- |
| (9)–(17) | [`CC-EQ-004`](../../formulation/cc/cc.md#cc-eq-004)–[`CC-EQ-006`](../../formulation/cc/cc.md#cc-eq-006) | $\Lambda^{\mathrm p}$ is $X$, $\Lambda^{\mathrm h}$ is $Y$ |
| (18)–(22), (24)–(27) | [`CC-EQ-020`](../../formulation/cc/cc.md#cc-eq-020), [`CC-EQ-021`](../../formulation/cc/cc.md#cc-eq-021) | Agrees after division by two |
| (23) | [`CC-EQ-020`](../../formulation/cc/cc.md#cc-eq-020), [`CC-EQ-021`](../../formulation/cc/cc.md#cc-eq-021) | The D term as printed differs in an index order and a sign, see the [derivation](../../derivations/cc/cc.md#cc-eq-107) |
| (28)–(32) | [`CC-EQ-019`](../../formulation/cc/cc.md#cc-eq-019) | Agrees after division by two |
| (35), (38), (39), (43) | [`CC-EQ-035`](../../formulation/cc/cc.md#cc-eq-035) | Same contraction for the projection on two virtual orbitals. The other projections in this form and the spin blocks are ours |

**Stanton et al.** Real spin orbitals.

| Paper | MahoQC | Result |
| --- | --- | --- |
| (1)–(13) | [`CC-EQ-008`](../../formulation/cc/cc.md#cc-eq-008)–[`CC-EQ-011`](../../formulation/cc/cc.md#cc-eq-011), [`CC-EQ-023`](../../formulation/cc/cc.md#cc-eq-023) | Same residuals after subtracting amplitude times denominator from each right-hand side. The two quarter contributions inside the ladders combine on the occupied side (Appendix, p. 4342); the particle–hole intermediate already contains the half doubles contraction |
| (14), (15) | none | Direct-product decomposition by spatial symmetry: background only, M9 does not block contractions |

**Scuseria, Janssen and Schaefer.** Spatial orbitals; $u,v$ and $\beta,\gamma$ are their free occupied and virtual labels.

| Paper | MahoQC | Result |
| --- | --- | --- |
| (4)–(6), (18), (19), (23)–(26) | [`CC-EQ-002`](../../formulation/cc/cc.md#cc-eq-002), [`CC-EQ-018`](../../formulation/cc/cc.md#cc-eq-018)–[`CC-EQ-020`](../../formulation/cc/cc.md#cc-eq-020) | Same spatial amplitudes, single-spin and opposite-spin projections and correlation energy. Their capital $T$ in (25) halves only the connected double |
| Tables I, II | [`CC-EQ-019`](../../formulation/cc/cc.md#cc-eq-019)–[`CC-EQ-021`](../../formulation/cc/cc.md#cc-eq-021) | Agrees; $k$ and $2j-k$ are our $\mathcal C$ and $\mathcal D$ after relabelling |

**Rittby and Bartlett.** Spin-orbital amplitudes on a determinant of pure spin.

| Paper | MahoQC | Result |
| --- | --- | --- |
| (4)–(6) | [`CC-EQ-002`](../../formulation/cc/cc.md#cc-eq-002), [`CC-EQ-003`](../../formulation/cc/cc.md#cc-eq-003) | For a fixed ROHF determinant and correlated space M9 solves these equations, with the off-diagonal spin Fock terms including the occupied–virtual coupling |
| (7), (8) | [`CC-EQ-007`](../../formulation/cc/cc.md#cc-eq-007) | The spin projection acts after the amplitudes are found and leaves the energy, a projection on the reference, unchanged. The amplitudes are not spin-adapted and the CCSD ket need not have pure total spin |

They print neither the block conditions [`CC-EQ-026`](../../formulation/cc/cc.md#cc-eq-026) nor a semicanonical step; for these see Watts, Gauss and Bartlett.

**Scuseria, Lee and Schaefer.** Closed-shell CCSD with DIIS.

| Paper | MahoQC | Result |
| --- | --- | --- |
| Section 2 | [`CC-EQ-023`](../../formulation/cc/cc.md#cc-eq-023), [solver](../../design/cc.md#solver) | Same single vector of singles and doubles and same error, the change made by an ordinary iteration. The pairing of a corrected vector with its own step follows MEST. Metric, start, history and stopping tests are ours |

**Rendell, Lee and Komornicki.** Canonical RHF.

| Paper | MahoQC | Result |
| --- | --- | --- |
| (4)–(10) | [`CC-EQ-033`](../../formulation/cc/cc.md#cc-eq-033) | Their $W$ is our $w$, their $V$ our $w+z$ with the three singles terms only |
| (3), (13)–(18) | [`CC-EQ-034`](../../formulation/cc/cc.md#cc-eq-034), [`CC-EQ-114`](../../derivations/cc/cc.md#cc-eq-114) | Same energy after relabelling under the sum. They order both triples, we order only the holes |

**Frozen core with ROHF.**

| | Order of the steps |
| --- | --- |
| Watts, Gauss and Bartlett, Section V, p. 8726 | Semicanonical orbitals from the **full** occupied space; the core is taken from them |
| MahoQC | The same: the step over the full occupied and the full virtual space of each spin, then the lowest orbitals of each spin are frozen (owner decision) |

Programs differ in this point. The reasons for the order are that the authors report it for their own ROHF calculations and that MahoQC wants one rule for UHF and ROHF; the paper does not require it. The paper adds that ROHF orbitals are arbitrary inside their classes and that this step defines the core precisely.
Freezing a common core first gives other core spaces and thus other energies in general. Without a frozen core there is no difference.

<a id="decisions"></a>
## Decisions on the open points

Accepted with the documents; reasons are in the [design](../../design/cc.md) and the [derivation](../../derivations/cc/cc.md).

| Point | Decision |
| --- | --- |
| Working equations | Dressed integrals; the spin-orbital form as the root, spin blocks and closed shell as exact reductions of it |
| Triples for ROHF | Semicanonical orbitals per spin, $f_{ai}$ term always included. Leaving it out changes the error from fifth to fourth order ([`CC-EQ-111`](../../derivations/cc/cc.md#cc-eq-111)) |
| Order of freezing and semicanonical step | Step first, over the full spaces, then freeze for each spin (owner decision, [comparison](#paper-comparison)). The two cores may differ, as for UHF; [`CC-EQ-025`](../../formulation/cc/cc.md#cc-eq-025) covers this, with one folded matrix per spin |
| ROHF reference check | The three conditions [`CC-EQ-026`](../../formulation/cc/cc.md#cc-eq-026) with the spin Fock matrices, in the ROHF orbitals before the step. Gaps and cut are judged for each spin with the semicanonical energies that order them and with the defect of the spin Fock matrix after the step; the Roothaan operator is not used |
| Semicanonical step with symmetry | Across all copies of a species, not copy by copy: equivalent copies are coupled in general |
| Norm | That of the unique spin-orbital amplitudes for both formulations, so that they apply the same test to corresponding amplitudes; rounding can change the stopping iteration |
| Start | $t=0$; the first step gives first-order amplitudes. Same path for all references |
| Energy | Evaluated as a correlation energy, not as a difference of totals |
| $\mathcal T_1$ diagnostic | Reported for RHF references, null otherwise ([reasons](#t1-notes)), [`CC-EQ-036`](../../formulation/cc/cc.md#cc-eq-036). The unnormalized norm of the singles is reported under its own name |
| Forbidden amplitudes | Not set to zero; their norm is measured, reported and limited |
| Underflow | Local lost products tolerated in the residual; scaled norms, separate exponents in the triples energy and an explicit refusal where a loss could matter |
| Convergence | Residual and energy change together, provisional; a stopping rule, not a statement on accuracy |
| Amplitude files | None in M9 |

<a id="scratch-checks"></a>
## Scratch checks

Outside the repository; drafting evidence only, not verification evidence. Exact arithmetic on random integers
with fixed seeds, operators applied to determinants. Unless stated otherwise the numbers are complex and
$f$ has no zero block.

| Check | Sizes |
| --- | --- |
| Energy and every singles and doubles residual, spin orbitals, arbitrary amplitudes | (occupied, virtual) = (2,3), (3,3), (4,3) |
| All spin blocks against spin orbitals | $(N_{\alpha},N_{\beta};K_{\alpha},K_{\beta})$ = (2,1;4,3), (2,2;4,4), (3,1;5,4), (2,0;4,3), (1,1;1,3), (2,1;4,4), with a spin without electrons and one without virtual orbitals |
| $W$ and the three projections of the triples energy | (3,3), (4,3) |
| Triples in spin blocks, $f_{ia}\ne0$ | (2,1;4,3), (2,2;4,4), (3,2;5,4) |
| Closed-shell CCSD against spin blocks, real | (2,2), (2,3), (3,2), (1,3) orbitals |
| Closed-shell triples with $f_{ia}\ne0$, ordered sum, vanishing $i=j=k$ | (2,2), (2,3), (3,2), (3,3) orbitals |
| Rotation inside the classes, frozen core as folded operator, separated systems, four ladder projections | one case each |
| Dressed Fock matrix from the nonsymmetric density; energy components; norm; relations [`CC-EQ-107`](../../derivations/cc/cc.md#cc-eq-107) and [`CC-EQ-113`](../../derivations/cc/cc.md#cc-eq-113) | one case each |
| Derivatives [`CC-EQ-109`](../../derivations/cc/cc.md#cc-eq-109) | four orbitals, one closed, one open |

Repeated or added in the revision by the AI fixer, with separate scratch programs:

| Check | Sizes |
| --- | --- |
| Ring reduction with $\mathcal M,\mathcal N,\mathcal L$, all three spin blocks, and all 27 entries of the nine-choice table for both mixed blocks; complex integers, dressed-like integrals | $(o_{\alpha},v_{\alpha},o_{\beta},v_{\beta})$ = (3,2,2,3), (2,3,1,2), (3,4,2,2), (2,3,0,4), (4,0,2,3), (2,2,2,2) |
| Closed-shell triples with all three $f$ terms: numerators, spin sum, compact form, weights; reconstruction [`CC-EQ-123`](../../derivations/cc/cc.md#cc-eq-123); real, exact fractions | $(o,v)$ = (2,2), (1,3), (3,2), (2,3), (3,3) |
| [`CC-EQ-118`](../../derivations/cc/cc.md#cc-eq-118) with $x=3$, $y=5$: classes 45, 90, −90, −90, sum −45 | two electrons |
| Ranks on determinants: $[\hat V,\hat T_1]$ up to doubles, $[\hat V,\hat T_2]$ up to triples, a nonzero quadruple from the double commutator | one random model each |
| D term of the closed-shell doubles against determinants: both outer index orders with both inner signs, $t_1=0$ and $t_1\ne0$; only $u_{jk}^{bc}$ with the positive sign agrees | (2,2) orbitals |
| Relative sign of the hole term of $W$ against determinants (program of the first draft, run again) | (3,3) |
| Frozen core with different cores of the two spins (fourth revision): unrelated complex unitary orbitals for alpha and beta, one frozen each, exact complex rationals. Reference energy, active Fock matrix and every active projection of $e^{-\hat T}\hat He^{\hat T}\lvert0\rangle$ up to triples, all orbitals against the folded operator per spin: equal. One folded matrix from the alpha core for both spins: different | five orbitals, $(N_{\alpha},N_{\beta})=(3,2)$, two random models |
| Frozen-core constants (fifth revision): all occupied traces, folded operator with active traces, and $\langle0\vert\hat He^{\hat T_1}\vert0\rangle$ on determinants equal; active traces with the original operator differ. Same for both lines of [`CC-EQ-018`](../../formulation/cc/cc.md#cc-eq-018) with $t_2=0$ | all electrons frozen; one frozen per spin; three sizes |
| Range example of the triples sum in binary32: product $2^{-160}$ lost after division by two maxima, exact quotient sum $-2^{-40}$ | arithmetic only |
| Memory and operation tables, threshold values, stopping example of the [design](../../design/cc.md#solver) | arithmetic only |

Published energies of CH2, by another AI agent (Claude) with a floating-point spin-orbital program and integrals from `mahoqc-ci`; basis, geometry and frozen carbon 1s of Bauschlicher and Taylor. All CCSD and CCSD(T) values of Watts, Gauss and Bartlett, table I, for RHF, UHF and ROHF
come out in every printed digit, apart from the [integer part](../../verification/cc.md#published-ch2) of the singlet values, and so do the SCF energies of the first paper. The fixer read the program and its results but did not run it. For ROHF they were obtained with the order of the steps used in the paper, now that of MahoQC; freezing first gives $-39.044111$ and $-39.045881$,
lower by about $2.5\cdot10^{-5}$ hartree.

What these checks taught:

- With one unique triple the wrong use of diagonal denominators in rotated orbitals is not visible; the test needs several.
- **The order test is blind without $f_{ia}$.** Slopes of the error against full CI, 45 digits, high-spin open shell with
  $f^{\alpha}_{\mathrm{cv}}=-f^{\beta}_{\mathrm{cv}}$:

| Energy | $f_{ia}=0$ | $f_{ia}\propto\lambda$ |
| --- | ---: | ---: |
| CCSD | 4.00 | 4.00 |
| CCSD(T) | 5.00 | 5.00 |
| without the $f_{ai}$ term | 5.00 | 3.98 |
| without the $t_i^a$ term | 5.00 | 3.99 |
| without both | 5.00 | 4.00 |

- A floating-point program written from [`CC-EQ-019`](../../formulation/cc/cc.md#cc-eq-019)–[`CC-EQ-021`](../../formulation/cc/cc.md#cc-eq-021) and [`CC-EQ-033`](../../formulation/cc/cc.md#cc-eq-033)–[`CC-EQ-034`](../../formulation/cc/cc.md#cc-eq-034) reproduces both CCSD values of MEST for water to all six decimals. It gives
  $-0.003085$ and $-0.025852$ hartree for the triples. At $2R_{\mathrm{ref}}$ CCSD(T) lies **below** the full CI energy $-75.951665$ of table 5.5. This is the method, not a
  fault; the executable must not treat it as an error.

<a id="open-questions"></a>
## Questions at the drafting stage

All four were settled on 2026-12-24 by the owner, by the judgement or by the reading of the papers. What is open at the closure of M9 is in the [verification record](../../verification/cc.md#closure-open).

1. **$\mathcal T_1$ diagnostic.** Adopted by the owner after the reading of Lee and Taylor: reported for RHF references only ([conventions](#t1-notes)).
2. **`--version` and standard output.** The text of `--version` is not JSON, while the project rule is that standard output carries JSON only.
   Settled by the owner: a narrow exception for this one option, which runs no calculation. Part F entered it in `AGENTS.md`, the runtime model, the schema
   document and the manual.
3. **ROHF (T).** Settled by the reading: Watts, Gauss and Bartlett, Sections II–III.B, support all three terms of [`CC-EQ-029`](../../formulation/cc/cc.md#cc-eq-029) and the semicanonical prescription for a fixed space.
   The differences in components are in the [comparison](#paper-comparison). The order of the semicanonical step and the freezing is settled by the owner decision above.
4. **Default memory limit.** 512 MiB as in MP2. Keep. It limits the additional payload and is no promise of a system size; examples are in the [design](../../design/cc.md#memory).
