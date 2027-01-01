# M10 working notes: MP2 gradients, and the ROHF second-order energy

Non-normative; proposed on 2026-12-26 by an AI agent, reviewed by a second and corrected after a judgement by a third; accepted by the owner on 2026-12-30. When they were proposed no production code existed; what has been implemented since is in the [roadmap](../../../ROADMAP.md#m10-parts). These notes hold the scope of the milestone and the
sources of part A0, the second-order energy of an ROHF determinant, and from [here](#gradient-sources) on those of the gradient. The gradient sections began with parts A and B in another AI session on 2026-12-26; later additions carry their own dates. All were reviewed and corrected in the same way.
See the [derivation](../../derivations/mp2/mp2.md#rohf), the [formulation](../../formulation/mp2/mp2.md#rohf), the
[design](../../design/mp2.md#rohf-branch), the [verification plan](../../verification/mp2.md#rohf-plan) and the [parts](../../../ROADMAP.md#m10-parts).

<a id="scope"></a>
## Scope: owner decisions of 2026-12-26

1. **Density matrices** of MP2 are energy derivatives: order 1 unrelaxed and relaxed, order 2 on request.
2. **Energy along a path.** Optimization and frequencies compare the energy corrected for the finite SCF residual. The reported MP2 energy stays that of
   `mahoqc-mp2`; the correction is printed beside it.
3. **ROHF is part of M10.** MahoQC had no ROHF second-order energy at that date, so the energy is defined, derived and verified first. This replaces the decision of M6 to defer it and the entry "not planned" of M9.
4. **Stability** of the SCF solution is not promised. The output says that it was not tested. In part A0 this is a warning of `mahoqc-mp2` for ROHF; the later programs give it for every reference.
5. **An exchange of frozen and active orbitals** along a path is an error, in the optimizer and in the frequencies.
6. **Symmetry.** The new steps of M10 are not blocked by symmetry species.
7. **Programs.** New `mahoqc-mp2-gradient`; `method.correlation: "mp2"` in `mahoqc-optimize` and `mahoqc-frequencies`.
8. The [metric step](../../../ROADMAP.md#metric-step) comes before M10.
9. **Definition of the ROHF energy:** ROHF-MBPT(2) of Lauderdale and others, the same number as RMP2 of Knowles and others: semicanonical orbitals of each spin, the singles term, and the frozen core by the
   [rule of M9](../../formulation/cc/cc.md#frozen-core).
10. **Observed negative curvature** of the Hartree–Fock solution during the response calculation: the run goes on with a warning. A system of equations that is not solved to the required accuracy is an error.
11. **Outside evidence for ROHF forces:** differences of PySCF total energies for NH2, CH2 (triplet) and O2 at geometries of low symmetry, all electrons and frozen core, within $10^{-8}$ hartree/bohr for each component. The limit is not widened after a failure.
    Published data of Li3 are additional information without effect on the acceptance.

The ROHF energy is the first part, A0; this is an order of work, of which the owner was told.

**Source independence.** While part A0 was drafted, a page generated from another program was read, and source lines of it were seen in an error message. Both are [disclosed](../../provenance/derivation-map.md#mp2-gradients-m10), with the owner decision on the page, the independent check and the rule for later work.

Out of scope: spin-adapted open-shell theory, other ROHF partitions, scaled spin components, frozen virtual orbitals, density fitting, analytic second derivatives of the MP2 energy.

<a id="rohf-sources"></a>
## Sources read for part A0

Read by the AI drafter on 2026-12-26 on page images, except the last row; the reviewer read the pages again on its own. Printed page numbers, equation numbers of the source. No program listing, table or text was taken over; single printed energies are
quoted for [comparison](../../verification/mp2.md#rohf-published).

| Source | Pages | For |
| --- | --- | --- |
| [Lauderdale et al. (1991)](../../references/bibliography.md#lauderdale-1991) | 21–23, (1)–(11) | Orders of the CC equations with $f_{\mathrm{ov}}\ne0$; (7), (8) the second order |
| [Lauderdale et al. (1992)](../../references/bibliography.md#lauderdale-1992) | 6606–6610, (1)–(34); 6616, 6617, table XII | The same with components; energy of Li3. Table XIV has its harmonic frequencies |
| [Knowles et al. (1991)](../../references/bibliography.md#knowles-1991) | 130–135, (1)–(16), tables 1–4 | Semicanonical spin orbitals and RMP2; energies of NH2 |
| [Amos et al. (1991)](../../references/bibliography.md#amos-1991) | 259, 260, 263, (22)–(35) | ROMP2 and the description of a partition with Roothaan's operator |
| [Gauss, Stanton and Bartlett (1992)](../../references/bibliography.md#gauss-1992) | 7825, (1)–(3) | The second-order equations for any orbitals inside the spaces |
| [Watts, Gauss and Bartlett (1993)](../../references/bibliography.md#watts-1993) | read for [M9](../cc/m9-cc-notes.md#papers), 8726 | Order of semicanonical step and freezing |

Not read: the original papers on the partition with Roothaan's operator, which is known here from Amos et al. only, and the paper in which semicanonical orbitals were introduced. The papers of the table **had** been read before the [derivation](../../derivations/mp2/mp2.md#rohf) was written. It starts from the normal-ordered Hamiltonian and takes no step from them.

<a id="rohf-comparison"></a>
## Comparison

Their lower-case labels are spin orbitals, our $I,J,A,B$; $D$ in the papers of Lauderdale et al. is our denominator, occupied minus virtual.

| Paper | MahoQC | Result |
| --- | --- | --- |
| Lauderdale et al. (1991), (3), (4), text before (7) | [`MP2-EQ-113`](../../derivations/mp2/mp2.md#mp2-eq-113), [`MP2-EQ-009`](../../formulation/mp2/mp2.md#mp2-eq-009) | Same splitting: the whole blocks of $f$ inside the occupied and the virtual space are of order zero, $f_{\mathrm{ov}}$ of order one like the two-electron part. This is what the text says and what (14), (15) of 1992 contain; the sums in (4) run over $i<j$ and $a<b$ and do not show the reverse terms |
| (7a), (7b), (8) | [`MP2-EQ-010`](../../formulation/mp2/mp2.md#mp2-eq-010), [`MP2-EQ-011`](../../formulation/mp2/mp2.md#mp2-eq-011) | Same, as operators |
| Lauderdale et al. (1992), (14), (15) | [`MP2-EQ-010`](../../formulation/mp2/mp2.md#mp2-eq-010) | Same after moving the diagonal part to the left |
| (20), (21) | [`MP2-EQ-012`](../../formulation/mp2/mp2.md#mp2-eq-012) | Same |
| (31) with $n=2$ | [`MP2-EQ-011`](../../formulation/mp2/mp2.md#mp2-eq-011) | Same if $\tau^{(1)}$ is read as the part of order one, which is $t^{(1)}$ alone. If the products of singles of (10) are included, one gets the correlation energy of the first CCSD step, [`MP2-EQ-119`](../../derivations/mp2/mp2.md#mp2-eq-119) |
| Knowles et al., (6)–(9) | [`CC-EQ-026`](../../formulation/cc/cc.md#cc-eq-026) | Same three conditions; opposite closed–virtual blocks |
| steps before (10), (10) | [`CC-EQ-027`](../../formulation/cc/cc.md#cc-eq-027) | Same orbitals |
| (11)–(13) | [`MP2-EQ-009`](../../formulation/mp2/mp2.md#mp2-eq-009) | The operator of (12) is $f$ without its occupied–virtual blocks. Without normal order it differs by a constant only |
| (15), (16) | [`MP2-EQ-012`](../../formulation/mp2/mp2.md#mp2-eq-012), [`MP2-EQ-013`](../../formulation/mp2/mp2.md#mp2-eq-013) | Same; denominators virtual minus occupied there, positive for positive gaps, and an outer minus sign |
| p. 134, origin of the uncorrelated core | [Frozen core](../../formulation/cc/cc.md#frozen-core) | Same order: first the step, then the core |
| p. 134, all three integral sets from one | none | A saving in the transformation, not used |
| Gauss, Stanton and Bartlett, (1)–(3) | [`MP2-EQ-010`](../../formulation/mp2/mp2.md#mp2-eq-010), [`MP2-EQ-011`](../../formulation/mp2/mp2.md#mp2-eq-011) | Same, with implied sums |
| Amos et al., (26), (27), (30)–(35) | [`MP2-EQ-118`](../../derivations/mp2/mp2.md#mp2-eq-118) | **Another** operator: $f^{\sigma}$ is diagonalized inside the three classes. No single involves an open orbital there |
| Amos et al., p. 263 | [`MP2-EQ-118`](../../derivations/mp2/mp2.md#mp2-eq-118) | Class blocks of Roothaan's operator, one set of orbitals for both spins: a third definition, in general another number |

That Lauderdale et al. and Knowles et al. define one energy, for the same determinant, Hamiltonian and frozen spaces, is a statement of [algebra](../../derivations/mp2/mp2.md#mp2-eq-117), not of the papers alone.
The first paper of Lauderdale et al. mentions a choice with diagonal Fock elements only; what it gives depends on the orbitals inside the classes.

*Names.* RMP2 of these authors is not closed-shell MP2, which other texts abbreviate alike, and ROMP2 is used in the literature for more than one energy. The program says `rohf`; the [manual](../../manual/mahoqc-mp2.md#rohf-second-order-energy) gives the names with their papers.

<a id="metric-consequences"></a>
## Consequences of the metric step for M10

| Subject | After the [metric step](../../design/linear-algebra.md#metric-orthonormality) |
| --- | --- |
| Limit of the metric defect | `scf::metric_limit(result)`, $\tau_X$, for the SCF orbitals and for the semicanonical ones; no limit is an error. Not $a_K$ |
| Reduction of $f$ by the semicanonical step | Keeps $a_K$. It must not follow $\tau_X$ |
| Projectors and slices of a new set of orbitals | `Adaptation::metric` and `Adaptation::invariance` are read by the present code of `posthf`; the semicanonical orbitals need no new limit |
| `symmetry::adapt` | No mode argument any more, and it does not correct $X$. The SCF hands in the corrected $X$ |
| Evaluation at a new geometry | The adaptation is a local object of the evaluator that must not move while it is used. A method called there needs problem, basis, result, **adaptation and catalogue** by reference and must finish before they end |
| New tests of M10 between species or for operators in the frame | The wider limit $e\operatorname{cond}_{\mathrm r}$ belongs to five named tests. A new test needs its own limit and its own measurement |
| Quantities formed with $SC$ or $SX$, such as natural occupations | The accurate product where weak modes matter |
| Term of a truncated space in the gradient | Unchanged: it uses spectrum and eigenvectors of $S$, which the step does not touch |
| Displaced points without symmetry | The refusal of acetylene and similar molecules, which would have stopped frequencies, is removed. A refusal at $\tau_X\ge\tfrac14$ remains |
| Comparison with "the previous commit" | Against the commit before each part, not against the programs of M9: numbers moved by rounding |

<a id="drafting-checks"></a>
## Checks made while drafting

Outside the repository, no verification evidence:

- From the MO integrals and the converged orbitals of `mahoqc-ci` at `444a368` (binary64) a separate script evaluated [`MP2-EQ-013`](../../formulation/mp2/mp2.md#mp2-eq-013): NH2 in 6-31G at the geometry of Knowles et al. with one frozen orbital of each spin,
  $E^{(2)}=-0.0870950967$, with 1.5 and 2 times the bond length $-0.1222372572$ and $-0.1760217784$; Li3 in 6-31G* with Cartesian d functions at the geometry of Lauderdale et al., total energy $-22.33316705$ hartree. The
  [plan](../../verification/mp2.md#rohf-published) compares them with the print.
- The sum on the right of [`MP2-EQ-119`](../../derivations/mp2/mp2.md#mp2-eq-119) added to $E^{(2)}$ agreed with the correlation energy in the second row of the solver history of `mahoqc-cc` at the same commit within $3\cdot10^{-16}$ hartree for all four.
- PySCF 2.15.1, called as a black box, gave the ROHF second-order energies of NH2 at the three distances within $1.1\cdot10^{-10}$ hartree, with all electrons and with a frozen core. That it computes the energy defined here rests on such numbers only.

The reviewer repeated the three energies of NH2 with a program of its own from the integrals of `mahoqc-ci`: $-0.0870950966691$, $-0.122237257176$ and $-0.176021778398$ hartree. With the core frozen before the semicanonical step it obtained $-0.0870921491280$ for the first.

<a id="gradient-sources"></a>
## Sources read for the gradient

Read by the AI drafter of these documents on 2026-12-26 on page images, every page named here and no other. Printed page numbers, equation numbers of the source. Working notes from an earlier AI session on the same papers existed; every equation cited below was read again on the page. The papers **had** been read before the
derivations of the [densities](../../derivations/mp2/mp2-densities.md), the [response](../../derivations/gradients/orbital-response.md) and the [solver](../../derivations/linalg/minimum-residuals.md) were written. The first starts from the functional of part A0. The second uses the idea of the Lagrangian and of one equation for its multipliers, and works out its steps itself.

| Source | Pages, equations | For |
| --- | --- | --- |
| [Gerratt and Mills (1968)](../../references/bibliography.md#gerratt-mills-1968) | 1725, 1726, (31)–(49) | Perturbed Hartree–Fock equations with moving basis functions |
| [Paige and Saunders (1975)](../../references/bibliography.md#paige-saunders-1975) | 618–626, 628 | Minimum residuals from the Lanczos recursion |
| [Pople et al. (1979)](../../references/bibliography.md#pople-1979) | 230, 232–235, (24)–(27), (36)–(64) | First MP2 gradient, spin orbitals, one response equation for each coordinate |
| [Handy and Schaefer (1984)](../../references/bibliography.md#handy-schaefer-1984) | 5031–5033, (1)–(10), (22)–(24) | One linear equation in place of one for each coordinate |
| [Handy et al. (1985)](../../references/bibliography.md#handy-1985) | 152–154, (1)–(21) | Rotations inside the spaces need no response if no orbital is frozen; closed shell |
| [Rice et al. (1986)](../../references/bibliography.md#rice-1986) | 964, 965, (2.4)–(2.28) | Frozen orbitals: extra rotations fixed by the canonical condition |
| [Salter et al. (1987)](../../references/bibliography.md#salter-1987) | 62, 63, 66, (1)–(7), (11) | The density identified; its blocks |
| [Simandiras, Amos and Handy (1987)](../../references/bibliography.md#simandiras-1987) | 10, 11, (1)–(15) | Closed shell; two definitions of a property |
| [Trucks et al. (1988)](../../references/bibliography.md#trucks-1988) | 361, 362, (6)–(11) | Response density for one-electron properties |
| [Jørgensen and Helgaker (1988)](../../references/bibliography.md#jorgensen-helgaker-1988) | 1564, 1565, (54)–(74) | Lagrangian with all canonical conditions |
| [Helgaker and Jørgensen (1989)](../../references/bibliography.md#helgaker-jorgensen-1989) | 114–117, (12)–(34) | Lagrangian with one multiplier for each orbital condition; error of its value |
| [Koch et al. (1990)](../../references/bibliography.md#koch-1990) | 4926, (17)–(30) | Frozen–active Fock block as a condition |
| [Frisch, Head-Gordon and Pople (1990)](../../references/bibliography.md#frisch-1990) | 276, 277, (1)–(17) | Compact form with separable and nonseparable parts |
| [Helgaker, Jørgensen and Olsen (2000)](../../references/bibliography.md#helgaker-jorgensen-olsen-mest) | 123–126, (4.2.75)–(4.2.87); 487, 488, (10.8.53)–(10.8.56); 676, 677, (13.5.10)–(13.5.19) | Nonvariational energies; closed-shell Hessian; Lagrangian density matrices and the use of the word relaxed |

<a id="gradient-comparison"></a>
## Comparison of the gradient equations

In these papers $i,j$ and $a,b$ are spin orbitals unless a closed shell is stated.

### Densities

| Paper | MahoQC | Result |
| --- | --- | --- |
| Frisch et al., (3), (8), (9); Trucks et al., (11a) | [`MPG-EQ-002`](../../formulation/mp2/mp2-densities.md#mpg-eq-002) without singles | Same |
| Salter et al., (11), $D_{ij}$, $D_{ab}$ | the same | Same, written with integrals and denominators |
| Salter et al., (11), $I_{ij}$, $I_{ab}$, $I_{ai}$ | [`MPG-EQ-003`](../../formulation/mp2/mp2-densities.md#mpg-eq-003) | $I_{ij}=-\tfrac12\Theta_{ji}$, $I_{ab}=-\tfrac12\Theta_{ba}$, $I_{ai}=-\tfrac12\Theta_{ia}$. The denominators carry $i,k$ and $a,c$, so that the free index of the amplitude, our column, is their first one |
| Frisch et al., first terms of (12)–(14) | the same | $-\tfrac12\Theta_{ij}$, $-\tfrac12\Theta_{ab}$, $-\tfrac12\Theta_{ia}$ before symmetrization: the amplitudes carry $j$ in (12) and $b$ in (13), so that the first two blocks are the transposes of those of Salter et al. The sign belongs to their energy-weighted density, which is opposite to that of MahoQC |
| Handy et al., (12), (13); Simandiras et al., (3) | [`MPG-EQ-009`](../../formulation/mp2/mp2-densities.md#mpg-eq-009) | $t$ there is our $-\tilde t$, with denominators virtual minus occupied. $D^{(0)}_{bc}=2V_{bc}$ and $D^{(0)}_{jk}=-2V_{jk}$ |
| Handy et al., p. 153, after (8) | [`MPG-EQ-104`](../../derivations/mp2/mp2-densities.md#mpg-eq-104) | Same reason: the energy does not depend on these rotations, if nothing is frozen |
| Jørgensen and Helgaker, (61), (62), (71)–(74) | [`MPG-EQ-002`](../../formulation/mp2/mp2-densities.md#mpg-eq-002), [`MPG-EQ-005`](../../formulation/mp2/mp2-densities.md#mpg-eq-005) | Their energy is written with orbital energies, so that all canonical conditions need multipliers. For a closed shell and $D^{(0)}$ summed over the spins, $2\zeta_{pp}=D^{(0)}_{pp}$; for two different levels of one space, virtual in (73) and occupied in (74), $\zeta_{pq}=D^{(0)}_{pq}$ with one multiplier for the pair. The latter are a difference of a generalized matrix over a difference of levels; by [`MPG-EQ-005`](../../formulation/mp2/mp2-densities.md#mpg-eq-005) this quotient is $D^{(0)}_{ij}$, whose own sum contains no such divisor and stays defined at equal levels, where the quotient is not |
| Salter et al., p. 63; Trucks et al., (6), (7), (10) | [`MPG-EQ-010`](../../formulation/mp2/mp2-densities.md#mpg-eq-010) | Their density contains the response of the orbitals. Ours without it is only its first part |

The transpose of a block has no effect after contraction with the symmetric $S^x$. It has one in [`MPG-EQ-005`](../../formulation/mp2/mp2-densities.md#mpg-eq-005).

### Response, energy-weighted density and residuals

| Paper | MahoQC | Result |
| --- | --- | --- |
| Textbook, (4.2.84)–(4.2.87); Helgaker and Jørgensen, (16)–(20), (29), (34) | [`RSP-EQ-101`](../../derivations/gradients/orbital-response.md#rsp-eq-101), [`RSP-EQ-106`](../../derivations/gradients/orbital-response.md#rsp-eq-106) | The method: multipliers for the conditions, total derivative equal to the partial one |
| Textbook, p. 125; Helgaker and Jørgensen, p. 115 | [`RSP-EQ-109`](../../derivations/gradients/orbital-response.md#rsp-eq-109) | Source of the idea, on p. 115 for CI: the value of the Lagrangian has a quadratic error in the orbitals, the plain energy a linear one. The application to MP2 and an unfinished SCF, [`RSP-EQ-011`](../../formulation/gradients/orbital-response.md#rsp-eq-011), is ours |
| Handy and Schaefer, (1)–(3), (7)–(9), (22)–(24) | [`RSP-EQ-004`](../../formulation/gradients/orbital-response.md#rsp-eq-004) | Same principle, stated there for MP2 without its right-hand side |
| Gerratt and Mills, (40b), (41), (47)–(49); Handy et al., (3)–(5) | [`RSP-EQ-006`](../../formulation/gradients/orbital-response.md#rsp-eq-006) | Matrix for the change of the orbitals, closed shell; ours is the same symmetric matrix |
| Textbook, (10.8.56) | [`RSP-EQ-006`](../../formulation/gradients/orbital-response.md#rsp-eq-006) | Four times our matrix |
| Pople et al., (50); Frisch et al., (10); Salter et al., p. 62 | [`RSP-EQ-005`](../../formulation/gradients/orbital-response.md#rsp-eq-005) | Same integrals. In Frisch et al. $(ij\Vert ab)-(ib\Vert ja)$ is our $\langle AB\Vert IJ\rangle+\langle AJ\Vert IB\rangle$ for real orbitals |
| Salter et al., (4), (11), $X_{ai}$ | [`RSP-EQ-004`](../../formulation/gradients/orbital-response.md#rsp-eq-004) | Same with the sign of $X_{ai}$ reversed, after one missing index is filled in, below |
| Frisch et al., (12)–(14) | [`RSP-EQ-007`](../../formulation/gradients/orbital-response.md#rsp-eq-007), table | Same as the correlation part without frozen orbitals, with the opposite sign, which belongs to their (4), and $ai$ for our $ia$ |
| Handy et al., p. 154, last paragraph of Section 2; Rice et al., (2.20), (2.22) and the text after (2.28) | [`RSP-EQ-003`](../../formulation/gradients/orbital-response.md#rsp-eq-003) | With frozen orbitals the rotations between frozen and active ones must be kept. Eliminating them, as the text of Rice et al. proposes, is what the closed form does |
| Koch et al., (24)–(28) | [`RSP-EQ-101`](../../derivations/gradients/orbital-response.md#rsp-eq-101) | Same condition with its own multipliers |
| Jørgensen and Helgaker, (74) | [`RSP-EQ-104`](../../derivations/gradients/orbital-response.md#rsp-eq-104) | Same closed form, there for every pair inside a space |
| Pople et al., (62) with (50), (51), (61) | [`RSP-EQ-009`](../../formulation/gradients/orbital-response.md#rsp-eq-009) | Same derivative of the correlation energy alone, all electrons active and no dropped mode, sums without restriction; written with the change of the orbitals |

No source read gives the term of dropped overlap modes with correlation, [`RSP-EQ-008`](../../formulation/gradients/orbital-response.md#rsp-eq-008), the convention [`RSP-EQ-007`](../../formulation/gradients/orbital-response.md#rsp-eq-007) at a residual, or the spin blocks. These rest on the derivation and its exact checks alone.

<a id="solver-comparison"></a>
### Solver

Paige and Saunders write $T_k=\bar L_kQ_k$ with lower triangular factors; ours is the transposed form. The report with program listings that the paper cites was not looked at.

| Subject | In the paper | MahoQC |
| --- | --- | --- |
| Recursion | (3.1)–(3.3), pp. 619, 620 | [`MNR-EQ-001`](../../formulation/linalg/minimum-residuals.md#mnr-eq-001) with $M=1$: same |
| Rotations | (5.5), (5.6), pp. 621, 622 | [`MNR-EQ-002`](../../formulation/linalg/minimum-residuals.md#mnr-eq-002): same |
| Solution of least residual | (2.7), p. 619; (6.1)–(6.9), pp. 624, 625 | [`MNR-EQ-003`](../../formulation/linalg/minimum-residuals.md#mnr-eq-003): $d_k$ is their $m_k$, $\phi_{k-1}c_k$ their $\tau_k$ |
| Norm of the residual | (7.4), p. 626 | $\phi_k$ |
| Residual vector as a recursion | Not as such; follows from (7.4) with (5.9) | [`MNR-EQ-004`](../../formulation/linalg/minimum-residuals.md#mnr-eq-004) |
| Preconditioner | None; a weight matrix in (2.2) as a tool of the theory | [`MNR-EQ-101`](../../derivations/linalg/minimum-residuals.md#mnr-eq-101), ours |
| $\beta_{k+1}=0$ | p. 620: end. P. 623: for a solvable system the last matrix is regular | Same |
| $\beta_{k+1}=0$ with a singular $T_k$ | Not treated; (6.6) assumes a regular factor. The paper says that the method can be used for inconsistent equations (pp. 618, 625) | The step is left out, ours |
| Smallest norm | p. 619 | [`MNR-EQ-106`](../../derivations/linalg/minimum-residuals.md#mnr-eq-106), with $M$ |
| Accuracy | p. 625: loses some accuracy for very ill-conditioned systems. P. 626, item 4: there the estimated residual left the true one and stopped the iteration too early | Reason for the recomputed residual in the [design](../../design/linear-algebra.md#symmetric-solver) |

*Words.* "Relaxed" means here: with the response of the orbitals, as in Salter et al. In the textbook (p. 677) the word stands for the multipliers of the amplitudes, without orbital response. The average value with a wave function through second order (Simandiras et al., (12)) is a third quantity: its singles of second order have no place in the energy. The manual must name which one is printed.

<a id="gradient-misprints"></a>
### Printed equations that do not agree

Classes and later readings are in the [list of misprints](../../references/misprints.md). These are statements about the print, not about the results of the authors. Each is conditional: the printed equation was put into a complete gradient, that of the same paper unless another host is named, and compared, at 40 digits on random models, with differences of the energy. The programs are outside the repository; they were run again for these notes.

| Equation | In the print | What makes it agree |
| --- | --- | --- |
| Handy et al., (11); (17) follows from it | The two terms with $V$ of (12) once | Twice. As printed the error is $1.7\cdot10^{-3}$, doubled $2\cdot10^{-32}$ |
| Simandiras et al., (2) and (3) | In (2) both terms with amplitudes have one sign; $V$ of (3) once | Opposite signs, and $V$ twice. As printed $5.5\cdot10^{-3}$, both changed $7\cdot10^{-34}$; each change alone does not suffice. The definition of $b^x$ in (4) is not printed; $b^x=-(h^x+\cdots)$ was taken. With it the element $Y_{ai}$ of (8), printed with $+Z_{ai}$, is $-Z_{ai}$; this was used in all four trials, that called "as printed" included |
| Frisch et al., (11) | Plus signs on both terms with a density | Minus on both, with (10) unchanged: $1.0\cdot10^{-3}$, then $3\cdot10^{-33}$ |
| Trucks et al., (11b) | The integral with three virtual orbitals inside the bracket with $-\tfrac12$ | $+\tfrac12$ for this term, as in Salter et al., (11). The printed term shares the sum over $j,k,b$, which leaves $c$ free and $k$ unused; its denominator is inside the amplitude. The sum over $j,b,c$ of Salter et al. was put in first. Host: the gradient (2)–(6) of Salter et al., error $9\cdot10^{-4}$, then $3\cdot10^{-33}$. In the one-electron property alone $1.2\cdot10^{-2}$, then $5\cdot10^{-33}$ |

Seen by reading: Salter et al., (11), last term, $\langle ij\Vert b\rangle$ lacks an index; with $\langle ij\Vert cb\rangle$ the equation agrees, which was computed as above. Trucks et al., p. 361, the denominator of $A$ is printed $\epsilon_a-\epsilon_b$, in Salter et al., p. 62, $\epsilon_a-\epsilon_i$, which is needed. Rice et al., (2.9), the indices of $\partial E/\partial U$ and $U^a$ do not match (2.5).

<a id="rohf-gradient-comparison"></a>
## ROHF gradient (part B2)

Added on 2026-12-27 by an AI agent, reviewed by a second and corrected after a judgement by a third. The pages were read again on page images that day, before the [derivation](../../derivations/gradients/rohf-response.md) was written; earlier working notes on them existed. Besides the pages of the table, p. 207 of Gauss et al. was read for the title and p. 6612 of Lauderdale et al. as continuation, without use of an equation. The derivation starts from the Lagrangian of part B.

| Source | Pages, equations | For |
| --- | --- | --- |
| [Gauss et al. (1991)](../../references/bibliography.md#gauss-1991) | 209–211, (1)–(17) | Gradient of CCSD with an ROHF determinant; second order as its lowest case |
| [Lauderdale et al. (1992)](../../references/bibliography.md#lauderdale-1992) | 6610, 6611, (31), (35)–(44) | Response equation for ROHF-MBPT(2); two sets of orbitals |
| [Watts, Gauss and Bartlett (1993)](../../references/bibliography.md#watts-1993) | 8724–8726, (51)–(70) | The same with semicanonical orbitals and multipliers inside the spaces |

In these papers $I,J,M$ are closed, $1,2$ open and $A,B,E$ virtual common orbitals, lower-case labels are spin orbitals.

| Paper | MahoQC | Result |
| --- | --- | --- |
| Gauss et al., (3)–(5), lowest order with $\lambda=t$ | [`MPG-EQ-002`](../../formulation/mp2/mp2-densities.md#mpg-eq-002) | Same. Products of singles and doubles are of higher order |
| Watts et al., (55) | [`RSP-EQ-012`](../../formulation/gradients/rohf-response.md#rsp-eq-012) | Same three conditions |
| Gauss et al., (7), (14) | [`RSP-EQ-014`](../../formulation/gradients/rohf-response.md#rsp-eq-014) | Same. $I'$ is $-\tfrac12\mathcal X$ of a spin without the response part and without the reference |
| Gauss et al., (8)–(13); Lauderdale et al., (35)–(40); Watts et al., (57)–(62) | [`RSP-EQ-016`](../../formulation/gradients/rohf-response.md#rsp-eq-016), [`RSP-EQ-017`](../../formulation/gradients/rohf-response.md#rsp-eq-017) | Same matrix for a stationary determinant. The term $\delta_{QR}f^{\beta}_{PS}$ of (13), (40), (62) is our last line for a closed–open with an open–virtual pair; one spin label of (8) is misprinted, below |
| Gauss et al., (1), (15)–(17) | [`RSP-EQ-007`](../../formulation/gradients/orbital-response.md#rsp-eq-007), [`RSP-EQ-009`](../../formulation/gradients/orbital-response.md#rsp-eq-009) | Same derivative, opposite sign of the energy-weighted density. In (15) the term with $f_{ei}D_{ej}$ stands for open $j$ only: for two closed orbitals the parts of both spins cancel |
| Lauderdale et al., text after (40), (44) | [Design](../../design/mp2-gradients.md#rohf-response) | Same observation: the classes exist in the common orbitals only. Their procedure is not used |
| Watts et al., (64), (66), first line | [`RSP-EQ-013`](../../formulation/gradients/rohf-response.md#rsp-eq-013) | There for all pairs inside a space, as needed for triples; frozen orbitals are named as similar (p. 8725). Its form for a frozen–active pair with singles is ours |

**No source read** gives the gradient of ROHF with a frozen core, the term of dropped modes, the projection [`RSP-EQ-015`](../../formulation/gradients/rohf-response.md#rsp-eq-015), the corrected energy [`RSP-EQ-019`](../../formulation/gradients/rohf-response.md#rsp-eq-019), or our treatment of a finite ROHF stationarity residual. These rest on the derivation and its exact checks alone.

*Printed equations that do not agree*, conditional as [above](#gradient-misprints), tested outside the repository at 40 digits and run again for these notes:

| Equation | In the print | What makes it agree |
| --- | --- | --- |
| Watts et al., (70), $I_{ij}$ | No term with $f_{ie}D_{ej}$ | $-2\sum_ef_{ie}D_{ej}$ with the response part of $D$, as in (15) of Gauss et al. As printed the gradients of two models are wrong by $3.7\cdot10^{-6}$ and $7.4\cdot10^{-6}$, then by $2\cdot10^{-33}$. Tested with the second-order densities, not with triples |
| Watts et al., (68) with (60), (61) | Half of $\sum D_{mn}A_{mnai}$, the Fock part of $A$ included | The Fock part once. Without effect if $f_{ia}=0$. The multipliers of [`RSP-EQ-013`](../../formulation/gradients/rohf-response.md#rsp-eq-013) were put in: element of the right-hand side wrong by $4.8\cdot10^{-5}$, then by $10^{-44}$ |

Seen by reading: Gauss et al., (8), the superscript of one $A$ is $\beta\beta\alpha\beta$, in (35) of Lauderdale et al. $\beta\beta\alpha\alpha$; with this reading the equations agree as printed. The text under (3) of Gauss et al. names (2) where (3) is meant. In (65) of Watts et al. the lines for $a,b$ carry $\epsilon_i-\epsilon_j$ and an integral with $i,j$, and terms with $f_{ie}$ are missing that vanish only for $f_{ia}=0$; this concerns the triples of M11 and was not tested.

<a id="contraction-comparison"></a>
## Contraction with derivative integrals (part C)

Added on 2026-12-27 by an AI agent, reviewed by a second and corrected after a judgement by a third. Pages read on page images that day: [Rice and Amos (1985)](../../references/bibliography.md#rice-amos-1985), 586–588, (1)–(24), and again [Frisch, Head-Gordon and Pople (1990)](../../references/bibliography.md#frisch-1990), 276, 277, (1)–(17).

| Paper | MahoQC | Result |
| --- | --- | --- |
| Rice and Amos, text after (5), (10), (11) | [`RSP-EQ-020`](../../formulation/gradients/correlated-gradients.md#rsp-eq-020) | Same principle: the density is carried to basis functions, not the derivative integrals to orbitals. (11) is the form for MP2; its quantities are not defined there, so that no factor can be compared |
| Frisch et al., (4) | [`RSP-EQ-020`](../../formulation/gradients/correlated-gradients.md#rsp-eq-020) | Same, with the opposite sign of the energy-weighted density; no frozen orbital, no dropped mode |
| Frisch et al., (5), (6) | [`RSP-EQ-121`](../../derivations/gradients/correlated-gradients.md#rsp-eq-121) | Same for spin orbitals: $\tfrac12P+D$ times $P$, the exchange with $\lambda,\kappa$ named the other way |
| Frisch et al., (7) and the text below it | [`RSP-EQ-121`](../../derivations/gradients/correlated-gradients.md#rsp-eq-121), [`RSP-EQ-122`](../../derivations/gradients/correlated-gradients.md#rsp-eq-122) | Same before the average, which the text mentions |
| Frisch et al., p. 277, lists of steps | none | Structure of programs; not used |

The weights in spin blocks and for a closed shell, [`RSP-EQ-024`](../../formulation/gradients/correlated-gradients.md#rsp-eq-024), the correlation part of the dropped modes, [`RSP-EQ-124`](../../derivations/gradients/correlated-gradients.md#rsp-eq-124) and [`RSP-EQ-125`](../../derivations/gradients/correlated-gradients.md#rsp-eq-125) come from no source read.

<a id="density-matrix-comparison"></a>
## Density matrices (part D)

Added on 2026-12-27 by an AI agent, reviewed by a second and corrected after a judgement by a third. Pages looked at again on page images that day, before the [derivation](../../derivations/mp2/mp2-density-matrices.md) was written: [Trucks et al. (1988)](../../references/bibliography.md#trucks-1988), 360, 361, (5)–(8); [Helgaker, Jørgensen and Olsen (2000)](../../references/bibliography.md#helgaker-jorgensen-olsen-mest), 676, 677, (13.5.10)–(13.5.19); [Salter et al. (1987)](../../references/bibliography.md#salter-1987), 62, (1)–(4); [Rice and Amos (1985)](../../references/bibliography.md#rice-amos-1985), 586, 587, (1)–(11); [Frisch, Head-Gordon and Pople (1990)](../../references/bibliography.md#frisch-1990), 276, (4)–(9). Earlier working notes on the subject existed.

| Paper | MahoQC | Result |
| --- | --- | --- |
| Trucks et al., p. 360 and (6)–(8) | [`MPG-EQ-011`](../../formulation/mp2/mp2-density-matrices.md#mpg-eq-011), [`MPG-EQ-013`](../../formulation/mp2/mp2-density-matrices.md#mpg-eq-013), relaxed | Same choice, the derivative and not an average value: determinant part plus correction. Their response density contains the relaxation of the orbitals |
| Trucks et al., (5) | none | Average value through second order with singles of second order. Another matrix, not computed |
| Textbook, (13.5.14)–(13.5.16) | none | The numbers that multiply $h$ and the integrals in the ordinary energy, with the determinant on the left; not symmetric and another object |
| Textbook, (13.5.17)–(13.5.19) | [`MPG-EQ-013`](../../formulation/mp2/mp2-density-matrices.md#mpg-eq-013) | Same idea: the numbers that multiply $h$ and the integrals in a Lagrangian. There for coupled cluster, without orbitals that follow, two-electron part with the factor $\tfrac12$ and the index order of the chemist's integrals |
| Frisch et al., (5)–(7) | [`MPG-EQ-012`](../../formulation/mp2/mp2-density-matrices.md#mpg-eq-012) | Weights over basis functions. Where both are defined, for doubles without a frozen core, summed over the spins and averaged over the eight permutations, the same as half of our matrix, [`MPG-EQ-111`](../../derivations/mp2/mp2-density-matrices.md#mpg-eq-111). They do not give single elements over orbitals |
| Rice and Amos, (1)–(4), (11) | the same | Principle only |
| Salter et al., (1)–(4) | none | Background: derivative of the energy with the response of the orbitals. No matrix of order two compared |

*Not found in a source read:* the matrix of order two over spin orbitals with frozen orbitals and singles, its partial traces, the statement that general two-electron operators fix it, the lower bound for a natural occupation above one with a frozen core. They follow from the equations of the parts before and are checked exactly.

*After the review.* Elements whose derivative is zero are measured like the others and are no convention; for a closed shell the operators that fix the matrices are named, since operators without spin would not do; the bound on an occupation is stated without a general order. The equations did not change.

*Decisions of the drafter.* The frame of the output is that of the published orbitals. Occupations are given for both densities and all orbitals, without a verdict on their range. No conditions on matrices of a state are evaluated. Natural orbitals themselves are not written; they follow from the files.

<a id="path-notes"></a>
## Optimization and frequencies (part E)

Added on 2026-12-27 by an AI agent, reviewed by a second and corrected after a judgement by a third. No paper was read for this part except again p. 115 of [Helgaker and Jørgensen (1989)](../../references/bibliography.md#helgaker-jorgensen-1989), which states for CI that the Lagrangian has a quadratic and the plain energy a linear error in the orbitals. Its use for MP2, on a regular branch, is ours, and so are the estimate for the residuals and the gates of a path. The [derivation](../../derivations/gradients/correlated-paths.md) starts from the checks of M5. An earlier AI session had proposed the measure of the exchange and the scale of the noise; the conditions on errors are new here.

- *Measure of an exchange.* The smaller one of the two overlaps of a set with itself, frozen with frozen and active with active, was considered first. It also reacts to the loss of an active orbital to the virtual space, through the active set, while the overlap of the frozen set stays one; the owner decision does not speak of this loss. The norm of the cross blocks reacts to the exchange alone.
- *Why corrected energies.* The gates of M5 leave room for energy errors of twice the resolution, [`PTH-EQ-005`](../../formulation/gradients/correlated-paths.md#pth-eq-005). These conditions are sufficient at the orders retained and not necessary. A first-order effect of the SCF residual can be larger than that, and is not in the calibration of M5.
- *Not decided here:* what a user should do at an exchange, beyond the advice in the manual; stronger tracking of the state along a path. Both are outside the scope of M10.

<a id="gradient-drafting"></a>
## Numbers seen while preparing the response

From programs outside the repository, no verification evidence. The first item was run again for these notes, the others not. They are the reason for parts of the [design](../../design/mp2-gradients.md#response).

- *Residual and gradient.* On random models the raw MP2 energy, the corrected energy and the derivative had errors of the orders 1, 2 and 1 in the SCF residual. The factors differed between models by more than ten.
- *Near an instability.* For H2 in a minimal basis with UHF, just above the distance where UHF leaves RHF, the error of the derivative over the SCF residual grew from about 1 to above $10^5$ hartree/bohr per hartree while the smallest eigenvalue of the response matrix fell from 0.4 to $8\cdot10^{-5}$, faster than its inverse. No constant covers this.
- *Exact null vector.* For OH in 6-31G at 1.85 bohr the smallest eigenvalue was zero within $10^{-12}$ hartree and the right-hand side had no component on it. Adding the null vector to the solution changed the forces by less than $5\cdot10^{-12}$ hartree/bohr for a unit vector and the relaxed density by about one. With a gate for rounding alone the computed zero was reported as negative curvature in one calculation and not at all in another.
- *ROHF response, from the same preparation, not run again except for the last sentence.* For Li3 in 6-31G* (Cartesian d functions) at the published symmetric geometry the three lowest eigenvalues of the response matrix were $-0.0140$, $0.0163$ and $0.0295$ hartree, for O2 in 6-31G two eigenvalues were $-0.0148$: solutions that are not minima. For OH in 6-31G at 1.85 bohr the lowest was zero within $10^{-12}$. On random models with a residual the factors were 0.0001 to 0.006 for the raw energy over $r_{\mathrm F}$, 0.2 to 1.2 for the corrected energy over $r_{\mathrm F}^2$ and 0.08 to 0.28 for the derivative over $r_{\mathrm F}$.
