# M11 working notes: gradients and density matrices of CCSD and CCSD(T)

Non-normative; proposed, [reviewed and judged](../../verification/cc-gradients.md#review-a) on 2026-12-30 by AI agents; accepted by the owner on 2026-12-30. When they were written nothing was implemented; the state is in the [roadmap](../../../ROADMAP.md#m11-parts). These notes hold the scope of the milestone, the sources, the comparison with them and the reference values planned for the last part.
The mathematics is in the derivations of the [multipliers](../../derivations/cc/ccsd-multipliers.md), the [triples](../../derivations/cc/triples-gradient.md), the [response](../../derivations/gradients/orbital-response.md#occupied-virtual-derivation) and the [gradient](../../derivations/gradients/coupled-cluster-gradients.md), and in the formulations they lead to; all factors are fixed in the [conventions](../../formulation/cc/cc-gradient-conventions.md). The parts are in the [roadmap](../../../ROADMAP.md#m11-parts).

<a id="scope"></a>
## Scope: owner decisions of 2026-12-30

1. **References.** Forces for everything that `mahoqc-cc` computes: RHF, UHF and ROHF, each with all electrons or with a frozen core. Closed shells have the fast closed-shell equations as well as the spin blocks. *Reason:* without the fast equations no molecule would be lost, but closed-shell runs would take several times as long; without ROHF its energies would have no forces and no geometry optimization.
2. **Triples.** The full occupied and virtual blocks of the density of the triples are computed. No difference of two levels inside a space is ever a divisor. *Reason:* the [published shorter route](#quotient-route) needs fewer operations but can lose digits, or leave out a finite term, when two occupied or two virtual levels are nearly equal, as in atoms, symmetric molecules and separated fragments. The price is about 4.3 times the operations of the triples energy instead of about 3, by counts of multiplications, and two more stored arrays.
3. **One published open-shell molecule** as an outside check, once, in the last part: the radical HO2 with UHF and ROHF, CCSD and CCSD(T), of [Watts, Gauss and Bartlett](../../references/bibliography.md#watts-1993). *Reason:* it is the only outside test of ROHF forces at hand.

Technical choices, taken as recommended:

| Subject | Choice |
| --- | --- |
| Density matrices | Derivatives of the energy as in [M10](../mp2/m10-mp2-gradients-notes.md#scope): order one unrelaxed and relaxed, order two on request, as files. Orders three and four not. The manual states the [trace rule](../../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-070) |
| Schedule of the triples | A second pass over particle triples for the occupied block of the density; stored integrals with three virtual indices for the CCSD(T) gradient only |
| Memory | One limit for each phase, all phases planned before the first iteration; no disk; no other way is taken silently |
| Energy along a path | The [corrected energy](../../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-067) is compared, that of the model is reported |
| Programs | New `mahoqc-cc-gradient`; `"ccsd"` and `"ccsd(t)"` for `method.correlation` in `mahoqc-optimize` and `mahoqc-frequencies`. `mahoqc-cc` does not change |
| Symmetry, stability | No blocking by species, multipliers that symmetry forbids are measured; no stability test, and the output says so. No number of a run identifies the CC root |
| Residuals | The same default for the amplitudes and the multipliers, that of M9, confirmed or changed after measurements. Not converged is an error without densities. Two further noise terms along a path; the owner [decided](../../verification/cc-gradients.md#part-d-noise) their constants on 2026-12-30 with the numbers, 1 per bohr each |
| Domain | Real orbitals, real perturbations that conserve the electrons of each spin; uniqueness for regular roots and a regular response only |
| Triples and response for every reference | Full density blocks and the term with $f_{ai}$ for every reference; response with the commutator, $z$ added |
| Outside comparison | No comparison of forces with another program, since M9 compared the energies; besides HO2 one published bond length, F2 |

Out of scope: analytic second derivatives, density fitting, other triples corrections, spin-adapted open-shell theory, frozen virtual orbitals, dipole moments and intensities.

<a id="sources"></a>
## Sources read

The derivations were worked out in three steps by AI sessions on 2026-12-30: two authors, one for CCSD and one for the triples (Pi, Claude Opus 5.6), a reviewer with own calculations (Pi, GPT 6.3 Astra), and a judge who corrected and joined the results (Pi, Claude Opus 5.6). The documents of this part were then written from that material, with new exact programs. Its writer looked at the first and last pages of the papers for the bibliography and did **not** read their equations again. "Read" below means page images; which steps of a paper were compared is in the next sections. The pages are those of the author; reviewer and judge read only the pages named with them. No human has read the sources or the derivations. The table is the state of that day; the [second reading](../../verification/cc-gradients.md#source-fidelity) of 2026-12-31 has a list of pages of its own.

| Source | Pages with equations | Read by | For |
| --- | --- | --- | --- |
| [Scheiner et al. (1987)](../../references/bibliography.md#scheiner-1987) | 5369–5372, (A1)–(A40) | Author; parts by the reviewer | Closed-shell multipliers and densities |
| [Salter, Trucks and Bartlett (1989)](../../references/bibliography.md#salter-1989) | 1757, 1761, 1762, tables I, II | Author | Spin-orbital multipliers and densities |
| [Koch et al. (1990)](../../references/bibliography.md#koch-1990) | 4926, 4930–4932, 4934 | Author; parts by the reviewer | Lagrangian, Jacobian, frozen orbitals |
| [Gauss, Stanton and Bartlett (1991)](../../references/bibliography.md#gauss-stanton-bartlett-1991) | 2625–2628 | Author; 2625–2627 by reviewer and judge | Spin-orbital multipliers, densities, gradient |
| [Gauss et al. (1991)](../../references/bibliography.md#gauss-1991) | 210, 211 | Author | ROHF densities and response |
| [Rendell and Lee (1991)](../../references/bibliography.md#rendell-lee-1991) | 6221–6224, (14)–(80) | Author; parts by the reviewer | Closed-shell multipliers and densities |
| [Halkier et al. (1997)](../../references/bibliography.md#halkier-1997) | 865, (A1)–(A21) | Author; (A18) by the reviewer | Dressed closed-shell multiplier equations |
| [Hald et al. (2003)](../../references/bibliography.md#hald-2003) | 2986–2996 | Both authors; 2986, 2991–2993 by the reviewer; 2986, 2991, 2993 by the judge | Dressed densities; triples; frozen core |
| [Watts, Gauss and Bartlett (1992)](../../references/bibliography.md#watts-1992) | 2–5 | Author; 2 by the reviewer; 2, 4, 5 by the judge | Triples, UHF; energies of HO2 |
| [Watts, Gauss and Bartlett (1993)](../../references/bibliography.md#watts-1993) | 8721–8726, 8729, 8730 | Author; 8721, 8723 by the reviewer; 8721–8723, 8729, 8730 by the judge | Triples, general determinants; HO2 |
| [Scuseria (1991)](../../references/bibliography.md#scuseria-1991) | 443, (2)–(19) | Author, reviewer, judge | Triples, closed shell |
| [Lee and Rendell (1991)](../../references/bibliography.md#lee-rendell-1991) | 6230–6232, (6)–(36) | Author; 6230–6232 in parts by the reviewer; 6230, 6231 by the judge | Triples, closed shell, shorter route |

The equation pages had been opened **before** the derivations were written down. These are independent in their steps and tests, not blind. [Dunning (1970)](../../references/bibliography.md#dunning-1970) is the source of a basis set of the last part, typed on 2026-12-31 ([values](#reference-values)). Not read: the part of [the textbook](../../references/bibliography.md#helgaker-jorgensen-olsen-mest) on Lagrangian coupled cluster beyond the pages of M10.

We did not find explicit formulas for the following in the pages read: the spin blocks of multipliers, densities and triples, the frozen core of ROHF, the trace rules, the inversion of the closed-shell sum, the terms of dropped modes, the errors at finite residuals, or a stopping rule in terms of the gradient.

<a id="comparison"></a>
## Comparison: multipliers and densities of CCSD

"Compared" means here: the printed formula was typed in as printed and evaluated by the author with random amplitudes, multipliers and integrals, outside the repository. These programs are no verification evidence. In the papers $i,j$ and $a,b$ are spin orbitals or spatial orbitals as the paper says.

| Paper | What was compared | Result |
| --- | --- | --- |
| Salter et al., (17), (18), tables I, II | All terms without triples | Agree **as printed**. The two-particle density there is not symmetrized |
| Gauss, Stanton and Bartlett, (4)–(9), (15)–(38) | All; by us also with $f_{ia}\ne0$, beyond their assumption of canonical RHF or UHF orbitals (p. 2626) | Agree after the changes [below](#print) |
| Gauss et al., (3)–(5) | All | Agree as printed; $D_{ai}$ there is our symmetrized element |
| Scheiner et al., (A1)–(A40) | All, $f$ not diagonal | Multipliers $Z_i^a=2\lambda_i^a$ and, with the diagonal factor of (A3), $\tilde Z_{ij}^{ab}=2\tilde\lambda_{ij}^{ab}$. (A1)–(A20), (A22)–(A24), (A26), (A27) agree, (A21) after a [change of labels](../../references/misprints.md#mis-scheiner1987-3) |
| Rendell and Lee, (14)–(71) | All | The same multipliers. Changes below |
| Rendell and Lee, (72)–(80) | Algebra only | Weights summed over equivalent index orders, not elements of the symmetric matrix |
| Halkier et al., (A1)–(A21) | All | The multiplier equations, dressed as here; multipliers $2\lambda$, $2\tilde\lambda$. Their (30), p. 852, is the last term of (A8) and corresponds to the part of [`CCG-EQ-109`](../../derivations/cc/ccsd-multipliers.md#ccg-eq-109) with doubles multipliers; the part with $\lambda_j^a$ is in (A3) |
| Hald et al., tables I, II | Singles and doubles, correlated space | Dressed as here. The rows with a frozen core were read only; they hold the reference with its frozen orbitals and the products of $n$ with the correlation density |
| Koch et al., (71)–(81), (104)–(114) | All | Their matrix corresponds to $-\mathsf J$ after conversion of the projection and of the normalization of pairs; (105) has factors 2. It needs $f_{ia}=0$ |

*Differences of form.* The older papers write everything with undressed integrals; the dressed form of Halkier et al., Hald et al. and MahoQC has far fewer terms. Koch et al. assume Hartree–Fock orbitals, $f_{ia}=0$, with frozen and active ones separated, and Hald et al. canonical RHF orbitals, so that a comparison with them says nothing about terms with $f_{ia}$. Gauss, Stanton and Bartlett leave $D_{ai}$ out for RHF and UHF (p. 2627); this is [`RSP-EQ-127`](../../derivations/gradients/orbital-response.md#rsp-eq-127).

<a id="print"></a>
### Printed equations that did not fit

The [list of misprints](../../references/misprints.md) has an entry with a class for each of these. This table is **no list of errata** and says nothing about the results or programs of the authors. Three things are kept apart:

- *Print:* what stands on the page. It was read again on the page image by the reviewer or the judge where the last column says so.
- *Conflict:* the printed equation contradicts another equation of the same paper or a symmetry that it must have. This does not depend on our derivation.
- *Change that agreed:* with it the formula agreed with ours to rounding in the author's test. Another repair may exist.

No errata were searched for. The first page of the copy of Hald et al. names a [publisher's note](../../references/bibliography.md#hald-2003) on this paper, which is **not at hand**; what is said about that paper is provisional until it is read.

| Equation | In the print | Change that agreed | Status |
| --- | --- | --- | --- |
| Gauss, Stanton and Bartlett, (14) | $f_{ii}-f_{jj}-\cdots$ | $f_{ii}+f_{jj}-\cdots$ | Print and conflict confirmed: exchange of the holes |
| (15) | $\widetilde{\mathcal W}_{mnie}$ | $\widetilde{\mathcal W}_{iemn}$ of (22) | Confirmed: order of the block as defined |
| (18) | $-\tfrac12\sum t_m^e\mathcal F_{ie}$ | $+\tfrac12$ | Confirmed: with (5) and (6); vanishes with $t_1$ |
| (26) | Sum over $m$ | Sum over $n$ | Confirmed: free index |
| (32) | $+\tfrac14P_+\mathcal V_{ibja}$ | $-\tfrac14$ with (38) as printed | Confirmed: exchange of the last pair |
| (33), last bracket | A multiplier inside $\mathcal V$ times a multiplier | $\mathcal V_{jemb}$ of (38) alone | Conflict confirmed: the quantity is linear in the multipliers. The change rests on the author's test and a [second program](../../references/misprints.md#list-tests) |
| (33), last term | $\tfrac32$ | $\tfrac38$ | Print confirmed; the change rests on the same two tests |
| (34), (35) | $\mathcal V_{kfia}$; $\mathcal V_{meia}$ | $\mathcal V_{ifka}$; $\mathcal V_{icmb}$ | Print confirmed, for (35) also a lost external index; the changes rest on the same two tests |
| Scheiner et al., (A25) | No term with $\delta_{ij}$ | $+2\delta_{ij}Q_{ab}$ inside the braces, as in Rendell and Lee (48) | Confirmed |
| Scheiner et al., (A28); Rendell and Lee, (51) | $2(\tau_{ij}^{ab}-\tau_{ji}^{ab})Z_j^c$ | $(2\tau_{ij}^{ab}-\tau_{ji}^{ab})Z_j^c$ | Confirmed: the direct term cannot vanish for equal holes |
| Rendell and Lee, (15), (31), (32), (58), (59) | Sums of products of even with even and odd with odd combinations | Twice these sums, with (33)–(42) and (66)–(71) as printed; in (58), (59) also a plus sign between the two sums, and the left-hand side is read as $[\tau Z]$, the name in (46), (47) and (49)–(51) | Confirmed |
| Rendell and Lee, (22), (49) | Two relative factors in each | $v_{au}^{\beta i}-2v_{ua}^{\beta i}$ at the start and $\tau_{ji}^{ab}-2t_{ij}^{ab}$ in the last bracket of (22); in (49) $[\Omega_1]_{ij}^{ab}$ once and $-(2[\omega_1]_j^a-[\omega_2]_j^a)t_i^b$, the term with $t_j^b$ as printed | Print confirmed; the changes hold for our mapping of the symbols, with which they give $r-2q$ of Scheiner et al., (A8), (A9), and these terms of their (A26) |
| Rendell and Lee, (76) | No equality sign | | Print confirmed |
| Halkier et al., (A18) | $\hat L_{meif}$ | $\hat L_{mejf}$ | Confirmed: free index |
| Hald et al., table II, $d_{iajb}$, first form | Two multipliers in one product | An amplitude $\tilde t_{mi}^{ea}$ in the first factor, as in the second form | Confirmed: linear in the multipliers |
| The same, second form | $\bar t_{mk}^{ce}$ | $\bar t_{km}^{ce}$, as in the first form | Confirmed that the two forms differ; which one to keep follows from the author's test |
| Koch et al., (79), last term | $T_{kk'}^{cq}L_{kck'p}$ | $T_{kk'}^{cp}L_{kck'q}$ | Confirmed: with (105) |

For (32), (34) and (35) of Gauss, Stanton and Bartlett one could also try to change (38); an exchange of $i,j$ in (38) repairs (34) and not (32).

<a id="triples-comparison"></a>
## Comparison: triples

### Watts, Gauss and Bartlett

By algebra against our equations, which were tested element by element.

| Equation | MahoQC | Result |
| --- | --- | --- |
| 1992, (7), (8); 1993, (34), (35) | [`CCG-EQ-044`](../../formulation/cc/triples-gradient.md#ccg-eq-044) | The diagonal of our blocks |
| 1992, (9), (10); 1993, (36), (37) | [`CCG-EQ-043`](../../formulation/cc/triples-gradient.md#ccg-eq-043) | Agree. The last term of (37) prints a triple without a label. This is **no** misprint: the bare triple of (19) is defined by the same expression as the connected one of (25). It is to be read as the connected one and not as the sum of connected and disconnected |
| 1992, (11) | [`CCG-EQ-045`](../../formulation/cc/triples-gradient.md#ccg-eq-045) | Print and conflict confirmed: in the disconnected triple the free particle is missing; with the particles $a,b,d$ it agrees |
| 1993, (38) | the same | Print and conflict confirmed: the connected triple has a hole $l$ that is not summed; with $i,j,k$ it agrees |
| 1992, (12), (13); 1993, (39), (40) | the same | Agree. The block with two holes and two particles has $\tfrac14$ there and $\tfrac12$ here, because they count it once and [`CCG-EQ-002`](../../formulation/cc/cc-gradient-conventions.md#ccg-eq-002) twice |
| 1993, (41) | [`CCG-EQ-044`](../../formulation/cc/triples-gradient.md#ccg-eq-044) | Agrees; it is the whole derivative, our $D_{IA}$ is half of it |
| 1993, (19), (25) | [`CC-EQ-028`](../../formulation/cc/cc.md#cc-eq-028) | The sign of the hole term noted in [M9](../../derivations/cc/cc.md#cc-eq-110). (2) of 1992 has the other sign, which is ours, and the densities (39) of 1993 belong to it |
| 1993, (66) | [`CCG-EQ-047`](../../formulation/cc/triples-gradient.md#ccg-eq-047) | Not tested, no verdict |

### Closed shell

| Paper | Result |
| --- | --- |
| Scuseria, (8), (9), (12), (14), (17), (18) | Evaluated as printed; agree, (12) in its term with triples |
| Scuseria, (13), (19) | With the plus sign as printed relative to (14) and (18) they do not agree, with a minus they do. (2) has the minus, and the derivative with respect to the integral and to the amplitude both keep it. (19) has no permutation operator that could hide a sign. The operator $\mathcal P$ of (13) is a symmetrizer with plus signs, (A39) of Scheiner et al., to which the paper refers. (10), (11) were not tested |
| Lee and Rendell, (7), (9), (10), (12)–(14) | Evaluated through their (6); agree with the changes of the next two rows |
| Lee and Rendell, (11) | Two cyclic terms with the coefficient 1. With 2 the dependent equations agree, and the coefficients then add to zero as they must |
| Lee and Rendell, (15) | Agrees with $K_{jik}^{bac}$ in the second term, after symmetrization under $(jb)\leftrightarrow(kc)$, which the integral in (6) allows |
| Lee and Rendell, (17), (18), (20)–(22) | Do not match (6), by algebra, if the symbols are the coefficients in (28): a common factor $\tfrac13$ and two signs. (6) agrees with ours |
| Hald et al., (53), (55), sum of (56) and (57), $d_{iajb}$ of table IV | Agree; both sums over particles in (53) name $h$ where the summand has $a$, cf. (52). (56) plus (57) is $2\bar s_{ij}^{ab}$ of [`CCG-EQ-055`](../../formulation/cc/triples-gradient.md#ccg-eq-055) |
| Hald et al., (65), table I, and the terms with starred amplitudes of $d_{iajk}$, $d_{abic}$ in table IV | Agree with our derivative after halving, if (13) and unrestricted sums are used as printed. We have not established the reason for the factor; (64) appears to sum over all $aibj$ |
| Hald et al., (68), $d_{abci}$ in table IV | Agrees with a plus sign |

Each change is a **sufficient** one and not the only possible one. In Hald et al. the pieces $d_{abci}$ and $d_{abic}$ add up to our weight $\mathcal G$ only after averaging over the two particles, or if these are exchanged in one piece before adding. The same holds for $\mathcal H$ with two holes, after the products with $\delta$, which belong to $n\wedge D$, are taken out of $d_{iajk}$. Agreement of averaged weights is enough for forces and says nothing about elements of a density matrix, see [`CCG-EQ-069`](../../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-069). Tables V and VI and (69)–(76) were read and not tested.

<a id="quotient-route"></a>
### The shorter route

Lee and Rendell, section II B, and Watts, Gauss and Bartlett, (64)–(68), differentiate the energy in orbitals that stay canonical. Then only the diagonal of the density of the triples is needed from the triples themselves, and its off-diagonal elements follow as a difference of a generalized matrix over a difference of levels. For two **different** levels such a quotient is our number in exact arithmetic, if the generalized matrix contains the terms $\mathfrak B$ of the amplitudes in [`CCG-EQ-047`](../../formulation/cc/triples-gradient.md#ccg-eq-047), or if the total with stationary $t$ and $\lambda$ is used. This is a statement on the route and not on the printed (66), which was not tested. For equal levels there is no quotient. It saves the products for the two blocks and a second evaluation of the numerators.

For close levels the quotient enlarges every error of the numerator, that of the multipliers and of the SCF included. Lee and Rendell name this possible instability and set a pair to zero if the magnitude of the numerator is below $10^{-8}$ (pp. 6231, 6232), because it vanishes for degenerate orbitals. They, and Watts, Gauss and Bartlett (1992, p. 4), who follow them, report no instability in their calculations. The numerator does vanish, but by the factor in front, the difference of the levels; $D_{IJ}$ itself need not vanish then; it does if symmetry demands it, or by accident. In a model of the author with random integrals and one closing gap, $D_{IJ}=1.8\cdot10^{-3}$ stayed constant. The full blocks gave the derivative within $10^{-13}$ at every gap. The quotient with noise of $10^{-10}$ in the numerator had errors of $8\cdot10^{-6}$, $8\cdot10^{-4}$ and $8\cdot10^{-2}$ at gaps of $10^{-5}$, $10^{-7}$ and $10^{-9}$ hartree; with the threshold it had $2.5\cdot10^{-3}$, the neglected term, from $10^{-7}$ on. These are numbers of one model and not of a molecule.

<a id="response-comparison"></a>
## Response and gradient

The ROHF response of Gauss et al. and Watts, Gauss and Bartlett was compared in [M10](../mp2/m10-mp2-gradients-notes.md#rohf-gradient-comparison). For RHF and UHF Gauss, Stanton and Bartlett, (27), (41)–(56), use the reduced form without the occupied–virtual block of $D^{(0)}$; Hald et al. keep it for their canonical closed shell, see (27)–(30), (50), (65) and table VI. In (51) of the first $D_{ai}$ stands under a sum over $e,m$, where $D_{em}$ is expected. These equations were read and not evaluated.

<a id="preparation-checks"></a>
## What was seen in the preparation

Numerical, outside the repository, no verification evidence. The exact programs named in the derivations are independent of it.

- Derivatives of CCSD and CCSD(T) with a frozen core against differences of converged energies on random models of five and seven orbitals: RHF, UHF and ROHF at a fixed metric by the reviewer, within $3\cdot10^{-12}$; RHF and UHF with a changing overlap by the judge, within $3\cdot10^{-11}$. ROHF with a changing overlap was not run then; the [exact program](../../derivations/gradients/coupled-cluster-gradients.md#gradient-checks) contains it.
- The transposed ladder [`CCG-EQ-022`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-022) through the unchanged pair ladder of M9: $2\cdot10^{-12}$ of 1100.
- The multipliers converged in about as many steps as the amplitudes on two models. This is no promise: the iteration matrices have the same eigenvalues and other eigenvectors.
- The closed-shell form [`CCG-EQ-037`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-037) of $\Theta$ from dressed blocks was algebra only until the exact program was written.

*Not checked anywhere yet:* molecules, dropped overlap modes with a coupled-cluster density, attainable residuals in the scalar types, singular or nearly singular Jacobians, costs and memory by a program.

<a id="reference-values"></a>
## Reference values of part F

Compared on 2026-12-31 ([results](../../verification/cc-gradients.md#part-f-published)): 17 of 19 numbers are within the limits, two of HO2 miss theirs, by 3 and 10 per cent of the limit.

| Values | Source | State |
| --- | --- | --- |
| HO2, UHF and ROHF, CCSD and CCSD(T): energies and geometry, all electrons, double-zeta basis with polarization, 37 Cartesian functions | [Watts, Gauss and Bartlett (1993)](../../references/bibliography.md#watts-1993), p. 8730, table VI; [(1992)](../../references/bibliography.md#watts-1992), p. 5, table 1 | Read on page images by the judge. Basis from [Dunning (1970)](../../references/bibliography.md#dunning-1970) with the exponents 1.211 (O) and 0.7 (H) of the paper of 1992, p. 5, whose basis the paper of 1993 uses again; [typed](../../../tools/reference/ho2-basis.json) by two AI readers as a [published parameter set](../../../SOURCE_INDEPENDENCE.md#published-parameter-sets), equal in every number. The papers do not state the scale factor of the hydrogen functions; the printed UHF energy, −150.216913 hartree, decided for 1.2. Dunning, p. 2831, table VI.A, note a, prints rounded exponents for it, which differ from the exact products and matter at $10^{-6}$ hartree |
| F2, cc-pVDZ, all electrons: bond length with CCSD 143.18 pm, with CCSD(T) 145.75 pm | [Helgaker, Jørgensen and Olsen](../../references/bibliography.md#helgaker-jorgensen-olsen-mest), table 15.5, p. 828; all electrons, p. 829 | Read again on the pages on 2026-12-31, as given |

We found no numerical components of a molecular gradient and no numerical elements of a density matrix, usable as reference values, in the papers read. The main evidence for the forces will therefore be differences of MahoQC energies with many digits, for each reference, with and without a frozen core. They find errors of the forces and none that energy and force share.
