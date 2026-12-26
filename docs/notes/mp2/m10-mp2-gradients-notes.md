# M10 working notes: MP2 gradients, and the ROHF second-order energy

Non-normative; proposed on 2026-12-26 by an AI agent, reviewed by a second and corrected after a judgement by a third; acceptance by the owner pending. No production code exists. These notes hold the scope of the milestone and the
sources of part A0, the second-order energy of an ROHF determinant. The notes on gradients, response and density matrices come with the documents of part A.
See the [derivation](../../derivations/mp2/mp2.md#rohf), the [formulation](../../formulation/mp2/mp2.md#rohf), the
[design](../../design/mp2.md#rohf-branch), the [verification plan](../../verification/mp2.md#rohf-plan) and the [parts](../../../ROADMAP.md#m10-parts).

<a id="scope"></a>
## Scope: owner decisions of 2026-12-26

1. **Density matrices** of MP2 are energy derivatives: order 1 unrelaxed and relaxed, order 2 on request.
2. **Energy along a path.** Optimization and frequencies compare the energy corrected for the finite SCF residual. The reported MP2 energy stays that of
   `mahoqc-mp2`; the correction is printed beside it.
3. **ROHF is part of M10.** MahoQC has no ROHF second-order energy, so the energy is defined, derived and verified first. This replaces the decision of M6 to defer it and the entry "not planned" of M9.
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
| [Lauderdale et al. (1992)](../../references/bibliography.md#lauderdale-1992) | 6606–6610, (1)–(34); 6616, 6617, table XII | The same with components; energy of Li3 |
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
| Lauderdale et al. (1991), (3), (4) | [`MP2-EQ-113`](../../derivations/mp2/mp2.md#mp2-eq-113), [`MP2-EQ-009`](../../formulation/mp2/mp2.md#mp2-eq-009) | Same splitting: the whole blocks of $f$ inside the occupied and the virtual space are of order zero, $f_{\mathrm{ov}}$ of order one like the two-electron part |
| (7a), (7b), (8) | [`MP2-EQ-010`](../../formulation/mp2/mp2.md#mp2-eq-010), [`MP2-EQ-011`](../../formulation/mp2/mp2.md#mp2-eq-011) | Same, as operators |
| Lauderdale et al. (1992), (14), (15) | [`MP2-EQ-010`](../../formulation/mp2/mp2.md#mp2-eq-010) | Same after moving the diagonal part to the left |
| (20), (21) | [`MP2-EQ-012`](../../formulation/mp2/mp2.md#mp2-eq-012) | Same |
| (31) with $n=2$ | [`MP2-EQ-011`](../../formulation/mp2/mp2.md#mp2-eq-011) | Same if $\tau^{(1)}$ is read as the part of order one, which is $t^{(1)}$ alone. If the products of singles of (10) are included, one gets the correlation energy of the first CCSD step, [`MP2-EQ-119`](../../derivations/mp2/mp2.md#mp2-eq-119) |
| Knowles et al., (6)–(9) | [`CC-EQ-026`](../../formulation/cc/cc.md#cc-eq-026) | Same three conditions; opposite closed–virtual blocks |
| steps before (10), (10) | [`CC-EQ-027`](../../formulation/cc/cc.md#cc-eq-027) | Same orbitals |
| (11)–(13) | [`MP2-EQ-009`](../../formulation/mp2/mp2.md#mp2-eq-009) | The operator of (12) is $f$ without its occupied–virtual blocks. Without normal order it differs by a constant only |
| (15), (16) | [`MP2-EQ-012`](../../formulation/mp2/mp2.md#mp2-eq-012), [`MP2-EQ-013`](../../formulation/mp2/mp2.md#mp2-eq-013) | Same; positive denominators and an outer minus sign there |
| p. 134, origin of the uncorrelated core | [Frozen core](../../formulation/cc/cc.md#frozen-core) | Same order: first the step, then the core |
| p. 134, all three integral sets from one | none | A saving in the transformation, not used |
| Gauss, Stanton and Bartlett, (1)–(3) | [`MP2-EQ-010`](../../formulation/mp2/mp2.md#mp2-eq-010), [`MP2-EQ-011`](../../formulation/mp2/mp2.md#mp2-eq-011) | Same, with implied sums |
| Amos et al., (26), (27), (30)–(35) | [`MP2-EQ-118`](../../derivations/mp2/mp2.md#mp2-eq-118) | **Another** operator: $f^{\sigma}$ is diagonalized inside the three classes. No single involves an open orbital there |
| Amos et al., p. 263 | [`MP2-EQ-118`](../../derivations/mp2/mp2.md#mp2-eq-118) | Class blocks of Roothaan's operator, one set of orbitals for both spins: a third number |

That Lauderdale et al. and Knowles et al. define one energy, for the same determinant, Hamiltonian and frozen spaces, is a statement of [algebra](../../derivations/mp2/mp2.md#mp2-eq-117), not of the papers alone.
The first paper of Lauderdale et al. mentions a choice with diagonal Fock elements only; what it gives depends on the orbitals inside the classes.

*Names.* RMP2 of these authors is not closed-shell MP2, which other texts abbreviate alike, and ROMP2 is used in the literature for more than one energy. The program says `rohf`; the manual will give the names with their papers.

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
