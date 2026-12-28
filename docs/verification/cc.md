# Verification of CCSD and CCSD(T)

Plan for M9, reviewed, judged, revised and rechecked on 2026-12-24 by AI agents; accepted by the owner on 2026-12-24. M9 was accepted by the owner and closed on 2026-12-26: see the [closure run](#closure-run) and the [exit criteria](#exit-criteria). Part A (neutral interfaces, C++ module with its backends, verifier with its fixture, mathematical checks) is implemented, reviewed and judged; its results are in the [record](#record). Part B is implemented, reviewed and judged, in two steps: [residual and memory plan](#record-part-b-first-step), [solver and RHF and UHF references](#record-part-b-second-step), with [corrections](#record-part-b-fixes). Part C, the closed shell and `t1_diagnostic`, is implemented, reviewed and judged ([record](#record-part-c), [corrections](#record-part-c-fixes)). Part D, the ROHF reference, the frozen core and the symmetry check, is implemented, reviewed and judged ([record](#record-part-d), [corrections](#record-part-d-fixes)). Part E, the triples, is implemented, reviewed and judged ([record](#record-part-e), [corrections](#record-part-e-fixes)). Part F, `mahoqc-cc` and `--version`, is implemented, reviewed and judged ([record](#record-part-f), [corrections](#record-part-f-fixes)). Part G, regressions, samples, the external comparison and the calibrations, is implemented, reviewed and judged ([record](#record-part-g), [corrections](#record-part-g-fixes)). The [correction of the rank cache](#rank-cache) after part G is implemented, reviewed and judged. The [default of `cc_residual`](#residual-default) of 2026-12-26 is implemented, reviewed and judged, with [corrections](#residual-default-fixes). This document covers
the [derivation](../derivations/cc/cc.md), the [formulation](../formulation/cc/cc.md) and the
[design parts A–G](../design/cc.md#implementation-parts). Results are recorded per part, separately for source fidelity, mathematical
correctness and implementation correctness, following the [verification rules](README.md).

<a id="source-fidelity"></a>
## Source fidelity

Pages, equations and the conversion of symbols are in the notes: [MEST](../notes/cc/m9-cc-notes.md#comparison), [original papers](../notes/cc/m9-cc-notes.md#paper-comparison).
A second AI-assisted reading (Pi, GPT 6.3 Astra, 2026-12-24) compared selected sections of MEST and the four journal articles with the independently derived equations on page images. It covers the spin-orbital equations by classes of contractions, the closed-shell equations,
the solver step, the ROHF conditions, the semicanonical orbitals and the triples with the Fock term. It found no coefficient to change and recorded two differences of printed component expansions, the dual form of [`CC-EQ-030`](../formulation/cc/cc.md#cc-eq-030) and a different frozen-core convention for ROHF in the documents of that time. The owner has since decided for the published order, semicanonical step first; the convention now agrees with p. 8726 of Watts, Gauss and Bartlett.
A further reading by the same AI reader on the same day compared the factored spin-orbital and spatial CCSD equations, the ROHF projection argument, the coupled DIIS vector, the canonical closed-shell triples sum and the closed-shell diagnostic with six more papers ([list](../notes/cc/m9-cc-notes.md#papers)). It found no equation to change.
This is evidence of source fidelity only. The complete spin blocks, the complex forms, the folded operator with two different cores and the ladder with four projections are not taken from these sources and rest on the mathematical checks. The normalization of the $\mathcal T_1$ diagnostic [`CC-EQ-036`](../formulation/cc/cc.md#cc-eq-036) contains two [conventions of our own](../notes/cc/m9-cc-notes.md#t1-notes); tests check the declared normalization, not its history.

**Reading at closure** (2026-12-26, tree `8e8f55d`). An AI reader (Pi, GPT 6.3 Astra), not a human reader, compared rendered page images of MEST and of all twelve papers with the final documents and with the cases that use published values.
It is the same model as in the two readings above. It sampled the earlier equation comparisons, and checked the order of semicanonical step and freezing for ROHF, the Fock term of the triples, the conventions of the diagnostic, all basis data, geometries and published energies of CH2, the published CCSD energies of water, and the names, titles, years and pages in the bibliography.

- It found no reason to change an equation or a reference value. The two printed component differences recorded in the [notes](../notes/cc/m9-cc-notes.md#paper-comparison), Watts, Gauss and Bartlett (25) and Koch et al. (23), were confirmed. The documented [correction](#published-ch2) of the integer part of the printed CH2 singlet totals remains necessary, and the (T) energies of water are not published digits.
- It asked for changes of citations and of the scope of statements only: the printed title of Rittby and Bartlett and the printed series of Lee and Taylor, the page of three equations of MEST, the unit of the geometries, to which numbers the correction of the singlet applies, what p. 8726 of Watts, Gauss and Bartlett supports, and what the diagnostic can show. They were entered by another AI agent (Pi, Claude Opus 5.6), which compared them with the text of the repository and did not open the pages.
- *Not checked by it:* every page and every intermediate contraction again; reference lists; the DOIs that the copies do not print, those of five papers and of the electronic edition of MEST; the documentation of PySCF cited [below](#external-cc) and the record of that comparison; who proposed a method first. It ran no calculation and assessed no code.

No human has compared the sources with the documents. The stopping rule, its defaults and the budgets of the regression cases are choices of MahoQC and are not taken from a source.

<a id="mathematical-checks"></a>
## Mathematical checks

[`tools/symbolic/verify_cc.py`](../../tools/symbolic/verify_cc.py) (part A) verifies the [transformations](../derivations/cc/cc.md#transformations-and-checks) CC-TR-001 to CC-TR-010 in exact arithmetic, except CC-TR-008, which is a high-precision numerical check and labelled so.
It names source, target and assumptions and requires zero differences. The spin reductions [`CC-EQ-116`](../derivations/cc/cc.md#cc-eq-116), [`CC-EQ-117`](../derivations/cc/cc.md#cc-eq-117) and the nine choices [`CC-EQ-122`](../derivations/cc/cc.md#cc-eq-122) are compared entry by entry, with different numbers of orbitals for the two spins, so that a sum over the wrong set cannot pass. Coefficients are complex integers unless the statement is for real orbitals; $f$ is never diagonal by accident, and $f_{IA}\ne0$ except in the comparisons that need it.
Identities in a finite number of orbitals are evidence for the sizes run. The residual is a polynomial in integrals and amplitudes, so that a comparison at random values rejects a wrong coefficient with near certainty but is not a proof.

<a id="independent-verifier"></a>
## Independent verifier

[`tools/reference/cc-oracle.py`](../../tools/reference/cc-oracle.py) (part A) uses the Python standard library and `mpmath`. Determinants are bit patterns; operators act one at a time. For given $h$, $(pq|rs)$, occupations and amplitudes it evaluates

- $e^{-\hat T}\hat He^{\hat T}|0\rangle$ by applying the operator series, and its projections [`CC-EQ-003`](../formulation/cc/cc.md#cc-eq-003);
- $W$ as projections of $[\hat V,\hat T_2]$, $\hat T_3$ from it, and the three expectation values [`CC-EQ-112`](../derivations/cc/cc.md#cc-eq-112), with the linear equations [`CC-EQ-030`](../formulation/cc/cc.md#cc-eq-030) for a nondiagonal Fock matrix;
- the full CI matrix in the same space for the order test.

It contains **no** working equation, dressing, spin block, closed-shell formula or intermediate. The C++ library receives the same $h$, integrals and amplitudes through the test backend, so every element of the residual is compared away from the solution.
Comparison at convergence only would be weak: an error that vanishes at the solution, or one compensated in the energy, passes it.

- **Exact set.** Small integers or dyadic fractions for which every intermediate and every result is representable in binary32; only then equality is required. This covers blocks, ladder and residual. Divisions, thus steps and triples energies, are in general not exact:
  they are compared with the rational result within a rounding bound. The numerators $W$, $U$ can be exact.
- **End to end.** Active orbitals, Fock matrices, integrals and converged amplitudes of a run are given to the verifier, which recomputes residual and energy in high precision. With a frozen core it receives all orbitals of both spins and the frozen numbers, or one folded matrix per spin; a single folded matrix is in general right only for equal cores. The library offers them to tests; the executable writes no amplitudes.

Each fixture records input, seed, precision, provenance and the command that makes it.

<a id="analytic-cases"></a>
## Exact cases

| Case | Expected | Verifies |
| --- | --- | --- |
| Two electrons: H2, HeH+, He triplet by UHF and ROHF | CCSD equals the full CI root of the same sector that overlaps with the reference and to which the solution belongs; $E_{(\mathrm T)}=0$ exactly | Terms with at most two **different** holes, the ring terms included. Not tested: whatever needs more than two different holes |
| Two electrons, $t_1=0$, one $t_{12}^{ab}=x$ and one $\langle12\Vert ab\rangle=y$, both nonzero | The four classes quadratic in $\hat T_2$ separately ([`CC-EQ-118`](../derivations/cc/cc.md#cc-eq-118)): the ring terms give $2yx^2$ and all classes $-yx^2$ | Factor and sign of the quadratic ring terms already with two holes. With $x=0$ or $y=0$ it shows nothing |
| Three and four electrons, all holes different | Residual against the verifier | The remaining quadratic terms |
| One electron; empty beta spin; no virtual alpha orbital | Zero or reduced blocks, no failure | Empty index sets |
| Two active electrons after freezing, RHF | Equal to the corresponding full CI root of `mahoqc-ci` with the same core | [`CC-EQ-025`](../formulation/cc/cc.md#cc-eq-025) |
| Two active electrons after freezing, ROHF triplet (no active beta electron) | Equal to the full CI root of the verifier in the active spaces of the two spins. Not compared with `mahoqc-ci`, whose core is another one | Same, with two cores |
| Different cores of the two spins, three active electrons, $f_{ia}\ne0$; complex orbitals | Reference energy, every active residual and the triples numerators equal those of the verifier with **all** orbitals and no amplitude on a frozen one | [`CC-EQ-025`](../formulation/cc/cc.md#cc-eq-025) per spin |
| Two copies far apart as a product model ($h$, $V$ without coupling) | For the solution made of the two separate ones: residual zero, energies add for CCSD and for (T), mixed amplitudes zero | Unlinked terms |
| Model of four electrons in four orbitals; one- and two-site models | Residual against the verifier; energy against full CI with the difference recorded | Interface without AO integrals |
| Second evaluation of the solver, thus the first step from $t=0$ | See [below](#first-step) | Step, denominators, energy |

The product model tests size-consistency exactly. A run of two distant molecules has the remaining electrostatic interaction and is only a plausibility check, for closed-shell fragments.

<a id="first-step"></a>
**First step.** The energy of evaluation 2 equals the M6 energy, spin component by spin component, **only** if $f_{ia}$ is exactly zero, the diagonal energies and the frozen core are the same and M6 omits no integral that is kept here. After an SCF $f_{ia}$ is small but not zero. The test therefore uses a
model with $f_{ia}=0$ exactly, or takes the doubles alone from a converged RHF or UHF run and allows for the rounding of integrals and denominators. Counter-case: with $f_{ia}\ne0$ the energy of evaluation 2 contains $\sum f_{IA}t_I^A$ and the products of singles
([`CC-EQ-011`](../formulation/cc/cc.md#cc-eq-011)) and must differ from the doubles part by exactly these terms.

<a id="invariances"></a>
## Invariances and equalities

| Check | Detects |
| --- | --- |
| RHF, `closed_shell` against `spin_orbital`: energy, parts, norms, amplitudes at the same input; energies of runs converged to the same solution within the [tolerance](#precision) | Every closed-shell factor |
| UHF on a closed-shell solution against RHF | Spin loops, if UHF converges to the same determinant |
| ROHF and UHF of the same determinant with the same occupied spaces per spin, for example one electron alone or a model built so. The spaces are compared first; $f^{\alpha}_{\mathrm{cv}}=0$ by itself is not enough. All electrons and frozen core | Reference handover; one freezing rule for UHF and ROHF |
| Rotation inside active occupied and virtual spaces, per spin | CCSD energy unchanged, residual covariant ([`CC-EQ-108`](../derivations/cc/cc.md#cc-eq-108)). For (T) invariance only with [`CC-EQ-030`](../formulation/cc/cc.md#cc-eq-030); the diagonal shortcut must differ on the selected nondegenerate mixing witness of the [mutation test](#mutations), not on every rotation |
| Semicanonical step from a different orbital order, or after rotations of the ROHF orbitals inside the closed, the open and the virtual class; all electrons and frozen core | Frozen spaces, CCSD and (T) unchanged |
| Semicanonical step with two coupled copies of a one-dimensional species, and with coupled copies of a degenerate species | Blocks diagonal after the step, partners rotated alike, (T) equal to symmetry off. A step inside each copy only must fail the reduction test |
| ROHF frozen core: folded operator of each spin; frozen spaces of the two spins different in a case with core–open coupling | [`CC-EQ-025`](../formulation/cc/cc.md#cc-eq-025); order of diagonalization and freezing |
| `t1_diagnostic` [`CC-EQ-036`](../formulation/cc/cc.md#cc-eq-036): both RHF formulations and both models; independent rotations inside each space; a noninteracting copy added in the product model; frozen electrons | Equal values; unchanged; unchanged; not counted in $N_{\mathrm{corr}}$ |
| `t1_diagnostic` in special cases: one spatial amplitude $x$ and two correlated electrons; no virtual orbital; no correlated electron; UHF and ROHF | $\lvert x\rvert/\sqrt2$, while `singles_norm` is $\sqrt2\lvert x\rvert$; zero; null; null |
| Spin exchange: alpha and beta interchanged in the test backend | Blocks $\mathcal L$, $\mathcal N$ |
| Symmetry on and off, a conjugate pair of species with coupled copies included | Labels, partners; the flag of the pair; forbidden amplitudes |
| Library limit at the planned bytes and far above | Bit-identical energies; refusal one byte below |
| `memory_mib` at the planned bytes rounded up to whole MiB, and one MiB less | Accepted; refused, if at least 1 MiB remains to be given |
| `diis_size` 0, 1, 2 and 8, on systems where all converge to one solution | Extrapolation; the energies agree within the [tolerance](#precision). Iteration counts may differ |
| Order of evaluation: energy [`CC-EQ-007`](../formulation/cc/cc.md#cc-eq-007) against [`CC-EQ-011`](../formulation/cc/cc.md#cc-eq-011) at arbitrary amplitudes | Dressed Fock matrix, exchange with a nonsymmetric density |

<a id="order-test"></a>
## Order test of the triples

A model $\hat H(\lambda)-E_{\mathrm{ref}}=\hat F_0+\lambda\hat H_1$ with three to four electrons, where $\hat H_1$ is the normal-ordered two-body operator and, in the ROHF pattern, the off-diagonal Fock elements. The orders are 4 for CCSD and 5 for CCSD(T); they are **not** relaxed when a run does not show them.
All of the following is fixed before the run:

- Fixtures whose leading coefficients do not nearly cancel: the errors divided by $\lambda^4$, respectively $\lambda^5$, tend to a value recorded with the fixture. A fixture that fails this is replaced by one chosen on the size of these coefficients, not on the outcome of the test.
- Compute absolute errors $\varepsilon_m$ against the reference-connected full CI root at $\lambda_m=2^{-m}$ for $m=4,\ldots,12$. For $m=4,\ldots,11$ use $s_m=\log_2(\varepsilon_m/\varepsilon_{m+1})$. A slope is *resolved* if at each endpoint the error is positive and exceeds $10^6$ times its absolute change on doubling the digits.
- Try 45, 90 and 180 working digits in order, with twice the respective digits for the check only. Escalate unresolved slopes; an unresolved slope at the last precision fails.
- Require two consecutive resolved slopes within 0.1 of the target for each run; otherwise fail and investigate without changing the limits.

| Run | CCSD | CCSD(T) | without the Fock term | without the $t_1$ term |
| --- | ---: | ---: | ---: | ---: |
| Off-diagonal $f$ of the ROHF pattern, $\propto\lambda$ | 4 | 5 | 4 | 4 |
| Control: $f_{IA}=0$ | 4 | 5 | 5 | 5 |

The control shows that the case without $f_{IA}$ proves nothing about these two terms. The test is a statement on orders and does not select one of several completions of higher order; the coefficients are tested by the verifier.

<a id="mutations"></a>
## Mutations

A test counts as evidence only if it fails for the fault that it is meant to detect. The table is the minimum. Each fault is put into a copy of the code or of the test backend with the inputs fixed as stated. "Blind" names a case in which the fault has no effect for a stated reason; it is run where that is cheap, and it is not a claim about all systems.

| Fault | Detected by, with fixed input | Blind |
| --- | --- | --- |
| Density transposed in the exchange part of `fock` | Residual with $t_1\ne0$; `fock` alone with a complex Hermitian density | $t_1=0$ with a **real symmetric** density |
| Factor one half missing in a ring intermediate | Ring witness with two electrons, $x,y\ne0$; residual with four different holes and particles | $\hat T_2=0$ |
| Unlike-spin term $\mathcal L$ missing, or with the other sign | $\alpha\beta$ block | same-spin blocks |
| Sum of an $\alpha\beta$ term over the set of the other spin | $o_{\alpha}\ne o_{\beta}$, $v_{\alpha}\ne v_{\beta}$ | equal sets |
| Fock term in $U$ missing | Numerators with $f_{AI}\ne0$; order test | exactly $f_{ia}=0$ |
| $t_1$ term in $U$ missing | Numerators with $t_1\ne0$ | $t_1=0$ |
| Delete or reverse one nonzero entry of the mixed-block expansion | For each such entry choose fixed data on which its signed contribution is nonzero; compare the corresponding numerator. Check structural zeros separately against spin selection and inject a spurious nonzero term there | equal-spin blocks for a mixed-block-only fault |
| Diagonal denominators in orbitals that are not semicanonical | Reference solution of [`CC-EQ-030`](../formulation/cc/cc.md#cc-eq-030) after a chosen rotation that mixes two **nondegenerate** levels, with several triples and $W\ne0$ | rotation inside a degenerate level; one triple alone |
| Rotation inside each copy only | Two coupled copies: reduction test | uncoupled copies |
| Reduction skipped for a spin without virtual orbitals; reduction limit of one spin used for both: two separate faults | The two cases with one spin at the end of the [reference limits](#precision) | both classes present in each spin; equal limits |
| Outer amplitude $u_{kj}^{bc}$ in place of $u_{jk}^{bc}$ with $\mathcal D$, or the other sign of the quadratic part of $\mathcal D$ | Closed-shell doubles with $o,v\ge2$ and $t_{ij}^{ab}\ne t_{ij}^{ba}$ | first fault only: $o=1$ or $v=1$ |
| Core frozen before the semicanonical step | CH2, ${}^3B_1$, ROHF, `frozen_core` 1: $-39.044111$ (CCSD) and $-39.045881$ (CCSD(T)) instead of the [published](#published-ch2) $-39.044087$ and $-39.045856$; ROHF model with coupling between core and active orbitals | no frozen core; RHF and UHF |
| Core of one spin used for both, in the density or in the folded operator | ROHF or UHF with different cores: reference energy and residual | equal cores; no core |
| Roothaan energies used as $\epsilon^{\sigma}$ in the triples | **Denominators** and $E_{(\mathrm T)}$, at fixed orbitals and amplitudes with spectra that differ | $W$ and $U$, which contain no energies |
| Defect measured in the SCF orbitals, before the step, or with the occupied–virtual block | ROHF with strong open-shell exchange and a clear core: the run must be accepted | RHF |
| Energy altered after the SCF (RHF, UHF) or after the step (ROHF); last frozen and first active level of one spin only closer than $g$ | defect or reduction test; gate at the cut of this spin: refusal | second fault only: no cut |
| $W$ and $W+U$ divided by their maxima in the triples sum | Disjoint maxima with a representable overlap contribution, binary32 | maxima at the same element |
| Weight of $i=j>k$ | Closed shell against spin blocks with $o\ge2$ | $o=1$ |
| $Y$ in place of $X$ over occupied columns in the projections of the ladder | $\mathcal W_{klij}$ and singles with $t_1\ne0$ | $t_1=0$ |
| $Q_{ik}(k,a)$ left out, or the pair with exchanged holes not used | Closed-shell singles with $o\ge2$ and a nonsymmetric $t_{ik}$ | second fault only: $o=1$, where no such pair exists |
| Frozen orbitals missing in the density, or counted twice | Folded core | no core |
| `t1_diagnostic` with both spins counted, with electron pairs counted, or with the electrons before freezing: three separate faults | One amplitude and two electrons; the same; a frozen core. The first two give the same wrong factor and are not told apart by the value | third fault only: no core |
| Same-spin residual not antisymmetric | Elementwise comparison | energy |
| Condition on DIIS removed | Constructed singular and ill-conditioned histories: a rejection must be reported | well-conditioned history |

<a id="precision"></a>
## Precision and tolerances

**Kinds of comparison.** Exact set: equality, as defined [above](#independent-verifier). Rounding: a bound $c\,e\,m\,s$ with $m$ the number of accumulated products and $s$ the scale of the terms, measured before it is fixed; the largest clean value and the smallest value of a planned fault are recorded with every limit.

**Converged energies.** The error is of first order in the residual with a factor given by the inverse Jacobian ([`CC-EQ-115`](../derivations/cc/cc.md#cc-eq-115)). The last steps of an iteration do not bound this factor and are not used as a limit. Instead an independent reference is made: the same solution, converged in a higher precision with much tighter thresholds, identified by its
amplitudes and checked by the verifier. The tolerance of a case is a stated rounding part plus a calibrated part from the measured errors, and it must separate the clean value from the planned faults. Limits are not raised to make a case pass without a stated cause.

**Attainable accuracy** (part B for the solver, D for the reference, E for the triples, G as a whole), for every type and several sizes; results are recorded even where they are unfavourable:

| Measurement | Purpose |
| --- | --- |
| Smallest residual and energy change reached with thresholds far below the default | Floors; whether the provisional defaults hold, **binary32 included** |
| Residual and energy of the final amplitudes, recomputed in high precision | Error of the reported residual; true error against the tight reference |
| Successful binary32 runs of small molecules | The default thresholds are usable |
| One double with denominator $-1$, equal diagonal energies and coupling $5\cdot10^{-5}$ hartree in binary32 | Both tests pass in evaluation 2 far from $t=-1$: the documented limit of the stopping rule. Recorded, not hidden by a smaller coupling |
| Tight thresholds on selected exact and stagnating fixtures | Exact convergence when both gates pass; otherwise `not_converged` at the limit on the stagnating fixture, with the internal trace inspected by the test |
| Only the residual test fails; only the energy test fails | Each prevents convergence alone |
| `max_iterations` reached; convergence at exactly the last evaluation | `not_converged`; success |

**DIIS.** Use constructed rejected histories and a nonfinite extrapolate to test retry, including fallback to the newest plain step. An all-zero history keeps only the newest pair. A common extreme rescaling of a well-conditioned history must preserve its coefficients within rounding tolerance. Check `diis_pairs` on successful rows. A nonfinite plain step or corrected plain vector is a failure.

**Reference limits.** One test for each failure of its own: SCF accuracy, metric, each of the three ROHF conditions with a determinant that is not stationary in this block only, reduction and metric after the step, gap, separation at the cut and split copy for each spin alone, denominator. Order: a nonstationary ROHF determinant is refused before the step, a small gap before a bad cut. No cut and an empty side give null.
With alpha fully occupied and beta partly occupied, couple two alpha occupied copies and require reduction and selection of the correct alpha core despite the null alpha gap. Perturb one spin's reduction beyond its own limit only.

**Range.** Norms and Gram matrices of vectors near both ends of the range; $W$ so small that $W^2$ is below the smallest number, with a small gap, compared with higher precision; overflow and nonfinite input refused; a lost product in a plain sum within its local bound.
Test zero factors, cancellation of the total with nonzero components, and disjoint maxima with a representable overlap contribution; require the high-precision result within tolerance or the specified range refusal, never silent loss.

**Memory.** Planned bytes against hand-computed values of the [design](../design/cc.md#memory), for equal, unequal and empty spins, `diis_size` 0, 1 and 8, and for complex numbers; the live counter within the plan of each phase; no allocation before a refusal; CCSD arrays released before the triples; checked overflow of the counts. The number of slices and of forbidden requests is counted on the test backend.

**Forbidden amplitudes.** Clean values per type and a perturbed orbital that breaks the symmetry ([part G](#forbidden-calibration)).

<a id="published-values"></a>
## Published values

Water, cc-pVDZ, all electrons, $R=1.84345\,a_0$ and $2R$, 110.565° ([MEST](../references/bibliography.md#helgaker-jorgensen-olsen-mest), pp. 168, 189 and 673). The
source gives the distances in bohr; the regression cases read the same geometry from XYZ files in angstrom, converted with the CODATA 2022 value of the bohr.

| Hartree | $R$ | $2R$ | Use |
| --- | ---: | ---: | --- |
| CCSD | -76.238116 | -75.929633 | External reference, compared to half a unit of the last printed digit plus the [tolerance](#precision) |
| Full CI | -76.241860 | -75.951665 | Context only |
| CCSD(T) | figure only | figure only | No comparison of digits |

Both CCSD values are stated on p. 673 and follow independently by adding the entries of tables 5.5 and 5.11. Figure 14.10 is only qualitative here.

<a id="published-ch2"></a>
**CH2, carbon 1s frozen.** Direct references, ROHF included, of parts D (CCSD), E (CCSD(T)) and G (regression), with `frozen_core` 1. [Bauschlicher and Taylor (1986)](../references/bibliography.md#bauschlicher-taylor-1986), table I, give the basis (26 Cartesian functions; the exponent of the carbon d function differs between the states) and the geometries in bohr (the regression cases use the same coordinates converted to angstrom), and table II the SCF and full CI energies.
[Watts, Gauss and Bartlett (1993)](../references/bibliography.md#watts-1993), table I, p. 8727, give the coupled-cluster energies for the same data. The basis is entered as inline shells with `functions: cartesian`.

| Hartree | SCF | CCSD | CCSD(T) | Full CI (context) |
| --- | ---: | ---: | ---: | ---: |
| ${}^3B_1$, UHF | not printed | -39.044170 | -39.045900 | -39.046260 |
| ${}^3B_1$, ROHF | -38.927947 | -39.044087 | -39.045856 | -39.046260 |
| ${}^1A_1$, RHF | -38.886297 | -39.023639 | -39.026310 | -39.027183 |

- *Integer part of the singlet.* Table I of the second paper prints the singlet energies, its full CI value included, with the integer part $-38$. The first paper gives $-39.027183$ for the same full CI energy, and the energy separations of the two states printed in the second paper also require $-39$. The values are read with $-39$.
- *ROHF.* The published energies use semicanonical orbitals over all occupied orbitals, from which the core was then taken (p. 8726). This is the [order of MahoQC](../design/cc.md#reference), so the comparison is direct. Freezing first gives, in our own calculation and not in the paper, $-39.044111$ and $-39.045881$, about $2.5\cdot10^{-5}$ hartree lower, which this comparison must reject ([mutation](#mutations)).
- *Full CI* is context only and no target for coupled cluster. Watts, Gauss and Bartlett (p. 8726) state that the frozen orbitals of their ROHF calculations differ from those of the full CI calculations of the first paper.
- The comparison is to half a unit of the last printed digit plus the [tolerance](#precision). An earlier [scratch calculation](../notes/cc/m9-cc-notes.md#scratch-checks) reproduced the values; it is not verification evidence for the code.

**Other published numbers.** [Scuseria, Lee and Schaefer (1986)](../references/bibliography.md#scuseria-1986) give closed-shell CCSD correlation energies of H2 and BH at stated distances; they can be used once their scaled double-zeta basis has been identified exactly. [Scuseria, Janssen and Schaefer (1988)](../references/bibliography.md#scuseria-1988) give timings for water, no energies.
The ionization and binding energies of the other papers need further basis or state data. No other absolute CCSD(T) energy is taken from the papers.

For water at $2R$ CCSD(T) is expected **below** full CI; the regression case keeps this. Whether the orbital basis of the water calculations in the book is identical to ours is supported by the Hartree–Fock energies: those derived from tables 5.5 and 5.11 agree within one unit of the last printed digit.

<a id="regressions"></a>
## Regression cases and samples

[`regressions/M000009/`](../../regressions/M000009/README.md) holds the planned cases ([results](#record-part-g)); names without the prefix `cc-`:

| Planned | Cases |
| --- | --- |
| Water, both distances, both models, both formulations, frozen core | `water-r-*`, `water-2r-*`, five each |
| [CH2](#published-ch2) in both states | `ch2-triplet-uhf`, `ch2-triplet-rohf`, `ch2-singlet-rhf`, `ch2-singlet-blocks` |
| A radical by UHF and by ROHF with $f_{ia}\ne0$, all electrons and frozen core | `nh2-uhf-*`, `nh2-rohf-*` |
| A triplet by ROHF | `ch2-triplet-rohf`, `o2-rohf-core` |
| Two electrons against full CI; an empty beta spin | `h2-rhf-fci`, `h2-uhf-triplet`, with `ci-h2-singlet-fci` and `ci-h2-triplet-fci` of `mahoqc-ci` |
| A linear molecule; an atom | `n2-rhf-core`, `o2-rohf-core`; `n-rohf-core`, `li-rohf-binary128` |
| A larger ROHF case with the Fock term of (T) for equal spins, added after the review of part E | `o2-rohf-core` |
| binary128; MPFR | `li-rohf-binary128`; `lih-rhf-mpfr` |
| `not_converged`; split core; closed shell with UHF; memory limit | `water-rhf-exhausted`; `methane-split-core`; `nh2-uhf-closed`; `water-r-memory` |

Self references record commit, type and constants. [`samples/M000009/`](../../samples/M000009/README.md) holds one input per reference and one with frozen core, without values. The cases of M0 to M8 must pass unchanged at closure; they [did](#closure-run).

<a id="external-cc"></a>
## Black-box comparison with PySCF

Only the documented user interface is used; its source is not read, and a discrepancy is resolved from the formulation. Basis data are passed explicitly, as in the earlier milestones.
The section up to the results was written on 2026-12-25 **before the first run**; systems, settings and limits were not changed afterwards.

**What the documentation says.** PySCF 2.15.1; pages read on 2026-12-25: the guides to [coupled cluster](https://pyscf.org/user/cc.html), [MP2](https://pyscf.org/user/mp.html) and [SCF](https://pyscf.org/user/scf.html), the [quickstart](https://pyscf.org/quickstart.html), the [list of features](https://pyscf.org/features.html), the API pages of [`pyscf.cc`](https://pyscf.org/pyscf_api_docs/pyscf.cc.html) and [`pyscf.mp`](https://pyscf.org/pyscf_api_docs/pyscf.mp.html), and the paper [arXiv:2002.12531](https://arxiv.org/abs/2002.12531). No source link was followed.

| Question | Answer of the documentation |
| --- | --- |
| Convergence | `conv_tol`, "converge threshold", default 1e-7, and `conv_tol_normt`, threshold "for norm(t1,t2)", default stated as 1e-5 in the text and as 1e-6 for `UCCSD`; `max_cycle`, default 50; `converged` after the run. Whether the norm is that of the amplitudes, of their change or of a residual is **not said**. Two settings are therefore run, and the change between them is limited |
| Frozen orbitals of UHF | An integer freezes "the inner-most orbitals", a list gives numbers from zero. Two different lists for the spins are documented for a UHF reference in density-fitted MP2 only. `UCCSD.get_frozen_mask()` returns the masks "for the unrestricted reference orbitals", false for a frozen orbital. The integer is used, and the masks must show the lowest orbital of each spin |
| ROHF in CCSD | **Not documented.** The coupled-cluster pages name restricted, unrestricted and general references and never ROHF; the quickstart says that CCSD and CCSD(T) can be done for closed and open shells |
| ROHF in (T) | **Not documented:** neither the orbitals nor the Fock terms. Semicanonical orbitals are mentioned for ROHF-MP2 only |

ROHF is therefore **not compared**, and nothing is concluded from numbers. This is a gap of the comparison, reported to the owner, who accepted it on 2026-12-26; the evidence for ROHF is that of the [published CH2 energies](#published-ch2) and the verifier.

| Quantity | Comparison |
| --- | --- |
| RHF and UHF: Hartree–Fock energy, CCSD correlation and total energy, (T) correction, CCSD(T) energy, with and without frozen core | Compared |
| ROHF-CCSD and ROHF-CCSD(T) | Not compared, see above |
| Residuals, amplitudes | Not compared; phases and layout are not part of the user interface |

**Systems and settings of [`compare-cc.py`](../../tools/blackbox/compare-cc.py).** Seven inputs of the [regression cases](../../regressions/M000009/README.md): water in cc-pVDZ at $R$ and $2R$, each with all electrons and one frozen pair; N2 in 6-31G with two frozen pairs; NH2 in 6-31G by UHF with all electrons and with one frozen orbital of each spin.
Water at $2R$ is a case with large amplitudes, N2 has degenerate orbitals, NH2 has triples of equal and of mixed spins.

- *Same problem.* As in [M7](ci.md#external-ci): the projected positions of MahoQC in bohr, its basis data, the signed AO map calibrated for s, p and d, external symmetry off, overlap and kinetic matrices equal to 1e-10 of their largest element, full rank.
- *Same determinant.* The external SCF starts from the density of MahoQC, so it is no independent search. `conv_tol` 1e-13 and `conv_tol_grad` 1e-11, at least as tight as the 1.46e-11 of MahoQC; each occupied projector, and each frozen one, within 1e-7 in the overlap metric.
- *CCSD.* `RCCSD` or `UCCSD` with (`conv_tol`, `conv_tol_normt`) = (1e-11, 1e-9) and then (1e-13, 1e-11), 200 cycles; both must report convergence. The second pair is below the MahoQC thresholds of 4.8e-12 and 1.46e-11 hartree as numbers; since the meaning of the norm is open, all energies must change by at most 1e-9 hartree between the two.
- *Limit.* 1e-8 hartree for each of the five energies, as in [M6](mp2.md#external-mp2) and M7: more than 100 times the sum of all stopping thresholds, and far below any effect of interest: the smallest frozen-core effect on the correlation energy of these systems is about 1e-3 hartree. An empirical budget and no bound.

<a id="run-time"></a>
## Run time

The [time rules](README.md#test-run-time) hold. Tests of a part use at most three active occupied orbitals per spin in software arithmetic; triples in MPFR use one hole triple class per spin block. The two water cases run in binary64 only.
Per part only its own tests and those of changed code run, in every build configuration; a default test takes at most about 30 seconds, larger sizes are long tests.
Every new test has mutation evidence. If existing code changes, the outputs of all programs that use it ([list](../design/cc.md#modules)) are compared with the previous commit over the regression and sample inputs by running the programs. Regression tests and whole suites run once, at closure.

<a id="coverage"></a>
## Coverage of the normative equations

| Equations | Evidence |
| --- | --- |
| [`CC-EQ-001`](../formulation/cc/cc.md#cc-eq-001)–[`CC-EQ-003`](../formulation/cc/cc.md#cc-eq-003) | Definition; verifier |
| [`CC-EQ-004`](../formulation/cc/cc.md#cc-eq-004)–[`CC-EQ-006`](../formulation/cc/cc.md#cc-eq-006) | CC-TR-001; AO backend against direct sums |
| [`CC-EQ-007`](../formulation/cc/cc.md#cc-eq-007)–[`CC-EQ-011`](../formulation/cc/cc.md#cc-eq-011) | CC-TR-002; verifier elementwise; two forms of the energy |
| [`CC-EQ-012`](../formulation/cc/cc.md#cc-eq-012)–[`CC-EQ-017`](../formulation/cc/cc.md#cc-eq-017) | CC-TR-003, with [`CC-EQ-116`](../derivations/cc/cc.md#cc-eq-116)–[`CC-EQ-118`](../derivations/cc/cc.md#cc-eq-118); verifier; unequal sets; spin exchange |
| [`CC-EQ-018`](../formulation/cc/cc.md#cc-eq-018)–[`CC-EQ-021`](../formulation/cc/cc.md#cc-eq-021) | CC-TR-004; equality of formulations; MEST values |
| [`CC-EQ-022`](../formulation/cc/cc.md#cc-eq-022), [`CC-EQ-023`](../formulation/cc/cc.md#cc-eq-023) | Equality of formulations; first step; DIIS tests; tight references |
| [`CC-EQ-024`](../formulation/cc/cc.md#cc-eq-024) | Not evaluated in M9; degree of the residual on a line tested |
| [`CC-EQ-025`](../formulation/cc/cc.md#cc-eq-025)–[`CC-EQ-027`](../formulation/cc/cc.md#cc-eq-027) | CC-TR-005, CC-TR-006, with [`CC-EQ-119`](../derivations/cc/cc.md#cc-eq-119); two different cores against the verifier; stationarity; coupled copies; order of the steps; published CH2 energies |
| [`CC-EQ-028`](../formulation/cc/cc.md#cc-eq-028)–[`CC-EQ-030`](../formulation/cc/cc.md#cc-eq-030) | CC-TR-007, CC-TR-008, with [`CC-EQ-120`](../derivations/cc/cc.md#cc-eq-120), [`CC-EQ-121`](../derivations/cc/cc.md#cc-eq-121); verifier; rotations; order test |
| [`CC-EQ-031`](../formulation/cc/cc.md#cc-eq-031)–[`CC-EQ-034`](../formulation/cc/cc.md#cc-eq-034) | CC-TR-007, CC-TR-009, with [`CC-EQ-122`](../derivations/cc/cc.md#cc-eq-122); equality of formulations |
| [`CC-EQ-035`](../formulation/cc/cc.md#cc-eq-035) | CC-TR-010, with [`CC-EQ-123`](../derivations/cc/cc.md#cc-eq-123); all four projections separately; triangular pairs |
| [`CC-EQ-036`](../formulation/cc/cc.md#cc-eq-036) | Definition; special cases and invariances; equality of formulations; mutations |

<a id="record"></a>
## Record

<a id="record-part-a-first-step"></a>
### Part A, first step: neutral interfaces (2026-12-24)

Implemented by Pi, Claude Opus 5.6; [reviewed, judged and corrected](#record-part-a-fixes). Scope: the three [neutral interfaces](../design/cc.md#neutral-interfaces) taken out of `posthf` and `scf`. This step implements no coupled-cluster equation.

**Tests of the interfaces**, with values worked out by hand, for every enabled real type and with MPFR at 256 and 512 bits:

| Test | Checks |
| --- | --- |
| [`posthf-reference`](../../modules/posthf/tests/test_reference.cpp) | Last history row; defects with exact norms, also where squares leave the range; defect against given energies; gaps with empty classes, zero and negative values; core sets, cut gaps, no cut, an unresolved cut as a value, split copies, spins with different energies; every status |
| [`posthf-rank`](../../modules/posthf/tests/test_rank.cpp) | [`MP2-EQ-008`](../formulation/mp2/mp2.md#mp2-eq-008) for C2v (all 35 multisets), C3v, a conjugate pair of C3, atoms and linear molecules in every order of the four species, ranks zero included; every status, the two of the allowance only in binary32 and binary64, whose group orders fit |
| [`scf-extrapolation`](../../modules/scf/tests/test_extrapolation.cpp) | [`DII-EQ-002`](../formulation/scf/hartree-fock.md#dii-eq-002) for one, two and eight vectors, since 2026-12-28 also for the [largest order of each type](scf.md#diis-history); scaling by powers of two without any change; the zero Gram matrix; every rejection except a failure of the eigensolver, which was not provoked; order of the rules; shapes |

**Test runs.** The three tests and the existing tests that reach the changed code (SCF, MP2, symmetry species and composition, SCF gradient, CI orbitals and replay), once per tree; no complete suite and no regression test was run:

| Build | Tests passed |
| --- | --- |
| GCC Debug with sanitizers, binary32 and binary64 | 29 of 29 |
| Clang Release, binary32 and binary64 | 29 of 29 |
| GCC Debug with sanitizers, all types | 56 of 56 |
| GCC Release, all types | 56 of 56 |

**Unchanged outputs.** Commit `984bdcf` and the working tree, both GCC Release with binary128 and MPFR: 350 of 350 runs over the regression and sample inputs are identical in exit status, standard error, output document (without revision, version, times and data directory) and all 1069 files written.
By program: `mahoqc-ci` 185, `mahoqc-scf` 102, `mahoqc-mp2` 42, `mahoqc-symmetry` 9, `mahoqc-frequencies` 4, `mahoqc-optimize` 4, `mahoqc-scf-gradient` 4. 299 runs succeed and 51 are refusals. Each input ran with its own type and the types that have a self-reference, from M6 on also with binary128 and MPFR.
This shows that the extraction changed nothing for these inputs; it is not evidence that the values are right.

**Mutations** on a scratch copy (GCC Release, binary32 and binary64); all 15 are detected:

| Mutation | Failing test |
| --- | --- |
| Core gap, reference gap: value equal to the limit accepted (2) | `mp2-energy` |
| Reference gap, core gap of beta taken from the alpha energies (2) | `mp2-energy` |
| Last frozen and first active orbital exchanged, in the gap and in the set (2) | `posthf-reference`, `mp2-energy` |
| Split copy not detected | `posthf-reference` |
| Rank larger by one | `posthf-rank`, `mp2-blocks`, `mp2-energy` |
| Gram matrix not scaled | `scf-extrapolation` |
| Rule removed: scale; both finiteness tests; finiteness after the scaling; affine sum; residual (5) | `scf-extrapolation` |
| Rule removed: conditioning | `scf-extrapolation`, `scf-typed` |

<a id="record-part-a-module"></a>
### Part A, module and backends (2026-12-24)

Implemented by Pi, Claude Opus 5.6; [reviewed, judged and corrected](#record-part-a-fixes). Scope: the module `cc` with [amplitudes](../design/cc.md#amplitudes), the [contraction interface](../design/cc.md#contraction-interface), the [AO backend](../design/cc.md#ao-backend) and the dense backend of the tests. No residual, energy or solver is implemented. This record is evidence of implementation correctness for the contractions only.

| Test | Checks |
| --- | --- |
| [`cc-contraction`](../../modules/cc/tests/test_contraction.cpp) | AO backend against [direct sums](../../modules/cc/tests/dense_backend.hpp), for every enabled real type: `fock` [`CC-EQ-006`](../formulation/cc/cc.md#cc-eq-006) with nonsymmetric densities, and equal to `scf::spin_fock` for symmetric ones; `block` for all sixteen tag patterns, five of them refused; `pair_ladder` [`CC-EQ-035`](../formulation/cc/cc.md#cc-eq-035) with 0, 2, 32 and 65 pairs, all four projections, one buffer; `hole_slice` for every hole. All in the four orders of the two spins, dressed by [`CC-EQ-004`](../formulation/cc/cc.md#cc-eq-004), with different numbers of orbitals and with empty classes. Pairs that are not sent, for the closed shell and equal spins; the singles of [`CC-EQ-123`](../derivations/cc/cc.md#cc-eq-123) from both mixed projections against slices; refusals for both backends; amplitudes. With MPFR also at 512 bits |
| [`cc-dense-backend`](../../modules/cc/tests/test_dense_backend.cpp) | Dense backend, real and `std::complex` (binary32 and binary64), against integrals over spin orbitals from four one-index transformations: `fock` with nonsymmetric and with Hermitian densities, Hermiticity, $\sum_{\sigma}\mathrm{tr}\,\mathcal F^{\sigma}D^{\sigma}$ against the sums over orbitals, blocks, slices, ladder; number of requests. The complex Hermitian density tells the transposed exchange apart; the real symmetric one does not, as [stated](#mutations) |
| [`cc-workspace`](../../modules/cc/tests/test_workspace.cpp) | Guard elements behind the stated workspace unchanged, no use of `operator new` during a call, stated sizes within the [memory table](../design/cc.md#memory) |
| [`cc-module-boundaries`](../../modules/cc/tests/check_module_boundaries.py) | Linked and included modules agree and are permitted |

**Comparison.** All data are small integers and all comparisons are exact; there is no tolerance. With orbital coefficients of at most 1, amplitudes of at most 2 (4 for equal spins) and tensor elements of at most 8, a bound on the partial sums is $2^{20}$, below the $2^{24}$ up to which binary32 holds every integer. The rounding of non-integer data is that of the matrix products and is not measured here. The tensors have the permutation symmetry of the contract only; the test looks for one other symmetry, $(\mu\nu\vert\lambda\kappa)=(\mu\lambda\vert\nu\kappa)$, and requires that it fails.

**Test runs**, only the tests named here, once per tree after the last change of the code; times on a shared host:

| Build | Tests passed | Longest test |
| --- | --- | --- |
| GCC Debug with sanitizers, binary32 and binary64 | 4 of 4 | 1.8 s |
| Clang Release, binary32 and binary64 | 4 of 4 | 0.09 s |
| GCC Debug with sanitizers, all types | 5 of 5 | 14.0 s |
| GCC Release, all types | 5 of 5 | 0.5 s |

**Mutations** on a scratch copy (GCC Release, binary32 and binary64); all 25 are detected:

| Mutation | Failing test |
| --- | --- |
| Density transposed in the exchange part of `fock`: AO backend; dense backend (2) | `cc-contraction`; also `cc-dense-backend` |
| Beta density missing in the Coulomb part | `cc-contraction` |
| `block`: electrons exchanged; free indices exchanged without their strides; wrong partner of the hole (3) | `cc-contraction`, `cc-workspace` |
| `pair_ladder`: `R1` and `R2` exchanged | `cc-contraction` |
| Dense backend: `K1`, `K3` not conjugated (2) | `cc-dense-backend` |
| $Y$ in place of $X$ in the projection, first and second electron (2) | `cc-contraction` |
| Last pair of a batch left out; amplitudes of the first batch repeated; two projection buffers (3) | `cc-contraction` |
| Hole column off by one | `cc-contraction`, `cc-dense-backend` |
| Strides of `B` and `D` exchanged | `cc-contraction` |
| Refusal removed: more than two particles in `block`; particle tag, hole tag in `pair_ladder`; hole tag in `hole_slice`; upper end of the range of the hole (5) | `cc-contraction` |
| Stated workspace one element short: transformation; ladder (2) | `cc-contraction`, `cc-workspace` |
| Holes of a pair exchanged in the amplitudes | `cc-contraction` |
| A module linked and not used | `cc-module-boundaries` |

<a id="record-part-a-verifier"></a>
### Part A, verifier (2026-12-24)

Implemented by Pi, Claude Opus 5.6; [reviewed, judged and corrected](#record-part-a-fixes). Scope: the [independent verifier](#independent-verifier) [`cc-oracle.py`](../../tools/reference/cc-oracle.py), its fixture [`cc-fixture.txt`](../../modules/cc/tests/data/cc-fixture.txt) and the program of the [mathematical checks](#mathematical-checks), [`verify_cc.py`](../../tools/symbolic/verify_cc.py). Neither program reads the other. This is evidence of mathematical correctness; no residual of the library exists yet, so nothing here concerns the implementation. No exact comparison contradicted an equation of the formulation or the derivation.

**Fixture**: 27 cases, 22052 lines, 0.60 MB; the format is described in the header of `cc-oracle.py`. The exact values, input and results, are integers or dyadic fractions representable in binary32. Triples energies and full CI roots are not and are marked `numeric`, with 170 significant digits.
The cases are the two-electron witness with unlike and with equal spins; three and four electrons with different holes; different numbers of orbitals and electrons of the spins; one electron, an empty beta spin, no virtual alpha orbital; multiples of 1/4; complex data; triples with $f_{ia}\ne0$; closed shells with 2, 3 occupied and 2, 3 virtual orbitals and an amplitude that is not symmetric in $a$, $b$, one of them with a frozen orbital; complex triples of three beta and of two beta electrons; different cores of the two spins, real and complex; two active electrons with the full CI root and its amplitudes.
`--check` compares the text of the whole file and runs the checks below. `--evaluate` recomputes the cases of a file, for example the data of a run, in exact arithmetic. For the fixture the largest difference is zero for each exact kind (`reference`, `fock`, `energy`, `omega1`, `omega2`, `w`, `u`) and $2.4\cdot10^{-168}$ for the triples energies.
`--evaluate` does not compare the records `numeric fci` and `numeric solution`; only `--check` covers them. A given kind of result is compared also if the recomputed table is empty, that is, zero everywhere; only a kind that was not computed is left out.

**Facts that do not come from the verifier**, checked by it at every `--check`:

| Fact | Result |
| --- | --- |
| One electron, two orbitals, $h_{11}=1$, $h_{12}=2$, $h_{22}=5$, $t_1^2=3$. By hand: $E=1+2\cdot3=7$, $\Omega=2+(5-1)\cdot3-2\cdot3^2=-4$ | Equal |
| Two electrons, [`CC-EQ-118`](../derivations/cc/cc.md#cc-eq-118), one double $x$ and one integral $y$. By hand: $E=xy$, $\Omega=y^{\ast}-yx^2$. For $x=3$, $y=5$: $15$ and $5-45=-40$. For $x=1+2\mathrm i$, $y=3+\mathrm i$: $1+7\mathrm i$ and $16-10\mathrm i$ | Equal for spins $\alpha\beta$, $\alpha\alpha$, $\beta\beta$ |
| The full CI matrix is Hermitian and its element of the reference is $E_{\mathrm{ref}}$; $f$ equals the matrix elements of $\hat H$ with one electron removed, added or moved | Exact, all 27 cases |
| For two active electrons the amplitudes of a full CI vector solve the CCSD equations with the energy of the root | 41 roots; largest deviation $4.5\cdot10^{-214}$ at 220 digits |
| [One triple](#one-triple) with complex numbers, by hand: $W$, $U$ and the three expectation values | Equal |
| Three complex cases: the expectation values equal $\sum W^{\ast}t$ and $\sum U^{\ast}t$ over the unique triples, [`CC-EQ-112`](../derivations/cc/cc.md#cc-eq-112), with no further factor 1/36 | Exact |
| The four closed-shell cases are closed shells: spaces, $h$, the three blocks of integrals, $f$ with $f_{ia}\ne0$, singles, doubles and both residuals agree for the two spins; the doubles have pair symmetry, and those of equal spins are $t_{ij}^{ab}-t_{ij}^{ba}$; $t_{ij}^{ab}\ne t_{ij}^{ba}$ occurs; no amplitude on a frozen orbital; $W$ and $U$ agree after exchange of all spins | Exact |
| A vanishing pivot of the triples equations is refused, also with right side zero | Refused |
| Two systems without interaction: energy, residuals, $W$ and each of the three parts of the triples energy are those of the parts; mixed elements are zero | Exact, at arbitrary amplitudes |
| Rotation inside the occupied and the virtual orbitals of each spin: reference energy, CCSD energy and each part of the triples energy unchanged, with $f$ no longer diagonal | Exact |

<a id="one-triple"></a>
**One triple.** Holes $i,j$ of alpha and $k$ of beta, particles $a,b$ of alpha and $c$ of beta, diagonal energies $-1,-2,-3$ and $1,2,3$, thus the denominator $-12$. One double $t_{ij}^{ab}=1+\mathrm i$, one single $t_k^c=2-\mathrm i$, one alpha–beta integral $1+2\mathrm i$, one alpha–alpha integral $2+\mathrm i$ and $f_{ck}=2+\mathrm i$; only one product contributes to each quantity:

- $W=(1+\mathrm i)(1+2\mathrm i)=-1+3\mathrm i$ and $t=W/(-12)$;
- $U=(2-\mathrm i)(2+\mathrm i)+(1+\mathrm i)(2+\mathrm i)=5+(1+3\mathrm i)=6+3\mathrm i$, the $t_1$ part and the Fock part;
- expectation values: connected $W^{\ast}t=-10/12=-5/6$; $t_1$ part $5t=5/12-(5/4)\mathrm i$; Fock part $(1-3\mathrm i)t=(8+6\mathrm i)/(-12)=-2/3-(1/2)\mathrm i$; the real part of the sum is $-13/12$.

The numbers show a missing conjugation, a factor of $W$ or of one part, and a missing part of $U$.

**Mathematical checks**, `verify_cc.py`, standard library only:

| Transformations | Comparisons | Largest size |
| --- | --- | --- |
| CC-TR-001 to 007, 009, 010, and the excitation ranks and derivatives of CC-TR-008 | 282 exact, all differences zero; finite evidence. 20 controls that must differ, and do | 4 occupied and 4 virtual spin orbitals; spin blocks with 3, 2 occupied and 2, 3 virtual; closed shell with 3 and 3 |
| CC-TR-008, order test, numerical | 16 by default, 16 more with `--long` | 8 spin orbitals, 3 electrons; 4 electrons with `--long` |

Time 21 s of processor time and 24 s elapsed on a shared host, 27 s with `--long`.

**Order test**, by the rules fixed [above](#order-test), which were not changed. All slopes are resolved with 45 digits, checked with 90. Slopes of the last pair, $m=11$, and the limits of $\varepsilon/\lambda^{4}$ or $\varepsilon/\lambda^{5}$ recorded with the models:

| Model | CCSD | CCSD(T) | without the Fock term | without the $t_1$ term |
| --- | --- | --- | --- | --- |
| Three electrons, ROHF pattern | 4.000; $2.691\cdot10^{-4}$ | 5.000; $4.590\cdot10^{-6}$ | 4.000; $4.055\cdot10^{-5}$ | 4.000; $9.012\cdot10^{-5}$ |
| Three electrons, $f_{IA}=0$ | 4.000; $3.998\cdot10^{-4}$ | 5.000; $1.909\cdot10^{-5}$ | 5.000; $1.909\cdot10^{-5}$ | 5.000; $2.352\cdot10^{-5}$ |
| Four electrons, ROHF pattern | 4.000; $1.525\cdot10^{-4}$ | 5.000; $1.539\cdot10^{-5}$ | 4.001; $4.487\cdot10^{-6}$ | 4.001; $1.415\cdot10^{-5}$ |
| Four electrons, $f_{IA}=0$ | 4.000; $1.711\cdot10^{-4}$ | 5.000; $1.261\cdot10^{-5}$ | 5.000; $1.261\cdot10^{-5}$ | 5.000; $2.248\cdot10^{-5}$ |

The limits come from this program and only detect changes. Clarified in implementation (M9 part A): the orbital energy gaps of the two spins must differ. In the first four-electron model they were equal; reversal of all spins then changes the sign of $f_{IA}$ in the ROHF pattern, and the terms with $f_{IA}$ have no contribution of order 4, so that leaving them out is not seen. The levels were changed, and one seed was taken for both numbers of electrons: of 8001 to 8006 the one with the largest value of the smallest coefficient of the two ROHF patterns **together**; it need not be the best one for each pattern. This was done before the slopes of the final models were computed.
The full CI root of this test is computed inside `verify_cc.py`, not by the verifier.

**Mutations**, one fault at a time in scratch copies:

| Program | Faults | Result |
| --- | --- | --- |
| `cc-oracle.py`, facts above only | Parity of annihilation, of creation; order of the particles, of the annihilators of the two-electron operator; particles of a double exchanged; term of order 2, 3 or 4 of the series left out; $e^{-\hat T}$ left out; $e^{\hat T}$ cut at level 3; exchange missing in $f$; sign and nondiagonal part of [`CC-EQ-030`](../formulation/cc/cc.md#cc-eq-030); $f_{IA}$ replaced by $f_{AI}$ (14) | All detected, also by the comparison with the fixture |
| Fixture | One value of each of the 17 kinds of records changed; one record removed (18) | All detected |
| `verify_cc.py` | One to six factors, spin sets, signs or terms in each of the ten transformations; for CC-TR-008 the Fock term, the $t_1$ term, both, the factor of the triples and the ring term of the residual (39) | All detected by the checks of the transformation concerned |

One further change is no fault: leaving out $-\hat T_2\hat V$ in $[\hat V,\hat T_2]\lvert0\rangle$ does not change $W$, because $\hat V\lvert0\rangle$ contains only doubles.
The first version of the facts did not see the term of order 4 and the nondiagonal part of [`CC-EQ-030`](../formulation/cc/cc.md#cc-eq-030), and saw the missing exchange in $f$ only by accident; only the fixture, which the verifier writes itself, showed them. Other data for the product model, the rotated orbitals and the check of $f$ were added for this reason.

<a id="record-part-a-fixes"></a>
### Part A, corrections after the review (2026-12-24)

Reviewers: Pi, Claude Opus 5.6; judge: Pi, GPT 6.3 Astra; corrections: Pi, Claude Opus 5.6. Implementers, reviewers and fixer are the same model, so that the review is separate in task and method, not in author. No equation, limit, plan number or production result changed. The corrections were not reviewed again.

**A wrong fixture.** The four closed-shell cases of the first fixture were not closed shells: the semicanonical model drew $f_{ia}$ for each spin, so that $h$, $f$, both residuals and $U$ of the two spins differed. The facts above did not test it, and the comparison with the file cannot, because the verifier writes it.
The checks of the closed shell were added first; all four cases failed them. Then beta received the $h$ of alpha; amplitudes, integrals and the $h$ of alpha are the old ones. Of the 26 cases 22 are unchanged byte by byte, the four closed shells changed and `triples-complex-beta` is new.
Outside the repository the corrected cases were compared with the working equations of `verify_cc.py`: [`CC-EQ-018`](../formulation/cc/cc.md#cc-eq-018)–[`CC-EQ-021`](../formulation/cc/cc.md#cc-eq-021), [`CC-EQ-033`](../formulation/cc/cc.md#cc-eq-033) and [`CC-EQ-034`](../formulation/cc/cc.md#cc-eq-034) for the four closed shells, and $W$, $U$ and the energies of the complex triples; all 102 comparisons are exact. The triples energy of the case with a frozen orbital is $-35386/19575$ hartree both ways. The two programs still do not read each other.

**Other corrections**

| Subject | Change | Test |
| --- | --- | --- |
| Verifier | Computed empty tables are compared; a zero pivot is refused for every right side | `cc-oracle-fixture` |
| `Amplitudes` | Both spins are tested for negative and too large numbers before the first tensor. Before, an alpha block that no vector holds was requested first and gave `invalid_input` | `cc-contraction` |
| `block`, `fock` | New tests: result one element too long; $h$ with a leading dimension above $n$ | `cc-contraction` |
| Workspace | New tests with more columns than AO functions, in which each term of the maxima decides; stated sizes compared with written numbers | `cc-workspace` |
| Rank texts of MP2 | Kind, whole text and empty location of the six refusals, compared with the text before the extraction; the two of the allowance in binary32 and binary64 | `mp2-blocks` |
| `verify_cc.py` | A control has the name of what it measures; the comment on the seed is exact | `symbolic-cc` |
| CTest | `cc-oracle-fixture`, `symbolic-cc`, `symbolic-cc-order`, and `symbolic-cc-long` with `MAHOQC_ENABLE_LONG_TESTS` | |

**Test runs**, GCC Release, all types, two tests at a time on a shared host: 10 of 10 pass, none skipped: `mp2-blocks` and `cc-contraction`, each also with MPFR at 512 bits, `cc-workspace`, `cc-dense-backend`, `cc-module-boundaries`, `cc-oracle-fixture` (2.3 and 2.7 s in two runs), `symbolic-cc` (9.6 and 15.1 s) and `symbolic-cc-order` (15.0 and 23.5 s; the load of the host differed). `verify_cc.py --only 8 --long`, run directly: 42 of 42 checks, 35 s. GCC Release with binary32 and binary64 only, the baseline of the mutations: `mp2-blocks`, `cc-contraction` and `cc-workspace` pass. No other build configuration, complete suite or regression test was run for this record.

**Mutations** on scratch copies, one at a time, after a baseline that passes. All 34 are detected:

| Mutation | Failing check |
| --- | --- |
| Verifier (17): empty tables skipped, uncomputed ones compared; pivot test only for a nonzero right side, or removed; closed shell with its own beta $h$, a case missing, $f_{ia}$ left out; complex beta case with real $f_{ia}$, or none; $U$ or the expectation values without conjugation; $W$ and each of the three parts rescaled; each part of $U$ left out | Self-test of `cc-oracle.py`, without the fixture |
| `Amplitudes` (3): beta not tested first; square not tested; empty class refused | `cc-contraction` |
| Stated workspace (6): each of the four terms of the transformation, the terms of `R2` and of the projection in the ladder left out | `cc-workspace` |
| Longer result of `block` accepted; $h$ read as contiguous (2) | `cc-contraction` |
| MP2 texts (6): four exchanges of two texts, one changed text, a location added | `mp2-blocks` |

The first version of the check of the complex beta case accepted a real $f_{ia}$; it was corrected and the 17 faults were run again. The first version of the workspace test did not compile without warnings in GCC Release with binary32 and binary64 only (a false report of the compiler about two backends in one program); it now uses its own direct sums.

**After the corrections** (2026-12-24, run by Claude Code, not by the fixer): the tests of the part and those of the changed `posthf` and `scf` interfaces, once per tree, 19 of 19 (GCC Debug with sanitizers, and Clang Release, binary32 and binary64) and 27 of 27 (GCC Debug with sanitizers, and GCC Release, all types).
The longest took 14.3 s; `symbolic-cc-order` took 10 to 12 s. The SCF symmetry tests and the comparison of the program outputs were not repeated, because no production code of `posthf` or `scf` changed after them. The reviewer's separate matrix program, run again on the regenerated fixture, gives every exact value of the four corrected cases and of the new one with difference zero.

<a id="record-part-b-first-step"></a>
### Part B, first step: residual in spin blocks, energy, memory plan (2026-12-25)

Implemented by Pi, Claude Opus 5.6; **implemented, reviewed and judged** ([corrections](#record-part-b-fixes)). The numbers below are those before the corrections. Scope: [`residual`](../design/cc.md#residual) in spin blocks for given amplitudes and a given reference, and the [memory plan](../design/cc.md#memory) of CCSD, for the closed shell its formulas only. There is no solver, no SCF reference and no closed-shell residual. This record is evidence of implementation correctness; it says nothing about convergence or converged energies.

| Test | Checks |
| --- | --- |
| [`cc-residual`](../../modules/cc/tests/test_residual.cpp), fixture | All 27 cases, 22 real and 5 complex, in the [embedding of the design](../design/cc.md#model-embedding): reference energy, $f$, correlation energy and every element of $\Omega_1$, $\Omega_2$; a record that is absent is zero. Closed shells run as spin blocks |
| the same, models | [Ring witness](../derivations/cc/cc.md#cc-eq-118) by hand; arbitrary integer data against [direct sums](../../modules/cc/tests/spin_orbital.hpp) of [`CC-EQ-007`](../formulation/cc/cc.md#cc-eq-007)–[`CC-EQ-011`](../formulation/cc/cc.md#cc-eq-011) over spin orbitals, with unequal spins, frozen orbitals, no beta electron, no active alpha electron, no alpha virtual orbital, no virtual orbital, no electron, one electron; AO against dense backend with full tensors and nontrivial orbitals; exchange of the spins; rotation inside the active spaces; number of requests, at most two `particle` tags, and $X^{\dagger}Y=1$ in an orthonormal complex basis; refusals and nonfinite numbers; batches of 35 and 3 pairs, with an odd number in the last |
| [`cc-memory`](../../modules/cc/tests/test_memory.cpp) | All CCSD numbers of the [table for unequal spins](../design/cc.md#memory), the bytes behind the estimates, and others by hand: equal, unequal and empty spins, `diis_size` 0, 1, 2 and 8, complex numbers; overflow of counts and of bytes; refusal one byte below the plan before an array is allocated; the peak of an evaluation equals what the schedule holds in its largest phase, for each of the three phases, and is within the plan |

**Comparison.** Every comparison with the fixture, the direct sums and between the backends is an equality. That the arithmetic is exact is shown and not assumed: the sum of the absolute values of all terms bounds every partial sum, and with the number of fractional bits it gives the bits needed. The fixture needs 9 to 23 bits, so it is exact in every type, binary32 (24 bits) included.
Only the two rotation models, real and complex, need more than 24 bits (30 and 32); they are not run in binary32 and `std::complex` of binary32, and the test prints this. In MPFR the rotation is left out for its time. The direct sums are formed in binary64 and its complex type, the bound in the shortest types; the other types compare the residual with the fixture and the two backends with each other.

**Test runs**, only `cc-*`, two at a time on a shared host; all tests of the module; the times are those of the last run:

| Build | Tests passed | `cc-residual` | MPFR, fixture and models | `cc-memory` |
| --- | --- | ---: | ---: | ---: |
| GCC Debug with sanitizers, binary32 and binary64 | 7 of 7 | 13.7 s | | 0.3 s |
| Clang Release, binary32 and binary64 | 7 of 7 | 0.5 s | | 0.06 s |
| GCC Debug with sanitizers, all types | 10 of 10 | 16.0 s | 27.1 s, 9.1 s | 1.1 s |
| GCC Release, all types | 10 of 10 | 0.3 s | 1.4 s, 0.4 s | 0.1 s |

The first version of the MPFR test took 83 s with sanitizers. It repeated checks that do not depend on the type and is now divided in two.

**Rounding error** of one evaluation with data that are not integers, against the next wider type ([program](../../modules/cc/tests/measure_residual.cpp), GCC Release): largest absolute error of an element of $\Omega$ divided by the largest element, and error of the correlation energy divided by its value, both in units of $e$ of the type. Real numbers with the AO backend, complex numbers with the dense one. Nothing is judged by these numbers and no tolerance is derived from them.

| $n$; $o_{\alpha}$, $o_{\beta}$ | binary32 | binary64 | binary128 |
| --- | ---: | ---: | ---: |
| 4; 2, 1 | 0.93; 2.4 | 1.0; 1.4 | 0.88; 1.5 |
| 8; 3, 2 | 1.9; 0.34 | 1.7; 0.68 | 2.1; 0.88 |
| 12; 5, 4 | 3.1; 23 | 2.1; 49 | 5.0; 8.1 |
| 16; 5, 5 | 3.1; 1.8 | 4.0; 0.76 | 5.7; 2.2 |
| 4; 2, 1, complex | 1.4; 5.8 | | |
| 6; 3, 2, complex | 1.6; 0.73 | | |

The large relative errors of the energy at $n=12$ occur where the energy, 0.032 hartree, is much smaller than at the neighbouring sizes; the absolute errors there are 8.8e-8, 3.4e-16 and 4.9e-35 hartree. `std::complex` of binary64 has no wider complex type in the module and is not measured. These are errors of one residual, not the attainable residual of an iteration.

**Mutations** on a scratch copy (Clang Release, binary32 and binary64), one at a time, after a baseline that passes: 55, of which 54 are detected. Afterwards only types were written out in the code for the scalar-type rules and the MPFR test was divided; the mutations were not repeated, the tests above were.

| Mutation | Failing test |
| --- | --- |
| Density transposed: exchange part of the AO backend; frozen part (2) | `cc-residual`, AO against dense; direct sums |
| Density: not dressed; frozen part missing, counted twice, of alpha for both spins (4) | `cc-residual`, fixture |
| Factor one half missing: each of the four parts of $\mathcal M$ and $\mathcal N$, $\mathcal L$, hole ladder, equal-spin energy (7) | `cc-residual`, fixture |
| $\mathcal L$: other sign of the integral, of the amplitude part; left out (3). $\mathcal N$ with the other sign; $\mathcal M$ and $\mathcal N$ exchanged (2) | `cc-residual`, fixture |
| Sum over one spin only: rings, Fock intermediates, singles (3) | `cc-residual`, fixture |
| $Y$ for $X$ in the projections, first and second electron; $X$ and $Y$ exchanged in the dressing (3) | `cc-residual`, fixture |
| Conjugation missing in $X$, in the Fock transformation, in the density; one too many in a Fock intermediate (4) | `cc-residual`, complex cases |
| Signs: occupied Fock intermediate, exchange in $\tau$, coupling and hole term of the singles, hole term of the doubles (5) | `cc-residual`, fixture |
| Fock matrix transposed: virtual block in the doubles; $f_{ai}$ for $f_{ia}$ in the energy (2) | `cc-residual`, fixture; the second by complex cases |
| Strides with $o$ of the other spin: slabs, pairs of the ladder (2) | `cc-residual`; the second also `cc-memory` |
| Ladder: holes of $\mathcal W$ exchanged; contributions of the pair $(j,i)$ or of beta to the singles missing (3) | `cc-residual`, fixture |
| A ring permutation missing; exchange integral missing; elements not copied (3) | `cc-residual`, fixture |
| Test of the amplitudes for finite numbers removed | `cc-residual` |
| Plan: a ring intermediate left out, or with the wrong $v$; $q$ without mixed products; history for one pair; closed-shell pairs $i<j$ only (5) | `cc-memory` |
| Counter: equality refused; one byte too much accepted; array beyond the plan accepted; complex element counted as real; release not counted (5) | `cc-memory`; first and last also `cc-residual` |
| Not detected: $\mathcal W_{klji}=-\mathcal W_{klij}$ not updated by the ladder for equal spins (1) | none, no fault of the result: only $i<j$ enters |

The first run did not detect the closed-shell pairs; a plan worked out by hand was added. It also left the complex element undetected because the tests were not compiled again after the change of a header; the mutation script was corrected.
$f_{ai}$ for $f_{ia}$ in the energy is no fault for real orbitals. It stopped first at the test of nonfinite numbers in binary32; run without the real types it is detected by the energy of a complex fixture case.

<a id="record-part-b-second-step"></a>
### Part B, second step: solver, DIIS, RHF and UHF references (2026-12-25)

Implemented by Pi, Claude Opus 5.6; **implemented, reviewed and judged** ([corrections](#record-part-b-fixes)). The numbers below are those before the corrections. Scope: the [solver](../design/cc.md#solver) for real orbitals with its DIIS, stopping rules and memory limit, and the RHF and UHF [reference](../design/cc.md#reference) from an SCF result. RHF runs as spin blocks with equal spins. There is no closed-shell residual, no ROHF, no frozen core and no executable. The defaults of the thresholds remain provisional.

| Test | Checks |
| --- | --- |
| [`cc-solver`](../../modules/cc/tests/test_solver.cpp), stopping | Each of the two tests prevents convergence alone; two evaluations at least; convergence at exactly the last evaluation and `not_converged` one before; the returned amplitudes are those whose residual was measured; no excitation gives no row; exact convergence below every rounding level; stagnation in binary32 with the trace inspected |
| the same, first step | Amplitudes and energy of evaluation 2 against [`CC-EQ-023`](../formulation/cc/cc.md#cc-eq-023); with $f_{ia}\ne0$ the energy differs from the second-order sum by the terms of the singles in [`CC-EQ-011`](../formulation/cc/cc.md#cc-eq-011) and by nothing else |
| the same, DIIS | Histories made by hand: one pair, orthogonal and unequal steps, the oldest dropped at the limit, one and two rejections, fallback to the newest plain step, zero steps, a nonfinite extrapolate, the error of a pair after an extrapolation; a common factor $2^{\pm120}$ in binary32, $2^{\pm1000}$ in binary64, $2^{\pm16000}$ in binary128; `diis_size` 0, 1, 2 and 8 reach the same solution, 0 and 1 bit for bit |
| the same, range and refusals | Norm of the smallest and of the largest number; a coupling $2^{-80}$ with the gap $2^{-41}$ in binary32 against binary64; nonfinite steps, vectors and norms; every denominator tested, with zero residual too; options out of range |
| the same, memory | The peak of the counter within the plan and, where the ring phase is the largest, equal to what the schedule holds, $8n^2$ elements below the plan; a limit equal to the plan and one of 1 TiB give equal energies and amplitudes, bit for bit; one byte less is refused before the first evaluation |
| the same, fixture | The solutions near $t=0$ of the four real cases with two active electrons, full CI roots computed by the [verifier](#independent-verifier). Put into the residual they leave at most $256e$; the solver reaches them from zero within 64 times the default residual threshold, and with thresholds of $512e$ the energy within $4096e$ (hartree). MPFR runs one case, without the tight thresholds |
| [`cc-molecules`](../../modules/cc/tests/test_molecules.cpp) | Two electrons against full CI; UHF on a closed shell against RHF; evaluation 2 against M6; each limit of the reference by data that fail in it, for each spin alone, and the order of the failures |
| `cc-water-R`, `cc-water-2R` | [Published energies](#published-values), all electrons, cc-pVDZ, RHF, default thresholds, binary64 |

**Two electrons against full CI.** The root is the lowest of the dense solver of the `mahoqc-ci` library with $S=M_S$, for the orbitals and integrals of the same SCF run. CCSD minus full CI in hartree, thresholds $64e$:

| System, method | Weight of the reference | binary32 | binary64 | binary128 |
| --- | ---: | ---: | ---: | ---: |
| H2, RHF | 0.98338 | 2.4e-7 | 8.9e-16 | 3.9e-34 |
| HeH+, RHF | 0.99125 | 2.4e-7 | -4.4e-16 | 1.2e-33 |
| H2 triplet, UHF | 0.99992 | -6.0e-8 | 1.1e-16 | -9.6e-35 |

The integrals come from M2 and are common to both; the comparison tests the coupled-cluster equations and the handover from the SCF, not the integrals.

**Water** in binary64 (Clang Release):

| | CCSD, hartree | Published | Evaluations | Residual |
| --- | ---: | ---: | ---: | ---: |
| $R$ | -76.2381164518 | -76.238116 | 18 | 1.12e-11 |
| $2R$ | -75.9296329197 | -75.929633 | 27 | 8.58e-12 |

The limit is half a unit of the last printed digit plus $10^{-9}$ hartree, about 70 times the residual threshold.

**Independent residual.** For H4 (RHF, four electrons) and H3 (UHF, two alpha and one beta electron) $h$ and the integrals over the SCF orbitals, the energies, the converged amplitudes and the residual of the binary64 run were given to [`cc-oracle.py`](../../tools/reference/cc-oracle.py) `--evaluate`, which shares no code with the module and works with exact fractions. Largest differences from the reported numbers, and the residual, in hartree:

| | Reference energy | Total energy | $\Omega_1$ | $\Omega_2$ | Residual of the amplitudes, norm of the library |
| --- | ---: | ---: | ---: | ---: | ---: |
| H4 | 2.3e-15 | 2.2e-15 | 2.8e-16 | 2.2e-16 | 1.39e-11 |
| H3 | 2.8e-16 | 3.4e-16 | 4.5e-16 | 2.3e-16 | 1.37e-11 |

This was run by hand with input printed by `test_cc_molecules dump`; the H3 run is a [registered test](#record-part-b-fixes) since the corrections, the H4 run is not.

**UHF on a closed shell** (H4) minus RHF: 0 in binary32 and binary64, 5.6e-29 hartree in binary128, within what the SCF gradients leave.

**Evaluation 2 against M6** for H4 (RHF) and H3 (UHF), for each spin component and the singles. The two agree exactly only for $f_{ia}=0$, equal energies, equal frozen core and no integral left out by M6. A converged SCF leaves a small $f_{ia}$, so the limit is $16e+16g^2$ with $g$ the threshold of the orbital gradient. The largest difference is 2.1e-17 hartree in binary64 and 6.5e-9 in binary32. The counterexample with $f_{ia}\ne0$ is the first-step test above.

<a id="solver-attainable-accuracy"></a>
**Attainable accuracy.** Thresholds far below the rounding level and a fixed number of evaluations ([program](../../modules/cc/tests/measure_solver.cpp), GCC Release, `diis_size` 8). A floor is the largest value in the last ten rows, not the smallest one that was reached. "Room" is the default threshold divided by the floor. The last three columns belong to the run with the default thresholds: the residual of its amplitudes evaluated in the next wider type, and its correlation energy against the solution converged there with much tighter thresholds. The wider run takes over $h$, the integrals and the coefficients and forms $f$ and the energies again; it is no SCF in the wider type. All in hartree.
"Room" and the default run refer to the first term $8e^{3/4}$ alone, which was the default then; since 2026-12-26 the default has a [second term](#residual-default).

| Type | System; $n$; $o_{\alpha}$, $o_{\beta}$ | Residual floor | Room | Energy-change floor | Room | Evaluations | Residual, wider type | Energy error |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| binary32 | H2; 4; 1, 1 | 3.4e-7 | 151 | 3.2e-8 | 1500 | 6 | 9.0e-6 | -3.3e-7 |
| | H2 triplet; 7; 2, 0 | 1.8e-7 | 292 | 4.4e-10 | 1.1e5 | 4 | 8.9e-6 | -1.6e-9 |
| | H3; 5; 2, 1 | 3.7e-7 | 137 | 3.5e-8 | 1300 | 8 | 2.6e-5 | 3.8e-7 |
| | H4; 6; 2, 2 | 4.3e-7 | 118 | 6.3e-8 | 730 | 8 | 1.6e-5 | -4.4e-7 |
| | OH; 16; 5, 4 | 9.1e-6 | **5.6** | 9.7e-8 | 480 | 10 | 2.7e-5 | -9.6e-7 |
| | H2O, small basis; 18; 5, 5 | 1.3e-5 | **4.0** | 1.0e-7 | 440 | 8 | 2.9e-5 | 8.5e-8 |
| | H2O, cc-pVDZ; 24; 5, 5 | 1.8e-5 | **2.9** | 1.5e-7 | 310 | 9 | | |
| binary64 | H2 | 5.7e-16 | 2.5e4 | 5.6e-17 | 8.6e4 | 12 | 5.4e-12 | -5.8e-15 |
| | H2 triplet | 5.6e-16 | 2.6e4 | 6.5e-19 | 7.4e6 | 10 | 4.6e-12 | -8.2e-15 |
| | H3 | 7.4e-16 | 2.0e4 | 7.6e-17 | 6.3e4 | 17 | 1.4e-11 | 6.3e-13 |
| | H4 | 6.5e-16 | 2.2e4 | 6.9e-17 | 6.9e4 | 16 | 1.4e-11 | 4.2e-13 |
| | OH | 1.7e-14 | 840 | 1.1e-16 | 4.3e4 | 21 | 1.1e-11 | -2.4e-13 |
| | H2O, cc-pVDZ | 2.0e-14 | 720 | 3.6e-16 | 1.3e4 | 18 | | |
| binary128 | H2 | 4.0e-34 | 1.0e9 | 6.0e-35 | 2.8e8 | 25 | 3.0e-26 | 4.1e-28 |
| | H2 triplet | 8.0e-34 | 5.2e8 | 6.9e-36 | 2.5e9 | 21 | 7.0e-27 | 3.5e-29 |
| | H3 | 6.7e-34 | 6.2e8 | 2.7e-35 | 6.3e8 | 35 | 1.5e-25 | 1.6e-26 |
| | H4 | 6.7e-34 | 6.2e8 | 9.0e-35 | 1.9e8 | 37 | 3.9e-26 | -9.0e-28 |
| MPFR(256) | H2 | 5.1e-77 | 4.2e19 | 5.1e-78 | 1.2e17 | 57 | | |
| | H2 triplet | 1.2e-77 | 1.7e20 | 7.2e-80 | 8.7e18 | 51 | | |
| | H3 | 5.8e-77 | 3.7e19 | 4.0e-78 | 1.5e17 | 84 | | |
| | H4 | 6.4e-77 | 3.4e19 | 8.6e-78 | 7.2e16 | 85 | | |

*Do the provisional defaults hold?* For binary64, binary128 and MPFR(256): yes, at every measured size, with room of at least 720 for the residual. For binary32: yes, at every measured size up to $n=24$ with ten electrons, but the room for the **residual** falls from 292 to 2.9.
The drop comes with the oxygen systems; the measurement does not separate the size from the large energies of the core. A larger or heavier system in binary32 can therefore end in `not_converged` with the default. The energy change has room of at least 310 everywhere.
In MPFR(256) the runs of H3 and H4 need 84 and 85 evaluations, near 100, the default `max_iterations` of that time. The owner has since [decided](#record-part-c-fixes): 300 for MPFR, while the binary32 residual threshold stayed until it was [measured again in part G](#binary32-residual) ([observations of the review](#record-part-b-review)). H2O in the small basis was not measured in binary64, and no oxygen system in binary128 and MPFR, for their time.

**Mutations** on a scratch copy (Clang Release, binary32 and binary64), one at a time, after a baseline that passes: 56, of which 55 are detected.

| Mutation | Failing test |
| --- | --- |
| Residual test dropped; energy test dropped; energy change with its sign (3) | `cc-solver`, stopping |
| Stop at evaluation 1; a further step returned; limit one evaluation late; limit tested before convergence (4) | `cc-solver`, stopping; the first also `cc-molecules` |
| Denominator: other sign, one gap for both electrons, halved, spin of the other electron (4) | `cc-solver`, first step and denominators; `cc-molecules` |
| Norm: equal-spin pairs twice, alpha singles only, mixed pairs halved, no scaling; Gram matrix without scaling (5) | `cc-solver`, product, range, scaling |
| The jump to the extrapolated vector as error; $t$ for $t+\delta t$ (2) | `cc-solver`, DIIS and convergence |
| Newest pair dropped after a rejection; no retry; newest replaced at the limit; nonfinite extrapolate accepted; limits of the system changed; pairs not recorded; history for one pair; plain step not completed (8) | `cc-solver`, DIIS, memory, lengths |
| Step not tested for finite numbers; corrected vector not tested; step by products that underflow (3) | `cc-solver`, refusals, range |
| Denominator gate: absent, limit of singles for doubles, equality accepted (3) | `cc-solver`, denominators |
| $\Omega$ or the reference not charged; total energy without the reference (3) | `cc-solver`, memory, stopping |
| Reference: factor 4 of $r$, factor 8 of $d$, factor of the metric limit; $r$ of alpha only; gap of one spin for the other, both ways (6) | `cc-molecules`, limits |
| Reference: gap, stationarity, metric, energy change, gradient not tested; stationarity of alpha for both; requested or default threshold ignored (8) | `cc-molecules`, limits |
| Reference: beta orbitals or beta Fock matrix of alpha, RHF density not halved, $f$ set diagonal, $h$ without attraction, ROHF accepted (6) | `cc-molecules` |
| Not detected: no separate branch for a history of zero vectors (1) | none, no fault of the result: the Gram matrix is then not finite, every system is rejected, and the newest pair is left all the same |

The first run did not detect the default threshold ignored for the orbital gradient, and found the jump as error only by the slow convergence of water; a case was added for each. Mutations whose code was edited after the first run were run again.

**Test runs**, only `cc-*`, two at a time on a shared host; the times are those of the last run:

| Build | Tests passed | `cc-solver` | `cc-molecules` | `cc-water-R`, `-2R` | MPFR: solver, molecules |
| --- | --- | ---: | ---: | ---: | ---: |
| GCC Debug with sanitizers, binary32 and binary64 | 11 of 11 | 7.3 s | 1.3 s | 11.4 s, 13.2 s | |
| Clang Release, binary32 and binary64 | 11 of 11 | 0.3 s | 0.04 s | 0.8 s, 1.1 s | |
| GCC Debug with sanitizers, all types | 16 of 16 | 14.4 s | 4.1 s | 15.2 s, 18.0 s | 22.5 s, 24.5 s |
| GCC Release, all types | 16 of 16 | 1.9 s | 1.2 s | 0.8 s, 1.2 s | 1.9 s, 3.0 s |

The first version of the MPFR solver test took more than 200 s with sanitizers. It uses smaller models and one fixture case now, and the two water geometries are separate tests.

Not covered: a run in which CCSD converges to another solution; no check detects that.

<a id="record-part-b-fixes"></a>
### Part B, corrections after the review (2026-12-25)

**Criteria**, written before the corresponding changes:

| Subject | Passes if |
| --- | --- |
| Shapes of the amplitudes | A block put in place of another, of another shape, is `internal_error` before an element is read or an array made, also with the right number of elements; an empty dimension is allowed |
| SCF handover | Finite data that do not belong together (cutoff, nuclear repulsion, history) are `internal_error`; a nonfinite number of the SCF result is `numerical_failure`; both metrics are tested before the Fock matrix is built; the gap limit is finite also when no gap is compared |
| Trace of a run | After a second run on the same object, of any outcome, it describes that run only |
| Gap limit | Negative or nonfinite, or a doubles limit beyond the range, is `numerical_failure` with that diagnostic; zero is valid; singles alone need no doubles limit |
| Stopping | With one of the two numbers equal to its threshold the run does not stop, with the threshold one representable step larger it does |
| Sums of the energy | A known exact sum that a plain sum and a correction of the wrong sign both miss |
| Nonfinite results | $\Omega$, a block, the reference energy, the total energy and the energy change are each refused with their own diagnostic |
| Memory | The bytes requested from `operator new` during one call of `residual` stay within the plan and a small fixed allowance and are all returned; the counter in the Fock phase equals an independent count |
| Independent residual | Reference and total energy and every element of $\Omega_1$, $\Omega_2$ of the converged H3 agree with the verifier within $64e$ hartree of binary64; both largest elements and the norm over the unique elements of the verifier are below the default threshold |
| MPFR fixture | Two tests run each real case exactly once |

No equation, plan number, default, threshold or fixture changes, and no result of valid data.

Reviewers of both steps: Pi, Claude Opus 5.6; judge: Pi, GPT 6.3 Astra; corrections: Pi, Claude Opus 5.6. Implementers, reviewers and fixer are the same model, so that the review is separate in task and method, not in author. The corrections were not reviewed again.

**Faults of the contract that were corrected.** Results of valid data were not affected; the input of the verifier for H3 that `test_cc_molecules dump` prints is the same byte for byte before and after.

| Subject | Before | Now |
| --- | --- | --- |
| [`residual`](../../modules/cc/src/residual.cpp) | Only the stored numbers of orbitals were compared, so that a block of another shape put in place of one was read | Real shapes compared first |
| [SCF handover](../../modules/cc/src/scf_reference.cpp) | The Fock build ran before the metric tests and could report `invalid_input` of the SCF; a total energy that is not a number was `internal_error`; cutoff, nuclear repulsion and most of the history were not compared | Order and kinds of the [design](../design/cc.md#reference) |
| [Trace of the solver](../../modules/cc/src/solver.cpp), private | Kept rows and bytes of an earlier run | Cleared on entry |
| [Gap limit](../../modules/cc/src/solver.hpp) | A negative or nonfinite limit was used | `numerical_failure` |

**Tests added**

| Test | Checks |
| --- | --- |
| [`cc-residual`](../../modules/cc/tests/test_residual.cpp) | Shapes; the compensated sum of the energy by eight terms $e/4$ after 1; overflow of $\Omega$ alone; a nonfinite result of each of the 21 block requests |
| `cc-residual-mpfr-fixture-1`, `-2` | The 22 real fixture cases, 11 in each |
| [`cc-memory`](../../modules/cc/tests/test_memory.cpp) | Bytes requested from `operator new` by the public `residual`: peak, what is kept with the result, and release; in the Fock phase the counter and the requested bytes separately against numbers by hand. The allowance of 128 bytes is for two function objects of the library, 80 bytes as measured; the smallest array of $n^2$ elements there has 1152 |
| [`cc-solver`](../../modules/cc/tests/test_solver.cpp) | Each threshold equal to its number and one representable step above; second runs on one trace; gap limits; nonfinite reference energy, total energy and energy change |
| [`cc-molecules`](../../modules/cc/tests/test_molecules.cpp) | More AO functions than orbitals in the metric limit; $L$ decided by a beta energy and $L_{\mathrm s}$ by a Fock diagonal; two elements of the occupied–virtual block that exceed the limit together only; a compensated and a plain Fock build that differ; handover data altered one at a time. These records are synthetic: they test the refusals, not the physics of an SCF |
| [`cc-oracle-h3`](../../modules/cc/tests/check_converged_oracle.py) | The H3 comparison above. Differences in hartree: reference 2.8e-16, total energy 3.4e-16, $\Omega_1$ 4.5e-16, $\Omega_2$ 2.3e-16; allowed 1.42e-14. Largest elements 3.3e-12 and 4.8e-12, norm of the 37 unique elements 1.370e-11; allowed 1.455e-11 |

**Mutations** on scratch copies, one at a time, after a baseline that passes (Clang, optimized, binary32 and binary64; the MPFR fixture with GCC Release). Of 41 changes of the library 39 are detected, by the check meant for them or by an earlier or later one with another message:

| Mutation | Result |
| --- | --- |
| Shapes: singles not compared, or by the number of elements only; doubles by the number of elements only (3) | `cc-residual` |
| Compensation lost; correction with the other sign; test of $\Omega$ or of the blocks for finite numbers removed (4) | `cc-residual` |
| Fock workspace not charged; one more array of $n^2$ elements during the evaluation (2) | `cc-memory`, counter and requested bytes respectively |
| Trace not cleared, or only after the options are accepted; test of the reference energy, total energy, energy change removed; each equality accepted; negative or nonfinite gap limit accepted; doubles limit not tested, or demanded for singles alone (11) | `cc-solver` |
| Handover: cutoff, nuclear repulsion, length, numbering, missing change, sign of the residual, last total energy not compared; constants, history, density, $g$ not tested for finite numbers; error of the SCF passed on; metrics after the Fock build (13) | `cc-molecules` |
| Metric limit by the number of orbitals; $L$ of alpha only; $L$ for $L_{\mathrm s}$; largest element for the norm; compensation always off, always on (6) | `cc-molecules` |
| Not detected: a history of one row accepted by the length test (1) | No fault: one row either has a change, which the first must not have, or has none, which is refused later with the same error |
| Not detected: $\Omega$ of the public `residual` not charged (1) | A real gap: the allocations do not change, and the peak alone cannot show it. The charge in the solver is tested by `cc-solver` |

For the fixture, a wrong expected energy was put into each of the 22 real cases in turn: exactly one of the two tests fails each time, 11 and 11. For `cc-oracle-h3`, in copies of the data: the largest single or double amplitude changed by a relative $10^{-6}$ or $2^{-30}$, either energy by $2^{-40}$, or a reported element set to zero is refused, the smallest resulting difference being 1.1e-13, eight times the allowance.
So is each energy, difference and largest element that is missing, given twice, or not a finite number, a shortened or empty output, and a norm above the threshold with every element below it. A single absent element of $\Omega$ below the largest is taken as zero if the number of records is changed to match; the difference reported by the verifier covers it.
The tests for finite numbers of $\mathcal W$ and of the ring intermediates have no test of their own.

**Test runs** after the corrections, only the changed tests, two at a time on a shared host; none failed or was skipped in the last run:

| Build | Tests passed | Longest |
| --- | --- | --- |
| GCC Debug with sanitizers, binary32 and binary64 | 5 of 5 | `cc-residual` 10.9 s |
| Clang Release, binary32 and binary64 | 5 of 5 | below 0.3 s |
| GCC Debug with sanitizers, all types | 10 of 10 | `cc-molecules-mpfr` 19.2 s, `cc-solver-mpfr` 15.8 s; fixture parts 10.1 and 12.5 s |
| GCC Release, all types, with `cc-module-boundaries` | 11 of 11 | 4.0 s for all |

After that run and after the mutations only types were written out in `cc-memory` and `cc-molecules` for the scalar-type rules; these two and `cc-oracle-h3` were built and run again in all four builds and pass, the mutations were not repeated. The water energies were run again in GCC Release: both pass. Rounding errors, attainable accuracy and the other measurements above were not repeated, because the arithmetic for valid data did not change. No other quantum chemistry program's source code was read, run or consulted for the corrections; nothing was copied or translated; no relevant prior source exposure was identified in this work.

**All tests of the module after the corrections** (2026-12-25, run by Claude Code, not by the fixer), once per tree: 14 of 14 (GCC Debug with sanitizers, and Clang Release, binary32 and binary64) and 20 of 20 (GCC Debug with sanitizers, and GCC Release, all types). None was skipped; the longest took 19.2 s (`cc-molecules-mpfr` with sanitizers).

<a id="record-part-b-review"></a>
**Observations of the reviewers**, measured by them or by the judge where stated, not repeated by the fixer. They change no default and are no recommendation.

- *Time of one evaluation* (first review): synthetic binary64 data, $n=60$, $o_{\alpha}=o_{\beta}=8$, one BLAS thread, shared host, mean of three evaluations 2.17 s, of which the blocks 1.91 s, the ladder 0.12 s and the Fock matrices 0.03 s (rounded). This is one case on one machine and no general ratio; the [operation counts](../design/cc.md#ao-backend) are in the design.
- *Large relative energy error at $n=12$* in the first step (first review, recomputed by the judge): the correlation energy is about $-0.0317$ hartree, the sum of the absolute values of the weighted terms of [`CC-EQ-011`](../formulation/cc/cc.md#cc-eq-011) is 26.806 hartree, 844.6 times as much. For $n=4$, 8 and 16 the ratio is 6.9, 7.5 and 27.0. The energy there is sensitive to cancellation; this does not prove that cancellation causes the whole error.
- *Residual in binary32* (second review): `diis_size` 8, thresholds far below the rounding level, largest norm of the last ten rows. These are not the smallest norms that can be reached, and a window may contain rows before convergence.

| System | Orbitals | Evaluations | Largest of the last ten, hartree |
| --- | ---: | ---: | ---: |
| H6 chain | 18 | 40 | 1.16e-5 |
| H2O, small basis | 18 | 40 | 1.08e-5 |
| H2O dimer, cc-pVDZ | 48 | 25 | 3.11e-5 |
| H2O trimer, cc-pVDZ | 72 | 18 | 8.64e-5; the smallest of rows 9 to 18 is 2.87e-5 |

  The default run of the trimer converged in evaluation 10 with 4.7e-5 hartree, below the default threshold of 5.13e-5. At its amplitudes the residuals in binary32 and binary64 of the same data differ by a norm of 2.79e-5 (singles) and 3.32e-5 (doubles) hartree.
  H6 has no heavy core, so the size matters also without one. The windows differ, and no law for the floor follows. Part G [repeated this with equal windows](#binary32-residual).
- *Evaluations in MPFR(256)* (second review, run again by the judge): linear H4 with equal spacings, default thresholds, and a limit of **400** evaluations to see where the runs converge.

| Spacing, bohr | 1.8 | 2.4 | 3.0 | 3.6 |
| --- | ---: | ---: | ---: | ---: |
| Evaluations | 88 | 103 | 110 | 117 |

  With 100, the default `max_iterations` of that time, the last three would end in `not_converged`. The default for MPFR is [now 300](#record-part-c-fixes).

<a id="record-part-c"></a>
### Part C: closed-shell residual, solver form, T1 diagnostic (2026-12-25)

Implemented by Pi, Claude Opus 5.6; **implemented, reviewed and judged** ([corrections](#record-part-c-fixes)). The numbers, test runs and mutations below are those before the corrections. Scope: the [closed-shell residual](../design/cc.md#closed-shell-residual) for real types, its form of the [solver](../design/cc.md#amplitude-forms), the choice of the [formulation](../design/cc.md#formulations) and [`t1_diagnostic`](../design/cc.md#t1-diagnostic). No ROHF, frozen core as an option, triples or executable. No equation, limit or plan number changed; the default of `max_iterations` was changed with the corrections.
The parts of the spin-block residual that both forms use were moved to a private header; the existing tests of parts A and B pass, `make_reference` only having a new argument.

| Test | Checks |
| --- | --- |
| [`cc-closed-shell`](../../modules/cc/tests/test_closed_shell.cpp), residual | Every element and the three parts of the energy, **equal** to the four closed-shell cases of the fixture and to the spin blocks of the same amplitudes, on the test and on the AO backend; the two-electron ring witness [`CC-EQ-118`](../derivations/cc/cc.md#cc-eq-118), which is a closed shell; arbitrary amplitudes with $o<v$, $o>v$ and a frozen orbital, $o=1$, $v=1$, no electrons, no virtual orbitals; with 53 bits also 36 pairs, more than one batch of the ladder, and $o=3$, $v=6$. The number of requests |
| the same, exactness | A bound for every partial sum, in bits, is compared with the precision of the type before two results are compared. A model that needs more than 24 bits would be left out in binary32, and printed; [none does](#record-part-c-fixes) |
| the same, solver form | Scalar product [`CC-EQ-022`](../formulation/cc/cc.md#cc-eq-022), denominators, order and completion against the spin blocks, exactly, in five shapes; converged runs of both forms; peak of the counter, limit equal to the plan, one byte less |
| the same, `t1_diagnostic` | $\lvert x\rvert/\sqrt2$; both forms; rotations; a second copy without interaction; the frozen orbital of a model; empty and zero results; squares outside the range |
| [`cc-molecules`](../../modules/cc/tests/test_molecules.cpp), `cc-water-R`, `cc-water-2R` | Resolution of the formulation and its refusal; equal reference checks; both formulations from one RHF result; full CI; published water energies in both formulations |
| [`cc-memory`](../../modules/cc/tests/test_memory.cpp) | Live counter and requested bytes of one evaluation against numbers by hand, with the transformation, the ladder and the ring phase as the largest |

**Closed shell against spin blocks**, same RHF result. Largest absolute differences in units of $e$ of the type (hartree for energies and residual norms); the rows are those of the whole history; water in cc-pVDZ, the others in small uncontracted bases. The limits are $64e$, and $256e$ for cc-pVDZ:

| System, type | Evaluations | Parts of the energy | Amplitudes | Residual norm, any row | Energy, any row | $\mathcal T_1$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| H2, binary64 | 14 | 0.16 | 1.4 | 2.4 | 0.25 | 0.003714 |
| HeH+, binary64 | 13 | 0.05 | 1.7 | 3.1 | 0.22 | 0.011140 |
| H4, binary64 | 16 | 0.25 | 1.6 | 5.7 | 0.69 | 0.003709 |
| H2O, small basis, binary64 | 18 | 0.31 | 11.5 | 22.3 | 1.1 | 0.007381 |
| H2O, cc-pVDZ, $R$, binary64 | 18 | 3.1 | 12.2 | 17.8 | 3.8 | 0.005464 |
| H2O, cc-pVDZ, $2R$, binary64 | 27 | 1.0 | 6.0 | 9.0 | 5.3 | 0.043759 |
| H2O, small basis, binary32 | 8 | 0.50 | 23.3 | 16.1 | 0.88 | 0.007381 |
| H4, binary128 | 37 | 0.13 | 1.8 | 4.5 | 1.0 | 0.003709 |

The closed-shell energies of water are within $0.501\cdot10^{-6}$ hartree of the [published ones](#published-values). Closed shell minus full CI, thresholds $64e$, in hartree: H2 2.4e-7, 1.1e-15, 3.9e-34; HeH+ 2.4e-7, −4.4e-16, 1.2e-33 (binary32, binary64, binary128).

**Do the histories agree?** In the runs of the table, yes, up to rounding: the scalar products are equal for equal vectors and the steps are the same function. With eight vectors this is an observation and **no guarantee** (corrected after the [review](#record-part-c-fixes)). When the vectors are nearly dependent, extrapolation amplifies the rounding of either form in single rows, and the comparison of the scaled, bordered system with $64e$ may accept in one run what it rejects in another.
A chain model with $n=5$, $o=2$ in binary128 was compared with MPFR(256) of the same data. With `diis_size` 0 and 3 the two forms differ from each other by at most $0.3e$ in any row. With 8 vectors row 9 differs from MPFR by $-575e$ (closed shell) and $+545e$ (spin blocks), and later rows agree again.
H2 in binary64 with 8 vectors was compared with a binary128 run that took over the binary64 input and the stopping rule. It differs by $-8.1\cdot10^{3}e$ and $-6.5\cdot10^{4}e$ in row 9 and by $2.1\cdot10^{6}e$ in row 10 in both forms, whose difference from each other is below $4e$ from there on; the number of evaluations is the same.
The numbers of pairs of that comparison were not recorded. In another run, a new SCF of the reviewer with thresholds of $10^{-12}$, they agree in row 9, while binary64 uses 7 and binary128 8 pairs for row 10. Row 9 is thus amplification with equal numbers, and in the reviewer's run row 10 belongs to different histories. The number in a row is that of the step that led to it; it does not say which test rejected a system.
What the tests now demand of the rows is in the [corrections](#record-part-c-fixes). Two-electron molecules use `diis_size` 3 and the chain 0, 3 and 8.

**Memory.** For $n=6$, $o=v=3$ the peak of a run is the plan less $3n^2$ elements, for `diis_size` 0, 1 and 8. With all orbitals active the Fock phase holds the whole row $10n^2$. Of the $3x^2$ planned for the ring phase the closed shell uses $2x^2$; the plan is unchanged.

**Time of one residual**, [`measure_cc_closed_shell`](../../modules/cc/tests/measure_closed_shell.cpp), synthetic binary64 data, $n=60$, $o=8$, GCC Release, one BLAS thread, shared host, three runs: closed shell 0.60 to 0.61 s, spin blocks 2.04 to 2.07 s. The largest difference of the two is 1.4e-11 for elements up to 1.1e4.
The leading [operation counts](../design/cc.md#ao-backend) are $36n^4$ against $120n^4$ for the ladder and $48n^4$ against $168n^4$ for the first quarter transformations. A record of one case on one machine; nothing was optimized.

**Test runs.** Tests of the module, once per tree, two at a time on a shared host; the two tests changed afterwards were run again, and the times are those of the last runs. No complete suite and no regression test was run.

| Build | Tests passed | `cc-closed-shell` / MPFR | `cc-molecules` / MPFR |
| --- | --- | ---: | ---: |
| GCC Debug with sanitizers, binary32 and binary64 | 15 of 15 | 18.3 s | 5.6 s |
| Clang Release, binary32 and binary64 | 15 of 15 | 0.2 s | 0.6 s |
| GCC Debug with sanitizers, all types | 22 of 22 | 22.4 s / 21.0 s | 10.5 s / 27.7 s |
| GCC Release, all types | 22 of 22 | 0.5 s / 1.1 s | 1.7 s / 2.9 s |

In the first run with all types `cc-closed-shell` failed in binary128 and MPFR at the history row explained above; the test, not the library, was changed. Two tests were then shortened to stay near 30 seconds: one chain above 53 bits, and no H4 in MPFR.

**Mutations** on a scratch copy (Clang Release, binary32 and binary64), one at a time; all 50 are detected:

| Mutation | Failing test |
| --- | --- |
| $u_{kj}^{bc}$ for $u_{jk}^{bc}$, or $t$ for $u$, with $\mathcal D$; sign and factor $\tfrac12$ of both quadratic parts; factors of the ring terms; exchanged term of $\mathcal C$ missing; factor of the direct part of $\mathcal D$ (10) | `cc-closed-shell`, `cc-molecules` |
| $Q_{ik}(k,a)$ missing, in either order of the pair; exchanged pair not used, or used for $i=j$ (4) | both |
| Projection of $\mathcal W$ missing or transposed; three factors of $\mathcal F$ and of the singles; exchange with $(ki\vert lc)$; $X$, $Y$; transposed density (9) | both |
| Frozen density missing; doubles with $i=j$ not symmetrized; $\Omega$ not tested for finiteness (3) | `cc-closed-shell` |
| Parts of the energy (3) | both |
| Array beyond the plan; reference charged twice; plan of the spin blocks; second spin also held (4) | `cc-closed-shell`; `cc-memory` for the first, `cc-molecules` for the last |
| Scalar product: singles once, diagonal twice, exchange missing or doubled; completion reversed; denominators (6) | both |
| `t1_diagnostic`: electron pairs counted; both spins counted; beta left out; a wrong average of the spins; given for UHF; null for zero; zero for null; not scaled back; squares outside the range (9) | `cc-closed-shell` |
| `automatic` as spin orbitals; closed shell accepted for UHF (2) | `cc-molecules` |

The check of finiteness survived first; a test in which only the product $\mathcal Ft$ overflows was added. The third fault of the [plan](#mutations), the electrons before freezing, cannot be written in the function, which receives active orbitals only; a wrong electron count is detected.

Drafting followed the MahoQC documents only. No other quantum chemistry program's source code was read, run or consulted.

<a id="record-part-c-fixes"></a>
### Corrections of part C after the review (2026-12-25)

Reviewer: Pi, Claude Opus 5.6; judge: Pi, GPT 6.3 Astra; corrections: Pi, Claude Opus 5.6. Implementer, reviewer and fixer are the same model, so that the review is separate in task and method, not in author. The corrections themselves have not been reviewed again. No equation, threshold, plan number, fixture value or DIIS rule changed, and no arithmetic of valid data; the measurements above were not repeated for that reason.

**Default of `max_iterations`** (owner decision, 2026-12-25): 300 for MPFR at every precision, 100 for the other types; a given value replaces it ([design](../design/cc.md#solver)). The reason is the [reviewers' measurement](#record-part-b-review) of up to 117 evaluations. The thresholds and the options of the SCF are unchanged; the binary32 residual threshold is measured again in part G.
The test `cc-solver-mpfr` has a run that needs the new default: two electrons in two orbitals, $k=(01\vert01)=1/16$, gap $1/2$, denominator $-1$, no DIIS. The residual is $k+t/2-kt^2$ ([`CC-EQ-118`](../derivations/cc/cc.md#cc-eq-118) with the gap), so that $t=4-\sqrt{17}$, the correlation energy is $kt$ and a step multiplies the error by 0.485.
With the default thresholds and the default limit it converges in **186** evaluations in MPFR(256), and amplitude and energy agree with these values within four times the residual threshold. With a given limit of 100 and nothing else changed it ends in `not_converged` after 100. The test demands more than 100 evaluations, not 186. 300 is room for such cases and no guarantee at other precisions or for other systems.

| Place | Before | Now |
| --- | --- | --- |
| [Closed-shell space](../../modules/cc/src/evaluate.hpp) | A second set of orbitals was charged, not used and not refused | `internal_error` in the residual, and in the solver after its options, also without an excitation |
| [`t1_diagnostic`](../../modules/cc/src/diagnostics.cpp) | Shape of a replaced matrix of singles not compared | `internal_error` before an element is read and before the empty result without electrons |
| Message for mixed forms in [`residual.cpp`](../../modules/cc/src/residual.cpp) | `spin blocks are needed` (part B) | `closed shell and spin blocks are mixed`, since part C; the kind is `internal_error` in both. The move of the shared parts did not change the arithmetic of the spin blocks |

**Tests changed or added**

| Test | Checks |
| --- | --- |
| [`cc-solver`](../../modules/cc/tests/test_solver.cpp) | Default of `max_iterations` of every type against a number written in the test; the run above |
| [`cc-closed-shell`](../../modules/cc/tests/test_closed_shell.cpp), second set | Each matrix alone, the energies alone and a consistent copy; with an excitation, without electrons and without virtual orbitals; before a gap or memory error, after an error of the options |
| the same, solver form | Scalar product of **packed** vectors, as in the DIIS, through the number of an amplitude: two integer vectors, and a double with its exchange, for which both holes and both particles differ, against the spin blocks |
| the same, `t1_diagnostic` | Wrong shapes for the closed shell and for each spin, of equal and of other area, also without electrons, with an element that is no number |
| [`cc-molecules`](../../modules/cc/tests/test_molecules.cpp) | Both formulations from a reference with $f_{ia}\ne0$, half of its limit: the stationarity of **both** spins is this number; every array of the second set is empty |
| Rows, in `cc-closed-shell`, `cc-molecules`, `cc-water-R`, `cc-water-2R` | Each run by itself: numbering, a number of DIIS pairs that the earlier rows and `diis_size` allow, finite numbers, and a stop at the first row that meets both thresholds and nowhere else |
| Rows of two forms | `diis_size` 0 and 3: length, pairs and every row within the limit. 8: only the first two rows, which contain no extrapolation, are compared; differences, lengths and the first row with other pairs are printed by `cc-molecules` |
| Results of two forms | As before with every `diis_size`: amplitudes, parts of the energy, total energy, $\mathcal T_1$, full CI and published values, limits unchanged; the correlation energy is now compared itself |

In all runs with eight vectors of the present tests the pairs and lengths still agree. The limits of the results, $64e$ and $256e$, are far below the default thresholds and hold because the two paths are nearly the same: in a scratch copy in which the closed shell kept seven of eight vectors, both runs converged and the results differed by more than these limits (the chain in MPFR, H4, water). A rejection in one form only could therefore still fail these tests, by the result and not by the number of pairs. Part D [removed this dependence](#part-d-diis) with tighter thresholds.

*Exactness.* The rule that leaves a model out in binary32 applies to none of the present models; the two larger ones are run in binary64 only, by a separate condition.

**Mutations** on a scratch copy (GCC, optimized, all types), one at a time, after a baseline that passes in all eight runs. All 34 faults are detected:

| Mutation | Failing test |
| --- | --- |
| Default 100 for MPFR; 300 for the other types; a hidden limit of 100; a given 100 taken as the default (4) | `cc-solver-mpfr`; the second `cc-solver` |
| Second set: not tested in the residual, or in the solver; tested after the return without an excitation, only with an excitation, or before the options; each of the five parts left out (10) | `cc-closed-shell`, also in MPFR |
| Shape of the singles: not tested, by area, rows or columns only, for alpha only, not without electrons (6) | the same |
| Stationarity of beta set to zero for a closed shell (1) | `cc-molecules`, also in MPFR |
| Packed number of the exchanged double: pairs not ordered; that of the double itself; numbered in another order; its place in the block is right each time (3) | `cc-closed-shell`, packed vectors, also in MPFR |
| Rows: 9 pairs; 6 pairs after 5 rows; a plain step as one pair; last row missing; row 2 wrong; other pairs with three vectors; stop by the energy alone (7) | `cc-closed-shell`, also in MPFR, and `cc-molecules` |
| Results with eight vectors: correlation energy or an amplitude wrong by $2000e$, total energy by $2^{14}e$ (3) | `cc-closed-shell`, also in MPFR, `cc-molecules`, both water tests |
| No fault, for comparison: the seven vectors above (1) | `cc-closed-shell-mpfr`, `cc-molecules` and both water tests by the results; `cc-closed-shell` by the memory peak |

As intended, one pair less than the run had, still a possible number, in row 6 of runs with eight vectors is **not** refused by any test. In the first run of the first two packed mutations the script did not compile the test again, because of a relative include path, and other tests detected them; the script was corrected and all mutations of that header were run again. One mutation did not compile and was written differently.

**Test runs** after the corrections, only the tests of the changed code, two at a time on a shared host; none failed or was skipped:

| Build | Tests passed | Longest |
| --- | --- | --- |
| GCC Debug with sanitizers, binary32 and binary64 | 6 of 6 | `cc-water-2R` 21.2 s |
| Clang Release, binary32 and binary64 | 6 of 6 | `cc-water-2R` 1.8 s |
| GCC Debug with sanitizers, all types | 12 of 12 | `cc-molecules-mpfr` 24.2 s |
| GCC Release, all types | 12 of 12 | `cc-molecules-mpfr` 2.8 s |

Afterwards the new test of `cc-solver` was made a template for the scalar-type rules; `cc-solver` and `cc-solver-mpfr` (16.6 s with sanitizers) were built and run again in every build, and the four mutations of the default repeated, with the same results. `cc-memory` and `cc-oracle-h3` pass in every build.

No other quantum chemistry program's source code was read, run or consulted; nothing was copied or translated; no relevant prior source exposure was identified in this work.

**All tests of the module after the corrections of part C** (2026-12-25, run by Claude Code, not by the fixer), once per tree: 15 of 15 (GCC Debug with sanitizers, and Clang Release, binary32 and binary64) and 22 of 22 (GCC Debug with sanitizers, and GCC Release, all types). None was skipped; the longest took 23.9 s (`cc-molecules-mpfr` with sanitizers).

<a id="record-part-d"></a>
### Part D: ROHF reference, frozen core, symmetry check (2026-12-25)

Implemented by Pi, Claude Opus 5.6; **implemented, reviewed and judged**, with [corrections](#record-part-d-fixes). The tables of this section were made before the corrections. Scope: the ROHF [reference](../design/cc.md#reference) with the semicanonical step, the frozen core of RHF, UHF and ROHF, the values of the reference that the program of part F will write, and the [amplitudes forbidden by symmetry](../design/cc.md#symmetry). No triples, no executable. No equation, limit, default or fixture value changed; residual, solver and backends are untouched. What the documents left open is marked "clarified in implementation (M9 part D)" in the [design](../design/cc.md#reference-part-d).

| Test | Checks |
| --- | --- |
| [`cc-reference`](../../modules/cc/tests/test_reference.cpp), synthetic SCF records | Each condition of [`CC-EQ-026`](../formulation/cc/cc.md#cc-eq-026) alone, below and above its limit, opposite $f_{\mathrm{cv}}$ of the two spins accepted, and the order of the three; semicanonical energies of one spin by hand, in either space, two coupled copies included; reduction and metric after the step for each spin, the limit of the spin itself, one class empty in either spin; $L_{\mathrm s}$ and $L$; gap, separation at the cut and split copy for each spin alone, and their order; range of `frozen_core`; Roothaan energies without effect |
| the same, molecules | Energies and orbital energies independent of rotations inside the closed and the virtual class, all electrons and frozen core; one electron; alpha without virtual orbitals; one determinant from ROHF and from UHF; two active electrons over a core against full CI, in both formulations; all occupied orbitals frozen; symmetry on and off; forbidden singles and doubles just below and above the limit, for a closed shell and for spin blocks |
| `cc-ch2` | The [published CCSD energies of CH2](#published-ch2) |
| [`cc-oracle-core`](../../modules/cc/tests/check_converged_oracle.py) | Converged BeH by UHF and by ROHF and triplet LiH, each with a frozen core, against [the verifier](#independent-verifier) |
| [`cc-residual`](../../modules/cc/tests/test_residual.cpp), since part B | The fixture cases `two-cores` and `two-cores-complex` by the frozen densities of both spins, exactly |
| [`scf-typed`, `scf-mpfr-512`](../../modules/scf/tests/test_scf.cpp) | `scf::canonicalize`: species of one and two rows, a conjugate pair, numbering, labels, refused arguments |

Groups of the comparison symmetry on and off: linear LiH and HF (RHF, both formulations), BeH (ROHF) and NH (ROHF and UHF); the N atom (UHF, and ROHF in a larger basis); CH3 in $D_{3h}$ (ROHF). HF, NH, CH3 and the larger N atom are run in binary32 and binary64 only, and MPFR has LiH and its triplet, for the time of the tests.

**CH2**, binary64, carbon 1s frozen, 26 Cartesian functions. The limit is half a unit of the last printed digit plus $10^{-9}$ hartree:

| State, reference | SCF | CCSD | CCSD minus published |
| --- | ---: | ---: | ---: |
| ${}^3B_1$, UHF | -38.9330453057 | -39.0441702480 | -2.5e-7 |
| ${}^3B_1$, ROHF | -38.9279470367 | -39.0440871172 | -1.2e-7 |
| ${}^1A_1$, RHF, both formulations | -38.8862971548 | -39.0236392776 | -2.8e-7 |

With the core frozen before the semicanonical step the ROHF value is -39.0441112151, that is $-39.044111$ as [stated above](#published-ch2), and the test fails.

**Verifier**, binary64. The input contains the orbitals and the numbers of frozen orbitals of both spins; the two cores of BeH differ, which the script tests. Differences and allowances in hartree; every residual is below its threshold of 1.46e-11:

| Case | Largest difference of reference energy, correlation energy and $\Omega$ | Allowed |
| --- | ---: | ---: |
| BeH, UHF | 1.8e-15 | 2.1e-13 |
| BeH, ROHF | 5.3e-15 | 2.1e-13 |
| LiH triplet, ROHF, two active electrons | 1.3e-15 | 1.1e-13 |
| the same, lowest root over 10 determinants | 1.9e-16 | 4.3e-13 |

LiH with frozen core, RHF, minus full CI of the `ci` library with the same core: 9.5e-7 (binary32), -9.8e-15 (binary64), -3.9e-33 (binary128) and -3.0e-27 (MPFR), in the last case above the rounding because the thresholds allow it.

<a id="part-d-measurements"></a>
**Measured against the limits.** Largest ratios over all molecules of the tests, 26 functions at most:

| Type | $r_{\sigma}$ and its limit $a_K\max(1,\lVert B_{\sigma}\rVert_F)$ | Ratio | Metric after the step and $a_K$ | Ratio |
| --- | --- | ---: | --- | ---: |
| binary32 | 1.32e-6, 4.43e-5 (H2+) | 0.030 | 3.30e-6, 2.28e-5 (BeH) | 0.15 |
| binary64 | 1.47e-15, 8.26e-14 (H2+) | 0.018 | 6.58e-14, 1.84e-13 (CH2) | 0.36 |
| binary128 | 9.34e-33, 4.53e-31 (BeH) | 0.021 | 2.48e-33, 2.46e-32 (H2+) | 0.10 |
| MPFR(256) | 1.65e-76, 6.42e-75 (H2+) | 0.026 | 3.16e-76, 3.31e-75 (LiH triplet) | 0.10 |

The factor of the reduction limit stays as designed. The metric of CH2 is that of its SCF orbitals; the step leaves it nearly unchanged, so a test after the step can fail by rounding if the SCF orbitals are just within the limit. $\lVert f_{ia}\rVert$ is up to 5.2e-2 hartree in these cases.

| Type | Largest forbidden singles | Largest forbidden doubles | Limit | Case |
| --- | ---: | ---: | ---: | --- |
| binary32 | 5.5e-7 | 1.2e-7 | 2.8e-3 | CH3 |
| binary64 | 1.6e-15 | 1.5e-16 | 1.2e-7 | CH3 |
| binary128 | 1.2e-67 | 6.4e-68 | 1.1e-16 | LiH |
| MPFR(256) | 5.0e-154 | 2.3e-154 | 3.3e-38 | LiH |

The limit lies far above all of them. These values of clean runs do not say how small a fault the limit finds; [one experiment](#part-d-forbidden-angle) of the reviewer does so for one case. The limit is not fitted here and remains for part G. In LiH the forbidden numbers are products of rounding errors, hence their size below $e$; in BeH and N they are exactly zero.

**Symmetry on and off, and equal determinants.** Limit $16$ times the larger of the residual threshold and the orbital gradient limit of the SCF: 8.2e-4, 2.3e-10, 6.6e-24 and 1.3e-38 hartree. Largest differences of the correlation energy: 2.4e-7 in binary32 (HF) and 3.9e-15 in binary64 (N, larger basis); between ROHF and UHF of N 6.4e-8, 2.3e-15 and 1.2e-33 (binary128). The limit of binary32 is weak; the same comparisons in the longer types carry the evidence.

<a id="part-d-diis"></a>
**Comparison of the formulations, corrected.** The tests of part C compared two forms within $64e$ or $256e$ although the default thresholds stop far above, so that both had to take the same path. They now converge below the comparison limit when eight vectors are used: thresholds of $8e$ for the chain, $16e$ for H4, $128e$ for the other molecules and for water. No limit was changed.
In scratch copies in which one form alone kept seven, and then four, of eight vectors, all of them pass. For water at $2R$ the largest difference of an amplitude is then $45e$ and $78e$, at $R$ $13e$ and $10e$, within $256e$; the total energies are equal. With thresholds of $256e$ H4 in binary32 differs by $89e$ and fails its limit of $64e$, with $16e$ by $9.8e$.

**Unchanged programs.** `scf::canonicalize` is a new public function around the private one that `solve` calls; the path of `solve` is unchanged. Commit `5a252a3` and the working tree, GCC Release with all types: 123 runs over the regression and sample inputs in their own scalar types agree in exit status, standard error, side-car files and output, apart from revision, times and data paths.

**Test runs**: all tests of the module and the four of `scf` with changed code, once per tree, two at a time. None failed or was skipped. No complete suite and no regression test was run.

| Build | Tests passed | `cc-reference` | `cc-ch2` | `cc-reference-binary128` | `cc-reference-mpfr`, `-symmetry`, `-classes` |
| --- | --- | ---: | ---: | ---: | ---: |
| GCC Debug with sanitizers, binary32 and binary64 | 18 of 18 | 40.0 s | 42.3 s | | |
| Clang Release, binary32 and binary64 | 18 of 18 | 2.0 s | 2.1 s | | |
| GCC Debug with sanitizers, all types | 31 of 31 | 30.4 s | 32.3 s | 14.3 s | 15.7 s, 21.0 s, 30.3 s |
| GCC Release, all types | 31 of 31 | 1.8 s | 2.6 s | 10.8 s | 1.4 s, 2.6 s, 4.2 s |

These are elapsed times on a host loaded by other work (load 8 to 14 on 6 cores). Separate runs of the two trees with sanitizers needed at most 30 s of processor time for any of these tests. The longest test was the unchanged `cc-water-2R`, 59.7 s in the first tree, 26 s in a quieter run.
An earlier complete run under a load of 14 to 17 also passed; only types of declarations and the form of the constants of CH2 were changed after it, for the scalar-type rules.

**Mutations** on a scratch copy of the library (GCC Release), one at a time; all 46 are detected:

| Mutation | Failing test |
| --- | --- |
| Core frozen before the step; no step; density of the alpha core for beta; core missing in the density, or twice (5) | `cc-reference`, `cc-ch2`, `cc-oracle-core` |
| Roothaan energies; energy altered after the step; defect measured before the step, or with the occupied–virtual block (4) | the same |
| Condition of $f_{\mathrm{ov}}$, of $f_{\mathrm{co}}$ or the sum missing; stationarity measured after the step (4) | `cc-reference` |
| Sum of alpha alone; sum demanded of each spin (2) | `cc-reference`, `cc-ch2`, `cc-oracle-core` |
| Reduction not tested with an empty virtual, or an empty occupied class, or for alpha only; limit of alpha, or the larger limit, for both; metric after the step not tested, or for alpha only (7) | `cc-reference` |
| $L_{\mathrm s}$ from alpha; $L$ without the new energies (2) | `cc-reference` |
| $g$ without the defect; gap of alpha only (2) | `cc-molecules`; the second also `cc-reference` |
| At the cut: separation, or split copy, of one spin only; separation before split copy; beta first; range to the alpha population, or negative (8) | `cc-reference` |
| Labels of the SCF kept; step without symmetry; rotation inside each copy only (3) | `cc-reference`; the last also `scf-typed` |
| Occupied and virtual space mixed (1) | all, with `scf-typed` |
| Partner rows rotated differently (1) | `scf-typed` |
| Forbidden singles, or doubles, not limited; species of alpha for beta; every quartet allowed, or every one forbidden; limit without $\lVert t\rVert$; doubles tested first (7) | `cc-reference` |

In a first run ten of them survived: the reduction with an empty occupied class, the larger limit, $L_{\mathrm s}$ and $L$, the order of the spins at the cut, and five of the forbidden amplitudes. Tests for them were added, and all mutations were run again. A core taken by the order of the SCF columns changes nothing for the canonical orbitals of RHF and UHF and was left out.

No other quantum chemistry program's source code was read, run or consulted; nothing was copied or translated; no relevant prior source exposure was identified in this work.

<a id="record-part-d-fixes"></a>
### Part D: corrections after review and judgement (2026-12-25)

Reviewer: Pi, Claude Opus 5.6; judge: Pi, GPT 6.3 Astra; corrections: Pi, Claude Opus 5.6. Implementer, reviewer and fixer are the same model, so that the review is separate in task and method, not in author. The corrections themselves have not been reviewed again. No equation, limit, default or fixture value changed, and no result of valid data; no wrong energy was found.

The test runs, the 46 mutations, CH2, the verifier, the comparison of the formulations and the unchanged programs [above](#record-part-d) are evidence for the code **before** these corrections and were not repeated for all builds.

| Place | Before | Now |
| --- | --- | --- |
| [`make_reference`](../../modules/cc/include/mahoqc/cc/scf_reference.hpp) | `frozen_core` and group could be left out | Both must be given. Compile probe: with both given it compiles; without the group, without both, or without the number the compiler finds no matching function |
| [`check_forbidden`](../../modules/cc/src/forbidden.cpp) | Null without a group, before any other test | Form, both members of the group and the numbers of both spins first; labels without a group are `internal_error` |
| [`scf::canonicalize`](../../modules/scf/src/scf.cpp) | Two copies with the same number, or numbers and multiplicities that do not fit, were accepted | [`whole_copies`](../design/scf.md) refuses them; `make_reference` applies the same test to RHF, UHF and both boundaries of ROHF |
| the same | Some numerical failures did not name the stage | Every one does; kind and text are kept, and `solve` is unchanged |

**Tests changed or added**

| Test | Checks |
| --- | --- |
| [`scf-typed`, `scf-mpfr-512`](../../modules/scf/tests/test_scf.cpp) | Both rows of the second copy named as the first; copy numbers and declared multiplicities that are negative, too large or do not fit; rows, widths and a copy across the boundary; a species without a copy and permuted numbers accepted; the stage with its spin in the message for an operator that is no number |
| [`cc-reference`](../../modules/cc/tests/test_reference.cpp), labels | Wrong rows, numbers and boundaries for RHF, UHF and ROHF, where every species exists |
| the same, arguments of `check_forbidden` | Each number of each spin, the form, half a group, labels of one or both spins without a group; with symmetry off null, amplitudes not read |
| the same, closed–virtual block | Coupling of the **lowest** orbital, cancelling between the spins: the same $\lVert f_{ia}\rVert$ of both spins with 0 and with 1 frozen |
| the same, cut | A separation of $2d$ with $d<2d<4r$, while the other gaps are far larger than $g$: refused at the cut, by $g$ and not by $d$ |
| the same, HF | One forbidden double of equal spins with its antisymmetric partners, for alpha and for beta alone: norm $\lvert x\rvert$, accepted at half the limit and refused at 1.5 times it. It is forbidden by the angular momenta along the axis, three zeros and one of magnitude one |
| the same, LiH6 in $C_3$ | A conjugate pair of species, see below |
| the same, N | The occupied space of ROHF and UHF for each spin, by $CC^{\mathsf T}$ over the common AO functions, before the energies are compared |
| the same, triplet LiH | Rotations inside all three classes, two open orbitals of different energy included, without symmetry; the classes are tested by the densities of the SCF; semicanonical energies and CCSD energy with 0 and 1 frozen, as for BeH |

**Conjugate pair.** Li on the axis and two unlike triangles of H, turned against each other by a general angle, ROHF with four alpha electrons and one beta electron; a model, not a stable molecule, binary32 and binary64. The working group is $C_3$ without descent, with one species A and one pair of three copies. Two virtual copies are coupled by $f^{\alpha}$, as a complex number of modulus 5.94e-3 hartree and of arbitrary phase. The test turns one copy so that the coupling is skew only, which only the flag of the pair takes into account; see the [correction after the CI](#part-d-ci-correction).
Symmetry on and off agree with 0 and 1 frozen in the semicanonical energies and in the correlation energy, which differs by at most 1.1e-7 (binary32) and 1.1e-16 (binary64) hartree over the four BLAS kernels named there, limits 8.2e-4 and 2.3e-10 (Clang, after that correction). An amplitude of A A A E counts as forbidden and one of A A E E does not, as the averages of the characters over the group, 0 and 2, demand.

**Measurements of the new cases**, apart from the tables above:

| Type | Largest $r_{\sigma}$ and limit | Largest metric and $a_K$ | Forbidden singles, doubles and limit (LiH6) | Occupied spaces of N, largest element and limit |
| --- | --- | --- | --- | --- |
| binary32 | 2.1e-6, 1.9e-4 (LiH triplet) | 1.7e-6, 2.3e-5 (LiH triplet) | 1.4e-6, 4.6e-8, 2.8e-3 | 6.3e-5, 8.2e-4 |
| binary64 | 4.1e-15, 3.5e-13 (LiH triplet) | 4.4e-15, 4.3e-14 (LiH triplet) | 7.8e-15, 1.4e-16, 1.2e-7 | 3.2e-12, 2.3e-10 |
| binary128 | 3.4e-33, 3.0e-31 (LiH triplet) | 3.7e-33, 3.7e-32 (LiH triplet) | | 2.3e-32, 6.6e-24 |
| MPFR(256) | 2.4e-76, 2.7e-74 (LiH triplet) | 3.4e-76, 3.3e-75 (LiH triplet) | | |

The forbidden singles of LiH6 are larger than those of CH3 above, still far below the limit. The limit of N is the first-order limit of the energies, $16$ times the larger of the residual threshold and the orbital gradient limit.

<a id="part-d-forbidden-angle"></a>
**Which fault the limit for forbidden amplitudes finds**, one experiment of the reviewer on the code before the corrections, not repeated here. HF, RHF, closed-shell form, one frozen orbital; the lowest virtual orbital is mixed with the first virtual one of another species, the CCSD equations are solved again, and the angle grows in steps of $\sqrt{10}$:

| Type | Largest angle accepted, singles and doubles | Smallest angle refused | Limit |
| --- | --- | ---: | ---: |
| binary32 | 9.5e-3; 1.3e-4, 1.4e-3 | 3.0e-2 | 2.8e-3 |
| binary64 | 3.0e-7; 4.1e-9, 4.5e-8 | 9.5e-7 | 1.2e-7 |

Angles in radians. This is one fault in one molecule, neither a general threshold of detection nor a calibration of the limit; its width remains for part G.

**Runs of the fixer**, GCC Release with all types, and binary32 and binary64 with sanitizers, two tests at a time: 13 of 13 and 7 of 7 tests passed, namely those of `cc-reference`, `cc-ch2`, `cc-molecules` and `cc-water` in all their variants, `scf-typed`, `scf-mpfr-512` and the module boundaries. After a last change of comments the tests with changed sources were built again and passed again, 9 of 9 and 3 of 3.
`cc-reference` needs 33 s of processor time with sanitizers on the loaded host (30 s user, 4 s system) and about 2 s in the optimized build; elapsed times there were up to ten times longer and say nothing about the tests. No complete suite and no regression test was run.

**Mutations** on scratch copies (GCC, `-O1`, all types), one at a time, after clean copies that pass; all 29 are detected by the test named:

| Mutation | Failing test |
| --- | --- |
| Labels: repeated copy, range of the number, multiplicity, row, copy of a row, width of a pair, boundary not tested; stage not added (8) | `scf-typed` |
| `make_reference`: labels not tested; only the species tested; alpha boundary for beta; closed boundary of ROHF missing (4) | `cc-reference` |
| Pair flag passed as `false` (1) | `cc-reference`, LiH6: the reduction fails; for one spin alone see the [correction after the CI](#part-d-ci-correction) |
| Cut compared with $d$ (1) | `cc-reference` |
| Frozen rows left out of $\lVert f_{ia}\rVert$ (1) | `cc-reference` |
| `check_forbidden`: numbers, virtual numbers, or numbers of beta not tested; form; half a group; labels; labels of beta (7) | `cc-reference` |
| Alpha–alpha, or beta–beta doubles skipped (2) | `cc-reference`, HF |
| Every quartet with a pair allowed, or every one forbidden (2) | `cc-reference`, LiH6 |
| In the test: an occupied and a virtual orbital of UHF mixed for N; rotation across closed–open, and across open–virtual (3) | `cc-reference` |

In a first run the row of a copy survived, because its test was refused by the copy number as well; a case with a wrong row alone was added. The last three show that the assertions on the spaces are sensitive; they are faults of the input, not of the library.

No other quantum chemistry program's source code was read, run or consulted; nothing was copied or translated; no relevant prior source exposure was identified in this work.

**After the corrections of part D** (2026-12-25, run by Claude Code, not by the fixer): the tests of the module and those of the changed `scf` code, once per tree: 20 of 20 (GCC Debug with sanitizers, and Clang Release, binary32 and binary64) and 33 of 33 (GCC Debug with sanitizers, and GCC Release, all types). None was skipped. In GCC Release the longest took 33.1 s (`symbolic-cc-order`) and 27.8 s (`cc-reference-binary128`) elapsed on the loaded host.
With sanitizers and all types some elapsed times were far longer, up to 1743 s (`cc-water-R`), because other work held the processors. One of them, `cc-residual` with 1271 s, was run once more alone to see this: 28 s elapsed, 17 s of processor time.

**`mahoqc-scf` before and after part D**, with the corrections: 140 runs of the inputs of M3 and M4 in binary32, binary64, binary128, MPFR(256) and MPFR(320), GCC Release. Exit code, messages, output files and JSON are equal, apart from `/run/started`, the time of the run, and the fields left out of the comparison: source revision, timings, provenance and data directory. In 33 of the 140 runs both programs end with exit code 1, with the same output.

<a id="part-d-ci-correction"></a>
**Correction after the CI** (2026-12-25, Pi, Claude Opus 5.6). The commit of part D failed in the CI job `clang` (Clang without a build type, binary32 and binary64): 458 of 459 tests passed, `cc-reference` did not. In binary32 the coupling of the two virtual copies of LiH6 had the real part 5.86e-3 and the skew part -9.74e-4 hartree, and the test demanded a skew part above 1e-3.

*Cause.* A fault of the test, not of the library. The eigenvectors of a conjugate pair are fixed only up to a rotation of the two rows of each copy, so that the coupling $x+iy$ of two copies has an arbitrary phase. The kernel of OpenBLAS changes it, the modulus stays. The last row is from the log of the CI job, the others are from the runs below; Clang with and without `-O3` gives the same values.

| Kernel | $x$, $y$ in binary32 | $x$, $y$ in binary64 | Modulus |
| --- | --- | --- | --- |
| Zen (the default of the host used), Haswell | -1.31e-3, 5.80e-3 | 5.54e-3, 2.15e-3 | 5.94e-3 |
| Sandybridge | 1.09e-3, 5.84e-3 | 5.64e-3, -1.87e-3 | 5.94e-3 |
| Nehalem | -4.63e-3, 3.72e-3 | -1.08e-3, -5.84e-3 | 5.94e-3 |
| CI, kernel not recorded | 5.86e-3, -9.74e-4 | not reached | 5.94e-3 |

*Correction.* The test demands that the modulus is above 1e-3 and then turns the rows of the second copy so that $x=0$. This rotation commutes with the group, keeps labels, energies and densities, and acts on both spins, whose ROHF orbitals are common. After it all four elements of the coupling are tested, for alpha and for beta, against $0$ and $\pm\lvert x+iy\rvert$ with the limit $256\,e$; they are off by at most 1.1e-6 (binary32) and 1.9e-15 (binary64). For beta the coupling is three times as large, because the operator of [`ROH-EQ-002`](../formulation/scf/hartree-fock.md#roh-eq-002), diagonal between virtual orbitals, is $(3f^{\alpha}-f^{\beta})/2$ there.
The references of LiH6 are made from these orbitals. Without the flag the reduction then leaves a defect of $2\lvert x+iy\rvert$ = 1.19e-2 for alpha and at least three times that for beta, against limits of at most 2.5e-4, whatever orientation the SCF returned. No library code, limit or fixture value changed.

*Mutation* on scratch copies, LiH6 alone, both types. The SCF orbitals were turned to the phases 0, -9.4 (that of the CI), 45, 90 and 180 degrees before the first reference; at 0 and 180 degrees the coupling has no skew part. "Before" is the old test without its assertion on the skew part. Clang without a build type, kernel Zen; both types give the same verdicts.

| Library | Before | Now |
| --- | --- | --- |
| Correct | Passes at all five | Passes at all five |
| Flag `false` for alpha alone | **Passes at 0 and 180 degrees**, fails at the other three | Fails at all five; at 0 and 180 degrees only by the turn, defect 1.19e-2 |
| Flag `false` for beta alone, and for both spins | Fails at all five | Fails at all five |

Beta found the mutation of both spins before as well: its virtual space holds a third copy, which alpha occupies, and the phases of three couplings cannot all be removed by turning copies. A scan of both relative phases with the couplings of either type gives about 2.8e-3 as the smallest possible defect. The loss at an unlucky orientation was that of the alpha step.

*Runs*, in the Ubuntu 26.04 environment of the CI (Clang 21.1.8, GCC 15.2.0, OpenBLAS 0.3.32 with 64-bit integers, one thread) on an AMD Ryzen Threadripper 3970X. The kernels were chosen with `OPENBLAS_CORETYPE`, and OpenBLAS itself reported each as in use (`OPENBLAS_VERBOSE=2`); without a choice it takes Zen. SkylakeX was not run.

| Build | Tests | Kernels | Result |
| --- | --- | --- | --- |
| Clang without a build type, as the CI job; binary32 and binary64 | `cc-reference`, `cc-ch2` | default, Haswell, Zen, Sandybridge, Nehalem | 10 of 10 pass |
| Clang Release (`-O3`), the same types | the same | the same five | 10 of 10 pass |
| GCC Release, all types | `cc-reference` and `cc-ch2` in all their variants | default | 6 of 6 pass |

For one kernel the two Clang builds print the same numbers in `cc-reference`. The energies of CH2 are off the published ones by at most 2.8e-7 hartree, limit 5.01e-7. The forbidden singles and doubles of LiH6, now from the turned orbitals, are at most 4.1e-6 and 9.5e-8 (binary32) and 8.4e-15 and 1.4e-16 (binary64), limits 2.8e-3 and 1.2e-7; the table of measurements above holds the values before this correction. No test was run with sanitizers, no other test and no regression test.

*Other assertions of part D.* Those of `cc-reference`, `cc-molecules`, `scf-typed` and `cc-oracle-core` were read for signs, order and orientation; none other had to change. One depends on rounding by its nature: the metric after the semicanonical step must be refused for at least one of 64 rotations that start at the limit. It was refused for 25 to 41 of them, for each spin, type and kernel. The rotations inside the classes of BeH and of triplet LiH, which have s functions only and no degenerate orbitals, change every column by at least 0.22 for every choice of the orbital signs, and the test demands 0.01.

<a id="record-part-e"></a>
### Part E: triples correction (2026-12-25)

Implemented by Pi, Claude Opus 5.6; since then reviewed and judged. The tests, numbers, runs and mutations of this section were made **before** the [corrections](#record-part-e-fixes), which say what changed; the two values corrected in the table of the models are marked there. Scope: $E_{(\mathrm T)}$ in [spin blocks and for the closed shell](../design/cc.md#triples), its memory plan and its [interface](../design/cc.md#triples-interface). No executable. No equation, limit, plan number, default or fixture value changed; residual, solver, reference and backends are untouched. What the documents left open is marked "clarified in implementation (M9 part E)" in the design.
This is evidence of implementation correctness. The orders of the correction are a property of the equations, shown by the [order test](#order-test) of the verifier and not repeated here; the C++ energies are connected with it by the comparison with the same verifier.

| Test | Checks |
| --- | --- |
| [`cc-triples`](../../modules/cc/tests/test_triples.cpp), fixture | Every $W$ and $U$ of the 14 real and 5 complex cases with triples, **equal**, with $f_{ia}\ne0$; total and three parts against the records of the verifier. Cases with $f$ not diagonal are compared through [`CC-EQ-030`](../formulation/cc/cc.md#cc-eq-030), solved for the C++ numerators; 7 real and 3 complex cases have diagonal $f$ and negative denominators and are also compared directly |
| the same, definition | $W$, $t_1V$ and $fT_2$ separately, equal to direct sums of [`CC-EQ-028`](../formulation/cc/cc.md#cc-eq-028) over spin orbitals, all nine choices per term, real and complex, with unequal numbers of holes and particles of the two spins, frozen orbitals and an empty beta spin; AO against dense backend; antisymmetry of the elements that are not independent |
| the same, forms | Numerators of the spin blocks as combinations of $w$ and $z$, equal; energy and each part, $o=2$ (only $i=j>k$ and $i>j=k$) to 4; numbers of hole triples and slices |
| the same, invariances | Two systems without interaction: total and each part. Rotation inside a degenerate level: unchanged; of two different levels: [`CC-EQ-030`](../formulation/cc/cc.md#cc-eq-030) unchanged, the diagonal denominators wrong |
| the same, sums | Large, small and cancelling factors, another exponent, disjoint maxima of $W$ and $W+U$, numerators whose square is below the range; compensation inside a hole triple and over hole triples, with terms of half a unit |
| the same, contract | Every refusal of the [interface](../design/cc.md#triples-interface) and their order: a solution not converged in the residual or the energy, without rows, of another reference or shape; denominator equal to $-3g$ with the name of the triple; both limits at the plan and one byte below; amplitudes, block, slice and $f$ not finite; nothing asked of the backend without a triple |
| [`cc-memory`](../../modules/cc/tests/test_memory.cpp) | All plan numbers of the [design](../design/cc.md#memory) and others by hand, exchanged spins, overflow; peak of the counter and bytes requested from `operator new` against numbers by hand, with the closed shell, equal spins and five mixed slices as the largest; refusal one byte below the plan before an array is made; what CCSD leaves behind; two cases in which the triples need more than CCSD |
| [`cc-water-triples-R`, `-2R`](../../modules/cc/tests/test_molecules.cpp) | Water, cc-pVDZ, both forms from one RHF result; position relative to full CI |
| [`cc-ch2`, `cc-ch2-singlet`](../../modules/cc/tests/test_reference.cpp) | The [published CCSD(T) energies of CH2](#published-ch2) |
| [`cc-reference`, `cc-reference-symmetry`](../../modules/cc/tests/test_reference.cpp) | Rotations of the ROHF orbitals inside their three classes; symmetry on and off, coupled copies and a conjugate pair included; now also for the triples |
| [`cc-oracle-triples`](../../modules/cc/tests/check_converged_oracle.py) | Converged BeH by ROHF with one frozen orbital, not the same for both spins, against the verifier (`--evaluate`) |

**CH2**, binary64, carbon 1s frozen. The limit is $0.501\cdot10^{-6}$ hartree, as for CCSD:

| State, reference | CCSD(T) | Minus published | $t_1$ part | Fock part |
| --- | ---: | ---: | ---: | ---: |
| ${}^3B_1$, UHF | -39.0459004971 | -4.97e-7 | 2.3e-5 | 7.8e-16 |
| ${}^3B_1$, ROHF | -39.0458560768 | -7.7e-8 | 8.2e-6 | -6.1e-6 |
| ${}^1A_1$, RHF, spin blocks | -39.0263098720 | 1.3e-7 | 1.6e-5 | -1.6e-15 |

The closed shell passes the same comparison. The UHF value lies close to the rounding boundary of the printed number and is just inside the limit. With the core frozen before the semicanonical step the ROHF value is -39.0458806288, that is $-39.045881$ as [stated above](#published-ch2); without the Fock term it is -39.0458499412, and with the Roothaan energies -39.0461395870. All three fail.

**Water**, cc-pVDZ, all electrons, thresholds far below the default. Differences of the two forms in units of $e$ (hartree); the limit is $256e$. No digits are compared with the book, which has a figure only:

| | $R$ | $2R$ |
| --- | ---: | ---: |
| CCSD(T) | -76.2412018000 | -75.9554852184 |
| Minus full CI ([published](#published-values)) | 6.6e-4 | -3.8e-3 |
| $E_{(\mathrm T)}$ | -3.0853e-3 | -2.58523e-2 |
| $t_1$ part | 8.79e-5 | 1.79e-3 |
| Closed shell minus spin blocks: total, connected, $t_1$ part | 0.01, 0.01, 0.001 | 0.41, 0.48, 0.08 |

At $2R$ the energy is below full CI, as expected.

**Verifier.** BeH, ROHF: $E_{(\mathrm T)}=-5.914\cdot10^{-6}$ hartree with a Fock part of $-4.95\cdot10^{-7}$; total and three parts differ by at most 1.9e-20, allowed 2.1e-13. Each part must exceed 1000 times the allowance, so that a missing one is noticed. In this system there is no triple of equal spins; those are covered by the fixture and CH2.

**Models: measured against the limits.** Largest deviation of the total or a part, in units of $e$ times the sum of the sizes of the terms. The limits, 16 and for the elimination 64, count roundings and were the same for all types:

| Comparison | Limit | binary32 | binary64 | binary128 | MPFR(256) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Fixture, energy, real / complex | 16 | 0.79 / 0.57 | 0.91 / 0.29 | 0.79 | 0.79 |
| Fixture through [`CC-EQ-030`](../formulation/cc/cc.md#cc-eq-030), real / complex | 64 | 17.8 / 0.54 | 9.4 / 0.93 | 9.4 | 17.8 |
| Closed shell and spin blocks | 16 | 0.79 | 1.2 | 0.79 | 0.42 (†) |
| Two systems | 16 | 0.42 | 0 | 0 (†) | |
| Rotations | 16 | | 1.5 | 1.5 | 0.76 |
| Different levels, diagonal denominators: must be large | | | 2.4e12 | 2.7e30 | 3.0e73 |

(†) After the [corrections](#record-part-e-fixes), with the cases stated there. The value of two systems in binary128 was 0.42 with five holes of each spin.

The smallest deviation caused by a wrong energy formula in the mutations below was 1.1e5 units, in binary32.

**Molecules**, two runs of the same state. The limit is that of [part D](#record-part-d), 8.2e-4, 2.3e-10, 6.6e-24 and 1.3e-38 hartree. In binary32 it is larger than every correction here, so that binary32 shows nothing; the other types carry the evidence:

| Largest difference of $E_{(\mathrm T)}$, hartree | binary32 | binary64 | binary128 | MPFR(256) |
| --- | ---: | ---: | ---: | ---: |
| Symmetry on and off | 1.2e-8 | 3.3e-15 (N, larger basis) | 3.5e-36 | no triple |
| Rotated classes, BeH and LiH triplet | 3.6e-11 | 8.3e-20 | 8.6e-38 | 9.4e-81 |

**Time and memory**, [`measure_cc_triples`](../../modules/cc/tests/measure_triples.cpp), synthetic binary64 data, one BLAS thread, AMD Ryzen Threadripper 3970X, GCC 15.2 Release, three runs each; the last row Clang 21.1. Processor time in seconds:

| $n$, $o$ | Closed shell | of which slices, made alone | Spin blocks | Peak bytes, closed shell and spin blocks | Planned |
| --- | ---: | ---: | ---: | ---: | ---: |
| 24, 5 | 0.019 | 0.0048 | 0.070 to 0.071 | 706120, 1176248 | 760656, 1263040 |
| 60, 8 | 1.91 to 1.94 | 0.80 to 0.81 | 9.4 to 9.6 | 13049728, 21565952 | 13478400, 22196224 |
| 60, 8, Clang | 1.74 to 1.78 | 0.79 to 0.80 | 9.0 to 9.1 | the same | the same |

The code makes per hole triple of the closed shell six products of $v^4$ and six of $ov^3$ multiply–adds, as in the [design](../design/cc.md#ao-backend). By the counts there the spin blocks with $n=60$, $o=8$ need 6.3 times as many slices and 3.8 times as many multiply–adds in the contractions as the closed shell. Applied to the two measured parts, 0.81 s and 1.12 s, this gives 9.4 s, which is what was measured.
Both forms give the same energy in all printed digits. A record of two cases on one machine; nothing was optimized.

**Test runs**, all tests of the module once per tree, twelve at a time, elapsed times. Afterwards `cc-reference-mpfr-classes`, 35.7 s with sanitizers, was divided into two tests of 23.4 s and 11.2 s; all variants of `cc-reference` were built and run again in every tree and passed. None failed or was skipped. No complete suite and no regression test was run.

| Build | Tests passed | `cc-triples` / MPFR | `cc-water-triples-2R` | `cc-ch2`, `-singlet` | `cc-memory` |
| --- | --- | ---: | ---: | ---: | ---: |
| GCC Debug with sanitizers, binary32 and binary64 | 24 of 24 | 16.2 s | 24.6 s | 20.1 s, 9.9 s | 1.1 s |
| Clang Release, binary32 and binary64 | 24 of 24 | 0.1 s | 1.1 s | 0.7 s, 0.5 s | 0.1 s |
| GCC Debug with sanitizers, all types | 36 of 36 | 21.5 s / 13.2 s | 24.3 s | 19.4 s, 9.7 s | 2.3 s |
| GCC Release, all types | 36 of 36 | 0.8 s / 0.6 s | 1.2 s | 0.8 s, 0.5 s | 0.1 s |

No other test took more than 28.1 s. Water, the symmetry comparison and the singlet of CH2 are tests of their own for the time.

**Mutations** on scratch copies (Clang Release, binary32 and binary64), one at a time; all 127 are detected:

| Mutation | Failing test |
| --- | --- |
| Closed shell: each term of $z$; index of $f$; weights of $i=j>k$ and $i>j=k$; coefficients of $r$; slices, holes and particles exchanged; hole and particle term missing or reversed (20) | `cc-triples` |
| Equal spins: signs of hole and particle permutations; slice of another hole; conjugation, one pair exchanged, exchange integral; $t_1$ and Fock term missing; conjugate $f$ (15) | `cc-triples` |
| Mixed block, $W$: each term and each entry of $P(ij)$ and $P(ab)$ missing or reversed; slice of the other hole; conjugation; one pair exchanged; a term that spin selection forbids (30) | `cc-triples` |
| Mixed block, $U$: each of the ten terms; exchange; conjugation; $f$ of the wrong spin or conjugate (14) | `cc-triples` |
| Slice kept for another hole, or of the wrong spin; frozen orbital in the sums (3) | `cc-triples` |
| Denominators and energy: gap of the wrong spin, sign, particles; conjugate product, imaginary part, parts exchanged, $U$ missing, particles counted twice; a block left out (10) | `cc-triples` |
| Sums: plain products; division by the maxima; exponent not followed; correction left at the old exponent; no compensation inside a hole triple, or over them (6) | `cc-triples` |
| Contract: refusals left out or at another limit; amplitudes tested before the plan; plan of CCSD or of the triples not compared (12) | `cc-triples`, `cc-memory` |
| Charges and rows of the plan (14) | `cc-memory` |
| Core frozen before the step; Roothaan energies; Fock term missing (3) | `cc-ch2` |

In the first run four survived: compensation, a nonfinite slice, amplitudes tested before the plan, and the plan of the triples not compared before the iteration. None was equivalent; tests were added for all four. Three did not compile and were written differently.
Most of the others were run before these tests were added and before some types were written out in the code for the scalar-type rules, and were not repeated.
The molecular tests were tried with faults of their own: the weight of $i=j>k$, the coefficient 4 of $r$ and a missing $t_1$ term of the closed shell fail `cc-ch2-singlet` and both water tests; a missing $(bd\vert ck)$ term fails these, `cc-ch2` and `cc-oracle-triples`; an orbital energy of the second run changed by 0.25 hartree fails `cc-reference` and `cc-reference-symmetry`.
A missing Fock term of **equal** spins is not seen by any molecular test, only by `cc-triples`.

No other quantum chemistry program's source code was read, run or consulted; nothing was copied or translated; no relevant prior source exposure was identified in this work.

<a id="record-part-e-fixes"></a>
### Part E: corrections after review and judgement (2026-12-25)

Reviewer: Pi, GPT 6.3 Astra; judge and corrections: Pi, Claude Opus 5.6. Implementer, judge and fixer are the same model; only the review is by another one. The corrections themselves have not been reviewed again. No equation, sum, plan number, limit, default or fixture value changed.

One fault gave a wrong energy without an error: the separate public step for the triples accepted converged amplitudes of the same molecule whose orbital had since changed its sign. The other faults concern the order of refusals, one refusal of valid data, and gaps in the tests.

| Place | Before | Now |
| --- | --- | --- |
| [`solve_with_triples`](../../modules/cc/include/mahoqc/cc/triples.hpp) | Four public steps that a program had to call in order; nothing enforced it | [One public call](../design/cc.md#triples-interface) in that order, which accepts no solution; its steps `check_triples` and `triples` are private |
| [`triples`](../../modules/cc/src/triples.cpp), order | `not_converged` before the tests of the energies | What identifies the solution first (`internal_error`), then `not_converged`, now with the last residual and energy change |
| the same, denominators | Tested for all particles, also $a=b$ in one spin, which is no triple | Test and energy use one traversal; the closed shell keeps all particles, since its sum has them. The order of the sum is the same |

**Tests changed or added**

| Test | Checks |
| --- | --- |
| [`cc-triples`](../../modules/cc/tests/test_triples.cpp), public call | Equal, bit for bit, to the separate steps: amplitudes, history, energies, parts, bytes; both plans; every real type |
| the same, limit | 24 functions, two electrons of each spin, no history, limit at the CCSD plan, both forms: `invalid_input` at `cc.memory_mib`, and the dense backend has seen no request of any kind |
| the same, phase | The sign of one alpha particle changed in $C$ and $f$: the public call gives the old correction and parts. Control: the private step with the old amplitudes gives another number, see below |
| the same, contract | Both faults in one solution; the whole text of `not_converged` with and without an energy change and without a row; the name of a real triple at equality; for equal spins a level so high that only three times this particle exceeds the range: accepted; a real triple that exceeds it: refused; the closed shell, where three times one particle is a term: refused |
| the same, MPFR | Closed shell against spin blocks with $o=2$, $v=2$ and 3 |
| the same, sizes | At most three active holes per spin in binary128 and MPFR: compensation with three holes or particles in place of five, for all types; in binary128 two systems with 2, 1 and 1, 2 holes, and three holes with a core in place of four. Binary32 and binary64 keep the larger cases |
| [`cc-memory`](../../modules/cc/tests/test_memory.cpp) | At every refusal of the triples also the bytes requested, not only the number of requests |
| [`cc-reference`](../../modules/cc/tests/test_reference.cpp) | HF in both forms with orbitals that break the symmetry of the labels, and NH with wrong labels of beta, through the public call: `numerical_failure` for the forbidden amplitudes after requests for blocks and before any for a slice |
| `cc-reference-symmetry`, `cc-ch2`, `cc-ch2-singlet` | The same checks as before, through the public call; symmetry and frozen core together |
| [`cc-water-triples-R`, `-2R`](../../modules/cc/tests/test_molecules.cpp) | Now also the comparison of the formulations with tight thresholds, which was in `cc-water-R` and `-2R`; the triples use its solutions, so that these are computed once. No assertion was dropped |

The refusals of `cc-reference` through the public call solve CCSD once more, because the call returns no solution when it refuses and the test keeps its check of the energy.

**Measurements**

| Quantity | Value | Limit |
| --- | ---: | ---: |
| Closed shell and spin blocks, MPFR(256), units of $e$ times the sum of the sizes | 0.42 | 16 |
| The same in binary128, with the smaller case | 0.79 | 16 |
| Two systems, binary128, smaller case | 0 | 16 |
| Phase, public call against the old correction, every type, the same units | 0 | 16 |
| Phase, old amplitudes: 3.32e-8 in place of 2.17e-7 hartree | 85 % off | more than 50 % |
| Bytes requested at a refusal: evaluation; one run; triples above CCSD | 131 to 133; 215; 242 to 244 | 512 |

The numbers of bytes are the same in all four builds. The arrays by which the mutations below were noticed have 42144 and 84480 bytes.
The energies of CH2 and of water, the differences of the forms and all maxima of unchanged cases are those of the tables [above](#record-part-e), in all printed digits.

**Mutations** on scratch copies (GCC Release, all types), one at a time, after a clean copy that passes; all 45 are detected. The 22 of the groups "Denominators and energy" and "Contract" above were repeated because loops, order and calls changed; the others were not and remain evidence for unchanged code.

| Mutation | Failing test |
| --- | --- |
| Public call: `check_triples` left out, or after `solve` (2) | `cc-triples` |
| `check_forbidden` left out, after the triples, or with an empty group (3) | `cc-reference`; the first and the last also `cc-reference-symmetry` |
| `not_converged` before the tests of the energies; residual, or energy change, missing in the message (3) | `cc-triples` |
| Denominators tested for all particles of equal, or of mixed spins; last particle left out, or left out in the closed shell alone (4) | `cc-triples` |
| $a\le b$ in the common traversal (1) | `cc-triples`, by the name of the triple. In the energy alone it would change nothing, because the numerators with $a=b$ are zero |
| Array of the size of the triples plan before the refusal, in `check_triples` and in the evaluation (2) | `cc-memory` |
| No compensation inside a hole triple, or over them (2) | `cc-triples` |
| Weight of $i=j>k$; Fock term of the closed shell (2) | `cc-triples-mpfr` alone |
| Water, triples of one form: $t_1$ part off by 1e-12 hartree; one $t_1$ term missing; $(bd\vert ck)$ missing (3) | `cc-water-triples-R`, `-2R` |
| Denominators and energy, repeated (10) | `cc-triples` |
| Contract, repeated (12) | `cc-triples`; three of them also `cc-memory` |

In the first run one survived, the last particle left out in the closed shell alone; the case of the closed shell in the test of the range was added for it.

**Test runs**, the tests of the triples, the memory, the molecules, water, the references, CH2, the converged verifier cases and the module boundaries, once per tree with the final code, sixteen at a time, elapsed times. None failed or was skipped. No complete suite and no regression test was run.

| Build | Tests passed | `cc-triples` / MPFR | `cc-water-2R` | `cc-water-triples-2R` | `cc-ch2`, `-singlet` | `cc-memory` | Longest |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| GCC Debug with sanitizers, binary32 and binary64 | 15 of 15 | 16.5 s | 16.4 s | 23.7 s | 19.4 s, 9.8 s | 1.0 s | 23.7 s |
| Clang Release, binary32 and binary64 | 15 of 15 | 0.1 s | 0.8 s | 1.1 s | 0.7 s, 0.5 s | 0.1 s | 1.1 s |
| GCC Debug with sanitizers, all types | 22 of 22 | 17.9 s / 16.6 s | 16.7 s | 23.8 s | 19.3 s, 9.9 s | 2.3 s | `cc-molecules-mpfr`, 27.9 s |
| GCC Release, all types | 22 of 22 | 0.5 s / 0.9 s | 0.9 s | 1.1 s | 0.8 s, 0.5 s | 0.1 s | `cc-reference-binary128`, 7.0 s |

No other quantum chemistry program's source code was read, run or consulted; nothing was copied or translated; no relevant prior source exposure was identified in this work.

<a id="record-part-f"></a>
### Part F: `mahoqc-cc`, manual, `--version` (2026-12-25)

Implemented by Pi, Claude Opus 5.6; implemented, reviewed and judged, with [corrections](#record-part-f-fixes). Statements that were too broad are corrected here. Scope: the [executable](../design/cc.md#executable-contract) with its [manual page](../manual/mahoqc-cc.md), the option [`--version`](../design/runtime-model.md#version-option) of every executable with the exception in [`AGENTS.md`](../../AGENTS.md), and in the module the [summary of the amplitudes](../design/cc.md#output-details) and the bytes of the CCSD plan as a member of the solution. Not in scope: regression cases, samples, the external comparison and the calibration (part G).
No equation, limit, plan number, threshold, default or fixture value changed. What the documents left open is marked "clarified in implementation (M9 part F)". This is evidence of implementation correctness: the energies are those of the library, tested in parts B to E.

| Test | Checks |
| --- | --- |
| [`cc-executable-schema`](../../apps/cc/tests/test_cc.py) | Absent `cc`, `{}` and the written defaults give the same document; the SCF part equal to `mahoqc-scf`; every key with wrong types and at and beyond the ends of its range, the upper end of `max_iterations` only since the [corrections](#record-part-f-fixes); unknown keys and thresholds; thresholds that are not positive or not representable; complex and unavailable types; `cc` refused by the ten other executables; convergence in the last allowed evaluation; missing output directory; full standard output |
| `cc-executable-results-*`, with [`test_cc_output`](../../apps/cc/tests/test_output.cpp) | Every leaf of `results.cc` and the four CC thresholds, and no other leaf, against a new calculation by the library from the echoed input: the same text of every number except `singles_norm`, `doubles_norm` and `t1_diagnostic`, which agree with loops over the arrays within 64 units; JSON types, empty objects and additional thresholds only since the [corrections](#record-part-f-fixes). The expected values do not use the encoder of the program, and the largest amplitudes come from such loops too. RHF in both forms, UHF, ROHF with two different cores, both models; no symmetry, no beta electron, no virtual orbital, no correlated electron, so that each member that may be null is seen null and not null. All four types |
| in all of these | `planned_bytes` in binary32 and binary64 against the [tables](../design/cc.md#memory), written again in the test; sums of the energies; echo with defaults; `auto` nowhere |
| `cc-executable-ch2-*`, `-water-*` | [Published energies](#published-values) of CH2 (UHF, ROHF, RHF in both forms, `frozen_core` 1) and water, `ccsd` and `ccsd(t)` |
| `cc-executable-symmetry` | LiH, BeH by ROHF, OH by UHF and ROHF, one frozen orbital, both models: symmetry on and off, and $C_1$ on request. OH descends from $C_{\infty v}$ to $C_{2v}$ during the SCF, so that only the final group fits the labels |
| `cc-executable-memory-*` | Be with 28 functions, no history, spin blocks: CCSD needs 1047808 bytes, 768 below one MiB, and is accepted with `memory_mib` 1; the triples need 1738816 and are refused with both numbers, with `max_iterations` 2, which would otherwise end in `not_converged`; the closed shell likewise. With 33 functions 1049336 bytes, 760 above one MiB, are refused with 1 and accepted with 2 |
| `cc-executable-order`, `-exhausted` | Inputs with two faults, below; the message of `not_converged` with the numbers of the last row, every type |
| `cc-executable-replay-*`, `-hostile` | A restart; the echo run again gives the same document except `run`; checksums and names of all files, none for the amplitudes; no CC output as a restart file; decimal comma and hostile MPFR environment, and the same without them |
| [`cc-closed-shell`](../../modules/cc/tests/test_closed_shell.cpp) | `summarize` with numbers by hand, unequal spins, ties, a frozen orbital, refusals |
| [`io-input`](../../modules/io/tests/test_input.cpp) | `cc` for its owner only; the complex types for `ci`, `cc` and others |
| [`executables-version`](../../apps/common/tests/test_version.py) | Each of the eleven executables: the line from `provenance.version` and `source_revision` of its own error document, exit status 0; a named pipe called `--version`, an open standard input, an unreadable and a removed directory, a wrong `MAHOQC_BASIS_DATA_DIR`: nothing is read; with an argument beside it the usage error of before; a failed write. The form with a known, modified and unknown commit. The list of executables equals that of the build files |

**Order of failures.** Pairs produced by an input, not every pair of the [order](../design/cc.md#failure-order): an unknown top-level key, an unknown threshold, the scalar type and `method.name` each before a value in `cc`; since the [corrections](#record-part-f-fixes) the scalar type before a `cc` that is no object, this before `method`, and `cc.model` before `symmetry.occupations`; unknown key before a value; values in their order; `memory_mib` before the thresholds; thresholds before `closed_shell`; `closed_shell` before the range of the core; this range before the SCF limit and before an unreadable restart; SCF not converged before the reference; loose SCF convergence before a negative gap; negative gap before a split core;
split core before a small separation, and both before the memory; memory before CCSD not converged. The negative gap is that of an atom with four pairs in 1s and 2p by fixed occupations.
Not produced by an input: failures of the metric, the stationarity, the semicanonical step, the denominators and the forbidden amplitudes; the [library tests](#record-part-d) have them.

**Published energies**, binary64, from the output of the executable, in hartree. The limit is $0.501\cdot10^{-6}$; both forms of RHF print the same ten decimals:

| Case | CCSD | Minus published | CCSD(T) | Minus published |
| --- | ---: | ---: | ---: | ---: |
| CH2 ${}^3B_1$, UHF | -39.0441702480 | -2.5e-7 | -39.0459004971 | -5.0e-7 |
| CH2 ${}^3B_1$, ROHF | -39.0440871172 | -1.2e-7 | -39.0458560768 | -7.7e-8 |
| CH2 ${}^1A_1$, RHF | -39.0236392776 | -2.8e-7 | -39.0263098720 | 1.3e-7 |
| Water, $R$ | -76.2381164518 | -4.5e-7 | -76.2412018000 | |
| Water, $2R$ | -75.9296329197 | 8.0e-8 | -75.9554852184 | |

The CCSD(T) values are those of [part E](#record-part-e) in all digits printed there. `t1_diagnostic` is 0.00546 at $R$, 0.0438 at $2R$ and 0.00901 for CH2.

**Mutations** on scratch copies (GCC Release, all types), one at a time, after a clean copy that passes; 100 of 101 are detected, and one changed nothing:

| Mutation | Failing test (`cc-executable-` left out) |
| --- | --- |
| Defaults: model, core, `diis_size`, `memory_mib`, residual threshold; both thresholds exchanged; 300 evaluations for all types (7) | `schema` or `results-*` |
| MPFR: default of 100 evaluations, or 300 only at 256 bits (2) | `results-mpfr-*` |
| Given option not used: core not passed, formulation, `max_iterations`, `diis_size`, triples (5) | `results-*` or `schema` |
| Group not passed to the reference, to `solve_with_triples`, to `check_forbidden`; the group before the descent; `check_forbidden` left out for `ccsd` (5) | `symmetry` |
| MiB as $10^6$ bytes; limit not passed; bounds of `memory_mib`; plan of CCSD zero; plan of the triples replaced by that of CCSD, or by the peak (7) | `memory-*`, `results-*`; the bounds `schema`, `order` |
| Null member filled, or filled member null: triples and their plan, diagnostic, energies, semicanonical members, symmetry, `cc_forbidden`, residual without an iteration (12) | `results-*` |
| Energies of the wrong level: `energy.total` at the CCSD level, reference, both totals; parts and norms exchanged (7) | `results-*` |
| Alpha and beta exchanged, or one used for both: records, counts, amplitudes, gaps, checks, semicanonical energies; semicanonical numbers for UHF (13) | `results-*` |
| Orbital numbers from one, of the active or of the virtual orbitals only; lists of largest amplitudes; history without its first row; unit (8) | `results-*` |
| Echo with `auto`, without defaults or thresholds, given text rewritten; model; warning missing or for RHF (7) | `schema`, `replay-*`, `results-*` |
| Refusal left out, or with another kind, location or order; triples compared with the limit after CCSD; `cc` accepted elsewhere; CC output as a restart file (15) | `order`, `schema`, `memory-below`, `replay-*` |
| `--version` reading its input or standard input, accepted with other arguments, exit status, form, failed write; missing in the SCF programs or in the converter; a new executable that is not registered, or without the option (12) | `executables-version` |

The one not detected left out the special case of the word `unknown`, which has seven letters like the shortened commit. The case was removed from the code, and the two mutations of the changed lines were repeated. A first run of the mutations was stopped and made again, because its list of targets missed `mahoqc-mp2` and the clean copy failed.

**Existing programs.** HEAD before this part was built from its archive (GCC Release, all types) and every one of the ten executables was run with it and with the new build, one thread, over all 153 inputs of the regression cases and samples as given; the program of a case also in every scalar type with a stored reference; for the successes of the program of an input, and of `mahoqc-scf`, also the replay of the echoed input, SCF restarts into six programs and the conversion of saved CI integrals; and wrong calls. Exit status, standard error, the whole JSON except `run`, `version` and `source_revision`, and the names and bytes of all files were compared.
The comparison was made twice. The first one read a number and a string with the same characters as equal and wrote some real numbers of the replayed inputs as strings, so that a change of the JSON type would not have been seen. The judge repeated it completely, with the types kept and with literal replays:
2355 runs, 1224 with status 0 and 1131 with status 1, 3652 files, no difference.

**Test runs** with the final code: the tests of `cc`, of `io` and of every executable, `executables-version` and the rules for scalar types and compiler options, once per tree, sixteen at a time, elapsed times. None failed or was skipped. No complete suite and no regression test was run.

| Build | Tests passed | of these `cc-executable-*` | Longest of them | `schema` | `ch2-rohf` | `executables-version` |
| --- | --- | ---: | --- | ---: | ---: | ---: |
| GCC Debug with sanitizers, binary32 and binary64 | 155 of 155 | 20 | `water-2R-closed_shell`, 24.0 s | 21.6 s | 18.8 s | 8.1 s |
| Clang Release, binary32 and binary64 | 155 of 155 | 20 | `memory-below`, 1.0 s | 1.0 s | 0.8 s | 0.7 s |
| GCC Debug with sanitizers, all types | 235 of 235 | 27 | `order`, 34.4 s | 27.0 s | 19.4 s | 11.9 s |
| GCC Release, all types | 235 of 235 | 27 | `results-mpfr-rohf-ccsd`, 2.6 s | 1.1 s | 0.8 s | 0.8 s |

In these runs `order` contained what is now `exhausted`. It took 34.4 s with sanitizers and all types and was divided without a change of its assertions; both parts were then run in every tree and passed, 15.7 s and 16.0 s with sanitizers and all types.
With sanitizers one calculation of water or CH2 takes 10 to 19 s, most of it for the integrals; therefore they are separate tests. Tests of earlier milestones that take longer than 30 s are unchanged.

**The program built without Git** prints `mahoqc-cc unknown-m009-dev (unknown)`; `executables-version` passes there as well.

No other quantum chemistry program's source code was read, run or consulted; nothing was copied or translated; no relevant prior source exposure was identified in this work.

<a id="record-part-f-fixes"></a>
### Part F: corrections after review and judgement (2026-12-25)

Reviewer: Pi, GPT 6.3 Astra; judge and corrections: Pi, Claude Opus 5.6. Implementer, judge and fixer are the same model; only the review is by another one. The corrections themselves have not been reviewed again. Review and judgement found no wrong number and no wrong orbital.
No production code changed, except one comment in [`diagnostics.hpp`](../../modules/cc/include/mahoqc/cc/diagnostics.hpp): `summarize` needs the orbitals of `reference` in their order, which it cannot test when the numbers of orbitals agree, and what the selection costs. No equation, limit, plan number, default, accepted decision or signal behaviour changed.

| Test | Added |
| --- | --- |
| [`test_cc_output`](../../apps/cc/tests/test_output.cpp), used by `schema`, `symmetry` and `results-*` | Every leaf with its JSON type: real numbers are numbers in binary32 and binary64 and strings in binary128 and MPFR, counts are numbers, null is not `"null"`. An empty object is a leaf. The names of the top-level `thresholds` are exactly the five of `mahoqc-scf` and the four of CC, with symmetry on and off and for an atom |
| [`cc-executable-schema`](../../apps/cc/tests/test_cc.py) | `max_iterations` 9223372036854775807 accepted and echoed; one more, and the token `1e2`, refused. `input.cc` as given after an error |
| `cc-executable-order` | `cc` that is null together with a complex type, and with a `method` that is no object; a wrong `cc.model` together with an unknown species in `symmetry.occupations`, and the latter alone |
| `cc-executable-results-*`, all types | Two triplets by UHF with exactly one double: H2 in 6-31G, two alpha electrons; C with four s functions, all alpha orbitals occupied, two beta electrons. Spins, numbers, magnitude equal to `doubles_norm`, triples correction zero. Before, no double of equal spins was in a list |
| [`cc-closed-shell`](../../modules/cc/tests/test_closed_shell.cpp) | Five doubles of spin blocks by hand: two of alpha–beta, then alpha–alpha before beta–beta of the same number, then alpha–beta. In the case with unequal spins the two spins now freeze different orbitals |

**Documents.** The [manual page](../manual/mahoqc-cc.md): `spectrum.defect` of ROHF, units, order of errors, echo, no file with all amplitudes, spin, what is tested on the reference. A [failed output](../manual/outputs.md#error-documents) gives status 1 if the write returns an error; if the reader of a pipe has gone, the program may end by a signal without a message. The [design](../design/cc.md#output-details): the echo after an error, and the [place](../design/cc.md#failure-order) of `symmetry.occupations`.

**Mutations** on scratch copies (Clang Release, binary32 and binary64), one at a time, after a clean copy that passes, each against all 21 `cc-executable-*` tests of this build; all 16 are detected. The first seven had survived in the review. The 101 mutations above were not repeated.

| Mutation | Failing test (`cc-executable-` left out) |
| --- | --- |
| First number of a pair as a string; `cc_metric` as a string; an additional threshold (3) | `schema`, `symmetry`, `results-*` |
| `max_iterations` above 1000 refused (1) | `schema` |
| Doubles of equal spins left out of the list; second spin always beta (2) | `results-*` |
| First spin always alpha (1) | `results-*`, by the triplet of C alone |
| An additional empty object in `results.cc`, or inside `solver` (2) | `results-*`, `schema` and others; the one in `solver` only by `test_cc_output` |
| `"null"` for `freeze_gap`; `singles_norm` as a string (2) | `schema`, `results-*` and others |
| Echo completed before the range of the core is tested (1) | `schema` |
| Wrong `cc.model` accepted (1) | `schema`; `order`, at the pair with the occupations |
| Sections that are not objects tested before the scalar type (1) | `order` |
| `summarize`: equal magnitudes in reverse order (1) | `cc-closed-shell`, `symmetry`, `results-*` |
| `summarize`: numbers of the first spin for the second (1) | `cc-closed-shell` alone, by the case with unequal spins |

For the wide types outputs in binary128 and MPFR were changed by hand: an energy as a number, a norm as a number, `symmetry_arithmetic` missing. `test_cc_output` refuses all six.

**Test runs**, `cc-executable-*` and `cc-closed-shell*`, once per tree with the final code, sixteen at a time, elapsed times. None failed or was skipped. No complete suite and no regression test was run.

| Build | Tests passed | `schema` | `order` | `results-*` | Longest |
| --- | --- | ---: | ---: | ---: | --- |
| GCC Debug with sanitizers, binary32 and binary64 | 22 of 22 | 22.3 s | 16.4 s | 5.3 s, 6.4 s | `cc-closed-shell`, 24.2 s |
| Clang Release, binary32 and binary64 | 22 of 22 | 1.0 s | 0.4 s | 0.3 s, 0.3 s | `memory-below`, 1.0 s |
| GCC Debug with sanitizers, all types | 30 of 30 | 27.3 s | 17.4 s | 6.3 s to 22.1 s | `cc-closed-shell-mpfr`, 28.0 s |
| GCC Release, all types | 30 of 30 | 1.0 s | 0.4 s | 0.3 s to 2.5 s | `results-mpfr-rohf`, 2.5 s |

No source of another program changed, so that the [comparison of the existing programs](#record-part-f) was not repeated after the corrections.

No other quantum chemistry program's source code was read, run or consulted; nothing was copied or translated; no relevant prior source exposure was identified in this work.

<a id="record-part-g"></a>
### Part G: regressions, samples, PySCF, calibrations, manual (2026-12-25)

Implemented by Pi, Claude Opus 5.6; reviewed and judged, with [corrections](#record-part-g-fixes) that are entered in this text. Whole suites and the regressions of M0 to M8 were left to the [closure run](#closure-run), and a last reading of the [source comparisons](#source-fidelity) as well; both were made on 2026-12-26.
No code of the library or of a program changed, and no equation, limit, plan number, threshold or default. Outside the tests only [`io_check_input`](../../modules/io/tests/check_input.cpp), a test tool, has a new option `--cc`. No fault of a program was found.

**Regression cases**: at part G 31 [cases](../../regressions/M000009/README.md), 34 runs with the scalar types, with self references from a clean build of `2304e03`; the later [O2 reference in binary32](#o2-binary32) makes 35 runs; the [plan](#regressions) says what each case is for. What is compared is in the [harness design](../design/regression-harness.md#cc-checks).

- *Published values*, in binary64: CCSD of water at $R$ and $2R$ and CCSD and CCSD(T) of CH2, with the Hartree–Fock energies of its ROHF and RHF references, are external references. The largest differences are those of [part F](#record-part-f), at most $5.0\cdot10^{-7}$ hartree, within half a unit of the last printed digit and $10^{-9}$ hartree.
- *Two electrons.* H2 in cc-pVDZ, singlet by RHF and triplet by UHF, minus full CI of `mahoqc-ci`: $-1.5\cdot10^{-14}$ and $6.4\cdot10^{-15}$ hartree, within the limit $2.4\cdot10^{-10}$, with triples exactly zero.
- *The Fock term of (T) for equal spins.* [Part E](#record-part-e) found that no molecular test sees it. In a scratch copy of the library without this term the correction changes by $7.6\cdot10^{-5}$ hartree for O2 (ROHF, 6-31G, two frozen pairs), $5.6\cdot10^{-6}$ for N, $4.1\cdot10^{-7}$ for CH2 and $2.6\cdot10^{-7}$ for NH2, and by less than $10^{-15}$ for UHF and RHF. The tolerance is $2.4\cdot10^{-10}$; `cc-o2-rohf-core` run with that copy fails.
  O2 in cc-pVDZ gives $6.4\cdot10^{-5}$ but took 44 s with sanitizers; 6-31G takes 6 s.
- *CCSD(T) and full CI* of water: above at $R$, below at $2R$, as expected.

| Build | Runs passed | Longest, elapsed, sixteen at a time |
| --- | --- | --- |
| GCC Release, all types | 34 of 34 | `cc-water-2r-blocks`, 0.9 s |
| Clang Release, binary32 and binary64 | 32 of 32 | `cc-water-2r-blocks`, 0.9 s |
| GCC Debug with sanitizers, binary32 and binary64 | 32 of 32 | `cc-water-2r-blocks`, 18.7 s |
| GCC Debug with sanitizers, all types | 34 of 34 | `cc-water-2r-blocks`, 18.6 s |

In the first run `cc-lih-rhf-mpfr` and `cc-li-rohf-binary128` failed in binary64: the planned bytes were listed in `comparison.json` and were compared with those of the wider type, whose numbers are larger. They are compared in the CC checks, for the same type only. One at a time in GCC Release every test takes below 1 s, so that every case is `fast`.

**The harness detects changes.** `test_cc_checks` and `test_cc_run` of [`test_regression_tools.py`](../../tests/test_regression_tools.py) accept every archive and refuse about a hundred changes, each by its own message. In scratch copies each condition of `cc_checks.py` was removed in turn, 93 in all, and 23 further changes were made there, in the echo and in the calls;
all but one were detected by these two tests. This says something about the conditions that existed. The review found conditions that were **missing**, on amplitude records, number forms, signs, limits, small sums and files; they are [added](#record-part-g-fixes). With the program itself behind a filter that changes its output, each of the following failed at the case meant for it:

| Change | Case |
| --- | --- |
| CCSD energies by $10^{-9}$ hartree, consistently | `cc-nh2-uhf-core` |
| `cc_residual` in the output, or in output and echo | `cc-water-r-triples` |
| `singles_norm` by $10^{-9}$ | `cc-nh2-rohf-all` |
| `fock_coupling` by $10^{-9}$ hartree; `gate` | `cc-ch2-triplet-rohf`; `cc-n-rohf-core` |
| Echo of `cc`: `diis_size`; `auto` | `cc-water-r-core`; `cc-water-2r-blocks` |
| Exit status 1 with a success; 0 with `not_converged` | `cc-water-2r-ccsd`; `cc-water-rhf-exhausted` |
| Bytes, location or kind of an error | `cc-water-r-memory`, `cc-methane-split-core`, `cc-nh2-uhf-closed` |
| One published value by one or two units of its last digit | `cc-water-2r-triples`, `cc-ch2-triplet-rohf`, `cc-ch2-singlet-rhf` |

**Samples**: four [inputs](../../samples/M000009/README.md), RHF, frozen core, UHF and ROHF. All commands of the samples of every milestone were run as printed.

**`cc-oracle-core` without mpmath** was reported as skipped although its comparisons had been made. The full CI root, which alone needs mpmath, is now `cc-oracle-core-root`; with mpmath hidden it is skipped, and `cc-oracle-core` and `cc-oracle-triples` pass, which need none.

`cc-water-rhf-exhausted` tests kind, location, the words of the message and an exit status other than 0. The two numbers, the whole message and the status 1 are tested by [`cc-executable-exhausted`](../../apps/cc/tests/test_cc.py), for every scalar type of the build.

<a id="external-cc-results"></a>
**PySCF.** First run of [`compare-cc.py`](../../tools/blackbox/compare-cc.py) against the clean build of `2304e03`, PySCF 2.15.1, NumPy 2.5.5, exit status 0, 12 s. [Systems, settings and limits](#external-cc) were written before it and not changed. MahoQC minus PySCF, and the largest change of an energy between the two settings, in hartree; the limits are $10^{-8}$ and $10^{-9}$:

| System | Hartree–Fock | CCSD correlation | CCSD | (T) | CCSD(T) | Between settings |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Water, $R$ | 7.1e-14 | -3.3e-14 | 4.3e-14 | 3.0e-14 | 7.1e-14 | 4.2e-11 |
| Water, $R$, frozen core | 7.1e-14 | -4.5e-14 | 1.4e-14 | 2.9e-14 | 4.3e-14 | 4.1e-11 |
| Water, $2R$ | -2.3e-13 | 4.4e-13 | 2.3e-13 | 3.0e-13 | 5.4e-13 | 2.4e-10 |
| Water, $2R$, frozen core | -2.3e-13 | 7.2e-13 | 5.0e-13 | 4.0e-13 | 9.0e-13 | 2.3e-10 |
| N2, frozen core | 5.7e-13 | 8.1e-13 | 1.4e-12 | 7.0e-15 | 1.4e-12 | 5.9e-11 |
| NH2, UHF | 1.1e-13 | 1.3e-14 | 1.2e-13 | -5.7e-14 | 6.4e-14 | 2.5e-11 |
| NH2, UHF, frozen core | 1.1e-13 | 1.1e-14 | 1.2e-13 | -5.1e-14 | 7.1e-14 | 2.5e-11 |

Largest projector distance $1.1\cdot10^{-11}$, limit $10^{-7}$. The documented masks show the lowest orbitals of each spin as frozen. Two controls ended with status 1: the correction changed by $2\cdot10^{-8}$ hartree fails all seven systems, all-electron energies in place of frozen-core ones the four systems with a core. A [second run](#record-part-g-fixes) after a change of the guards printed the same numbers. **ROHF is not compared**, for the [reason above](#external-cc).

<a id="binary32-residual"></a>
**Residual threshold of binary32.** The owner kept the default $8e^{3/4}=5.13\cdot10^{-5}$ hartree until this measurement. Scratch program with the solver and the test molecules of the module, GCC Release, OpenBLAS kernel Zen with one thread, `diis_size` 8, no symmetry, closed shell for RHF and spin blocks otherwise. For every system the same window: the default run ends at evaluation $m$; a second run with thresholds of $e^3$ goes to $m+25$, and the last 20 rows, $m+6$ to $m+25$, count.
"Room" is the default threshold divided by the **largest** residual of the window. The last two columns are binary32 with the default minus a separate binary64 run with its defaults, SCF and integrals included. $n$ is the number of basis functions, all retained; $L$ the largest orbital energy; residuals and energies in hartree. "Residual, window" is the range of the 20 single rows; the room and all statements on the floor use its upper end.

*Geometries*, in bohr; C2H4 and NH3 are those of [`regressions/molecules`](../../regressions/README.md), the others models:

| System | Construction |
| --- | --- |
| H2O | O at the origin, H at (±1.43, 0, 1.11) |
| 2 H2O; 2, 4 and 6 H2O in 6-31G | Copies of equal orientation, copy $k=0,1,\ldots$ moved by $5.7k$ along $y$ and, for odd $k$, by 0.7 along $x$ |
| 3 H2O | Copies of equal orientation on an equilateral triangle in the $xy$ plane, edge 5.7 |
| 4 H2O in cc-pVDZ | Copies of equal orientation on a regular tetrahedron, edge **6.0**, one face in the $xy$ plane |
| $k$ H2 | Bond 1.4 along $z$; copies moved by $4.5k$ along $y$ and, for odd $k$, by 0.5 along $x$ |
| H4 and H6 chains | On $z$, distances 2.0 and 1.6 in turn, beginning with 2.0 |
| CH4, SiH4; 2 CH4 | H at $s\,(a,b,ab)$ with $a,b=\pm1$, $s=1.19$ and 1.62; second CH4 moved by 7.5 along $y$ |
| Diatomic molecules | N2 2.08, HF 1.73, HCl 2.41, LiH 3.0, OH 1.83, O2 2.28, CO 2.13, Ne–Ne 5.5 |
| H2S; NH2 | H at (±1.82, 0, 1.75); at (±1.51, 0, 1.2) |
| CH3 | Planar, H at (2.04, 0, 0) and (−1.02, ±1.7667, 0) |

| System | Basis | $n$ | $o_{\alpha}$, $o_{\beta}$ | $L$ | Evaluations | Residual, window | Room | Correlation energy | Hartree–Fock energy |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| H2O | 6-31G | 13 | 5, 5 | 20.6 | 8 | 3.5e-6 to 9.2e-6 | 5.61 | -2.5e-7 | 8.9e-6 |
| N2 | 6-31G | 18 | 7, 7 | 15.7 | 8 | 8.6e-6 to 3.1e-5 | 1.65 | 2.5e-6 | 1.5e-5 |
| 2 H2O | 6-31G | 26 | 10, 10 | 20.6 | 9 | 4.9e-6 to 7.9e-6 | 6.52 | 1.2e-6 | -1.3e-5 |
| 4 H2O | 6-31G | 52 | 20, 20 | 20.6 | 9 | 6.2e-6 to 9.5e-6 | 5.39 | -1.6e-8 | 1.4e-4 |
| 6 H2O | 6-31G | 78 | 30, 30 | 20.6 | 10 | 1.1e-5 to 1.5e-5 | 3.44 | -4.5e-7 | -7.4e-5 |
| H2 | cc-pVDZ | 10 | 1, 1 | 3.6 | 6 | 1.6e-6 to 6.0e-6 | 8.55 | -3.5e-8 | -8.2e-7 |
| Ne | cc-pVDZ | 14 | 5, 5 | 32.8 | 6 | 3.2e-6 to 7.8e-6 | 6.58 | 1.3e-6 | -4.0e-5 |
| Ar | cc-pVDZ | 18 | 9, 9 | 118.6 | 7 | 3.8e-6 to 1.0e-5 | 4.92 | 5.8e-8 | -6.1e-5 |
| HF | cc-pVDZ | 19 | 5, 5 | 26.3 | 8 | 6.4e-6 to 1.4e-5 | 3.79 | 2.4e-7 | -4.6e-6 |
| LiH | cc-pVDZ | 19 | 2, 2 | 2.5 | 9 | 1.6e-6 to 5.6e-6 | 9.23 | -1.1e-7 | -7.5e-6 |
| OH, UHF | cc-pVDZ | 19 | 5, 4 | 20.6 | 9 | 6.7e-6 to 1.3e-5 | 3.91 | -1.2e-6 | 1.5e-5 |
| H4 chain | cc-pVDZ | 20 | 2, 2 | 4.3 | 9 | 6.7e-6 to 1.1e-5 | 4.79 | -1.1e-6 | 6.9e-7 |
| HCl | cc-pVDZ | 23 | 9, 9 | 104.8 | 8 | 8.8e-6 to 1.6e-5 | 3.13 | -1.6e-6 | -8.8e-4 |
| HCl, 5 frozen | cc-pVDZ | 23 | 4, 4 | 104.8 | 7 | 6.2e-6 to 1.8e-5 | 2.89 | -9.5e-7 | -8.8e-4 |
| H2O | cc-pVDZ | 24 | 5, 5 | 20.6 | 8 | 1.2e-5 to 2.3e-5 | 2.24 | 3.3e-6 | 3.2e-5 |
| H2O, 1 frozen | cc-pVDZ | 24 | 4, 4 | 20.6 | 8 | 9.8e-6 to 2.3e-5 | 2.22 | 1.6e-6 | 3.2e-5 |
| NH2, ROHF | cc-pVDZ | 24 | 5, 4 | 15.6 | 10 | 1.2e-5 to 1.7e-5 | 3.02 | 9.4e-7 | -3.1e-5 |
| CO | cc-pVDZ | 28 | 7, 7 | 20.7 | 9 | 1.3e-5 to 2.6e-5 | 1.99 | 5.9e-7 | 5.2e-5 |
| H2S | cc-pVDZ | 28 | 9, 9 | 92.0 | 9 | 1.7e-5 to 2.9e-5 | 1.77 | -9.3e-7 | -1.4e-4 |
| N2 | cc-pVDZ | 28 | 7, 7 | 15.7 | 9 | 1.9e-5 to 4.2e-5 | 1.22 | 6.3e-7 | 9.7e-7 |
| 2 Ne | cc-pVDZ | 28 | 10, 10 | 32.8 | 7 | 5.6e-6 to 1.7e-5 | 3.11 | 1.1e-6 | -3.8e-5 |
| O2, UHF | cc-pVDZ | 28 | 9, 7 | 20.8 | 9 | 1.2e-5 to 2.0e-5 | 2.54 | 3.9e-7 | -1.7e-5 |
| CH3, ROHF | cc-pVDZ | 29 | 5, 4 | 11.2 | 9 | 1.5e-5 to 2.3e-5 | 2.22 | -1.2e-7 | -9.5e-5 |
| NH3 | cc-pVDZ | 29 | 5, 5 | 15.5 | 10 | 1.7e-5 to 3.1e-5 | 1.64 | -2.4e-7 | 9.3e-6 |
| 3 H2 | cc-pVDZ | 30 | 3, 3 | 3.7 | 7 | 7.3e-6 to 1.0e-5 | 5.12 | 7.1e-7 | 6.6e-6 |
| H6 chain | cc-pVDZ | 30 | 3, 3 | 5.0 | 12 | 3.6e-5 to 7.3e-5 | 0.70 | -4.2e-7 | 2.5e-6 |
| CH4 | cc-pVDZ | 34 | 5, 5 | 11.2 | 8 | 2.4e-5 to 3.7e-5 | 1.40 | 1.0e-6 | 3.2e-4 |
| SiH4 | cc-pVDZ | 38 | 9, 9 | 68.8 | 8 | 1.9e-5 to 2.8e-5 | 1.86 | 6.2e-7 | 1.3e-3 |
| C2H4 | cc-pVDZ | 48 | 8, 8 | 11.2 | 16 | 4.8e-5 to 6.3e-5 | 0.82 | 6.2e-7 | 9.5e-5 |
| 2 H2O | cc-pVDZ | 48 | 10, 10 | 20.5 | 10 | 1.8e-5 to 2.6e-5 | 1.95 | 9.6e-7 | 1.2e-4 |
| 6 H2 | cc-pVDZ | 60 | 6, 6 | 3.7 | 7 | 1.3e-5 to 1.5e-5 | 3.31 | 9.4e-7 | -1.6e-5 |
| 2 CH4 | cc-pVDZ | 68 | 10, 10 | 11.2 | 10 | 3.7e-5 to 4.3e-5 | 1.18 | 5.3e-7 | -1.1e-4 |
| 3 H2O | cc-pVDZ | 72 | 15, 15 | 20.6 | 11 | 3.1e-5 to 4.0e-5 | 1.28 | 2.3e-6 | -4.3e-4 |
| 3 H2O, 3 frozen | cc-pVDZ | 72 | 12, 12 | 20.6 | 10 | 2.8e-5 to 4.2e-5 | 1.23 | 1.1e-6 | -4.3e-4 |
| 4 H2O | cc-pVDZ | 96 | 20, 20 | 20.6 | 14 | 4.3e-5 to 7.1e-5 | 0.73 | 4.9e-6 | -1.3e-4 |
| 10 H2 | cc-pVDZ | 100 | 10, 10 | 3.7 | 7 | 2.3e-5 to 2.6e-5 | 1.99 | 1.3e-6 | 2.6e-6 |
| 14 H2 | cc-pVDZ | 140 | 14, 14 | 3.7 | 8 | 2.7e-5 to 3.4e-5 | 1.50 | 2.2e-6 | 1.8e-4 |

- *The default does not hold.* The smallest room is **0.70** (H6 chain); for the chain, four water molecules (0.73) and ethylene (0.82) the largest residual of the window is above the threshold, for ethylene even its median, 5.5e-5. All 37 runs converged, but these three by a lucky row: ethylene, a molecule of 48 functions, needs 16 evaluations with the OpenBLAS kernels Zen and Haswell, 22 with Sandybridge and 61 with Nehalem, and ends at 4.9e-5 to 5.1e-5.
  The limit of 100 evaluations can thus be reached by ordinary molecules. In [part B](#solver-attainable-accuracy) the largest system had 24 functions, which gave the room 2.9.
- *What the floor depends on.* The floor is here the **largest** residual of a window. Not the heavy atom: Ar, HCl and H2S lie among the light ones. In one series of equal molecules it grows more slowly than $n$ (1, 2, 3, 4 water molecules: 2.3, 2.6, 4.0 and 7.1 times 1e-5; 3, 6, 10, 14 H2: 1.0, 1.5, 2.6 and 3.4), and it differs by a factor of seven between systems of equal $n$ (3 H2 and the H6 chain). The largest value divided by $en$ is between 1.5 and 20.4. No law follows; $en$ is an envelope.
- *The energy change* has room of at least 41 everywhere.
- *Accuracy.* The correlation energies differ from binary64 by at most 4.9e-6 hartree, the Hartree–Fock energies by up to 1.3e-3: the arithmetic of the SCF in binary32 decides the total energy, not the residual threshold.
- *Not measured:* 24 further inputs were refused in binary32 before the CCSD: 13 because integrals leave the range (clusters in a line, 2 HCl, 2 Ar, P2, Cl2, Zn), six because the SCF did not converge (benzene, three and four CH4, Kr, a chain of 12 H), and five by the tests of the reference (gap: HBr with and without core; [metric](#reference-metric): acetylene with C at ±1.136 and H at ±3.14 bohr, and chains of 8 and 10 H with the distances 1.6 and 2.0 bohr in turn).

*Trial.* With $\max(8e^{3/4},32\,e\,n)$ in place of the default, $n$ the number of retained orbitals, the smallest room over the 37 systems, computed from the windows above, becomes 1.57 (H6 chain; next N2 in 6-31G with 2.2). 29 systems were run with $32\,e\,n$ **itself**. For H2 and for water in 6-31G, below 14 functions, this is smaller than the default; it changed nothing there.
All 29 converge, ethylene after 8 evaluations, three water molecules after 8 in place of 11, and the correlation energies differ from binary64 by at most 7.3e-6 hartree (O2) in place of 3.3e-6. Left out were the three systems with frozen orbitals, 4 and 6 H2O in 6-31G, 4 H2O in cc-pVDZ, and 10 and 14 H2. The reviewer ran these eight with `mahoqc-cc`: all converge, and the largest difference from binary64 is 6.5e-6 hartree.

The factor 32 is empirical: the next power of two above the largest observed value, 20.4, with $e$ and $n$ as plain numbers and the result in hartree. It is no law, no bound of the rounding error and no guarantee of accuracy, least of all for larger, diffuse or nearly singular systems.
**Recommendation:** this threshold. $32\,e\,n$ is the larger term from $n=14$ in binary32. The only M9 regression case in binary32 at that time, Li with 9 functions, lies below, so that the change would need **no** new reference for it. It is a change of a default and needs a decision of the owner; the default is unchanged here. (The owner accepted it on 2026-12-26: [implementation](#residual-default).)

<a id="reference-metric"></a>
**Metric test of the reference** (programs of M9; closed on 2026-12-26 by the [metric step](#metric-results)). The orbitals of the SCF must be orthonormal within $a_K=32Ke/(1-Ke)$, $K$ the number of functions, `cc_metric` in the output. Ordinary molecules fail this test, and **not in binary32 only**. Runs of `mahoqc-cc` in binary64, stopped after the reference by a memory limit of 1 MiB, or complete where less suffices:

| Molecule, cc-pVDZ | Symmetry off | Default symmetry |
| --- | --- | --- |
| Water, ammonia, methane, N2, HF, LiH, HCN, CO2, formaldehyde, methanol, ethane, ethylene, butadiene | accepted | accepted |
| Acetylene, propyne, benzene, chains of 8 and 10 H | **refused**, 1.6 to 3.2 times the limit | accepted |
| Butadiyne, also in 6-31G | **refused**, 19 times (6-31G: 41) | **refused by the SCF itself**, 2.3 times (1.3) |

- *Also refused by the SCF with symmetry:* acetylene in 6-31G in binary128, 1.54e-31 against 1.36e-31, and the chain of 10 H in binary32. A wider type alone therefore need not help, since the limit shrinks with it. `mahoqc-mp2` and `mahoqc-ci` have the same limit and refuse with the same numbers. With symmetry off `mahoqc-scf` has a wider limit and accepts them.
- *Two causes.* The SCF without symmetry makes its orthonormal vectors once and does not correct them; with symmetry it does, since M4. And the limit does not contain the condition number of the overlap matrix, 5.6e3 for acetylene, 3.1e4 for 10 H and 7.2e4 for butadiyne in cc-pVDZ. Recomputed in extended precision, vectors corrected once have the defects 5.1e-14 (acetylene) and 1.1e-13 (10 H), within the limits 2.7e-13 and 3.6e-13, but 1.1e-12 for butadiyne, above 4.7e-13.
- *Consequence.* The measured defects are real, the refusals are safe, and no energy that was accepted is affected. Butadiyne cannot be run in MP2, CI or CC in binary64 with these bases. The question left open here, a correction of the vectors with symmetry off and a limit with the right scale, was decided by the owner on 2026-12-26 and is **closed** by the [metric step](#metric-results): all molecules of this table now run in binary64, with symmetry on and off.
- *Geometries* that are not in [`regressions/molecules`](../../regressions/README.md), in angstrom, linear ones on $z$:
  - acetylene: C ±0.6013, H ±1.6644; butadiyne: C ±0.69 and ±1.90, H ±2.96; HCN: H −1.0655, C 0, N 1.1532; CO2: C 0, O ±1.16; chains of H: distances 2.0 and 1.6 **bohr** in turn, beginning with 2.0;
  - formaldehyde: C at the origin, O (0, 0, 1.2050), H (±0.9429, 0, −0.5876);
  - ethane: C (0, 0, ±0.7680), H at height ±1.1573 and 1.0192 from the axis, staggered;
  - methanol: C (−0.0503, 0.6685, 0), O (−0.0503, −0.7585, 0), H (−1.0807, 1.0417, 0), (0.4650, 1.0417, ±0.8924), (0.8544, −1.0417, 0);
  - propyne: C at $z$ = 0, 1.206 and −1.459, H (0, 0, 2.268), (1.0214, 0, −1.8323), (−0.5107, ±0.88456, −1.8323);
  - butadiene, each with its image under inversion: C (0.6100, 0.3990, 0), (1.8470, −0.1130, 0), H (0.4470, 1.4760, 0), (2.7270, 0.5220, 0), (2.0140, −1.1870, 0).

<a id="forbidden-calibration"></a>
**Limit for forbidden amplitudes**, $8\sqrt e\max(1,\lVert t\rVert)$. Clean values: 25 cases of the regressions and ethylene (binary32 only) by the program, the wider types for the smaller ones, and ten test molecules of the module, RHF in both forms, among them $D_{3h}$, a conjugate pair in $C_3$, linear molecules and an atom.

| Type | Runs of the cases | Largest singles | Largest doubles | Limit | Limit divided by the largest |
| --- | ---: | ---: | ---: | ---: | ---: |
| binary32 | 26 | 1.4e-5 (C2H4) | 5.4e-6 (C2H4) | 2.8e-3 | 2.0e2 |
| binary64 | 25 | 7.8e-15 (LiH6) | 2.9e-15 (N2) | 1.2e-7 | 1.5e7 |
| binary128 | 11 | 1.8e-32 (N2) | 2.9e-33 (N2) | 1.1e-16 | 6.2e15 |
| MPFR(256) | 5 | 1.8e-76 (H2) | 1.9e-77 (H2) | 3.3e-38 | 1.8e38 |

*Smallest fault that is found.* The lowest orbital of the virtual or of the occupied space is mixed with the first one of another species, in all arrays of the reference, for ROHF in alpha alone, and the equations are solved again. The **sine** of the angle is doubled until the check refuses. Brackets: largest accepted and smallest refused sine.

| Molecule, space | binary32 | binary64 | binary128 |
| --- | ---: | ---: | ---: |
| LiH, virtual | 8.8e-2, 1.8e-1 | 3.8e-6, 7.6e-6 | 3.6e-15, 7.1e-15 |
| HF, virtual | 1.1e-2, 2.2e-2 | 4.8e-7, 9.5e-7 | 4.4e-16, 8.9e-16 |
| HF, occupied | 2.2e-2, 4.4e-2 | 9.5e-7, 1.9e-6 | 8.9e-16, 1.8e-15 |
| H2O, virtual and occupied | 1.1e-2, 2.2e-2 | 4.8e-7, 9.5e-7 | |
| NH (ROHF), virtual and occupied | 2.2e-2, 4.4e-2 | 9.5e-7, 1.9e-6 | 8.9e-16, 1.8e-15 |
| CH3 (ROHF), virtual and occupied | 2.2e-2, 4.4e-2 | 9.5e-7, 1.9e-6 | |

The program counted every error of `check_forbidden` as a refusal and did not look at its message. Such a rotation leaves the CCSD energy unchanged ($5\cdot10^{-16}$ hartree in binary64), so that the check finds wrong labels or orbitals, not a wrong energy.
**Recommendation:** keep the limit. No clean run comes near it, and in the wider types it finds sines of $64\sqrt e$ to $512\sqrt e$. In binary32 it is a coarse check: a fault below some hundredths passes. A limit of $2^{12}e\max(1,\lVert t\rVert)$ would still be 36 times the largest clean value in binary32 and 117 times in binary64. By linear response it would find sines smaller by 5.7 and $10^5$; this gain is an **estimate and was not measured**. It is an alternative and no necessity.

<a id="rank-cache"></a>
**Size of the rank cache** of [`check_forbidden`](../../modules/cc/src/forbidden.cpp). *What was wrong.* Until part G the check kept one byte for each of the $s^4$ ordered quartets of the $s$ species of the adaptation; for a finite group these are all species, also those without a copy. An atom has at most 7 ($\ell\le6$), a linear molecule 7, with inversion 14, a cubic or icosahedral group at most 10. $D_{nh}$ has $n+3$ species for odd and $n+6$ for even $n$, and no other axial group has more.
The number of species does **not** follow from the number of functions, since inline shells may leave atoms without functions. The memory was not in the plan and could exceed `cc.memory_mib` by far; with too little memory the run ended in `internal_error` after a complete CCSD. The product $s^4$ was not checked; it exceeds 64 bits only from $s=65536$, which was not reached, and no wrong number was seen.

*Correction* (owner decision, 2026-12-26). **Implemented, reviewed and judged** (2026-12-26). Implementer, judge and fixer: Pi, Claude Opus 5.6, the same model; reviewer: Pi, GPT 6.3 Astra. The [corrections after the review](#rank-cache-fixes) themselves have not been reviewed again. The cache is gone, and the check asks [`posthf::InvariantRanks`](../../modules/posthf/src/rank.cpp) for every unique double. That class keeps each resolved rank in an ordered map under the sorted quartet, so that there is one entry for each combination of species that occurs, never more than unique doubles. An entry takes 72 bytes with the GNU library, without the overhead of the allocator. Its products and sums are checked and reported as a status.
The status of the arguments and that of every decision are tested as before. Interface, norms, limit, messages and kinds of errors are unchanged. The map is not in the memory plan either; with $k$ species among the active orbitals it has at most $\binom{k+3}{4}$ entries, 715 for ten species.

*Test.* `cc-forbidden-species` runs [`test_cc_reference`](../../modules/cc/tests/test_reference.cpp) in all scalar types of the build: an adaptation of a line with 4095 species, of which the orbitals use three, with frequencies 0, 2047 and 4094. Spin blocks and the closed shell have forbidden singles and doubles that are small multiples of $e$, with norms $5e$ and $11e$, and $10e$ and $22e$, and allowed amplitudes equal to one. All seven statuses of the rank decision are tested too, that of the arguments with a reference that has no doubles. The two on precision and allowance are tested only in binary32 and binary64, since no group order that fits an `Index` reaches them in the wider types.
The test takes 0.01 s and 12 MiB in GCC Release. With the old code and 8 GB of address space it ends in `std::bad_alloc`; $4095^4$ bytes exceed the 47 bits of an address space, so that the old code cannot get this memory on any such computer.

*Memory and time of a run.* He with 6 functions at the centre of a ring of $n$ bare H nuclei, charge $n$, RHF, CCSD, all arrays of the plan 6920 bytes; GCC Release, one thread, one run each, one after the other on a shared computer, so that differences between the times mean little. All runs succeed, with equal results before and after:

| $n$ | Species | Peak memory before | after | `mahoqc-scf` alone | Time before | after | `mahoqc-scf` alone |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 80 | 86 | 76 MiB | 36 MiB | 36 MiB | 1.2 s | 1.2 s | 1.2 s |
| 160 | 166 | 774 MiB | 88 MiB | 85 MiB | 10.2 s | 9.8 s | 12.5 s |
| 320 | 326 | 10915 MiB | 285 MiB | 281 MiB | 143 s | 126 s | 108 s |

*Time of the check*, RHF, binary64, GCC Release, one thread; cc-pVDZ where no other basis is named. Median of nine calls after a first one, against the mean time of one CCSD iteration in the same run (after the change). The rings are of H at 0.95 Å, one run each on a shared computer, measured by the judge:

| Molecule, working group | Functions, occupied | Form | Before | After | One iteration | After, in % of one iteration |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| Benzene, $D_{6h}$ | 114, 21 | Closed shell | 0.264 s | 0.457 s | 14.7 s | 3.1 |
| Seven Ne in a line, $D_{\infty h}$ | 98, 35 | Closed shell | 0.322 s | 0.485 s | 15.2 s | 3.2 |
| CO2, $D_{2h}$ after descent | 42, 11 | Closed shell | 7.6 ms | 12.7 ms | 0.135 s | 9.4 |
| the same | 42, 11 | Spin orbitals | 9.5 ms | 22.2 ms | 0.449 s | 4.9 |
| Water, $C_{2v}$ | 24, 5 | Closed shell | 0.56 ms | 0.84 ms | 4.9 ms | 17 |
| 18 H, cc-pVDZ, $D_{18h}$ | 90, 9 | Closed shell | 0.054 s | 0.093 s | 2.12 s | 4.4 |
| 50 H, STO-3G, $D_{50h}$ | 50, 25 | Closed shell | 0.159 s | 0.191 s | 0.711 s | 27 |
| 74 H, STO-3G, $D_{74h}$ | 74, 37 | Closed shell | 1.01 s | 1.14 s | 5.47 s | 21 |
| 98 H, STO-3G, $D_{98h}$ | 98, 49 | Closed shell | not measured | 4.42 s | 24.5 s | 18 |

The row of benzene is the serial repeat of the reviewer. The first measurement after the change had overlapped with another run of the implementer and was replaced; it had given 0.445 s and 3.0%.
The check costs about 3% of one iteration for benzene and the line of Ne, and up to 27% in rings with many species and classes. There most of the time is that of the rank decisions themselves, one for each combination of species over all classes, which the old code made too; a table would save only the difference between before and after. For 98 H the check takes 4.4 s of a run of 590 s. It runs once in a calculation, not once in an iteration, so no table was added. For small molecules the share is larger, but the time is some milliseconds.

*Unchanged outputs.* `mahoqc-cc` of `1d56cd8` and the corrected one, GCC Release with all types, one thread: the 34 runs of the M9 cases, 30 more of the same inputs in binary32 and the four samples agree in exit status, standard error, all 169 side-car files and the output with its number types, apart from `run`, `version` and `source_revision`. 57 of the 68 runs succeed, the others end in the same error before and after; four of these are the inputs of `mahoqc-ci`, which `mahoqc-cc` refuses.

*Mutations* on scratch copies, GCC Release (those of the correction: Clang Release) with binary32 and binary64, one at a time, after and before a clean copy that passes, against `cc-forbidden-species`, `cc-reference` and `cc-reference-symmetry`:

| Mutation of `forbidden.cpp` | Detected by |
| --- | --- |
| Old cache restored; status of a decision not tested; status of the arguments not tested; `inconsistent` not tested; range not told from unresolved, both kinds and each of product and sum alone; `unresolved`, `unresolved_precision` and `vacuous_allowance` accepted, each alone (10) | `cc-forbidden-species` only |
| `rank == 0` inverted; either particle read among the occupied orbitals; the first hole read among the virtual ones; the second particle counted from the occupied number of the other spin where that index is valid (5) | All three |
| The second hole, or the second particle, with the species of the other spin (2) | `cc-forbidden-species`; the particle also `cc-reference-symmetry` |
| Two species of the quartet exchanged, an occupied with a virtual one | None: the rank does not depend on the order, and the class sorts the quartet. The mutant is equivalent |

In a first run the second hole with the species of the other spin survived; one amplitude of the new test was replaced, and all mutations were run again. The correction ran the two halves of the range, the three accepted statuses and the fifth of the second row; the others were not repeated by it.
That fifth mutant was first made without the restriction to valid indices. It then reads beyond the list of species, so that its failure is no evidence, and it was replaced. The judge repeated the other mutants on holes and particles with checked indexing: same detections, no index out of range.

<a id="rank-cache-fixes"></a>
*Corrections after review and judgement.* They found three statuses without a test (`product_range`, `unresolved_precision`, `vacuous_allowance`), a measurement that overlapped with another run, an invalid mutant and a sentence on the time that was too general. The test and this record were corrected; no production code changed after the review.
Reviewer and judge confirmed the equivalence of the old and the new check by reading. The reviewer also repeated the comparison of the outputs of all 68 runs, without a difference; the judge did not repeat it.

*Test runs of the implementation*, once per tree after its last change, four trees side by side with four tests at a time each: `ctest -R '^cc-forbidden-species$|^cc-reference|^cc-triples|^cc-ch2|^cc-executable-'`. None failed or was skipped; no complete suite and no regression test was run.

| Build | Tests passed | `cc-forbidden-species` | Longest |
| --- | --- | ---: | --- |
| GCC Debug with sanitizers, binary32 and binary64 | 27 of 27 | 0.12 s | `cc-executable-water-2R-closed_shell`, 24.8 s |
| Clang Release, binary32 and binary64 | 27 of 27 | 0.01 s | `cc-executable-memory-below`, 1.1 s |
| GCC Debug with sanitizers, all types | 40 of 40 | 0.26 s | `cc-executable-schema`, 27.8 s |
| GCC Release, all types | 40 of 40 | 0.01 s | `cc-reference-binary128`, 7.3 s |

*Test runs of the correction*, in the same way: `ctest -R '^(cc-forbidden-species|cc-reference.*|cc-ch2.*)$'`, the tests of the program whose source changed. None failed or was skipped; no complete suite and no regression test was run.

| Build | Tests passed | `cc-forbidden-species` | Longest |
| --- | --- | ---: | --- |
| GCC Debug with sanitizers, binary32 and binary64 | 5 of 5 | 0.11 s | `cc-reference-symmetry`, 25.2 s |
| Clang Release, binary32 and binary64 | 5 of 5 | 0.01 s | `cc-reference-symmetry`, 0.9 s |
| GCC Debug with sanitizers, all types | 10 of 10 | 0.29 s | `cc-reference-mpfr-classes`, 25.0 s |
| GCC Release, all types | 10 of 10 | 0.01 s | `cc-reference-binary128`, 7.3 s |

**Manual.** Every page was read against the code, and all commands and examples but the ones listed below were run with the programs of the GCC Release build: the shell and Python blocks as printed, the numbers and messages quoted in the text by programs that compare them, about 500 comparisons. No number or message was wrong. Changed were status sentences, links to samples and cases, the milestone in the command for the regressions, one sentence on selectors of the core guess, and the notes on binary32 in the pages of [`mahoqc-cc`](../manual/mahoqc-cc.md) and [precision](../manual/precision.md).
Not executed: `ctest` without `-N` on whole trees or labels, the long tests, and the command that runs the regressions of all milestones; these were left to the closure ([results](#installation-audit), [exit criteria](#exit-criteria)). The host table of the page on precision, measured on another computer, was checked for iterations and energies, not for times.

No other quantum chemistry program's source code was read, run beyond the documented interface, or consulted; nothing was copied or translated; no relevant prior source exposure was identified in this work.

<a id="record-part-g-fixes"></a>
### Part G: corrections after review and judgement (2026-12-25)

Reviewer: Pi, GPT 6.3 Astra; judge and corrections: Pi, Claude Opus 5.6. Implementer, judge and fixer are the same model; only the review is by another one. The corrections themselves have not been reviewed again. Review and judgement found no wrong energy, input, archive or external value.
They found gaps in the checks and two wrong statements of this record, on the size of the [rank cache](#rank-cache) and on the [metric test](#reference-metric), both corrected above; the code of the first was changed [later](#rank-cache). No code of the library or of a program changed, and no equation, limit, default, threshold, plan number, case input, self reference or external value.

| [Checks](../design/regression-harness.md#cc-checks) | Added |
| --- | --- |
| Amplitude records | Exact members; possible spins; occupied numbers that are active, virtual numbers that exist; increasing pairs for equal spins |
| Number forms | Every real number of `results.cc` and the CC thresholds: a number in binary32 and binary64, a string in the wider types. Exact members of the levels in `semicanonical` |
| Signs and limits | Every residual of the history is not negative, tested by itself; every limit is positive; `reduction_limit` follows from the levels |
| Sums | The allowance $16e$ is multiplied by the largest term, not by at least one hartree. In binary32 the old scale, 1.9e-6 hartree, was larger than all triples of Li. All archives agree within $0.85e$ |
| Files | Coefficients and densities of the reference of each run: presence, shape, type, size and checksum |
| [`quantities.py`](../../tools/mahoqc_regression/quantities.py) | `singles_norm` and `doubles_norm`, plain numbers in the output, can be named in `comparison.json`; no other path without a unit can |
| [`io_check_input --cc`](../../modules/io/tests/check_input.cpp) | Accepts and reads `cc_residual` and `cc_energy_change`; five tests `io-check-input-cc-threshold-*` |

All 28 archives of `mahoqc-cc` satisfy the new rules.

<a id="li-binary32"></a>
**Li in binary32.** The general tolerance, 16 times the residual threshold, is 8.3e-4 hartree in binary32 and exceeds the whole correlation energy of Li. The case now has one budget for each observable. They are first-order estimates from [`CC-EQ-115`](../derivations/cc/cc.md#cc-eq-115) and the binary128 archive, made before the binary32 results were looked at; they are no bounds. The last column was measured afterwards: the largest difference from binary64 over four builds and four OpenBLAS kernels, seven runs.

| Observable | Estimate | Tolerance | Measured |
| --- | --- | ---: | ---: |
| Total energies, four | Rounding, $Ke$ times the magnitudes of kinetic, nuclear and repulsion energy, $7.45+17.18+2.30=26.93$ hartree: 2.9e-5 | 3e-5 | 2.5e-6 |
| CCSD correlation energy and its three parts | First residual, 0.0337, times the error of the doubles, $5.13\cdot10^{-5}/2.73=1.9\cdot10^{-5}$, plus 1.4e-7 for the orbitals: 8e-7 | 1e-6 | 1.5e-8 |
| (T) correction and its three parts | Bilinear in the amplitudes, twice their relative error, plus orbitals: 2.6e-9 | 4e-9 | 6.8e-10 |
| `singles_norm` | Residual and SCF gradient thresholds, each over the smallest gap, 0.233: 4.4e-4 | 4.5e-4 | 4.1e-5 |
| `doubles_norm` | 1.9e-5 as above, plus 9e-6 for the orbitals | 3e-5 | 4e-8 |
| `fock_coupling`, each spin | Four times the SCF gradient threshold; the factor is a judgement | 2.1e-4 | 4.4e-6 |

The kinetic and nuclear energies are not in the archive; they were computed from its density and the integrals of `mahoqc-integrals` in binary128, and their sum agrees with the archived one-electron energy to 2e-15 hartree.
**Not tested in binary32:** the singles part of CCSD (8.9e-7 hartree) and the singles and Fock parts of the triples (1.9e-9 and 1.8e-9), if they are lost in all sums at once. O2 in 6-31G shows all three ([budgets](#o2-binary32)): $-9.0\cdot10^{-3}$, $-1.6\cdot10^{-4}$ and $-2.8\cdot10^{-4}$ hartree with differences from binary64 below 2e-7. The same code is tested in binary64.
For the other cases and types 16 times the threshold is a **calibrated change detector**, not a bound derived from [`CC-EQ-115`](../derivations/cc/cc.md#cc-eq-115). In binary64, $2.4\cdot10^{-10}$ hartree, it is below every part of every case that does not vanish at convergence; the smallest is the Fock part of the triples of Li, $1.75\cdot10^{-9}$. Parts that do vanish are at most $2.7\cdot10^{-13}$.

**External comparison.** [`compare-cc.py`](../../tools/blackbox/compare-cc.py) has guards: a table of the seven systems with method, multiplicity and frozen orbitals, compared with the inputs; seven different names; two settings, the second tighter in both numbers; five finite energies on each side; status 2 unless seven systems are complete. Settings, limits and calculation did not change.
On scratch copies the guards refuse an empty list, a duplicate, an input without its frozen core, one setting, a second setting that is not tighter, a value that is not finite on either side, and a system that is not counted. One of these scratch copies was unchanged and passed.
Then the tool was run once more, a **second recorded run after a change of the guards**, with the same clean programs of `2304e03`; time and checksum of the tool (SHA-256 `e918a1fa…b8c5`) were saved before it. Exit status 0, 12 s, seven of seven systems, every printed number equal to the first run.

**Mutations** on scratch copies without links, one at a time, after a clean copy that passes, against `test_cc_checks` and `test_cc_run`: all 163 are detected. 113 remove one condition or one test of members of `cc_checks.py` each, old and new. The other 50:

| Mutation | Number |
| --- | ---: |
| `max(1, ...)` put back into the scale of the sums; the factor 16 raised | 2 |
| Threshold comparison with the archive: $2^{-20}$ widened to $2^{-10}$ (survived in the review), and narrowed to $2^{-22}$ | 2 |
| Residual: sign tested in row 2 only, or in all other rows. The removal of the test, which survived in the review, is among the 113 | 2 |
| Parts of the conditions on amplitude records | 12 |
| Number forms; zero admitted as a limit; `reduction_limit` with a wide or without an allowance, or from other levels | 11 |
| Files not checked, without the type, or `spatial` for UHF; the two norms not readable | 5 |
| Each of the 16 tolerances of Li in binary32 set back to 8.3e-4 | 16 |

Four mutants of `io_check_input` (one threshold not read, two; `--ci` with the names of CC; `--cc` with one of CI) each fail the test meant for them. The 16 changes that had passed in the review or the judgement, and four similar ones, were given to `run-regression` as the output of a program: all fail now, and five unchanged archives pass.

**Test runs** with the final state, once per tree, four trees side by side with four tests at a time each, elapsed times. The tests: the 31 cases of M9, `regression-tools-tests`, the checks of regression files, samples, manual and repository policy, `io-check-input-*` and the samples of M9. None failed or was skipped. No complete suite and no regression test of an earlier milestone was run.

| Build | Tests passed | Of these runs of cases | Longest |
| --- | --- | ---: | --- |
| GCC Debug with sanitizers, binary32 and binary64 | 54 of 54 | 32 | `cc-water-2r-blocks`, 19.0 s |
| Clang Release, binary32 and binary64 | 54 of 54 | 32 | `regression-tools-tests`, 17.2 s |
| GCC Debug with sanitizers, all types | 56 of 56 | 34 | `cc-water-2r-blocks`, 18.8 s |
| GCC Release, all types | 56 of 56 | 34 | `regression-tools-tests`, 17.1 s |

**Manual.** The advice on errors in [`mahoqc-cc`](../manual/mahoqc-cc.md#warnings-errors-and-exit-status) now separates the stages; its statements were checked with 29 runs, among them acetylene and butadiyne with symmetry on, off and in C1.

No other quantum chemistry program's source code was read, run beyond the documented interface, or consulted; nothing was copied or translated; no relevant prior source exposure was identified in this work.

<a id="residual-default"></a>
### Default of `cc_residual` (2026-12-26)

The owner accepted the [recommendation of part G](#binary32-residual) on 2026-12-26: the default is $\max(8e^{3/4},32\,e\,n)$ hartree, $n$ the number of retained spatial orbitals ([design](../design/cc.md#default-cc-residual)). **Implemented, reviewed and judged** (2026-12-26). Implementer, judge and fixer: Pi, Claude Opus 5.6, the same model; reviewer: Pi, GPT 6.3 Astra. The [corrections after the review](#residual-default-fixes) themselves have not been reviewed again.
No equation, other threshold, limit, plan number or existing reference changed.

**Tests.** `cc-solver` and `cc-solver-mpfr` compare [`default_residual`](../../modules/cc/include/mahoqc/cc/solver.hpp) with both terms on each side of the crossover: $n=13$ and 14 in binary32, 2047 and 2049 in binary64 (the terms are equal at 2048 in exact arithmetic), $2^{26}\mp1$ in binary128, $2^{61}$ and $2^{62}$ in MPFR(256).
The first term is computed with `exp` and `log`, as in the SCF. In binary64 on this computer it came out larger than the exact value by $9\cdot2^{-52}$ (relative), so that the program may use the first term at 2048. This rounding is kept, so that the default of the wider types stays the same number as before.
`cc-executable-threshold-values` and, for the fifth and sixth row, `cc-executable-threshold-iteration` run `mahoqc-cc`:

| Property | Test |
| --- | --- |
| Value, binary32 | Be with 13, 14 and 17 functions; 14 with one frozen orbital, and in spin blocks |
| Reduced overlap | 15 functions of which 14 are retained, and 14 of which 13 are: the retained number counts |
| Other types | Unchanged with 14 functions, in every type of the build |
| Given threshold | Larger and smaller than the default; the echo keeps its text |
| The iteration uses it | Be with 29 functions and without extrapolation, where each residual is about half of the one before: the run stops at a residual between $8e^{3/4}$ and $32\,e\,n$, with a given threshold between $32\,e\,n$ and that number. The same in spin blocks with the default, and in the closed shell with a given $7\cdot10^{-5}$, below the default of $1.11\cdot10^{-4}$, where it stops below the given number |
| Energy change | Its threshold has no term in $n$, given or not |
| Errors | SCF not converged: `cc_residual` is absent from echo and `thresholds` unless given, `cc_energy_change` present. CCSD not converged: both present; the echo, run again, gives the same error and thresholds. `cc.frozen_core` out of range: the default is absent from both; given thresholds are both in `thresholds` and neither is in the echo |

Every run through the function `success` of the [test](../../apps/cc/tests/test_cc.py) is now also compared with both formulas, and must end at the first row that meets both thresholds. Successful runs that a test starts in another way are not.

**Measured again**, binary32 with the default thresholds, RHF, cc-pVDZ unless noted, `mahoqc-cc` of GCC Release with one thread, OpenBLAS kernels Haswell, Zen, Sandybridge and Nehalem. H6 and four H2O are the models of [part G](#binary32-residual), C2H4 is that of the regression molecules. Differences are binary32 minus binary64 (kernel Zen), in hartree; the largest magnitude over the kernels.

| System | $n$ | Default | Symmetry | Evaluations | Before | Last residual | CCSD correlation | Hartree–Fock |
| --- | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| C2H4 | 48 | 1.83e-4 | off | 8 on all four | 16 to 61 | 1.0e-4 to 1.3e-4 | 4.0e-6 | 1.5e-4 |
| | | | on | 8 on all four | | 1.0e-4 to 1.1e-4 | 4.8e-6 | 7.9e-5 |
| H6 chain | 30 | 1.14e-4 | off | 9 or 10 on three | 12 | 9.5e-5 to 9.6e-5 | 4.5e-6 | 3.9e-6 |
| | | | on | 9 on all four | | 9.6e-5 to 1.0e-4 | 4.8e-6 | 3.5e-6 |
| 4 H2O | 96 | 3.66e-4 | off | 8 on two | 14 | 1.9e-4 | 6.5e-6 | 1.3e-4 |
| 4 H2O, 6-31G | 52 | 1.98e-4 | off and on | 8 on all four | | 1.5e-4 | 4.0e-6 | 4.9e-4 |

"Before" is the number of part G with $8e^{3/4}$ and symmetry off. Every CCSD that started converged. Seven settings did not reach it, for reasons outside this change: H6 with symmetry off and Sandybridge is refused by the [metric test](#reference-metric), 1.22e-4 against 1.14e-4; for four H2O in cc-pVDZ the SCF does not converge with Sandybridge and Nehalem, and with symmetry, whose axes are others, integrals leave the range of binary32 on every kernel. The tetrahedron in 6-31G was added for that reason; part G had another arrangement in that set.

**A limit of the rule.** Part G measured ordinary basis sets. Be in uncontracted even-tempered functions, exponents $\alpha_0\beta^k$, was measured in the same way (last 20 of 25 rows after convergence, symmetry off), kernels Zen and Nehalem; the larger number is given:

| Functions | $\alpha_0$, $\beta$ | $n$ | Smallest overlap eigenvalue | Largest residual | divided by $en$ | Room with the new default |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 8s3p | 0.03, 2.3 | 17 | 1.8e-3 | 8.4e-5 | **41** | **0.77** |
| 8s2p2d | 0.03, 2.3 | 24 | 1.8e-3 | 9.2e-5 | **32** | **0.99** |
| 8s2p | 0.05, 2.6 | 14 | 5.1e-3 | 3.4e-5 | 21 | 1.55 |
| 8s3p | 0.05, 2.6 | 17 | 5.1e-3 | 4.4e-5 | 22 | 1.47 |
| 8s2p2d | 0.05, 2.6 | 24 | 5.1e-3 | 4.6e-5 | 16 | 2.00 |
| 6s2p2d1f | 0.06, 3 | 29 | 1.8e-2 | 9.9e-6 | 2.9 | 11 |

So the largest value of part G, $20.4\,e\,n$, is not the largest there is, and a diffuse, nearly dependent set can rest above the new default as it does above the old one. All these runs converged in at most 9 evaluations, because single rows lie lower (medians 4.3e-5 to 6.0e-5 in the first two sets). This is what the [design](../design/cc.md#default-cc-residual) means by no guarantee; the factor 32 was not changed after this measurement.

**Before and after.** `mahoqc-cc` of `fb79bca` and with this change, GCC Release with all types, one thread, over all inputs of the M9 cases and samples: 35 inputs in binary64 and in binary32 and five runs in the wider types, 75 runs, 64 of them successful. Compared were exit status, standard error, 191 side-car files and the output with its number types and the order of its members, apart from `run`, `version` and `source_revision`.
54 runs agree. 19 differ, all in binary32 with $n$ of 18, 24 or 26:

| Inputs | $n$ | Difference |
| --- | ---: | --- |
| `cc-o2-rohf-core`; `cc-water-r-core-blocks`, samples `cc-water-rhf` and `cc-water-frozen` | 18; 24 | The threshold and its echo only |
| `cc-n2-rhf-core` | 18 | One evaluation less, and other last digits of CCSD and (T) with it |
| `cc-water-r-ccsd`, `-triples`, `-blocks`, `-core`, `-memory`; `cc-water-2r-ccsd`, `-triples`, `-blocks`, `-core`, `-core-blocks` | 24 | The same |
| `cc-ch2-triplet-uhf`, `-rohf`, `cc-ch2-singlet-rhf`, `-blocks` | 26 | The same |

The Hartree–Fock results and all files are equal. The CCSD correlation energies now differ from binary64 by at most 2.4e-6 hartree, before by at most 3.4e-6; (T) by at most 1.5e-6, before 1.4e-6.
The other two are `cc-nh2-uhf-closed` in both types, an error before the SCF: its `thresholds` no longer have `cc_residual`, since the number of orbitals is not known, as the [design](../design/cc.md#output-details) states. No existing reference changes.

<a id="o2-binary32"></a>
**Budgets for O2 in binary32.** `cc-o2-rohf-core` has 18 orbitals, so that its default, 6.87e-5 hartree, is the second term. For a self reference in binary32 its observables have budgets, estimated as for [Li](#li-binary32) from [`CC-EQ-115`](../derivations/cc/cc.md#cc-eq-115) and the archive, here that of binary64. They were written down before this case was run in binary32 in this work, and not changed afterwards.
Known before from part G was only that the singles and Fock parts of the triples differ from binary64 by less than 1e-7. They are estimates and no bounds. $\tau_r=6.87\cdot10^{-5}$ and the SCF gradient threshold $g=5.13\cdot10^{-5}$ hartree; smallest gap $0.672$ (beta), smallest denominator of the doubles $-1.345$ hartree (beta–beta). Errors: singles $\tau_r/0.672=1.02\cdot10^{-4}$, doubles $\tau_r/1.345=5.1\cdot10^{-5}$, orbitals $\theta=g/0.672=7.6\cdot10^{-5}$. Relative to the norms of the amplitudes, 0.0756 and 0.2896, these are $r_1=1.35\cdot10^{-3}$ and $r_2=1.76\cdot10^{-4}$.

| Observable | Estimate | Tolerance | Smallest effect it must show | Measured |
| --- | --- | ---: | --- | ---: |
| Total energies, four | $Ke$ times the magnitudes of kinetic, nuclear, repulsion and nuclear repulsion energy, $149.5+410.7+83.6+28.1=671.8$ hartree: 1.44e-3 | 1.5e-3 | (T), 6.7e-3 | 7.9e-5 |
| CCSD correlation energy, equal and unlike spins | First residual, 0.905, times the error of the doubles, plus $2\theta$ times 0.250 for the orbitals: 8.4e-5 | 9e-5 | singles part, 9.0e-3; exchanged spins, 0.099 | 2.7e-6 |
| CCSD, singles part | Norm of $f_{ia}$, 0.138, times the error of the singles, plus $2\theta$ times the part: 1.55e-5 | 1.6e-5 | the part, 9.0e-3 | 1.3e-7 |
| (T) correction; connected part | $(2r_2+2\theta)$ times 6.3e-3: 3.2e-6 for the part; the sum of the three estimates, 3.7e-6, for the correction | 4e-6 | lost singles part, 1.6e-4 | 1.0e-7 |
| (T), singles part | $(r_1+r_2+2\theta)$ times 1.6e-4: 2.7e-7 | 3e-7 | the part, 1.6e-4 | 6.8e-8 |
| (T), Fock part | $(2r_2+2\theta+g/0.138)$ times 2.8e-4: 2.45e-7 | 2.5e-7 | the share of equal spins, 7.6e-5 | 4.5e-8 |
| `singles_norm` | Error of the singles plus $\theta$: 1.78e-4 | 1.8e-4 | | 2.5e-6 |
| `doubles_norm` | Error of the doubles plus $4\theta$ times the norm: 1.39e-4 | 1.4e-4 | | 1.5e-6 |
| `fock_coupling`, each spin | $4g$; the factor is a judgement | 2.1e-4 | the coupling, 9.8e-2 | 5.0e-6 |

The kinetic and nuclear energies come from the archived density and the integrals of `mahoqc-integrals`; their sum agrees with the archived one-electron energy to 6e-14 hartree. "Measured" is the largest difference from the binary64 archive over the four builds below with the kernel Zen and GCC Release with the other three, seven runs made afterwards; every run takes 9 evaluations and ends at 2.3e-5 to 3.5e-5 hartree.
Commit `8e8f55d` added the binary32 run of this existing case and its self reference, made by the program of `1a88191`; it is a commit of its own, since a reference names the commit of the program that made it. In the binary32 output the general tolerance of the [CC checks](../design/regression-harness.md#cc-checks) would be 1.1e-3 hartree, more than the singles and Fock parts of the triples.

*Lost parts*, in programs built from scratch copies of the library (Clang Release), each run against a preliminary reference in binary32:

| Change of the library | Budgets that fail in binary32 |
| --- | --- |
| Singles part of the CCSD energy lost | CCSD singles, correlation, total; CCSD(T) total |
| Parts of equal and unlike spins exchanged | Both parts |
| Triples lost | Correction, its three parts, CCSD(T) total |
| Singles part of the triples lost | That part, correction |
| Fock part of the triples lost; that of equal spins alone (2) | Fock part, correction |

An unchanged copy passes. In binary64 the same changes fail too.

**Mutations** of the default on scratch copies, Clang Release with binary32 and binary64, one at a time, after a clean copy that passes, each against the 24 tests `cc-solver` and `cc-executable-*`. The first 16, in the rows up to the last one, are those of the implementation, run with its tests; the two of the last row were added in the correction and run with the final tests. All 18 are detected. `values` and `iteration` stand for `cc-executable-threshold-values` and `-iteration`:

| Mutation | Detected by |
| --- | --- |
| 32 replaced by 16; $e$ of binary32 for every type (2) | `cc-solver`, `values`, `iteration`; the second also most others |
| $n$ replaced by the number of functions, or by the retained orbitals without the frozen ones (2) | `values` |
| Maximum replaced by minimum or sum (2) | `cc-solver`, `values`, `iteration` and most others |
| Default used in spite of a given threshold; the same in the solver only, with a correct output (2) | `iteration`, `schema`; the first also `values`, `replay-*` and `hostile` |
| Old value in the echo or in `thresholds` (2); in the solver alone (1) | `values`, `iteration`; `iteration` only |
| Term added to the threshold of the energy change: in the solver alone; in the options (2) | `iteration`; the second also `values`, `cc-solver` and others |
| First term shown before $n$ is known; default not added to the echo; added only after the calculation (3) | `values`; the first two also `iteration` and others |
| Given threshold used only where it is larger than the default; default of the solver not completed for spin blocks (2) | `iteration` only |

The two of the last row survived the tests of the implementation. In earlier runs of the implementation two of the first 16 survived too: a given threshold ignored by the solver only, and the term on the energy change in the solver alone. Further runs with 29 functions and the test of the first row that meets both thresholds were added, and all were run again; the second still survived, and is detected since a given threshold of the energy change is run beside the default of the residual.

*Test runs of the implementation*, before the correction, once per tree, four trees side by side with four tests at a time each: `ctest -R '^(cc-solver.*|cc-executable-.*)$'`. None failed or was skipped; no complete suite and no other regression was run. The last column is `cc-o2-rohf-core` with the preliminary reference, in binary32 and binary64, by `run-regression` with the programs of the tree; all eight runs pass.

| Build | Tests passed | `cc-executable-threshold-values`, `-iteration` | Longest | O2, binary32 and binary64 |
| --- | --- | ---: | --- | ---: |
| GCC Debug with sanitizers, binary32 and binary64 | 24 of 24 | 7.8 s, 14.8 s | `cc-executable-water-2R-closed_shell`, 25.8 s | 6.0 s, 7.0 s |
| Clang Release, binary32 and binary64 | 24 of 24 | 0.4 s, 0.6 s | `cc-executable-memory-below`, 1.4 s | 0.4 s, 0.5 s |
| GCC Debug with sanitizers, all types | 32 of 32 | 13.1 s, 14.8 s | `cc-executable-schema`, 30.5 s | 5.9 s, 7.2 s |
| GCC Release, all types | 32 of 32 | 0.8 s, 0.6 s | `cc-executable-replay-mpfr`, 3.3 s | 0.4 s, 0.5 s |

The harness tests `test_cc_run` with the preliminary reference refuse each lost part of the table above and one simultaneous shift of all 16 quantities, each beyond its budget: 1.1 to 1.4 times, and 2.7 times for the unlike spins, because the sums must still hold. With any one of the 16 budgets widened to 1.1e-3 or more they fail.

<a id="residual-default-fixes"></a>
**Corrections after the review** (2026-12-26). Review and judgement found no error in the program. They found two mutants that survived the tests, the last row of the table of mutations; a wrong statement on what an early error leaves out of the echo; and wording: equal terms at $n=2048$, a law of growth that was not measured, the default to which part B refers, and what the tests compare. Two runs and one check of an error were added to the tests, and comments and documents were corrected. No production code changed after the review.
The reviewer repeated ethylene in binary32 on two kernels with symmetry on and off: 8 evaluations each, correlation energies within 4.5e-6 hartree of binary64. The judge ran the whole sequence for the reference with a scratch commit: it works, and the result equals the preliminary reference apart from the revision.

*Test runs of the correction*, once per tree with the final tests, with the same selection, trees and arrangement as above. None failed or was skipped:

| Build | Tests passed | `cc-executable-threshold-values`, `-iteration` | Longest | O2, binary32 and binary64 |
| --- | --- | ---: | --- | ---: |
| GCC Debug with sanitizers, binary32 and binary64 | 24 of 24 | 8.2 s, 23.2 s | `cc-executable-water-2R-closed_shell`, 24.8 s | 5.7 s, 7.2 s |
| Clang Release, binary32 and binary64 | 24 of 24 | 0.4 s, 0.9 s | `cc-executable-memory-below`, 1.1 s | 0.4 s, 0.5 s |
| GCC Debug with sanitizers, all types | 32 of 32 | 13.7 s, 23.3 s | `cc-executable-schema`, 28.5 s | 5.7 s, 7.0 s |
| GCC Release, all types | 32 of 32 | 0.8 s, 0.8 s | `cc-executable-results-mpfr-rohf`, 2.8 s | 0.4 s, 0.5 s |

In implementation, review, judgement and correction no other quantum chemistry program's source code was read, run or consulted; nothing was copied or translated; no relevant prior source exposure was identified in this work.

### Drafting evidence

The [scratch checks](../notes/cc/m9-cc-notes.md#scratch-checks) made while writing and revising the documents are drafting evidence and are not repeated here.

<a id="closure-run"></a>
## Closure run, 2026-12-26

The whole suites were run by Claude Code on `8e8f55d` with a clean tree; the tables were made from their logs by a script. The [installation page](#installation-audit) was run by Pi, Claude Opus 5.6, which also wrote this record. After `8e8f55d` only documents changed.
This record and the status texts were reviewed by a separate AI agent (Pi, GPT 6.3 Astra); another (Pi, Claude Opus 5.6) judged the findings and entered the corrections. Implementer, judge and fixer are the same model. The corrections have not been reviewed again. Review and judgement are of the documents and are not the acceptance of M9.

**Whole suites.** All default tests, with the regressions of M0 to M9, ran once in each configuration, in the Ubuntu 26.04 environment of the CI (GCC 15.2, Clang 21.1, OpenBLAS with 64-bit integers) on a shared host with 64 cores: the four trees side by side, `ctest -j4` each, nice 19, one BLAS thread.
No test failed, was skipped or was repeated.

| Configuration | Passed / total | Regressions | Of these M9 | Suite wall time (s) |
| --- | ---: | ---: | ---: | ---: |
| GCC Debug with sanitizers, two types (`pi-dev`) | 533/533 | 203 | 33 | 1072.71 |
| Clang Release, two types (`pi-clang`) | 533/533 | 203 | 33 | 129.62 |
| GCC Debug with sanitizers, all types (`pi-full`) | 736/736 | 300 | 35 | 2187.02 |
| GCC Release, all types (`pi-full-release`) | 736/736 | 300 | 35 | 259.49 |

These are 150 cases, 31 of them of M9, in the scalar types of the build. The build logs have no compiler warning, but these builds were incremental: only the file with the revision was compiled, and the libraries and programs were linked again. Complete builds without a warning are those of the [installation page](#installation-audit), with GCC; warnings are errors in every build.

<a id="closure-comparison"></a>
**Outputs of the programs of earlier milestones.** They were not compared again at closure. Three commits of M9 changed code that earlier programs use, outside their tests, and each has a comparison with the commit before it, GCC Release with all types:

| Commit | Changed | Comparison |
| --- | --- | --- |
| `10922fe`, [part A](#record-part-a-first-step) | `posthf`, `scf`: neutral interfaces | 350 of 350 runs of seven programs over the regression and sample inputs equal, with 1069 files |
| `81fa351`, [part D](#record-part-d) | `scf`: `canonicalize`, structure of labels | 123 runs over the regression and sample inputs equal, before the corrections of the review; with them [140 runs](#record-part-d-fixes) of `mahoqc-scf` on the inputs of M3 and M4 equal |
| `2304e03`, [part F](#record-part-f) | `io`, SCF driver, `--version` | 2355 runs of the ten programs equal, with 3652 files, in the comparison repeated by the judge |

"Equal" leaves out the fields named in each record, such as times, revision and version. These are three steps and not one comparison of the state before M9 with the final one. The other commits of M9 changed no code of an earlier module or program.

<a id="installation-audit"></a>
**Installation page and commands left open by [part G](#record-part-g).** The commands of the [installation page](../manual/installation.md) ran in a new clone of `8e8f55d`, in the same environment, with these results:

| Command | Result |
| --- | --- |
| Developer preset: configure, build | Passed, no warning; 533 tests listed |
| Release build with four types: revision from the build manifest, configure, build, `cmake --install` | Passed, no warning; revision `f1575f6` read by the printed `sed` command; the eleven executables, basis-set and isotope data are at the documented paths |
| Installed `mahoqc-frequencies` on the sample `freq-rhf-water-sto3g`, both data variables unset | Exit status 0; data found next to the installation; revision label `f1575f6` in the output |
| Installed `mahoqc-cc` on the sample `cc-water-frozen` | Exit status 0 |
| Installed programs, `--version` of all eleven | Each printed its name and `20261225-m009-dev (8e8f55d)`; the exit statuses were not logged here |
| `run-regression.py --case cc-li-rohf-binary128 --scalar-type binary32` | 1 of 1 passed |
| `run-regression.py --milestone M9 --enabled-types binary64` | 149 of 149 passed: all cases of M0 to M9 that list binary64 |
| Build with long tests: configure, build | Passed, no warning; 20 tests with the label `long` listed |
| Label selections in the Release build | `-L M3` lists 83 tests, `-L regression` 301, that is the 300 runs and the check of their files |

Substitutions and limits of this audit:

- `ctest` without a selection, `-L M3` and `-L regression` were only listed in the new trees, because the same tests had just passed in the four suites above.
- The MPLAPACK installation existed already; `build-mplapack.sh` was not run again.
- The number of compilers was limited to six for the developer and the long build by `CMAKE_BUILD_PARALLEL_LEVEL`; the Release build used the printed `-j4`.
- The long tests were not run here; they run in the CI job `long`, below.
- Clang was not part of this audit, as the page does not print a build with it.

<a id="closure-ci"></a>
**CI of the pushed commit `f1746ee`, and the long job.** No test failed or was skipped. `f1746ee` differs from the commit of the [closure suites](#closure-run), `8e8f55d`, by documents and by the time limit of the CI job `full` only.

| Run | Commit | Result |
| --- | --- | --- |
| CI of the push, all jobs, [51875086631](https://github.com/nakatamaho/mahoqc/actions/runs/51875086631) | `f1746ee` | Success. `checks` and `clang` 533 of 533 tests each, `full` and `full-release` 736 of 736 each; `full` took 1 h 39 min |
| Job `long`, 20 tests, started by hand, [51875095191](https://github.com/nakatamaho/mahoqc/actions/runs/51875095191) | `f1746ee` | Success, 20 of 20 in 2761 s of test time |

The run before it, [51861380617](https://github.com/nakatamaho/mahoqc/actions/runs/51861380617) of `fb79bca`, did not succeed: its job `full` was cancelled at the limit of two hours, with 679 of 733 tests passed and none failed. The tests took about 1.5 times as long as in the run before, all by about the same factor, so a slow runner is the probable cause. The limit is three hours since `f1746ee`. That run was not repeated; the later one contains its commit.

<a id="closure-timing"></a>
**Times above the target.** The table lists every test above the [roughly 30 s target](README.md#test-run-time) in at least one configuration, 47 tests, in CTest wall seconds; bold marks the values above 30 s and a dash a test not registered there. In `pi-dev` 19 are above it, in `pi-full` all 47, in the two Release builds none.
All belong to earlier milestones and were already in the [table of M8](rdm.md#closure-timing); the longest test of the module `cc` took 28.75 s (`cc-molecules-mpfr`, `pi-full`). The suites themselves took longer than the target of about 2 min, in Clang Release by 10 s. No test was shortened, relabelled or dropped.
The owner has a standing exception for `regression:scf-rhf-water-ccpvdz:mpfr-256` only; those for M7 and M8 held for their closure runs. On 2026-12-26 the owner accepted these 47 tests as an exception for this run only.

| Test | `pi-dev` | `pi-clang` | `pi-full` | `pi-full-release` |
| --- | ---: | ---: | ---: | ---: |
| `scf-symmetry-split-24` | **482.94** | 12.02 | **483.69** | 13.87 |
| `scf-symmetry-split-53` | **463.56** | 13.92 | **463.58** | 17.17 |
| `scf-symmetry-molecules-512` | – | – | **299.26** | 23.11 |
| `regression:scf-rhf-water-ccpvdz:mpfr-256` | – | – | **288.58** | 19.07 |
| `rdm-ci-calibration` | **74.40** | 1.98 | **223.60** | 22.50 |
| `scf-symmetry-molecules-256` | – | – | **193.14** | 13.25 |
| `scf-symmetry-benzene-53` | **182.05** | 5.76 | **173.58** | 6.68 |
| `scf_gradient-executable-references-mpfr-256` | – | – | **181.45** | 9.43 |
| `scf-symmetry-benzene-24` | **166.95** | 4.55 | **159.58** | 6.13 |
| `rdm-ci-density-mpfr` | – | – | **155.64** | 14.02 |
| `rdm-ci-states-mpfr` | – | – | **152.76** | 16.72 |
| `regression:sym-rhf-ethylene:mpfr-256` | – | – | **150.97** | 10.73 |
| `scf_gradient-typed-mpfr-512` | – | – | **143.30** | 14.57 |
| `rdm-ci-density` | **88.13** | 2.60 | **122.02** | 6.02 |
| `scf_gradient-executable-invariance-mpfr-256` | – | – | **113.18** | 6.95 |
| `scf-symmetry-restart-512` | – | – | **105.36** | 8.27 |
| `rdm-ci-states` | **73.52** | 1.26 | **104.90** | 7.96 |
| `regression:sym-detect-icosahedron:mpfr-256` | – | – | **97.26** | 8.23 |
| `scf_gradient-typed-mpfr-256` | – | – | **95.50** | 8.38 |
| `optimize-executable-water-binary128-113` | – | – | **90.99** | 17.85 |
| `regression:ci-fci-water-off:binary64` | **85.46** | 1.09 | **85.52** | 1.13 |
| `scf-symmetry-restart-256` | – | – | **83.04** | 6.18 |
| `rdm-ci-density-memory` | **39.46** | 1.48 | **80.19** | 14.33 |
| `rdm-ci-calibration-high` | **61.58** | 4.52 | **79.12** | 5.98 |
| `scf_gradient-executable-contract-mpfr-256` | – | – | **76.87** | 4.86 |
| `rdm-ci-states-memory` | 20.85 | 0.28 | **64.75** | 11.84 |
| `symmetry-focused-512` | – | – | **64.30** | 6.37 |
| `symmetry-focused-256` | – | – | **59.36** | 7.25 |
| `optimize-executable-ammonia-binary64-53` | **58.95** | 1.79 | **57.92** | 1.97 |
| `scf_gradient-executable-references-631g-binary128-113` | – | – | **56.34** | 10.49 |
| `rdm-ci-states-oracle` | 27.14 | 24.73 | **55.66** | 29.91 |
| `optimize-executable-water-binary64-53` | **49.35** | 1.43 | **48.15** | 1.66 |
| `optimize-executable-open-shell-binary128-113` | – | – | **46.42** | 8.61 |
| `rdm-ci-oracle` | **44.39** | 3.37 | **44.48** | 3.91 |
| `scf_gradient-executable-references-631g-binary64-53` | **42.38** | 1.18 | **42.18** | 1.47 |
| `regression:scf-rhf-water-631g:mpfr-256` | – | – | **42.15** | 2.95 |
| `scf_gradient-executable-references-631g-binary32-24` | **39.95** | 1.46 | **40.39** | 1.42 |
| `regression:ci-fci-o2-singlet:binary64` | **38.99** | 0.68 | **39.58** | 0.62 |
| `optimize-executable-contract-mpfr-256` | – | – | **39.28** | 2.39 |
| `regression:ci-precision:mpfr-256` | – | – | **38.38** | 3.22 |
| `regression:freq-rhf-water-sto3g:binary64` | **37.42** | 1.09 | **35.87** | 1.27 |
| `frequencies-rhf-water-sto3g` | **36.29** | 1.35 | **36.65** | 1.42 |
| `rdm-ci-calibration-states` | 12.71 | 1.76 | **35.41** | 8.66 |
| `frequencies-uhf-oh-sto3g` | **34.89** | 1.36 | **34.27** | 1.14 |
| `optimize-executable-small-mpfr-256` | – | – | **33.81** | 1.82 |
| `frequencies-contract-mpfr` | – | – | **33.67** | 1.96 |
| `rdm-executable-files` | 6.06 | 0.83 | **31.35** | 5.17 |

<a id="exit-criteria"></a>
### Exit criteria

The [criteria](../../ROADMAP.md) of the roadmap, with the evidence and what it does not cover:

| Criterion | Evidence | Limited or open |
| --- | --- | --- |
| 1. References identified, metadata verified | MEST and twelve papers in the [bibliography](../references/bibliography.md); [readings](#source-fidelity) on page images | Read by AI only, no human reader |
| 2. Derivation, formulation, registered IDs | [Derivation](../derivations/cc/cc.md), [formulation](../formulation/cc/cc.md); the equation-ID check passes; [coverage](#coverage) | |
| 3. Design documents | [`cc.md`](../design/cc.md), accepted by the owner on 2026-12-24 | Clarifications made in implementation and later owner decisions were added after that date and are marked there |
| 4. Implementation follows the formulation, every scalar type | [Coverage of the equations](#coverage), comparison with the [verifier](#record-part-a-verifier) in the records of the parts; builds with binary32, binary64, binary128 and MPFR by GCC, and binary32 and binary64 by Clang, [above](#closure-run) | Complex numbers in tests of the test backend and of the residual and the triples in spin blocks only; solver, closed-shell form and executable are [real](../design/cc.md#complex-scalars) |
| 5. Verification recorded | This document: independent [verifier](#independent-verifier), exact cases, [published energies](#published-values), [PySCF](#external-cc-results), mutations | ROHF is not compared with an external program, which the owner accepted on 2026-12-26; its evidence is the published CH2 energies and the verifier. Implementation, verifier and corrections are by the same AI model; for parts A to D the reviewer was this model too, in a separate task, and only the judge another one. The corrections after the reviews were not reviewed again |
| 6. Regressions of M0 to M9 | [Whole suites](#closure-run) in four configurations | [CI of the pushed commit and the long job](#closure-ci) succeeded |
| 7. Provenance | [Derivation map](../provenance/derivation-map.md#coupled-cluster-m9) | The report of the judge on the [rank cache](#rank-cache) names no external source, but has no explicit statement on source independence |
| 8. Manual | [`mahoqc-cc`](../manual/mahoqc-cc.md); every page read against the code in [part G](#record-part-g) and its commands run there, with the exceptions named there; of these the [installation audit](#installation-audit) ran the regression command and listed the others, and the default tests ran in the [closure suites](#closure-run); the manual check passes | The long tests passed in the [CI](#closure-ci). The later change of the [default of `cc_residual`](#residual-default) updated the two pages that it concerns; the whole manual was not read again after it, and there is no record that all its commands were run again. The owner accepted this on 2026-12-26 |

Not part of M9: the [limit of the metric test](#reference-metric) with symmetry off, which refuses some ordinary molecules, is a separate step after M9 (owner decision, 2026-12-26).

<a id="closure-open"></a>
**Acceptance.** The owner accepted M9 on 2026-12-26, after this evidence. Nothing is open for M9; what is limited is in the table above.

<a id="metric-step"></a>
## Metric step: plan (2026-12-26)

For the [change](../design/cc.md#metric-step), which answers the open question of the [metric test](#reference-metric), written before the code ([results](#metric-results)).
The table of refused molecules there stays as the record of the programs of M9.

- [Weak orbital](scf.md#metric-fixtures), for RHF, UHF and ROHF, before and after the semicanonical step.
- **Two limits, kept apart:** for an ill-conditioned spectrum a fault of the Fock reduction between
  $a_K\max(1,\lVert B_{\sigma}\rVert_F)$ and $\tau_X\max(1,\lVert B_{\sigma}\rVert_F)$ is refused, in the library and by the independent check of the
  [regression harness](../design/regression-harness.md#metric-step).
- The refused molecules of the table with symmetry on and off, and displaced acetylene: accepted, energies with symmetry on and off within the [budgets](scf.md#metric-budgets).
- Energies of all stored inputs, previous against new program, within the tolerance of the case; the five named metric and frame limits in the output of ordinary molecules unchanged.

<a id="metric-results"></a>
## Metric step: results (2026-12-26)

- [`test_reference.cpp`](../../modules/cc/tests/test_reference.cpp), `step`: the weak orbital for RHF, UHF and ROHF, before and, for ROHF, after the semicanonical step, measured within a fifth of $\tau_X$. For a condition number of $2^{16}$ the metric limit grows sixteenfold
  against four functions and the reduction limit does not change by one bit; a fault of the reduction between both is refused. Spectra that do not fit give no limit.
- *Harness:* [`cc_checks.py`](../../tools/mahoqc_regression/cc_checks.py) computes $a_K$ itself. [`test_regression_tools.py`](../../tests/test_regression_tools.py) multiplies `cc_metric` by eight in the output and in the archive: accepted alone, refused with a `reduction_limit` that follows it or a defect between both limits. A `cc_metric` below $a_K$ is refused, too.
- *The molecules of the [table](#reference-metric)* that were refused run in binary64 with MP2, symmetry on and off. Acetylene and butadiyne in 6-31G and the chains (10 H in 6-31G, 8 H in cc-pVDZ) run with CCSD(T), too; on, off and in $D_{2h}$ the CCSD energies agree to 4.2e-12 hartree (largest for four H) and the triples to 3.1e-14.
- *Largest metric defects:* 0.21 of $\tau_X$ before and 0.20 after the semicanonical step.
- **ROHF limit of the reduction.** The triplet of the four H atoms is refused in binary64 (symmetry off), binary128 and MPFR(256), with 1.6 to 5.9 times $a_K$. By decision this limit was not widened. With symmetry on in binary64 the SCF of the **four H atoms** does not converge. Of the other triplets that were run, butadiyne in binary32 comes nearest, 0.69 of the limit.
- **Triplet of butadiyne** in binary64: symmetry on and off end in [two different SCF solutions](scf.md#metric-results), 0.033164 hartree apart, off lower; their CCSD energies are not compared.
- *Binary32:* butadiyne passes the metric. With symmetry on, singlet and triplet, CCSD then does not converge; with symmetry off already the SCF does not.

The rest is in the [record of the step](scf.md#metric-results).
The regression case `cc-acetylene-off` and a comparison of acetylene with PySCF are [there](scf.md#metric-cases), too.
