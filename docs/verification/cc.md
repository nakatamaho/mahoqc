# Verification of CCSD and CCSD(T)

Plan for M9, reviewed, judged, revised and rechecked on 2026-12-24 by AI agents; accepted by the owner on 2026-12-24. Part A (neutral interfaces, C++ module with its backends, verifier with its fixture, mathematical checks) is implemented, reviewed and judged; its results are in the [record](#record). It covers
the [derivation](../derivations/cc/cc.md), the [formulation](../formulation/cc/cc.md) and the
[design parts A–G](../design/cc.md#implementation-parts). Results will be recorded per part, separately for source fidelity, mathematical
correctness and implementation correctness, following the [verification rules](README.md).

<a id="source-fidelity"></a>
## Source fidelity

Pages, equations and the conversion of symbols are in the notes: [MEST](../notes/cc/m9-cc-notes.md#comparison), [original papers](../notes/cc/m9-cc-notes.md#paper-comparison).
A second AI-assisted reading (Pi, GPT 6.3 Astra, 2026-12-24) compared selected sections of MEST and the four journal articles with the independently derived equations on page images. It covers the spin-orbital equations by classes of contractions, the closed-shell equations,
the solver step, the ROHF conditions, the semicanonical orbitals and the triples with the Fock term. It found no coefficient to change and recorded two differences of printed component expansions, the dual form of [`CC-EQ-030`](../formulation/cc/cc.md#cc-eq-030) and a different frozen-core convention for ROHF in the documents of that time. The owner has since decided for the published order, semicanonical step first; the convention now agrees with p. 8726 of Watts, Gauss and Bartlett.
A further reading by the same AI reader on the same day compared the factored spin-orbital and spatial CCSD equations, the ROHF projection argument, the coupled DIIS vector, the canonical closed-shell triples sum and the closed-shell diagnostic with six more papers ([list](../notes/cc/m9-cc-notes.md#papers)). It found no equation to change.
This is evidence of source fidelity only. The complete spin blocks, the complex forms, the folded operator with two different cores and the ladder with four projections have no source and rest on the mathematical checks. The normalization of the $\mathcal T_1$ diagnostic [`CC-EQ-036`](../formulation/cc/cc.md#cc-eq-036) contains two [conventions of our own](../notes/cc/m9-cc-notes.md#t1-notes); tests check the declared normalization, not its history.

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
| Symmetry on and off | Labels, partners; forbidden amplitudes |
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

**Forbidden amplitudes.** Clean values per type and a perturbed orbital that breaks the symmetry (part G).

<a id="published-values"></a>
## Published values

Water, cc-pVDZ, all electrons, $R=1.84345\,a_0$ and $2R$, 110.565° ([MEST](../references/bibliography.md#helgaker-jorgensen-olsen-mest), pp. 168, 189 and 673). The
geometry is entered in atomic units.

| Hartree | $R$ | $2R$ | Use |
| --- | ---: | ---: | --- |
| CCSD | -76.238116 | -75.929633 | External reference, compared to half a unit of the last printed digit plus the [tolerance](#precision) |
| Full CI | -76.241860 | -75.951665 | Context only |
| CCSD(T) | figure only | figure only | No comparison of digits |

Both CCSD values are stated on p. 673 and follow independently by adding the entries of tables 5.5 and 5.11. Figure 14.10 is only qualitative here.

<a id="published-ch2"></a>
**CH2, carbon 1s frozen.** Direct references, ROHF included, of parts D (CCSD), E (CCSD(T)) and G (regression), with `frozen_core` 1. [Bauschlicher and Taylor (1986)](../references/bibliography.md#bauschlicher-taylor-1986), table I, give the basis (26 Cartesian functions; the exponent of the carbon d function differs between the states) and the geometries in atomic units, and table II the SCF and full CI energies.
[Watts, Gauss and Bartlett (1993)](../references/bibliography.md#watts-1993), table I, p. 8727, give the coupled-cluster energies for the same data. The basis is entered as inline shells with `functions: cartesian`.

| Hartree | SCF | CCSD | CCSD(T) | Full CI (context) |
| --- | ---: | ---: | ---: | ---: |
| ${}^3B_1$, UHF | not printed | -39.044170 | -39.045900 | -39.046260 |
| ${}^3B_1$, ROHF | -38.927947 | -39.044087 | -39.045856 | -39.046260 |
| ${}^1A_1$, RHF | -38.886297 | -39.023639 | -39.026310 | -39.027183 |

- *Integer part of the singlet.* Table I of the second paper prints the singlet energies, its full CI value included, with the integer part $-38$. The first paper gives $-39.027183$ for the same full CI energy, and the energy separations of the two states printed in the second paper also require $-39$. The values are read with $-39$.
- *ROHF.* The published energies use semicanonical orbitals over all occupied orbitals, from which the core was then taken (p. 8726). This is the [order of MahoQC](../design/cc.md#reference), so the comparison is direct. Freezing first gives $-39.044111$ and $-39.045881$, about $2.5\cdot10^{-5}$ hartree lower, which this comparison must reject ([mutation](#mutations)).
- *Full CI* uses the core orbital of the first paper and is no target for coupled cluster.
- The comparison is to half a unit of the last printed digit plus the [tolerance](#precision). An earlier [scratch calculation](../notes/cc/m9-cc-notes.md#scratch-checks) reproduced the values; it is not verification evidence for the code.

**Other published numbers.** [Scuseria, Lee and Schaefer (1986)](../references/bibliography.md#scuseria-1986) give closed-shell CCSD correlation energies of H2 and BH at stated distances; they can be used once their scaled double-zeta basis has been identified exactly. [Scuseria, Janssen and Schaefer (1988)](../references/bibliography.md#scuseria-1988) give timings for water, no energies.
The ionization and binding energies of the other papers need further basis or state data. No other absolute CCSD(T) energy is taken from the papers.

For water at $2R$ CCSD(T) is expected **below** full CI; the regression case keeps this. Whether the orbital basis of the water calculations in the book is identical to ours is supported by the Hartree–Fock energies: those derived from tables 5.5 and 5.11 agree within one unit of the last printed digit.

<a id="regressions"></a>
## Regression cases and samples

`regressions/M000009/`, names to be fixed in part G: water (both distances, both models, both formulations, frozen core); [CH2](#published-ch2) in both states; an open-shell
radical by UHF and by ROHF with $f_{ia}\ne0$, all electrons and frozen core; a triplet by ROHF; a two-electron system against the full CI value of `mahoqc-ci`; a linear molecule and an atom, for degenerate species; one with an empty beta spin; one in binary128 and one in MPFR of small size;
failure cases for `not_converged`, a split core, a closed-shell request with UHF, and a memory limit. Self references record commit, type and constants. `samples/M000009/` holds one input per reference and one with frozen core, without values. The cases of M0 to M8 must pass unchanged.

<a id="external-cc"></a>
## Black-box comparison with PySCF

Only the documented user interface is used; its source is not read, and a discrepancy is resolved from the formulation. Basis data are passed explicitly, as in the earlier milestones.

| Quantity | Plan |
| --- | --- |
| RHF and UHF CCSD, with and without frozen core | Required: correlation energies. Core orbitals of UHF frozen per spin |
| RHF and UHF CCSD(T) | Required |
| ROHF-CCSD | Energy, **all electrons only**, if the documentation states that ROHF orbitals with spin-orbital amplitudes are used |
| ROHF-CCSD(T) | Energy, **all electrons only**. **Unconfirmed:** the documentation must first say which orbitals and which terms with $f_{ia}$ enter. A numerical agreement or disagreement without this proves nothing about the definition |
| Residuals, amplitudes | Not compared; phases and layout are not part of the user interface |

ROHF is compared with all electrons because the frozen-core convention of the validator for ROHF is not documented; the frozen core of ROHF is checked by the [published CH2 energies](#published-ch2) and the verifier instead.

The version, the documentation pages read and their date are recorded. Unconfirmed at present: the convergence settings (they must be at least as tight as ours), and the treatment of ROHF references as a whole. A gap is reported to the owner and not closed by reading source code.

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
| [`scf-extrapolation`](../../modules/scf/tests/test_extrapolation.cpp) | [`DII-EQ-002`](../formulation/scf/hartree-fock.md#dii-eq-002) for one, two and eight vectors; scaling by powers of two without any change; the zero Gram matrix; every rejection except a failure of the eigensolver, which was not provoked; order of the rules; shapes |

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

### Drafting evidence

The [scratch checks](../notes/cc/m9-cc-notes.md#scratch-checks) made while writing and revising the documents are drafting evidence and are not repeated here.
