# M3 working notes: Hartree–Fock

Non-normative. The owner decisions of 2026-12-11 set the implementation order:
A RHF and DIIS, B UHF, C ROHF, D regressions, samples and black-box comparison.
The original contribution stopped at planning and formulation; dispositions
of its open issues are linked below.

<a id="sources-consulted"></a>
## Sources consulted

- [Roothaan (1951)](../../references/bibliography.md#roothaan-1951), Eqs. (20),
  (27)–(35), (57)–(60): closed-shell energy, constrained variation and AO equation.
- [Hall (1951)](../../references/bibliography.md#hall-1951), p. 543, Eqs.
  (2.10)–(2.17): coefficient equations in orthogonal functions, including
  the one-electron, direct and exchange terms. Do not infer the general
  nonorthogonal metric from the special square case discussed there.
- [Pople and Nesbet (1954)](../../references/bibliography.md#pople-nesbet-1954),
  pp. 571–572, Eqs. (2)–(7): common direct field, spin-specific exchange and
  two generalized eigenproblems. Their density convention is not ours.
- [Roothaan (1960)](../../references/bibliography.md#roothaan-1960), pp.
  180–185, Eqs. (17)–(20), (24)–(38), (49)–(53) and Sec. 5: translate the
  half-closed-shell constants and check the sign in the single operator
  against the page image of Eq. (36) (see the [review disposition](../../verification/scf.md#source-fidelity)). Do not use the two-operator energies
  of Eq. (32) or an arbitrary effective Fock matrix.
- [Pulay (1980)](../../references/bibliography.md#pulay-1980), pp. 394–395,
  Eqs. (3)–(6): affine constraint and least-squares extrapolation. [Pulay
  (1982)](../../references/bibliography.md#pulay-1982), pp. 556–558, Eqs. (1)–(4):
  use the commutator, a common orthogonal frame, separate spin errors and
  remove old history on ill-conditioning.
- [MEST](../../references/bibliography.md#helgaker-jorgensen-olsen-mest),
  Secs. 10.2–10.4, 10.6.1–10.6.2 and 10.7.1–10.7.3: determinant variation,
  canonical versus variational conditions, SCF and DIIS, and MO/AO density
  normalization. [Loos (2026)](../../references/bibliography.md#loos-2026),
  Sec. 2.1, pp. 65–69, Eqs. (2.9)–(2.53): AO-to-MO orientation,
  finite-basis equation and canonical orthogonalization, including the
  discussion of removing small-eigenvalue directions on p. 68.

## Draft checks and open issues

Hand checks: counted the two RHF spin channels separately; differentiated the
symmetric Coulomb and exchange quadratic forms; checked all three unequal-
occupation blocks of the translated ROHF operator; tested the spin expression
algebraically on nested and mutually orthogonal occupied spaces. Orthogonalization
and the spin diagnostic are derived here from definitions, with the spectral
reduction cross-checked against Loos, Eq. (2.45). Static checks do not verify these identities numerically.

Dispositions (2026-12-11):

- [ROHF aufbau filling](../../design/scf.md#iteration-and-final-orbitals) and
  the [project-chosen OH distance of 1.85 bohr](../../verification/scf.md#part-d-regressions-and-samples)
  are recorded; [overlap tracking is deferred](../../design/scf.md#reproducibility-and-deferred-work).
- [Restart context restrictions](../../design/scf.md#restart-proposed-field-choices)
  and [archival of starting orbitals](../../design/scf.md#replay-from-the-new-output)
  are implemented and tested.
- [Part D](../../verification/scf.md#implementation-record-part-d) checked the
  active STO-3G Li digest and normalization convention without reimporting.
- Binary32 convergence (including water/cc-pVDZ) and cutoff behavior were
  measured in [A](../../verification/scf.md#scf-05-calibration), with transfer
  and cross-type results in [B](../../verification/scf.md#part-b-default-calibration),
  [C](../../verification/scf.md#part-c-default-calibration) and
  [D](../../verification/scf.md#cross-type-comparison).
- The owner approved the [defaults and metric policy](../../design/scf.md#thresholds)
  and [verification budgets](../../verification/scf.md#proposed-decisions).
  The [source fidelity](../../verification/scf.md#source-fidelity) and
  [evidence scope](../../verification/scf.md#precision-per-type-proposed)
  dispositions are separate from milestone acceptance.

<a id="metric-step"></a>
## Metric step after M9 (2026-12-26)

Working notes for the correction of the orthonormal vectors and the limits of the
metric tests. The step changes programs of M3, M4, M6, M7 and M9 and is not a
milestone of its own.

**Question.** The [CC verification](../../verification/cc.md#reference-metric)
shows that ordinary molecules with nearly dependent bases are refused. Where does
the defect of $X^TSX-I$ come from, what can one correction repair, and which part
of the limit can be derived?

**Owner decisions, 2026-12-26.** (1) The limit of the orthonormality test
becomes the larger of the present $a_K$ and $8e$ times the root of the condition number of the
retained overlap, together with a correction that uses an accurate product.
(2) Five symmetry tests take the larger of their present limit and $e$ times the
condition number; all others stay. Both limits are empirical.

<a id="metric-sources"></a>
### Sources read for this step

Read on 2026-12-26 by an AI reader (Pi, Claude Opus 5.6), not by a human. The formulas marked * were
read on rendered page images, the others in the text layer of the copies. Only
the mathematics was used; no program listing or pseudocode was taken over.

| Source | Sections and pages |
| --- | --- |
| [Higham (2002)](../../references/bibliography.md#higham-2002) | Sec. 2.1, pp. 37–38 (Thm. 2.2); Sec. 2.2, p. 40* (2.4), (2.5); Sec. 2.5, p. 45 (Thm. 2.5); Sec. 2.6, p. 46, and Problem 2.26, p. 60; p. 56* (2.8); Sec. 3.1, pp. 62–63* (Lemma 3.1, (3.3)–(3.5)); Secs. 3.2–3.4, pp. 65–68 (Lemma 3.3); Sec. 3.5, pp. 69–71* (3.11)–(3.13); Secs. 4.1–4.3, pp. 80–87; Lemma 6.6, pp. 111–112; Sec. 14.5, p. 278 |
| [Ogita, Rump and Oishi (2005)](../../references/bibliography.md#ogita-rump-oishi-2005) | Secs. 1–5, pp. 1–20 of the authors' version, whose pages differ from the journal; (3.1)–(3.4), Lemma 4.2, Prop. 4.5 with (4.3), (5.1)–(5.6)* and Prop. 5.5* |
| [Parlett (1998)](../../references/bibliography.md#parlett-1998) | Secs. 4.4–4.5, pp. 72–75 (Thms. 4.5.1, 4.5.2); Secs. 6.5–6.6, pp. 102–106, with (6.4)–(6.17) on pp. 102–104 (103–104*); Sec. 7.6, p. 132; Secs. 15.3–15.4.1, pp. 343–348 |
| [Björck and Bowie (1971)](../../references/bibliography.md#bjorck-bowie-1971) | All, pp. 358–364; pp. 359*, 360*, 362* |

<a id="metric-comparison"></a>
### Comparison with the derivation

The [derivation](../../derivations/scf/hartree-fock.md#rounding-errors-of-the-retained-frame)
is written out from the definitions with its own steps. The sources had been read
before it was written; this table compares the results.

| Topic | Source | Result |
| --- | --- | --- |
| Rounding | Higham (2.4), (2.8); Ogita et al. (2.1)–(2.3) | Agrees with [`SCF-AS-001`](../../derivations/scf/hartree-fock.md#scf-as-001). Both sources give an additional term for underflow; [`SCF-AS-002`](../../derivations/scf/hartree-fock.md#scf-as-002) excludes that case. Both sources write u or eps for the **unit roundoff**, half of the MahoQC $e$ |
| Accumulated factor, dot and matrix product | Higham Lemma 3.1, (3.5), (3.13) | The same constant $\varepsilon_{[m]}$, Higham's $\gamma_m$, and the same bound as [`SCF-EQ-109`](../../derivations/scf/hartree-fock.md#scf-eq-109). $\gamma$ is not used here because MahoQC reserves it for density matrices |
| Rounding errors that can be represented | Higham (4.7), Problem 2.26; Ogita et al. (2.3), Thm. 3.4 | Agrees. Higham (4.7) is for one order of the magnitudes; Ogita et al. (3.1) for any order, which is needed here |
| Exact identity | Ogita et al. (4.2), (5.1) | The same as [`SCF-EQ-104`](../../derivations/scf/hartree-fock.md#scf-eq-104) |
| Error of the sum with carried errors | Ogita et al. Prop. 5.5 | The same bound as [`SCF-EQ-110`](../../derivations/scf/hartree-fock.md#scf-eq-110), reached by a shorter count of the roundings. They also add a term for underflow. A fused multiply-add does not remove it, because the error of a small product may not be a number of the type; we exclude it by assumption |
| Not a correctly rounded sum | Ogita et al. (4.3), Remark 1 | Agrees: improvement holds for the bound, not in every case. Our example has five terms, theirs six |
| Backward stability | Parlett (6.10)–(6.17), Sec. 7.6 | The computed matrix is exactly orthogonally similar to one near $S$, with an error of order unit roundoff times the norm: the form of [`SCF-EQ-112`](../../derivations/scf/hartree-fock.md#scf-eq-112). His (6.17) gives $(k+1)n$ as a rough estimate for $k$ explicit transformations; it is no proved constant and not one for the library routines that MahoQC calls. So the factor stays unknown ([`SCF-AS-004`](../../derivations/scf/hartree-fock.md#scf-as-004)) |
| Residual and eigenvectors | Parlett Secs. 4.4, 4.5 | A small residual does not make vectors of close eigenvalues orthogonal. This is why [`SCF-EQ-103`](../../derivations/scf/hartree-fock.md#scf-eq-103) keeps $\Delta_U$ and $R_U$ apart |
| Magnification in the frame | Parlett Sec. 15.4.1, remarks 5 and 6 | An analogy only: he assumes a positive definite operator and metric and discusses the size of the reduced matrix and the accuracy of its small eigenvalues. The magnification by the inverse metric is the same as in [`SYM-EQ-112`](../../derivations/symmetry/point-groups.md#sym-eq-112); there is no statement about an indefinite residual such as $N_g$ |
| Correction step | Björck and Bowie (4)–(6) for $p=1$ | The same step in the unit metric; with $S^{1/2}X$ in place of their matrix it is [`SCF-EQ-006`](../../formulation/scf/hartree-fock.md#scf-eq-006). By their Thm. 2 and (12) the iteration converges for $p=1$ if all singular values lie strictly between 0 and $\sqrt3$, that is, all eigenvalues of $\Delta_X$ between $-1$ and 2; a singular value 0 stays 0. By their Thm. 1 the limit is the nearest orthonormal frame, here in the Frobenius norm after multiplication by $S^{1/2}$, in the retained space |

**A misprint in two places.** The last coefficient on p. 360 of Björck and Bowie has the wrong sign: for $Q=I-A^HA$ their own equations (5) and (6) give
$+\tfrac34Q^2$ for $p=1$, not $-\tfrac34Q^2$, in agreement with [`SCF-EQ-006`](../../formulation/scf/hartree-fock.md#scf-eq-006) ([entry](../../references/misprints.md#mis-bjorck1971-1)); the display before it has the same [fault of sign](../../references/misprints.md#mis-bjorck1971-2).

No source gives the limit $8e$ times the root of the condition number, or $e$ times the
condition number. They are rules of MahoQC.

### Points settled while deriving

- The two parts of the formation error scale differently: the residual with the condition number,
  the lost orthogonality of the eigenvectors with its root only.
- What a stored frame loses grows with the sum of $s_{\max}/s_u$, not with the condition number alone.
  Many small eigenvalues can exceed any limit that contains only the condition number.
- The correction gives an approximation of an orthonormal frame, not another exact one.
- To first order the correction leaves the symmetric part of the measuring error. A second step with
  the same product does not help; a better product does.
- The update is stored best if the product of $X$ and the defect is formed first and then
  subtracted once ([`SCF-EQ-106`](../../derivations/scf/hartree-fock.md#scf-eq-106)).
- The symbols are in the [metric notation](../../formulation/notation.md#metric-notation).

A trial program, not part of the repository, preceded these documents and supplied the
measurements that the empirical factors rest on. It is no source of an
equation. The measurements were repeated with the programs of the step
([results](../../verification/scf.md#metric-measured)).
