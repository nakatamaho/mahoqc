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
