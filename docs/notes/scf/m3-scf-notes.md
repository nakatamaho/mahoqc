# M3 working notes: Hartree–Fock

Non-normative. The owner decisions of 2026-12-11 set the implementation order:
A RHF and DIIS, B UHF, C ROHF, D regressions, samples and black-box comparison.
This contribution stops at planning and formulation for all four parts.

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
  against the page image of Eq. (36). Do not use the two-operator energies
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

The 2026-12-11 owner decisions specify aufbau filling of the Roothaan
coupling eigenvalues and a project-chosen OH distance of 1.85 bohr.
Overlap tracking is deferred. Restart requires the same basis and scalar
type and archives the actual starting orbitals. The existing STO-3G Li data
are available; Part D must check the active digest and normalization.
Convergence and cutoff behavior in binary32, particularly water/cc-pVDZ,
remain unmeasured. Calibrate provisional defaults in Part A for owner
approval; review the acceptance budgets with the measured results. See the
[design decisions](../../design/scf.md#proposed-decisions) and
[verification plan](../../verification/scf.md).
