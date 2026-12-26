# M7: determinant configuration interaction

One directory per input. The names below are the families in the
[verification table](../../docs/verification/ci.md#regression-cases);
suffixes distinguish separate runs. All use spherical STO-3G, one thread
and binary64 unless noted. See the [CI manual](../../docs/manual/mahoqc-ci.md).

| Family | Runs |
| --- | --- |
| `ci-fci-h2` | Both even singlets and the analytic two-orbital spectrum |
| `ci-cis-h2`, `ci-cis-water` | Singlet and `-triplet` (highest projection); all blocks |
| `ci-fci-water` | All electrons and `-core` (one pair); both also with `-off` |
| `ci-cisd-water` | Two singlets with one frozen pair |
| `ci-casci-water` | Four electrons in four orbitals with integral output |
| `ci-davidson` | Forced iterative solution of the dense water ground-state block |
| `ci-ohrohf` | Doublet CIS and `-cisd`; both also with `-minus` (negative projection) |
| `ci-o2-rohf` | Triplet CIS, CIS `-singlet` and triplet `-cisd` |
| `ci-fci-o2` | Triplet at highest projection and `-zero`, and `-singlet` across all labels |
| `ci-fci-carbon` | Triplet and `-singlet` from quintet ROHF |
| `ci-fci-nitrogen` | Quartet from quartet ROHF |
| `ci-cis-ammonia` | All singlets; C3v parent and Cs blocks |
| `ci-precision` | Rotated water, also binary32, binary128 and MPFR-256 |
| `ci-errors` | UHF, `-roots`, `-projection`, `-memory` and `-split`: expected errors only |
| `ci-fcidump` | Water CASCI calculation and exact export of the archived Hamiltonian |
| `ci-fci-h4-drop` | Lowest singlet of four H atoms with one diffuse $s$ function each and one dropped mode; [metric step](../../docs/verification/scf.md#metric-cases) between M9 and M10. The programs of M9 refuse it |

[Self references](../../docs/design/regression-harness.md#self-reference)
from clean `a1a1459`, for `ci-fci-h4-drop` from clean `da785da`, CODATA2022, are change detectors only. The ordinary
harness compares absolute HF, core, total and relative energies, spin
expectations and integer counts. [Additional checks](../../tools/mahoqc_regression/ci_checks.py)
compare the space, orbital class counts, block dimensions, groups, solver
kinds, labels, multiplicity, projection and angular momenta, not orbital
phases, amplitudes or individual degenerate vectors. Multiplicity and
projection are exact. For each root the [assigned-spin check](../../docs/design/regression-harness.md#ci-spin-check)
compares the physical inverse with both target and expectation in squared-spin
units using the archived tolerance and exact decimal arithmetic. The H2 check evaluates
[CI-EQ-106](../../docs/derivations/ci/ci.md#ci-eq-106) with a 64-spacing
allowance for arithmetic on unit-scale entries and a two-state eigensolve.
The Davidson check also uses the dense water archive and the original
Davidson energy threshold.

For `ci-fcidump`, compare the bytes written by `mahoqc-fcidump` on **fixed**
input, not bytes from a new diagonalization. When regenerating that case,
after `update-reference.py` copy the new self-reference JSON into a scratch
directory as `source.json` alongside copies of its two integral arrays.
Run the same producer's converter there with
`{"source":"source.json","file":"FCIDUMP"}` on stdin (`-`). Keep the
resulting `FCIDUMP` unchanged in `ci-fcidump/self-reference.binary64/`.
The converter test has the same provenance as those arrays. The independent
[round trip](../../docs/verification/ci.md#integral-file-round-trip) also
checks freshly computed data.
