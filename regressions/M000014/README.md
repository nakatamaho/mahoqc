# M14: MNDO, AM1 and PM3 executable cases

| Case | Purpose | Independent comparison |
| --- | --- | --- |
| [nddo-mndo-h2](nddo-mndo-h2/input.json) | MNDO RHF, light closed shell | Dewar et al. (1985), p. 3904, Table II: experimental entry plus MNDO error |
| [nddo-am1-water](nddo-am1-water/input.json) | AM1 RHF, oxygen–hydrogen core rule | Dewar et al. (1985), p. 3904, Table II: calculated AM1 heat |
| [nddo-pm3-p2](nddo-pm3-p2/input.json) | PM3 RHF, starts converge to different energies | Stewart (1989 II), p. 234, Table I: calculated PM3 heat |
| [nddo-pm3-h2-ion](nddo-pm3-h2-ion/input.json) | PM3 UHF, cation with no beta electrons | Exact valence counts and executable contract tests; no literature value used |
| [nddo-pm6-unavailable](nddo-pm6-unavailable/input.json) | PM6 is a known method but not yet available | Expected error |

The fixed XYZ geometries for the literature comparisons are from the MahoQC
reference-program structure search, not from another executable or copied
from the papers. The two references for the tables are
[Dewar et al. (1985)](../../docs/references/bibliography.md#dewar-1985) and
[Stewart (1989 II)](../../docs/references/bibliography.md#stewart-1989-ii).
Each heat is stated to one decimal place; the harness adds 0.05 kcal/mol of
rounding to the specified tolerance. See the [verification record](../../docs/verification/nddo.md#program-results).
