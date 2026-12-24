# M8: reduced density matrices

One directory per input. The names below are the families in the [verification table](../../docs/verification/rdm.md#regression-cases);
suffixes distinguish separate runs. All use spherical STO-3G, one thread and binary64 unless noted. See the
[manual](../../docs/manual/mahoqc-ci.md#reduced-density-matrices).

| Family | Runs |
| --- | --- |
| `density-fci-water` | All electrons, orders 1 to 4 with files, T1, T2 and T2' |
| `density-cisd-water` | One frozen pair, two singlets, T1, T2 and T2' |
| `density-cis-ammonia` | Three singlets for every label of the blocking group; four of the six returned roots are members of degenerate species and are represented by energies, spins, traces and check states only |
| `density-casci-water` | Four electrons in four orbitals, two roots with files, the pair |
| `density-fci-labels` | Four frozen pairs, up to two roots for each of four labels, which return 1, 1, 1 and 2; all ten pairs |
| `density-fci-o2` | Triplet at projection 1 and `-zero` at projection 0, two frozen pairs |
| `density-cisd-oh` | Doublet ROHF in the class-sector space, orders 1 to 3 |
| `density-precision` | Rotated water, CASCI(4,4), two roots, orders 1 to 4, the pair; also binary32, binary128 and MPFR-256. In binary32 `energy`, `spin` and `transition_trace` are `not_decisive`, as [calibrated](../../docs/verification/rdm.md#calibration-results-b) |
| `density-errors` | Unknown key, `-type`, `-order`, `-repeat`, `-write`, `-three`, `-roots`, `-empty`, `-memory`: expected errors only |

[Self references](../../docs/design/regression-harness.md#self-reference) from clean `bf27b53`, CODATA2022, are change
detectors only. Besides the specified quantities the harness applies the [M7 checks](../M000007/README.md) and the
[density checks](../../docs/design/regression-harness.md#density-checks). Elements of the matrices are not compared.

`density-errors` holds every condition of the [error table](../../docs/design/rdm.md#errors) that an input alone can cause.
The others are not cases here:

- A missing directory (`io_failure`) cannot be a case, because the harness creates `output.directory` before the run. The
  tests `rdm-executable-*` have it, and failures of writing and renaming.
- A failed decisive check, a nonfinite value, an impossible mapping and a count beyond the index type need an injected
  fault or a call of the library; they are in the module and executable tests.
