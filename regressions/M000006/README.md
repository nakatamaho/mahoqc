# M6: conventional MP2

Run `python3 tools/run-regression.py --milestone M6 --enabled-types binary64 --bin-dir build/release/bin`
from the repository root for these cases and earlier milestones. All M6
inputs use neutral systems, the [shared geometries](../molecules/) and one thread. Except the
[nearly dependent bases](#nearly-dependent-bases) below they use spherical STO-3G and binary64; their nine
success archives were produced with `tools/update-reference.py` from clean `7bcdd08` (CODATA2022). They
detect changes; see the [independent checks and external comparison](../../docs/verification/mp2.md)
for verification evidence.

| Input | What distinguishes the case |
| --- | --- |
| [H2](mp2-rhf-h2/input.json) | RHF, one opposite-spin double, Dinfh |
| [Water](mp2-rhf-water/input.json), [frozen water](mp2-rhf-water-core/input.json) | C2v RHF, all holes or one frozen orbital per spin |
| [Li](mp2-uhf-li/input.json) | Atomic UHF doublet with unequal spin spaces |
| [O2](mp2-uhf-o2/input.json) | [M4 triplet](../M000004/sym-uhf-o2/input.json), fixed Dinfh occupations, one alpha virtual, nonzero beta–beta and opposite-spin corrections |
| [OH](mp2-uhf-oh/input.json), [OH off](mp2-uhf-oh-off/input.json) | UHF doublet, descent from Cinfv to C2v versus a separate unconstrained run |
| [Methane](mp2-rhf-methane/input.json) | Td RHF with degenerate partners and exchange |
| [H](mp2-uhf-h/input.json) | Atomic doublet, no doubles or transformation |
| [Invalid water freeze](mp2-rhf-water-bad-core/input.json) | Six exceeds the smaller population; require `invalid_input` at `mp2.frozen_core`, no archive |

Compare HF, alpha–alpha, beta–beta, same spin, opposite spin, correlation
and corrected total separately. Empty sectors use zero tolerance. The
other absolute margins cover solver and reduction variation, not physical
accuracy. Require exact rank, active counts and all five block diagnostics.
The [runner](../../tools/run-regression.py) also checks group selection,
occupations and frozen IDs against the same-type archive. Never substitute
the historical mixed-precision O2 estimates for measured components.

<a id="nearly-dependent-bases"></a>
## Nearly dependent bases

Four cases of the [metric step](../../docs/design/regression-harness.md#metric-step) between M9 and M10. The programs of M9 refuse all of them. Self references from clean `da785da`.

| Input | Types | What distinguishes the case |
| --- | --- | --- |
| [Six H](mp2-rhf-h6-chain/input.json) | binary64 | cc-pVDZ, distance 1 bohr, Dinfh; condition number 1.1e6; needs the wider limit for forbidden blocks |
| [Four H](mp2-rhf-h4-drop/input.json), [off](mp2-rhf-h4-drop-off/input.json) | binary64, binary128 | One diffuse $s$ function each, cutoff 1e-5: one mode is dropped; symmetry on and off |
| [Four H, full rank](mp2-rhf-h4-full/input.json) | binary64, MPFR(256) | Exponent 0.3, default cutoff; limits far above those without the condition number |

The [tolerances](../../docs/verification/scf.md#metric-cases) are budgets fixed before the code or those of the cases above, whichever is stricter; no energy
in binary64 has more than 1e-10 hartree. With one virtual orbital the spin sectors AA and BB of the two cases with a dropped mode are empty.
The planned bytes are compared only in the case with one scalar type, since they depend on the type. That on and off agree is a statement of the
[record](../../docs/verification/scf.md#metric-cases); the two stored results do not check it.
