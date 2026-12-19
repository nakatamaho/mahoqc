# M6: conventional MP2

Run `python3 tools/run-regression.py --milestone M6 --enabled-types binary64 --bin-dir build/release/bin`
from the repository root for these cases and earlier milestones. All M6
inputs use neutral systems, the [shared geometries](../molecules/), spherical
STO-3G, one thread and binary64. The nine success archives were produced
with `tools/update-reference.py` from clean `7bcdd08` (CODATA2022). They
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
