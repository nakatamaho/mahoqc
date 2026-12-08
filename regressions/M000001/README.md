# Milestone M1 regression cases

The regression cases of milestone M1 ([`ROADMAP.md`](../../ROADMAP.md)), one
directory per case, in the layout of [`../README.md`](../README.md). Each case
runs `mahoqc-system` on a geometry of [`../molecules/`](../molecules/) and
compares the nuclear repulsion energy under a tolerance and the three electron
counts exactly. The cases, their tolerances, and what each covers are planned in
[`docs/verification/system.md`](../../docs/verification/system.md#regression-cases);
`input.json` and `comparison.json` of every case are written by
[`tools/reference/system-regression-cases.py`](../../tools/reference/system-regression-cases.py).
