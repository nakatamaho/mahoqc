# Milestone M2 regression cases

The regression cases of milestone M2 ([`ROADMAP.md`](../../ROADMAP.md)), one
directory per case, in the layout of [`../README.md`](../README.md). Each case
runs `mahoqc-integrals` on a geometry of [`../molecules/`](../molecules/) with
a basis set of the basis-set data directory or with inline shells, compares
every integral array of `results.cartesian` and `results.spherical` element by
element under an absolute tolerance per scalar type, and compares the
function counts and the shell list of `results.basis` exactly. The cases,
their scalar types, and their tolerances are planned in
[`docs/verification/integrals.md`](../../docs/verification/integrals.md#regression-cases-and-samples);
`input.json` and `comparison.json` of every case are written by
[`tools/reference/integrals-regression-cases.py`](../../tools/reference/integrals-regression-cases.py),
which computes each tolerance with the bound evaluator
[`integral_bounds.py`](../../tools/reference/integral_bounds.py) for the
largest element of the array.

The references are self references: they detect changes, and the evidence of
correctness is the verification of
[`docs/verification/integrals.md`](../../docs/verification/integrals.md). The
harness runs every case with `MAHOQC_BASIS_DATA_DIR` removed from the
environment, so that the executable of the build tree reads the basis-set
data of the build tree, the copy of the committed data directory; each self
reference records the data file it was computed from in
`provenance.data_files`.

The refusal in binary32 of a heavy-atom basis set (owner decision of
2026-12-10, option 1) is not a case of this directory yet: the harness accepts
only success documents. It is checked by the test of the executable
(`mahoqc-integrals-executable`, with the input
[`tests/fixtures/heavy-atom/zn2-sto3g.json`](../../tests/fixtures/heavy-atom/zn2-sto3g.json)).
