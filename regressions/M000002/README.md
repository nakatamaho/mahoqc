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
2026-12-10, option 1) is the case `integrals-zn2-sto3g`: two zinc atoms
4.5 bohr apart ([`zn2.xyz`](../molecules/zn2.xyz)) in STO-3G with
solid-harmonic functions. It has no quantity and no self reference; its
comparison specification expects, in binary32 only, an error document of kind
`numerical_failure` at `basis.name` whose message contains `leave the range of
binary32 at prefactor cofactor`
([Expected errors](../../docs/design/regression-harness.md#expected-errors)).
The prediction of the bound evaluator and the shells responsible (the $2p$
shells 10 and 2 of the two atoms) are recorded in the README of the same input
in bohr, [`tests/fixtures/heavy-atom/`](../../tests/fixtures/heavy-atom/README.md).
The binary64 success of that input is the long test
`mahoqc-integrals-heavy-atom-binary64`, the full check, because its run and
its 13 MB of repulsion integrals exceed the limits of a default case
([`integrals.md`](../../docs/verification/integrals.md#heavy-atom-regression-case)).

binary64 of a heavy atom runs in the default tests in the case
`integrals-znh-sto3g` (owner decision of 2026-12-10): zinc hydride, 1.6
angstrom ([`znh.xyz`](../molecules/znh.xyz)), in STO-3G with Cartesian and
solid-harmonic functions, with self references in binary64 and binary32,
which accepts it
([`integrals.md`](../../docs/verification/integrals.md#heavy-atom-binary64-case)).
