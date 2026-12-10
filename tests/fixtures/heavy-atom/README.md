# Heavy-atom basis set in binary32

[`zn2-sto3g.json`](zn2-sto3g.json) is the input of the check of the refusal in
binary32 of a heavy-atom basis set (owner decision of 2026-12-10, option 1;
[`integrals.md`](../../../docs/design/integrals.md#range-of-the-scalar-type),
"Range"; [verification plan](../../../docs/verification/integrals.md#regression-cases-and-samples)):
two zinc atoms 4.5 bohr apart in STO-3G, solid-harmonic functions (36
functions). It was chosen after the import of the basis sets (2026-12-10) as
the smallest input found that is refused: no pair of a heavy atom with a light
one (H to Ar) was refused in STO-3G or 6-31G at 3.0 or 4.5 bohr, and two zinc
or krypton atoms are the lightest refused pair in STO-3G.

- `mahoqc-integrals` in binary32: an error document, kind
  `numerical_failure`, location `basis.name`, message `The integrals of shells
  10, 2 leave the range of binary32 at prefactor cofactor; use a wider type`.
  Shells 10 and 2 are the $2p$ shells of the second and the first atom.
- In binary64: a success document (about 90 s in the Debug build with
  sanitizers, 13 MB of repulsion integrals), checked by the long test
  `mahoqc-integrals-heavy-atom-binary64`.
- Prediction of the bound evaluator
  ([`integral_bounds.py`](../../../tools/reference/integral_bounds.py), run by
  `tools/reference/integrals-regression-cases.py --heavy-atom-prediction`,
  inputs taken as exact) for the shell block 10, 2: the kinetic-energy
  integrals are refused in binary32 at `prefactor cofactor` and accepted in
  binary64; the overlap is accepted in both; the nuclear attraction lies
  within its error bound of a threshold at a Hermite coefficient in both
  types (outcome "either"), which binary64 accepts. The repulsion blocks are
  not evaluated by the prediction (too many for the evaluator); the binary64
  run accepts them.

The input was written for the tests; its geometry is constructed (4.5 bohr
along $z$), not taken from any source.
