# M4 point groups and symmetry-constrained SCF

Run the cumulative suite from the repository root, for example:

```sh
python3 tools/run-regression.py --milestone M4 --enabled-types binary64 --bin-dir build/dev/bin
ctest --test-dir build/dev -R '^symmetry-regression-fields$' --output-on-failure
```

All cases use neutral systems and spherical STO-3G. The four scalar tags are
binary32, binary64, binary128 and MPFR-256. The two `sym-detect` cases use
`mahoqc-symmetry` with a basis. The other cases use `mahoqc-scf`. Water's
restart is generated at test time from the enabled case, not from a stored
reference. Only `sym-rohf-oh-partial` expects an error. The [record](../../docs/verification/symmetry.md#implementation-record-part-d)
explains the cases, timing and budgets. The references are change detectors,
not independent evidence or PySCF results.
