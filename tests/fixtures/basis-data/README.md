# Basis-set data fixtures

Small data directories in the layout of `modules/basis/data/bse/`
([`basis.md`](../../../docs/design/basis.md#basis-set-data), "Location"), used by the tests of
the configure-time embedding (`basis-data-embedding`,
`basis-data-embedding-modified`) and of `tools/check-basis-data.py`.

- `valid/`: a file in the program-neutral JSON format of the Basis Set
  Exchange and its provenance record, whose SHA-256 matches the file.
- `modified/`: the same record with a file changed after the record was
  written (one exponent differs); the embedding must fail.

The files were written for these tests. Their numbers are chosen for the tests
and are not taken from any published basis set.
