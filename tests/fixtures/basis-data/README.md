# Basis-set data fixtures

A small data directory in the layout of `modules/basis/data/bse/`
([`basis.md`](../../../docs/design/basis.md#data-directory)), used by the
tests of the data directory and of its reader: `basis-data_directory`
(`modules/basis/tests/test_data_directory.cpp`), `mahoqc-integrals-executable`,
`basis-import-tool-tests`, `basis-data-records-valid-fixture`, and
`basis-data-records-modified-copy`.

- `valid/`: `README.md`, a stand-in `BSE-LICENSE.txt`, `index.json`, a data
  file `test-set.json` in the program-neutral JSON format of the Basis Set
  Exchange, its reference file `test-set.references.json`, and its provenance
  record `test-set.provenance.json` (version 2), whose SHA-256 values match
  the files.
- [`make-modified-copy.cmake`](make-modified-copy.cmake): copies `valid/`
  and changes one digit of an exponent of the data file, without changing the
  record, for `basis-data-records-modified-copy`, which must fail with the
  SHA-256 message.

Every other faulty directory is made by its test from a copy of `valid/` in a
temporary directory, so that no fault is stored as a fixture
([`basis.md`](../../../docs/verification/basis.md#data-directory-and-reading)).
The files were written for these tests. Their numbers and references are
chosen for the tests and are not taken from any published basis set.
