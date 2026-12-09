# Basis-set data from the Basis Set Exchange

This directory holds the Gaussian basis-set data that the `basis` module embeds
at build time ([`basis.md`](../../../../docs/design/basis.md#basis-set-data)).

| File | Content |
| --- | --- |
| `index.json` | Map from the MahoQC name of a basis set (its Basis Set Exchange name in lower case) to the file name |
| `<file>.json` | The file retrieved from the Basis Set Exchange in its program-neutral JSON format, unchanged |
| `<file>.provenance.json` | The provenance record of the file ([`basis.md`](../../../../docs/design/basis.md#provenance-record)) |

## Basis sets

None yet. The index is empty, so a build accepts inline shells only and
rejects every basis-set name. The first basis sets, STO-3G, 6-31G, and
cc-pVDZ, are added by the import procedure of
[`basis.md`](../../../../docs/design/basis.md#import-procedure).

## Adding a basis set

Follow the import procedure of
[`basis.md`](../../../../docs/design/basis.md#import-procedure), including
the confirmation of the redistribution terms
([What is confirmed at import](../../../../docs/design/basis.md#what-the-owner-must-confirm)).
At configure time, CMake checks the SHA-256 of every file named in
`index.json` against its provenance record and fails on a mismatch
([`MahoqcBasisData.cmake`](../../../../cmake/MahoqcBasisData.cmake)). The
data tests ([`basis.md`](../../../../docs/verification/basis.md#data-files))
check the records and the structure of every file.
