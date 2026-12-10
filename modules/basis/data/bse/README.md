# Basis-set data from the Basis Set Exchange

This directory is the basis-set data directory of MahoQC
([`basis.md`](../../../../docs/design/basis.md#data-directory)). It is
copied into the build tree as `<build>/<datadir>/mahoqc/basis/bse/` and
installed as `<prefix>/<datadir>/mahoqc/basis/bse/`, and `mahoqc-integrals`
reads it at run time: from `MAHOQC_BASIS_DATA_DIR` when that variable is set
(an absolute path), otherwise next to the executable
([Finding the data directory](../../../../docs/design/basis.md#finding-the-data-directory)).
Each data file is checked against the SHA-256 of its provenance record before
it is used.

## Origin and license

The files `<stem>.json` (the basis set) and `<stem>.references.json` (its
references) were retrieved from the programming interface of the Basis Set
Exchange in its program-neutral JSON format and are stored unchanged. They are
distributed under the terms of [`BSE-LICENSE.txt`](BSE-LICENSE.txt), the BSD
3-Clause license with the copyright notice of the Basis Set Exchange
(`Copyright (c) 2020 The Molecular Sciences Software Institute, Virginia
Tech`).

- `BSE-LICENSE.txt` is the file `LICENSE` of the repository
  `MolSSI-BSE/basis_set_exchange` at commit
  `4adaf1372c7101620ca1a9f3130be9ae97fb8f30`, retrieved on 2026-12-10 from
  `https://raw.githubusercontent.com/MolSSI-BSE/basis_set_exchange/4adaf1372c7101620ca1a9f3130be9ae97fb8f30/LICENSE`,
  unchanged; SHA-256
  `14b5a1c21a9e0966e295b9e3d66c0cee9475ffe5931e74d063c3713e2ae9a496`.
- Please cite the Basis Set Exchange: B. P. Pritchard, D. Altarawy, B. Didier,
  T. D. Gibson, T. L. Windus, New Basis Set Exchange: An Open, Up-to-Date
  Resource for the Molecular Sciences Community, J. Chem. Inf. Model. 59,
  4814–4820 (2019), DOI `10.1021/acs.jcim.9b00725`
  ([bibliography](../../../../docs/references/bibliography.md#pritchard-2019)).
  The original publications of each basis set are listed in its provenance
  record.

| File | Content |
| --- | --- |
| `README.md` | This notice |
| `BSE-LICENSE.txt` | License text and copyright notice of the Basis Set Exchange, unchanged |
| `index.json` | MahoQC name of each basis set (its Basis Set Exchange name in lower case) to its data file |
| `<stem>.json` | The basis set as retrieved, unchanged |
| `<stem>.references.json` | Its reference list as retrieved, unchanged |
| `<stem>.provenance.json` | Its provenance record, written by MahoQC ([`basis.md`](../../../../docs/design/basis.md#provenance-record)) |

## Basis sets

| MahoQC name | Basis Set Exchange name | Version | Elements | Provenance record |
| --- | --- | --- | --- | --- |
| `6-31g` | 6-31G | 1 | 36 elements, Z = 1 to 36 | [`6-31g.provenance.json`](6-31g.provenance.json) |
| `6-31g*` | 6-31G* | 1 | 36 elements, Z = 1 to 36 | [`6-31g_st.provenance.json`](6-31g_st.provenance.json) |
| `cc-pvdz` | cc-pVDZ | 1 | 35 elements, Z = 1 to 36 | [`cc-pvdz.provenance.json`](cc-pvdz.provenance.json) |
| `sto-3g` | STO-3G | 1 | 54 elements, Z = 1 to 54 | [`sto-3g.provenance.json`](sto-3g.provenance.json) |

All four were retrieved on 2026-12-10 with
[`import-basis-set.py`](../../../../tools/import-basis-set.py), with all
their elements, at the version stated, which was then the latest version of
each. Their hydrogen and oxygen numbers were compared with the original
publications before the commit
([source fidelity](../../../../docs/verification/basis.md#source-fidelity-of-imported-data)).

### Elements cited to a program

For these elements the Basis Set Exchange cites a program rather than a
publication; the citation is recorded as given, without a DOI (owner decision
Q7 of 2026-12-10,
[`basis.md`](../../../../docs/design/basis.md#owner-decisions-of-2026-12-10)):

| Basis set | Elements | Citation of the Basis Set Exchange |
| --- | --- | --- |
| `6-31g` | He, Ne | Gaussian 09, Revision E.01 (Gaussian, Inc., Wallingford, CT, 2009), key `gaussian09e01` |
| `6-31g*` | He, Ne; and Li, Be, B, together with a publication | Gaussian 09, Revision E.01 (Gaussian, Inc., Wallingford, CT, 2009), key `gaussian09e01` |

Decision Q7 names He and Ne of 6-31G. The program citation for Li, Be, and
B of 6-31G\*, which the Basis Set Exchange gives together with their
publications, goes beyond it; it is recorded as given, as approved by the
owner on 2026-12-10.

## Adding a basis set

Follow the [import procedure](../../../../docs/design/basis.md#import-procedure):
confirm the terms, run `python3 -I tools/import-basis-set.py --name <name>
--version <n> --imported-by <who>` from a clean checkout, have the hydrogen
and oxygen numbers compared with the original publications
([source fidelity](../../../../docs/verification/basis.md#source-fidelity-of-imported-data)),
add the line the tool prints to the table above, and commit the files, the
index, this notice, and the bibliography entries in one commit that changes no
code. [`check-basis-data.py`](../../../../tools/check-basis-data.py) checks the
directory: every file is recorded, every record has every member, and every
SHA-256 matches.
