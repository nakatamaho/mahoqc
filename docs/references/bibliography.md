# Bibliography format and policy

This file intentionally contains no unverified references. When a reference is added, record only metadata that has been checked against an authoritative source.

Suggested entry fields:

```text
Authors:
Title:
Container (journal, book, or proceedings):
Year:
Volume / issue / pages:
DOI: (verified, or omitted)
ISBN: (verified, or omitted)
URL:
Relevance to MahoQC:
```

DOI and ISBN values MUST be verified before commit. Identifiers MUST NOT be guessed, and AI-generated citation metadata MUST NOT be accepted without verification. If an identifier cannot be verified, omit it. Copyrighted reference files belong outside the repository; see [`README.md`](README.md).

## Verified references

The following entries record only identifiers checked against publisher or
authoritative bibliographic records.

<a id="helgaker-jorgensen-olsen-mest"></a>
### Helgaker, Jørgensen, and Olsen — Molecular Electronic-Structure Theory

- Authors: Trygve Helgaker; Poul Jørgensen; Jeppe Olsen
- Container: Wiley, 2000
- ISBN: `9780471967552` (verified)
- DOI: [`10.1002/9781119019572`](https://doi.org/10.1002/9781119019572) (verified electronic edition)
- Copy consulted: the paperback reprint of November 2012, PB ISBN `9781118531471`, as printed on the copyright page of that copy (verified against the copyright page, 2026-12-09). Chapters 6 and 9, cited by section, equation, and table numbers in the documents of milestone M2, were read from this printing; the numbers cited are those of this printing.
- Relevance to MahoQC: Gaussian basis functions and molecular integral notation.

<a id="boys-1950"></a>
### Boys — Electronic wave functions—I

- Author: S. F. Boys
- Title: Electronic wave functions—I. A general method of calculation for the stationary states of any molecular system
- Container: Proceedings of the Royal Society of London. Series A, 200, 542–554, 1950
- DOI: [`10.1098/rspa.1950.0036`](https://doi.org/10.1098/rspa.1950.0036) (verified)
- Relevance to MahoQC: Boys-function-based Gaussian integral formulation.

<a id="mcmurchie-davidson-1978"></a>
### McMurchie and Davidson — One- and two-electron integrals over Cartesian Gaussian functions

- Authors: Larry E. McMurchie; Ernest R. Davidson
- Title: One- and Two-Electron Integrals over Cartesian Gaussian Functions
- Container: Journal of Computational Physics, 26 (2), 218–231, 1978
- DOI: [`10.1016/0021-9991(78)90092-x`](https://doi.org/10.1016/0021-9991(78)90092-x) (not printed on the article; verified with the Crossref record, 2026-12-09)
- Verification: authors, title, journal, volume, pages, and year checked against the article itself; issue, DOI, and the same fields checked against the Crossref record.
- Relevance to MahoQC: Hermite expansion of Gaussian products and Hermite Coulomb integrals; the McMurchie–Davidson method of the integrals of M2.

<a id="obara-saika-1986"></a>
### Obara and Saika — Efficient recursive computation of molecular integrals

- Authors: S. Obara; A. Saika
- Title: Efficient recursive computation of molecular integrals over Cartesian Gaussian functions
- Container: The Journal of Chemical Physics, 84 (7), 3963–3974, 1986
- DOI: [`10.1063/1.450106`](https://doi.org/10.1063/1.450106) (printed on the article; checked against the Crossref record, 2026-12-09)
- Verification: authors, title, journal, volume, issue, first page, year, and DOI checked against the article itself; last page and the same fields checked against the Crossref record.
- Relevance to MahoQC: recurrence relations of the independent verification oracle of M2.

<a id="head-gordon-pople-1988"></a>
### Head-Gordon and Pople — Two-electron integrals by recurrence relations

- Authors: Martin Head-Gordon; John A. Pople
- Title: A method for two-electron Gaussian integral and integral derivative evaluation using recurrence relations
- Container: The Journal of Chemical Physics, 89 (9), 5777–5786, 1988
- DOI: [`10.1063/1.455553`](https://doi.org/10.1063/1.455553) (printed on the article; checked against the Crossref record, 2026-12-09)
- Verification: authors, title, journal, volume, issue, first page, year, and DOI checked against the article itself; last page and the same fields checked against the Crossref record.
- Relevance to MahoQC: the horizontal recurrence relation used in the independent verification oracle of M2.

<a id="loos-2026"></a>
### Loos — Many Electrons, One Determinant

- Author: Pierre-François Loos
- Title: Many Electrons, One Determinant: Hartree–Fock Theory, Basis Sets, and Molecular Integrals
- Container: arXiv preprint `arXiv:2611.03680v1` [physics.chem-ph], 21 October 2026; lecture notes for the European Summer School in Quantum Chemistry (ESQC) 2026
- URL: <https://arxiv.org/abs/2611.03680v1>
- Verification: author, title, identifier, version, and date checked against the document itself. No DOI is recorded.
- Relevance to MahoQC: source of the orbital, integral-bracket, and closed-shell density-matrix notation; reference for Hartree–Fock theory, basis sets, and Gaussian integrals.

<a id="pritchard-2019"></a>
### Pritchard, Altarawy, Didier, Gibson, and Windus — New Basis Set Exchange

- Authors: Benjamin P. Pritchard; Doaa Altarawy; Brett Didier; Tara D. Gibson; Theresa L. Windus
- Title: New Basis Set Exchange: An Open, Up-to-Date Resource for the Molecular Sciences Community (title as in the Crossref record; the citation request of the Basis Set Exchange documentation begins it with "A")
- Container: Journal of Chemical Information and Modeling, 59 (11), 4814–4820, 2019
- DOI: [`10.1021/acs.jcim.9b00725`](https://doi.org/10.1021/acs.jcim.9b00725) (verified with the Crossref record, 2026-12-10)
- Verification: authors, title, journal, volume, issue, pages, year, and DOI checked against the Crossref record, and against the citation requested on the first page of the Basis Set Exchange library documentation. The article itself was not read.
- Relevance to MahoQC: the Basis Set Exchange, the source of the Gaussian basis-set data ([`basis.md`](../design/basis.md#basis-set-data)); cited in the provenance record of every basis set.

<a id="knowles-1989"></a>
### Knowles and Handy — A determinant based full configuration interaction program

- Authors: Peter J. Knowles; Nicholas C. Handy
- Title: A determinant based full configuration interaction program
- Container: Computer Physics Communications, 54, 75–83, 1989
- Publisher item identifier: `0010-4655(89)90033-7`, as printed on the article
- Verification: authors, title, journal, volume, pages, and year checked against the article itself. No DOI is recorded.
- Relevance to MahoQC: defines the text format for one- and two-electron molecular-orbital integrals that is commonly called FCIDUMP.

<a id="codata-2022"></a>
### Mohr, Newell, Taylor, and Tiesinga — CODATA recommended values: 2022

- Authors: Peter J. Mohr; David B. Newell; Barry N. Taylor; Eite Tiesinga
- Title: CODATA recommended values of the fundamental physical constants: 2022
- Container: Journal of Physical and Chemical Reference Data, 54, 033105, 2025
- DOI: [`10.1063/5.0279860`](https://doi.org/10.1063/5.0279860) (as printed on the article)
- Verification: authors, title, journal, volume, article number, year, and DOI checked against the article itself.
- Relevance to MahoQC: source of the physical constants and unit conversion factors.

<a id="nist-sp811-2008"></a>
### Thompson and Taylor — Guide for the Use of the International System of Units (SI)

- Authors: Ambler Thompson; Barry N. Taylor
- Title: Guide for the Use of the International System of Units (SI)
- Container: NIST Special Publication 811, 2008 Edition, National Institute of Standards and Technology, March 2008
- Verification: authors, title, series number, edition, and date checked against the document itself. No DOI is recorded.
- Relevance to MahoQC: definition of the thermochemical calorie.

<a id="rfc-8259"></a>
### Bray (Ed.) — The JavaScript Object Notation (JSON) Data Interchange Format

- Author: T. Bray, Ed.
- Title: The JavaScript Object Notation (JSON) Data Interchange Format
- Container: RFC 8259, STD 90, Internet Standard, RFC Editor, December 2017; obsoletes RFC 7159
- URL: <https://www.rfc-editor.org/info/rfc8259>
- Verification: author, title, number, status, date, and obsoleted RFC checked against the RFC Editor record and the RFC text. No DOI is recorded.
- Relevance to MahoQC: grammar of the JSON input and output documents.

<a id="fips-180-4"></a>
### NIST — Secure Hash Standard (SHS), FIPS 180-4

- Author: National Institute of Standards and Technology
- Title: Secure Hash Standard (SHS)
- Container: Federal Information Processing Standards Publication 180-4, August 2015
- DOI: [`10.6028/NIST.FIPS.180-4`](https://doi.org/10.6028/NIST.FIPS.180-4) (as linked from the NIST publication record)
- URL: <https://csrc.nist.gov/pubs/fips/180-4/upd1/final>
- Verification: author, title, number, date, and DOI checked against the NIST publication record.
- Relevance to MahoQC: SHA-256, the checksum of side-car files.

<a id="ieee-754-2019"></a>
### IEEE — IEEE Standard for Floating-Point Arithmetic, IEEE Std 754-2019

- Author: IEEE
- Title: IEEE Standard for Floating-Point Arithmetic
- Container: IEEE Std 754-2019, approved 2019-06-13, published 2019-07-22; supersedes IEEE Std 754-2008
- URL: <https://standards.ieee.org/ieee/754/6210/>
- Verification: title, number, and dates checked against the IEEE Standards Association record. No DOI or ISBN is recorded because the publisher record could not be read.
- Relevance to MahoQC: binary32, binary64, and binary128 formats and their interchange encodings.

<a id="iupac-periodic-table-2022"></a>
### IUPAC — Periodic Table of the Elements, version dated 4 May 2022

- Author: International Union of Pure and Applied Chemistry (IUPAC)
- Title: IUPAC Periodic Table of the Elements
- Container: one-page table, version dated 4 May 2022; copyright 2022 IUPAC
- URL: <https://iupac.org/wp-content/uploads/2022/07/IUPAC_Periodic_Table-04May22_CRA.pdf>
- SHA-256 of the file consulted: `ef6ca2f6d46554f96e30ad3a60693d6630fe45ad81ce83cb14e508c6cbb7d3b3`
- Verification: title, version date, and copyright line checked against the document itself. No DOI is printed on it, and none is recorded. The file is not redistributed.
- Relevance to MahoQC: element symbols and atomic numbers ([`GEO-DEF-001`](../formulation/system/molecular-system.md#geo-def-001)). Only the symbols and atomic numbers are used; names, atomic weights, and layout are not reproduced.
