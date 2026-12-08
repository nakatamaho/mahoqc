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
- Relevance to MahoQC: Gaussian basis functions and molecular integral notation.

<a id="boys-1950"></a>
### Boys — Electronic wave functions—I

- Author: S. F. Boys
- Title: Electronic wave functions—I. A general method of calculation for the stationary states of any molecular system
- Container: Proceedings of the Royal Society of London. Series A, 200, 542–554, 1950
- DOI: [`10.1098/rspa.1950.0036`](https://doi.org/10.1098/rspa.1950.0036) (verified)
- Relevance to MahoQC: Boys-function-based Gaussian integral formulation.

<a id="loos-2026"></a>
### Loos — Many Electrons, One Determinant

- Author: Pierre-François Loos
- Title: Many Electrons, One Determinant: Hartree–Fock Theory, Basis Sets, and Molecular Integrals
- Container: arXiv preprint `arXiv:2611.03680v1` [physics.chem-ph], 21 October 2026; lecture notes for the European Summer School in Quantum Chemistry (ESQC) 2026
- URL: <https://arxiv.org/abs/2611.03680v1>
- Verification: author, title, identifier, version, and date checked against the document itself. No DOI is recorded.
- Relevance to MahoQC: source of the orbital, integral-bracket, and closed-shell density-matrix notation; reference for Hartree–Fock theory, basis sets, and Gaussian integrals.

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
