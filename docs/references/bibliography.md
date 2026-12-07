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
