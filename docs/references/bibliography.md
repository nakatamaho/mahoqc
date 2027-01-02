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
authoritative bibliographic records. Misprints found in the sources are in
[`misprints.md`](misprints.md).

<a id="helgaker-jorgensen-olsen-mest"></a>
### Helgaker, Jørgensen, and Olsen — Molecular Electronic-Structure Theory

- Authors: Trygve Helgaker; Poul Jørgensen; Jeppe Olsen
- Container: Wiley, 2000
- ISBN: `9780471967552` (verified)
- DOI: [`10.1002/9781119019572`](https://doi.org/10.1002/9781119019572) (verified electronic edition)
- Copy consulted: the paperback reprint of November 2012, PB ISBN `9781118531471`, as printed on the copyright page of that copy (verified against the copyright page, 2026-12-09). Chapters 6 and 9, cited by section, equation, and table numbers in the documents of milestone M2, were read from this printing; the numbers cited are those of this printing. The [M3 source notes](../notes/scf/m3-scf-notes.md#sources-consulted) record the Chapter 10 sections consulted for determinant variation, density normalization, SCF and DIIS. The [M5 source notes](../notes/gradients/m5-gradients-notes.md#sources-consulted) record Sections 4.2.6–4.2.7, 9.2.2, 9.3.1–9.3.2, 9.4.2 and 9.9.1 consulted for nuclear derivatives and forces. The [M8 source notes](../notes/rdm/m8-rdm-notes.md#sources-consulted) record Sections 1.7 and 2.7 consulted for density matrices. The [M9 source notes](../notes/cc/m9-cc-notes.md#sources-consulted) record the pages of Chapters 5, 13 and 14 consulted for coupled-cluster theory. The [M10 source notes](../notes/mp2/m10-mp2-gradients-notes.md#gradient-sources) record the pages consulted for energy derivatives. Pages 828 and 829, table 15.5, were read for the [bond length of F2](../verification/cc-gradients.md#part-f-published) in M11.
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
- Verification: authors, title, journal, volume, issue, pages, year, and DOI checked against the Crossref record, and against the citation requested on the first page of the Basis Set Exchange library documentation. The article was read on 2026-12-10 for its statement that the option "Optimized General Contractions" remains available, which it cites to [Hashimoto, Hirao, and Tatewaki (1995)](#hashimoto-1995).
- Relevance to MahoQC: the Basis Set Exchange, the source of the Gaussian basis-set data ([`basis.md`](../design/basis.md#basis-set-data)); cited in the provenance record of every basis set.

<a id="hashimoto-1995"></a>
### Hashimoto, Hirao, and Tatewaki — Comment on Dunning's correlation-consistent basis sets

- Authors: T. Hashimoto; K. Hirao; H. Tatewaki (initials as in the Crossref record and the article)
- Title: Comment on Dunning's correlation-consistent basis sets
- Container: Chemical Physics Letters, 243 (1–2), 190–192, 1995
- DOI: [`10.1016/0009-2614(95)00807-g`](https://doi.org/10.1016/0009-2614(95)00807-g) (verified with the Crossref record, 2026-12-10)
- Verification: authors (initials), title, journal, volume, issue, pages, year, and DOI checked against the Crossref record on 2026-12-10. The article was read on 2026-12-10: it states that the uncontracted outermost primitives can be dropped from the contracted functions of Dunning's sets without loss of energy, both forms spanning the same function space (the "reduced form").
- Relevance to MahoQC: the reduced form of the general contractions of the correlation-consistent basis sets, which the Basis Set Exchange offers as "Optimized General Contractions" ([Pritchard et al. 2019](#pritchard-2019)); the form of PySCF's library cc-pVDZ in the black-box record of [`integrals.md`](../verification/integrals.md#black-box-comparison).

<a id="knowles-1989"></a>
### Knowles and Handy — A determinant based full configuration interaction program

- Authors: Peter J. Knowles; Nicholas C. Handy
- Title: A determinant based full configuration interaction program
- Container: Computer Physics Communications, 54, 75–83, 1989
- DOI: [`10.1016/0010-4655(89)90033-7`](https://doi.org/10.1016/0010-4655(89)90033-7) (verified with the Crossref record, 2026-12-19; issue 1, April 1989)
- Verification: authors, title, journal, volume, pages, and year checked against the article itself. The DOI was added on 2026-12-19 after checking authors, title, journal, volume, issue, pages, and year against the Crossref record. The [M7 notes](../notes/ci/m7-ci-notes.md#sources-consulted) record the pages read for M7.
- Relevance to MahoQC: defines the text format for one- and two-electron molecular-orbital integrals that is commonly called FCIDUMP; also a source of the spin-averaged diagonal compared in the M7 derivation.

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

## Hartree–Fock and DIIS (M3)

DOIs below were checked against Crossref by the project reviewer on 2026-12-11.
See the [M3 source notes](../notes/scf/m3-scf-notes.md#sources-consulted) for
what was consulted.

<a id="roothaan-1951"></a>
### Roothaan — New Developments in Molecular Orbital Theory

C. C. J. Roothaan, *Rev. Mod. Phys.* **23**, 69–89 (1951).
DOI: [10.1103/RevModPhys.23.69](https://doi.org/10.1103/RevModPhys.23.69).

<a id="hall-1951"></a>
### Hall — The Molecular Orbital Theory of Chemical Valency. VIII. A Method of Calculating Ionization Potentials

G. G. Hall, *Proc. R. Soc. Lond. A* **205**, 541–552 (1951).
DOI: [10.1098/rspa.1951.0048](https://doi.org/10.1098/rspa.1951.0048).

<a id="pople-nesbet-1954"></a>
### Pople and Nesbet — Self-Consistent Orbitals for Radicals

J. A. Pople and R. K. Nesbet, *J. Chem. Phys.* **22**, 571–572 (1954).
DOI: [10.1063/1.1740120](https://doi.org/10.1063/1.1740120).

<a id="roothaan-1960"></a>
### Roothaan — Self-Consistent Field Theory for Open Shells of Electronic Systems

C. C. J. Roothaan, *Rev. Mod. Phys.* **32**, 179–185 (1960).
DOI: [10.1103/RevModPhys.32.179](https://doi.org/10.1103/RevModPhys.32.179).

<a id="pulay-1980"></a>
### Pulay — Convergence acceleration of iterative sequences. The case of SCF iteration

P. Pulay, *Chem. Phys. Lett.* **73**, 393–398 (1980).
DOI: [10.1016/0009-2614(80)80396-4](https://doi.org/10.1016/0009-2614(80)80396-4).

<a id="pulay-1982"></a>
### Pulay — Improved SCF convergence acceleration

P. Pulay, *J. Comput. Chem.* **3**, 556–560 (1982).
DOI: [10.1002/jcc.540030413](https://doi.org/10.1002/jcc.540030413).

## Molecular point groups (M4)

Metadata verified by the project judge (2026-12-12). See the
[M4 source notes](../notes/symmetry/m4-symmetry-notes.md) for scope.

<a id="beruski-vidal-2014"></a>
### Beruski and Vidal — Algorithms for Computer Detection of Symmetry Elements in Molecular Systems

O. Beruski and L. N. Vidal, *J. Comput. Chem.* **35**, 290–299 (2014).
DOI: [10.1002/jcc.23493](https://doi.org/10.1002/jcc.23493).

<a id="dixon-1967"></a>
### Dixon — High Speed Computation of Group Characters

J. D. Dixon, *Numer. Math.* **10**, 446–450 (1967).
DOI: [10.1007/bf02162877](https://doi.org/10.1007/bf02162877).

<a id="dupuis-king-1977"></a>
### Dupuis and King — Molecular Symmetry and Closed-Shell SCF Calculations. I

M. Dupuis and H. F. King, *Int. J. Quantum Chem.* **11**, 613–625 (1977).
DOI: [10.1002/qua.560110408](https://doi.org/10.1002/qua.560110408).

<a id="serre-1977"></a>
### Serre — Linear Representations of Finite Groups

J.-P. Serre, *Linear Representations of Finite Groups*, Springer,
Graduate Texts in Mathematics **42** (1977).
DOI: [10.1007/978-1-4684-9458-7](https://doi.org/10.1007/978-1-4684-9458-7).

## Gradients, geometry optimization and frequencies (M5)

DOIs verified on Crossref by the owner (2026-12-11) and re-checked against
the Crossref records (title, authors, volume, issue, pages) on 2026-12-13.
The pages opened are listed in the
[M5 source notes](../notes/gradients/m5-gradients-notes.md#sources-consulted).
The two data references are intended sources for isotope masses; no value
from them is in the repository.

<a id="pulay-1969"></a>
### Pulay — Ab initio calculation of force constants and equilibrium geometries in polyatomic molecules. I. Theory

P. Pulay, *Mol. Phys.* **17**, 197–204 (1969).
DOI: [10.1080/00268976900100941](https://doi.org/10.1080/00268976900100941).

<a id="fletcher-1970"></a>
### Fletcher — A new approach to variable metric algorithms

R. Fletcher, *Comput. J.* **13**, 317–322 (1970).
DOI: [10.1093/comjnl/13.3.317](https://doi.org/10.1093/comjnl/13.3.317).

<a id="schlegel-1982"></a>
### Schlegel — Optimization of equilibrium geometries and transition structures

H. B. Schlegel, *J. Comput. Chem.* **3**, 214–218 (1982).
DOI: [10.1002/jcc.540030212](https://doi.org/10.1002/jcc.540030212).

<a id="wang-2021"></a>
### Wang, Huang, Kondev, Audi, and Naimi — The AME 2020 atomic mass evaluation (II). Tables, graphs and references

M. Wang, W. J. Huang, F. G. Kondev, G. Audi, and S. Naimi, *Chin. Phys. C*
**45**, 030003 (2021).
DOI: [10.1088/1674-1137/abddaf](https://doi.org/10.1088/1674-1137/abddaf).
The article states (p. 030003-1) that its content may be used under the
terms of the Creative Commons Attribution 3.0 licence. Owner decision of
2026-12-13: the atomic masses of the selected nuclides (and their mass
numbers) may be redistributed in MahoQC under that licence, with
attribution; no value has been imported yet.

<a id="meija-2016"></a>
### Meija et al. — Isotopic compositions of the elements 2013 (IUPAC Technical Report)

J. Meija, T. B. Coplen, M. Berglund, W. A. Brand, P. De Bièvre, M. Gröning,
N. E. Holden, J. Irrgeher, R. D. Loss, T. Walczyk, and T. Prohaska,
*Pure Appl. Chem.* **88**, 293–306 (2016).
DOI: [10.1515/pac-2015-0503](https://doi.org/10.1515/pac-2015-0503).
The article states a CC BY-NC-ND 4.0 licence. Owner decision of
2026-12-13: the article is cited as the basis of the choice of the most
abundant isotope; no abundance value from it is stored in the repository.

## Primary references for MP2 (M6)

The original draft recorded Crossref checks of authors, titles, journals,
volumes, issues, pages and DOIs on 2026-12-17, without the papers. The
[AI second reading](../notes/mp2/m6-mp2-notes.md#second-reading) that day
checked passages in the 1975 and 1976 papers, not the DOI records.
On 2026-12-19 an independent AI second reader checked the rendered pages
of Møller and Plesset (1934), confirming the byline, title, journal, volume,
year and pages. The issue and DOI remain based on Crossref. See the
[qualified source comparison](../notes/mp2/m6-mp2-notes.md#mp1934-reading).

<a id="moller-plesset-1934"></a>
### Møller and Plesset — Note on an Approximation Treatment for Many-Electron Systems

- Authors: Chr. Møller; M. S. Plesset
- Container: Physical Review 46 (7), 618–622 (1934, Crossref)
- DOI: [`10.1103/PhysRev.46.618`](https://doi.org/10.1103/PhysRev.46.618)

<a id="binkley-pople-1975"></a>
### Binkley and Pople — Møller–Plesset theory for atomic ground state energies

- Authors: J. S. Binkley; J. A. Pople
- Container: International Journal of Quantum Chemistry 9 (2), 229–236 (1975, Crossref)
- DOI: [`10.1002/qua.560090204`](https://doi.org/10.1002/qua.560090204)

<a id="pople-binkley-seeger-1976"></a>
### Pople, Binkley and Seeger — Theoretical models incorporating electron correlation

- Authors: John A. Pople; J. Stephen Binkley; Rolf Seeger
- Container: International Journal of Quantum Chemistry 10 (S10), 1–19.
  Crossref records issue `S10` and online publication 2009-06-18, no print
  date. The printed heading on p. 1 independently confirms Symposium
  No. 10, 1–19 (1976).
- DOI: [`10.1002/qua.560100802`](https://doi.org/10.1002/qua.560100802)

## Primary references for configuration interaction (M7)

Bibliographic fields and DOIs below were checked against the Crossref
records on 2026-12-19 by the AI implementer. The owner supplied the
articles on 2026-12-19; an AI second reader (not a human reviewer) read
their relevant pages as images on the same day and checked the printed
mastheads against these entries. Source fidelity: qualified agreement with
the caveats of the [M7 notes](../notes/ci/m7-ci-notes.md#second-reading) and
the [verification record](../verification/ci.md#second-reading).

<a id="davidson-1975"></a>
### Davidson — The iterative calculation of a few of the lowest eigenvalues and corresponding eigenvectors of large real-symmetric matrices

- Authors: Ernest R. Davidson
- Container: Journal of Computational Physics 17 (1), 87–94 (1975, Crossref);
  the printed masthead reads 17, 87–94 (1975), section "Note"
- DOI: [`10.1016/0021-9991(75)90065-0`](https://doi.org/10.1016/0021-9991(75)90065-0)

<a id="knowles-handy-1984"></a>
### Knowles and Handy — A new determinant-based full configuration interaction method

- Authors: P. J. Knowles; N. C. Handy
- Container: Chemical Physics Letters 111 (4–5), 315–321 (1984, Crossref)
- DOI: [`10.1016/0009-2614(84)85513-X`](https://doi.org/10.1016/0009-2614(84)85513-X)

<a id="olsen-1988"></a>
### Olsen, Roos, Jørgensen and Jensen — Determinant based configuration interaction algorithms for complete and restricted configuration interaction spaces

- Authors: Jeppe Olsen; Björn O. Roos; Poul Jørgensen; Hans Jørgen Aa. Jensen
- Container: The Journal of Chemical Physics 89 (4), 2185–2192 (1988, Crossref)
- DOI: [`10.1063/1.455063`](https://doi.org/10.1063/1.455063)

<a id="roos-1972"></a>
### Roos — A new method for large-scale CI calculations

- Authors: B. Roos
- Container: Chemical Physics Letters 15 (2), 153–159 (1972, Crossref)
- DOI: [`10.1016/0009-2614(72)80140-4`](https://doi.org/10.1016/0009-2614(72)80140-4)

<a id="roos-taylor-siegbahn-1980"></a>
### Roos, Taylor and Siegbahn — A complete active space SCF method (CASSCF) using a density matrix formulated super-CI approach

- Authors: Björn O. Roos; Peter R. Taylor; Per E. M. Siegbahn (the Crossref record spells the last surname "Sigbahn"; the printed article has "Siegbahn")
- Container: Chemical Physics 48 (2), 157–173 (1980, Crossref)
- DOI: [`10.1016/0301-0104(80)80045-0`](https://doi.org/10.1016/0301-0104(80)80045-0)

<a id="foresman-1992"></a>
### Foresman, Head-Gordon, Pople and Frisch — Toward a systematic molecular orbital theory for excited states

- Authors: James B. Foresman; Martin Head-Gordon; John A. Pople; Michael J. Frisch
- Container: The Journal of Physical Chemistry 96 (1), 135–149 (1992, Crossref)
- DOI: [`10.1021/j100180a030`](https://doi.org/10.1021/j100180a030)

<a id="maurice-head-gordon-1995"></a>
### Maurice and Head-Gordon — Configuration interaction with single substitutions for excited states of open-shell molecules

- Authors: David Maurice; Martin Head-Gordon
- Container: International Journal of Quantum Chemistry 56 (S29), 361–370 (1995, Crossref);
  the printed masthead reads International Journal of Quantum Chemistry:
  Quantum Chemistry Symposium 29, 361–370 (1995), without a volume number
- DOI: [`10.1002/qua.560560840`](https://doi.org/10.1002/qua.560560840)

<a id="slater-1929"></a>
### Slater — The Theory of Complex Spectra

- Authors: J. C. Slater
- Container: Physical Review 34 (10), 1293–1322 (1929, Crossref)
- DOI: [`10.1103/PhysRev.34.1293`](https://doi.org/10.1103/PhysRev.34.1293)

<a id="condon-1930"></a>
### Condon — The Theory of Complex Spectra

- Authors: E. U. Condon
- Container: Physical Review 36 (7), 1121–1133 (1930, Crossref)
- DOI: [`10.1103/PhysRev.36.1121`](https://doi.org/10.1103/PhysRev.36.1121)

<a id="lowdin-1955"></a>
### Löwdin — Quantum Theory of Many-Particle Systems. III. Extension of the Hartree-Fock Scheme to Include Degenerate Systems and Correlation Effects

- Authors: Per-Olov Löwdin
- Container: Physical Review 97 (6), 1509–1520 (1955, Crossref)
- DOI: [`10.1103/PhysRev.97.1509`](https://doi.org/10.1103/PhysRev.97.1509)

<a id="coleman-1963"></a>
### Coleman — Structure of Fermion Density Matrices

- Authors: A. J. Coleman
- Title: Structure of Fermion Density Matrices
- Container: Reviews of Modern Physics, 35 (3), 668–686, 1963
- DOI: [`10.1103/RevModPhys.35.668`](https://doi.org/10.1103/RevModPhys.35.668) (verified with the Crossref record, 2026-12-23)
- Copy consulted: see the [M8 source notes](../notes/rdm/m8-rdm-notes.md#sources-consulted) for the pages and equations read.
  The range above is that of the catalogue; in the printed copy the article continues on p. 687, with a note added in proof before a
  separate discussion begins.
- Relevance to MahoQC: N-representability, natural orbitals and normalizations (M8).

<a id="garrod-percus-1964"></a>
### Garrod and Percus — Reduction of the N-Particle Variational Problem

- Authors: Claude Garrod; Jerome K. Percus
- Title: Reduction of the N-Particle Variational Problem
- Container: Journal of Mathematical Physics, 5 (12), 1756–1776, 1964
- DOI: [`10.1063/1.1704098`](https://doi.org/10.1063/1.1704098) (verified with the Crossref record, 2026-12-23)
- Copy consulted: see the [M8 source notes](../notes/rdm/m8-rdm-notes.md#sources-consulted) for the pages and equations read.
- Relevance to MahoQC: The G and Q conditions (M8).

<a id="erdahl-1978"></a>
### Erdahl — Representability

- Authors: R. M. Erdahl
- Title: Representability
- Container: International Journal of Quantum Chemistry, 13 (6), 697–718, 1978
- DOI: [`10.1002/qua.560130603`](https://doi.org/10.1002/qua.560130603) (verified with the Crossref record, 2026-12-23)
- Copy consulted: see the [M8 source notes](../notes/rdm/m8-rdm-notes.md#sources-consulted) for the pages and equations read.
- Relevance to MahoQC: Three-index conditions (M8).

<a id="nakata-2001"></a>
### Nakata et al. (2001) — Variational calculations of fermion second-order reduced density matrices

- Authors: Maho Nakata; Hiroshi Nakatsuji; Masahiro Ehara; Mitsuhiro Fukuda; Kazuhide Nakata; Katsuki Fujisawa
- Title: Variational calculations of fermion second-order reduced density matrices by semidefinite programming algorithm
- Container: The Journal of Chemical Physics, 114 (19), 8282–8292, 2001
- DOI: [`10.1063/1.1360199`](https://doi.org/10.1063/1.1360199) (verified with the Crossref record, 2026-12-23)
- Copy consulted: see the [M8 source notes](../notes/rdm/m8-rdm-notes.md#sources-consulted) for the pages and equations read.
- Relevance to MahoQC: Linear form of the P, Q and G conditions (M8).

<a id="zhao-2004"></a>
### Zhao et al. (2004) — The reduced density matrix method and three-index representability conditions

- Authors: Zhengji Zhao; Bastiaan J. Braams; Mituhiro Fukuda; Michael L. Overton; Jerome K. Percus
- Title: The reduced density matrix method for electronic structure calculations and the role of three-index representability conditions
- Container: The Journal of Chemical Physics, 120 (5), 2095–2104, 2004
- DOI: [`10.1063/1.1636721`](https://doi.org/10.1063/1.1636721) (verified with the Crossref record, 2026-12-23)
- Copy consulted: see the [M8 source notes](../notes/rdm/m8-rdm-notes.md#sources-consulted) for the pages and equations read.
- Relevance to MahoQC: Explicit T1 and T2 conditions (M8).

<a id="nakata-2008"></a>
### Nakata et al. (2008) — Strong N-representability conditions

- Authors: Maho Nakata; Bastiaan J. Braams; Katsuki Fujisawa; Mituhiro Fukuda; Jerome K. Percus; Makoto Yamashita; Zhengji Zhao
- Title: Variational calculation of second-order reduced density matrices by strong N-representability conditions and an accurate semidefinite programming solver
- Container: The Journal of Chemical Physics, 128 (16), 164113, 2008
- DOI: [`10.1063/1.2911696`](https://doi.org/10.1063/1.2911696) (verified with the Crossref record, 2026-12-23)
- Copy consulted: see the [M8 source notes](../notes/rdm/m8-rdm-notes.md#sources-consulted) for the pages and equations read.
- Relevance to MahoQC: The T2' condition (M8).

<a id="coupled-cluster-sources"></a>
## Coupled cluster: sources consulted

<a id="purvis-bartlett-1982"></a>
### Purvis and Bartlett (1982)

- Authors: George D. Purvis III; Rodney J. Bartlett
- Title: A full coupled-cluster singles and doubles model: The inclusion of disconnected triples
- Container: The Journal of Chemical Physics, 76 (4), 1910–1918, 1982
- DOI: [`10.1063/1.443164`](https://doi.org/10.1063/1.443164) (verified with the Crossref record, 2026-12-24)
- Copy consulted: journal PDF supplied by the owner, page images, 2026-12-24; see the [M9 source notes](../notes/cc/m9-cc-notes.md#papers) for the pages read.
- Relevance to MahoQC: General spin-orbital CCSD: projected equations, energy and the diagonal step, (3)–(19) and Tables I–III; compared with the independent dressed form (M9).

<a id="raghavachari-1989"></a>
### Raghavachari et al. (1989)

- Authors: Krishnan Raghavachari; Gary W. Trucks; John A. Pople; Martin Head-Gordon
- Title: A fifth-order perturbation comparison of electron correlation theories
- Container: Chemical Physics Letters, 157 (6), 479–483, 1989
- DOI: [`10.1016/S0009-2614(89)87395-6`](https://doi.org/10.1016/S0009-2614%2889%2987395-6) (verified with the Crossref record, 2026-12-24)
- Copy consulted: journal PDF supplied by the owner, page images, 2026-12-24; see the [M9 source notes](../notes/cc/m9-cc-notes.md#papers) for the pages read.
- Relevance to MahoQC: CCSD(T) for a canonical Hartree–Fock reference: (14), the factor of the singles and the fifth-order content of Table 1; for comparison (M9).

<a id="watts-1993"></a>
### Watts, Gauss and Bartlett (1993)

- Authors: John D. Watts; Jürgen Gauss; Rodney J. Bartlett
- Title: Coupled-cluster methods with noniterative triple excitations for restricted open-shell Hartree–Fock and other general single determinant reference functions. Energies and analytical gradients
- Container: The Journal of Chemical Physics, 98 (11), 8718–8733, 1993
- DOI: [`10.1063/1.464480`](https://doi.org/10.1063/1.464480) (verified with the Crossref record, 2026-12-24)
- Copy consulted: journal PDF supplied by the owner, page images, 2026-12-24; see the [M9 source notes](../notes/cc/m9-cc-notes.md#papers) for the pages read; 8724–8726 again on 2026-12-27 for M10; 8721–8726, 8729 and 8730 on 2026-12-30 for [M11](../notes/cc/m11-cc-gradients-notes.md#triples-comparison), 8729–8731 on 2026-12-31 for its published values.
- Relevance to MahoQC: CCSD(T) for general determinants, Sections II–III.B, ROHF conditions (55), semicanonical orbitals (63); for comparison. Section V: the order of semicanonical step and freezing adopted for ROHF. CCSD and CCSD(T) energies of CH2, Table I, as published references (M9). Response equation for ROHF, (51)–(70), for comparison (M10). Derivative of the triples correction, (33)–(41), for comparison, and energies and geometries of HO2, table VI, p. 8730, as [published references](../verification/cc-gradients.md#part-f-published) (M11).

<a id="koch-1996"></a>
### Koch et al. (1996)

- Authors: Henrik Koch; Alfredo Sánchez de Merás; Trygve Helgaker; Ove Christiansen
- Title: The integral-direct coupled cluster singles and doubles model
- Container: The Journal of Chemical Physics, 104 (11), 4157–4165, 1996
- DOI: [`10.1063/1.471227`](https://doi.org/10.1063/1.471227) (verified with the Crossref record, 2026-12-24)
- Copy consulted: journal PDF supplied by the owner, page images, 2026-12-24; see the [M9 source notes](../notes/cc/m9-cc-notes.md#papers) for the pages read.
- Relevance to MahoQC: Closed-shell CCSD with integrals transformed by the singles, (9)–(32), and AO contractions, (35)–(45); for comparison (M9).

<a id="stanton-1991"></a>
### Stanton et al. (1991)

- Authors: John F. Stanton; Jürgen Gauss; John D. Watts; Rodney J. Bartlett
- Title: A direct product decomposition approach for symmetry exploitation in many-body methods. I. Energy calculations
- Container: The Journal of Chemical Physics, 94 (6), 4334–4345, 1991
- DOI: [`10.1063/1.460620`](https://doi.org/10.1063/1.460620) (verified with the Crossref record, 2026-12-24)
- Copy consulted: journal PDF supplied by the owner, page images, 2026-12-24; see the [M9 source notes](../notes/cc/m9-cc-notes.md#papers) for the pages read.
- Relevance to MahoQC: Factored spin-orbital CCSD equations, (1)–(13); for comparison (M9). The symmetry decomposition is background only.

<a id="scuseria-1988"></a>
### Scuseria, Janssen and Schaefer (1988)

- Authors: Gustavo E. Scuseria; Curtis L. Janssen; Henry F. Schaefer III
- Title: An efficient reformulation of the closed-shell coupled cluster single and double excitation (CCSD) equations
- Container: The Journal of Chemical Physics, 89 (12), 7382–7387, 1988
- DOI: [`10.1063/1.455269`](https://doi.org/10.1063/1.455269) (verified with the Crossref record, 2026-12-24)
- Copy consulted: journal PDF supplied by the owner, page images, 2026-12-24; see the [M9 source notes](../notes/cc/m9-cc-notes.md#papers) for the pages read.
- Relevance to MahoQC: Closed-shell CCSD in spatial orbitals, (4)–(6), (18)–(26) and Tables I–II; for comparison (M9).

<a id="rittby-1988"></a>
### Rittby and Bartlett (1988)

- Authors: Magnus Rittby; Rodney J. Bartlett
- Title: An open-shell spin-restricted coupled cluster method: application to ionization potentials in N₂ (as printed on p. 3033; an earlier version of this entry had "nitrogen")
- Container: The Journal of Physical Chemistry, 92 (11), 3033–3036, 1988
- DOI: [`10.1021/j100322a004`](https://doi.org/10.1021/j100322a004) (verified with the Crossref record, 2026-12-24)
- Copy consulted: journal PDF supplied by the owner, page images, 2026-12-24; see the [M9 source notes](../notes/cc/m9-cc-notes.md#papers) for the pages read.
- Relevance to MahoQC: CCSD with spin-orbital amplitudes on an ROHF determinant, (4)–(8): the ROHF-CCSD method of M9 for a fixed determinant and correlated space.

<a id="scuseria-1986"></a>
### Scuseria, Lee and Schaefer (1986)

- Authors: Gustavo E. Scuseria; Timothy J. Lee; Henry F. Schaefer III
- Title: Accelerating the convergence of the coupled-cluster approach. The use of the DIIS method (subtitle as printed; not in the Crossref record)
- Container: Chemical Physics Letters, 130 (3), 236–239, 1986
- DOI: [`10.1016/0009-2614(86)80461-4`](https://doi.org/10.1016/0009-2614%2886%2980461-4) (verified with the Crossref record, 2026-12-24)
- Copy consulted: journal PDF supplied by the owner, page images, 2026-12-24; see the [M9 source notes](../notes/cc/m9-cc-notes.md#papers) for the pages read.
- Relevance to MahoQC: DIIS for CCSD with one vector of singles and doubles, Section 2 (M9).

<a id="rendell-1991"></a>
### Rendell, Lee and Komornicki (1991)

- Authors: Alistair P. Rendell; Timothy J. Lee; Andrew Komornicki
- Title: A parallel vectorized implementation of triple excitations in CCSD(T): application to the binding energies of the AlH3, AlH2F, AlHF2 and AlF3 dimers
- Container: Chemical Physics Letters, 178 (5–6), 462–470, 1991
- DOI: [`10.1016/0009-2614(91)87003-T`](https://doi.org/10.1016/0009-2614%2891%2987003-T) (verified with the Crossref record, 2026-12-24)
- Copy consulted: journal PDF supplied by the owner, page images, 2026-12-24; see the [M9 source notes](../notes/cc/m9-cc-notes.md#papers) for the pages read.
- Relevance to MahoQC: Closed-shell triples energy for canonical RHF, (3)–(10) and (13)–(18), as published equations; for comparison (M9).

<a id="lee-taylor-1989"></a>
### Lee and Taylor (1989)

- Authors: Timothy J. Lee; Peter R. Taylor
- Title: A diagnostic for determining the quality of single-reference electron correlation methods
- Container: International Journal of Quantum Chemistry, 36 (S23), 199–207, 1989 (the page itself prints the series Quantum Chemistry Symposium 23, not the volume 36; year as printed; the Crossref record gives the online date 2009)
- DOI: [`10.1002/qua.560360824`](https://doi.org/10.1002/qua.560360824) (verified with the Crossref record, 2026-12-24)
- Copy consulted: journal PDF supplied by the owner, page images, 2026-12-24; see the [M9 source notes](../notes/cc/m9-cc-notes.md#papers) for the pages read.
- Relevance to MahoQC: Definition (1) and empirical use of the $T_1$ diagnostic of closed-shell CCSD (M9).

<a id="jayatilaka-1993"></a>
### Jayatilaka and Lee (1993)

- Authors: Dylan Jayatilaka; Timothy J. Lee
- Title: Open-shell coupled-cluster theory
- Container: The Journal of Chemical Physics, 98 (12), 9734–9747, 1993
- DOI: [`10.1063/1.464352`](https://doi.org/10.1063/1.464352) (verified with the Crossref record, 2026-12-24)
- Copy consulted: journal PDF supplied by the owner, page images, 2026-12-24; see the [M9 source notes](../notes/cc/m9-cc-notes.md#papers) for the pages read.
- Relevance to MahoQC: Open-shell diagnostic (50), (51) of a different open-shell theory; read to delimit the diagnostic of M9, not used.

<a id="bauschlicher-taylor-1986"></a>
### Bauschlicher and Taylor (1986)

- Authors: Charles W. Bauschlicher, Jr.; Peter R. Taylor
- Title: A full CI treatment of the ${}^1A_1$–${}^3B_1$ separation in methylene
- Container: The Journal of Chemical Physics, 85 (11), 6510–6512, 1986
- DOI: [`10.1063/1.451431`](https://doi.org/10.1063/1.451431) (verified with the Crossref record, 2026-12-24)
- Copy consulted: journal PDF supplied by the owner, page images, 2026-12-24; see the [M9 source notes](../notes/cc/m9-cc-notes.md#papers) for the pages read.
- Relevance to MahoQC: Basis, geometries, SCF and full CI energies of CH2, Tables I–II, for the published comparison of M9.

<a id="m10-references"></a>
## ROHF second-order energy (M10, part A0)

The [comparison](../notes/mp2/m10-mp2-gradients-notes.md#rohf-comparison) is in the notes. The papers on gradients are [below](#m10-gradient-references).

<a id="lauderdale-1991"></a>
### Lauderdale et al. (1991)

- Authors: Walter J. Lauderdale; John F. Stanton; Jürgen Gauss; John D. Watts; Rodney J. Bartlett
- Title: Many-body perturbation theory with a restricted open-shell Hartree–Fock reference
- Container: Chemical Physics Letters, 187 (1–2), 21–28, 1991
- DOI: [`10.1016/0009-2614(91)90478-r`](https://doi.org/10.1016/0009-2614%2891%2990478-r) (authors, title, journal, volume, issue, pages and year compared with the Crossref record by an AI agent, 2026-12-26)
- Copy consulted: journal PDF supplied by the owner, page images, 2026-12-26; pages read: 21–23.
- Relevance to MahoQC: definition of the ROHF second-order energy, (7) and (8).

<a id="lauderdale-1992"></a>
### Lauderdale et al. (1992)

- Authors: Walter J. Lauderdale; John F. Stanton; Jürgen Gauss; John D. Watts; Rodney J. Bartlett
- Title: Restricted open-shell Hartree–Fock-based many-body perturbation theory: Theory and application of energy and gradient calculations
- Container: The Journal of Chemical Physics, 97 (9), 6606–6620, 1992
- DOI: [`10.1063/1.463664`](https://doi.org/10.1063/1.463664) (authors, title, journal, volume, issue, pages and year compared with the Crossref record by an AI agent, 2026-12-26)
- Copy consulted: journal PDF supplied by the owner, page images, 2026-12-26; pages read: 6606–6610, 6616, 6617; for the gradient 6610–6612 on 2026-12-27.
- Relevance to MahoQC: the same with components, (14), (15), (20), (21); published energy of Li3, table XII, and its harmonic frequencies, table XIV, for context only; response equation of the gradient, (35)–(44).

<a id="knowles-1991"></a>
### Knowles et al. (1991)

- Authors: Peter J. Knowles; Jamie S. Andrews; Roger D. Amos; Nicholas C. Handy; John A. Pople
- Title: Restricted Møller–Plesset theory for open-shell molecules
- Container: Chemical Physics Letters, 186 (2–3), 130–136, 1991
- DOI: [`10.1016/s0009-2614(91)85118-g`](https://doi.org/10.1016/s0009-2614%2891%2985118-g) (authors, title, journal, volume, issue, pages and year compared with the Crossref record by an AI agent, 2026-12-26)
- Copy consulted: journal PDF supplied by the owner, page images, 2026-12-26; pages read: 130–135.
- Relevance to MahoQC: semicanonical spin orbitals and RMP2, (6)–(16); published energies of NH2, tables 1–3.

<a id="amos-1991"></a>
### Amos et al. (1991)

- Authors: Roger D. Amos; Jamie S. Andrews; Nicholas C. Handy; Peter J. Knowles
- Title: Open-shell Møller–Plesset perturbation theory
- Container: Chemical Physics Letters, 185 (3–4), 256–264, 1991
- DOI: [`10.1016/s0009-2614(91)85057-4`](https://doi.org/10.1016/s0009-2614%2891%2985057-4) (authors, title, journal, volume, issue, pages and year compared with the Crossref record by an AI agent, 2026-12-26)
- Copy consulted: journal PDF supplied by the owner, page images, 2026-12-26; pages read: 259, 260, 263.
- Relevance to MahoQC: ROMP2, another zeroth-order operator; for the distinction only.

<a id="gauss-1992"></a>
### Gauss, Stanton and Bartlett (1992)

- Authors: Jürgen Gauss; John F. Stanton; Rodney J. Bartlett
- Title: Analytic ROHF–MBPT(2) second derivatives (Crossref; the article prints the abbreviations in full)
- Container: The Journal of Chemical Physics, 97 (10), 7825–7828, 1992
- DOI: [`10.1063/1.463452`](https://doi.org/10.1063/1.463452) (authors, title, journal, volume, issue, pages and year compared with the Crossref record by an AI agent, 2026-12-26)
- Copy consulted: journal PDF supplied by the owner, page images, 2026-12-26; pages read: 7825.
- Relevance to MahoQC: the second-order equations in any orbitals of the spaces, (1)–(3).

<a id="m10-gradient-references"></a>
## MP2 gradients (M10)

The [comparison](../notes/mp2/m10-mp2-gradients-notes.md#gradient-comparison) is in the notes, in order of year; that of the ROHF gradient is [apart](../notes/mp2/m10-mp2-gradients-notes.md#rohf-gradient-comparison).

<a id="gerratt-mills-1968"></a>
### Gerratt and Mills (1968)

- Authors: J. Gerratt; I. M. Mills
- Title: Force Constants and Dipole-Moment Derivatives of Molecules from Perturbed Hartree–Fock Calculations. I
- Container: The Journal of Chemical Physics, 49 (4), 1719–1729, 1968
- DOI: [`10.1063/1.1670299`](https://doi.org/10.1063/1.1670299) (authors, title, journal, volume, issue, pages and year compared with the Crossref record by an AI agent, 2026-12-26)
- Copy consulted: journal PDF supplied by the owner, page images, 2026-12-26; pages read: 1725, 1726.
- Relevance to MahoQC: perturbed Hartree–Fock equations with moving basis functions, (31)–(49).

<a id="paige-saunders-1975"></a>
### Paige and Saunders (1975)

- Authors: C. C. Paige; M. A. Saunders
- Title: Solution of Sparse Indefinite Systems of Linear Equations
- Container: SIAM Journal on Numerical Analysis, 12 (4), 617–629, 1975
- DOI: [`10.1137/0712047`](https://doi.org/10.1137/0712047) (authors, title, journal, volume, issue, pages and year compared with the Crossref record by an AI agent, 2026-12-26)
- Copy consulted: journal PDF supplied by the owner, page images, 2026-12-26; pages read: 618–626, 628.
- Relevance to MahoQC: minimum residuals from the Lanczos recursion, for the linear solver.

<a id="pople-1979"></a>
### Pople et al. (1979)

- Authors: J. A. Pople; R. Krishnan; H. B. Schlegel; J. S. Binkley
- Title: Derivative studies in Hartree–Fock and Møller–Plesset theories
- Container: International Journal of Quantum Chemistry: Quantum Chemistry Symposium 13, 225–241, 1979 (as printed)
- DOI: [`10.1002/qua.560160825`](https://doi.org/10.1002/qua.560160825) (authors, title, journal, volume, issue, pages and year compared with the Crossref record by an AI agent, 2026-12-26; the record files the symposium as volume 16, issue S13, with the date of the online edition)
- Copy consulted: journal PDF supplied by the owner, page images, 2026-12-26; pages read: 230, 232–235.
- Relevance to MahoQC: first gradient of the MP2 energy, spin orbitals, (24)–(27), (36)–(64).

<a id="handy-schaefer-1984"></a>
### Handy and Schaefer (1984)

- Authors: Nicholas C. Handy; Henry F. Schaefer III
- Title: On the evaluation of analytic energy derivatives for correlated wave functions
- Container: The Journal of Chemical Physics, 81 (11), 5031–5033, 1984
- DOI: [`10.1063/1.447489`](https://doi.org/10.1063/1.447489) (authors, title, journal, volume, issue, pages and year compared with the Crossref record by an AI agent, 2026-12-26)
- Copy consulted: journal PDF supplied by the owner, page images, 2026-12-26; pages read: 5031–5033.
- Relevance to MahoQC: one linear equation in place of one for each coordinate, (1)–(10), (22)–(24).

<a id="handy-1985"></a>
### Handy et al. (1985)

- Authors: N. C. Handy; R. D. Amos; J. F. Gaw; J. E. Rice; E. D. Simandiras
- Title: The elimination of singularities in derivative calculations
- Container: Chemical Physics Letters, 120 (2), 151–158, 1985
- DOI: [`10.1016/0009-2614(85)87031-7`](https://doi.org/10.1016/0009-2614%2885%2987031-7) (authors, title, journal, volume, issue, pages and year compared with the Crossref record by an AI agent, 2026-12-26)
- Copy consulted: journal PDF supplied by the owner, page images, 2026-12-26; pages read: 152–154.
- Relevance to MahoQC: rotations inside the occupied and the virtual space need no response if no orbital is frozen (pp. 153, 154); closed-shell gradient, (1)–(21).

<a id="rice-amos-1985"></a>
### Rice and Amos (1985)

- Authors: Julia E. Rice; Roger D. Amos (initials in the article and in the Crossref record; full names from [Rice et al. (1986)](#rice-1986))
- Title: On the efficient evaluation of analytic energy gradients
- Container: Chemical Physics Letters, 122 (6), 585–590, 1985
- DOI: [`10.1016/0009-2614(85)87275-4`](https://doi.org/10.1016/0009-2614%2885%2987275-4) (authors, title, journal, volume, issue, pages and year compared with the Crossref record by an AI agent, 2026-12-27)
- Copy consulted: journal PDF supplied by the owner, page images, 2026-12-27; pages read: 585 (title), 586–588; 586, 587 again for part D of M10.
- Relevance to MahoQC: densities are carried to basis functions before the contraction with derivative integrals, (1)–(11).

<a id="rice-1986"></a>
### Rice et al. (1986)

- Authors: Julia E. Rice; Roger D. Amos; Nicholas C. Handy; Timothy J. Lee; Henry F. Schaefer III
- Title: The analytic configuration interaction gradient method: Application to the cyclic and open isomers of the S3 molecule
- Container: The Journal of Chemical Physics, 85 (2), 963–968, 1986
- DOI: [`10.1063/1.451253`](https://doi.org/10.1063/1.451253) (authors, title, journal, volume, issue, pages and year compared with the Crossref record by an AI agent, 2026-12-26)
- Copy consulted: journal PDF supplied by the owner, page images, 2026-12-26; pages read: 964, 965.
- Relevance to MahoQC: frozen orbitals in energy derivatives, (2.4)–(2.28).

<a id="salter-1987"></a>
### Salter et al. (1987)

- Authors: E. A. Salter; Gary W. Trucks; George Fitzgerald; Rodney J. Bartlett
- Title: Theory and application of MBPT(3) gradients: The density approach
- Container: Chemical Physics Letters, 141 (1–2), 61–70, 1987
- DOI: [`10.1016/0009-2614(87)80093-3`](https://doi.org/10.1016/0009-2614%2887%2980093-3) (authors, title, journal, volume, issue, pages and year compared with the Crossref record by an AI agent, 2026-12-26)
- Copy consulted: journal PDF supplied by the owner, page images, 2026-12-26; pages read: 62, 63, 66; 62 again on 2026-12-27.
- Relevance to MahoQC: density with orbital response in second order, (1)–(7), (11).

<a id="simandiras-1987"></a>
### Simandiras, Amos and Handy (1987)

- Authors: E. D. Simandiras; R. D. Amos; N. C. Handy
- Title: The analytic evaluation of second-order Møller–Plesset (MP2) dipole moment derivatives
- Container: Chemical Physics, 114 (1), 9–20, 1987
- DOI: [`10.1016/0301-0104(87)80015-0`](https://doi.org/10.1016/0301-0104%2887%2980015-0) (authors, title, journal, volume, issue, pages and year compared with the Crossref record by an AI agent, 2026-12-26)
- Copy consulted: journal PDF supplied by the owner, page images, 2026-12-26; pages read: 10, 11.
- Relevance to MahoQC: closed-shell gradient, (1)–(10); derivative and average value of a property, (11)–(15).

<a id="trucks-1988"></a>
### Trucks et al. (1988)

- Authors: Gary W. Trucks; E. A. Salter; Carlos Sosa; Rodney J. Bartlett
- Title: Theory and implementation of the MBPT density matrix. An application to one-electron properties
- Container: Chemical Physics Letters, 147 (4), 359–366, 1988
- DOI: [`10.1016/0009-2614(88)80249-5`](https://doi.org/10.1016/0009-2614%2888%2980249-5) (authors, title, journal, volume, issue, pages and year compared with the Crossref record by an AI agent, 2026-12-26)
- Copy consulted: journal PDF supplied by the owner, page images, 2026-12-26; pages read: 361, 362; 360, 361 on 2026-12-27.
- Relevance to MahoQC: response density for one-electron properties, (6)–(11); density matrix as energy derivative against average value, p. 360.

<a id="jorgensen-helgaker-1988"></a>
### Jørgensen and Helgaker (1988)

- Authors: Poul Jørgensen; Trygve Helgaker
- Title: Møller–Plesset energy derivatives
- Container: The Journal of Chemical Physics, 89 (3), 1560–1570, 1988
- DOI: [`10.1063/1.455152`](https://doi.org/10.1063/1.455152) (authors, title, journal, volume, issue, pages and year compared with the Crossref record by an AI agent, 2026-12-26)
- Copy consulted: journal PDF supplied by the owner, page images, 2026-12-26; pages read: 1564, 1565.
- Relevance to MahoQC: Lagrangian of the MP2 energy with all canonical conditions, (54)–(74).

<a id="helgaker-jorgensen-1989"></a>
### Helgaker and Jørgensen (1989)

- Authors: Trygve Helgaker; Poul Jørgensen
- Title: Configuration-interaction energy derivatives in a fully variational formulation
- Container: Theoretica Chimica Acta, 75 (2), 111–127, 1989
- DOI: [`10.1007/bf00527713`](https://doi.org/10.1007/bf00527713) (authors, title, journal, volume, issue, pages and year compared with the Crossref record by an AI agent, 2026-12-26)
- Copy consulted: journal PDF supplied by the owner, page images, 2026-12-26; pages read: 114–117, 115 again on 2026-12-27.
- Relevance to MahoQC: Lagrangian with multipliers for orbital conditions, (12)–(34); order of the error of its value, p. 115.

<a id="koch-1990"></a>
### Koch et al. (1990)

- Authors: Henrik Koch; Hans Jørgen Aa. Jensen; Poul Jørgensen; Trygve Helgaker; Gustavo E. Scuseria; Henry F. Schaefer III
- Title: Coupled cluster energy derivatives. Analytic Hessian for the closed-shell coupled cluster singles and doubles wave function: Theory and applications
- Container: The Journal of Chemical Physics, 92 (8), 4924–4940, 1990
- DOI: [`10.1063/1.457710`](https://doi.org/10.1063/1.457710) (authors, title, journal, volume, issue, pages and year compared with the Crossref record by an AI agent, 2026-12-26)
- Copy consulted: journal PDF supplied by the owner, page images, 2026-12-26; pages read: 4926; for M11 also 4928, 4930–4932, 4934 on 2026-12-26 and 2026-12-30; reference 32 on p. 4940 on 2027-01-01.
- Relevance to MahoQC: frozen–active Fock block as a condition with multipliers, (24)–(28); Jacobian and multipliers of CCSD, (71)–(114), for comparison (M11).

<a id="frisch-1990"></a>
### Frisch, Head-Gordon and Pople (1990)

- Authors: Michael J. Frisch; Martin Head-Gordon; John A. Pople
- Title: A direct MP2 gradient method
- Container: Chemical Physics Letters, 166 (3), 275–280, 1990
- DOI: [`10.1016/0009-2614(90)80029-d`](https://doi.org/10.1016/0009-2614%2890%2980029-d) (authors, title, journal, volume, issue, pages and year compared with the Crossref record by an AI agent, 2026-12-26)
- Copy consulted: journal PDF supplied by the owner, page images, 2026-12-26; pages read: 276, 277, again on 2026-12-27.
- Relevance to MahoQC: compact MP2 gradient, (1)–(17); separable and nonseparable weights, (5)–(7).

<a id="gauss-1991"></a>
### Gauss et al. (1991)

- Authors: Jürgen Gauss; Walter J. Lauderdale; John F. Stanton; John D. Watts; Rodney J. Bartlett
- Title: Analytic energy gradients for open-shell coupled-cluster singles and doubles (CCSD) calculations using restricted open-shell Hartree–Fock (ROHF) reference functions
- Container: Chemical Physics Letters, 182 (3–4), 207–215, 1991
- DOI: [`10.1016/0009-2614(91)80203-a`](https://doi.org/10.1016/0009-2614%2891%2980203-a) (authors, title, journal, volume, issue, pages and year compared with the Crossref record by an AI agent, 2026-12-27)
- Copy consulted: journal PDF supplied by the owner, page images, 2026-12-27; pages read: 207 (title), 209–211; 210 and 211 again on 2026-12-30 for M11.
- Relevance to MahoQC: response equation and energy-weighted density for an ROHF determinant, (1)–(17); one-particle density of CCSD, (3)–(5), for comparison (M11).

<a id="m11-references"></a>
## CCSD and CCSD(T) gradients (M11)

The [comparison](../notes/cc/m11-cc-gradients-notes.md#comparison) is in the notes, which also say by whom the pages were read; the pages of the second reading are in its [record](../verification/cc-gradients.md#source-fidelity). [Koch et al. (1990)](#koch-1990), [Gauss et al. (1991)](#gauss-1991), [Watts, Gauss and Bartlett (1993)](#watts-1993) and [Helgaker, Jørgensen and Olsen (2000)](#helgaker-jorgensen-olsen-mest) are listed elsewhere. Metadata: authors, title, journal, volume, first page, year and, where it is printed, DOI on the first page of the copy, last page on its last page, compared by an AI agent on 2026-12-30.

<a id="scheiner-1987"></a>
### Scheiner et al. (1987)

- Authors: Andrew C. Scheiner; Gustavo E. Scuseria; Julia E. Rice; Timothy J. Lee; Henry F. Schaefer III
- Title: Analytic evaluation of energy gradients for the single and double excitation coupled cluster (CCSD) wave function: Theory and application
- Container: The Journal of Chemical Physics, 87 (9), 5361–5373, 1987
- DOI: [`10.1063/1.453655`](https://doi.org/10.1063/1.453655) (checked with the Crossref record by an AI agent, 2026-12-24)
- Copy consulted: journal PDF supplied by the owner, page images; pages read: 5369–5372.
- Relevance to MahoQC: closed-shell multipliers and densities of CCSD, (A1)–(A40), for comparison.

<a id="salter-1989"></a>
### Salter, Trucks and Bartlett (1989)

- Authors: E. A. Salter; Gary W. Trucks; Rodney J. Bartlett
- Title: Analytic energy derivatives in many-body methods. I. First derivatives
- Container: The Journal of Chemical Physics, 90 (3), 1752–1766, 1989
- DOI: [`10.1063/1.456069`](https://doi.org/10.1063/1.456069) (checked with the Crossref record by an AI agent, 2026-12-24)
- Copy consulted: journal PDF supplied by the owner, page images; pages read: 1757, 1761, 1762.
- Relevance to MahoQC: spin-orbital multipliers and densities, (17), (18), tables I and II, for comparison.

<a id="gauss-stanton-bartlett-1991"></a>
### Gauss, Stanton and Bartlett (1991)

- Authors: Jürgen Gauss; John F. Stanton; Rodney J. Bartlett
- Title: Coupled-cluster open-shell analytic gradients: Implementation of the direct product decomposition approach in energy gradient calculations
- Container: The Journal of Chemical Physics, 95 (4), 2623–2638, 1991
- DOI: [`10.1063/1.460915`](https://doi.org/10.1063/1.460915) (checked with the Crossref record by an AI agent, 2026-12-24)
- Copy consulted: journal PDF supplied by the owner, page images; pages read: 2625–2628.
- Relevance to MahoQC: spin-orbital multipliers, densities and gradient of CCSD, (2)–(56), for comparison.

<a id="rendell-lee-1991"></a>
### Rendell and Lee (1991)

- Authors: Alistair P. Rendell; Timothy J. Lee
- Title: An efficient formulation and implementation of the analytic energy gradient method to the single and double excitation coupled-cluster wave function: Application to Cl₂O₂
- Container: The Journal of Chemical Physics, 94 (9), 6219–6228, 1991
- DOI: [`10.1063/1.460410`](https://doi.org/10.1063/1.460410) (checked with the Crossref record by an AI agent, 2026-12-24)
- Copy consulted: journal PDF supplied by the owner, page images; pages read: 6221–6224.
- Relevance to MahoQC: closed-shell multipliers and densities of CCSD, (14)–(80), for comparison.

<a id="halkier-1997"></a>
### Halkier et al. (1997)

- Authors: Asger Halkier; Henrik Koch; Ove Christiansen; Poul Jørgensen; Trygve Helgaker
- Title: First-order one-electron properties in the integral-direct coupled cluster singles and doubles model
- Container: The Journal of Chemical Physics, 107 (3), 849–866, 1997
- DOI: [`10.1063/1.474384`](https://doi.org/10.1063/1.474384) (checked with the Crossref record by an AI agent, 2026-12-26)
- Copy consulted: journal PDF supplied by the owner, page images; pages read: 865.
- Relevance to MahoQC: closed-shell multiplier equations with dressed integrals, (A1)–(A21), for comparison.

<a id="hald-2003"></a>
### Hald et al. (2003)

- Authors: Kasper Hald; Asger Halkier; Poul Jørgensen; Sonia Coriani; Christof Hättig; Trygve Helgaker
- Title: A Lagrangian, integral-density direct formulation and implementation of the analytic CCSD and CCSD(T) gradients
- Container: The Journal of Chemical Physics, 118 (7), 2985–2998, 2003
- DOI: [`10.1063/1.1531106`](https://doi.org/10.1063/1.1531106) (checked with the Crossref record by an AI agent, 2026-12-24)
- Copy consulted: journal PDF supplied by the owner, page images, a version marked "publisher error corrected 30 April 2003" on p. 2985; pages read: 2986–2998.
- Publisher's note: The Journal of Chemical Physics, 118, 11335, 2003, DOI `10.1063/1.1580103`, as named on the first page of the copy. **Not at hand and not read**; the DOI was not checked with the registry.
- Relevance to MahoQC: densities and triples with dressed integrals, (10)–(80), tables I–VI, for comparison.

<a id="watts-1992"></a>
### Watts, Gauss and Bartlett (1992)

- Authors: John D. Watts; Jürgen Gauss; Rodney J. Bartlett
- Title: Open-shell analytical energy gradients for triple excitation many-body, coupled-cluster methods: MBPT(4), CCSD+T(CCSD), CCSD(T), and QCISD(T)
- Container: Chemical Physics Letters, 200 (1–2), 1–7, 1992
- DOI: [`10.1016/0009-2614(92)87036-O`](https://doi.org/10.1016/0009-2614%2892%2987036-O) (checked with the Crossref record by an AI agent, 2026-12-24)
- Copy consulted: journal PDF supplied by the owner, page images; pages read: 2–5; 4, 5 and 7 on 2026-12-31 for the published values.
- Relevance to MahoQC: derivative of the triples correction for UHF, (2)–(27), for comparison; basis set of HO2, p. 5, and its UHF energy and geometry, table 1, as [published references](../verification/cc-gradients.md#part-f-published) (M11).

<a id="scuseria-1991"></a>
### Scuseria (1991)

- Author: Gustavo E. Scuseria
- Title: Analytic evaluation of energy gradients for the singles and doubles coupled cluster method including perturbative triple excitations: Theory and applications to FOOF and Cr₂
- Container: The Journal of Chemical Physics, 94 (1), 442–447, 1991
- DOI: [`10.1063/1.460359`](https://doi.org/10.1063/1.460359) (checked with the Crossref record by an AI agent, 2026-12-24)
- Copy consulted: journal PDF supplied by the owner, page images; pages read: 443.
- Relevance to MahoQC: closed-shell derivative of the triples correction with full density blocks, (2)–(19), for comparison.

<a id="lee-rendell-1991"></a>
### Lee and Rendell (1991)

- Authors: Timothy J. Lee; Alistair P. Rendell
- Title: Analytic gradients for coupled-cluster energies that include noniterative connected triple excitations: Application to cis- and trans-HONO
- Container: The Journal of Chemical Physics, 94 (9), 6229–6236, 1991
- DOI: [`10.1063/1.460411`](https://doi.org/10.1063/1.460411) (checked with the Crossref record by an AI agent, 2026-12-26)
- Copy consulted: journal PDF supplied by the owner, page images; pages read: 6230–6232.
- Relevance to MahoQC: closed-shell derivative of the triples correction, (6)–(36), and the route with quotients of level differences, for comparison; not used.

<a id="dunning-1970"></a>
### Dunning (1970)

- Author: Thom H. Dunning, Jr.
- Title: Gaussian Basis Functions for Use in Molecular Calculations. I. Contraction of (9s5p) Atomic Basis Sets for the First-Row Atoms
- Container: The Journal of Chemical Physics, 53 (7), 2823–2833, 1970
- DOI: [`10.1063/1.1674408`](https://doi.org/10.1063/1.1674408) (checked with the Crossref record by an AI agent, 2026-12-26)
- Copy consulted: journal PDF supplied by the owner, page images; pages read: 2823, 2831, 2833; 2825, 2826, 2830 and 2831 on 2026-12-31 for the data.
- Relevance to MahoQC: s and p functions of the published HO2 calculation, tables IV.A and VI.A, p. 2831, taken as a [test input](../../tools/reference/ho2-basis.json) with its [provenance record](../../tools/reference/ho2-basis.provenance.json) (M11); not offered to users. Energy of water, table II, p. 2826, as a check of the typing.

<a id="m23-references"></a>
## Larger basis sets and faster Hartree–Fock (M23)

By whom the pages were read and what was compared is in the [notes](../notes/scf/m23-larger-bases-notes.md#sources). Metadata: authors, title, journal, volume, issue, pages and year on the first and last page of the copies, compared by an AI agent on 2027-01-02. [Dunning (1989)](#dunning-1989) and [Head-Gordon and Pople (1988)](#head-gordon-pople-1988) are listed elsewhere.

<a id="whitten-1973"></a>
### Whitten (1973)

- Author: J. L. Whitten
- Title: Coulombic potential energy integrals and approximations
- Container: The Journal of Chemical Physics, 58 (10), 4496–4501, 1973
- DOI: [`10.1063/1.1679012`](https://doi.org/10.1063/1.1679012) (checked with the Crossref record by an AI agent; printed on the cover page of the copy)
- Copy consulted: journal PDF supplied by the owner, page images; pages read: 4496, 4497.
- Relevance to MahoQC: positive repulsion of a distribution with itself and the inequality that follows, for the screening of a later part.

<a id="almlof-faegri-korsell-1982"></a>
### Almlöf, Faegri and Korsell (1982)

- Authors: J. Almlöf; K. Faegri, Jr.; K. Korsell
- Title: Principles for a Direct SCF Approach to LCAO–MO Ab-Initio Calculations
- Container: Journal of Computational Chemistry, 3 (3), 385–399, 1982
- DOI: [`10.1002/jcc.540030314`](https://doi.org/10.1002/jcc.540030314) (checked with the Crossref record by an AI agent, 2027-01-01; not printed on the pages seen)
- Copy consulted: journal PDF supplied by the owner, page images; pages read: 385–396, 398, 399, p. 396 in part only.
- Relevance to MahoQC: start from a sum of atomic density matrices, p. 391; additions of one integral to the Fock matrix, (4), (5), p. 388. [Entries](misprints.md#almlof1982) in the list of misprints.

<a id="haser-ahlrichs-1989"></a>
### Häser and Ahlrichs (1989)

- Authors: Marco Häser; Reinhart Ahlrichs
- Title: Improvements on the Direct SCF Method
- Container: Journal of Computational Chemistry, 10 (1), 104–111, 1989
- DOI: [`10.1002/jcc.540100111`](https://doi.org/10.1002/jcc.540100111) (checked with the Crossref record by an AI agent, 2027-01-01; not printed on the pages seen)
- Copy consulted: journal PDF supplied by the owner, page images; pages read: 104–111.
- Relevance to MahoQC: bounds of integrals and differences of densities, for the screening of a later part. [Entry](misprints.md#haser1989) in the list of misprints.

<a id="kendall-dunning-harrison-1992"></a>
### Kendall, Dunning and Harrison (1992)

- Authors: Rick A. Kendall; Thom H. Dunning, Jr.; Robert J. Harrison
- Title: Electron affinities of the first-row atoms revisited. Systematic basis sets and wave functions
- Container: The Journal of Chemical Physics, 96 (9), 6796–6806, 1992
- DOI: [`10.1063/1.462569`](https://doi.org/10.1063/1.462569) (checked with the Crossref record by an AI agent, 2027-01-01; printed on the cover page of the copy)
- Copy consulted: journal PDF supplied by the owner, page images; pages read: 6797, 6798.
- Relevance to MahoQC: diffuse functions of the augmented correlation-consistent sets. [Entry](misprints.md#kendall1992) in the list of misprints.

<a id="gill-johnson-pople-1994"></a>
### Gill, Johnson and Pople (1994)

- Authors: Peter M. W. Gill; Benny G. Johnson; John A. Pople
- Title: A simple yet powerful upper bound for Coulomb integrals
- Container: Chemical Physics Letters, 217 (1–2), 65–68, 1994
- DOI: [`10.1016/0009-2614(93)e1340-m`](https://doi.org/10.1016/0009-2614%2893%29e1340-m) (checked with the Crossref record by an AI agent, 2027-01-01; the code of the publisher on p. 65 agrees)
- Copy consulted: journal PDF supplied by the owner, page images; pages read: 65–68.
- Relevance to MahoQC: another bound of integrals, for the screening of a later part. [Entry](misprints.md#gill1994) in the list of misprints.

<a id="yanai-2004"></a>
### Yanai et al. (2004)

- Authors: Takeshi Yanai; George I. Fann; Zhenting Gan; Robert J. Harrison; Gregory Beylkin
- Title: Multiresolution quantum chemistry in multiwavelet bases: Hartree–Fock exchange
- Container: The Journal of Chemical Physics, 121 (14), 6680–6688, 2004
- DOI: [`10.1063/1.1790931`](https://doi.org/10.1063/1.1790931) (checked with the Crossref record by an AI agent, 2027-01-01; printed on p. 6680)
- Copy consulted: journal PDF supplied by the owner, page images; pages read: 6684–6686, 6688.
- Relevance to MahoQC: Hartree–Fock energies of diatomic molecules and of benzene, tables II to IV, as published values for a later part. [Entries](misprints.md#yanai2004) in the list of misprints.

<a id="van-lenthe-2006"></a>
### Van Lenthe et al. (2006)

- Authors: J. H. van Lenthe; R. Zwaans; H. J. J. van Dam; M. F. Guest
- Title: Starting SCF Calculations by Superposition of Atomic Densities
- Container: Journal of Computational Chemistry, 27 (8), 926–932, 2006
- DOI: [`10.1002/jcc.20393`](https://doi.org/10.1002/jcc.20393) (checked with the Crossref record by an AI agent, 2027-01-01; printed on p. 926)
- Copy consulted: journal PDF supplied by the owner, page images; pages read: 926–932.
- Relevance to MahoQC: start from atomic densities for closed and open shells, pp. 927–930. [Entries](misprints.md#van-lenthe2006) in the list of misprints.

<a id="misprint-references"></a>
## Papers read for the list of misprints

Read only for [`misprints.md`](misprints.md); no part of MahoQC rests on them so far. Authors, title, journal, volume, first page and year compared with the copies by an AI agent on 2027-01-01.

<a id="lee-kucharski-bartlett-1984"></a>
### Lee, Kucharski and Bartlett (1984)

- Authors: Yoon S. Lee; Stanislaw A. Kucharski; Rodney J. Bartlett
- Title: A coupled cluster approach with triple excitations
- Container: The Journal of Chemical Physics, 81 (12), 5906–5912, 1984
- DOI: [`10.1063/1.447591`](https://doi.org/10.1063/1.447591) (checked with the Crossref record by an AI agent, 2026-12-27; printed on the cover page of the copy)
- Erratum: The Journal of Chemical Physics, 82 (12), 5761, 1985, DOI [`10.1063/1.448990`](https://doi.org/10.1063/1.448990) (checked in the same way); read.
- Copy consulted: journal PDF supplied by the owner, page images, 2027-01-01; pages read: 5909.
- Relevance to MahoQC: triples equations of CCSDT, table I; corrected by the erratum.

<a id="noga-bartlett-1987"></a>
### Noga and Bartlett (1987)

- Authors: Jozef Noga; Rodney J. Bartlett
- Title: The full CCSDT model for molecular electronic structure
- Container: The Journal of Chemical Physics, 86 (12), 7041–7050, 1987
- DOI: [`10.1063/1.452353`](https://doi.org/10.1063/1.452353) (checked with the Crossref record by an AI agent, 2026-12-27; printed on the cover page of the copy)
- Erratum: The Journal of Chemical Physics, 89 (5), 3401, 1988, DOI [`10.1063/1.455742`](https://doi.org/10.1063/1.455742) (checked in the same way); read.
- Copy consulted: journal PDF supplied by the owner, page images, 2027-01-01; pages read: 7045–7048.
- Relevance to MahoQC: closed-shell equations and energies of CCSDT; corrected by the erratum.

<a id="kucharski-bartlett-1991"></a>
### Kucharski and Bartlett (1991)

- Authors: Stanislaw A. Kucharski; Rodney J. Bartlett
- Title: Recursive intermediate factorization and complete computational linearization of the coupled-cluster single, double, triple, and quadruple excitation equations
- Container: Theoretica Chimica Acta, 80, 387–405, 1991
- DOI: [`10.1007/bf01117419`](https://doi.org/10.1007/bf01117419) (checked with the Crossref record by an AI agent, 2026-12-27; not printed on the pages read)
- Copy consulted: journal PDF supplied by the owner, page images, 2027-01-01; pages read: 387, 395, 398.
- Relevance to MahoQC: equations of CCSDTQ with intermediates, tables 1 and 2. Note 18 of the paper of 1992 says that several misprints are corrected there, without naming them.

<a id="kucharski-bartlett-1992"></a>
### Kucharski and Bartlett (1992)

- Authors: Stanislaw A. Kucharski; Rodney J. Bartlett
- Title: The coupled-cluster single, double, triple, and quadruple excitation method
- Container: The Journal of Chemical Physics, 97 (6), 4282–4288, 1992
- DOI: [`10.1063/1.463930`](https://doi.org/10.1063/1.463930) (checked with the Crossref record by an AI agent, 2026-12-27; printed on the cover page of the copy)
- Copy consulted: journal PDF supplied by the owner, page images, 2027-01-01; pages read: 4283, 4284, 4288.
- Relevance to MahoQC: tables I and II, compared with those of 1991.

<a id="basis-set-publications"></a>
## Original publications of the imported basis sets

The publications that the Basis Set Exchange cites for the basis sets imported
in M2 part C (2026-12-10; [`basis.md`](../design/basis.md#import-procedure),
step 9), in order of year. Each DOI was verified against its Crossref record
by the import tool, except where an entry says otherwise. The Gaussian 09
program, cited for He and Ne of 6-31G and for He, Li, Be, B, and Ne of 6-31G\*,
is a program citation without a DOI and is recorded only in the provenance
records ([`modules/basis/data/bse/README.md`](../../modules/basis/data/bse/README.md)).

<a id="hehre-1969"></a>
### Hehre, Stewart, and Pople — Self-Consistent Molecular-Orbital Methods. I. Use of Gaussian Expansions of Slater-Type Atomic Orbitals

- Authors: W. J. Hehre; R. F. Stewart; J. A. Pople
- Title: Self-Consistent Molecular-Orbital Methods. I. Use of Gaussian Expansions of Slater-Type Atomic Orbitals (as in the Crossref record, with its markup tags removed)
- Container: The Journal of Chemical Physics, 51 (6), 2657–2664, 1969 (year of the print issue)
- DOI: [`10.1063/1.1672392`](https://doi.org/10.1063/1.1672392) (verified with the Crossref record, 2026-12-10)
- Verification: authors, title, journal, volume, issue, pages, year, and DOI taken from the Crossref record of the DOI on 2026-12-10, and compared with the reference entry of the Basis Set Exchange (title, year, volume, first page) by `tools/import-basis-set.py`. The article was read on 2026-12-10 by the source-fidelity reviewer, who compared its tables with the H and O numbers of the imported data ([`basis.md`](../verification/basis.md#source-fidelity-of-imported-data)).
- Relevance to MahoQC: an original publication of imported basis-set data, cited by the Basis Set Exchange for `sto-3g` (key `hehre1969a`) ([`modules/basis/data/bse/`](../../modules/basis/data/bse/README.md)).

<a id="hehre-1970"></a>
### Hehre, Ditchfield, Stewart, and Pople — Self-Consistent Molecular Orbital Methods. IV. Use of Gaussian Expansions of Slater-Type Orbitals. Extension to Second-Row Molecules

- Authors: W. J. Hehre; R. Ditchfield; R. F. Stewart; J. A. Pople
- Title: Self-Consistent Molecular Orbital Methods. IV. Use of Gaussian Expansions of Slater-Type Orbitals. Extension to Second-Row Molecules (as in the Crossref record, with its markup tags removed)
- Container: The Journal of Chemical Physics, 52 (5), 2769–2773, 1970 (year of the print issue)
- DOI: [`10.1063/1.1673374`](https://doi.org/10.1063/1.1673374) (verified with the Crossref record, 2026-12-10)
- Verification: authors, title, journal, volume, issue, pages, year, and DOI taken from the Crossref record of the DOI on 2026-12-10, and compared with the reference entry of the Basis Set Exchange (title, year, volume, first page) by `tools/import-basis-set.py`. The article itself was not read.
- Relevance to MahoQC: an original publication of imported basis-set data, cited by the Basis Set Exchange for `sto-3g` (key `hehre1970a`) ([`modules/basis/data/bse/`](../../modules/basis/data/bse/README.md)).

<a id="ditchfield-1971"></a>
### Ditchfield, Hehre, and Pople — Self-Consistent Molecular-Orbital Methods. IX. An Extended Gaussian-Type Basis for Molecular-Orbital Studies of Organic Molecules

- Authors: R. Ditchfield; W. J. Hehre; J. A. Pople
- Title: Self-Consistent Molecular-Orbital Methods. IX. An Extended Gaussian-Type Basis for Molecular-Orbital Studies of Organic Molecules (as in the Crossref record, with its markup tags removed)
- Container: The Journal of Chemical Physics, 54 (2), 724–728, 1971 (year of the print issue)
- DOI: [`10.1063/1.1674902`](https://doi.org/10.1063/1.1674902) (verified with the Crossref record, 2026-12-10)
- Verification: authors, title, journal, volume, issue, pages, year, and DOI taken from the Crossref record of the DOI on 2026-12-10, and compared with the reference entry of the Basis Set Exchange (title, year, volume, first page) by `tools/import-basis-set.py`. The article was read on 2026-12-10 by the source-fidelity reviewer, who compared its tables with the H and O numbers of the imported data ([`basis.md`](../verification/basis.md#source-fidelity-of-imported-data)).
- Relevance to MahoQC: an original publication of imported basis-set data, cited by the Basis Set Exchange for `6-31g` (key `ditchfield1971a`); `6-31g*` (key `ditchfield1971a`) ([`modules/basis/data/bse/`](../../modules/basis/data/bse/README.md)).

<a id="hehre-1972"></a>
### Hehre, Ditchfield, and Pople — Self—Consistent Molecular Orbital Methods. XII. Further Extensions of Gaussian—Type Basis Sets for Use in Molecular Orbital Studies of Organic Molecules

- Authors: W. J. Hehre; R. Ditchfield; J. A. Pople
- Title: Self—Consistent Molecular Orbital Methods. XII. Further Extensions of Gaussian—Type Basis Sets for Use in Molecular Orbital Studies of Organic Molecules (as in the Crossref record, with its markup tags removed)
- Container: The Journal of Chemical Physics, 56 (5), 2257–2261, 1972 (year of the print issue)
- DOI: [`10.1063/1.1677527`](https://doi.org/10.1063/1.1677527) (verified with the Crossref record, 2026-12-10)
- Verification: authors, title, journal, volume, issue, pages, year, and DOI taken from the Crossref record of the DOI on 2026-12-10, and compared with the reference entry of the Basis Set Exchange (title, year, volume, first page) by `tools/import-basis-set.py`. The article was read on 2026-12-10 by the source-fidelity reviewer, who compared its tables with the H and O numbers of the imported data ([`basis.md`](../verification/basis.md#source-fidelity-of-imported-data)).
- Relevance to MahoQC: an original publication of imported basis-set data, cited by the Basis Set Exchange for `6-31g` (key `hehre1972a`); `6-31g*` (key `hehre1972a`) ([`modules/basis/data/bse/`](../../modules/basis/data/bse/README.md)).

<a id="hariharan-1973"></a>
### Hariharan and Pople — The influence of polarization functions on molecular orbital hydrogenation energies

- Authors: P. C. Hariharan; J. A. Pople
- Title: The influence of polarization functions on molecular orbital hydrogenation energies (as in the Crossref record, with its markup tags removed)
- Container: Theoretica Chimica Acta, 28 (3), 213–222, 1973 (year of the print issue)
- DOI: [`10.1007/bf00533485`](https://doi.org/10.1007/bf00533485) (verified with the Crossref record, 2026-12-10)
- Verification: authors, title, journal, volume, issue, pages, year, and DOI taken from the Crossref record of the DOI on 2026-12-10, and compared with the reference entry of the Basis Set Exchange (title, year, volume, first page) by `tools/import-basis-set.py`. The article was read on 2026-12-10 by the source-fidelity reviewer, who compared its tables with the H and O numbers of the imported data ([`basis.md`](../verification/basis.md#source-fidelity-of-imported-data)).
- Relevance to MahoQC: an original publication of imported basis-set data, cited by the Basis Set Exchange for `6-31g*` (key `hariharan1973a`) ([`modules/basis/data/bse/`](../../modules/basis/data/bse/README.md)).

<a id="dill-1975"></a>
### Dill and Pople — Self-consistent molecular orbital methods. XV. Extended Gaussian-type basis sets for lithium, beryllium, and boron

- Authors: James D. Dill; John A. Pople
- Title: Self-consistent molecular orbital methods. XV. Extended Gaussian-type basis sets for lithium, beryllium, and boron (as in the Crossref record, with its markup tags removed)
- Container: The Journal of Chemical Physics, 62 (7), 2921–2923, 1975 (year of the print issue)
- DOI: [`10.1063/1.430801`](https://doi.org/10.1063/1.430801) (verified with the Crossref record, 2026-12-10)
- Verification: authors, title, journal, volume, issue, pages, year, and DOI taken from the Crossref record of the DOI on 2026-12-10, and compared with the reference entry of the Basis Set Exchange (title, year, volume, first page) by `tools/import-basis-set.py`. The article itself was not read.
- Relevance to MahoQC: an original publication of imported basis-set data, cited by the Basis Set Exchange for `6-31g` (key `dill1975a`); `6-31g*` (key `dill1975a`) ([`modules/basis/data/bse/`](../../modules/basis/data/bse/README.md)).

<a id="binkley-1977"></a>
### Binkley and Pople — Self-consistent molecular orbital methods. XIX. Split-valence Gaussian-type basis sets for beryllium

- Authors: J. Stephen Binkley; John A. Pople
- Title: Self-consistent molecular orbital methods. XIX. Split-valence Gaussian-type basis sets for beryllium (as in the Crossref record, with its markup tags removed)
- Container: The Journal of Chemical Physics, 66 (2), 879–880, 1977 (year of the print issue)
- DOI: [`10.1063/1.433929`](https://doi.org/10.1063/1.433929) (verified with the Crossref record, 2026-12-10)
- Verification: authors, title, journal, volume, issue, pages, year, and DOI taken from the Crossref record of the DOI on 2026-12-10, and compared with the reference entry of the Basis Set Exchange (title, year, volume, first page) by `tools/import-basis-set.py`. The article itself was not read.
- Relevance to MahoQC: an original publication of imported basis-set data, cited by the Basis Set Exchange for `6-31g` (key `binkley1977a`); `6-31g*` (key `binkley1977a`) ([`modules/basis/data/bse/`](../../modules/basis/data/bse/README.md)).

<a id="pietro-1980"></a>
### Pietro, Levi, Hehre, and Stewart — Molecular orbital theory of the properties of inorganic and organometallic compounds. 1. STO-NG basis sets for third-row main-group elements

- Authors: William J. Pietro; Beverly A. Levi; Warren J. Hehre; Robert F. Stewart
- Title: Molecular orbital theory of the properties of inorganic and organometallic compounds. 1. STO-NG basis sets for third-row main-group elements (as in the Crossref record, with its markup tags removed)
- Container: Inorganic Chemistry, 19 (8), 2225–2229, 1980 (year of the print issue)
- DOI: [`10.1021/ic50210a005`](https://doi.org/10.1021/ic50210a005) (verified with the Crossref record, 2026-12-10)
- Verification: authors, title, journal, volume, issue, pages, year, and DOI taken from the Crossref record of the DOI on 2026-12-10, and compared with the reference entry of the Basis Set Exchange (title, year, volume, first page) by `tools/import-basis-set.py`. The article itself was not read.
- Relevance to MahoQC: an original publication of imported basis-set data, cited by the Basis Set Exchange for `sto-3g` (key `pietro1980a`) ([`modules/basis/data/bse/`](../../modules/basis/data/bse/README.md)).

<a id="pietro-1981"></a>
### Pietro, Blurock, Hout, Hehre, DeFrees, and Stewart — Molecular orbital theory of the properties of inorganic and organometallic compounds. 2. STO-NG basis sets for fourth-row main-group elements

- Authors: William J. Pietro; Edward S. Blurock; Robert F. Hout; Warren J. Hehre; Douglas J. DeFrees; Robert F. Stewart
- Title: Molecular orbital theory of the properties of inorganic and organometallic compounds. 2. STO-NG basis sets for fourth-row main-group elements (as in the Crossref record, with its markup tags removed)
- Container: Inorganic Chemistry, 20 (11), 3650–3654, 1981 (year of the print issue)
- DOI: [`10.1021/ic50225a013`](https://doi.org/10.1021/ic50225a013) (verified with the Crossref record, 2026-12-10)
- Verification: authors, title, journal, volume, issue, pages, year, and DOI taken from the Crossref record of the DOI on 2026-12-10, and compared with the reference entry of the Basis Set Exchange (title, year, volume, first page) by `tools/import-basis-set.py`. The article itself was not read.
- Relevance to MahoQC: an original publication of imported basis-set data, cited by the Basis Set Exchange for `sto-3g` (key `pietro1981a`) ([`modules/basis/data/bse/`](../../modules/basis/data/bse/README.md)).

<a id="francl-1982"></a>
### Francl, Pietro, Hehre, Binkley, Gordon, DeFrees, and Pople — Self-consistent molecular orbital methods. XXIII. A polarization-type basis set for second-row elements

- Authors: Michelle M. Francl; William J. Pietro; Warren J. Hehre; J. Stephen Binkley; Mark S. Gordon; Douglas J. DeFrees; John A. Pople
- Title: Self-consistent molecular orbital methods. XXIII. A polarization-type basis set for second-row elements (as in the Crossref record, with its markup tags removed)
- Container: The Journal of Chemical Physics, 77 (7), 3654–3665, 1982 (year of the print issue)
- DOI: [`10.1063/1.444267`](https://doi.org/10.1063/1.444267) (verified with the Crossref record, 2026-12-10)
- Verification: authors, title, journal, volume, issue, pages, year, and DOI taken from the Crossref record of the DOI on 2026-12-10, and compared with the reference entry of the Basis Set Exchange (title, year, volume, first page) by `tools/import-basis-set.py`. The article itself was not read.
- Relevance to MahoQC: an original publication of imported basis-set data, cited by the Basis Set Exchange for `6-31g` (key `francl1982a`); `6-31g*` (key `francl1982a`) ([`modules/basis/data/bse/`](../../modules/basis/data/bse/README.md)).

<a id="gordon-1982"></a>
### Gordon, Binkley, Pople, Pietro, and Hehre — Self-consistent molecular-orbital methods. 22. Small split-valence basis sets for second-row elements

- Authors: Mark S. Gordon; J. Stephen Binkley; John A. Pople; William J. Pietro; Warren J. Hehre
- Title: Self-consistent molecular-orbital methods. 22. Small split-valence basis sets for second-row elements (as in the Crossref record, with its markup tags removed)
- Container: Journal of the American Chemical Society, 104 (10), 2797–2803, 1982 (year of the print issue)
- DOI: [`10.1021/ja00374a017`](https://doi.org/10.1021/ja00374a017) (verified with the Crossref record, 2026-12-10)
- Verification: authors, title, journal, volume, issue, pages, year, and DOI taken from the Crossref record of the DOI on 2026-12-10, and compared with the reference entry of the Basis Set Exchange (title, year, volume, first page) by `tools/import-basis-set.py`. The article itself was not read.
- Relevance to MahoQC: an original publication of imported basis-set data, cited by the Basis Set Exchange for `6-31g` (key `gordon1982a`); `6-31g*` (key `gordon1982a`) ([`modules/basis/data/bse/`](../../modules/basis/data/bse/README.md)).

<a id="pietro-1983"></a>
### Pietro and Hehre — Molecular orbital theory of the properties of inorganic and organometallic compounds. 3. STO‐3G basis sets for first‐ and second‐row transition metals

- Authors: William J. Pietro; Warren J. Hehre
- Title: Molecular orbital theory of the properties of inorganic and organometallic compounds. 3. STO‐3G basis sets for first‐ and second‐row transition metals (as in the Crossref record, with its markup tags removed)
- Container: Journal of Computational Chemistry, 4 (2), 241–251, 1983 (year of the print issue)
- DOI: [`10.1002/jcc.540040215`](https://doi.org/10.1002/jcc.540040215) (verified with the Crossref record, 2026-12-10)
- Verification: authors, title, journal, volume, issue, pages, year, and DOI taken from the Crossref record of the DOI on 2026-12-10, and compared with the reference entry of the Basis Set Exchange (title, year, volume, first page) by `tools/import-basis-set.py`. The article itself was not read.
- Relevance to MahoQC: an original publication of imported basis-set data, cited by the Basis Set Exchange for `sto-3g` (key `pietro1983a`) ([`modules/basis/data/bse/`](../../modules/basis/data/bse/README.md)).

<a id="dunning-1989"></a>
### Dunning — Gaussian basis sets for use in correlated molecular calculations. I. The atoms boron through neon and hydrogen

- Authors: Thom H. Dunning
- Title: Gaussian basis sets for use in correlated molecular calculations. I. The atoms boron through neon and hydrogen (as in the Crossref record, with its markup tags removed)
- Container: The Journal of Chemical Physics, 90 (2), 1007–1023, 1989 (year of the print issue)
- DOI: [`10.1063/1.456153`](https://doi.org/10.1063/1.456153) (verified with the Crossref record, 2026-12-10)
- Verification: authors, title, journal, volume, issue, pages, year, and DOI taken from the Crossref record of the DOI on 2026-12-10, and compared with the reference entry of the Basis Set Exchange (title, year, volume, first page) by `tools/import-basis-set.py`. The article was read on 2026-12-10 by the source-fidelity reviewer, who compared its tables with the H and O numbers of the imported data ([`basis.md`](../verification/basis.md#source-fidelity-of-imported-data)).
- Relevance to MahoQC: an original publication of imported basis-set data, cited by the Basis Set Exchange for `cc-pvdz` (key `dunning1989a`) ([`modules/basis/data/bse/`](../../modules/basis/data/bse/README.md)).

<a id="woon-1993"></a>
### Woon and Dunning — Gaussian basis sets for use in correlated molecular calculations. III. The atoms aluminum through argon

- Authors: David E. Woon; Thom H. Dunning
- Title: Gaussian basis sets for use in correlated molecular calculations. III. The atoms aluminum through argon (as in the Crossref record, with its markup tags removed)
- Container: The Journal of Chemical Physics, 98 (2), 1358–1371, 1993 (year of the print issue)
- DOI: [`10.1063/1.464303`](https://doi.org/10.1063/1.464303) (verified with the Crossref record, 2026-12-10)
- Verification: authors, title, journal, volume, issue, pages, year, and DOI taken from the Crossref record of the DOI on 2026-12-10, and compared with the reference entry of the Basis Set Exchange (title, year, volume, first page) by `tools/import-basis-set.py`. The article itself was not read.
- Relevance to MahoQC: an original publication of imported basis-set data, cited by the Basis Set Exchange for `cc-pvdz` (key `woon1993a`) ([`modules/basis/data/bse/`](../../modules/basis/data/bse/README.md)).

<a id="woon-1994"></a>
### Woon and Dunning — Gaussian basis sets for use in correlated molecular calculations. IV. Calculation of static electrical response properties

- Authors: David E. Woon; Thom H. Dunning
- Title: Gaussian basis sets for use in correlated molecular calculations. IV. Calculation of static electrical response properties (as in the Crossref record, with its markup tags removed)
- Container: The Journal of Chemical Physics, 100 (4), 2975–2988, 1994 (year of the print issue)
- DOI: [`10.1063/1.466439`](https://doi.org/10.1063/1.466439) (verified with the Crossref record, 2026-12-10)
- Verification: authors, title, journal, volume, issue, pages, year, and DOI taken from the Crossref record of the DOI on 2026-12-10, and compared with the reference entry of the Basis Set Exchange (title, year, volume, first page) by `tools/import-basis-set.py`. The article itself was not read.
- Relevance to MahoQC: an original publication of imported basis-set data, cited by the Basis Set Exchange for `cc-pvdz` (key `woon1994a`) ([`modules/basis/data/bse/`](../../modules/basis/data/bse/README.md)).

<a id="rassolov-1998"></a>
### Rassolov, Pople, Ratner, and Windus — 6-31G* basis set for atoms K through Zn

- Authors: Vitaly A. Rassolov; John A. Pople; Mark A. Ratner; Theresa L. Windus
- Title: 6-31G* basis set for atoms K through Zn (as in the Crossref record, with its markup tags removed)
- Container: The Journal of Chemical Physics, 109 (4), 1223–1229, 1998 (year of the print issue)
- DOI: [`10.1063/1.476673`](https://doi.org/10.1063/1.476673) (verified with the Crossref record, 2026-12-10)
- Verification: authors, title, journal, volume, issue, pages, year, and DOI taken from the Crossref record of the DOI on 2026-12-10, and compared with the reference entry of the Basis Set Exchange (title, year, volume, first page) by `tools/import-basis-set.py`. The article itself was not read.
- Relevance to MahoQC: an original publication of imported basis-set data, cited by the Basis Set Exchange for `6-31g` (key `rassolov1998a`); `6-31g*` (key `rassolov1998a`) ([`modules/basis/data/bse/`](../../modules/basis/data/bse/README.md)).

<a id="wilson-1999"></a>
### Wilson, Woon, Peterson, and Dunning — Gaussian basis sets for use in correlated molecular calculations. IX. The atoms gallium through krypton

- Authors: Angela K. Wilson; David E. Woon; Kirk A. Peterson; Thom H. Dunning
- Title: Gaussian basis sets for use in correlated molecular calculations. IX. The atoms gallium through krypton (as in the Crossref record, with its markup tags removed)
- Container: The Journal of Chemical Physics, 110 (16), 7667–7676, 1999 (year of the print issue)
- DOI: [`10.1063/1.478678`](https://doi.org/10.1063/1.478678) (verified with the Crossref record, 2026-12-10)
- Verification: authors, title, journal, volume, issue, pages, year, and DOI taken from the Crossref record of the DOI on 2026-12-10, and compared with the reference entry of the Basis Set Exchange (title, year, volume, first page) by `tools/import-basis-set.py`. The article itself was not read.
- Relevance to MahoQC: an original publication of imported basis-set data, cited by the Basis Set Exchange for `cc-pvdz` (key `wilson1999a`) ([`modules/basis/data/bse/`](../../modules/basis/data/bse/README.md)).

<a id="rassolov-2001"></a>
### Rassolov, Ratner, Pople, Redfern, and Curtiss — 6‐31G* basis set for third‐row atoms

- Authors: Vitaly A. Rassolov; Mark A. Ratner; John A. Pople; Paul C. Redfern; Larry A. Curtiss
- Title: 6‐31G* basis set for third‐row atoms (as in the Crossref record, with its markup tags removed)
- Container: Journal of Computational Chemistry, 22 (9), 976–984, 2001 (year of the print issue; published online 2001-04-23 (Crossref))
- DOI: [`10.1002/jcc.1058`](https://doi.org/10.1002/jcc.1058) (compared by hand with the Crossref record, 2026-12-10; see Verification)
- Verification: the Basis Set Exchange cites this article under the alias DOI `10.1002/jcc.1058.abs`. Crossref answers the alias with a redirect (status 301) to `10.1002/jcc.1058`; `tools/import-basis-set.py` follows no redirect, so it did not verify the DOI, and the provenance records of `6-31g` and `6-31g*` carry no `doi` for `rassolov2001a`. The Crossref record of `10.1002/jcc.1058` was retrieved separately on 2026-12-10 and compared by hand with the reference entry of the Basis Set Exchange: title, journal, volume 22, pages 976–984, and print year 2001 agree. The authors, title, journal, volume, issue, pages, and year above are taken from that record. The article itself was not read.
- Relevance to MahoQC: an original publication of imported basis-set data, cited by the Basis Set Exchange for `6-31g` (key `rassolov2001a`); `6-31g*` (key `rassolov2001a`) ([`modules/basis/data/bse/`](../../modules/basis/data/bse/README.md)).

<a id="koput-2002"></a>
### Koput and Peterson — Ab Initio Potential Energy Surface and Vibrational−Rotational Energy Levels of X²Σ⁺ CaOH

- Authors: Jacek Koput; Kirk A. Peterson
- Title: Ab Initio Potential Energy Surface and Vibrational−Rotational Energy Levels of X²Σ⁺ CaOH (as in the Crossref record, except that the state label, which the record writes with superscript markup tags and without a following space, is written here as X²Σ⁺ followed by a space)
- Container: The Journal of Physical Chemistry A, 106 (41), 9595–9599, 2002 (year of the print issue; published online 2002-09-17 (Crossref))
- DOI: [`10.1021/jp026283u`](https://doi.org/10.1021/jp026283u) (verified with the Crossref record, 2026-12-10)
- Verification: authors, title, journal, volume, issue, pages, year, and DOI taken from the Crossref record of the DOI on 2026-12-10, and compared with the reference entry of the Basis Set Exchange (title, year, volume, first page) by `tools/import-basis-set.py`. The article itself was not read.
- Relevance to MahoQC: an original publication of imported basis-set data, cited by the Basis Set Exchange for `cc-pvdz` (key `koput2002a`) ([`modules/basis/data/bse/`](../../modules/basis/data/bse/README.md)).

<a id="balabanov-2005"></a>
### Balabanov and Peterson — Systematically convergent basis sets for transition metals. I. All-electron correlation consistent basis sets for the 3d elements Sc–Zn

- Authors: Nikolai B. Balabanov; Kirk A. Peterson
- Title: Systematically convergent basis sets for transition metals. I. All-electron correlation consistent basis sets for the 3d elements Sc–Zn (as in the Crossref record, with its markup tags removed)
- Container: The Journal of Chemical Physics, 123 (6), 064107, 2005 (year of the print issue)
- DOI: [`10.1063/1.1998907`](https://doi.org/10.1063/1.1998907) (verified with the Crossref record, 2026-12-10)
- Verification: authors, title, journal, volume, issue, pages, year, and DOI taken from the Crossref record of the DOI on 2026-12-10, and compared with the reference entry of the Basis Set Exchange (title, year, volume, first page) by `tools/import-basis-set.py`. The article itself was not read.
- Relevance to MahoQC: an original publication of imported basis-set data, cited by the Basis Set Exchange for `cc-pvdz` (key `balabanov2005a`) ([`modules/basis/data/bse/`](../../modules/basis/data/bse/README.md)).

<a id="balabanov-2006"></a>
### Balabanov and Peterson — Basis set limit electronic excitation energies, ionization potentials, and electron affinities for the 3d transition metal atoms: Coupled cluster and multireference methods

- Authors: Nikolai B. Balabanov; Kirk A. Peterson
- Title: Basis set limit electronic excitation energies, ionization potentials, and electron affinities for the 3d transition metal atoms: Coupled cluster and multireference methods (as in the Crossref record, with its markup tags removed)
- Container: The Journal of Chemical Physics, 125 (7), 074110, 2006 (year of the print issue; published online 2006-08-18 (Crossref))
- DOI: [`10.1063/1.2335444`](https://doi.org/10.1063/1.2335444) (verified with the Crossref record, 2026-12-10)
- Verification: authors, title, journal, volume, issue, pages, year, and DOI taken from the Crossref record of the DOI on 2026-12-10, and compared with the reference entry of the Basis Set Exchange (title, year, volume, first page) by `tools/import-basis-set.py`. The article itself was not read.
- Relevance to MahoQC: an original publication of imported basis-set data, cited by the Basis Set Exchange for `cc-pvdz` (key `balabanov2006a`) ([`modules/basis/data/bse/`](../../modules/basis/data/bse/README.md)).

<a id="prascher-2011"></a>
### Prascher, Woon, Peterson, Dunning, and Wilson — Gaussian basis sets for use in correlated molecular calculations. VII. Valence, core-valence, and scalar relativistic basis sets for Li, Be, Na, and Mg

- Authors: Brian P. Prascher; David E. Woon; Kirk A. Peterson; Thom H. Dunning; Angela K. Wilson
- Title: Gaussian basis sets for use in correlated molecular calculations. VII. Valence, core-valence, and scalar relativistic basis sets for Li, Be, Na, and Mg (as in the Crossref record, with its markup tags removed)
- Container: Theoretical Chemistry Accounts, 128 (1), 69–82, 2011 (year of the print issue; published online 2010-05-28 (Crossref))
- DOI: [`10.1007/s00214-010-0764-0`](https://doi.org/10.1007/s00214-010-0764-0) (verified with the Crossref record, 2026-12-10)
- Verification: authors, title, journal, volume, issue, pages, year, and DOI taken from the Crossref record of the DOI on 2026-12-10, and compared with the reference entry of the Basis Set Exchange (title, year, volume, first page) by `tools/import-basis-set.py`. The article itself was not read.
- Relevance to MahoQC: an original publication of imported basis-set data, cited by the Basis Set Exchange for `cc-pvdz` (key `prascher2011a`) ([`modules/basis/data/bse/`](../../modules/basis/data/bse/README.md)).

<a id="higham-2002"></a>
### Higham — Accuracy and Stability of Numerical Algorithms

- Author: Nicholas J. Higham
- Edition: second edition
- Container: Society for Industrial and Applied Mathematics, Philadelphia, 2002
- ISBN: `0-89871-521-0` (as printed in the copy consulted)
- DOI: [`10.1137/1.9780898718027`](https://doi.org/10.1137/1.9780898718027) (checked against the DOI registry by an AI agent, 2026-12-26)
- Verification: author, title, edition, publisher, year and ISBN read on the title and copyright pages of the copy. The pages read are in the [notes](../notes/scf/m3-scf-notes.md#metric-sources).
- Relevance to MahoQC: model of rounding, errors of sums and matrix products for the metric step.

<a id="ogita-rump-oishi-2005"></a>
### Ogita, Rump, and Oishi — Accurate Sum and Dot Product

- Authors: Takeshi Ogita; Siegfried M. Rump; Shin'ichi Oishi
- Title: Accurate Sum and Dot Product
- Container: SIAM Journal on Scientific Computing, 26 (6), 1955–1988, 2005
- DOI: [`10.1137/030601818`](https://doi.org/10.1137/030601818) (checked against the DOI registry by an AI agent, 2026-12-26)
- Copy consulted: the authors' version with its own page numbers 1–34, which states the journal, volume, issue, pages and year above. Sections and equation numbers are cited, and pages only with this remark.
- Relevance to MahoQC: error of a dot product whose rounding errors are carried along.

<a id="parlett-1998"></a>
### Parlett — The Symmetric Eigenvalue Problem

- Author: Beresford N. Parlett
- Container: Classics in Applied Mathematics 20, Society for Industrial and Applied Mathematics, Philadelphia, 1998; corrected republication of the edition of Prentice-Hall, 1980
- ISBN: `0-89871-402-8` (paperback, as printed in the copy consulted)
- DOI: [`10.1137/1.9781611971163`](https://doi.org/10.1137/1.9781611971163) (checked against the DOI registry by an AI agent, 2026-12-26)
- Verification: author, title, series, publisher, year and ISBN read on the title and copyright pages of the copy.
- Relevance to MahoQC: backward stability of symmetric eigensolvers, residuals, reduction with a nearly singular metric.

<a id="bjorck-bowie-1971"></a>
### Björck and Bowie — An Iterative Algorithm for Computing the Best Estimate of an Orthogonal Matrix

- Authors: Å. Björck; C. Bowie
- Title: An Iterative Algorithm for Computing the Best Estimate of an Orthogonal Matrix
- Container: SIAM Journal on Numerical Analysis, 8 (2), 358–364, 1971
- DOI: [`10.1137/0708036`](https://doi.org/10.1137/0708036) (checked against the DOI registry by an AI agent, 2026-12-26)
- Verification: authors, title, journal, volume, issue, month and pages read on the article.
- Relevance to MahoQC: the correction step of a nearly orthonormal frame. The last coefficient on p. 360 has a misprinted sign ([entry](misprints.md#mis-bjorck1971-1)); see the [notes](../notes/scf/m3-scf-notes.md#metric-comparison).

<a id="pople-santry-segal-1965"></a>
### Pople, Santry, and Segal — Approximate Self-Consistent Molecular Orbital Theory. I

- Authors: J. A. Pople; D. P. Santry; G. A. Segal
- Title: Approximate Self-Consistent Molecular Orbital Theory. I. Invariant Procedures
- Container: The Journal of Chemical Physics, 43 (10), S129–S135, 1965
- DOI: [`10.1063/1.1701475`](https://doi.org/10.1063/1.1701475) (printed on the cover page of the copy; checked against the Crossref record, 2027-01-01)
- Verification: authors, title, journal, volume, issue, pages and year read on the article and in the Crossref record.
- Relevance to MahoQC: the neglect of diatomic differential overlap and its behaviour under rotations.

<a id="dewar-thiel-1977a"></a>
### Dewar and Thiel — The MNDO method

- Authors: Michael J. S. Dewar; Walter Thiel
- Title: Ground States of Molecules. 38. The MNDO Method. Approximations and Parameters
- Container: Journal of the American Chemical Society, 99 (15), 4899–4907, 1977
- DOI: [`10.1021/ja00457a004`](https://doi.org/10.1021/ja00457a004) (checked against the Crossref record, 2027-01-01)
- Verification: journal, volume, issue, pages and year read on the article; authors, title and the same fields in the Crossref record.
- Relevance to MahoQC: defines MNDO and its parameters; Fock matrix, energies and derived parameters, on which AM1, PM3 and PM6 build.

<a id="dewar-thiel-1977b"></a>
### Dewar and Thiel — Two-center repulsion integrals in the NDDO approximation

- Authors: Michael J. S. Dewar; Walter Thiel
- Title: A semiempirical model for the two-center repulsion integrals in the NDDO approximation
- Container: Theoretica Chimica Acta, 46 (2), 89–104, 1977
- DOI: [`10.1007/BF00548085`](https://doi.org/10.1007/BF00548085) (checked against the Crossref record, 2027-01-01)
- Verification: authors, title, journal, volume, pages and year read on the article; issue and the same fields in the Crossref record.
- Relevance to MahoQC: the point-charge model of the two-center integrals. Some printed formulas have errors ([notes](../notes/nddo/m14-pm6-notes.md#misprints)).

<a id="dewar-1985"></a>
### Dewar, Zoebisch, Healy, and Stewart — AM1

- Authors: Michael J. S. Dewar; Eve G. Zoebisch; Eamonn F. Healy; James J. P. Stewart
- Title: AM1: A New General Purpose Quantum Mechanical Molecular Model (part 76 of a series on quantum mechanical molecular models)
- Container: Journal of the American Chemical Society, 107 (13), 3902–3909, 1985
- DOI: [`10.1021/ja00299a024`](https://doi.org/10.1021/ja00299a024) (checked against the Crossref record, 2027-01-01)
- Verification: authors, title, journal, volume, issue, pages and year read on the article and in the Crossref record.
- Relevance to MahoQC: defines AM1 and its parameters; printed heats of formation of AM1 and MNDO that settle the form of the Gaussian terms.

<a id="stewart-1989"></a>
### Stewart — Optimization of parameters for semiempirical methods I

- Author: James J. P. Stewart
- Title: Optimization of parameters for semiempirical methods I. Method
- Container: Journal of Computational Chemistry, 10 (2), 209–220, 1989
- DOI: [`10.1002/jcc.540100208`](https://doi.org/10.1002/jcc.540100208) (checked against the Crossref record, 2027-01-01)
- Verification: author, title, journal, volume, issue, pages and year read on the article and in the Crossref record.
- Relevance to MahoQC: defines PM3 and its parameters; energy expressions that PM6 refers to.

<a id="stewart-1989-ii"></a>
### Stewart — Optimization of parameters for semiempirical methods II

- Author: James J. P. Stewart
- Title: Optimization of parameters for semiempirical methods II. Applications
- Container: Journal of Computational Chemistry, 10 (2), 221–264, 1989
- DOI: [`10.1002/jcc.540100209`](https://doi.org/10.1002/jcc.540100209) (checked against the Crossref record, 2027-01-01)
- Verification: author, title and first pages read on the article; all fields in the Crossref record.
- Relevance to MahoQC: printed heats of formation of PM3, MNDO and AM1; the two conditions imposed since 1983 (p. 223); atomic heats of the halogens (p. 238).

<a id="thiel-voityuk-1992"></a>
### Thiel and Voityuk — Extension of the MNDO formalism to d orbitals

- Authors: Walter Thiel; Alexander A. Voityuk
- Title: Extension of the MNDO formalism to d orbitals: Integral approximations and preliminary numerical results
- Container: Theoretica Chimica Acta, 81 (6), 391–404, 1992
- DOI: [`10.1007/BF01134863`](https://doi.org/10.1007/BF01134863) (checked against the Crossref record, 2027-01-01)
- Verification: authors and page numbers read on the article; title, journal, volume, issue, pages and year in the Crossref record.
- Relevance to MahoQC: the integral replaced for invariance under rotations; d orbitals, for a later part of M14.

<a id="thiel-voityuk-1996"></a>
### Thiel and Voityuk — Extension of MNDO to d orbitals: parameters and results

- Authors: Walter Thiel; Alexander A. Voityuk
- Title: Extension of MNDO to d Orbitals: Parameters and Results for the Second-Row Elements and for the Zinc Group
- Container: The Journal of Physical Chemistry, 100 (2), 616–626, 1996
- DOI: [`10.1021/jp952148o`](https://doi.org/10.1021/jp952148o) (checked against the Crossref record, 2027-01-01)
- Verification: authors, title, journal, volume, issue, pages and year read on the article and in the Crossref record.
- Relevance to MahoQC: d orbitals, for a later part of M14.

<a id="stewart-2007"></a>
### Stewart — PM6

- Author: James J. P. Stewart
- Title: Optimization of parameters for semiempirical methods V: Modification of NDDO approximations and application to 70 elements
- Container: Journal of Molecular Modeling, 13 (12), 1173–1213, 2007, with supplementary material
- DOI: [`10.1007/s00894-007-0233-4`](https://doi.org/10.1007/s00894-007-0233-4) (checked against the Crossref record, 2027-01-01)
- Verification: journal, volume, pages and year read on the article; author, title, issue and the same fields in the Crossref record.
- Relevance to MahoQC: defines PM6 and its parameters. What it leaves open is in the [notes](../notes/nddo/m14-pm6-notes.md#open).

<a id="stewart-2013"></a>
### Stewart — PM7

- Author: James J. P. Stewart
- Title: Optimization of parameters for semiempirical methods VI: more modifications to the NDDO approximations and re-optimization of parameters
- Container: Journal of Molecular Modeling, 19 (1), 1–32, 2013 (online 2012)
- DOI: [`10.1007/s00894-012-1667-x`](https://doi.org/10.1007/s00894-012-1667-x) (checked against the Crossref record, 2027-01-01)
- Verification: DOI, journal, volume and pages read on the article; author, title, issue and the same fields in the Crossref record.
- Relevance to MahoQC: defines PM7 (M16); in M14 only its statements on earlier methods are used.

<a id="oleari-1966"></a>
### Oleari, Di Sipio, and De Michelis — One-centre integrals

- Authors: Luigi Oleari; Lorenzo Di Sipio; Gianni De Michelis
- Title: The evaluation of the one-centre integrals in the semi-empirical molecular orbital theory
- Container: Molecular Physics, 10 (2), 97–109, 1966
- DOI: [`10.1080/00268976600100161`](https://doi.org/10.1080/00268976600100161) (checked against the Crossref record, 2027-01-01)
- Verification: authors, journal and pages read on the article; all fields in the Crossref record.
- Relevance to MahoQC: one-center quantities from valence-state energies. The AM1 and PM3 papers name it for the integrals of MNDO, but those are the values of [1975](#bingham-1975) ([comparison](../notes/nddo/m14-pm6-notes.md#open-13)).

<a id="bingham-1975"></a>
### Bingham, Dewar, and Lo — MINDO/3

- Authors: Richard C. Bingham; Michael J. S. Dewar; Donald H. Lo
- Title: Ground states of molecules. XXV. MINDO/3. An improved version of the MINDO semiempirical SCF-MO method
- Container: Journal of the American Chemical Society, 97 (6), 1285–1293, 1975
- DOI: [`10.1021/ja00839a001`](https://doi.org/10.1021/ja00839a001) (checked against the Crossref record, 2027-01-01)
- Verification: authors, title, journal, issue and pages read on the article; the Crossref record has the title without "An".
- Relevance to MahoQC: table I has the one-center integrals of MNDO and AM1 ([check](../notes/nddo/m14-pm6-notes.md#open-13)).

<a id="dewar-lo-1972"></a>
### Dewar and Lo — Fluorine compounds

- Authors: M. J. S. Dewar; D. H. Lo
- Title: Ground states of σ-bonded molecules. XVII. Fluorine compounds
- Container: Journal of the American Chemical Society, 94 (15), 5296–5303, 1972
- DOI: [`10.1021/ja00770a026`](https://doi.org/10.1021/ja00770a026) (checked against the Crossref record, 2027-01-01)
- Verification: title, journal, volume, issue, pages and year from the Crossref record; the initials as Dewar and Thiel (1977a) cite them. **Not at hand and not read.**
- Relevance to MahoQC: the second place named by Dewar and Thiel for the one-center integrals.

<a id="frisch-2009"></a>
### Frisch, Scalmani, Vreven, and Zheng — Second derivatives of semiempirical methods

- Authors: Michael Frisch; Giovanni Scalmani; Thom Vreven; Guishan Zheng
- Title: Analytic second derivatives for semiempirical models based on MNDO
- Container: Molecular Physics, 107 (8–12), 881–887, 2009
- DOI: [`10.1080/00268970802676057`](https://doi.org/10.1080/00268970802676057) (checked against the Crossref record, 2027-01-01)
- Verification: authors, title, journal, volume, issue, pages and year read on the article and in the Crossref record.
- Relevance to MahoQC: analytic first and second derivatives of the energies of MNDO type. It does not settle the open points of PM6.
