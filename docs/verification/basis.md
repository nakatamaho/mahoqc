# Verification of `basis`

Status: milestone M2. The plan was written before implementation; it states
how the [`basis`](../design/basis.md) module is verified against the
formulation [`gaussian-basis.md`](../formulation/basis/gaussian-basis.md). The
module, the symbolic program, the tests, and the imported basis-set data exist,
and their results are recorded in the
[Implementation record](#implementation-record) (part A) and its
[part C](#implementation-record-part-c); the checks made while drafting, with
temporary scripts outside the repository, are recorded in the
[notes](../notes/integrals/m2-integrals-notes.md#checks-made-while-drafting)
and are not verification evidence. The integrals over the basis functions are
verified in [`integrals.md`](integrals.md).

The three questions of [`README.md`](README.md) are kept apart: source
fidelity, mathematical correctness, and implementation correctness, the last
against oracles that do not share the implementation path.

<a id="source-fidelity"></a>
## Source fidelity

| Item | Source | Check |
| --- | --- | --- |
| Real solid harmonics: definition, normalization, Condon–Shortley phase ([`GBS-EQ-009`](../formulation/basis/gaussian-basis.md#gbs-eq-009), [`GBS-EQ-010`](../formulation/basis/gaussian-basis.md#gbs-eq-010)) | [MEST](../references/bibliography.md#helgaker-jorgensen-olsen-mest), Eqs. (6.4.14)–(6.4.21) | Done: `GBS-TR-003` below compares with the real and imaginary parts of the source expressions, entered in the symbolic program from the source as written, for $\ell \le 6$ (CTest `symbolic-gaussian-basis`). Done while drafting for $\ell \le 6$ (notes, check 1) |
| The polynomials themselves | MEST, Table 6.3 | Done (reviewer, 2026-12-09): the polynomials printed by `tools/symbolic/verify_gaussian_basis.py --print-solid-harmonics` for $\ell \le 4$ were compared with the table (MEST p. 211) entry by entry; all 25 agree exactly in coefficients, normalization, sign, and order $m = +\ell, \ldots, -\ell$. The differences are of writing only (for example $\tfrac{1}{2}\sqrt{5/2}$ printed as $\sqrt{10}/4$, and $r^2$ expanded). The table is not copied into any file |
| Order of the solid-harmonic components ([`GBS-EQ-012`](../formulation/basis/gaussian-basis.md#gbs-eq-012)) | MEST, Table 6.3 and the caption of Fig. 6.1 | Done while drafting: rows in decreasing $m$. Confirmed by the owner (decision 2 of 2026-12-09; [notes](../notes/integrals/m2-integrals-notes.md#open-questions)) |
| Cartesian order ([`GBS-EQ-003`](../formulation/basis/gaussian-basis.md#gbs-eq-003)) | Owner decision 2 | Done: the test of [Orders](#orders) enumerates the owner's rule independently (CTest `basis-components`) |
| Primitive normalization ([`GBS-EQ-005`](../formulation/basis/gaussian-basis.md#gbs-eq-005), [`GBS-EQ-006`](../formulation/basis/gaussian-basis.md#gbs-eq-006)) | [McMurchie and Davidson (1978)](../references/bibliography.md#mcmurchie-davidson-1978), Eqs. (2.2)–(2.3); [Obara and Saika (1986)](../references/bibliography.md#obara-saika-1986), Eq. (3) | Done while drafting: the product $\mathcal N_{\ell} \mathcal C_{\mathbf a}$ equals both |
| Coefficients refer to normalized primitives ([`GBS-AS-001`](../formulation/basis/gaussian-basis.md#gbs-as-001)) | Owner decision 3; the description of the data format | Checked 2026-12-10: the schema files and the documentation pages listed in [`basis.md`](../design/basis.md#source-and-format) state nothing about the normalization to which the coefficients refer. Decided by the owner on 2026-12-10 (Q8, item 4 of [`basis.md`](../design/basis.md#what-the-owner-must-confirm)): the coefficients are read under owner decision 3 and `GBS-AS-001`. Supporting evidence, not a check: the import tool prints the normalization sum of [`GBS-EQ-007`](../formulation/basis/gaussian-basis.md#gbs-eq-007) for every shell, and the source-fidelity record of each imported set ([below](#source-fidelity-of-imported-data)) states the range of these sums |
| Numbers of the imported basis sets | The tables of the original publications cited for each set | Done 2026-12-10 for H and O of the first four sets (STO-3G, 6-31G, 6-31G\* agree; cc-pVDZ compared in part, one difference unresolved, committed unchanged by owner decision): [Source fidelity of imported data](#source-fidelity-of-imported-data). Later sets are not compared with the publication unless used for a published or acceptance result (owner decision of 2026-12-10) |
| Data format members | The schema and format documentation of the Basis Set Exchange, an authorized interface specification ([`SOURCE_INDEPENDENCE.md`](../../SOURCE_INDEPENDENCE.md), "Interface Specifications Maintained as Source") | Done 2026-12-10 for schema version `0.1`: the member table of [`basis.md`](../design/basis.md#source-and-format) was checked against `complete-schema.json` and `common-definitions.json` at the commit recorded there, and against a retrieval for H and O of four basis sets that was not stored. Each provenance record repeats the version consulted |

<a id="source-fidelity-of-imported-data"></a>
### Source fidelity of imported data

The Basis Set Exchange is the source from which the data are retrieved; the
original publication of each basis set is an independent second record of the
numbers, not the truth. Version 1 of STO-3G and 6-31G states that its numbers
were taken from the data of other programs
([`basis.md`](../design/basis.md#first-basis-sets)). The extent of the
comparison was decided by the owner on 2026-12-10 (option B; step 8 of the
[import procedure](../design/basis.md#import-procedure),
[owner decisions](../design/basis.md#owner-decisions-of-2026-12-10)):

- For the first four basis sets (STO-3G, 6-31G, cc-pVDZ, 6-31G\*), at import
  and before the commit, a reviewer other than the tool compares, for
  hydrogen and oxygen, every exponent and every contraction coefficient of
  the imported file with the tables of the publications that its reference
  file cites for these elements, and records the result in the table below,
  one row per basis set and version.
- A later basis set relies on the pinned version of the Basis Set Exchange,
  the SHA-256 of its files, and the automatic checks of the import tool and
  [`check-basis-data.py`](../../tools/check-basis-data.py); its row records
  "not compared with the publication". It is compared with the publication
  only when it is used for a published result or an acceptance result.
- On a disagreement neither record is preferred automatically: the errata,
  revision notes, and later versions are examined, the cause found (or that
  none was found) is recorded, and the owner decides.
- The comparison checks the transcription of the numbers. The stronger check,
  the reproduction of published total energies computed with these basis
  sets, is planned for M3.

The rules of the comparison:

- The comparison is of decimal values as printed. Where a publication gives
  the numbers in another form (for example exponents for a unit scale factor
  together with the scale factors of the element), the reviewer applies the
  relation the publication states and records it in the row; the reviewer
  does not use another program's files for the comparison.
- A difference only in the number of digits printed, agreeing to the digits
  of the publication, is recorded as agreement with the number of digits
  compared. Any other difference is recorded with its size and is reported to
  the owner; the set is not committed until the owner decides.
- The row records the range of the normalization sums of
  [`GBS-EQ-007`](../formulation/basis/gaussian-basis.md#gbs-eq-007) printed by
  the import tool for the H and O shells (owner decision Q8), as supporting
  evidence for [`GBS-AS-001`](../formulation/basis/gaussian-basis.md#gbs-as-001).
- The tables are not copied into the repository; the row names the
  publication, the table, and the page.

| Basis set, version | SHA-256 of the data file | Publications and tables compared (H, O) | Relation applied | Result | Normalization sums (H, O) | Reviewer, date |
| --- | --- | --- | --- | --- | --- | --- |
| STO-3G, BSE version 1 (2018-06-19, "Data from Gaussian09") | `6e9edeb7ae5ee1c4155dbc84b8bad9b74f07077f8136c7531f86d7f0d358b638` | [Hehre, Stewart, Pople (1969)](../references/bibliography.md#hehre-1969), J. Chem. Phys. 51, 2657: Table I, p. 2658, row K = 3 (the expansion for unit Slater exponent); Table IX, p. 2663 (standard molecular exponents) | From Eq. (2.1), p. 2658: each exponent is $\zeta^{2}$ times the unit-exponent value, and coefficients are unchanged. The scale factors come from the paper itself (Table IX): H K shell 1.24; O K shell 7.66, O L shell 2.25. The O 2s and 2p share their exponents (p. 2658) | All 6 H numbers and all 15 O numbers agree to the 6 significant digits of the paper. H $\alpha_{3}$: data$/1.24^{2}$ = 0.1098175, paper 0.109818; it agrees, but only just inside the rounding interval (difference $4.9 \times 10^{-7}$, half-unit $5 \times 10^{-7}$) | Import tool: H 1.000000000070; O 0.999999999980 to 1.000000000049. Agree with the reviewer's independent values (mpmath, 30 digits), 0.99999999998 to 1.00000000007 | Claude Opus 5.5 (AI assistant), 2026-12-10 |
| 6-31G, BSE version 1 (2018-06-19, "Data from Gaussian 09/GAMESS") | `8e4749c35ca02ea84bd798b87c6c14cd68f43fcefe56f60b4e1b22d3c9dfacda` | H: [Ditchfield, Hehre, Pople (1971)](../references/bibliography.md#ditchfield-1971), J. Chem. Phys. 54, 724: Table I, p. 725; Table IV, p. 726; Eq. (7), p. 725. O: [Hehre, Ditchfield, Pople (1972)](../references/bibliography.md#hehre-1972), J. Chem. Phys. 56, 2257: Table II, p. 2259; text on pp. 2258–2259 | Eq. (7): exponents are scaled by $\zeta^{2}$, and coefficients are unchanged. The scale factors come from Ditchfield 1971 Table IV: H 1.20 (inner) and 1.15 (outer); O 0.99 (inner valence) and 0.98 (outer valence). The 1972 paper, p. 2259, says it uses the factors of its Ref. 9 (= Ditchfield 1971) and that inner shells are unscaled. It also says, on p. 2258, that the H functions are the 4-31G ones. In the O sp shells, 2s and 2p share their exponents; the coefficients are $d_{2s}'$ and $d_{2p}'$ of the same table, and the outer sp shell has coefficient 1 | All 8 H numbers and all 25 O numbers agree to the 7 significant digits of the paper (one 1s shell of 6 primitives, one inner sp shell of 3, one outer sp shell of 1) | Import tool: H 0.999999999924 to 1.000000000000; O 0.999999999337 to 1.000000000070. Agree with the reviewer's independent values, 0.99999999934 to 1.00000000007 | Claude Opus 5.5 (AI assistant), 2026-12-10 |
| 6-31G\*, BSE version 1 (2018-06-19, "Data from Gaussian 09/GAMESS") | `32db0683ee4c93f512784e5a2dbbe9b7d408265b45d7b683740dae734c1b5e29` | As for 6-31G, plus [Hariharan, Pople (1973)](../references/bibliography.md#hariharan-1973), Theor. Chim. Acta 28, 213: pp. 215–216 | As for 6-31G. On O, one uncontracted d shell with $\alpha_{d} = 0.8$ (p. 216; the abstract on p. 213 gives the same value), using six Cartesian functions (p. 215). This matches `gto_cartesian` in the data file. H is unchanged (p. 215) | H and O s/sp shells are identical to the 6-31G file and agree as stated there. The O d exponent 0.8 agrees. There are no extra shells: H has 2 and O has 4 | Import tool: H 0.999999999924 to 1.000000000000; O 0.999999999337 to 1.000000000070 (the d shell 1.000000000000). Agree with the reviewer's independent values, 0.99999999934 to 1.00000000007 | Claude Opus 5.5 (AI assistant), 2026-12-10 |
| cc-pVDZ, BSE version 1 (2018-10-03, "Data from ccRepo/Grant Hill") | `43f9f29ae3e2a129cdc2917507b738931bd2c86e8bf11e25d456cc3ad1f8c315` | [Dunning (1989)](../references/bibliography.md#dunning-1989), J. Chem. Phys. 90, 1007: Table VII, p. 1014; Table IX, p. 1018; Table X, p. 1019; Table XI, p. 1020; text on pp. 1017, 1020, 1022; Ref. 29, p. 1022 | No scaling is applied. Structure: O is (9s4p1d)→[3s2p1d] (Table X; p. 1022). H is (4s)→[2s], "the (4s) set should be contracted to [2s]" (p. 1022), plus the (1p) exponent of Table XI. In the general contraction, the contracted functions are the atomic HF orbitals over all primitives (pp. 1017, 1009). The most diffuse s and p primitives are added uncontracted (pp. 1017, 1022; Ref. 34). The data matches this: the uncontracted functions are O s 0.3023, O p 0.2753 and H s 0.122. The d and p polarization functions are spherical (Ref. 29) | **Partial comparison.** Of the H and O numbers, the paper prints only 6, and 5 of them agree: O s 0.3023 and 1.013, O p 1.046 (Table VII), O d 1.185 (Table IX), H p 0.727 (Table XI). One disagrees: O p 0.2753 in the data against 0.2754 in Table VII, p. 1014, where the (4p) set augments a (16s7p) calculation; unresolved ([below](#cc-pvdz-oxygen-p-exponent)). The paper does not print the rest, so it could not be compared: O s 11720, 1759, 400.8, 113.7, 37.03, 13.27, 5.025; O p 17.70, 3.854; H s 13.01, 1.962, 0.4446, 0.122; and every s and p contraction coefficient. The H (4s) set is from van Duijneveldt, IBM Res. Rep. RJ 945 (1971), Ref. 27 of the paper, which the reviewer did not have. The paper is inconsistent about the set: (9s5p1d) on p. 1017, (9s4p1d) in Table X (p. 1019) and on p. 1022; the data has 4p. **Committed unchanged by owner decision of 2026-12-10** | Import tool: H 1.000000000000 to 1.000001016923; O 0.999999295019 to 1.000000352382. Agree with the reviewer's independent values, 0.99999930 to 1.00000102 (deviations of about $10^{-6}$ fit coefficients printed to 6 digits) | Claude Opus 5.5 (AI assistant), 2026-12-10 |

<a id="cc-pvdz-oxygen-p-exponent"></a>
**cc-pVDZ, oxygen, most diffuse $p$ exponent (unresolved).** The data file has
`2.753000E-01`; Dunning (1989), Table VII, p. 1014, prints 0.2754 for the
(4p) Hartree–Fock set, in both the (1p) row and the (2p) row, checked by the
reviewer on the page image. The difference is $-1.0 \times 10^{-4}$ absolute
and $-3.6 \times 10^{-4}$ relative, one unit in the last printed digit. Three
explanations remain, none established:

1. rounding: the underlying value may lie near 0.27535 and have been rounded in
   opposite directions in the two records (the next exponent, 1.046, agrees
   exactly);
2. the sets may differ slightly: Table VII uses the (4p) set to augment a
   (16s7p) calculation, a different context from cc-pVDZ, and the paper does
   not print the (4p) set of cc-pVDZ itself;
3. a typing error in the paper, or a change in the lineage of the data: the
   revision description of the data is "Data from ccRepo/Grant Hill", it
   records no revision of this value, and no erratum of the paper was found.

Following the rule that neither record is preferred automatically, the owner
decided on 2026-12-10 to commit cc-pVDZ version 1 unchanged and to keep the
difference recorded as unresolved. The planned M3 reproduction of published
total energies with cc-pVDZ is the stronger check.

Limits of the comparison:

- The STO-3G and 6-31G files carry about 10 significant digits, more than the
  papers print; the extra digits come from the program data named in the
  revision description and could not be checked. Only the printed digits
  were compared.
- The SHA-256 of each data file in the table equals that of its provenance
  record, and for H and O each reference file cites the publications
  compared.
- The data were imported by an AI assistant (the `imported_by` of the
  provenance records) and compared by the same AI model in a separate run;
  the reviewer computed the normalization sums independently of the tool
  (mpmath at 30 digits), but the independence of the two runs is limited.

<a id="mathematical-correctness"></a>
## Mathematical correctness

A symbolic program, `tools/symbolic/verify_gaussian_basis.py` (SymPy, exact
arithmetic), checks each transformation of
[`gaussian-basis-functions.md`](../derivations/basis/gaussian-basis-functions.md)
separately. Its header states the assumptions: exponents positive symbols,
powers nonnegative integers, $0 \le \ell \le 6$.

- `GBS-TR-001`: for every power triple with $\ell \le 6$ and a positive symbol
  $\xi$, the exact integral of $G_{\mathbf a}^2$ equals
  [`GBS-EQ-103`](../derivations/basis/gaussian-basis-functions.md#gbs-eq-103),
  and $\mathcal N_{\ell}^2 \mathcal C_{\mathbf a}^2$ times it simplifies to 1.
- `GBS-TR-002`: for three primitives with rational exponents and coefficients
  of both signs and $\ell = 0, \ldots, 6$, the exact norm of the contracted
  function equals [`GBS-EQ-107`](../derivations/basis/gaussian-basis-functions.md#gbs-eq-107),
  independently of the component.
- `GBS-TR-003`: [`GBS-EQ-114`](../derivations/basis/gaussian-basis-functions.md#gbs-eq-114)
  minus the real or imaginary part of
  [`GBS-EQ-108`](../derivations/basis/gaussian-basis-functions.md#gbs-eq-108)
  scaled by [`GBS-EQ-111`](../derivations/basis/gaussian-basis-functions.md#gbs-eq-111)
  is the zero polynomial for every $\ell \le 6$, $m$.
- `GBS-TR-004`: every $\mathsf S_{\ell m}$ is harmonic, and the exact
  Gaussian-weighted integrals of $\mathsf S_{\ell m} \mathsf S_{\ell m'}$ equal
  $\delta_{m m'}$ times that of $x^{2\ell}$; this checks
  [`GBS-EQ-115`](../derivations/basis/gaussian-basis-functions.md#gbs-eq-115)
  without spherical harmonics.
- `GBS-TR-005`: for a one-primitive shell of each $\ell \le 6$,
  $\mathsf U^{(\ell)T} S^{\mathrm{cart}} \mathsf U^{(\ell)}$ equals the
  identity exactly, with $S^{\mathrm{cart}}$ the exact Cartesian overlap block.

It is registered with CTest as `symbolic-gaussian-basis`; without SymPy it
exits with status 77 and is reported as skipped, as `symbolic-system` is.

<a id="implementation-correctness"></a>
## Implementation correctness

All tests run for every enabled real type, in the plain and the hostile
environment ([`README.md`](README.md#hostile-environment)). Expected values
come from a generator, `tools/reference/basis-test-values.py`, which uses
Python `fractions` and SymPy for exact values and `mpmath` for
high-precision ones, does not call MahoQC, and writes a header of test data,
as the generators of M0 and M1 do.

<a id="orders"></a>
### Orders

- `cartesian_components(l)` for $\ell \le 6$ equals the list the generator
  builds by sorting all triples of degree $\ell$ by decreasing $a_x$, then
  decreasing $a_y$ (owner decision 2 as stated, not
  [`GBS-EQ-003`](../formulation/basis/gaussian-basis.md#gbs-eq-003)); and
  `pos(a)` of [`GBS-EQ-003`](../formulation/basis/gaussian-basis.md#gbs-eq-003)
  is the index in that list.
- `spherical_components(l)` equals $\ell, \ell - 1, \ldots, -\ell$.

<a id="transformation-matrices"></a>
### Transformation matrices

- Every entry of $\mathsf U^{(\ell)}$, $\ell \le 6$, against the exact value
  $q_1 \sqrt{q_2}$ computed by the generator from SymPy polynomial expansion
  of [`GBS-EQ-009`](../formulation/basis/gaussian-basis.md#gbs-eq-009) (a
  different route from the integer accumulation of the design), evaluated at
  the working precision with `mpmath` and rounded once. Tolerance
  (floating-point): $4\varepsilon_p/(1 - 4\varepsilon_p)$ relative, with
  $\varepsilon_p = 2^{-p}$, from [`basis.md`](../design/basis.md#solid-harmonic-transformation);
  exact zeros exactly.
- $\mathsf U^{(0)} = (1)$ and $\mathsf U^{(1)}$ is the permutation
  $x, y, z \to x, z, y$, exactly.

<a id="normalization"></a>
### Normalization

- $\mathcal N_{\ell}(\xi)$, $\mathcal C_{\mathbf a}$, and
  $\mathcal N^{\mathrm c}$ for $\ell \le 6$ and exponents from $10^{-3}$ to
  $10^{7}$, against `mpmath` values of the closed forms at 100 digits,
  rounded once. Tolerances (floating-point): the bounds of
  [`basis.md`](../design/basis.md#precision); for $\mathcal N^{\mathrm c}$
  the bound uses the condition number of the sum, computed by the generator.
- Independently of the closed forms: the self-overlap of every contracted
  Cartesian and solid-harmonic function, computed by `integrals`, is 1
  within the bound of [`integrals.md`](integrals.md#tolerances)
  ([`GBS-EQ-018`](../formulation/basis/gaussian-basis.md#gbs-eq-018)).

<a id="shells-from-data-and-input"></a>
### Shells from data and input

- An entry with one angular momentum and three columns gives three shells in
  column order; an entry with angular momenta $(0, 1)$ and two columns gives
  an $s$ and a $p$ shell; any other combination is rejected.
- Primitives with zero coefficient text are omitted, in every type, and a
  column of zeros is rejected; `primitive_count` in the output is the number
  of primitives after the omission.
- `function_type` of a shell in the output is the text of the data entry's
  member, unchanged, and `null` for inline shells and for entries without it.
- The order of shells for a molecule with repeated elements follows
  [`GBS-DEF-002`](../formulation/basis/gaussian-basis.md#gbs-def-002).
- Every row of the error table of [`basis.md`](../design/basis.md#validation-and-errors):
  kind, location, and message.

<a id="data-files"></a>
### Data files

For every basis set in `index.json`: the SHA-256 of the file equals its
provenance record; the record has every member of
[`basis.md`](../design/basis.md#basis-set-data), including the terms; every
entry has the expected structure, positive exponents, and a nonzero
coefficient in every column; and the condition number of the normalization
sum of every shell is reported. The configure-time check of the embedded data
is tested by a build with a modified copy, which must fail (part A).

In part C, with the data read at run time
([`basis.md`](../design/basis.md#basis-set-data); adopted by the owner on
2026-12-10), the configure-time check and its tests (`basis-data-embedding`,
`basis-data-embedding-modified`, `basis-embedded_data`) are removed, and the
data test `tools/check-basis-data.py` checks, for the source data directory
and for the fixtures:

- every record against version 2 of the provenance record: every member
  present, no other member, `name` and `file` equal to the index entry,
  `bse` equal to the data file's members, the SHA-256 of the data file and of
  the reference file, `terms.license_sha256` equal to the SHA-256 of
  `BSE-LICENSE.txt`, `doi` and `doi_verified_on` present together,
  `retrieval.method` `bse_api` with a `url` that the URL policy of the import
  tool accepts and `obtained` `null`, or `file` with `url` `null` and a
  nonempty `obtained`;
- the index: keys in lower case and in increasing byte order, distinct file
  names, each the stem rule of [`basis.md`](../design/basis.md#names-and-files)
  applied to its key;
- the directory: `README.md`, `BSE-LICENSE.txt`, and `index.json` present,
  and every other file one of the three files of an indexed basis set, so
  that no unrecorded file is installed;
- the files: the structure, exponents, columns, function types, and angular
  momenta as in step 4 of the import procedure, the size limits of
  [`basis.md`](../design/basis.md#reading-a-basis-set), and the condition
  numbers.

The stored fixture `tests/fixtures/basis-data/modified/` and its test
`basis-data-records-modified-fixture` are removed in part C. They are
replaced by a test that copies `tests/fixtures/basis-data/valid/` into a
temporary directory, changes one digit of an exponent of the data file, and
runs `check-basis-data.py` on the copy through
[`MahoqcExpectFailure.cmake`](../../cmake/MahoqcExpectFailure.cmake), which
passes only when the check fails with the SHA-256 message; faults are thus
made at test time, as in [Data directory and reading](#data-directory-and-reading).

In part C, `.gitattributes` marks the data files, the reference files, and
the license as `-text` (approved by the owner on 2026-12-10), and the repository policy check verifies
it.

<a id="data-directory-and-reading"></a>
### Data directory and reading

Planned for part C (the design adopted by the owner on 2026-12-10, with the
details approved on 2026-12-10) and made in part C
([Implementation record, part C](#implementation-record-part-c)), testing
[Finding the data directory](../design/basis.md#finding-the-data-directory),
[Reading a basis set](../design/basis.md#reading-a-basis-set), the
[Output record](../design/basis.md#output-record), and the
[Network rules](../design/basis.md#network-rules). The fixture data
directory `tests/fixtures/basis-data/valid/` gains a license file, a reference
file, and a version-2 record; each faulty directory is made by the test from
a copy of it in a temporary directory, with one change, so that the faults
are not stored as separate fixtures. The oracle of each test is the stated
rule, not the reader: the expected SHA-256 values are computed by Python's
`hashlib`, and the expected kind, location, and message are those of the
tables.

No test depends on file permissions: a test that removes read permission is
unreliable when the tests run as root, as they can in CI containers, so the
"cannot be read" rows are tested with missing files and with files that are
not regular files. Every test is registered with `MAHOQC_BASIS_DATA_DIR`
unset through `ENVIRONMENT_MODIFICATION`, or set by the test itself
([`basis.md`](../design/basis.md#finding-the-data-directory)); one test runs
the CTest registration check below.

Unit tests of `basis` (C++, every enabled real type, plain and hostile
environment), through the function that applies the rule to a given
environment value, executable path, and relative data path, through the
reader of one basis set, and through the data-use record:

| Case | Expected |
| --- | --- |
| Variable set to an absolute existing directory | That directory, source `environment`, whatever the executable path |
| Variable unset, executable path given | `<executable directory>/<relative data path>`, source `executable`, for the default `../share/mahoqc/basis/bse` and for a non-default relative path such as `../../share/mahoqc/basis/bse` |
| Variable set but empty; set to a relative path | `io_failure`, its message, no other location tried |
| Variable unset and executable path unknown: none given, a relative path, a path ending in ` (deleted)` | `io_failure`, its message |
| Directory missing; a regular file in its place | `io_failure`, message naming the path and the source |
| `index.json` missing | `io_failure` |
| `index.json`, the record, or the data file replaced by a directory or by a FIFO | `io_failure`, "not a regular file"; the FIFO case returns without blocking |
| Data file a sparse file of $2^{26} + 1$ bytes; `index.json` of $2^{20} + 1$ bytes | `io_failure`, "larger than" with the limit; the sparse file costs no disk space or reading time |
| Index not an object; a key with an upper-case letter; a value that is not a plain file name, ends in `.provenance.json`, or repeats another | `invalid_input`, index message with the detail |
| Name not in the index; empty index | `invalid_input`, list of names; `none` |
| Name given in mixed case | Found |
| Record missing; record not valid JSON; wrong schema name or version; `name` or `file` differing from the index; `sha256` not 64 lower-case hexadecimal digits | `io_failure` for the missing record, otherwise `invalid_input` with the record message |
| Data file missing | `io_failure` |
| One digit of an exponent changed (hash mismatch) | `invalid_input`, message with both SHA-256 values; no basis built |
| Data file truncated (corrupted, also invalid JSON) | The hash-mismatch message, not a JSON error (order of the checks) |
| Corrupted data file with a record rewritten to match it | `invalid_input`, malformed-data message with line and column |
| Schema type not `complete`; `name` or `version` differing from the record | `invalid_input`, malformed-data message |
| Schema version `0.2` | `unsupported` |
| Element of the molecule absent from `elements` (unknown element for the basis set) | `invalid_input`, "has no functions", as in part A |
| Entry with function type `sto` for an element of the molecule; the same entry for an element not in the molecule | `unsupported`; not examined, the basis is built |
| A malformed entry for an element not in the molecule | Not examined, the basis is built |
| Reference file and license file deleted from the copy | The basis is built; neither file is read at run time |
| Data-use record: inline shells; variable invalid; directory missing; hash mismatch; schema version `0.2` (after the hash check); element without functions | Directory `null`, files `[]`; directory `null`, files `[]`; directory set, files `[]`; directory set, files `[]`; directory set, the file listed; directory set, the file listed |
| The valid fixture | The shells of part A ([Shells from data and input](#shells-from-data-and-input)), and the SHA-256 and names of the data-use record |

Tests of `mahoqc-integrals` (the Python test program of the executable,
binary32 and binary64):

| Case | Expected |
| --- | --- |
| Variable set to the fixture directory, `basis.name` the fixture set | Success; `provenance.data_files` holds the one entry with the SHA-256 computed by `hashlib`; `run.data_directory` is the fixture path with source `environment` |
| The same, with the fixture directory copied to a second path | Output identical outside the `run` record |
| Variable unset, executable of the build tree, a name not in the index | `run.data_directory` is `<build>/<datadir>/mahoqc/basis/bse`, source `executable`; an unknown-name error listing the names of the index of that directory, read by the test (`none` when the index is empty) |
| Inline shells with the variable set to a missing directory | Success; `provenance.data_files` is `[]`, `run.data_directory` is `null` |
| Variable set to a missing directory, `basis.name` given | Error document, `io_failure` at `basis.name`, exit status 1; `run.data_directory` is the missing path, `provenance.data_files` is `[]` |
| Hash mismatch | Error document, `invalid_input` at `basis.name`; `provenance.data_files` is `[]`, `run.data_directory` set |
| Element without functions in a verified file | Error document, `invalid_input`; `provenance.data_files` lists the file |
| Input that is not valid JSON | Error document; `provenance.data_files` is `[]`, `run.data_directory` is `null` |
| Variable set to a directory whose path holds a byte that is not valid UTF-8 | `run.data_directory.path` written through `io::visible_text`, with U+FFFD in place of the byte; the document is valid JSON |

Build, installation, and CTest registration:

| Test | Expected |
| --- | --- |
| `cmake --install` of the build into a temporary prefix, then the installed `mahoqc-integrals` with the variable unset | The data directory `<prefix>/<datadir>/mahoqc/basis/bse` is used; it contains `README.md` and `BSE-LICENSE.txt` and passes `check-basis-data.py`. The installed tree moved to another prefix gives the same output outside the `run` record. With no imported basis set the run is an unknown name, whose error message states the data directory; the two error documents are then compared with the prefix in their text replaced by a placeholder (clarified in implementation, M2 part C) |
| A second installation into the same prefix after a file was added to the installed data directory | The added file is gone ([`basis.md`](../design/basis.md#data-directory)) |
| The build-tree copy after a file of a copy of the source directory is removed (a scratch configuration of the copy step only, not of the project) | The file is gone from the copy |
| The CMake function that checks the install directories, run with `cmake -P` for absolute `CMAKE_INSTALL_BINDIR`, absolute `CMAKE_INSTALL_DATADIR`, a component `..`, and `BUILD_SHARED_LIBS` true | Each fails with its message (through `MahoqcExpectFailure.cmake`); the default values pass and give `../share/mahoqc/basis/bse`, and `bin/x86_64` with `share` gives `../../share/mahoqc/basis/bse`. No reconfiguration of the project is needed |
| Every registered test of the project (read from `ctest --show-only=json-v1`) | Has an `ENVIRONMENT_MODIFICATION` entry for `MAHOQC_BASIS_DATA_DIR`, `unset:` unless the test sets it |

Import tool (`tests/test_import_basis_set.py`, Python, no network):

| Test | Expected |
| --- | --- |
| `--offline --from-file` on the fixture files into a temporary directory | Files stored byte for byte, record passing `check-basis-data.py` with `retrieval.method` `file`, `url` `null`, and `obtained` the given text; index entry inserted in order; no `doi` in the record; a normalization sum printed for every shell |
| A version, name, or schema version differing from the file; a name already in the index; a missing `BSE-LICENSE.txt`; one element with $\ell = 7$ in an otherwise valid file | Refused with a message, nothing written (no partial import) |
| The tool file differing from the commit of the repository (a scratch Git repository) | Refused, nothing written |
| URL policy: the URLs of the three kinds of request, including names with `*` and `+` | Accepted, with `%2A` and `%2B` in the path |
| URL policy: `http` scheme; another host; a subdomain; an IP address; a trailing dot; user information; a port other than 443; a path outside the allowed prefixes; a `LICENSE` path with a commit that is not 40 lower-case hexadecimal digits; a fragment | Refused |
| Redirect handler: each status 301, 302, 303, 307, 308, to an `https` URL of the same host and to an `http` URL | Failure with the status and the target; nothing requested (a fake request object, no socket) |
| Response URL differing from the requested URL | Failure |
| TLS context | `verify_mode` is `ssl.CERT_REQUIRED` and `check_hostname` is true |
| Proxy handling with `https_proxy` set in the test's copy of the environment | No proxy without `--proxy-from-environment`; that proxy with it |
| Size limit with a fake response of the limit plus one byte, and with a `Content-Length` above the limit | Failure |
| Parsing: a duplicate key, `NaN`, invalid UTF-8 | Failure |
| Comparison with a fake Crossref record (clarified in implementation, M2 part C) | Agrees when the record's `DOI` equals the requested DOI with another letter case, its title carries markup tags, and its print year differs from its online year; an article number in place of a page range is compared with the first page; differs for another DOI or no DOI, another title, volume, or article number, or a year that is the online year |
| Step 5 with a fake opener: a matching record; a query answered with a redirect (raised by the tool's redirect handler); a failed query; a record that differs; `--offline` | The DOI recorded with `doi_verified_on` only for the matching record; otherwise recorded without `doi`, listed as unverified, and the import continues; nothing requested with `--offline` |
| Summary at the end of an import (`--offline`, a reference with a DOI and two without) | The summary lists the unverified DOI and the entries without a DOI |
| `doi_verified_on` of the Basis Set Exchange publication | The date stated by its bibliography entry; an entry without a valid date, or no bibliography, refused |

Run time ([`README.md`](README.md#test-run-time)): the unit tests read files
of a few kilobytes and take well under a second (the sparse file is never
read beyond its size check); the tests of the executable add about fifteen
process runs on a molecule of one or two atoms; the installation tests install
the build twice (a copy of files, seconds) and run the executable twice; the
install-directory check runs `cmake -P` a few times, without configuring the
project, so that it adds no compiler or library detection; the import-tool
tests use no network and no process other than the scratch Git repository.
Each test stays far below 30 s in every configuration, the sanitizer build
included, and no test needs the label `long`. Retrieval from the Basis Set
Exchange and the Crossref check of DOIs are not tests: they need the network
and are run by the importer only.

## Regression cases and samples

The `basis` module is exercised by the cases and samples of `mahoqc-integrals`
([`integrals.md`](integrals.md#regression-cases-and-samples)); the output
member `results.basis` (counts and shell list) is compared exactly as integer
results.

<a id="implementation-record"></a>
## Implementation record

Part A of the M2 implementation (the `basis` module without the integrals)
exists, and its tests pass (2026-12-09) with GCC in Debug with address and
undefined-behaviour sanitizers (`binary32`, `binary64`), with Clang in Release
(`binary32`, `binary64`), and with GCC in Debug with sanitizers and in Release
with all four types (`binary128` and `mpfr` at 256 bits added):

| Test (CTest name) | File | Plan items |
| --- | --- | --- |
| `symbolic-gaussian-basis` | [`verify_gaussian_basis.py`](../../tools/symbolic/verify_gaussian_basis.py) | [Mathematical correctness](#mathematical-correctness): `GBS-TR-001` to `GBS-TR-005` |
| `basis-components` | [`test_components.cpp`](../../modules/basis/tests/test_components.cpp) | [Orders](#orders), [Transformation matrices](#transformation-matrices), [Normalization](#normalization) (closed forms) |
| `basis-basis_set` | [`test_basis_set.cpp`](../../modules/basis/tests/test_basis_set.cpp) | [Shells from data and input](#shells-from-data-and-input), including every row of the error table and the order of the checks |
| `basis-embedded_data` (removed in part C) | `test_embedded_data.cpp` | [Data files](#data-files): the structure of every embedded file, checked by the C++ reader; the number of embedded basis sets equals the number of entries of `index.json`, which CMake reads and passes to the test |
| `basis-data-records`, `basis-data-records-valid-fixture`, `basis-data-records-modified-fixture` (the last removed in part C) | [`check-basis-data.py`](../../tools/check-basis-data.py) | [Data files](#data-files): records, SHA-256, structure, condition numbers, independent of the C++ reader |
| `basis-data-embedding`, `basis-data-embedding-modified` (removed in part C) | `cmake/MahoqcBasisData.cmake` run as a script | [Data files](#data-files): the configure-time check accepts a matching file and fails on a modified copy |

The two tests of a modified fixture run through
[`MahoqcExpectFailure.cmake`](../../cmake/MahoqcExpectFailure.cmake), which
passes only when the command exits with a nonzero status and its output
contains the stated message. In `basis-basis_set`, the malformed-data cases
of a non-positive exponent and of a column of zeros are checked with their
full message, including the `<detail>` of
[`basis.md`](../design/basis.md#validation-and-errors); the normalization sum
that is not finite is checked in `binary32` with an inline coefficient of
$10^{20}$; and the fixture has elements with an effective core potential and
no electron shells, or an empty list of them, which give "has no functions"
because that check precedes the check of the potential.

The C++ tests also run in the hostile environment (`-hostile-environment`).
Their reference data are in
[`reference_values.hpp`](../../modules/basis/tests/reference_values.hpp),
regenerated with
`python3 tools/reference/basis-test-values.py --header > modules/basis/tests/reference_values.hpp`
(about one second; a regeneration on 2026-12-09 reproduced the file byte for
byte). Exponents and coefficients of the reference shells are dyadic
rationals of at most 24 significant bits, chosen for the tests, so that every
type stores them exactly. Each comparison applies a first-order bound
$b = c \varepsilon_p$ of [`basis.md`](../design/basis.md#precision) as
$b/(1 - b) + 2\varepsilon_p$ relative, the two extra units covering the
rounding of the reference to the type and of the tolerance product; the
bound of $\mathcal N^{\mathrm c}$ uses the generator's condition number.
The basis-set data of the tests are fixtures written for the tests, in the
test source and in [`tests/fixtures/basis-data/`](../../tests/fixtures/basis-data/README.md);
their numbers are not taken from any published basis set.

Part B of the M2 implementation adds the second item of
[Normalization](#normalization): the self-overlap of contracted functions,
computed by `integrals`, is compared with 1 (diagonal, both kinds) and with 0
(off the diagonal of the solid-harmonic block) within the tolerance of each
element, for one shell of three primitives with coefficients of both signs
for each $\ell = 0, \ldots, 6$ and for the shells of the whole test bases, in
`integrals-contracted` and `integrals-invariants`
([`integrals.md`](integrals.md#implementation-record)).

<a id="implementation-record-part-c"></a>
### Part C: the run-time data directory and the imported data

Part C replaces the embedding of part A by the data directory read at run time
([`basis.md`](../design/basis.md#basis-set-data)) and imports the first four
basis sets. Its tests pass (2026-12-10) in the four configurations of part B
(GCC Debug with ASan and UBSan, binary32 and binary64; Clang Release; GCC
Debug with sanitizers and GCC Release, both with binary128 and `mpfr`):

| Test (CTest name) | File | Plan items |
| --- | --- | --- |
| `basis-data_directory` (and `-hostile-environment`) | [`test_data_directory.cpp`](../../modules/basis/tests/test_data_directory.cpp) | [Data directory and reading](#data-directory-and-reading), unit tests: every row of the table, through `find_data_directory`, `read_data_file`, `read_basis_set`, and `make_basis_set` with the data-use record; the faults are made in copies of the fixture in temporary directories |
| `basis-basis_set` (and `-hostile-environment`) | [`test_basis_set.cpp`](../../modules/basis/tests/test_basis_set.cpp) | [Shells from data and input](#shells-from-data-and-input) through `detail::make_basis_set` with data already read; malformed data now `invalid_input` at `basis.name`; Slater-type functions and unknown function types |
| `mahoqc-integrals-executable` (and `-hostile-environment`) | [`test_mahoqc_integrals.py`](../../apps/integrals/tests/test_mahoqc_integrals.py) | The tests of `mahoqc-integrals` of [Data directory and reading](#data-directory-and-reading) |
| `basis-data-installation` | [`test_basis_data_installation.py`](../../tests/test_basis_data_installation.py) | Installation into a temporary prefix, the moved tree, the second installation, and the mirror of the build-tree copy in a scratch project of [`MahoqcDataMirror.cmake`](../../cmake/MahoqcDataMirror.cmake) |
| `install-dirs-default`, `install-dirs-deeper-bindir`, `install-dirs-absolute-bindir`, `install-dirs-absolute-datadir`, `install-dirs-parent-component`, `install-dirs-parent-component-datadir`, `install-dirs-shared-libraries` | [`MahoqcInstallDirs.cmake`](../../cmake/MahoqcInstallDirs.cmake) run with `cmake -P` | The check of the install directories and the relative data path |
| `basis-data-environment` | [`test_ctest_environment.py`](../../tests/test_ctest_environment.py) | Every registered test has `MAHOQC_BASIS_DATA_DIR=unset:` in `ENVIRONMENT_MODIFICATION` ([`MahoqcTestEnvironment.cmake`](../../cmake/MahoqcTestEnvironment.cmake)) |
| `basis-import-tool-tests` | [`test_import_basis_set.py`](../../tests/test_import_basis_set.py) | The import tool without the network: every row of the table |
| `basis-data-records`, `basis-data-records-valid-fixture`, `basis-data-records-modified-copy` (with its setup `basis-data-records-modified-copy-setup`) | [`check-basis-data.py`](../../tools/check-basis-data.py), [`make-modified-copy.cmake`](../../tests/fixtures/basis-data/make-modified-copy.cmake) | [Data files](#data-files): version 2 of the record, the index, the directory, the files, and a copy of the fixture with one digit changed at test time |
| `repository-policy` | [`check-repository-policy.sh`](../../tools/check-repository-policy.sh) | The attribute `-text` of the data, reference, and license files ([`.gitattributes`](../../.gitattributes)) |

The oracle of the SHA-256 values in `test_data_directory.cpp` is Python's
`hashlib` (values written into the test with the command that produced them);
the SHA-256 of `io` is used there only to make a changed fixture consistent
with its record. The unit test checks the messages of
[`basis.md`](../design/basis.md#reading-a-basis-set) in full, except the reason
given by the operating system for a missing file, of which it checks the
prefix `Cannot read <path>: `.

The four basis sets were imported on 2026-12-10 with
[`import-basis-set.py`](../../tools/import-basis-set.py) (data in
[`modules/basis/data/bse/`](../../modules/basis/data/bse/README.md)).
`check-basis-data.py` reports for them 404 (STO-3G), 298 (6-31G), 332
(6-31G\*), and 345 (cc-pVDZ) shells, with largest condition numbers of the
normalization sum of 3.44, 2.28, 2.28, and 21.9. The normalization sums printed
by the import tool lie between 0.9999971 and 1.0000043 for every shell of the
four sets, which supports
[`GBS-AS-001`](../formulation/basis/gaussian-basis.md#gbs-as-001) (owner
decision Q8). The imports were run from a clean checkout of the repository
commit `1c2ba30e62a505af0ed3deee8feb17c90b00352d`, which holds the import tool
unchanged since it was added; that commit is the `tool_revision` of the four
provenance records. The data and reference files are byte-identical to those
of the first, trial import of the same day, whose SHA-256 values they were
checked against. The comparison with the original publications is recorded
in [Source fidelity of imported data](#source-fidelity-of-imported-data).

Not yet done:

- the difference in the oxygen $p$ exponent of cc-pVDZ
  ([above](#cc-pvdz-oxygen-p-exponent)) is unresolved, and most cc-pVDZ
  numbers for H and O are not printed in the publication; the set is
  committed unchanged by owner decision of 2026-12-10;
- the reproduction of published total energies with these basis sets, the
  stronger check of the data, is planned for M3.
