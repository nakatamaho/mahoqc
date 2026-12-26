# Verification of `io`

Status: M0. This record covers the [`io`](../../modules/io) module: the JSON
reader and writer, SHA-256, the XYZ reader, the input document, the output
document, and side-car files, specified in
[`input-output-schema.md`](../design/input-output-schema.md),
[`side-car-format.md`](../design/side-car-format.md),
[`runtime-model.md`](../design/runtime-model.md#errors), and
[`scalar-types.md`](../design/scalar-types.md#output). `io` implements no MahoQC
equation. What is verified is implementation correctness against the formats
those documents and the cited standards define.

Every test runs for every real type enabled in the build, and for its complex
type where complex values apply, once in a plain environment and once in the
hostile environment of [`README.md`](README.md#hostile-environment)
(environment variables of gmpfrxx_mkII, and the C locale `de_DE.UTF-8` made
the locale of the process with `setlocale`). The hostile run is reported as
skipped, not passed, when that locale is not installed.

## Oracles

No expected value was taken from another program's source, from a standard's
test vectors, or from the code under test. The generated values come from
[`io-test-values.py`](../../tools/reference/io-test-values.py), which writes
[`reference_values.hpp`](../../modules/io/tests/reference_values.hpp); the
command is stated in both files.

### SHA-256

[`test_sha256.cpp`](../../modules/io/tests/test_sha256.cpp) compares digests
with Python's `hashlib`, an implementation independent of MahoQC's. The messages
are defined by a formula (byte $j$ is $(131 j + 17) \bmod 256$) and have the
lengths 0, 1, 3, 55, 56, 57, 63, 64, 65, 119, 120, 127, 128, 129, 1000, and
1000003 bytes, which put the end of the message and its length field on both
sides of every block boundary of the padding rule of
[FIPS 180-4](../references/bibliography.md#fips-180-4). Each message is also
hashed in pieces of every size from 1 to 130 bytes, so that the incremental
interface is checked at every offset within a block.

The constants of the algorithm are not transcribed: the implementation computes
them at compile time from their definition in that standard (the first 32 bits
of the fractional parts of the square and cube roots of the first primes) by
exact integer arithmetic. A wrong constant would change every digest above.

### Side-car files

[`test_sidecar.cpp`](../../modules/io/tests/test_sidecar.cpp) writes a file of
known values for each type and compares its bytes with bytes the generator
computes by a different route: each decimal is rounded to the nearest value of
the format, ties to even, in exact rational arithmetic, and encoded by the
definition of the interchange formats of
[IEEE 754](../references/bibliography.md#ieee-754-2019) (sign, biased exponent,
trailing significand, least significant byte first). For binary32 and binary64
the generator also checks its encoding against Python's `struct` module. The
values are `1`, `-0`, `-3.25`, `0.5`, `0.1`, `-1e+30`, `6.02214076e23`, `1e-5`,
and, for the IEEE types, the largest finite value, minus the smallest normal
value, and the smallest subnormal value. Complex files pair consecutive values.
For `mpfr` at 256 bits the expected text file is formed by rounding to 256 bits
and then exactly to 79 significant decimal digits. The SHA-256 written in the
description is compared with `hashlib`'s digest of the expected bytes.

Each file and each inline array is read back and compared with the written
values bit for bit (byte comparison for the IEEE types; the full decimal text,
which identifies the value and the sign of zero, for `mpfr`), including
negative zero and subnormal numbers.

### Shortest binary64 form

The inline binary64 numbers are compared with the shortest decimals that read
back to the same value, obtained from Python's `repr` of `float` and rewritten
in the scientific form of
[`scalar-types.md`](../design/scalar-types.md#output).

### Grammars and documents

The JSON, XYZ, input, and output tests compare with expectations worked out by
hand from the grammar of [RFC 8259](../references/bibliography.md#rfc-8259) and
from the design documents: the accepted and rejected texts, the decoded strings
(UTF-8 of escaped and surrogate-pair characters), the line and column of each
syntax error, the location of each schema error, the bytes of written
documents, and the exact decimal of the wall time from a nanosecond count. The
`version` of the provenance must be a date or `unknown`, followed by the milestone read from the text of
the top-level `CMakeLists.txt` at configure time, not from `MAHOQC_MILESTONE`,
which produced it (the date itself is covered by [Version text](#version-text)); the `mplapack` entry is compared with the cache variable
`MAHOQC_MPLAPACK_REVISION`. The provenance test supplies its own description
and thread count of the BLAS and LAPACK library, since `io` takes them from the
executable and does not link `linalg`. The
inline geometry test converts 1.058354421088 angstrom, which is exactly twice
the CODATA 2022 Bohr radius in angstrom, and expects 2 bohr within
$3 \epsilon$ relative: five roundings of at most $\epsilon / 2$ each enter the
result (the coordinate, the Bohr radius, and $10^{-10}$ when read, the quotient
that forms the factor, and the final division). Coordinates in bohr are compared
exactly with the value of their text.

## Malformed input

The tests reject, with kind `invalid_input` and the expected location:

- invalid UTF-8 (lone continuation bytes, truncated sequences, overlong forms,
  encoded surrogates, values above U+10FFFF), a byte order mark, escapes of lone
  surrogates, unescaped control characters;
- numbers outside the JSON grammar, NaN and infinity in every spelling, numbers
  beyond the range of the working type, and nonzero numbers that round to zero;
- duplicate keys, keys outside the key grammar, unknown keys at every level,
  missing required keys;
- nesting beyond the depth limit, including a million open brackets;
- wrong units, element symbols, shapes, integer fields given as reals or
  strings, integers beyond 64 bits, a wrong schema name or version, a schema
  record that is not first;
- XYZ files with a wrong atom count, blank lines before the last atom, extra
  text, separators other than spaces and tabs, and malformed numbers;
- side-car descriptions with a wrong unit, element type, precision, byte order,
  symmetry, shape, checksum form, or file name, and files with a changed,
  missing, or extra byte, or a matching checksum but malformed contents.

Writing a value that is not finite fails with `numerical_failure` and leaves no
file; a side-car file without a known prefix fails at `output.prefix`.

## Files and names

- **Untrusted shape.** A description claiming $2^{40}$ elements for a file of
  one element, with a matching checksum, is rejected with `invalid_input` at
  the `file` member for every type, before storage for the claimed count is
  reserved (the sanitizer build would abort on the reservation).
- **Plain file names.** Prefixes and `file` members with `/`, `\`, a blank, a
  control character, a non-ASCII letter, other punctuation, a leading `.`, or no
  characters are rejected on input, on writing, and on reading; a default
  prefix from an input file name that is not valid UTF-8 or not a plain file
  name is rejected at `output.prefix` with a message that asks for the prefix,
  and a given prefix makes the file name irrelevant.
- **Output directory.** Absolute paths, `..` components, and the empty string
  are rejected at `output.directory`. The [executable test](../../apps/scf/tests/output_directory.py)
  checks all six programs with a missing directory and, when permissions
  are enforced, a read-only directory. Expect exit 1 and `io_failure` at
  `output.directory` for both inline and side-car output.
- **Temporary files.** With a symbolic link to another file at the first
  temporary name tried, the writer draws another name; the linked file is
  unchanged and the final file is a regular file. A writer that only meets
  existing names fails with `io_failure`. Two writers of one final name, open at
  the same time, have different temporary files of the documented pattern. A
  writer destroyed before commit, and a failed rename onto a directory, leave
  no temporary file.
- **Written once.** A second write of a quantity under the same output
  directory (also spelled differently) and prefix is an `internal_error` and
  leaves the first file valid; another prefix, and a write after a failed
  write, are accepted.
- **XYZ read once.** `read_run_settings` succeeds while the referenced XYZ file
  does not exist and reads no file; `read_input` reads exactly one file. This is
  observed through the count of whole-file reads of the internal file access
  layer.
- **Visible control characters.** A lone carriage return at the end of an XYZ
  file is quoted as `\r` in the message; other control characters as `\xHH`.
- **Error documents.** A report with invalid UTF-8 in its message and location,
  not made by `error_report`, still gives a valid document with replacement
  characters.
- **Precision.** In MPFR builds [the settings test](../../modules/io/tests/test_input.cpp)
  accepts 65536 bits without establishing that precision and rejects 65537
  with `invalid_input` at `numerics.precision_bits`.

<a id="planned-additions-m1"></a>
## Planned additions (M1)

Milestone M1 adds four members to the public types of `io` so that the
`system` module can name the source of an atom in its errors:
`XyzAtom::element_column`, `Geometry::file`, `Atom::line`, and
`Atom::element_column`. Their contracts and the test each needs are listed in
[`system.md`](../design/system.md#changes-to-io). The tests exist and run, like
the other `io` tests, in the plain and the hostile environment:

| Member | Test | What it checks |
| --- | --- | --- |
| `XyzAtom::element_column` | `test_element_column` in [`test_xyz.cpp`](../../modules/io/tests/test_xyz.cpp) | The symbol in column 1, after three spaces (column 4), and after two tabs (column 3); the coordinate columns of the same lines, counted by hand, are unchanged |
| `Geometry::file`, `Atom::line`, `Atom::element_column` | `test_atom_source` in [`test_input.cpp`](../../modules/io/tests/test_input.cpp), for every enabled real type | An XYZ file of three atoms named by a relative path: `file` equals the text given, lines 3, 4, 5, and the columns of the XYZ reader; the same after an empty comment line and with a path beginning `./`; an inline geometry: `file` empty and 0 for every line and column |

## Integrals input echo (M5 manual review)

The [output contract](../design/input-output-schema.md)
requires owned defaults in a successful echo. The M2
[executable](../design/integrals.md#the-executable-mahoqc-integrals)
already computed both kinds when `basis.functions` was omitted, but omitted
that member from `input.basis` too. The correction appends `"functions":"both"`
only to that successful echo, after publication checks. It changes neither
the schema nor the calculation, explicit selections, pass-through sections,
other clients or partial error echoes. The [executable test](../../apps/integrals/tests/test_mahoqc_integrals.py)
compares omitted and explicit `both` for named and inline bases, including
input tokens, results and file bytes, and checks single kinds and a failed
publication separately.

<a id="version-text"></a>
## Version text

The [version text](../design/input-output-schema.md#version-text) and the source revision are written by
[`source_revision.cmake`](../../cmake/source_revision.cmake). The test `source-revision-tests`
([`test_source_revision.py`](../../tests/test_source_revision.py)) runs that script on scratch Git
repositories with stated commit dates and compares with dates worked out by hand. Every result must be the same with
the host in UTC, nine hours east and eight hours west, each with another requested locale. The locales need not be
installed: the C library may then use the C locale, so a run does not show that three different locales were active.

| Property | Tests |
| --- | --- |
| UTC date, where the committer zones +0900 and -0800 have another local date, and both sides of midnight UTC | `test_committer_zone_east`, `test_committer_zone_west`, `test_around_midnight_utc` |
| Committer date, not author date or build date | `test_committer_not_author_date`, `test_environment_epoch_is_not_used` |
| `-modified` only in the revision | `test_modified_tree` |
| Milestone in development and closed; other texts refused | `test_closed_milestone`, `test_invalid_milestone` |
| `unknown` without Git, without a repository or commit, and inside another repository | `test_no_git`, `test_not_a_repository`, `test_repository_without_commit`, `test_inside_another_repository` |
| HEAD cannot be read, or Git answers with anything but 40 or 64 lowercase hexadecimal digits: date and revision `unknown`. Both valid widths are accepted; the answers are controlled, so no SHA-256 repository is needed | `test_git_failures`, `test_full_object_name` |
| Only the date fails (no output, a failure after output, or output that is not a time of this commit): date `unknown`, revision kept | `test_git_failures` |
| Only the status fails: date kept, revision with `-modified` | `test_git_failures` |
| Date of the source commit itself when Git replaces it (`git replace`) by a commit with the same tree and another date | `test_replaced_commit` |
| A new commit is followed; an unchanged state does not rewrite the file | `test_follows_commits_and_rewrites_only_changes` |

Mutations of the script on scratch copies, each failing the named tests:

| Mutation | Failing tests (examples) |
| --- | --- |
| Date in the zone of the host | `test_committer_zone_east`, `test_committer_zone_west`, `test_around_midnight_utc` |
| Date in the zone of the committer | `test_committer_zone_east`, `test_committer_zone_west` |
| Author date | `test_committer_not_author_date` |
| `-dev` lost | `test_no_git`, `test_modified_tree` and others |
| Build date | `test_committer_not_author_date`, `test_modified_tree` and others |
| Empty date when Git fails | `test_git_failures`, `test_no_git` and others |
| Exit status of the date command ignored | `test_git_failures` |
| Replaced commits followed for the date | `test_replaced_commit` |
| Object name of any length accepted; 64 digits refused | `test_full_object_name` (each) |
| Any enclosing repository accepted | `test_inside_another_repository` |
| File always rewritten | `test_follows_commits_and_rewrites_only_changes` |

The regression harness never interprets `provenance.version`. Its checks of references and outputs, `tools/run-regression.py`,
`tools/compare-output.py` and `tools/update-reference.py` read other members of the provenance only; every quantity compared by a
`comparison.json` lies under `results`; the migrations copy the member, and the structural check of the M4 migration refuses a change of it. A stored reference and a
copy of it with a version text of the new form compare as equal. The stored self references keep `0.0.0`, the text of their producer.

Implemented with AI assistance (Pi, Claude Opus 5.6) on 2026-12-24 from the owner decision of that day and the CMake and Git
documentation. No quantum chemistry program's source code was read.

## Not covered

- Byte order conversion on a big-endian machine; the code path exists but no
  big-endian machine is available.
- Failures of the file system during a write or close, such as a full disk; a
  failed rename is covered.
- The processor description outside Linux and the C library description outside
  glibc.
