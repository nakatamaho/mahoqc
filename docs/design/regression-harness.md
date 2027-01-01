# Regression harness

Status: Accepted by the owner on 2026-12-08 with milestones M0 and M1. The tools
implement it, and it is normative.

This document specifies the files under `regressions/` and the tools that run,
compare, update, and migrate them, and the sample inputs under `samples/`.

## Files

```text
regressions/
  README.md
  molecules/
    water.xyz                       geometry, angstrom
    water.provenance.json           where the geometry comes from
  M000000/
    README.md                       a milestone directory without a case holds only this
  M000003/
    hf-water-sto3g/                 a case of milestone M3
      input.json                    a mahoqc-input document
      comparison.json               which results are compared, with tolerances
      self-reference.binary64.json  an earlier MahoQC output, one per scalar type
      self-reference.binary64/      its side-car files, when it has any
      self-reference.mpfr-256.json  the same for mpfr at 256 bits
      external-reference.json       values from the literature or other programs
      external/                     the inputs written for other programs
```

A case is named `<method>-<molecule>-<variant>`, in lower case with hyphens. Its
`input.json` refers to the geometry by relative path,
`../../molecules/<name>.xyz`, and never copies it.
The [M7 case table](../verification/ci.md#regression-cases) also fixes five
short family names: `ci-davidson`, `ci-ohrohf`, `ci-precision`, `ci-errors`
and `ci-fcidump`. Each is a case; additional runs have suffixes, not extra
inputs within the same directory. The runner expands CI defaults including
the product of open-orbital labels, checks effective CI thresholds, and
compares [discrete state data and angular expectations](../../tools/mahoqc_regression/ci_checks.py)
in addition to the specified numerical quantities. The `ci-fcidump` case
runs `mahoqc-ci` and tests the sibling converter on fixed archived arrays;
its [additional byte reference](../../regressions/M000007/README.md) shares
the provenance and side-car directory of the CI self reference.

<a id="ci-spin-check"></a>
**CI spin check.** Compare `multiplicity` and `twice_ms` exactly with the
archive. The assigned `spin` is a real inverse, not a label
([`SPN-EQ-004`](../formulation/ci/ci.md#spn-eq-004)). For every root take
$T$ as half the archived multiplicity minus one half, $q$ as the reported
dimensionless `spin_squared.value`, $x$ as `spin` and $t$ as the archived
`thresholds.ci_spin_squared`. In exact rational arithmetic on the decimal
tokens or strings, require $1+4q\ge0$, $2x\ge-1$ and all pairwise distances
among $q$, $T(T+1)$ and $x(x+1)$ at most $t$. The last two differ by
$(x-T)(x+T+1)$ up to sign. This tests the assignment in squared-spin units,
allows tiny signed singlet roundoff and excludes the other quadratic branch.
Missing or invalid values fail. The ordinary typed expectation comparison
against the archive still applies independently.

<a id="density-checks"></a>
**CI density checks** (M8). `density-precision` and `density-errors` are short family names as those of M7; no other short name
is added. A case whose input or output has `ci.density` is also checked by
[`density_checks.py`](../../tools/mahoqc_regression/density_checks.py). For every other case only the absence of
the record is verified: no file path, scalar tag or density threshold of it is evaluated, and the packed layout is refused as before.
A record that was requested but is missing, or that only one of the two documents has, fails.

*Checks within one run.* They are applied to the new output and to the archive, each by itself. The first two groups need
the document only and are also made when the echo of a run or of a stored reference is checked:

- The required members, sizes and number forms of every root and pair, also of a degenerate root. A label of natural
  occupations occurs once, and has as many occupations as active orbitals.
- The [records](rdm.md#check-records): the expected checks and blocks, each once; `status`, `reason` and nulls as in
  the tables there. A defect is not negative and, if `passed`, not above its limit; the lowest eigenvalue of a `passed` block is not below
  minus its limit and has no upper bound. A structural or exact zero has the value 0 and the limit 0. A `passed` check of any other kind
  without a positive limit fails. The summary of a condition has a null limit, the least value of its blocks and
  the status that follows from theirs. A `not_decisive` check needs a warning about density checks that lists its name;
  the wording and all other warnings are free.
- Copies of one number agree exactly: `contraction_defects` with their checks, the absolute `energy_defect` with the
  `energy` check, `lowest_eigenvalues` with the summaries. Differences of rounded decimal numbers are not recomputed.
- Each applied limit is one record of the `rdm_*` arrays of `thresholds`, and each record is one applied limit: same family, root or pair,
  block, for an eigenvalue the `check`, and the same number. Summaries, exact zeros, undecided checks and checks that do not apply have none.
- Each file: checksum, size and packed length by its own description; its name, shape and layout by its order and the
  number of orbitals. The traces of the elements: of every spin block of a packed file, of a spin-summed file against
  $N$ or $N(N-1)$ with the axes of the [output](rdm.md#side-cars), and of each spin of a pair against zero.
- Each pair file: every element that [`RDM-EQ-005`](../formulation/rdm/rdm.md#rdm-eq-005) forbids is exactly zero, with
  the label codes of the active orbitals and of the two roots; the norm of each of the two spin matrices agrees with the reported norm of that spin.

*Comparison with the archive of the scalar type.* No compared member depends on the sign of an orbital, a root or a pair:

- exactly, with multiplicity and in any order of JSON members: orders, electron counts, `cluster_size`, exact traces, the labels of the natural
  occupations, the checks with block, `status` and `reason`, the identities of the `contraction_defects`, the names, shapes and packing of
  the files, the pairs, and in each of the six `rdm_*` arrays, empty ones included, every member of every record but `limit`;
- with the tolerance $t$ below, unless the root is degenerate: natural occupations, lowest eigenvalues of every block, and the
  Frobenius norms computed from the elements: one for each spin block of a packed file, one for a spin-summed file, one for each spin of a pair. A norm of
  a packed block is over canonical tuples, the elements off the diagonal counting twice, and does not change under a unitary rotation of the orbitals of one spin.

*Scales.* $t$ is the archived `ci_spin_squared` threshold. It follows the convergence of a root, the common source of these
differences; it is not a limit of the calculation.

| Quantity | Allowed difference |
| --- | --- |
| Trace of a state that is not zero, reported or from a file | $t$ times the exact integer |
| Trace that is zero by the electron count | exactly zero |
| Overlap and traces of a pair | $t$, absolute, against zero |
| Occupations, lowest eigenvalues, norms | $t$, absolute |

The norms themselves are compared, not their squares. For the exact squares $x,y\ge0$ the condition
$\lvert\sqrt x-\sqrt y\rvert\le t$ is decided without a root or a conversion to floating point: it holds if and only if
$x+y-t^2\le0$ or $(x+y-t^2)^2\le4xy$.

*What is not compared.* A degenerate root has no full-group label or belongs to a cluster of more than one. Its
occupations, eigenvalues and norms, and the norm of a pair with such a root, are not compared with the archive; its energy, spin,
traces, discrete data and check states are. Rounding defects, limits, elements, signs and checksums of
two runs are never compared. An archive preserves the whole output byte for byte, but it is a target only for the
invariants listed here; agreement says nothing about every element of a file.

<a id="cc-checks"></a>
**CC checks** (M9). Every case of `mahoqc-cc` is also checked by [`cc_checks.py`](../../tools/mahoqc_regression/cc_checks.py). The echo of `cc` has all six
members with their defaults and the formulation that ran, never `auto`; the thresholds have the five names of the SCF, `cc_residual`, `cc_energy_change`, `cc_metric` and `cc_forbidden`, the last null with symmetry off.

*Checks within one output*, made for the new output and for the archive, also when an echo or a stored file is checked. $e$ is the spacing at one of the type:

- The members of every object, and null exactly where the [output](cc.md#executable-contract) says so.
- Number forms: every real number of `results.cc` and the four CC thresholds is a JSON number in binary32 and binary64 and a string in binary128 and MPFR; counts and orbital numbers are JSON integers.
- Energies: the parts add up to the correlation energy and to the triples correction, and the totals contain the reference energy, within $16e$ times the largest magnitude among the terms and the sum. A fixed scale of one hartree would hide small terms in binary32. `reference_energy` is `energy.total`.
- The iteration: rows numbered from one, no negative residual in any row, energy changes that are those of the energies within the same allowance, possible numbers of DIIS pairs, both thresholds met in the last row and in no earlier one, and the last row repeated in `solver` and `ccsd`.
- The norms: `t1_diagnostic` is `singles_norm` divided by $\sqrt{2N_{\mathrm{corr}}}$ ([`CC-EQ-036`](../formulation/cc/cc.md#cc-eq-036)); the largest amplitudes are ordered and not above their norm; the forbidden norms are not above `cc_forbidden`, which follows from the norms.
- The records of the largest amplitudes: exact members; spins `alpha` or `beta`, for a double alpha–alpha, alpha–beta or beta–beta, and in the closed-shell form alpha singles and alpha–beta doubles only; occupied numbers below the electrons of the spin and not frozen, virtual numbers from there to below `retained_count`; for equal spins both pairs increasing.
- The reference: every limit is positive and follows from its scale, and every measured defect is within its limit; `reduction_limit` is $a_K$ ([below](#metric-step)) times $\max(1,s)$, $s$ the root of the sum of the squares of all `semicanonical` energies of the spin, within $a_K$ times ($\sqrt2$ times `reduction_defect` plus $64es$), since the program takes the norm of both Fock blocks after the step, the levels plus the defect; every gap is above the gate; for ROHF the gaps and the defect are those of `semicanonical`; the numbers of orbitals follow from the electrons, the retained functions and `frozen_core`.
- The memory: the limit is `memory_mib`, and the plans do not exceed it.

<a id="metric-step"></a>
**Metric step.** Since 2026-12-26 `cc_metric` can exceed $a_K=32Ke/(1-Ke)$, but
[`reduction_limit`](cc.md#metric-step) does not follow it. The check computes $a_K$ itself from `ao_count`, uses it
for `reduction_limit`, and requires `cc_metric` not to be below it (within a relative $2^{-16}$; smaller changes are left to the comparison with the archive). It does not
recompute `cc_metric` from the printed spectrum. The cases of the step, each in the directory of the first milestone that needs it:

| Case | Program, directory | Types | Purpose |
| --- | --- | --- | --- |
| `mp2-rhf-h6-chain`: six H in cc-pVDZ, symmetry on | `mahoqc-mp2`, `M000006` | binary64 | Large condition number with an ordinary contracted basis; $\sigma$ and $\pi$ species, whose forbidden blocks need the wider limit |
| `mp2-rhf-h4-drop`: four H, cutoff $10^{-5}$, symmetry on; `mp2-rhf-h4-drop-off`: the same off | `mahoqc-mp2`, `M000006` | binary64, binary128 | A dropped mode |
| `mp2-rhf-h4-full`: four H, default cutoff, symmetry on | `mahoqc-mp2`, `M000006` | binary64, MPFR(256) | All limits far above $a_K$ |
| `ci-fci-h4-drop`: four H, cutoff $10^{-5}$, full CI, symmetry on | `mahoqc-ci`, `M000007` | binary64 | Levels with the accurate product |
| `cc-acetylene-off`: acetylene 6-31G, symmetry off, CCSD(T) | `mahoqc-cc`, `M000009` | binary64 | The refusal that was [found](../verification/cc.md#reference-metric) |

The four H atoms are those of the [closed item](symmetry.md#deferred-open-items), with exponent 0.05 bohr⁻² and a dropped mode. Two things differ from the plan of 2026-12-26:

- *Six H in place of butadiyne* (accepted by the owner on 2026-12-26). Butadiyne in 6-31G takes 78 s with sanitizers, above the [30 s](../verification/README.md#test-run-time) of a test; six H take 10 s. No neutral closed-shell molecule with usual distances was found that M9 refuses with symmetry on and that stays within this time; HC3N in 6-31G, the smallest one found, takes 74 s. The chain is a model system.
  It is the sharper case: M9 misses its limit by a factor of 15 to 35 on four kernels, for butadiyne by 1.3, and the chain finds a lost invariance limit. Butadiyne stays in the [record](../verification/scf.md#metric-cases) and was run once per build [at the closure of the step](../verification/scf.md#metric-butadiyne), outside the suite.
- *Exponent 0.3 at full rank.* A case with quantities must succeed in binary64 ([rules](#expected-errors)). With exponent 0.05 the SCF does not converge there; with 0.3 it does. Nine runs in place of eight.

Their tolerances are the [budgets](../verification/scf.md#metric-cases) for equal types chosen before the code, never rounded up, or the tolerance of the neighbouring cases where that is stricter. Quantities without a budget have the tolerance of the neighbours. `comparison.json` names the reason for every quantity.

*Files of the run.* The coefficients of the reference (`spatial` for RHF and ROHF, `alpha` and `beta` for UHF) and its densities are read: presence, shape, scalar type, size and checksum. The numbers of the coefficients are not compared, because their phases are free.

*Comparison with the archive of the scalar type.* Exactly: model, formulation, frozen orbitals, numbers of active orbitals, planned bytes, and the groups, selection and occupations of the SCF. The three thresholds that do not depend on the amplitudes agree within a relative $2^{-20}$, so that a changed default is noticed.
Norms, the diagnostic, scales, gaps, `fock_coupling` and semicanonical energies agree within 16 times the larger of the archived `cc_residual` and `orbital_gradient`.

*Tolerances of `comparison.json`.* The same 16 times the threshold is a **calibrated change detector**, not a bound derived from [`CC-EQ-115`](../derivations/cc/cc.md#cc-eq-115). In binary64, $2.4\cdot10^{-10}$ hartree, it is below every part of every case that does not vanish at convergence; the smallest is $1.75\cdot10^{-9}$ hartree, the Fock part of the triples of Li. In binary32 it would exceed all correlation of Li and the singles and Fock parts of the triples of O2, the two cases of this type.
They have first-order budgets for each observable instead, also for the two norms and `fock_coupling`. [Li](../verification/cc.md#li-binary32): 3e-5 hartree for total energies, 1e-6 for the CCSD correlation energy and its parts, 4e-9 for the triples and their parts, 4.5e-4 and 3e-5 for `singles_norm` and `doubles_norm`, 2.1e-4 hartree for `fock_coupling`.
[O2](../verification/cc.md#o2-binary32): 1.5e-3 hartree for total energies, 9e-5 for the CCSD correlation energy and its two parts by spin, 1.6e-5 for its singles part, 4e-6 for the triples and their connected part, 3e-7 and 2.5e-7 for their singles and Fock parts, 1.8e-4 and 1.4e-4 for `singles_norm` and `doubles_norm`, 2.1e-4 hartree for `fock_coupling`.
`singles_norm` and `doubles_norm` are plain numbers in the output; a comparison specification may name these two paths, and only these, without a unit in the document. They count as dimensionless.

*Comparison with other numbers.* Named cases are compared with the archive of the other formulation or model, with [full CI](../../regressions/M000009/README.md) for two electrons, whose triples must be exactly zero, and with the published full CI energy of water for the side on which CCSD(T) lies.
Published values of `external-reference.json` are compared in binary64 within half a unit of the last printed digit and $10^{-9}$ hartree ([verification](../verification/cc.md#published-values)). The [external comparison](#external-reference) itself needs a tolerance not below half a unit, so its bound is twice as wide; for this reason the quantities with a published value have the tolerance $5\cdot10^{-7}$ hartree, and the reference and correlation energies beside them carry the narrow one.

*What is not compared:* single amplitudes, the coefficients, the number of iterations, the rows of the history and rounding defects of two runs. *Not tested in binary32:* the singles part of CCSD and the singles and Fock parts of the triples of Li, if they are lost in all sums at once; they are smaller than the budgets. The same parts of O2 are above theirs.

<a id="gausslet-checks"></a>
**Gausslet checks** (G4). The echo of `mahoqc-gausslet-scf` is expanded with the [defaults](gausslet-executable.md#input) and compared, and [`gausslet_checks.py`](../../tools/mahoqc_regression/gausslet_checks.py) checks within one output, new or stored: the default threshold, $x^8=e^3$; the names of the effective thresholds and of the results;
`two_electron` and `total` as the sums of their parts within $4e$ of the largest magnitude; the last update as the solution, below the threshold; the number of functions from the sites; the shape of the orbitals; the planned bytes and their limit; the export if requested, with a file for every array that the request asks for and dense matrices only on request; the record of the line data. $e$ is the spacing at one.
The described files are read in a run as well as in a stored reference: presence, size, type and checksum, no comparison of their numbers. A consistent export of wrong numbers is found by the [tests of the program](../verification/gausslet-executable.md#tests), not here. Those with the unit `mixed` must be binary64 in a run in binary32.

<a id="two-programs"></a>
### Chains of programs

`mahoqc-gausslet-mp2` (G5) reads an output document of `mahoqc-gausslet-scf` with its files. These are too large to be stored, so a run makes them. The member `reference_case` of `comparison.json` names the case that does it, for example `"reference_case": "gausslet-he-small"`. It is required for `mahoqc-gausslet-mp2` and `mahoqc-gausslet-cc` and a problem for every other program. `mahoqc-gausslet-cc` (G6) reads an output document of `mahoqc-gausslet-mp2` and through it one of `mahoqc-gausslet-scf`: its reference case has a reference case itself, and a run makes all three.

- `run-regression` and `update-reference` first run the program of the reference case, after that of its own reference case if it has one, in the same scalar type and in the same scratch copy of the tree, and then that of the case. The other programs are looked for in the directory of the last one.
- Each run before the last one must succeed and pass the checks of its own program, files included. It is not compared with its self reference; its own case does that. If it fails, the case fails with the name of the reference case.
- `gausslet_mp2.reference` or `gausslet_cc.space` of the input must be `../../<milestone directory>/<reference case>/output.json`, where the harness writes this output.
- The reference case is a case of `mahoqc-gausslet-scf` for `mahoqc-gausslet-mp2`, and of `mahoqc-gausslet-mp2` for `mahoqc-gausslet-cc`, of the same or an earlier milestone, and lists every scalar type of the case, those of expected errors included, as a type that succeeds.
- The time of a case, for its warning, is that of all its programs.
- Path and program of the reference case are tested by these rules for every link of the chain before anything runs, also by `update-reference` and for expected errors.

`reference_case` extends version 1 of `mahoqc-comparison` as `integer` does: no file had it before.

<a id="gausslet-mp2-checks"></a>
**Gausslet MP2 checks** (G5). The echo of `mahoqc-gausslet-mp2` is expanded with the [defaults](gausslet-mp2.md#program) and compared. [`gausslet_mp2_checks.py`](../../tools/mahoqc_regression/gausslet_mp2_checks.py) checks within one output, new or stored, with $e$ the spacing at one:

- `correlation` and `total` as the sums of their parts within $4e$ of the largest magnitude; `kind`, `reason` and the null members agree;
- the pairs, with the factors 3 and 2, add up to `space` and `step` and to both spin components, within $8(n_{\rm pairs}+n_z)e$ times the sum of the magnitudes, because the numbers of the step are plain sums over the vectors;
- the numbers of functions; the vectors and the seed of the step; the magnitude $1.5(\mathcal L+3\hat\sigma)$ within $8e$; the residual in the space within its limit;
- the active space: numbers, shapes and names of the files that were asked for; planned bytes and limit; the names in `not_estimated`; a record of the reference.

The files of a run and of a stored reference are read as for `mahoqc-gausslet-scf`, without a comparison of their numbers, whose signs are free. *Not seen by it:* a wrong energy with parts that fit; the [tests of the program](../verification/gausslet-mp2.md#part-c-record) compare with the module.

<a id="gausslet-cc-checks"></a>
**Gausslet CC checks** (G6). The echo of `mahoqc-gausslet-cc` is expanded with the [defaults](gausslet-cc.md#program) and compared. [`gausslet_cc_checks.py`](../../tools/mahoqc_regression/gausslet_cc_checks.py) checks within one output, new or stored:

- the members that belong to the `kind`; `correlation`, `total` and the parts of the active space and of the triples as sums within $8e$ of the largest magnitude;
- `outside` as the ratio times the difference of the second-order energies, the ratio as the quotient of the lowerings, `left` as 6 % of what was added, within $8e$, and `standard_deviation` by [`GCL-EQ-009`](../formulation/gausslet/gausslet-cc.md#gcl-eq-009) within $32e$, each times the size of its terms; `outside_resolved`;
- vectors and seed; residuals within their limits; the energy of the singles outside, which can be smaller than its tolerance, below zero if a solution was made for it; the last row of the history as the solution, below its thresholds; numbers of functions; planned bytes; the names in `not_estimated`; a record of both documents.

*Not seen by it:* a wrong energy with parts that fit, as above; the [tests of the program](../verification/gausslet-cc.md#part-b-record) compare with the module.

<a id="milestone-directories"></a>
### Milestone directories

A case belongs to the milestone whose directory holds it; there is no separate
list of cases. The directory of milestone M*n* is named `M` followed by *n*
padded with zeros to six digits, so that `ls` lists the directories in milestone
order: M0 is `M000000`, M1 is `M000001`, M12 is `M000012`.
[`ROADMAP.md`](../../ROADMAP.md), the CTest labels, and the reports of the tools
use the short names M0, M1, M12. A case belongs to the first milestone that needs
it and is never moved to a later one. A milestone directory without a case holds
only a `README.md`, because Git does not keep an empty directory.

Milestones are cumulative and ordered by number: milestone M passes when the
cases of its directory and of every lower-numbered milestone directory pass.

*Gausslet line* (owner decision, 2026-12-29). The directory of G*n* is `G` and *n* padded to six digits, `G000004` for G4, and the short name G4 is label and option.
A G milestone passes when its cases, those of every lower G milestone and those of every M milestone in the tree pass; an M milestone does not need the G cases. The tools order the milestones by series and number, all of M before all of G. Everything said here about `M` directories holds for both, for samples too.

An entry whose name begins with `.` (for example `.gitkeep` or `.DS_Store`) is
ignored at every level of `regressions/` and of `samples/`: in the top
directory, a milestone directory, a case or sample directory, `molecules/`, and
the directories of a case. Such a name cannot be a milestone, case, or sample
name, and no file a case or sample holds has one; a geometry file whose name
begins with `.` is therefore a problem of the input that names it.

No symbolic link belongs anywhere under `regressions/` or `samples/`. The tools
never follow one: they test an entry for a link before they test whether it is
a file or a directory, and report the link as a problem. A case that holds a
link, or whose geometry path passes through one, cannot be loaded: its test is
the failing test of an invalid case, and no file is read through the link.

The following are problems for `check-regression-files`:

- an entry of `regressions/` other than the regular file `README.md`, the
  directory `molecules/`, and a directory whose name matches `^[MG][0-9]{6}$`
  exactly; a `README.md` that is not a regular file and a `molecules` that is
  not a directory are problems;
- an entry of a milestone directory other than the regular file `README.md` and
  case directories, and a case directory whose name is not a case name;
- a case name used in more than one milestone directory: a case name is unique
  across all milestone directories;
- a symbolic link: `regressions/` itself, a milestone directory, a case
  directory, or any entry of `molecules/` or of a case directory at any depth.

The problems of the first, second, and third kind, and links at those levels,
also stop the listing of the cases for CTest (see
[CTest registration](#ctest-registration)), so that a misplaced case is never
silently left out of a milestone run.

A problem message echoes names from the tree and from documents. Every
character that is not printable is shown escaped as Python's `repr()` escapes
it (`\x00`, `\n`, `\u200b`), so that no control character reaches a terminal
or a log; printable characters, including non-ASCII letters, are kept.

### Case input

The `input.json` of a case is a `mahoqc-input` document with these
restrictions, which `check-regression-files` enforces:

- `numerics.scalar_type` is `binary64`, and `numerics.precision_bits` is absent;
- `numerics.threads` is absent or 1;
- `system.geometry` is `{ "file": … }`, naming an `.xyz` file in `molecules/`;
- `output.directory`, when given, follows the rule of
  [`input-output-schema.md`](input-output-schema.md#output-options): a nonempty
  relative path without a `..` component. A case whose input breaks this rule is
  not run.

### Molecule provenance

```json
{
  "schema": { "name": "mahoqc-molecule-provenance", "version": 1 },
  "kind": "constructed",
  "description": "Water with an O-H distance of 0.96 angstrom and an H-O-H angle of 104.5 degrees",
  "reference": null
}
```

`kind` is `experiment`, `literature`, or `constructed`. For the first two,
`reference` is the anchor of a verified entry in
[`bibliography.md`](../references/bibliography.md). For a constructed geometry,
`description` states the construction completely.

### Comparison specification

```json
{
  "schema": { "name": "mahoqc-comparison", "version": 1 },
  "program": "mahoqc-hf",
  "speed": "fast",
  "quantities": [
    {
      "path": "results.total_energy",
      "tolerance": {
        "kind": "convergence",
        "unit": "hartree",
        "absolute": { "binary64": 1e-9, "binary32": 1e-3, "mpfr-256": "1e-60" }
      },
      "justification": "Ten times the energy convergence threshold in effect for each scalar type"
    }
  ]
}
```

Each entry names one result by its path in the output document and gives its
tolerance, or, for an integer result, states that it is compared exactly
([Integer results](#integer-results)). The tolerance states its kind, as required by
[`scalar-types.md`](scalar-types.md), and a justification. It is given per scalar
type, because one value cannot serve types of different precision; a case is run
only for the types it lists. A result that is not listed is not compared.

`program` names the executable that runs the case, `mahoqc-<module>`; in a CTest
build it is the CMake target of that name. `speed` is `fast` or `slow`; it is
declared by the case, and a run of a `fast` case that takes longer than 10
seconds is reported by `run-regression` with a warning. How the 10 seconds
are measured is stated in [Measuring the speed](#measuring-the-speed).
The two OH cases opt into [OH azimuth alignment](#oh-azimuth-alignment)
with `density_alignment` before applying their ordinary density tolerances.

The rules of a tolerance:

- `kind` is `floating_point`, `algorithmic`, or `convergence`;
- `absolute`, `relative`, or both are given, each a map from scalar type to a
  nonnegative decimal number (a JSON number or a string holding one). When both
  are given, both bounds must hold;
- arrays are compared element by element, and every element must pass; the
  distance of a complex value is the modulus of the difference; for the relative
  bound, the distance is measured against the modulus of the reference element;
- a distance exactly on the bound passes;
- the scalar types a case is run for are the keys of its tolerance maps. Every
  quantity lists the same types, and `binary64` is one of them; a case also
  runs the types of its [expected errors](#expected-errors), for which it
  lists no tolerance;
- the keys are scalar type tags: `binary32`, `binary64`, `binary128`, and
  `mpfr-<bits>` with at least 256 bits. A tag such as `mpfr-256` contains a
  hyphen, which the key grammar of
  [`input-output-schema.md`](input-output-schema.md) does not allow; the files of
  the harness are exempt from that grammar;
- `unit` must equal the unit of the compared result;
- the compared path of an entry with `tolerance` must address a quantity, an
  object with a `unit`, in the output; anything else is a failure.

<a id="integer-results"></a>
#### Integer results

Some results are integers, such as the electron counts of `mahoqc-system`.
[`input-output-schema.md`](input-output-schema.md) ("Quantities") writes such a
count as a plain JSON integer without a unit, for example
`"electron_count": 10`. An integer result is compared exactly, with no
tolerance (owner decision of 2026-12-08):

```json
{
  "path": "results.electron_count",
  "integer": { "binary64": "exact", "binary32": "exact", "mpfr-256": "exact" },
  "justification": "The electron count is an integer and must not change"
}
```

The rules of an integer entry:

- an entry has exactly one of `tolerance` and `integer`; an entry with both or
  with neither is a problem;
- `integer` is a map from scalar type tag to the string `exact`, the only
  value allowed. Its keys follow the rules of the keys of a tolerance map: they
  are the scalar types the case is run for, every entry lists the same types,
  and `binary64` is one of them;
- an integer entry has no `unit` and no `kind`;
- the compared path must address a JSON integer in the output and in the
  reference: a number without a fraction and without an exponent, in the range
  of a signed 64-bit integer, $-2^{63}$ to $2^{63}-1$. A quantity object, a
  number with a fraction or exponent, a string, an array, `null`, a missing
  path, or an integer outside that range is a failure;
- the two integers pass when they are equal and fail otherwise. They are not
  rounded to the scalar type of the run and have no distance;
- the comparison of a binary64 result with a higher-precision self reference
  of the same case compares integers exactly as well;
- an external reference lists no integer entry; integer results are compared
  with self references only.

The report of an integer comparison states the path, the reference integer,
the obtained integer, and `exact` in place of the distance and the tolerance,
for example `results.electron_count: reference 10, obtained 10, exact: pass`.
`update-reference` reports an integer result as unchanged, or with its old and
new value, in place of the absolute and relative change.

The `integer` member extends version 1 of `mahoqc-comparison`: every
existing comparison file stays valid, and no file used the member before, so
no migration is needed. The tools implement the extension since the
implementation stage of M1 ([`system.md`](../verification/system.md#integer-comparison-in-the-harness)).

<a id="expected-errors"></a>
#### Expected errors

Status: proposed in implementation and approved by the owner on 2026-12-10.
The owner decided on 2026-12-10 (option 1) that the refusal in binary32 of
heavy-atom basis sets is the specification and that regression cases check
it ([`integrals.md`](../verification/integrals.md#regression-cases-and-samples)).
The tools implement the rules below.

A case may state, per scalar type, that the run must write an error document,
with the member `expected_errors` of the comparison specification:

```json
{
  "schema": { "name": "mahoqc-comparison", "version": 1 },
  "program": "mahoqc-integrals",
  "speed": "fast",
  "quantities": [],
  "expected_errors": {
    "binary32": {
      "kind": "numerical_failure",
      "location": "basis.name",
      "message_contains": ["leave the range of binary32 at prefactor cofactor"],
      "justification": "The refusal in binary32 of a heavy-atom basis set is the specification …"
    }
  }
}
```

The rules of `expected_errors`:

- it is a nonempty map from scalar type tag (as for a tolerance map) to an
  object with exactly the members `kind`, `location`, `message_contains`, and
  `justification`;
- `kind` is one of the kinds of
  [`runtime-model.md`](runtime-model.md#errors) (`invalid_input`,
  `unsupported`, `not_converged`, `numerical_failure`, `io_failure`,
  `internal_error`); `location` is a nonempty string or `null`, and is
  required; `message_contains` is a nonempty array of nonempty strings;
  `justification` is a nonempty string that states why the error is the
  specified outcome, with the decision or equation it comes from;
- the types of a case are the success types, the keys of the tolerance and
  integer maps of its quantities, and the error types, the keys of
  `expected_errors`. The two sets are disjoint: a type is either compared with
  its self reference or expected to fail;
- a case with quantities lists `binary64` among its success types, as before.
  A case may instead have no quantity (`"quantities": []`) and expected errors
  only; such a case need not list `binary64`. `quantities` is empty only in a
  case that lists `expected_errors`.

An expected error can only be one raised after the input has been read: an
error raised before has a `null` scalar type and a `null` thread record
([`runtime-model.md`](runtime-model.md#errors)), which the checks below of
the scalar type and the thread count fail. The member serves refusals that
depend on the scalar type, such as the range refusal of the integrals.

An error type passes when the output is an error document of the current
version, the exit status is nonzero (as for every run, the status and the
exit status agree), the output states the requested scalar type and one
linear-algebra thread, the error record has exactly the members `kind`,
`message`, and `location` and the document has no `results`
([`input-output-schema.md`](input-output-schema.md#errors)), `error.kind` equals `kind`, `error.location` equals
`location` (a `null` location equals only `null`), and every string of
`message_contains` occurs in `error.message`, characters and case exactly.
The message is not compared as a whole, so that wording outside the stated
fragments (for the integrals, the shell indices of the first refused block)
may change without a change of the specification; a fragment states the
quantity or condition the specification names.

No self reference is stored for an error type. The expected
error is a statement of the specification, written and reviewed in
`comparison.json` as a tolerance is, and not a recorded output. Storing the
error document as a self reference was rejected: its comparable content is
text and provenance (compiler, libraries, processor), which the comparison
rules ignore or do not compare; and `update-reference` would turn any new
error into the reference, whereas a change of the expected error is a change
of the specification and is made by editing `comparison.json`. The rule that
a self reference is the output of a successful run therefore stands
unchanged. A `self-reference.<tag>.json` or `self-reference.<tag>/` for an
error type is a problem, reported by each of `check-regression-files`,
`run-regression`, and `update-reference`.

The tools:

- `check-regression-files` checks the member, the disjointness of the types,
  and the absence of self references for error types; it requires a self
  reference for every success type, as before. An external reference applies
  to success types only; in a case without quantities it has nothing to
  compare and is a problem.
- `run-regression` runs an error type as every other type
  ([Running a case](#running-a-case)). Its report is headed
  `agreement with the expected error` and has one line per check, for example
  `PASS      error: members kind, location, message`,
  `PASS      error.kind: expected "numerical_failure", obtained "numerical_failure"`
  and `PASS      error.message: contains "…"`. A success document fails the
  run as an `unexpected success`, which names the expected kind and location;
  its results are not compared, because there is no reference. A different
  error fails the run, with the expected and the obtained kind, location, and,
  for a missing fragment, the whole obtained message. An error document for a
  success type fails as before. A `self-reference.<tag>.json` or
  `self-reference.<tag>/` of an error type fails the run before the program
  is run. There is no external comparison and no
  rounding-error measurement for an error type, and the binary64 run is
  measured against the self references of success types only.
- `update-reference` for an error type runs the case (or reads
  `--from-output`) and checks the output as `run-regression` does; it writes
  nothing. With `--from-output` there is no exit status, so the agreement of
  the exit status with the status is not checked, as for a success type. It
  exits with 0 when the run gives the expected error, and with 1
  for an unexpected success, a different error, or a stored self reference
  (file or side-car directory) of that type, which it reports and leaves in
  place. It never changes `comparison.json`.
- `compare-output` is unchanged: it compares success documents.

The member extends version 1 of `mahoqc-comparison`, as `integer` does. The
rule of [`input-output-schema.md`](input-output-schema.md#schema-identification)
raises a version when a document valid under the old version would be read
differently or rejected under the new one. Every existing comparison file
has no `expected_errors` and a nonempty `quantities`, and is read exactly as
before, so the version stays 1 and no migration is needed. Tools that
predate the member reject a file that uses it as an unknown member, so a mix
of versions fails loudly. `expected_errors` holds no number, so
the identity check of a [migration](#migration) is unaffected.

A case whose types are all error types has no self reference, so the rule of
[Updating references](#updating-references) that code and its first references
land in two commits does not apply to it: it may be added in the commit of
the code it tests.

Not covered (not needed yet): a case whose `binary64` run is expected to fail
and a wider type to succeed. It would need a case with quantities without
`binary64`, which the rules above do not allow.

The `input.json` of a case names `binary64`. To run the case for another type,
the harness replaces `numerics.scalar_type` and `numerics.precision_bits` and
changes nothing else. The numbers in the example above only illustrate the form.

<a id="self-reference"></a>
### Self reference

A self reference is a complete MahoQC output document, stored as written, without
its `run` record. Its provenance record states the source revision, scalar type,
and constants set that produced it. There is one file per scalar type; the
`binary64` file is required for every case. The file of an `mpfr` run carries
the precision in its name.

The source revision of a self reference identifies a commit: it is the bare
revision of a clean build of a committed tree. A revision `unknown`, or one
ending in `-modified` (a build of a tree with uncommitted changes), does not.
`check-regression-files` reports such a self reference, and `run-regression`
fails every run that would compare with it. How a reference is generated from
a committed revision is stated in [Updating references](#updating-references).

Every scalar type a case lists has a self reference, except the types of its
[expected errors](#expected-errors), which have none. `check-regression-files`
reports a listed type without one, and `run-regression` fails that type. An
external reference is compared in addition to the self reference and never
replaces it.

The side-car files of `self-reference.<tag>.json` are stored in the directory
`self-reference.<tag>/` next to it, under the names the output gave them.
Stored-file validation walks **all** side-car descriptions under `results`,
including nested arrays not selected in `comparison.json`. It checks the
[description and file](side-car-format.md#reading): plain name, readable
file in that directory, shape, element type and precision, binary byte count
or MPFR text dimensions, and SHA-256. A basis provenance checksum does not
declare an array. This checks the stored record against its own files; it
does not require identical bytes across runs. Numerical comparison and
reading live output arrays remain limited to selected quantities.

A self reference is byte for byte in the layout the io writer produces (two
spaces of indentation, one member or element per line, numbers as their text),
so a hand edit is detected. It is written only by `update-reference`.

The echoed `input` of a self reference must equal the input of the case for its
scalar type: the case input after the scalar-type substitution, completed as
[`input-output-schema.md`](input-output-schema.md) ("Output document") states for the
echo, that is, with defaults filled in (`numerics.threads`,
`numerics.thresholds`, `numerics.precision_bits` for mpfr, and every member of
`output`, the prefix being `input` for the `input.json` of a case) and the XYZ
file read and echoed as an inline geometry in angstrom with the decimal text of
the file. `update-reference` refuses an output whose echo differs, and
`check-regression-files` reports such a self reference.

M3 SCF cases spell out the method and basis options added to the echo (core
initial guess, iteration cap and spherical representation), and explicitly
disable symmetry. New off runs record detection limits separately; the M3
archives have the historical-off marker and no invented limits. The harness does
not recalculate SCF defaults in Python: it requires the three positive
effective thresholds in the top-level output `thresholds` record, and checks
that the echo uses those values for omitted thresholds and preserves the text
of explicit input thresholds. Solver tests independently cover the defaults.
This is an output consistency check, not an oracle for the thresholds. The
[SCF defaults](scf.md#thresholds) and [verification budgets](../verification/scf.md#proposed-decisions)
were approved by the owner on 2026-12-11. Self-reference margins are change
detectors, separate from the matched-branch binary32 cross-type budget and
binary64 black-box tolerances.

For M5 `mahoqc-frequencies` named-basis core starts, expand the case
with spherical functions, 200 iterations, core guess, symmetry enabled and
an empty mass list unless specified. Preserve override order, kinds and
decimal tokens. Apply the same SCF consistency check with one additional
positive effective threshold, `finite_difference_step`. Only these four
solver and step values supply omitted input defaults. Require the geometry
limits against `results.reference.symmetry` even when disabled (no historical
exception), `gradient_symmetry` and `energy_resolution` as diagnostics, never
as extra defaults. Explicit distance is echoed like other overrides. Check
working-type overrides by exact rounding. This is not restart expansion.

For the binary64 M5 gradient and optimization cases, expand the same SCF
and symmetry defaults. Check `results.symmetry` directly. Gradients add only
`gradient_symmetry` as a diagnostic. Optimization also reports
`energy_resolution`, echoes the four force and displacement thresholds,
and fills the [optimization defaults](gradients.md#optimizer). Treat
`results.final_geometry` as a real `[3,N]` quantity in bohr, requiring the
input element sequence. Compare Cartesian components in the input frame
without aligning, permuting or fitting the structures. As for frequencies,
check the echo on fresh runs as well as stored references. Before launching
any of these three programs for a success case, `run-regression` applies
the same stored case checks as `check-regression-files --case`. An expected
error has no self reference.

For [MP2](mp2.md#executable-contract-owner) use the same fresh and stored
checks, expanding the SCF controls and both MP2 defaults. Check all nine
additional effective limits separately, including nulls for inactive checks;
never replay them as input thresholds. The executable tests also exercise
archived `record` echoes with local coefficient copies. A regression tree
does not package arbitrary earlier runs as `file` guesses. On the same-type
run compare symmetry use, detected and working groups, selection, geometry
choice, occupations and both frozen ID lists exactly. Compare block counts,
batch width and payload as integer entries in the case specification.

<a id="mp2-checks"></a>
**MP2 checks** (M10, part A0). [`mp2_checks.py`](../../tools/mahoqc_regression/mp2_checks.py) checks every output of `mahoqc-mp2`, new or stored, also when only its echo is checked.

- *RHF and UHF:* `results.mp2` has none of the [ROHF members](mp2.md#rohf-contract), and neither ROHF warning is present.
- *ROHF, within one output:* the exact members and both warnings, each once. `same_spin`, `singles`, `correlation` and `total` are the sums of their parts within $16e$ times the largest magnitude among the terms and the sum. No component is positive.
  The singles of a spin are at most $(1+256e)$ times the square of its `fock_coupling` divided by its `gap` ([`MP2-EQ-120`](../derivations/mp2/mp2.md#mp2-eq-120) with all occupied orbitals and the gap before freezing: weaker than the bound over the active ones, and valid), and zero without a gap or an active occupied orbital.
  `reference_checks`, `semicanonical`, `alpha` and `beta` pass the checks of the reference of the [CC checks](#cc-checks), by the same function. `canonical_defect`, `mp2_resolution` and `mp2_gap` repeat the values of `spectrum`, and `mp2_denominator` is twice `mp2_gap` or null.
- *ROHF against the archive of the scalar type:* scales, gaps, `fock_coupling` and semicanonical energies within 16 times the archived `orbital_gradient`; the coefficients and densities of the run as for CC; published values in binary64 within half a unit of the last printed digit and $10^{-9}$ hartree.

The checks are tested with the stored reference of a case of `mahoqc-cc`, whose ROHF record has the same form, and made-up energies.

<a id="mp2-gradient-checks"></a>
**MP2 gradient checks** (M10, part D). The harness expands and checks the echo of `mahoqc-mp2-gradient` like that of `mahoqc-mp2`, with the defaults of `mp2_gradient` and with `mp2_response` as a further threshold that enters the echo. Its value in effect is the smaller one of the request and the default $8e^{3/4}$, within $2p\,e$ of it for $p$ bits. The MP2 checks run on `results.mp2`, and [`mp2_gradient_checks.py`](../../tools/mahoqc_regression/mp2_gradient_checks.py) checks within one output:

- the exact members of `results.mp2_gradient` with all objects below it, of `gradient_terms` and of `gradient_diagnostics` ([output](mp2-gradients.md#mp2-gradient-program)), with units and shapes; counts as integers that are not negative. The members of the SCF and the order of members are not checked here;
- the sums: `corrected_energy` from its two parts, `gradient` from the ten terms and the total of Hartree–Fock from its five, within $32e$ times the largest magnitude that enters; the net force and the net torque again from `gradient` and `geometry`, within $64N_{\mathrm{nuc}}e$ times the largest component, for the torque times the largest coordinate; `term_scale` as the largest component, and `gradient_symmetry` as $\min(256e\max(1,g_{\mathrm{scale}}),4e^{1/2})$ plus five times `residual` of the response ([owner decision, 2026-12-29](mp2-gradients.md#covariance-response)), the number `COVARIANCE_RESPONSE`, within $8e$ of itself and, where the cap $4e^{1/2}$ is near, the rounding of the exponential function that gives it (it can matter in binary32 only, above 45 hartree/bohr); `peak_payload_bytes` as the largest planned number, order two with a number exactly at `max_order` 2;
- the diagnostics: with symmetry on a defect from zero to its gate; the number of dropped modes that of `orthogonalization`, a gap exactly if there is one, not below its gate;
- the records of `density.checks`: exactly those that method, symmetry, core and `max_order` ask for, in their order, each with a value of zero to its limit, and the same limits in `thresholds.mp2_density`;
- occupations in decreasing order, with the right number, and with a sum whose defect is the value of its record; the limits of `occupations`, formed again from occupations, `mp2_metric` and the limits of `trace`;
- `order_two` with the two energies as targets, each energy apart from its target by the value of its record, and a whole trace not below $N(N-1)$ plus twice the sum of the lowest occupations, as many as there are virtual orbitals;
- `side_cars` as asked for in `write`, each description with its unit, shape, element type, layout, packing and quantity in the name of the file, and a checksum of the right form. The files are not read here, but [below](#mp2-gradient-files);
- the response: steps up to `max_iterations`, residual checks between one and the number of steps, or none without a step, a residual from zero to `mp2_response`, a multiplier that is not negative; `mp2_response_resolution` as ten times `mp2_orbital_gradient`; the warning on stability once, those of the two observations exactly if they are reported.

*Not seen by it:* a number that no other member contains, such as the largest multiplier or a correlation term exchanged with another one. Planted values in the [tests of the program](../verification/mp2-gradients.md#part-d-step-2-tests) stand for these.

The [tests of the program](../verification/mp2-gradients.md#part-d-step-2) test the checks on its own outputs and with single changed members; the [cases](../../regressions/M000010/README.md#gradients) use them since M10, part F.

<a id="mp2-gradient-files"></a>
**Files of MP2 gradients** (M10, part F). A stored output may have files with the [packed layout](side-car-format.md#rdm-spin-blocks) below `results.mp2_gradient.density.side_cars` and since M11 `results.cc_gradient.density.side_cars`, as below `results.ci.density`. `check_files` of [`mp2_gradient_checks.py`](../../tools/mahoqc_regression/mp2_gradient_checks.py) reads each packed file of a run and of the archive:

- type, shape, packing, size and checksum by its description;
- traces: of order one each spin block against the sum of its natural occupations, for RHF half of the sum over the spins; of order two twice the sum over the three blocks against `whole_trace`. Width $64n^{k}e$ times the trace, for $n$ orbitals and order $k$;
- the Frobenius norm of each spin block against the archive, within 64 times the archived `mp2_response`. It does not change when the orbitals of a spin are turned among themselves, and phases are free. Norms are compared as [squares](#density-checks), without a root;
- where the unrelaxed and the relaxed file of one order both exist, the same norm of their difference, within twice that limit, the errors of both. Both matrices refer to the same orbitals. A wrong sign in one file alone is seen here.

Matrices over functions (`relaxed_ao`, `energy_weighted_ao`) do not depend on the orbitals and are compared element by element, if `comparison.json` names them. *Not seen:* a fault that changes no trace and none of these norms. With one file of an order that is any wrong sign or exchange of two elements off the diagonal; with both files it is the same fault in both, and a sign where the unrelaxed element is zero, as between occupied and virtual orbitals for RHF and UHF.

<a id="mp2-path-checks"></a>
**MP2 path checks** (M10, part E). An input of `mahoqc-optimize` or `mahoqc-frequencies` whose `method.correlation` is `"mp2"` gets the echo and the thresholds of [part E](mp2-gradients.md#path-output): both integers of `mp2`, `mp2_gradient` with `max_iterations` alone, `mp2_response` with its value in effect as above, the thresholds of `mahoqc-mp2-gradient`, `gradient_noise` and `energy_resolution`, null where those of `mahoqc-mp2` are null. Any other input of these programs is one of M5. For the wide types the defaults of `optimization` in the echo are texts with the digits of the type; the harness takes the text of the output if it is, rounded to the type, the rounded default, and no neighbor of it (without this it could check the echo in binary32 and binary64 only).
[`mp2_path_checks.py`](../../tools/mahoqc_regression/mp2_path_checks.py) checks within one output:

- the final point or the reference in the form of `mahoqc-mp2-gradient`, with the MP2 and MP2 gradient checks above. The frequencies print no orbitals and no `orthogonalization`: the numbers of electrons and orbitals come from `alpha` and `beta` of `mp2`, that of the functions from the warning on dropped modes, and `density.frame` must be null. There are no `gradient_diagnostics`; the gate of the covariance is compared with the scale of the ten terms all the same. An output of `mahoqc-mp2-gradient` itself must have them;
- the energies, for every method: the parts of the determinant, `same_spin`, `correlation` and `total` of `mp2` as the sums of their parts, within $32e$ times the largest magnitude, no positive part of the doubles; `mp2_total` and `mp2_corrected` as the numbers of the records;
- the orbitals of each spin, for every method, by the function of the [CC checks](#cc-checks): the frozen and active numbers, `gap` and `freeze_gap` null exactly without such a boundary and otherwise above `mp2_gap`;
- `gradient_noise` as $2\,$`mp2_orbital_gradient` plus $5\,$`mp2_response`; both force thresholds not below it, and at their default or raised to it if they were not given; `energy_resolution` between the values without and with a bound of the terms of the correction, **eight** times `unknowns`, `max_multiplier` and `condition_residual`. Each term is $2zg$, so that a factor of two is the bound ([`RSP-EQ-011`](../formulation/gradients/orbital-response.md#rsp-eq-011)); eight leaves room for the rounding of the printed numbers and refuses only a scale that cannot be right;
- the rows: exact members, units, `energy` as `total` plus `energy_correction`, `energy_change` from the last accepted row, steps and residual within their limits, mixings from 0 to $1/\sqrt2$, null in row 1 and for a spin without a cut, equal for RHF; the last accepted row has the numbers and flags of the final point;
- the displaced points: their number as six for each atom, exact members and units, numbers that are not negative, steps and counts not above what the number of points allows, null exactly without a cut;
- the two warnings on observations exactly if a flag or a count says so, and never the texts for one determinant.

*Not seen by it:* the size of numbers without a limit, such as `scf_total` of a row that is not the final one, the largest multiplier, `max_condition_residual` or, for RHF and UHF, a gap and `canonical_defect`. The [tests of the programs](../verification/mp2-gradients.md#part-e-step-2) compare these with a second calculation. They also change every member of an output of each method, one at a time, and state which changes the harness accepts. The [cases](../../regressions/M000010/README.md#gradients) use these checks since M10, part F.

<a id="cc-gradient-checks"></a>
**CC gradient checks** (M11, part F). The echo of `mahoqc-cc-gradient` is that of `mahoqc-cc` with `cc_gradient`, completed like `mp2_gradient`. The four `cc_` thresholds enter it. Their values in effect are the smaller ones of request and default: $8e^{3/4}$, for `cc_residual` and `cc_multipliers` at least $32\,e\,n$ with the retained orbitals $n$ of the output, and $16e^{4/5}$ for `cc_energy_change`, within $2p\,e$. The CC checks run on `results.cc`, for a case against the archive too, and [`cc_gradient_checks.py`](../../tools/mahoqc_regression/cc_gradient_checks.py) checks within one output, for the parts that have the form of MP2 by the functions of the MP2 gradient checks:

- `corrected_energy` as the energy of the model plus both corrections; that of the amplitudes not above the product of the norms of multipliers and residual;
- the multipliers: rows numbered from one, the threshold met in the last row and in no earlier one, possible numbers of DIIS pairs, forbidden parts below their limit, which follows from the norms;
- the triples: null for CCSD, the two energies within their limit, the smallest denominator above three gates, null exactly if no triple exists;
- response, gradient with its ten terms and gate, records of the density checks without `species` and `theta_trace`, occupations, files, memory by phases;
- the targets of order two, and the whole trace: $N(N-1)$ for CCSD; with the triples the harness knows of $D^{(\mathrm T)}$ only that it is less than $N$ particles;
- the warnings on stability, observations and the solution, each as often as it must appear.

Of a run against the archive also the norms of the multipliers, within 16 default thresholds, and the [packed files](#mp2-gradient-files), within 64 times the largest of the three residual thresholds. *Not seen:* the size of numbers without a limit, listed in the [test](../../apps/cc_gradient/tests/test_cc_gradient.py) that changes every member of `cc_gradient`.

<a id="cc-path-checks"></a>
**CC path checks** (M11, part F). With `method.correlation` `"ccsd"` or `"ccsd(t)"` `mahoqc-optimize` and `mahoqc-frequencies` get the echo of `cc` without `model`, `cc_gradient` with `max_iterations` alone, and the thresholds of `mahoqc-cc-gradient` with `gradient_noise` and `energy_resolution`. [`cc_path_checks.py`](../../tools/mahoqc_regression/cc_path_checks.py) brings the final point or the reference into the form of `mahoqc-cc-gradient` and applies its checks, then those of the [MP2 paths](#mp2-path-checks) with these differences:

- `gradient_noise` has `cc_residual` and `cc_multipliers` besides; the bound of `energy_resolution` has four times the product of the norms of multipliers and residual for the terms of $\langle\lambda,\Omega\rangle$;
- in each row both numbers of evaluations and both residuals against their limits; both numbers are zero, and the residual of the multipliers null, exactly if the active spaces have no excitation; `ccsd_total` equal to `total` for `"ccsd"`; the last accepted row has the numbers and norms of the final point;
- for displaced points the sums of evaluations, at least one of each kind for every point, and both largest residuals, all zero without an excitation; norms and their changes are not negative, and nothing is known of their size;
- the text on the solution for a path exactly once, and never that of `mahoqc-cc-gradient`.

Direct `compare-output` has no case input to expand. When `results.final_geometry`
is selected for a self comparison, the comparator requires nonempty atom
lists and checks the element names in order against each document's own
`input.system.geometry.atoms` and across the two documents. This is not
validation of the full case echo or of unselected files.

<a id="external-reference"></a>
### External reference

```json
{
  "schema": { "name": "mahoqc-external-reference", "version": 1 },
  "sources": [
    {
      "kind": "program",
      "program": "…",
      "version": "…",
      "date": "…",
      "input": "external/program-name/input.txt",
      "quantities": [
        { "path": "results.total_energy", "value": "…", "unit": "hartree", "digits_reported": 10 }
      ]
    }
  ]
}
```

`kind` is `program` or `literature`. A program source is a black-box run under
[`SOURCE_INDEPENDENCE.md`](../../SOURCE_INDEPENDENCE.md): it records the program,
its version, the input MahoQC developers wrote for it, and the numbers it
printed. A literature source records the bibliography anchor and the table or
equation the value comes from. Values are stored as decimal text, as printed.

The rules of an external reference:

- a program source has `program`, `version`, `date`, `input` (a path below the
  case directory, by convention in `external/`, that must exist), and
  `quantities`; a literature source has `reference` (an anchor of
  [`bibliography.md`](../references/bibliography.md)), `location`, and
  `quantities`;
- a value is a real scalar, written as decimal text in a string;
- `digits_reported` is the number of significant digits of the value as
  printed, trailing zeros included, and must agree with the text;
- every quantity is listed in `comparison.json`, and is compared under the
  tolerance given there for the scalar type of the run;
- the bound is that tolerance widened by exactly half a unit in the last
  printed digit of the value, and by nothing more. For every scalar type the
  case lists, that half unit must not exceed the tolerance: the absolute bound,
  and the relative bound times the magnitude of the value. A value printed more
  coarsely cannot verify a run of that type; `check-regression-files` reports it,
  and `run-regression` fails every run of the case;
- a failure of an external comparison fails the test.

## Tools

| Tool | Purpose |
| --- | --- |
| `run-regression` | Runs the cases of a milestone and of all earlier milestones, and compares each output with its references; `--milestone` takes the short name (`M0`) or the directory name (`M000000`) |
| `compare-output` | Compares one output document with one reference under a comparison specification |
| `update-reference` | Regenerates a self reference and reports, per quantity, how much it changed |
| `migrate-schema` | Converts every input, reference, and comparison file, and the inputs of the samples, from one schema version to the next |
| `check-regression-files` | Verifies the layout of the milestone directories, and that every file is valid and at the current schema version |
| `check-samples` | Verifies the naming and layout of the samples and the files of each sample |

The tools live in `tools/` and are registered with CTest. Each pair of a case
and a scalar type is one CTest test, labelled with its milestone and with `fast`
or `slow`. Regression runs use one thread
([`runtime-model.md`](runtime-model.md#threads)).

Every tool exits with 0 on success, 1 on a failure or a refused operation, and 2
on a usage error. A failure to read a value, including a malformed number or a
side-car file that cannot be decoded, is reported as a failure with exit 1 and
never as an uncaught exception.

### Case names on the command line

`--case` names a case, never a path. `run-regression`, `update-reference`, and
`check-regression-files` reject a name that does not follow the case-name
pattern as a usage error, and a name that is not a case directory of exactly one
milestone directory as a failure.

<a id="running-a-case"></a>
### Running a case

A case is run for one scalar type in the scratch directory
`<work>/<tag>/<case>/`, which mirrors the tree: `molecules/` is copied, and the
input for the scalar type is written to `<milestone directory>/<case>/input.json`,
so that the
relative path of the geometry and the default prefix of side-car files are those
of the case. The output directory the input names is created there. Before the
scratch directory of an earlier run is removed, its resolved path must lie
strictly inside the resolved work directory; otherwise the run is refused and
nothing is removed.

The program is run with one thread: the thread variables of OpenMP and of the
common BLAS and LAPACK libraries are set to 1. `MAHOQC_BASIS_DATA_DIR` is
removed from the environment of every run, so that the executable of the build
tree reads the basis-set data directory of the build tree, the copy of the
committed data, and every self reference is produced from the committed data
([`basis.md`](basis.md#finding-the-data-directory); M2 part C). The output must record
`provenance.threads.linear_algebra` as 1; any other count, `null`, or a missing
record fails the run. The exit status must agree with the document: 0 with
`success`, nonzero with `error`. A run fails when the output states another
scalar type than the one requested. These checks apply to the run of an
[expected error](#expected-errors) as well, which must write an error
document.

For successful M4 SCF and standalone symmetry cases, also check the
[discrete symmetry fields](../verification/symmetry.md#implementation-record-part-d)
against the same-type archive in this run, not in the higher-precision
rounding-error comparison. Check the effective geometry limits separately
from the echoed override, both here and when validating stored references.

<a id="ctest-registration"></a>
### CTest registration

A test is named `regression:<case>:<tag>`, labelled `regression`, the short name
of its milestone (`M0` for a case in `M000000`), and its speed, and has a CTest `TIMEOUT` of 300 seconds for a `fast` case and
1800 seconds for a `slow` one. A scalar type is registered only when the build
enables it. The test of an [expected error](#expected-errors) has the same
name, labels, and timeout and the additional label `expected-error`, so that `ctest -L expected-error` runs the expected errors
alone; `run-regression --list` marks it with a seventh field, `success` or
`expected-error`. The executable a case names is the CMake target of that name; when
the target does not exist, the test is registered and fails.

A case that cannot be loaded (for example, an invalid comparison
specification) is registered as the single test `regression:<case>:invalid`,
labelled `regression` and its milestone, which runs `check-regression-files` on
that case and fails; the other cases stay registered. When the regression files
cannot be listed at all (a problem of the layout of
[the milestone directories](#milestone-directories)), the test
`regression:configuration-error` is registered in their place. It always fails
with the message of the listing and carries the label `regression` and the
short-name label of every milestone directory. The test `regression-files`,
which runs `check-regression-files` on the whole tree, carries the label
`regression`.

<a id="measuring-the-speed"></a>
### Measuring the speed

Status: proposed in implementation and approved by the owner on 2026-12-10;
it answers the open question of the review of M2 part C (program time or
CTest test time, and under what load). The rule first approved measured the
wall time on an idle host; because the host of the record could not be made
idle, the owner changed it on 2026-12-10 to the CPU time, which can be
measured under load without adding to it. The decision of the owner of
2026-12-10 in [Choices made in drafting](#choices-made-in-drafting) (Release
build, every listed type) stands; the rule below makes it precise.

**Rule.** A case is `slow` when, for at least one scalar type it lists, the
CPU time of its CTest test `regression:<case>:<tag>` exceeds 10 seconds,
measured as follows; otherwise it is `fast`:

- the CPU time is the user and system time of the CTest process and all its
  child processes (the program and the comparison), for example as reported
  by `/usr/bin/time` around `ctest`;
- the host is the host of the verification record: the machine on which the
  measurement recorded in the verification record of the module is made,
  named there by its processor model;
- the build is a GCC Release build that enables binary128 and `mpfr`
  (`-DMAHOQC_ENABLE_BINARY128=ON -DMAHOQC_ENABLE_MPFR=ON`), with the GCC
  version recorded;
- the tests run one at a time (`ctest -R '^regression:<case>:<tag>$' -j1`);
  other load on the host is allowed, and the measurement may run at the
  lowest priority (`nice -n 19`) so that it adds as little load as
  possible; the 1-minute load average is recorded;
- the time of a test is the largest of three such runs;
- a case whose largest time lies near the limit, about 7 to 13 seconds, is
  labelled by the owner.

The measured times, the date, the processor, the GCC version, and the load
are recorded in the verification record of the module when a case is added
or its label is changed. A case measured on another host is labelled from the
measurement on the host of the verification record.

Reasons, from the measurements of M2 (GCC Release, four types, Intel Core
i5-9600, 6 processors):

- **The CTest test, not the program alone.** The label serves the selection
  of tests (`ctest -LE slow`) and the CTest `TIMEOUT`, both of which apply to
  the whole test. For large arrays the exact comparison takes most of it. In
  part C (2026-12-10, one test at a time, `run-regression --case`, wall time
  of the whole run, load not recorded), `integrals-water-ccpvdz` took 4.75 and
  6.38 s (binary64) and `integrals-h2-inline-d` 4.2 s (binary128), of which
  the program took at most 0.4 s.
- **CPU time, not wall time.** Under load the wall time of the same test
  varies by a factor of two or more: `integrals-h-inline-l6` (binary128)
  took 10.14, 8.00, and 6.41 s in three runs of `ctest -j8` (part C, CTest
  times, load not recorded), and 20.2 s alone on a host whose 1-minute load
  average was 21 to 25 from unrelated work. Its CPU time in the measurement
  of the rule was 6.15 to 6.59 s at a load average of 8 to 12. CPU time
  still varies somewhat with load (caches shared with other work), hence
  the largest of three runs and the band near the limit.
- **One named host.** The time depends on the processor and the compiler,
  so a case near 10 s could be `slow` on one machine and `fast` on another;
  naming the host of the verification record makes the label a function of
  one recorded measurement.

The M2 cases were measured under the rule on 2026-12-10
([`integrals.md`](../verification/integrals.md#speed-labels)); every M2 case
is `fast`. The warning of `run-regression` compares the program time alone
with 10 s; it is an early hint, not the rule, which needs the measurement
above. The limit of about 30 s per test of
[`README.md`](../verification/README.md#test-run-time) is a separate rule,
which applies in every configuration.

<a id="samples"></a>
## Samples

Samples are example inputs for users, kept apart from the regression cases:

```text
samples/
  README.md
  M000000/
    README.md                       a milestone directory without a sample holds only this
  M000003/
    hf-water-sto3g/                 a sample of milestone M3
      input.json                    a valid mahoqc-input document
      README.md                     what the sample shows and how to run it
      water.xyz                     the geometry, when the input refers to a file
```

Milestone directories follow the rules of
[the regression tree](#milestone-directories): `M` and the milestone number
padded to six digits, and a sample belongs to the first milestone that needs it
and is never moved to a later one. A sample name is lower-case words of letters
and digits joined by hyphens, unique across all milestone directories.

A sample is self-contained, so that a user can copy its directory: its geometry
is inline or an XYZ file in the sample directory, named by its plain file name,
which does not begin with `.`. A symbolic link anywhere under `samples/` (the
directory itself, a milestone directory, a sample directory, or a file in one)
is a problem and is never followed, and entries whose name begins with `.` are
ignored, as for the [regression tree](#milestone-directories).
A sample carries no reference values: a self reference, comparison
specification, external reference, or `external/` directory in a sample is a
problem. A sample directory holds `input.json`, a nonempty `README.md`, and the
XYZ file its input refers to, and nothing else, but for the `reference-input.json`
of a sample of `mahoqc-gausslet-mp2` and this and `space-input.json` of one of `mahoqc-gausslet-cc` (below).

Two checks are registered with CTest:

- `samples-files`, labelled `samples`, runs `check-samples`: the naming and
  layout above, the schema record of each input at the current version, its
  geometry file, which must be a valid XYZ file, and its `output.directory`;
- `sample:<sample>`, one test per sample, labelled `samples` and the short name
  of its milestone, runs `io_check_input` on its `input.json`. The program reads
  the input completely as an executable does, with the `io` reader for the
  requested scalar type, including the XYZ file and the conversion of every
  coordinate. As for a case, a sample is registered only when the build enables
  the scalar type its input requests; an input whose scalar type cannot be read
  is registered, and its test reports the problem. A sample reached through a
  symbolic link is not registered; `samples-files` reports the link.

The registration list `SYMMETRY_CAPABLE` selects `io_check_input --symmetry`
for SCF and standalone symmetry samples. This permits a positive finite
`symmetry_distance` even with implicit controls. `MP2_CAPABLE` selects
`--mp2` for MP2 samples: the same override plus the owned `mp2` object in
both reader passes. `CI_CAPABLE` similarly selects `--ci` and the `ci`
object, and `CC_CAPABLE` `--cc` and the `cc` object (M9), with `cc_residual`
and `cc_energy_change` in addition, both of which must be positive. `GAUSSLET_CAPABLE` selects `--gausslet`: the `gausslet` object and `gausslet_residual` (G4).
`GAUSSLET_MP2_CAPABLE` selects `--gausslet-mp2`: the `gausslet_mp2` object and no threshold (G5). A sample with this section
has one more file, `reference-input.json`, the input of `mahoqc-gausslet-scf` that makes its reference, with an inline geometry; the test
`sample:<sample>:reference` reads it with `--gausslet`. `GAUSSLET_CC_CAPABLE` selects `--gausslet-cc`: the `gausslet_cc` object and no threshold (G6). Such a sample has this file and `space-input.json`, the input of `mahoqc-gausslet-mp2` for its active space, read by `sample:<sample>:space` with `--gausslet-mp2`. In every other sample these files are a problem.
Since M11, part E, `CC_GRADIENT_CAPABLE` selects `--cc-gradient` (`cc`, `cc_gradient` and the four `cc_` thresholds of `mahoqc-cc-gradient`; `method.correlation` is refused).
Since part F `CC_OPTIMIZE_CAPABLE` selects `--cc-optimize` and `CC_FREQUENCIES_CAPABLE` `--cc-frequencies`, with `optimization` or `frequencies` besides; `method.correlation` must be `"ccsd"` or `"ccsd(t)"`.
Since M10, part F, `MP2_GRADIENT_CAPABLE` selects `--mp2-gradient` (`mp2`, `mp2_gradient`; `method.correlation` is refused),
`MP2_OPTIMIZE_CAPABLE` `--mp2-optimize` and `MP2_FREQUENCIES_CAPABLE` `--mp2-frequencies`: the same sections
with `optimization` or `frequencies`, and `method.correlation` must be `"mp2"`. Each admits exactly the thresholds of its program, all positive.
A sample of a path without this key fails, also when the key is misspelled. Any **other** unknown key of `method` is not seen, in all three modes:
the reader does not look at it, and the programs own the list of its keys. Other member checks belong to `mahoqc-mp2`, `mahoqc-ci` and `mahoqc-cc` respectively;
the thresholds of MP2 and CI are not known to this reader.
The converter example validates its calculation input here; its README
supplies the separate export request. Other modes of the sample reader do
not accept that override, regardless of the input sections.

`io_check_input` exits with 0 for a valid input, 1 for an invalid one or one
that cannot be read, with the error kind, location, and message, and 2 for a
usage error. Its own tests (`io-check-input-valid`, `io-check-input-rejects`,
`io-check-input-usage`, `io-check-input-usage-two-inputs`, `io-check-input-cc-threshold-*`, `io-check-input-mp2-*`) check the exit status
and the output together, because the tests of the samples rely on the exit
status.

`migrate-schema` migrates the inputs of the samples together with those of the
cases. The samples directory is `samples/` next to the regression directory and
is skipped when it does not exist; a directory given with `--samples-dir` must
exist, and one that does not is a usage error (exit 2), so that a mistyped path
never leaves the samples unmigrated. A symbolic link under either directory
refuses the migration, and entries whose name begins with `.` are not
migrated.

## Comparison rules

- Values are compared as exact rationals, not after conversion to `double`,
  so comparisons work for every scalar type. The OH azimuth rule below
  approximates only the rotation normalization before measuring distances.
- A value passes when its distance from the reference is within the stated
  tolerance. Agreement with a self reference and agreement with an external
  reference are reported separately.
- A comparison of a binary64 result with a higher-precision self reference of
  the same case measures the rounding error of the binary64 run. It is reported
  as such and is not a verification of the algorithm. It is the only comparison
  between different scalar types: `run-regression` makes it for every binary64
  run, and `compare-output` treats any other pair of different scalar types as a
  usage error.
- A missing result, a result with a different unit, or a result with a different
  shape is a failure, not a skipped comparison. So is a result of an
  [integer entry](#integer-results) that is not an integer.

### Numbers

- Every value becomes an exact rational number: decimal text exactly, and a
  binary side-car element exactly from its IEEE 754 interchange encoding.
- Before a comparison, an inline value of a binary type (binary32, binary64,
  binary128) is rounded to the type the document states, to nearest with ties
  to even, in exact rational arithmetic. The inline and the side-car form of
  the same value therefore compare equal. A value that rounds to infinity is a
  failure. An `mpfr` value is used as written.
- The decimal exponent written in a number in a regression file, an output
  document, or an mpfr side-car file is bounded: a value whose exponent exceeds
  100000 in magnitude is rejected as unsupported. The bound keeps every
  conversion finite; it lies far beyond any physical value.
- The number of digits of a value is not bounded, so mpfr values of any
  precision are read.
- An integer member (a schema version, a precision, a thread count, a
  dimension) lies in the range of a signed 64-bit integer, $-2^{63}$ to
  $2^{63}-1$; an integer outside it is rejected. Text longer than 19 digits is
  rejected without being converted.

<a id="oh-azimuth-alignment"></a>
### OH azimuth alignment

The optional comparison member `density_alignment: "oh_sto3g_azimuth"`
is specific to the two real spherical STO-3G OH fixtures with the bond on
z and O first. It requires `mahoqc-scf` and numerical entries for total,
alpha and beta. All three must be real $6 \times 6$ AO densities. It applies
when comparing with a self reference, including rounding-error reports;
external references use the ordinary unaligned comparison.

Only the O transverse p functions (zero-based indices 2 and 4) mix under
this rotation. The beta transverse block contains one occupied line. Read
a direction for that line from its column with the larger diagonal entry,
and fail if the direction vanishes. Align the output line to the reference
line, trying the two rotations that differ by a half turn because the line
has no sign. By the density definitions in
[`UHF-EQ-001`](../formulation/scf/hartree-fock.md#uhf-eq-001) and
[`ROH-EQ-001`](../formulation/scf/hartree-fock.md#roh-eq-001), the rotation
acts on both indices as $P \mapsto R P R^T$. Use the same rotation for all
three matrices, choosing the candidate with the smaller summed squared
entry error. Then compare every entry with its ordinary tolerance. The
line supplies the angle only; no density or occupation is rescaled.

[`scf_checks.py`](../../tools/mahoqc_regression/scf_checks.py) uses rational
arithmetic, with the square root for rotation normalization truncated to
320 fractional bits after scaling both directions to maximum component one.
The resulting coefficient error is below $2^{-319}$, negligible at the
fixture's tightest density margin (`3.5e-56`). No NumPy dependency is needed
for regression comparisons.

### compare-output

`compare-output` compares one output with one self reference or external
reference. The side-car files of a reference named `self-reference.<tag>.json`
are read by default from the sibling `self-reference.<tag>/`. Those of any other
document are read from its directory joined with its echoed `output.directory`;
an echoed directory that breaks the rule of the case input is not used.
`--output-files` and `--reference-files` override these defaults.

<a id="updating-references"></a>
## Updating references

A self reference is regenerated only by `update-reference`. The tool prints the
largest absolute and relative change of every compared quantity. The commit that
contains the regenerated file states the cause of the change and includes that
report. An external reference is never regenerated; it changes only when its
source is replaced, and the commit says why.

`update-reference` refuses, and writes nothing, when the output is not a
successful run of the requested scalar type, lacks a compared quantity, fails
the checks of a run, or echoes an input other than the case input for that
type. It writes the new JSON file and the new side-car directory to temporaries
in the case directory first. It then moves the old side-car directory aside,
moves the new one in, and replaces the JSON file last. If a step fails, the old
side-car directory is moved back, so the old JSON file and its side-car files
stay together, and the temporaries are removed.

`update-reference` also refuses an output whose source revision does not
identify a commit ([Self reference](#self-reference)). The option
`--allow-dirty` writes it anyway, with a warning, for a local experiment; such
a reference is not committed, and `check-regression-files` reports it.

A self reference is generated from a clean build of a committed revision and
records that revision without a suffix. The commit that contains the
reference therefore cannot be the revision it records: the hash of a commit
depends on the files in it. When code and its first references land together,
they go in two consecutive commits:

1. the first commit holds the code, without the new cases and without the CI
   requirements of their `regression:` tests;
2. the reference is generated with `update-reference` from a build of a clean
   checkout of that commit, whose `source_revision` has no suffix;
3. the second commit holds the cases, their references, and the CI
   requirements of their tests. It changes no file that affects the executable,
   so the references record the code they were generated from; the commit
   message includes the reports of `update-reference`.

<a id="migration"></a>
## Migration

When the schema version changes, `migrate-schema` rewrites every file in the
same commit. The tool then verifies that every number in every self reference is
identical, digit for digit, before and after. A change that also alters numbers
is made in two commits: the migration first, the numerical change second.

The rules of a migration:

- one run migrates one schema from version N to N + 1. Every file of that
  schema must be at version N; otherwise nothing is changed;
- a migration declares a path map: the old path and the new path of every
  number it moves. An entry applies to its path and to everything below it. A
  number not covered by the map stays at its path;
- the numbers of every self reference, comparison specification, and external
  reference are compared path by path, outside the schema record: a JSON number
  by its text, and a string that follows the JSON number grammar by its text.
  A number that changes its text, disappears, appears, or moves without being
  declared refuses the migration. An external value is therefore unchanged
  digit for digit;
- for a self reference, every side-car description keeps its file name and
  SHA-256 at its mapped path, every side-car file must match its checksum, and
  the size and checksum of every side-car file are compared again after the
  files are written;
- files are rewritten in the layout of the io writer, so hand-written formatting
  of comparison and external-reference files is not kept;
- every new file is first written to a temporary file next to its original; only
  when all of them exist are they renamed over the originals. An error while
  writing is reported with exit 1 and leaves the original files;
- the current version of each schema is recorded in the tools
  (`CURRENT_VERSIONS`) and, for `mahoqc-input` and `mahoqc-output`, in the `io`
  module. After a migration, `migrate-schema` checks that the recorded version is
  the new one, or prints the step of raising it in the same commit.

The migrations made so far:

| Schema | From | To | Change | Path map |
| --- | --- | --- | --- | --- |
| `mahoqc-input` | 1 | 2 | [M4 migration](symmetry.md#coordinated-migration): explicit off for historical SCF inputs and archived guesses | empty |
| `mahoqc-output` | 2 | 3 | Upgrade the identified echo schema as well, add historical-off to successful SCF results only; compare every original value except the two validated version transitions | empty |
| `mahoqc-output` | 1 | 2 | `"data_files": []` added to `provenance` after `constants_set`, and `"data_directory": null` to `run` where a document has one (M2 part C, [`input-output-schema.md`](input-output-schema.md#provenance)); every number of the 40 M1 self references unchanged | empty |

<a id="choices-made-in-drafting"></a>
## Choices made in drafting

| Topic | Decision |
| --- | --- |
| Language of the tools | Python. The tools are development aids; the MahoQC libraries and executables contain no Python and do not depend on it. |
| Output of other programs | Only the extracted values and the input written for the program are stored, not its complete output file. |
| Self references for other scalar types | `binary64` is required for every case. `binary32` and `mpfr` self references are kept for selected cases. |
| Fast and slow | A case that runs longer than 10 seconds is labelled `slow`. Decided by the owner on 2026-12-10: the 10 seconds are measured in a Release build, and a run of any scalar type the case lists, binary128 included, counts. A run of the same case can take several times longer in a Debug build with sanitizers, which does not change the label; the warning of `run-regression` for a `fast` case that took longer than 10 seconds is therefore meaningful only in a Release build. How the time is measured is stated in [Measuring the speed](#measuring-the-speed) (CPU time, owner decision of 2026-12-10). Every M2 case is `fast`; `integrals-h-inline-l6` was first labelled `slow` from its `ctest -j8` times and was relabelled `fast` by the owner on 2026-12-10 after the measurement ([`integrals.md`](../verification/integrals.md#speed-labels)). |
| Milestone membership | Decided by the owner on 2026-12-08: a case or sample belongs to the milestone whose directory holds it, `M` and the milestone number padded to six digits. The earlier milestone lists (`milestones/M<n>.json`, schema `mahoqc-milestone`) are removed; the schema is retired. |
| Layout problems and CTest | A layout problem of `regressions/` stops the listing, so that the failing placeholder test carries every milestone label, rather than leaving a misplaced case out of a milestone run. |
| Ignored entries | An entry whose name begins with `.` is ignored at every level of `regressions/` and `samples/`, rather than only `.gitkeep`, so that operating-system files such as `.DS_Store` never stop the registration of the cases. |
| Symbolic links | No symbolic link belongs under `regressions/` or `samples/`; a link is a problem of `check-regression-files` or `check-samples` and is never followed. |
| Sample validation | The layout is checked in Python (`check-samples`); the input is validated by the `io` reader itself (`io_check_input`), because the tools hold no complete statement of the input schema. |
| Integer results | Decided by the owner on 2026-12-08: integer results are compared exactly, through an `integer` entry of the comparison specification, so that the electron counts of M1 and later integer results are protected by the regression suite. |
| Expected errors (approved by the owner on 2026-12-10) | A case states per scalar type an expected error document (kind, location, message fragments) in `expected_errors` of its comparison specification, and stores no self reference for that type ([Expected errors](#expected-errors)), rather than storing the error document as a self reference, so that a change of the expected error is a change of the specification made by hand and never regenerated from a run. |
| Speed measurement (approved by the owner on 2026-12-10; the rule changed by the owner on 2026-12-10 from the wall time on an idle host to the CPU time; measured on 2026-12-10, [`integrals.md`](../verification/integrals.md#speed-labels) of verification) | The CPU time of the CTest process and its children for each test, one at a time on the host of the verification record, load from other work allowed, at the lowest priority, in a GCC Release build with binary128 and `mpfr`, the largest of three runs ([Measuring the speed](#measuring-the-speed)), rather than the program time, the wall time, or a time under `ctest -j8`. |
