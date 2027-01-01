# MahoQC Development Rules

## Mission and authority

MahoQC is an equation-first, source-independent quantum chemistry program.

Code is downstream of formulation. Code does not define the mathematics.

The required scientific development chain is:

```text
permitted scientific literature
        ↓
working notes
        ↓
independent derivation
        ↓
normative formulation
        ↓
implementation design
        ↓
implementation
        ↓
verification
        ↓
provenance
```

Quantum-chemistry-specific code MUST NOT be written first and documented
retrospectively merely to justify an existing implementation. This document
is the operational instruction set for human and AI-assisted development.

[`SOURCE_INDEPENDENCE.md`](SOURCE_INDEPENDENCE.md) is the detailed normative
source-independence policy. [`docs/formulation/notation.md`](docs/formulation/notation.md)
is the normative notation specification for MahoQC. A rule in either document
that is more specific to its subject remains authoritative; this document MUST
NOT be interpreted to weaken either policy.

## Required reading

Before modifying quantum-chemistry-specific code, mathematical documentation,
or scientific tests, developers and AI agents MUST read:

- [`SOURCE_INDEPENDENCE.md`](SOURCE_INDEPENDENCE.md);
- [`docs/formulation/notation.md`](docs/formulation/notation.md); and
- all relevant files under `docs/formulation/`, `docs/derivations/`,
  `docs/design/`, `docs/verification/`, and `docs/provenance/` for the topic
  being changed.

`docs/formulation/notation.md` is the normative notation specification for
MahoQC. AO/MO/index conventions and other detailed notation MUST be maintained
there, not copied into multiple independent policy documents. If notation is
unclear or incomplete, update the normative notation document first and record
the resulting decision before proceeding.

All program text MUST be written in English. This includes identifiers,
comments, error messages, diagnostics, scripts, test names, CMake comments,
Docker comments, and CI comments. Scientific documentation MUST remain
consistent with repository language and notation policy.

## Source independence

Source independence is non-negotiable. Source code from another quantum
chemistry program MUST NOT be used as an implementation reference for MahoQC,
regardless of license. This includes BSD, MIT, Apache, GPL, academic source
licenses, public-source software, and commercial source. The purpose is
implementation independence, not merely license compatibility.

For quantum-chemistry-specific work, contributors MUST comply with the full
policy in [`SOURCE_INDEPENDENCE.md`](SOURCE_INDEPENDENCE.md). In particular,
another quantum chemistry implementation MUST NOT be used to determine:

- algorithms or recurrence implementation;
- function decomposition, class hierarchy, or internal architecture;
- data structures, tensor layouts, or memory layouts;
- numerical thresholds or special cases;
- optimization techniques;
- basis handling or integral implementation; or
- debugging strategy.

Developers MUST NOT:

- clone or browse another QC repository for implementation study;
- search GitHub or another code host for an implementation of a MahoQC
  algorithm;
- translate, port, or rewrite another QC implementation with changed syntax or
  names;
- structurally imitate another program;
- use another QC routine or source-derived pseudocode, documentation, test
  fixture, or generated source; or
- inspect another QC program's source to diagnose a discrepancy.

There is no license-based exception to these rules. If the acceptability of a
source is uncertain, it MUST NOT be used as an implementation source until the
issue is resolved through independent formulation and provenance review.

### Black-box external validation

External quantum chemistry programs MAY be used only as black-box numerical
validators. Permitted comparisons include externally visible energies,
integrals, gradients, orbital energies, density matrices, excitation energies,
and other documented numerical outputs. Their source code, package internals,
generated intermediates, disassembly, and source-linked behavior MUST NOT be
inspected.

External agreement is evidence for a cross-check, not a formulation or an
implementation authority. When MahoQC disagrees with another program, the
mandatory route is:

```text
reproduce discrepancy
        ↓
reduce to minimal test case
        ↓
inspect MahoQC formulation
        ↓
return to permitted literature
        ↓
derive expected behavior independently
        ↓
correct formulation if necessary
        ↓
correct implementation
        ↓
rerun independent verification
```

The route MUST NOT be replaced with `discrepancy → inspect competing source
code`.

### AI-assisted development

AI-assisted development does not bypass the MahoQC source-independence policy.
AI tools MUST NOT intentionally be asked to retrieve, inspect, reproduce, port,
translate, or imitate another QC implementation; explain its internal
algorithm from a competing source tree; or diagnose MahoQC by reading
competing source code.

Preferred AI inputs are MahoQC formulation, derivation, design, verification,
and provenance documents; permitted scientific literature; mathematics;
numerical analysis; tests; and explicit requirements. Generated output that
appears suspiciously similar to identifiable external source code MUST NOT be
merged. Return to the MahoQC formulation and independently rewrite the affected
work.

### Default rule

When in doubt, do not guess, do not consult another quantum chemistry
implementation, and do not implement first. Return to the MahoQC formulation
and permitted scientific literature. Preserving implementation independence
takes priority over development speed. Any prior prohibited source exposure
MUST be disclosed and handled under the contamination procedure in
`SOURCE_INDEPENDENCE.md`.

## References and local material

Local papers, books, scans, OCR output, and other reference material MUST be
kept under the ignored local-only path:

```text
local/
└── references/
    ├── books/
    ├── papers/
    └── standards/
```

The entire `/local/` path MUST remain outside version control. Material under
`local/references/` is reference-only. It MUST NOT be copied into tracked
public documentation as prose, distinctive wording, pseudocode, figures,
tables, diagrams, or substantial textual passages. Use it for independent
understanding, then write original material through this path:

```text
local/references/
        ↓
independent understanding
        ↓
docs/notes/
        ↓
docs/derivations/
        ↓
docs/formulation/
```

Redistribution rights MUST be respected. If rights are unclear, do not commit
the material. Do not claim that a reference was consulted if it was not
actually consulted.

Bibliographic metadata belongs in `docs/references/`. DOI and ISBN values MUST
be verified against an authoritative source before commit. Never guess a DOI
or ISBN. AI-generated bibliography metadata MUST NOT be trusted without
verification; if an identifier cannot be verified, omit it rather than
inventing one. External equation numbers and MahoQC equation IDs are separate
namespaces and MUST be recorded distinctly.

A misprint or an unsettled difference found in a source MUST be entered in
[`docs/references/misprints.md`](docs/references/misprints.md) in the same
commit as the work that found it, with page, place (equation, table,
reference or text), evidence and class. A correction published for that place
has class C; every other entry has class B until both the evidence and a
second reader of the page image meet the definition of class A given there.
The evidence is the source itself or an independent derivation, never another
program. The formulation MUST NOT cite that page as authority, and no entry may
contain a private path.

What the sources do not determine about a method MUST be entered in
[`UNDECIDABLES.md`](UNDECIDABLES.md) in the same commit as the work that found
it: a missing number, an undefined rule, a contradiction that no source
settles. Each entry has a permanent ID, a state (open, inferred or accepted)
and what MahoQC does about it. A gap MUST NOT be filled silently, from memory,
or from another program. A reading is inferred only if published numbers exclude
the others by clearly more than their rounding, and it MUST be named as inferred
in the manual and in the output. Only the owner accepts an entry. An entry is
not deleted or renumbered when it is settled; its state changes, with evidence
and date (owner decision, 2027-01-01).

## Documentation layers

Documentation directories have distinct roles. A document MUST NOT silently
take over another layer's authority.

### `docs/notes/`

Non-normative working material MAY contain exploratory derivations, questions,
comparisons of published mathematical approaches, incomplete reasoning,
unresolved issues, numerical experiments, and research notes. Errors and dead
ends are acceptable when clearly marked. Notes do not define MahoQC
mathematics.

### `docs/derivations/`

Auditable mathematical derivations SHOULD contain starting equations,
assumptions, definitions, intermediate equations, transformations, symbolic
verification references, and the final derived result. This layer records how
a MahoQC formula was obtained; it does not replace the normative formulation.

### `docs/formulation/`

The normative mathematical specification is the authoritative definition of
MahoQC mathematics. Implementation follows formulation; formulation does not
follow implementation. Substantive mathematical changes in this directory
require scientific review. The notation authority is
[`docs/formulation/notation.md`](docs/formulation/notation.md).

### `docs/design/`

Design documents map the mathematical specification into software design.
They MAY define data representations, API boundaries, index ordering, memory
layout, algorithms selected from permitted literature, ownership and lifetime
rules, error handling, and numerical strategy. Design documents MUST NOT
redefine mathematics.

### `docs/verification/`

Verification documents explain why a mathematical or computational result is
considered verified. They MAY record source-fidelity checks, derivation and
symbolic checks, analytic special cases, invariants, high-precision numerical
reference calculations, and bounded black-box external comparisons.

### `docs/provenance/`

Provenance records maintain traceability among literature, derivation,
equations, design, implementation, tests, and verification. Update
`docs/provenance/derivation-map.md` or the repository's corresponding record
when significant scientific functionality is added. The contribution record
template in that directory SHOULD be used for significant work.

<a id="docsmanual"></a>
### `docs/manual/`

The user manual is written in English for people who run the MahoQC
executables. It MUST be kept complete for every milestone, including the
milestones completed before this rule (owner decision, 2026-12-14). For every
user-visible feature it MUST state:

1. **What was added and its details**: the executable, every input key with
   its type, default and allowed values, the output members and units,
   side-car files, warnings, errors and exit status, and the limits of the
   feature (scalar types, refused cases).
2. **Links to the derivations**: Markdown links to the equations in
   `docs/derivations/` and `docs/formulation/` that the feature computes,
   using their equation IDs, and to the design document of the module.
3. **The basis, with citations**: the published sources the method rests on,
   cited from [`docs/references/bibliography.md`](docs/references/bibliography.md)
   (authors, year, DOI), and the verification record in `docs/verification/`.

The manual describes; it does not define. Mathematics stays in
`docs/formulation/`, interfaces in `docs/design/`. The manual MUST NOT copy
text, tables or pseudocode from sources. Worked examples link to `samples/`
instead of duplicating them.

The manual is updated at every milestone so that it never goes stale (owner
decision, 2026-12-14):

- A milestone that adds or changes an executable, an input key, an output
  member, a default, a warning or an error updates the manual in the same
  milestone, in the same commits as the code. A milestone is not done while
  its manual pages are missing or out of date (ROADMAP exit criterion 8).
- At the close of every milestone the whole manual is re-read against the
  code: every documented command and example is run again with the
  milestone's executables, and every page records the milestone at which it
  was last verified ("Verified at M*n*").
- `tools/check-manual.py` runs in CI and fails when an executable or input key
  has no manual entry, when a feature lacks its derivation or basis section,
  when a linked equation, sample, regression case or source no longer exists,
  or when a page was last verified before the latest milestone marked Done in
  [`ROADMAP.md`](ROADMAP.md).
- The review of each implementation part checks the manual changes with the
  code.

## Equation-first workflow

Every significant quantum-chemistry-specific feature MUST follow this sequence:

1. identify permitted scientific sources;
2. study the relevant mathematics;
3. create or update `docs/notes/`;
4. produce an independent derivation under `docs/derivations/` when the work
   is nontrivial;
5. establish the normative result under `docs/formulation/`;
6. define verification criteria before or alongside implementation;
7. document implementation design under `docs/design/` when necessary;
8. implement;
9. add independent scientific tests; and
10. update provenance.

Steps 3–6 MUST NOT be reconstructed after implementation merely to justify
code that already exists.

Before writing significant scientific implementation, the following acceptance
criteria MUST be satisfied. A milestone MAY stop before implementation only
when its explicit scope ends at documentation or verification planning:

```text
[ ] required notation is defined
[ ] permitted references are identified
[ ] working notes exist where needed
[ ] nontrivial derivation exists
[ ] normative formulation exists
[ ] equations have stable IDs
[ ] algorithmic choice is documented
[ ] assumptions are explicit
[ ] verification strategy is defined
[ ] independent oracle is identified where practical
[ ] provenance is recorded
```

## Stable equation identification

Mathematical equations are part of MahoQC's auditable specification. Every
displayed mathematical equation in `docs/formulation/` and `docs/derivations/`
MUST have a stable permanent equation identifier. Important equations in
`docs/verification/` SHOULD refer to existing equation IDs where applicable.
Working equations in `docs/notes/` MAY use temporary identifiers, but every
equation promoted into `docs/derivations/` or `docs/formulation/` MUST receive a
permanent ID.

Equation IDs use:

```text
<TOPIC>-EQ-<NNN>
```

The initial centrally documented topic prefixes are:

| Prefix | Topic |
| --- | --- |
| `GEO` | Molecular system: geometry, nuclear repulsion, electron counts |
| `GBS` | Gaussian basis functions |
| `GPT` | Gaussian product theorem |
| `OVL` | Overlap integrals |
| `KIN` | Kinetic-energy integrals |
| `BOY` | Boys functions |
| `NAI` | Nuclear-attraction integrals |
| `ERI` | Electron-repulsion integrals |
| `RDM` | Reduced density matrices |

New prefixes MAY be introduced when necessary, but their meanings MUST be
documented centrally and an existing prefix MUST NOT later be assigned a
different meaning.

Once committed, an equation ID MUST NOT be renumbered merely because equations
are inserted or removed, reused for another mathematical statement, or silently
changed in mathematical meaning. IDs SHOULD survive document reorganization.
If an equation is removed, its ID becomes retired and MUST NOT be reused. Gaps
in numbering are acceptable. Stable identity is more important than continuous
numbering.

Use the repository's canonical representation, conceptually:

```markdown
<a id="gpt-eq-003"></a>
**Equation `GPT-EQ-003`**

$$
\alpha (x-A)^2 + \beta (x-B)^2
=
p(x-P)^2
+
\frac{\alpha\beta}{p}(A-B)^2.
$$
```

The canonical visible ID is uppercase and its Markdown anchor is lowercase.
The anchor and visible ID MUST agree. When a stable ID exists, important
equations MUST NOT be referenced only as “the equation above”, “the previous
equation”, “Eq. (3)”, or “the following equation”.

## Equation index tables

Every tracked document under `docs/formulation/` or `docs/derivations/` that
contains one or more permanent equation IDs MUST include an `Equation index`
table near the beginning of the document. The table MUST contain one row for
every permanent `*-EQ-*` declaration in that document and MUST have these
columns:

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`NOT-EQ-001`](docs/formulation/notation.md#not-eq-001) | Atomic units | [`NOT-EQ-001`](docs/formulation/notation.md#not-eq-001) |

The description MUST be a short, accurate explanation of the equation and
MUST NOT replace the normative equation. The equation ID and canonical-link
cells MUST link to the stable explicit equation anchor. Links MUST be relative
repository links, with the relative path adjusted for the document's
location. A derivation table SHOULD link to the corresponding normative
formulation when one exists; otherwise it MUST link to the canonical equation
in the derivation document itself.

The table MUST be updated whenever an equation is added, removed, retired, or
its canonical document changes. Equation tables are navigation aids, not a
second mathematical specification: the displayed equation and its stable
anchor remain authoritative. Documents in `docs/notes/` MAY use a temporary
working-equation table, but MUST NOT present it as normative.

## Markdown links and navigable traceability

Scientific traceability in MahoQC SHOULD be navigable directly from rendered
GitHub Markdown. Stable equation IDs referenced from tracked Markdown MUST be
linked to their canonical equation anchor where a target exists. Tracked
scientific documents SHOULD link to referenced formulation documents,
derivations, symbolic verification scripts, implementation files, and
scientific tests when those targets exist in the repository.

Internal repository navigation MUST use relative Markdown links. Hard-coded
GitHub owner/repository URLs MUST NOT be used for internal targets, so links
continue to work in forks, branches, local viewers, and future repository
moves. Links from tracked documentation into `local/` MUST NOT be added.
Offline internal-link validation is provided by
[`tools/check-doc-links.py`](tools/check-doc-links.py) and is part of the
repository QA path.

## GitHub mathematical rendering

Scientific Markdown MUST use GitHub-renderable LaTeX mathematics. Inline
mathematics uses `$ ... $` and displayed mathematics uses `$$ ... $$`.
`docs/formulation/` and `docs/derivations/` MUST use `$$ ... $$` for displayed
equations. Legacy `\[ ... \]` display syntax SHOULD NOT be introduced.
Mathematical content MUST remain textual LaTeX and MUST NOT be replaced by
rendered image files. These rendering rules do not weaken the stable equation
ID requirement: every displayed equation in the formulation and derivation
layers still requires its explicit anchor and visible equation ID.

For reliable GitHub rendering, a display equation MUST be a standalone
Markdown line. The preferred form for a multiline equation is a blank line,
an opening `$$` on its own line, the LaTeX body, a closing `$$` on its own
line, and a blank line. A short equation MAY instead use the single-line form
`$$ ... $$`, with both delimiters and the complete LaTeX expression on that
line and no surrounding prose. This single-line form MUST be used when it
avoids a GitHub rendering failure for a particular equation. Inline
expressions MUST use paired `$` delimiters and SHOULD remain on one Markdown
line. Legacy `\(...\)` inline delimiters MUST NOT be introduced. Mathematical
differential elements SHOULD use explicit upright notation such as
`\mathrm{d}u` rather than relying on ambiguous punctuation or source
formatting. In a single-line `$$ ... $$` block, ordinary spaces MUST be used
around differential elements; do not use `\,` or `\;` spacing commands when
they can be misread by a Markdown renderer.

### GitHub-safe LaTeX tokens

Mathematical subscripts and superscripts MUST use braces whenever there is any
possibility of ambiguity. Complex conjugation MUST be written as `^{\ast}`;
literal `^*` and `^{*}` MUST NOT be used in scientific Markdown because the
asterisk can be interpreted as Markdown emphasis or be corrupted by a
renderer. Differential elements SHOULD be written as `\mathrm{d}\mathbf r`
with ordinary whitespace between adjacent factors. These rules preserve the
mathematical meaning while avoiding GitHub rendering failures such as
`^{_}`, missing-brace diagnostics, or punctuation replacing spacing commands.

The canonical GitHub-rendered form is:

````markdown
<a id="ovl-eq-002"></a>
**Equation `OVL-EQ-002`**

$$
I_n(p) = \int_{-\infty}^{\infty} u^n e^{-p u^2}\,\mathrm{d}u
$$
````

Before committing Markdown changes, run
[`tools/check-markdown-math.py`](tools/check-markdown-math.py). The checker
MUST ignore fenced code examples, MUST reject malformed or legacy delimiters,
and MUST verify that display blocks are structurally complete. It is registered
with CTest and complements, but does not replace, the equation-ID checker.
Local static checks establish GitHub-compatible source structure; they MUST NOT
be described as a full TeX or GitHub rendering engine.

Important definitions MAY receive `<TOPIC>-DEF-<NNN>` IDs, assumptions MAY
receive `<TOPIC>-AS-<NNN>` IDs, and nontrivial transformations SHOULD receive
`<TOPIC>-TR-<NNN>` IDs. These semantic IDs do not replace equation IDs: every
displayed mathematical equation still requires an `EQ` ID.

Nontrivial transformations SHOULD record their source and destination equation
IDs, definitions, assumptions, symbolic verification program, and verification
status. For example:

```text
GPT-TR-001

From: GPT-EQ-001
To: GPT-EQ-003
Using: GPT-DEF-001, GPT-DEF-002
Assumptions: GPT-AS-001
Verification: tools/symbolic/verify_gaussian_product.py
```

If the repository contains `docs/provenance/equation-id-registry.tsv`, it is
the persistent registry. Active IDs MUST agree with their document and anchor;
retired IDs MUST remain reserved. Retired entries MUST NOT be deleted merely
to compact numbering, and equation IDs MUST NOT be automatically renumbered.

## Symbolic derivation verification

Nontrivial mathematical transformations SHOULD be machine-checkable whenever
practical. Human-readable derivations belong under `docs/derivations/`;
symbolic verification programs belong under `tools/symbolic/`. SymPy is an
appropriate default when useful.

A symbolic verification program MUST identify exactly what it verifies. Its
header MUST identify source equation IDs, target equation IDs, assumptions,
and the relevant derivation document. Verification SHOULD check individual
nontrivial transformations, such as `EQ-001 → EQ-002 → EQ-003`, rather than
only comparing the first and last expressions.

Where practical, symbolic verification MUST use exact symbolic arithmetic,
avoid floating-point arithmetic for algebraic identity proofs, state
assumptions explicitly, and verify that an identity difference simplifies
exactly to zero. When symbolic proof is unavailable, use an independent
high-precision numerical check and label it as such. A numerical spot check
MUST NOT be described as a symbolic proof.

Every assumption required by a symbolic derivation MUST appear in both the
derivation documentation and the symbolic verification program. Examples
include positivity, integer bounds, and real-coordinate assumptions. Hidden
CAS assumptions MUST NOT be relied on.

Symbolic verification supports the formulation; it does not define the
mathematics. The normative mathematical statement lives in `docs/formulation/`.
SymPy output, generated algebra, tests, and source comments refer to that
specification and do not replace it.

## Scientific correctness and verification

Every scientific implementation MUST distinguish three correctness questions:

1. **Source fidelity:** was the starting definition or equation correctly
   understood from permitted literature?
2. **Mathematical correctness:** is MahoQC's derivation from that starting point
   mathematically sound?
3. **Implementation correctness:** does production code evaluate the MahoQC
   mathematical specification correctly?

Evidence for one layer does not automatically prove the others.

A production algorithm MUST NOT be validated solely against another
implementation of the same algorithm. Where practical, use an independent
mathematical or numerical oracle that does not share the production algorithm,
such as an analytic special case or independent high-precision quadrature.
Production recurrence versus the same recurrence rewritten in test code is not
sufficient as the only validation.

Prefer verification evidence in approximately this order:

```text
exact mathematical identity
        ↓
independently derived analytic special cases
        ↓
symmetry / invariants / limiting behavior
        ↓
independent arbitrary-precision numerical reference
        ↓
black-box external QC comparison
```

Tests SHOULD use mathematical invariants such as normalization, symmetry,
Hermiticity, translation invariance, permutation symmetry, contraction
linearity, limiting cases, and required positivity. Prefer meaningful tests to
unexplained golden decimal constants. If a golden value is used, document how
it was independently obtained.

Independent reference programs MAY use Python, SymPy, `mpmath`, or other
general mathematical and numerical tools. They MAY live under `tools/` or
`tests/reference/`, but MUST comply with source-independence rules and MUST
NOT be copied or adapted from another QC implementation.

Nontrivial production formulas SHOULD reference their normative equation IDs,
for example:

```cpp
// Implements OVL-EQ-014 and OVL-EQ-016.
```

Do not copy an entire derivation into source comments. Scientific tests SHOULD
identify the equation, transformation, or mathematical property they verify,
for example:

```cpp
// Verifies OVL-EQ-014 for the normalized same-center case.
```

Concise test names plus an explanatory comment are preferable to unreadably
long names containing every provenance field.

Numerical tolerances MUST be justified. Distinguish floating-point comparison,
algorithmic, and physical/convergence tolerances. Do not scatter unexplained
constants such as `1e-8`, `1e-10`, or `1e-12` through scientific tests, and do
not change tolerances merely until a disagreement disappears.

## Provenance and traceability

Every significant quantum-chemistry-specific result SHOULD be traceable through:

```text
published literature
        ↓
independent MahoQC notes
        ↓
derivation
        ↓
stable MahoQC equations
        ↓
normative formulation
        ↓
design
        ↓
implementation
        ↓
tests
        ↓
verification
```

The provenance record MUST make the literature, derivation, equations, design,
implementation, tests, and verification discoverable. Update
`docs/provenance/derivation-map.md` or the corresponding repository record when
scientific functionality is added. Record black-box validation separately from
derivation. Record prior source exposure and AI assistance honestly.

## Development environment and dependencies

The mandatory reproducibility boundary is ordinary CMake configure, CMake
build, and registered CTest QA with a C++20 compiler:

```bash
cmake --preset dev
cmake --build --preset dev
ctest --test-dir build/dev --output-on-failure
```

Behavior on one host alone MUST NOT be treated as proof; CI runs the same
boundary. When a required development dependency is added, update the
documentation and the CI configuration.

General-purpose infrastructure such as BLAS, LAPACK, MPI, OpenMP, compiler and
runtime infrastructure, and general mathematical libraries MAY be used under
project policy. A quantum-chemistry-specific library MUST NOT be introduced
silently to implement functionality MahoQC intends to derive and implement
itself. Such an exception requires explicit architectural and provenance review;
the detailed prohibition in `SOURCE_INDEPENDENCE.md` remains in force.

For new scientific functionality, prioritize correctness, clarity,
traceability, independent verification, maintainability, and then performance.
Do not obscure a reference path with premature vectorization, GPU kernels,
screening, caching complexity, code generation, or algorithm-specific
micro-optimization. Optimization comes after the mathematical and numerical
reference path is established.

## Milestones and scope

Do not proceed to a later scientific layer merely because it is easy to
implement. If an earlier layer lacks its required derivation, formulation,
verification, tests, or provenance, stop at that layer. For example, do not
proceed from integrals to SCF while the integral layer is not auditable and
independently verified.

When a task defines a scientific boundary, remain within it. Do not add “small
useful extras”, an “obvious next step”, temporary SCF code, or another
algorithm without explicit authorization. Clean, auditable milestone order is
part of MahoQC's provenance model.

[`ROADMAP.md`](ROADMAP.md) is the authority on milestone order, scope, and exit
criteria. The closing commit of a milestone removes `-dev` from the line
`set(MAHOQC_MILESTONE ...)` of the top-level `CMakeLists.txt` and is tagged with
its version text ([closing a milestone](ROADMAP.md#closing-a-milestone)).

## Architecture decisions

The following decisions are binding. Their detailed form is specified in
[`docs/design/architecture.md`](docs/design/architecture.md).

- The implementation language is C++20. The libraries in `modules/` and the
  executables in `apps/` are C++ only. Python is used for development tools:
  repository checks, symbolic verification, and the regression harness. MahoQC
  itself does not contain Python and does not depend on it at build time or
  run time.
- Quantum-chemistry code is templated over the scalar type, from binary32 to
  multiple precision, real and complex. A fixed `double` MUST NOT be written
  into quantum-chemistry code, and bare floating-point literals MUST NOT appear
  in templated code.
- BLAS and LAPACK are called directly through the MahoQC linear-algebra module.
  Matrices are stored column-major. MPLAPACK provides the same routines for
  multiple-precision scalar types.
- Hartree atomic units are used internally. Unit conversion happens only at the
  input and output boundary, with factors from one stated CODATA release defined
  in exactly one place.
- MahoQC is modular. Modules have one-directional dependencies, and a module
  MUST NOT reach into another module except through its public headers.
- Exchange-correlation functionals and their derivatives are derived and
  implemented in MahoQC. No functional library is used.
- Each module has an executable that reads JSON and writes JSON. Large arrays
  are written to binary side-car files described by the JSON output. Standard
  output carries JSON only, with one exception (owner decision, 2026-12-24):
  `--version` given alone is the only output that is not JSON. The schema is
  defined by MahoQC and is the authoritative format. QCSchema and FCIDUMP are
  supported through converters outside the modules, written from their
  specifications.

## Regression suite

Regression inputs and reference results live under
[`regressions/`](regressions/README.md): shared geometries in `molecules/` and
one directory per milestone holding that milestone's cases. Example inputs for
users live under [`samples/`](samples/README.md), organised the same way and
without reference values. A milestone passes when the cases of its own directory
and of every lower-numbered milestone directory pass. The rules in those
documents are binding.

Regression cases MUST live in `regressions/M<6-digit milestone>/<case>/` and
samples in `samples/M<6-digit milestone>/<sample>/`; milestone M0 is `M000000`.
The zero padding keeps `ls` in milestone order. A case or sample belongs to the
first milestone that needs it and MUST NOT be moved to a later one.
[`ROADMAP.md`](ROADMAP.md) keeps the short milestone names M0, M1, ....

In particular:

- a self-reference value records the commit, scalar type, and constants set that
  produced it, and is a change detector, not verification evidence;
- an external reference value is never edited to follow a MahoQC change;
- a change of format is migrated mechanically in the same commit and MUST leave
  every reference number bit-identical; and
- a change that alters numbers MUST state its cause and size in the commit that
  regenerates the references.

A milestone is implemented in parts (part A, part B, ...). During a milestone,
the local test runs of each part, its fixes and its verification are limited to

- the tests of the part itself; and
- if the part changes existing code, the tests of that code.

They are selected with `ctest -R <pattern>` and run in every build configuration
once for each part, after its last fix; if sources change later, the tests
concerned run again. Before that, one fast configuration is enough, with the
sanitizers once at the end of the implementation. One OpenBLAS kernel is enough,
Haswell; a test must keep a distance from its limits instead of being tried on
many kernels. Plant few faults, chosen for the errors that would matter, and
record results in short (owner decisions, 2026-12-29). Do
not run the other tests or any regression test (CTest names `regression:*`) per
part. A part that changes the code of existing programs also compares their
outputs with the previous commit over the regression and sample inputs. The
whole suites, regression tests included, run locally in every configuration
once, at milestone closure. The CI runs once for each part, started by hand on
its last commit after the push, and with the long checks at milestone closure;
a push to `main` alone starts nothing (owner decision, 2026-12-27). A part is
not complete before its CI run has passed.

## Delegating to external agents (Pi)

The owner may ask for work to be delegated to the Pi coding agent, naming the
model and effort for each role (for example "implementer, reviewer and judge:
Pi gpt-6.3-astra medium"). The agent that orchestrates the delegation runs it
as follows.

- **Model.** Use the model and thinking level the owner named, for example
  `--model openai/gpt-6.3-astra --thinking medium`. For OpenAI models use the
  `openai` provider, not `openai-codex`, which often stalls without output.
- **Progress.** Run with `--mode json` and redirect the output to a file in a
  scratch directory outside the repository (for example `<scratch>/pi/<role>.jsonl`).
  The events (messages, tool calls) are written as they happen, so a stalled run
  is noticed early; `pi -p` without `--mode json` prints nothing until the end.
- **Background and limits.** Run in the background with a wall-clock limit (for
  example `timeout 3600 pi -p ...`), under `nice -n 19` on a shared host, and
  stop only the processes you started. A run that shows no activity for a long
  time may be restarted; the restarted run is told that partial work may be in
  the working tree.
- **Briefs.** Every brief is self-contained and written in English. It names the
  repository state (commit and uncommitted work), the files the agent may create
  or edit, its scratch directory and its report file. It forbids commits,
  pushes, staging, stashes and every other Git state change. It requires this
  file, `SOURCE_INDEPENDENCE.md` and the documents of the current milestone,
  forbids reading another quantum chemistry program's source, and states the
  verification to run (the build configurations, the tests of the part and of
  the existing code it changes, never whole suites before milestone closure (see
  "Regression suite"), the repository checks, mutation evidence for new tests,
  unchanged outputs of existing programs whose code changes) and the test-time
  and host-load rules. No brief, report or repository file may contain a private
  path or a link to private material.
- **Roles.**
  - *Implementer:* works from the brief within the named files, leaves the work
    uncommitted and reports what was run, failures and retries, remaining
    issues and any decision the owner must make.
  - *Reviewer:* read-only (`--exclude-tools edit,write`; it may write only its
    findings file and scratch files). It reports findings with a severity
    (blocker / major / minor / nit), a `file:line` location, evidence and a
    proposed change, appending as it goes, and ends with a verdict (ACCEPT /
    ACCEPT WITH MINOR CHANGES / REJECT). It may run focused tests and its own
    mutations on scratch copies, never a whole suite or a rebuild of shared
    build trees.
  - *Judge:* decides APPLY / DEFER / REJECT for each finding with a one-line
    reason and lists every question for the owner separately. The APPLY items
    are made within the same file scope, by the judge or by a fix run from a
    self-contained fix brief the judge writes; the checks are then rerun and
    the result is stated as READY / NOT READY.
- **Verification and commits.** The orchestrating agent verifies the result
  itself (reads the diff, runs the repository checks and, in every required
  build configuration, the tests named in "Regression suite", and scans for
  private paths) before reporting it to the owner. It records the AI assistance in the provenance
  documents. It commits only when the owner's workflow or an explicit request
  allows it, and pushes to the public repository only with the owner's explicit
  approval.

## Commits, hooks, CI, and failures

Before committing, run:

```bash
git diff --check
```

Run all relevant policy checks, equation-ID checks, symbolic verification,
unit tests, scientific verification, and build checks required by the affected
files. Each scientific commit SHOULD leave the repository buildable and
testable. If `.githooks/pre-commit` or an equation-ID checker exists, run it
before committing relevant changes. Local hooks MAY be bypassed, so CI remains
mandatory enforcement. Do not weaken policy checks to obtain a passing commit
or pull request; fix the underlying violation.

If a derivation cannot be verified, literature is ambiguous, symbolic
verification fails, independent validation disagrees, provenance is unclear,
or prior source exposure raises a concern, record the problem explicitly. Do
not convert uncertainty into an undocumented assumption, weaken a test to get
`PASS`, or hide a failure. Investigate the mathematical cause and preserve the
review record.

## Final guiding principles

> MahoQC is developed from mathematics to code, not from existing quantum
> chemistry code to rewritten code.

> Code is downstream of formulation. Code does not define the mathematics.

> Symbolic verification supports the formulation; it does not define the
> mathematics.

> A numerical match with another program is useful evidence, but it does not
> replace independent mathematical verification.

> Every important scientific result in MahoQC should be traceable from
> literature to derivation, from derivation to stable equations, from equations
> to implementation, and from implementation to independent verification.

> When in doubt, do not guess, do not consult another quantum chemistry
> implementation, and do not implement first. Return to the MahoQC formulation
> and permitted scientific literature.
