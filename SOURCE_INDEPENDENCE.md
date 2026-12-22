# MahoQC Source-Independence Policy

This document is normative. It is a condition for accepting quantum-chemistry-specific contributions to MahoQC.

## Purpose

MahoQC is intended to be an equation-first, source-independent quantum chemistry program. This policy preserves an independently authored path from scientific material to formulation, implementation, and verification. It applies to maintainers, contributors, reviewers, contractors, and AI-assisted development.

## Core Principle

> **Source code from another quantum chemistry program MUST NOT be used as an implementation reference for MahoQC, regardless of the license of that source code.**

The relevant question is implementation independence, not license compatibility. MahoQC uses the term *source-independent*. This policy does not make legal claims that a contribution is copyright-free, contamination-free, or a formal clean-room implementation.

## Permitted Sources

Contributors MAY use:

- the MahoQC requirements, policies, formulations, and files created for this project;
- published mathematics, physics, and chemistry;
- numerical-analysis literature and general scientific references;
- independently authored derivations and specifications;
- general C, C++, Fortran, Git, CMake, Docker, compiler, operating-system, and shell-tool documentation;
- documentation for general-purpose numerical infrastructure;
- general-purpose libraries, subject to the dependency rules below; and
- black-box numerical observations from another program only as described in [Black-Box Numerical Validation](#black-box-numerical-validation).

Permitted sources MUST be used in a way that preserves independent reasoning and documentation. A citation or a permitted library does not replace an independent MahoQC formulation.

## Prohibited Implementation Sources

Source code from another quantum chemistry program MUST NOT be used to choose, reproduce, or verify MahoQC implementation details. This prohibition includes code in public, private, academic, commercial, permissively licensed, copyleft, or otherwise restricted repositories.

Contributors MUST NOT use another quantum chemistry program's source code, generated source, source-derived pseudocode, source-derived documentation, or source-derived test fixtures as an implementation reference.

## Prohibited Activities

For quantum-chemistry-specific work, contributors MUST NOT:

- clone, browse, search for, or inspect another quantum chemistry repository;
- search GitHub or another code host for quantum chemistry implementations;
- copy, translate, port, paraphrase into code, or mechanically adapt implementation fragments;
- reproduce implementation structures, naming, thresholds, tensor layouts, algorithms, or error-handling choices from another package;
- use another package to answer an implementation question;
- derive a MahoQC specification by reading a competing implementation; or
- ask an AI tool to retrieve, summarize for implementation, translate, imitate, or compare against another quantum chemistry implementation.

When an engineering choice can be made from general software practice, a MahoQC document, or scientific literature, that route MUST be used. If a choice would require consulting another quantum chemistry implementation, the contributor MUST stop and choose an independently supportable design.

## Other Quantum Chemistry Programs

Another quantum chemistry program MAY be treated as an executable black box for numerical validation under the restrictions below. Its source code, package internals, generated intermediates, implementation documentation, and source-linked behavior MUST NOT be inspected for that purpose.

An external result is evidence for a discrepancy or a cross-check; it is not a formulation, an implementation specification, or an authority that overrides MahoQC's documented mathematics.

<a id="black-box-numerical-validation"></a>
## Black-Box Numerical Validation

Black-box validation MAY use documented inputs and observable outputs from an external program. The validation record SHOULD identify the program and version, input conditions, units, requested observable, and numerical comparison. It MUST NOT depend on source inspection, undocumented internals, disassembly, or source-derived test construction.

When future MahoQC results disagree with another quantum chemistry program, the required development path is:

```text
reproduce discrepancy
        ↓
reduce test case
        ↓
inspect MahoQC formulation
        ↓
return to scientific literature
        ↓
derive expected behavior independently
        ↓
update specification if necessary
        ↓
update implementation
        ↓
rerun verification
```

Inspection of the competing program's source code is prohibited at every step.

## Quantum-Chemistry-Specific Libraries

Core MahoQC functionality SHOULD follow this architecture:

```text
published mathematics / physics
              ↓
      MahoQC formulation
              ↓
       MahoQC implementation
```

It SHOULD NOT silently depend on a quantum-chemistry-specific implementation library through this architecture:

```text
published mathematics
        ↓
external QC implementation
        ↓
MahoQC wrapper
```

No quantum-chemistry-specific library dependency MAY be added during the bootstrap milestone. Future proposals for such a dependency require explicit policy review and MUST preserve the source-independence principle.

## General-Purpose Numerical Libraries

General numerical infrastructure is different from a quantum-chemistry implementation. Dependencies such as BLAS, LAPACK, MPI, OpenMP, generic eigensolvers, compiler runtimes, standard libraries, and general-purpose numerical libraries MAY be used in principle. Their use does not remove the requirement for an independently documented MahoQC formulation.

## Documentation Independence

MahoQC documentation MUST be written in English and in original prose. Mathematical definitions, diagrams, tables, pseudocode, and equation numbering MUST be authored independently. Contributors MUST NOT reproduce distinctive prose, diagrams, tables, pseudocode, or equation numbering from external works.

Documentation SHOULD explain the mathematical and numerical reasons for implementation choices without treating another program's behavior as the source of the choice.

## Reference Material Policy

Copyrighted reference PDFs, scans, books, publisher material, downloaded chapters, copyrighted figures, copied tables, and copied pseudocode MUST NOT be committed merely because they are useful. Numerical parameters that define a method are governed by [Published Parameter Sets](#published-parameter-sets). The public repository SHOULD normally contain bibliographic metadata, verified identifiers, URLs, and independently written derivations.

The local-only convention for material that is not intended for redistribution is:

```text
local/references/
```

The entire `/local/` path is ignored by Git. If redistribution rights are unclear, the default is **DO NOT COMMIT**.

<a id="published-parameter-sets"></a>
## Published Parameter Sets

Some methods are defined by numerical parameters that are published together with the method, for example semi-empirical Hamiltonians, tight-binding Hamiltonians, and empirical dispersion corrections. Such parameters are part of the method definition. They MAY be committed to the repository as data under the following conditions, which are the only exception to the rule against copied tables.

- The values MUST be transcribed from the publication that defines the method, its supporting information, or a published erratum. The reference MUST be verified and listed in `docs/references/bibliography.md`.
- The values MUST NOT be taken from another quantum chemistry program: not from its source tree, not from parameter files distributed with it, and not from its output.
- Each parameter set MUST carry a provenance record: the reference, the table or file within it, the units as published, the date of transcription, and every correction applied together with its source.
- Values MUST be stored as published, with the published digits and units. Conversion to atomic units happens when the data is loaded.
- The data MUST be stored in a documented MahoQC data format. The layout, captions, and explanatory text of the publication MUST NOT be reproduced.
- The transcription MUST be checked independently of the first entry, and the check MUST be recorded in the provenance record.

This section does not permit copying tables into documentation, and it does not extend to data whose redistribution rights are unclear.

<a id="basis-set-data"></a>
## Basis Set Data

Gaussian basis sets are obtained from the Basis Set Exchange, which is a data repository and not a quantum chemistry program. Basis set data MAY be committed to the repository as data under the following conditions.

- The data MUST be retrieved from the Basis Set Exchange in its own program-neutral format, not in the input format of another quantum chemistry program and not from files distributed with one.
- Each basis set MUST carry a provenance record: the basis set name, the version of the data as stated by the Basis Set Exchange, the date of retrieval, the publications the Basis Set Exchange cites for it, and a checksum of the retrieved file.
- Values MUST be stored as retrieved. Normalization and any transformation are applied when the data is loaded, according to the MahoQC formulation.
- The redistribution terms that apply to the data MUST be recorded. Data whose redistribution rights are unclear is not committed.

Basis sets that the Basis Set Exchange does not provide follow the rules for [Published Parameter Sets](#published-parameter-sets).

<a id="interface-specifications-maintained-as-source"></a>
## Interface Specifications Maintained as Source

An interchange format is sometimes specified only by data-model definitions kept in a source tree. Reading such definitions to learn the format is reading an interface specification, not using source code as an implementation reference, provided the limits below are respected. Each such source MUST be authorized here by name before it is read.

Authorized sources:

- **QCSchema**, as defined by the data-model definitions in the QCElemental repository (authorized 2026-12-07).
- **Basis Set Exchange JSON format**, as defined by the schema and the format documentation of the Basis Set Exchange; no other code of the Basis Set Exchange (authorized 2026-12-09, owner decision).
- **FCIDUMP integral-file format**, as defined by the input description of [Knowles and Handy (1989)](docs/references/bibliography.md#knowles-1989), pp. 80–81, including the program listing printed there as part of that description; no other listing in the paper and no distributed program (authorized 2026-12-22, owner decision).

Limits:

- Only the definitions that specify the format MAY be read: field names, types, units, allowed values, and their documented meanings.
- No other part of the same repository MAY be read, in particular no algorithm, numerical routine, molecule manipulation, or physical-constant table.
- MahoQC MUST implement its own reader and writer. No code is copied, translated, or structurally reproduced.
- The version consulted MUST be recorded in the provenance record of the MahoQC component that implements the format.
- The format governs interchange only. It does not define MahoQC mathematics, internal data structures, or numerical behavior.

## Provenance Requirements

Significant quantum-chemistry-specific work MUST be traceable through:

```text
published reference
        ↓
independent derivation
        ↓
docs/formulation/
        ↓
docs/design/ if necessary
        ↓
implementation
        ↓
verification
```

Contributors MUST record the formulation, scientific and numerical references, implementation files, tests, validation method, prior source exposure, and AI assistance in the contribution record or an equivalent review record. Identifiers such as DOI and ISBN MUST be verified rather than guessed.

## Contributor Declaration

Contributors of quantum-chemistry-specific code MUST affirm that:

- the contribution was developed from permitted sources;
- another quantum chemistry program's source code was not used as an implementation reference;
- no implementation was copied or translated;
- AI tools were not intentionally used to retrieve or translate another quantum chemistry implementation;
- provenance is documented; and
- relevant prior source-level exposure is disclosed when appropriate.

A technically correct contribution MAY be rejected if its provenance is insufficient.

## Prior Source Exposure

Contributors MUST disclose relevant prior exposure to another quantum chemistry program's source code when appropriate, including exposure that predates the contribution. Disclosure is not permission to use that source. A reviewer MAY request that the contributor stop work, separate affected material, and provide a new independently derived formulation.

## AI-Assisted Development

AI-assisted work MUST follow this policy exactly. An AI tool MUST NOT be directed to locate, retrieve, inspect, summarize for implementation, translate, imitate, or structurally reproduce another quantum chemistry program's source code. Prompts, retrieved material, generated output, and review records MUST be handled so that prohibited source-derived implementation does not enter MahoQC.

Contributors remain responsible for generated content, provenance, citations, and the declaration in the pull request. General software-engineering assistance and independently specified text MAY be used when they comply with this policy.

## Contamination Procedure

If prohibited source code or source-derived material is viewed, retrieved, copied, or used during MahoQC work, the contributor MUST:

1. stop using the affected material immediately;
2. avoid committing or distributing affected code, documentation, tests, and generated artifacts;
3. preserve enough information for a private provenance review without adding the material to the repository;
4. disclose the event to the reviewer or maintainer;
5. identify affected work products and commits; and
6. wait for an explicit review decision before continuing the affected feature.

The project MUST NOT claim that a work product has been automatically cleansed. The affected feature SHOULD be independently re-derived from permitted sources, with the re-derivation and review decision recorded before implementation resumes.

## Review Requirements

Technical review of quantum-chemistry-specific work MUST include a source-independence and provenance review. Reviewers SHOULD confirm that the formulation is present, references are identifiable and verified, the implementation follows the formulation, tests are linked, and any black-box validation is clearly separated from derivation.

Reviewers MUST reject or pause work when provenance is missing, when prohibited source exposure is undisclosed, or when the implementation appears to reproduce another program's source-level structure without an independently supported reason.

## Exceptions

There is no exception to the prohibition on using another quantum chemistry program's source code as an implementation reference. Black-box numerical validation and general-purpose numerical infrastructure remain subject to their explicitly stated restrictions. A future amendment to this policy MUST be documented prospectively; it MUST NOT retroactively authorize prohibited source use.

## Default Rule in Cases of Doubt

When uncertain whether a source, activity, dependency, or artifact is permitted, contributors MUST stop and treat it as prohibited until the question is resolved through an independent formulation and provenance review. Do not commit material whose redistribution rights or implementation provenance are unclear.
