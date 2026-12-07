# Contributing to MahoQC

MahoQC is documentation-first and source-independent. Read [`SOURCE_INDEPENDENCE.md`](SOURCE_INDEPENDENCE.md) before contributing quantum-chemistry-specific code or formulation.

## Required declaration

Contributors of quantum-chemistry-specific code MUST affirm that:

- the contribution was developed from permitted sources;
- another quantum chemistry program's source code was not used as an implementation reference;
- no implementation was copied or translated;
- AI tools were not intentionally used to retrieve or translate another quantum chemistry implementation;
- provenance is documented; and
- relevant prior source-level exposure is disclosed when appropriate.

A technically correct contribution may be rejected if provenance is insufficient. Provenance review is part of technical review, not an optional administrative step.

## Formulation before implementation

Future scientific features should link an independently written formulation to verified scientific and numerical references, design notes when needed, implementation files, tests, and any permitted black-box validation. The intended chain is recorded in [`docs/provenance/derivation-map.md`](docs/provenance/derivation-map.md), and [`docs/provenance/contribution-record-template.md`](docs/provenance/contribution-record-template.md) provides a record template.

All documentation, identifiers, diagnostics, scripts, and build comments must be written in English and must follow [`docs/formulation/notation.md`](docs/formulation/notation.md) and [`docs/design/code-naming.md`](docs/design/code-naming.md).

## References and artifacts

Do not commit publisher PDFs, scans, books, downloaded chapters, copyrighted figures, copied tables, or copied pseudocode. Record bibliographic metadata, verified DOI or ISBN values, URLs, and independent prose instead. If redistribution rights are unclear, do not commit the material. Local-only material belongs under `local/`, which is ignored by Git.

## Review

Pull requests must complete the checklist in [`.github/PULL_REQUEST_TEMPLATE.md`](.github/PULL_REQUEST_TEMPLATE.md). When a discrepancy appears in black-box validation, follow the independent discrepancy procedure in [`SOURCE_INDEPENDENCE.md`](SOURCE_INDEPENDENCE.md) rather than inspecting a competing program's source code.
