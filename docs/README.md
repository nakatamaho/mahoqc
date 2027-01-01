# Documentation

MahoQC follows an equation-first development model. The layers below are
separate so that an implementation can be audited from the mathematics without
consulting another quantum chemistry program. Notes, derivations and
formulations are grouped by topic in subdirectories. Module design and
verification documents live directly in their respective layers.

| Directory | Role |
| --- | --- |
| [`manual/`](manual/README.md) | User manual for the executables: inputs, outputs, errors, limits, with links to derivations, sources and verification. |
| [`notes/`](notes/README.md) | Non-normative working material and unresolved questions. |
| [`derivations/`](derivations/README.md) | Auditable, independently authored mathematical derivations. |
| [`formulation/`](formulation/README.md) | Normative mathematical definitions implemented by MahoQC. |
| [`design/`](design/README.md) | Software design derived from the formulation. |
| [`verification/`](verification/README.md) | Source-fidelity, mathematical, and implementation evidence. |
| [`references/`](references/README.md) | Verified bibliographic metadata and reference policy, not reference files; [misprints found in the sources](references/misprints.md). |
| [`provenance/`](provenance/README.md) | Traceability from literature through tests and verification. |

[`AGENTS.md`](../AGENTS.md) defines the workflow. The notation authority is
[`formulation/notation.md`](formulation/notation.md).
