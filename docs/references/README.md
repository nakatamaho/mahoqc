# References

The public repository should contain bibliographic metadata, verified identifiers, URLs, and independently written derivations. It should not normally contain publisher PDFs, scanned books, downloaded chapters, copyrighted figures, copied tables, or copied pseudocode.

Reference material that is not intended for redistribution belongs, when appropriate, under the local-only path `local/references/`. The entire `/local/` path is ignored by Git. If redistribution rights are unclear, **DO NOT COMMIT** the material.

## DOI and ISBN verification

When references are eventually added:

- a DOI MUST be verified before being committed;
- an ISBN MUST be verified before being committed;
- bibliographic identifiers MUST NOT be guessed;
- AI-generated citation metadata MUST NOT be accepted without verification; and
- if an identifier cannot be verified, omit it rather than inventing one.

No unverified placeholder references are included. See [`bibliography.md`](bibliography.md) for the initial format and policy.

[`misprints.md`](misprints.md) lists the misprints and unsettled differences found in the sources, with page, evidence and class. It is no source of formulas.

Reference files that are not intended for redistribution belong under the
ignored path `local/references/`, with `books/`, `papers/`, and `standards/`
subdirectories. The public repository contains only verified metadata and
independently authored scientific documentation.
