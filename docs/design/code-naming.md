# Code naming

This document maps MahoQC mathematical notation to readable implementation names. Public implementation code MUST not become a direct transliteration of one-letter mathematical notation. Names should communicate the role and domain of a value to a reader who is not looking at the equation at that moment.

## Preferred names

Use names such as:

| Mathematical role | Preferred implementation name |
| --- | --- |
| AO index $\mu$ | `ao_index` |
| MO index $p$ | `mo_index` |
| occupied index $i$ | `occupied_index` |
| virtual index $a$ | `virtual_index` |
| spin label $\sigma$ | `spin` |
| nuclear index $A$ | `nuclear_index` |
| AO overlap matrix $S$ | `overlap_matrix` |
| one-particle density matrix $P$ | `density_matrix` |
| AO-to-MO coefficients $C$ | `mo_coefficients` |

The exact type and ownership model will be specified when implementation begins. Naming should preserve the distinctions in [`notation.md`](../formulation/notation.md), especially between AO, spatial-MO, occupied, virtual, and combined spin-orbital indices.

## Local shorthand

Short mathematical names MAY be used in a very small local scope when their correspondence is obvious and the scope does not mix index classes. Names such as `x`, `xx`, `ii`, `tmp2`, `foo`, and `mat1` SHOULD NOT be used for public interfaces, persistent data, diagnostics, or code where the mathematical role is ambiguous.

## Language and diagnostic text

All source identifiers, comments, error messages, scripts, and build-system comments MUST be written in English. Names MUST be stable enough that documentation and provenance can refer to them without relying on incidental local abbreviations.
