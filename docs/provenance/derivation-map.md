# Derivation map

This map records the path from permitted sources to implementation and
independent verification. A topic is `Verified` only when its derivation and
verification records are complete.

| Topic | Source references | Notes | Derivation | Normative equations | Symbolic verification | Design | Implementation | Tests | Verification | Status |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Notation | — | — | — | [`notation.md`](../formulation/notation.md) | — | [`code-naming.md`](../design/code-naming.md) | — | — | — | Normative |
| Elements and nuclear charges | [IUPAC 2022](../references/bibliography.md#iupac-periodic-table-2022) | [M1 notes](../notes/system/m1-system-notes.md) | — (definition) | [`GEO-DEF-001`](../formulation/system/molecular-system.md#geo-def-001), [`GEO-EQ-001`](../formulation/system/molecular-system.md#geo-eq-001) | — | [`system.md`](../design/system.md#element-table) | Planned | Planned | [Plan](../verification/system.md) | Formulated |
| Internuclear distance and nuclear repulsion energy | [CODATA 2022](../references/bibliography.md#codata-2022), [Loos (2026)](../references/bibliography.md#loos-2026) | [M1 notes](../notes/system/m1-system-notes.md) | [`nuclear-repulsion.md`](../derivations/system/nuclear-repulsion.md): [`GEO-EQ-101`](../derivations/system/nuclear-repulsion.md#geo-eq-101)–[`GEO-EQ-109`](../derivations/system/nuclear-repulsion.md#geo-eq-109) | [`GEO-EQ-002`](../formulation/system/molecular-system.md#geo-eq-002)–[`GEO-EQ-004`](../formulation/system/molecular-system.md#geo-eq-004) | Planned | [`system.md`](../design/system.md#evaluation) | Planned | Planned | [Plan](../verification/system.md#nuclear-repulsion-oracles) | Formulated |
| Electron count and spin counts | [Loos (2026)](../references/bibliography.md#loos-2026) | [M1 notes](../notes/system/m1-system-notes.md) | [`electron-counts.md`](../derivations/system/electron-counts.md): [`GEO-EQ-151`](../derivations/system/electron-counts.md#geo-eq-151)–[`GEO-EQ-171`](../derivations/system/electron-counts.md#geo-eq-171) | [`GEO-EQ-005`](../formulation/system/molecular-system.md#geo-eq-005)–[`GEO-EQ-012`](../formulation/system/molecular-system.md#geo-eq-012) | Planned | [`system.md`](../design/system.md#validation-and-errors) | Planned | Planned | [Plan](../verification/system.md) | Formulated |
