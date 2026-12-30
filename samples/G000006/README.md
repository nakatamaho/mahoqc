# G6: coupled cluster with gausslets

Copy one directory and follow its README with the programs on `PATH`. Each needs three runs: `reference-input.json` for the determinant with `mahoqc-gausslet-scf`, `space-input.json` for the second-order energy and the active space with `mahoqc-gausslet-mp2`, then `input.json` with `mahoqc-gausslet-cc`. All use binary64 and coarse bases, so that they take seconds; their energies are far from the limit of a complete basis. See the [manual](../../docs/manual/mahoqc-gausslet-cc.md).

- [Helium](gausslet-he-cc/README.md): CCSD, and how to read its parts.
- [LiH](gausslet-lih-cc/README.md): two nuclei, triples of the active space, and a warning.
