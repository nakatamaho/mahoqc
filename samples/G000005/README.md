# G5: second-order energy with gausslets

Copy one directory and follow its README with the programs on `PATH`. Each needs two runs: `reference-input.json` for the determinant with `mahoqc-gausslet-scf`, then `input.json` with `mahoqc-gausslet-mp2`. Both use binary64 and coarse bases, so that they take seconds; their energies are far from the limit of a complete basis. See the [manual](../../docs/manual/mahoqc-gausslet-mp2.md).

- [Helium](gausslet-he-mp2/README.md): one step in the whole basis, and how to read its uncertainty.
- [LiH](gausslet-lih-mp2/README.md): two nuclei, a frozen core, and an active space with its integrals in files.
