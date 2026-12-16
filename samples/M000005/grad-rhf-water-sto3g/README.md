# RHF/STO-3G gradient of water

Copy this directory and run `mahoqc-scf-gradient input.json > result.json` there.
Keep `water.xyz` beside the input.

Evaluate the RHF gradient of singlet water at the input geometry. Compare
`results.gradient` with the five contributions in `results.gradient_terms`.
The components are energy derivatives in hartree per bohr, not forces.

See the [manual](../../../docs/manual/mahoqc-scf-gradient.md).
