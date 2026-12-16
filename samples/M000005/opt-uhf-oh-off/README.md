# UHF/STO-3G optimization of OH

Copy this directory and run `mahoqc-optimize input.json > result.json` there.
Keep `oh.xyz` beside the input.

Follow the UHF doublet of OH without imposing point-group symmetry. Inspect
`results.final_geometry` and `results.final_gradient`; the trajectory is a
binary side-car, not a restart file.

See the [manual](../../../docs/manual/mahoqc-optimize.md).
