# RHF/STO-3G optimization of water

Copy this directory and run `mahoqc-optimize input.json > result.json` there.
Keep `water.xyz` beside the input.

Relax singlet water with RHF while retaining its detected symmetry. Inspect
`results.iterations` for accepted steps and `results.final_geometry` for
the stationary structure in bohr. Symmetry does not guarantee a minimum.

See the [manual](../../../docs/manual/mahoqc-optimize.md).
