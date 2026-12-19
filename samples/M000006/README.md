# M6: MP2 single points

Copy a sample directory and run `mahoqc-mp2 input.json > result.json`
there. Each uses spherical STO-3G and binary64. Keep the HF side-cars.

- [All-electron water](mp2-water-all/README.md) and [frozen water](mp2-water-frozen/README.md): compare correlation energies at the same RHF reference.
- [OH doublet](mp2-oh-uhf/README.md): inspect the unrestricted spin spaces after symmetry descent.
- [Methane](mp2-methane-blocks/README.md): read the block counts for a tetrahedral molecule.

See the [MP2 manual](../../docs/manual/mahoqc-mp2.md) for the distinction
between the two totals and the limits of the method.
