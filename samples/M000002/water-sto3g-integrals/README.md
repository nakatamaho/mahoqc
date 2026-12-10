# water-sto3g-integrals

The integrals of water in the STO-3G basis set, named by `"basis": {"name":
"sto-3g"}`, over both Cartesian and solid-harmonic functions
(`"functions": "both"`). The geometry is read from `water.xyz` in this
directory, in angstrom. The basis set is read from the basis-set data
directory of the build (`<build>/share/mahoqc/basis/bse/`, found next to the
executable), or from the directory named by the environment variable
`MAHOQC_BASIS_DATA_DIR` when it is set to an absolute path.

The arrays above the inline limit, here the electron-repulsion integrals of
both kinds, are written to side-car files in the directory `integrals/` next
to the input, with the prefix `water-sto3g`, for example
`integrals/water-sto3g.cartesian_electron_repulsion.bin`; the output document
describes each file with its shape and SHA-256. The directory must exist
before the run:

```bash
mkdir -p integrals
../../../build/dev/bin/mahoqc-integrals input.json
```

The executable is built as `bin/mahoqc-integrals` in the build directory
`build/<dir>`; the command above is run from this directory, three levels
below the repository root. It writes the output document to standard output:
`results.basis` lists the shells, `provenance.data_files` the data file read
with its SHA-256, and `results.cartesian` and `results.spherical` the
overlap, kinetic-energy, nuclear-attraction, and electron-repulsion integrals.
