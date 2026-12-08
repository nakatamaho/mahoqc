# water-cation-mpfr

The water cation, `"charge": 1` and `"multiplicity": 2`, computed in
multiple precision: `"scalar_type": "mpfr"` with `"precision_bits": 256`. The
geometry is read from `water.xyz` in this directory, in angstrom.

The scalar type `mpfr` needs a build with MPFR enabled
(`-DMAHOQC_ENABLE_MPFR=ON`). Real values of an `mpfr` run are written as
decimal text in strings, so that no digit is lost.

The executable is built as `apps/system/mahoqc-system` in the build directory
`build/<dir>`. The `dev` preset does not enable MPFR, so configure a build
directory with it, for example
`cmake -S . -B build/mpfr -DMAHOQC_ENABLE_MPFR=ON -DCMAKE_PREFIX_PATH=<MPLAPACK prefix>`
followed by `cmake --build build/mpfr` from the repository root; MPFR is
provided through an installed MPLAPACK. Run the sample from this
directory with the path of that executable, three levels up to the repository
root:

```bash
../../../build/mpfr/apps/system/mahoqc-system input.json
```

It writes the output document, with the nuclear repulsion energy in hartree and
the electron counts under `results`, to standard output.
