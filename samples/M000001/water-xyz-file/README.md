# water-xyz-file

Water with the geometry read from the XYZ file `water.xyz` in this directory.
An XYZ file gives the coordinates in angstrom; `input.json` names it by its
plain file name, relative to the directory of the input. The geometry has an
O-H distance of 0.96 angstrom and an H-O-H angle of 104.5 degrees.

The executable is built as `apps/system/mahoqc-system` in the build directory
`build/<dir>`, for example `build/dev` of the `dev` preset. Run it from this
directory with the path of the executable, three levels up to the repository
root:

```bash
../../../build/dev/apps/system/mahoqc-system input.json
```

It writes the output document, with the nuclear repulsion energy in hartree and
the electron counts under `results`, to standard output.
