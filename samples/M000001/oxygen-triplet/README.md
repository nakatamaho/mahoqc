# oxygen-triplet

The oxygen molecule in its triplet state: `"multiplicity": 3`. The geometry is
inline, in angstrom (`"unit": "angstrom"`), with an O-O distance of 1.207
angstrom.

The multiplicity fixes the difference of the alpha and beta electron counts,
$N_{\alpha} - N_{\beta} = M - 1$, here 2; the output reports the total, alpha, and
beta counts.

The executable is built as `apps/system/mahoqc-system` in the build directory
`build/<dir>`, for example `build/dev` of the `dev` preset. Run it from this
directory with the path of the executable, three levels up to the repository
root:

```bash
../../../build/dev/apps/system/mahoqc-system input.json
```

It writes the output document, with the nuclear repulsion energy in hartree and
the electron counts under `results`, to standard output.
