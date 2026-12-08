# h2-inline-bohr

The hydrogen molecule with the geometry written inline in `input.json`, in
bohr: two hydrogen atoms on the z axis, 1.4 bohr apart. This is the input of
[`docs/design/system.md`](../../../docs/design/system.md#input-document).

The input has only `schema`, `system`, and `numerics`. `mahoqc-system` uses
no `method` and no `basis` section; an input that has them is accepted and
echoed.

The executable is built as `apps/system/mahoqc-system` in the build directory
`build/<dir>`, for example `build/dev` of the `dev` preset. Run it from this
directory with the path of the executable, three levels up to the repository
root:

```bash
../../../build/dev/apps/system/mahoqc-system input.json
```

It writes the output document, with the nuclear repulsion energy in hartree and
the electron counts under `results`, to standard output.
