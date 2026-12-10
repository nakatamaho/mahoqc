# h2-inline-d-shells

The integrals of the hydrogen molecule over shells given in the input
(`"basis": {"shells": [...]}`) instead of a named basis set: on each atom a
contracted $s$ shell of two primitives and a $d$ shell of one primitive. The
coefficients refer to normalized primitives, and MahoQC normalizes each
contracted function. The geometry is inline, in bohr.

Only solid-harmonic functions are computed (`"functions": "spherical"`), 12
functions in all. The inline limit is raised to 100000 elements
(`"output": {"inline_limit": 100000}`), so that every array, including the
20736 electron-repulsion integrals, is written inline in the output document
and no side-car file is made. Inline shells need no basis-set data directory.

The executable is built as `bin/mahoqc-integrals` in the build directory
`build/<dir>`. Run the sample from this directory, three levels below the
repository root:

```bash
../../../build/dev/bin/mahoqc-integrals input.json
```
