# Water full CI with density matrices

`"density": {}` computes the matrices of orders 1 and 2 and writes no density file.

Run in a writable copy with the executables on `PATH`:

```bash
mahoqc-ci input.json > run.json
```

In `run.json` read `results.ci.density.roots[0]`: the natural occupations by label, the traces against exact integers,
the energy and the spin found again from the matrices, the lowest eigenvalues of the conditions, and one record for
every check. The occupations add up to the ten electrons. A strongly occupied orbital is near 2, a correlating one near 0.

See the [manual](../../../docs/manual/mahoqc-ci.md#reduced-density-matrices).
