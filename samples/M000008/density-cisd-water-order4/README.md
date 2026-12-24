# Water CISD with matrices to order 4

Freeze the lowest pair, compute orders 1 to 4 and write only order 4. The lower orders are computed and checked, but not
written.

Run in a writable copy with the executables on `PATH`:

```bash
mahoqc-ci input.json > run.json
```

Eight electrons in six active orbitals remain. The blocks of `ci_rdm4_root0` have 0, 1, 2, 3 and 4 alpha indices and
15, 120, 225, 120 and 15 tuples, for example $\binom62\binom62=225$. Their upper triangles have
$120+7260+25425+7260+120=40185$ numbers, the `shape` in `run.json`, or 321480 bytes. At orders 3 and 4 the trace and the partial
trace to the order below are checked.

See the [manual](../../../docs/manual/mahoqc-ci.md#reduced-density-matrices).
