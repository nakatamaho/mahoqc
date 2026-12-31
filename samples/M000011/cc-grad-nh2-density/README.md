# NH2, density matrices of the ROHF CCSD(T) energy

The radical of the [MP2 sample](../../M000010/mp2-grad-nh2-density/README.md), ${}^2B_1$ in 6-31G with a frozen core. `"max_order": 2` also makes the two-particle matrix.

Run in a writable copy with the executables on `PATH`:

```bash
mahoqc-cc-gradient input.json > run.json
```

In `run.json` read, in `results.cc_gradient.density`:

- `side_cars`: the packed matrices of orders one and two. A [short program](../../../docs/manual/mahoqc-mp2-gradient.md#reading-the-files) reads such files. `frame` names the coefficients to which they refer; a frozen orbital is no column of them.
- `natural_occupations`: in `relaxed` the largest value of each spin is slightly above one (1.0000006 for alpha, 1.0000012 for beta), because the frozen core follows. These are derivatives of an energy and not the matrices of a wave function ([what they are not](../../../docs/manual/mahoqc-cc-gradient.md#cc-density-matrices)).
- `order_two`: the energy formed from the matrices beside the one that it must give. `whole_trace` is not $9\cdot8=72$ but 72.0012: a property of CCSD(T) and no error.
- `checks`: every comparison of the run with its limit.
