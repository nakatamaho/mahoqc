# NH2, density matrices of the ROHF second-order energy

The radical of the [energy sample](../mp2-nh2-rohf-frozen/README.md), ${}^2B_1$ in 6-31G with a frozen core. `"max_order": 2` also makes the two-particle matrix.

Run in a writable copy with the executables on `PATH`:

```bash
mahoqc-mp2-gradient input.json > run.json
```

In `run.json` read, in `results.mp2_gradient.density`:

- `side_cars`: the packed matrices of order one and two. The manual [reads such files](../../../docs/manual/mahoqc-mp2-gradient.md#reading-the-files) with a short program. `frame` names the coefficients to which they refer; a frozen orbital is no column of them.
- `natural_occupations.relaxed`: the largest value of each spin is slightly above one (1.0000007 for alpha, 1.0000003 for beta). These are derivatives of an energy and not the matrices of a wave function ([what they are not](../../../docs/manual/mahoqc-mp2-gradient.md#mp2-density-matrices)).
- `order_two`: the energy formed from the matrices beside the one that it must give.
- `checks`: every comparison of the run with its limit.
