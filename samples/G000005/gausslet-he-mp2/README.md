# Second-order energy of helium

1331 functions of the coarse [helium basis](../../G000004/gausslet-he-small/README.md), 46 virtual functions with $\ell\le3$. Two seconds.

Run in a writable copy with the executables on `PATH`:

```bash
mahoqc-gausslet-scf reference-input.json > reference.json
mahoqc-gausslet-mp2 input.json > run.json
```

The second program reads `reference.json` and the files beside it.

In `run.json` read in `results`:

- `energy.space`: the correlation energy in the space of the 46 functions, without any random number.
- `energy.step`: what one step in the whole basis adds. `energy.correlation` is the sum of both.
- `step.standard_deviation`: the correlation energy is a random number, and this is the estimate of its standard deviation for the length that the step has. It is no bound: another `seed` gives another number, which often differs by more than one deviation. Four times as many `random_vectors` halve the deviation on average.
- `step.left.magnitude`: an estimate of what the step leaves.
- `not_estimated`: errors that no number shows. Here they are large, because the basis is coarse.
