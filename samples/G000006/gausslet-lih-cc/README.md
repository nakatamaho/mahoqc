# Coupled cluster with triples for LiH

LiH at 3.015 bohr along $z$ in a coarse basis, 5625 functions, all four electrons correlated, 16 active orbitals. About twenty seconds and 1.6 MB.

Run in a writable copy with the executables on `PATH`:

```bash
mahoqc-gausslet-scf reference-input.json > reference.json
mahoqc-gausslet-mp2 space-input.json > space.json
mahoqc-gausslet-cc input.json > run.json
```

In `run.json` read (all but `warnings` in `results`):

- `energy`: a third of the correlation energy comes from outside of the active space, too much for a correction.
- `warnings`, beside `results`: so `left` is above its limit and the active space too small. `space.json` has a warning of its own: the given functions are too few. Both spaces must grow, `functions` and `active.orbitals`.
- `triples`: `correction` belongs to the active space alone, and `total` contains it. `energy.total` does not.
- `solver.history`: the iteration of CCSD in the active space.
