# Second-order energy of LiH with an active space

LiH at 3.015 bohr along $z$ in a coarse basis, 5625 functions, with the 1s orbital of Li frozen. About ten seconds and 1.3 MB.

Run in a writable copy with the executables on `PATH`:

```bash
mahoqc-gausslet-scf reference-input.json > reference.json
mahoqc-gausslet-mp2 input.json > run.json
```

In `run.json` read (all but `warnings` in `results`):

- `pairs`: one pair, since `frozen_core` 1 leaves one active orbital. The frozen one stays in the operators.
- `active_space.active`: 11 orbitals, although 12 were asked for. The last two $\pi$ orbitals have equal occupations, and such a set is dropped as a whole.
- `active_space.orbitals`, `one_body`, `two_body`: files with the orbitals and the integrals of the occupied and the active orbitals, for later methods. `order` says how they are stored.
- `warnings`, beside `results`: the space of the 34 given functions is a little too poor for one step. Add functions, for example with $\ell=3$.
