# LiH with measured settings

LiH at 3.015 bohr along $z$, two occupied orbitals, 127756 functions. One to two minutes and 120 MiB.

Run in a writable copy with the executables on `PATH`:

```bash
mahoqc-gausslet-scf input.json > run.json
```

- `on_sites` `both` puts both nuclei on sites: `results.basis.axes[2].nearest_site` is zero for both, and `strength` of that axis is a little lower than requested.
- `start` has two functions on Li and one on H, more than the two occupied orbitals.
- `results.hamiltonian.axes[].set`: the arrays of $x$ and $y$ are the same and stored once, those of $z$ apart.
- `results.orbitals.spatial.fock` is not diagonal; `energies` are its eigenvalues.
