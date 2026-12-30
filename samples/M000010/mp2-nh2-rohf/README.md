# NH2, second-order energy of an ROHF determinant

The method is `"name": "rohf"`. `symmetry.occupations` selects the ${}^2B_1$ state: three orbitals of $a_1$ and the one that is odd in $x$ are doubly occupied, the one odd in $y$ singly.
Without it automatic filling ends in ${}^2A_1$, whose Hartree–Fock energy is higher by 0.07 hartree.

Run in a writable copy with the executables on `PATH`:

```bash
mahoqc-mp2 input.json > run.json
```

In `run.json` read:

- `results.mp2.singles` with its two parts: single excitations contribute, because the occupied–virtual elements of the spin Fock matrices need not vanish for ROHF and do not here. They are in `correlation` and `total`.
- `results.mp2.reference_checks.fock_coupling`: the norm of these elements for each spin.
- `results.mp2.semicanonical`: the orbital energies of each spin in the denominators. They are not the `energies` of `results.orbitals`.
- `warnings`: neither the spin of the first-order function nor the stability of the ROHF solution is guaranteed.

See the [manual](../../../docs/manual/mahoqc-mp2.md#rohf-second-order-energy).
