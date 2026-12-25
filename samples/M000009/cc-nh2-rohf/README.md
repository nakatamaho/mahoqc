# NH2, CCSD(T) from an ROHF reference

The same molecule as in the [UHF sample](../cc-nh2-uhf/README.md) with `"name": "rohf"`.

Run in a writable copy with the executables on `PATH`:

```bash
mahoqc-cc input.json > run.json
```

In `run.json` read:

- `results.cc.reference_checks.fock_coupling`: the occupied–virtual Fock elements of each spin. They are not zero for ROHF, and CCSD and (T) keep them.
- `results.cc.triples.fock`: what they contribute to (T). For UHF it is zero up to rounding and the convergence of the SCF.
- `results.cc.semicanonical`: the orbital energies of each spin that (T) uses. The orbital numbers in `largest_singles` and `largest_doubles` belong to these orbitals.

The two references give different Hartree–Fock energies and nearer CCSD(T) energies. See [ROHF](../../../docs/manual/mahoqc-cc.md#details) in the manual.
