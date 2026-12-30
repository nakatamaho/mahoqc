# Water, gradient of the MP2 energy

RHF in 6-31G; the oxygen 1s orbital is not correlated. `mp2_gradient.density.write` asks for one density file.

Run in a writable copy with the executables on `PATH`:

```bash
mahoqc-mp2-gradient input.json > run.json
```

In `run.json` read:

- `results.gradient`: the derivative of the energy for each nucleus, hartree/bohr. The force has the opposite sign.
- `results.mp2.total`: the MP2 energy. `results.energy.total` is still that of Hartree–Fock.
- `results.mp2_gradient.density.side_cars.relaxed_ao`: the file `input.density_mp2_relaxed_total.bin`, the density over basis functions from which properties such as a dipole moment follow. `results.densities` is the density of the determinant.
- `warnings`: the stability of the Hartree–Fock solution is never tested.

Leave `mp2_gradient` out for the gradient alone. See the [manual](../../../docs/manual/mahoqc-mp2-gradient.md).
