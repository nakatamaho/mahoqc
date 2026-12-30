# Water, gradient of the CCSD(T) energy

RHF in 6-31G; the oxygen 1s orbital is not correlated. `cc_gradient.density.write` asks for one density file.

Run in a writable copy with the executables on `PATH`:

```bash
mahoqc-cc-gradient input.json > run.json
```

In `run.json` read:

- `results.gradient`: the derivative of the energy for each nucleus, hartree/bohr. The force has the opposite sign.
- `results.cc.triples.total`: the CCSD(T) energy. `results.energy.total` is still that of Hartree–Fock.
- `results.cc_gradient.multipliers` and `results.cc_gradient.amplitude_residual`: both residuals enter the gradient in first order.
- `results.cc_gradient.density.side_cars.relaxed_ao`: the file `input.density_cc_relaxed_total.bin`, the density over basis functions from which properties such as a dipole moment follow. `results.densities` is the density of the determinant.
- `warnings`: the last one stands in every output. No check tells which solution of the coupled-cluster equations was reached; at this geometry `results.cc.amplitudes.t1_diagnostic` is small, and there is no reason for doubt. [What to do](../../../docs/manual/mahoqc-cc-gradient.md#another-solution) for stretched bonds.

Set `cc.model` to `ccsd` for the gradient without the triples, and leave `cc_gradient` out for the gradient alone. See the [manual](../../../docs/manual/mahoqc-cc-gradient.md).
