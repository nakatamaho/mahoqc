# Getting started: RHF water from start to end

Verified at M11

This page runs a restricted Hartree–Fock calculation on water in the STO-3G
basis, reads the result, enables point-group symmetry, and restarts from the
result. The numbers shown are from the Release runs in steps 2–7. They are illustrations, not reference
values: the last digits depend on the processor and the BLAS library, and the regression suite holds the references.

<a id="1-build"></a>
## 1. Build

For the commands below use Bash, `jq`, `sha256sum` and Python 3 with NumPy.
For full QA use a Git checkout, SymPy, mpmath and the [test locale](installation.md#requirements);
substitute the appropriate Python interpreter below.
Build the executables as described in [Installation](installation.md), for
example with the `dev` preset (Debug, not the Release build used below):

```bash
cmake --preset dev -DPython3_EXECUTABLE=/usr/bin/python3
cmake --build --preset dev
```

The executables are in `build/dev/bin/`. Put that directory on `PATH` (or
call the executables by path):

```bash
export PATH="$PWD/build/dev/bin:$PATH"
```

The basis-set data is found automatically next to the executables
([Installation](installation.md#basis-set-data)). To see which version you have, run
any of them with `--version` and nothing else, for example `mahoqc-scf --version`
([form of the line](input-document.md#version)).

<a id="2-copy-the-sample"></a>
## 2. Copy the sample

The sample [`samples/M000003/scf-rhf-water-sto3g`](../../samples/M000003/scf-rhf-water-sto3g/README.md)
holds `input.json` and `water.xyz`. Copy it to a writable directory, because
the run writes side-car files next to the input:

```bash
cp -r samples/M000003/scf-rhf-water-sto3g "$HOME/water"
cd "$HOME/water"
```

`water.xyz` gives the geometry in angstrom:

```text
3
Water
O 0.0 0.0 0.0
H 0.759062 0.0 0.587729
H -0.759062 0.0 0.587729
```

`input.json` asks for RHF on the neutral singlet, STO-3G over spherical
functions, binary64, and switches symmetry off:

```json
{
  "schema": { "name": "mahoqc-input", "version": 2 },
  "system": { "geometry": { "file": "water.xyz" }, "charge": 0, "multiplicity": 1 },
  "basis": { "name": "sto-3g", "functions": "spherical" },
  "method": { "name": "rhf" },
  "numerics": { "scalar_type": "binary64", "threads": 1 },
  "symmetry": { "enabled": false }
}
```

Every key is explained on the [`mahoqc-scf`](mahoqc-scf.md#input) page and on
the [input document](input-document.md) page.

<a id="3-run"></a>
## 3. Run

```bash
mahoqc-scf input.json > result.json
echo $?        # 0 on success, 1 on error
```

The run takes a few hundredths of a second. Besides `result.json` it writes
two side-car files, named after the input file (`input`) because
`output.prefix` is not set:

```text
input.coefficients_spatial.bin
input.density_total.bin
```

<a id="4-read-the-result"></a>
## 4. Read the result

`result.json` is one JSON document ([Outputs](outputs.md)). The total energy:

```json
"total": {
  "value": -7.49633191228515e+01,
  "unit": "hartree"
}
```

With `jq` (any JSON tool will do):

```bash
jq -c '.results.orbitals.spatial.occupations' result.json
jq -r '.results.iterations[] | [.iteration, .total_energy.value, .max_residual.value] | @tsv' result.json
jq '.results.symmetry.detected_group' result.json
```

The occupations are `[2,2,2,2,2,0,0]`: five doubly occupied orbitals out of
seven. The iteration history shows nine evaluations; the largest residual
entry falls from 0.98 to $1.2 \times 10^{-12}$ hartree, below the binary64
default of $1.46 \times 10^{-11}$, and the last energy change, $4 \times 10^{-14}$
hartree, is below $4.8 \times 10^{-12}$. The detected group is `C2v`, reported
even though symmetry is off.

The coefficient and density side-cars are described in the JSON
(`results.orbitals.spatial.coefficients`, `results.densities.total`) with
shape, element type and SHA-256. They can be read with NumPy; the first index
varies fastest (`order="F"`):

```python
import numpy as np
C = np.fromfile("input.coefficients_spatial.bin", dtype="<f8").reshape((7, 7), order="F")
P = np.fromfile("input.density_total.bin", dtype="<f8").reshape((7, 7), order="F")
print(np.allclose(P, 2 * C[:, :5] @ C[:, :5].T))   # True
```

`sha256sum input.coefficients_spatial.bin` prints the same digest as the
`sha256` member of its description.

<a id="5-use-symmetry"></a>
## 5. Use symmetry

Symmetry is on by default. Remove the `symmetry` section (or set
`"enabled": true`) and give the run its own prefix so that the first result's
side-cars are kept:

```bash
jq 'del(.symmetry) | .output.prefix = "water-sym"' input.json > sym.json
mahoqc-scf sym.json > sym-result.json
jq -c '.results.symmetry | {detected_group, working_group, selection, occupations}' sym-result.json
```

The run uses the symmetrized geometry, solves one block per species of
$C_{2v}$ and reports the occupied species: `R1.4` (the totally symmetric
species) three times per spin, `R1.2` and `R1.3` once. The orbital `labels`
give the species, copy and row of every column. The total energy agrees with
the unconstrained run to the last digits (`-7.496331912285153e+01`), and the
output carries the warning that a constrained run excludes symmetry-broken
solutions. How to read and fix species counts is explained on the
[Symmetry](symmetry.md) page.

<a id="6-restart"></a>
## 6. Restart

A later run can start from the orbitals of `result.json`
(the [restart sample](../../samples/M000003/scf-rhf-water-restart/README.md)
uses the same commands):

```bash
jq '.method.guess = {kind:"restart",file:"result.json"} | .output.prefix = "restart"' input.json > restart-input.json
mahoqc-scf restart-input.json > restart-result.json
```

It converges in two iterations. The output copies the starting coefficients
to `restart.guess_coefficients_spatial.bin` and echoes the guess as a
`record` that points to that copy. Keep the copy for [replay](mahoqc-scf.md#restart-archive);
you no longer need `result.json`:

```bash
jq '.input | .output.prefix = "replay"' restart-result.json > replay-input.json
mahoqc-scf replay-input.json > replay-result.json
```

The new prefix makes the replay write `replay.*` side-cars; with the echoed
prefix `restart` it would overwrite the side-cars that `restart-result.json`
describes, and their checksums would no longer match if the replay changed
anything.

<a id="7-other-executables-on-the-same-input"></a>
## 7. Other executables on the same input

`mahoqc-system` and `mahoqc-integrals` accept the same `input.json`: they
pass `method` and `symmetry` through. `mahoqc-system` writes the nuclear
repulsion energy (`9.168190910530864e+00` hartree) and the electron counts;
`mahoqc-integrals` writes the four integral arrays over the spherical
functions, the repulsion tensor to `input.spherical_electron_repulsion.bin`.
`mahoqc-symmetry` refuses `method` and `symmetry.enabled`, so remove them:

```bash
mahoqc-system input.json > system.json
mahoqc-integrals input.json > integrals.json
jq 'del(.method, .symmetry)' input.json > sym-only.json
mahoqc-symmetry sym-only.json > symmetry.json
```

`mahoqc-scf-gradient` (M5 part B) runs the same SCF and adds the analytic
nuclear gradient in hartree per bohr, direction fastest, and the side-car
`gradient.density_energy_weighted.bin`. Use a new prefix here and for the
optimization so neither overwrites the original SCF side-cars. The $z$ component on
oxygen is `5.7984367498597866e-02`
([`mahoqc-scf-gradient`](mahoqc-scf-gradient.md)):

```bash
jq '.output.prefix = "gradient"' input.json > gradient-input.json
mahoqc-scf-gradient gradient-input.json > gradient.json
```

`mahoqc-optimize` (M5 part C) runs the same SCF and gradient and then moves
the nuclei until the forces and the predicted displacements are below their
thresholds; for this input it converges in 9 evaluations to the total energy
`-74.9659012172988` hartree with O–H 1.8697 bohr and the angle 100.0°.
It detects C2v but does not constrain the optimization because the original
input disables symmetry. For a constrained run use the
[optimization sample](../../samples/M000005/opt-rhf-water-sto3g/README.md).
The output includes the final geometry, iteration rows, final SCF and
`optimized.trajectory.bin`
([`mahoqc-optimize`](mahoqc-optimize.md)):

```bash
jq '.output.prefix = "optimized"' input.json > optimize-input.json
mahoqc-optimize optimize-input.json > optimized.json
```

For a [conventional MP2 single point](mahoqc-mp2.md), use the symmetry-enabled
water input from step 5. This runs a fresh RHF calculation. Read the HF
and corrected totals separately, both in hartree:

```bash
jq '.output.prefix = "water-mp2"' sym.json > mp2-input.json
mahoqc-mp2 mp2-input.json > mp2-result.json
jq '.results | [.energy.total.value, .mp2.correlation.value, .mp2.total.value]' mp2-result.json
```

See the [frozen-core sample](../../samples/M000006/mp2-water-frozen/README.md)
for a different active space at the same geometry.

[`mahoqc-mp2-gradient`](mahoqc-mp2-gradient.md) takes the same input and adds the nuclear gradient
and, on request, density matrices of that energy (since M10).
To optimize with this energy, add it to the method of an optimization; [frequencies](mahoqc-frequencies.md#frequencies-with-mp2) of the final geometry take the same method and basis:

```bash
jq '.output.prefix = "mp2-optimized" | .method.correlation = "mp2"' input.json > mp2-optimize-input.json
mahoqc-optimize mp2-optimize-input.json > mp2-optimized.json
jq '.results.final_energy | [.total.value, .mp2_total.value]' mp2-optimized.json
jq --slurpfile o mp2-optimized.json '.system.geometry = $o[0].results.final_geometry | .output.prefix = "mp2-frequency"' mp2-optimize-input.json > mp2-frequency-input.json
mahoqc-frequencies mp2-frequency-input.json > mp2-frequencies.json
```

Before you trust the frequencies compare `results.reference.energy` with `final_energy` of the optimization: both
must belong to the same state. Look also at `results.imaginary_count` and `warnings`.

[`mahoqc-cc`](mahoqc-cc.md) takes the same input for coupled cluster. Without a `cc`
object it computes CCSD with all electrons; here with the triples correction:

```bash
jq '.output.prefix = "water-cc" | .cc = {model:"ccsd(t)"}' sym.json > cc-input.json
mahoqc-cc cc-input.json > cc-result.json
jq '.results.cc | [.reference_energy.value, .ccsd.total.value, .triples.total.value]' cc-result.json
```

[`mahoqc-cc-gradient`](mahoqc-cc-gradient.md) takes the same file and adds the nuclear gradient and, on request, density
matrices of that energy (since M11):

```bash
mahoqc-cc-gradient cc-input.json > cc-gradient.json
jq '.results.gradient.values, .warnings' cc-gradient.json
```

For normal modes, copy the [optimized water sample](../../samples/M000005/freq-rhf-water-sto3g/README.md)
into its own directory and run there:

```bash
jq '.output.prefix = "frequency"' input.json > frequency-input.json
mahoqc-frequencies frequency-input.json > frequencies.json
```

Check `warnings`, `results.imaginary_count` and `results.wavenumbers`.
Keep the `hessian` and `normal_modes` files. See
[`mahoqc-frequencies`](mahoqc-frequencies.md) for mass overrides and step size.

<a id="next-steps"></a>
## Next steps

- For correlation beyond HF, try [water full CI](../../samples/M000007/ci-fci-water/README.md)
  or [water CASCI and FCIDUMP export](../../samples/M000007/ci-fcidump/README.md).
  Read `results.ci.roots` for CI energies, not `results.energy.total`.
- For coupled cluster, try [water](../../samples/M000009/cc-water-rhf/README.md), with a [frozen core](../../samples/M000009/cc-water-frozen/README.md),
  and the radical NH2 by [UHF](../../samples/M000009/cc-nh2-uhf/README.md) and [ROHF](../../samples/M000009/cc-nh2-rohf/README.md).
- For density matrices of CI roots, try [water full CI](../../samples/M000008/density-fci-water/README.md);
  the [CASCI example](../../samples/M000008/density-casci-water/README.md) reads single elements from the files.
- Other methods: the UHF and ROHF samples in
  [`samples/M000003/`](../../samples/M000003/README.md).
- Higher precision: set `"scalar_type": "binary128"` or `"mpfr"` in a full
  build ([Precision](precision.md)).
- Fixed occupations and subgroups: [Symmetry](symmetry.md).
