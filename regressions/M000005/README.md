# M5 frequency regression inputs

These are proposals, not stored cases. Producer-stage invariant tests read
[water](../../samples/M000005/freq-rhf-water-sto3g/input.json) and
[OH](../../samples/M000005/freq-uhf-oh-sto3g/input.json) with their local XYZs.
The shared [water](../molecules/water-rhf-sto3g.provenance.json) and
[OH](../molecules/oh-uhf-sto3g.provenance.json) geometries below have the same coordinates.
To promote them to self-reference cases after the producing commit, save each
block as `input.json` in the named subdirectory and follow the
[two-commit rule](../../docs/design/regression-harness.md#self-reference).
Generate from a clean build of that exact commit, without dirty overrides.
In the immediate second commit include comparisons, both references with
side-cars, CI requirements, links and the switch to named case inputs, with
no producer change. Compare Hessians, wavenumbers and discrete counts, not
signed columns. The geometries are stationary to binary64 optimization tolerances, not
exact stationary points at arbitrary precision. No constructed masses.

## freq-rhf-water-sto3g

```json
{
  "schema": {"name": "mahoqc-input", "version": 2},
  "system": {"geometry": {"file": "../../molecules/water-rhf-sto3g.xyz"}, "charge": 0, "multiplicity": 1},
  "basis": {"name": "sto-3g"},
  "method": {"name": "rhf"},
  "numerics": {"scalar_type": "binary64", "threads": 1}
}
```

## freq-uhf-oh-sto3g

```json
{
  "schema": {"name": "mahoqc-input", "version": 2},
  "system": {"geometry": {"file": "../../molecules/oh-uhf-sto3g.xyz"}, "charge": 0, "multiplicity": 2},
  "basis": {"name": "sto-3g"},
  "method": {"name": "uhf"},
  "numerics": {"scalar_type": "binary64", "threads": 1}
}
```
