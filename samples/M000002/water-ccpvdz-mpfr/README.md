# water-ccpvdz-mpfr

The integrals of water in the cc-pVDZ basis set over solid-harmonic functions,
computed in multiple precision: `"scalar_type": "mpfr"` with
`"precision_bits": 256`. The geometry is read from `water.xyz` in this
directory, in angstrom; the basis set from the basis-set data directory of the
build, as in [`water-sto3g-integrals`](../water-sto3g-integrals/README.md).

The arrays above the inline limit are written to text side-car files in the
directory `integrals/`, one decimal number per line with all the digits of 256
bits, with the prefix taken from the input file name, for example
`integrals/input.spherical_electron_repulsion.txt`. The 24 functions give
331776 electron-repulsion integrals; the run takes about 15 s in a Release build, and the side-car
file of the repulsion integrals is about 28 MB.

The scalar type `mpfr` needs a build with MPFR enabled
(`-DMAHOQC_ENABLE_MPFR=ON`), for example
`cmake -S . -B build/mpfr -DMAHOQC_ENABLE_MPFR=ON -DCMAKE_PREFIX_PATH=<MPLAPACK prefix>`
followed by `cmake --build build/mpfr` from the repository root. Run the sample
from this directory:

```bash
mkdir -p integrals
../../../build/mpfr/bin/mahoqc-integrals input.json
```
