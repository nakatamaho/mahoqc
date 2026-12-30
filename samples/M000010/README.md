# M10: MP2 gradients

Copy a sample directory and run it there as its README says, with the programs on `PATH`. All are in 6-31G and binary64 and write the files that the output names beside it.

| Sample | Program | Shows |
| --- | --- | --- |
| [NH2](mp2-nh2-rohf/README.md) | `mahoqc-mp2` | Second-order energy of an ROHF determinant (${}^2B_1$, geometry of [Knowles et al. (1991)](../../docs/references/bibliography.md#knowles-1991)), all electrons: singles, semicanonical orbitals, warnings |
| [NH2, frozen core](mp2-nh2-rohf-frozen/README.md) | `mahoqc-mp2` | One orbital of each spin left out, the calculation of the paper |
| [Water, gradient](mp2-grad-water/README.md) | `mahoqc-mp2-gradient` | Gradient of RHF MP2 with a frozen core and the relaxed density |
| [NH2, density matrices](mp2-grad-nh2-density/README.md) | `mahoqc-mp2-gradient` | Matrices of order one and two for ROHF |
| [Water, optimization](mp2-opt-water/README.md) | `mahoqc-optimize` | `method.correlation` and a frozen core |
| [Water, frequencies](mp2-freq-water/README.md) | `mahoqc-frequencies` | The same at the optimized geometry |

Manual: [`mahoqc-mp2`](../../docs/manual/mahoqc-mp2.md#rohf-second-order-energy), [`mahoqc-mp2-gradient`](../../docs/manual/mahoqc-mp2-gradient.md), [`mahoqc-optimize`](../../docs/manual/mahoqc-optimize.md#optimization-with-mp2), [`mahoqc-frequencies`](../../docs/manual/mahoqc-frequencies.md#frequencies-with-mp2).
