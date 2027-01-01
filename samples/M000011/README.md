# M11: CCSD and CCSD(T) gradients

Copy a sample directory and run it there as its README says, with the programs on `PATH`. All are in 6-31G and binary64 and write the files that the output names beside it.

| Sample | Program | Shows |
| --- | --- | --- |
| [Water, gradient](cc-grad-water/README.md) | `mahoqc-cc-gradient` | Gradient of RHF CCSD(T) with a frozen core and the relaxed density |
| [NH2, density matrices](cc-grad-nh2-density/README.md) | `mahoqc-cc-gradient` | Matrices of orders one and two of CCSD(T) for ROHF |
| [Water, optimization](cc-opt-water/README.md) | `mahoqc-optimize` | CCSD(T) at every geometry, with a frozen core |
| [Water, frequencies](cc-freq-water/README.md) | `mahoqc-frequencies` | The same at the optimized geometry |

Manual: [`mahoqc-cc-gradient`](../../docs/manual/mahoqc-cc-gradient.md), [`mahoqc-optimize`](../../docs/manual/mahoqc-optimize.md#optimization-with-cc), [`mahoqc-frequencies`](../../docs/manual/mahoqc-frequencies.md#frequencies-with-cc).
