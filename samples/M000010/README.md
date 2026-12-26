# M10: MP2 of an ROHF determinant

Copy a sample directory and run `mahoqc-mp2 input.json > run.json` there, with the programs on `PATH`. Both compute the radical NH2 (${}^2B_1$, 6-31G) in binary64 at the
geometry of [Knowles et al. (1991)](../../docs/references/bibliography.md#knowles-1991) and write the ROHF orbitals and densities beside the output.

- [All electrons](mp2-nh2-rohf/README.md): the singles, the semicanonical orbitals and the warnings.
- [Frozen core](mp2-nh2-rohf-frozen/README.md): one orbital of each spin left out, the calculation of the paper.

See the [MP2 manual](../../docs/manual/mahoqc-mp2.md#rohf-second-order-energy).
