# M3 Hartree–Fock samples

These historical examples explicitly disable symmetry to preserve the M3
calculation. [Current SCF inputs](../../docs/design/symmetry.md#input-and-catalogue-discovery)
default to enabled; the restart sample must match its source's mode.

| Sample | What it shows |
| --- | --- |
| [RHF water](scf-rhf-water-sto3g/README.md) | Closed-shell energy and density |
| [UHF OH](scf-uhf-oh-sto3g/README.md) | Independent spin densities and spin diagnostic |
| [ROHF Li](scf-rohf-li-sto3g/README.md) | Shared orbitals with closed and open occupations |
| [RHF restart](scf-rhf-water-restart/README.md) | Starting from a previous result and replaying the restart |

Each directory can be copied and run independently. Keep the resulting JSON
and side-cars together; none of the generated files are checked in.
