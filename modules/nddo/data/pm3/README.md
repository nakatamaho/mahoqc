# Parameters of PM3

`pm3.json` has the numbers that define PM3 for H, C, N, O, F, Al, Si, P, S, Cl, Br, I, `pm3.provenance.json` says where each block was printed, who read it, and the SHA-256 of the data file.

Source: [Stewart (1989)](../../../../docs/references/bibliography.md#stewart-1989), table II; atomic heats from [Dewar and Thiel (1977)](../../../../docs/references/bibliography.md#dewar-thiel-1977a) and the supplement of [Stewart (2007)](../../../../docs/references/bibliography.md#stewart-2007).

The atomic heats of P, S, Cl, Br and I have two decimals, from table S5 of that supplement, those of Al and Si one, from table S1 (owner decisions of 2027-01-01, `U-05` in [`UNDECIDABLES.md`](../../../../UNDECIDABLES.md)). The first version of the file, SHA-256 `e99669c5…`, had one decimal for all seven; the [results of the holdouts](../../../../docs/verification/nddo.md#holdouts-b1) belong to it. The lower limit used for Cl ([`MND-EQ-003`](../../../../docs/formulation/nddo/mndo-am1-pm3.md#mnd-eq-003)) belongs to the method and is not in this file.

## Format

Described in the [design](../../../../docs/design/nddo.md#parameter-sets), equations in the [formulation](../../../../docs/formulation/nddo/mndo-am1-pm3.md).

- Every parameter is a decimal **string** with the digits of the print. Units are in `units`; that of `g` also holds for `h_sp`.
- `n` has the principal quantum numbers, `core_charge` the valence electrons, `ground_configuration` the configuration for the energy of the free atom. They are integers.
- `gaussians` has the terms of the core repulsion, an empty list if there are none.
- `atomic_heats` has the experimental heats of formation of the gaseous atoms with the source of each, by its name in the bibliography.
- Nothing derived is stored: no $h_{\mathrm{pp}}$, no charge separation, no additive term, no energy of an atom.

Checked by [`check-nddo-data.py`](../../../../tools/check-nddo-data.py), CTest `nddo-data`. Any change of the data file needs a new SHA-256 in the record and an entry under `corrections`.

## Rights

The numbers define the method and are stored as data under the rules for [published parameter sets](../../../../SOURCE_INDEPENDENCE.md#published-parameter-sets), by the owner decision of 2027-01-01. No text, layout or caption of a paper is reproduced, and no number comes from another program. Please cite the papers above.
