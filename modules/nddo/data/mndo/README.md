# Parameters of MNDO

`mndo.json` has the numbers that define MNDO for H, B, C, N, O, F, `mndo.provenance.json` says where each block was printed, who read it, and the SHA-256 of the data file.

Source: [Dewar and Thiel (1977)](../../../../docs/references/bibliography.md#dewar-thiel-1977a), tables III and IV, and [Bingham, Dewar and Lo (1975)](../../../../docs/references/bibliography.md#bingham-1975), table I, for the one-center two-electron integrals.

One value differs from the print: `u.s` of O, where a digit is missing in the paper ([`MND-EQ-106`](../../../../docs/derivations/nddo/mndo-am1-pm3.md#mnd-eq-106)).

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
