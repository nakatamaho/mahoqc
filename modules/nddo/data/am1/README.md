# Parameters of AM1

`am1.json` has the numbers that define AM1 for H, C, N, O, `am1.provenance.json` says where each block was printed, who read it, and the SHA-256 of the data file.

Source: [Dewar et al. (1985)](../../../../docs/references/bibliography.md#dewar-1985), table I, and [Bingham, Dewar and Lo (1975)](../../../../docs/references/bibliography.md#bingham-1975), table I, for the one-center two-electron integrals; the atomic heats are those of [MNDO](../../../../docs/references/bibliography.md#dewar-thiel-1977a).

The integrals are the same numbers as in the [MNDO file](../mndo/mndo.json), stored again.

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
