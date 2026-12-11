#!/usr/bin/env python3
"""Two-AO RHF oracle: direct expectation of the paired determinant.

Uses M2 integrals, not an AO density contraction or an SCF iteration.
RHF-EQ-101 in docs/derivations/scf/hartree-fock.md reduces to one one-body
expectation and one expectation of electron repulsion in a product orbital.
"""

import argparse
from itertools import product
import json
from pathlib import Path
import subprocess
import tempfile

import mpmath as mp


def oracle(integrals, right_atom, bits):
    r = mp.mpf("1.4")
    charge = int(right_atom == "He")
    input_document = {
        "schema": {"name": "mahoqc-input", "version": 1},
        "system": {"geometry": {"unit": "bohr", "atoms": [
            {"element": "H", "position": [0, 0, 0]},
            {"element": right_atom, "position": [0, 0, "1.4"]},
        ]}, "charge": charge, "multiplicity": 1},
        "basis": {"name": "sto-3g", "functions": "spherical"},
        "numerics": {"scalar_type": "mpfr", "precision_bits": bits},
    }
    with tempfile.TemporaryDirectory() as name:
        path = Path(name) / "input.json"
        path.write_text(json.dumps(input_document), encoding="utf-8")
        output = subprocess.check_output([integrals, path], text=True)
    arrays = json.loads(output)["results"]["spherical"]
    matrices = {key: list(map(mp.mpf, value["values"])) for key, value in arrays.items()}
    s = matrices["overlap"]
    h = [t + v for t, v in zip(matrices["kinetic_energy"], matrices["nuclear_attraction"])]
    eri = matrices["electron_repulsion"]
    if right_atom == "H":
        # Center exchange makes the even and odd orbitals orthogonal.
        a = mp.matrix([1, 1]) / mp.sqrt(2 * (s[0] + s[1]))
        b = mp.matrix([1, -1]) / mp.sqrt(2 * (s[0] - s[1]))
    else:
        # Explicit two-vector Gram-Schmidt, independent of canonical reduction.
        a = mp.matrix([1, 0]) / mp.sqrt(s[0])
        b = mp.matrix([-s[1] / s[0], 1]) / mp.sqrt(s[3] - s[1] ** 2 / s[0])

    def components(angle):
        c = a * mp.cos(angle) + b * mp.sin(angle)
        one = 2 * mp.fsum(c[i] * c[j] * h[i + 2 * j] for i, j in product(range(2), repeat=2))
        two = mp.fsum(c[i] * c[j] * c[k] * c[l] * eri[i + 2*j + 4*k + 8*l]
                       for i, j, k, l in product(range(2), repeat=4))
        return one, two, (1 + charge) / r

    def energy(angle):
        return mp.fsum(components(angle))

    if right_atom == "H":
        angle = mp.mpf(0)
        assert energy(angle) < energy(mp.pi / 2)
    else:
        # Bracket sign changes of the derivative over one period and refine
        # them without a Fock eigenvector or a root supplied by MahoQC.
        gradient = lambda x: mp.diff(energy, x)
        grid = [j * mp.pi / 48 for j in range(49)]
        derivatives = [gradient(x) for x in grid]
        roots = [x for x, g in zip(grid, derivatives) if g == 0]
        for a0, b0, ga, gb in zip(grid, grid[1:], derivatives, derivatives[1:]):
            if ga * gb < 0:
                roots.append(mp.findroot(gradient, (a0, b0), solver="bisect",
                                         maxsteps=bits + 64))
        angle = min(roots, key=energy)
    assert mp.diff(energy, angle, 2) > 0
    assert abs(mp.diff(energy, angle)) < mp.sqrt(mp.eps)
    values = components(angle)
    return {key: mp.nstr(value, 140) for key, value in
            zip(("one_electron", "two_electron", "nuclear_repulsion", "total"),
                (*values, mp.fsum(values)))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("integrals", type=Path)
    parser.add_argument("--bits", default=768, type=int)
    args = parser.parse_args()
    with mp.workprec(args.bits + 64):
        values = {key: oracle(args.integrals.resolve(), atom, args.bits)
                  for key, atom in (("h2", "H"), ("heh_plus", "He"))}
    print(json.dumps(values, indent=2))


if __name__ == "__main__":
    main()
