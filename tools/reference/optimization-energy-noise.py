#!/usr/bin/env python3
"""Empirical printed-energy proxy along displacement lines to calibrate the energy
resolution of the optimizer (M5 part C).

The optimizer treats an energy change as unresolved when the predicted change
satisfies |Delta m| <= epsilon_E(start) = c_E e max(1, S), with c_E = 16, e the spacing at one of
the working type and S = |E_1| + |E_2| + E_nuc the sum of the magnitudes of
the one-electron energy, the two-electron energy and the nuclear repulsion
(docs/design/gradients.md, "Optimizer (part C)" and C18; owner decision
2026-12-14, option (b), review C-01). Spin totals are used. S belongs to the
accepted step start, unchanged on rejection; thresholds.energy_resolution
reports the final accepted point, not the historical trial thresholds.
This measurement calibrates c_E: along a line of 21
nearby geometries r_j = r_0 + j delta d (j = 0, ..., 20, delta = 2^-10 bohr,
d a fixed non-unit integer direction; delta is the parameter increment,
Cartesian spacing delta times norm(d)), the total energy of
mahoqc-scf with the default thresholds of each scalar type is compared with a
reference energy with tightened thresholds (e^(9/10) for the energy change,
e^(4/5) for the orbital gradient). The point-to-point noise is
    max_j |(E_j - E_j^ref) - (E_{j+1} - E_{j+1}^ref)|,
using Decimal differences of JSON energies including the references, not
exact reconstructed working-type energies or optimizer subtractions. Report
the proxy in hartree and relative to e max(1, S) and e max(1, |E|), both
scales fixed at the first reference point per line. The earlier observed
ratios to the component scale were about 1.99 to 7.75; smallest margins
c_E / ratio about 2.1 (C2H4 binary32) and 2.8 (NH2 binary64), not bounds.
Every coordinate is dyadic with at most 16 significant bits, so that every
type stores the same geometry. Symmetry is disabled.

Two sets of lines:
  sto-3g          water RHF and OH UHF in STO-3G, all four types, reference
                  mpfr at 512 bits (the measurement of part C);
  split-valence   HCN RHF, NH2 UHF (doublet), CH2O RHF and C2H4 RHF in 6-31G,
                  binary32 and binary64, reference binary128 with the
                  tightened thresholds (added after the part C review, C-01;
                  its errors are about 10^-31 relative, far below the binary64
                  noise).

Usage (a Release build with binary128 and mpfr; a few minutes per set):

    python3 tools/reference/optimization-energy-noise.py BUILD/bin [--set sto-3g|split-valence|all]
"""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import subprocess
import tempfile
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

getcontext().prec = 200
POINTS = 21
DELTA = Fraction(1, 1024)
TYPES = [("binary32", 24), ("binary64", 53), ("binary128", 113), ("mpfr", 256)]
C_E = 16

# Lines (bohr): base geometry and direction, both dyadic.
LINES = {
    "water-rhf-sto3g": dict(basis="sto-3g", method="rhf", multiplicity=1,
                            atoms=[("O", (0, Fraction(-1, 8), Fraction(1, 4))), ("H", (Fraction(1, 16), Fraction(23, 16), Fraction(-15, 16))),
                                   ("H", (0, Fraction(-23, 16), Fraction(-31, 32)))],
                            direction=[(0, 0, 1), (1, 2, -1), (-1, -2, 0)]),
    "oh-uhf-sto3g": dict(basis="sto-3g", method="uhf", multiplicity=2,
                         atoms=[("O", (Fraction(1, 8), Fraction(1, 4), 0)), ("H", (Fraction(5, 4), Fraction(21, 16), Fraction(3, 8)))],
                         direction=[(0, 1, 0), (2, 1, -1)]),
}
# Near-equilibrium structures slightly distorted off their symmetry.
SPLIT_VALENCE = {
    "hcn-rhf-631g": dict(basis="6-31g", method="rhf", multiplicity=1,
                         atoms=[("H", (Fraction(1, 16), 0, -2)), ("C", (0, Fraction(1, 32), 0)),
                                ("N", (0, 0, Fraction(35, 16)))],
                         direction=[(1, 0, -1), (0, 1, 1), (-1, 1, 2)]),
    "nh2-uhf-631g": dict(basis="6-31g", method="uhf", multiplicity=2,
                         atoms=[("N", (0, 0, Fraction(1, 4))), ("H", (Fraction(1, 16), Fraction(3, 2), Fraction(-3, 4))),
                                ("H", (0, Fraction(-3, 2), Fraction(-25, 32)))],
                         direction=[(1, 1, 0), (0, -1, 2), (2, 0, -1)]),
    "ch2o-rhf-631g": dict(basis="6-31g", method="rhf", multiplicity=1,
                          atoms=[("C", (0, 0, 0)), ("O", (Fraction(1, 32), 0, Fraction(73, 32))),
                                 ("H", (0, Fraction(7, 4), Fraction(-35, 32))), ("H", (Fraction(1, 16), Fraction(-7, 4), Fraction(-9, 8)))],
                          direction=[(0, 1, -1), (1, 0, 2), (-1, 2, 0), (1, -1, 1)]),
    "c2h4-rhf-631g": dict(basis="6-31g", method="rhf", multiplicity=1,
                          atoms=[("C", (0, 0, Fraction(5, 4))), ("C", (Fraction(1, 32), 0, Fraction(-5, 4))),
                                 ("H", (0, Fraction(7, 4), Fraction(37, 16))), ("H", (0, Fraction(-7, 4), Fraction(37, 16))),
                                 ("H", (Fraction(1, 16), Fraction(7, 4), Fraction(-37, 16))), ("H", (0, Fraction(-57, 32), Fraction(-37, 16)))],
                          direction=[(0, 1, 1), (1, 0, -1), (0, 2, -1), (-1, 1, 0), (1, 0, 2), (0, -1, 1)]),
}
SETS = {
    "sto-3g": (LINES, TYPES, ("mpfr", 512)),
    "split-valence": (SPLIT_VALENCE, TYPES[:2], ("binary128", 113)),
}


def text(x):
    return str(Decimal(x.numerator) / Decimal(x.denominator))


def document(spec, j, kind, bits, tight):
    atoms = []
    for (element, position), direction in zip(spec["atoms"], spec["direction"]):
        atoms.append({"element": element,
                      "position": [text(Fraction(p) + j * DELTA * d) for p, d in zip(position, direction)]})
    numerics = {"scalar_type": kind, "threads": 1}
    if kind == "mpfr":
        numerics["precision_bits"] = bits
    if tight:
        e = Decimal(2) ** (1 - bits)
        numerics["thresholds"] = {"energy_change": str(e ** Decimal("0.9")), "orbital_gradient": str(e ** Decimal("0.8"))}
    return {"schema": {"name": "mahoqc-input", "version": 2},
            "system": {"geometry": {"unit": "bohr", "atoms": atoms}, "charge": 0, "multiplicity": spec["multiplicity"]},
            "basis": {"name": spec["basis"]}, "method": {"name": spec["method"]}, "symmetry": {"enabled": False},
            "numerics": numerics, "output": {"directory": "out", "prefix": "noise"}}


def energy(program, request):
    with tempfile.TemporaryDirectory() as folder:
        (Path(folder) / "out").mkdir()
        path = Path(folder) / "input.json"
        path.write_text(json.dumps(request), encoding="utf-8")
        output = json.loads(subprocess.run(["nice", "-n", "19", str(program), str(path)], capture_output=True,
                                           text=True, check=False).stdout, parse_float=Decimal)
    if output["status"] != "success":
        raise SystemExit(str(output["error"]))
    return {key: Decimal(value["value"]) for key, value in output["results"]["energy"].items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("binaries", type=Path)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--set", choices=sorted(SETS) + ["all"], default="sto-3g")
    args = parser.parse_args()
    scf = args.binaries.resolve() / "mahoqc-scf"
    names = sorted(SETS, reverse=True) if args.set == "all" else [args.set]
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        for name in names:
            lines, types, (reference_kind, reference_bits) = SETS[name]
            for line, spec in lines.items():
                reference = [pool.submit(energy, scf, document(spec, j, reference_kind, reference_bits, True))
                             for j in range(POINTS)]
                jobs = {kind: [pool.submit(energy, scf, document(spec, j, kind, bits, False)) for j in range(POINTS)]
                        for kind, bits in types}
                exact_parts = [r.result() for r in reference]
                exact = [x["total"] for x in exact_parts]
                first = exact_parts[0]
                components = abs(first["one_electron"]) + abs(first["two_electron"]) + abs(first["nuclear_repulsion"])
                for kind, bits in types:
                    values = [job.result()["total"] for job in jobs[kind]]
                    errors = [v - x for v, x in zip(values, exact)]
                    noise = max(abs(errors[j + 1] - errors[j]) for j in range(POINTS - 1))
                    e = Decimal(2) ** (1 - bits)
                    ratio = noise / (e * max(Decimal(1), components))
                    margin = f"{C_E / ratio:.1f}" if ratio > 0 else "inf"
                    print(f"{line} {kind}: peak printed-energy proxy {noise:.3e} hartree, "
                          f"ratio to first-reference e max(1,S) {ratio:.3f} (margin c_E/ratio {margin}), "
                          f"ratio to e max(1,|E|) {noise / (e * max(Decimal(1), abs(exact[0]))):.3f}, "
                          f"S/|E| {components / abs(exact[0]):.3f}, "
                          f"max |E - E_ref| {max(abs(x) for x in errors):.3e}, E {exact[0]:.10f}, S {components:.6f}",
                          flush=True)


if __name__ == "__main__":
    main()
