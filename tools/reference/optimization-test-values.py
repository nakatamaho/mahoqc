#!/usr/bin/env python3
"""Reference values for the tests of mahoqc-optimize (M5 part C).

Writes apps/optimize/tests/optimization-references.json, read by
apps/optimize/tests/test_mahoqc_optimize.py (docs/verification/gradients.md,
"C. Optimization" and the implementation record of part C; the optimizer is
specified by OPT-EQ-001 to OPT-EQ-006 of
docs/formulation/gradients/geometry-optimization.md).

Oracle (the plan's "optimized H2 bond length against the root of the
derivative of the independent paired-oracle energy"): the energy of the
paired determinant of H2 in STO-3G is evaluated directly from the M2
integrals of mahoqc-integrals (mpfr at 512 bits), as oracle B2 of
tools/reference/scf-gradient-test-values.py: by the exchange symmetry of the
two centers the occupied orbital is (phi_1 + phi_2) / sqrt(2 (1 + S_12))
without any SCF, and E(R) = 2 c^T h c + (cc|cc) + 1/R. Its derivative is the
fourth-order central difference
    D(R; h) = [8 (E(R + h) - E(R - h)) - (E(R + 2h) - E(R - 2h))] / (12 h)
at h = 1e-12 bohr, and the bond length is the root of D found by the secant
method in mpmath (until two iterates agree to 1e-45 bohr). The truncation
error of D, about 1e-48 hartree/bohr, divided by the curvature E'' (written
beside the root) bounds the error of the root; the estimate
|D(R*; h) - D(R*; h/2)| / E'' is written as well. The route uses neither the
SCF, nor the gradient, nor the optimizer of MahoQC.

Requires mpmath. Usage (a Release build with mpfr; about a minute):

    python3 tools/reference/optimization-test-values.py BUILD/bin > apps/optimize/tests/optimization-references.json
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
import tempfile
from pathlib import Path

BITS = 512
STEP = "1e-12"


def energy_function(integrals):
    import mpmath

    def energy(r):
        request = {
            "schema": {"name": "mahoqc-input", "version": 2},
            "system": {"geometry": {"unit": "bohr", "atoms": [
                {"element": "H", "position": ["0", "0", "0"]},
                {"element": "H", "position": ["0", "0", mpmath.nstr(r, 160, min_fixed=1, max_fixed=0)]}]},
                "charge": 0, "multiplicity": 1},
            "basis": {"name": "sto-3g", "functions": "spherical"},
            "numerics": {"scalar_type": "mpfr", "precision_bits": BITS, "threads": 1},
            "output": {"directory": "out", "prefix": "h2", "inline_limit": 4096},
        }
        with tempfile.TemporaryDirectory() as folder:
            (Path(folder) / "out").mkdir()
            path = Path(folder) / "input.json"
            path.write_text(json.dumps(request), encoding="utf-8")
            output = json.loads(subprocess.check_output(["nice", "-n", "19", str(integrals), str(path)], text=True))
        arrays = output["results"]["spherical"]
        m = {key: [mpmath.mpf(v) for v in value["values"]] for key, value in arrays.items()}
        s = m["overlap"]
        h = [t + v for t, v in zip(m["kinetic_energy"], m["nuclear_attraction"])]
        eri = m["electron_repulsion"]
        c = [1 / mpmath.sqrt(2 * (s[0] + s[1]))] * 2
        one = 2 * mpmath.fsum(c[i] * c[j] * h[i + 2 * j] for i in range(2) for j in range(2))
        two = mpmath.fsum(c[i] * c[j] * c[k] * c[l] * eri[i + 2 * j + 4 * k + 8 * l]
                          for i in range(2) for j in range(2) for k in range(2) for l in range(2))
        return one + two + 1 / r

    return energy


def main():
    import mpmath

    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("binaries", type=Path, help="directory of a Release build's executables (mpfr)")
    args = parser.parse_args()
    mpmath.mp.prec = BITS + 64
    energy = energy_function(args.binaries.resolve() / "mahoqc-integrals")
    h = mpmath.mpf(STEP)

    def derivative(r, step):
        return (8 * (energy(r + step) - energy(r - step)) - (energy(r + 2 * step) - energy(r - 2 * step))) / (12 * step)

    a, b = mpmath.mpf("1.34"), mpmath.mpf("1.35")
    da, db = derivative(a, h), derivative(b, h)
    for iteration in range(40):
        c = b - db * (b - a) / (db - da)
        a, da = b, db
        b, db = c, derivative(c, h)
        print(f"iteration {iteration}: R = {mpmath.nstr(b, 50)}, D = {mpmath.nstr(db, 5)}", file=sys.stderr)
        if abs(b - a) < mpmath.mpf("1e-45"):
            break
    else:
        raise SystemExit("secant iteration did not converge")
    curvature = (db - da) / (b - a)
    estimate = abs(db - derivative(b, h / 2)) / abs(curvature)
    result = {
        "generator": "tools/reference/optimization-test-values.py",
        "bits": BITS,
        "step": STEP,
        "h2_sto3g": {
            "bond_length": mpmath.nstr(b, 60, min_fixed=1, max_fixed=0),
            "curvature": mpmath.nstr(curvature, 20, min_fixed=1, max_fixed=0),
            "estimate": mpmath.nstr(estimate, 5, min_fixed=1, max_fixed=0),
            "energy": mpmath.nstr(energy(b), 60, min_fixed=1, max_fixed=0),
        },
    }
    print(json.dumps(result, indent=1))


if __name__ == "__main__":
    main()
