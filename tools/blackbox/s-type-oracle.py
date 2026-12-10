#!/usr/bin/env python3
"""Exact s-type integrals of contracted s functions, for compare-integrals.py --oracle-check.

Uses only the independent oracle 1 of docs/verification/integrals.md,
tools/reference/integral_oracles/exact.py: exact overlap and kinetic energy
from their defining integrals, and the s-type closed forms of S. F. Boys,
Proc. R. Soc. Lond. A 200, 542 (1950), for the nuclear attraction and the
repulsion. Primitive normalization: common.primitive_normalization
(GBS-EQ-005, GBS-EQ-006). Each contracted function is renormalized to unit
self-overlap, the overlap of its primitives taken from the same oracle.

Input: a JSON file with "atoms" (Z and the position in bohr as float.hex()
strings, the exact binary64 values given to both programs), "shells" (atom
and the (exponent, coefficient) decimal text of s shells) and "digits".
Output on standard output: JSON with S, T, V, and the repulsion integrals of
every index tuple, keys "i_j" or "i_j_k_l" (counted from 0), as decimal
text with "digits" significant digits.

Run with a Python that has SymPy and mpmath (not the PySCF environment).
Exit status: 0 on success, 2 on an error.
"""

from __future__ import annotations

import itertools
import json
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "reference"))

try:
    import mpmath
    from integral_oracles import exact
    from integral_oracles.common import Primitive, primitive_normalization
except ImportError as error:
    print(f"s-type-oracle: SymPy, mpmath and tools/reference are required ({error})", file=sys.stderr)
    sys.exit(2)


def main() -> int:
    try:
        request = json.loads(Path(sys.argv[1]).read_text())
        digits = int(request["digits"])
        work = digits + 20
        mpmath.mp.dps = work
        centers = [tuple(Fraction(float.fromhex(c)) for c in a["position_hex"]) for a in request["atoms"]]
        nuclei = [(a["Z"], centers[i]) for i, a in enumerate(request["atoms"])]
        functions = []
        for shell in request["shells"]:
            prims = [(Primitive((0, 0, 0), Fraction(e), centers[shell["atom"]]), mpmath.mpf(c)
                      * primitive_normalization((0, 0, 0), e)) for e, c in shell["primitives"]]
            functions.append(prims)
    except (IndexError, KeyError, ValueError, OSError, json.JSONDecodeError) as error:
        print(f"s-type-oracle: bad request: {error}", file=sys.stderr)
        return 2

    def one(f, g, integral):
        return sum(cf * cg * exact.evaluate(integral(pf, pg), work) for pf, cf in f for pg, cg in g)

    norms = [1 / mpmath.sqrt(one(f, f, exact.overlap)) for f in functions]
    k = len(functions)
    out = {"overlap": {}, "kinetic_energy": {}, "nuclear_attraction": {}, "electron_repulsion": {}}
    integrals = {"overlap": exact.overlap, "kinetic_energy": exact.kinetic,
                 "nuclear_attraction": lambda a, b: exact.nuclear_attraction_s(a, b, nuclei)}
    for name, integral in integrals.items():
        for i, j in itertools.product(range(k), repeat=2):
            if j < i:
                out[name][f"{i}_{j}"] = out[name][f"{j}_{i}"]
                continue
            value = norms[i] * norms[j] * one(functions[i], functions[j], integral)
            out[name][f"{i}_{j}"] = mpmath.nstr(value, digits, strip_zeros=False)
    cache = {}
    for index in itertools.product(range(k), repeat=4):
        i, j, l, m = index
        key = min((i, j, l, m), (j, i, l, m), (i, j, m, l), (j, i, m, l),
                  (l, m, i, j), (m, l, i, j), (l, m, j, i), (m, l, j, i))
        if key not in cache:
            a, b, c, d = key
            total = mpmath.mpf(0)
            for (pa, ca), (pb, cb), (pc, cc), (pd, cd) in itertools.product(
                    functions[a], functions[b], functions[c], functions[d]):
                total += ca * cb * cc * cd * exact.evaluate(exact.electron_repulsion_s(pa, pb, pc, pd), work)
            cache[key] = mpmath.nstr(norms[a] * norms[b] * norms[c] * norms[d] * total, digits, strip_zeros=False)
        out["electron_repulsion"]["_".join(map(str, index))] = cache[key]
    print(json.dumps(out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
