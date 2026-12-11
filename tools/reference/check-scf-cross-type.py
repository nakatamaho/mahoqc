#!/usr/bin/env python3
"""Check the ten M3 SCF branches and the binary32 total-energy budget (NumPy)."""

import argparse
from pathlib import Path
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mahoqc_regression.documents import DocumentError
from mahoqc_regression.quantities import QuantityError
from mahoqc_regression.scf_checks import (
    CheckError, ROOT, array, occupations, projector_distances, run, spin_densities, successful_cases,
)
from mahoqc_regression.tree import Tree

ENERGY_BUDGET = 256 * 2**-23
# Empirical branch discriminator: above the measured binary32 default
# subspace drift (including after OH azimuth alignment), far below one
# occupied orbital replacement (sqrt(2) for orthogonal lines).
PROJECTOR_BUDGET = 1e-3


def measure(bin_dir, work):
    tree = Tree(ROOT / "regressions")
    failed = False
    cases = successful_cases(tree)
    if len(cases) != 10:
        raise CheckError(f"expected ten successful SCF cases, found {len(cases)}")
    print("| Case | Rank 32/64 | Alpha/beta 32;64 | Iterations 32/64 | Residual 32/64 | "
          "Max projector distance | E32 − E64 (Eh) | Relative error | Result |")
    print("| --- | --- | --- | --- | --- | ---: | ---: | ---: | --- |", flush=True)
    for case in cases:
        try:
            r32, r64 = [run(tree, case, tag, bin_dir / "mahoqc-scf", work / "scf")
                        for tag in ("binary32", "binary64")]
            m2 = run(tree, case, "binary64", bin_dir / "mahoqc-integrals", work / "integrals")
            overlap = array(m2.document["results"]["spherical"]["overlap"], m2)
            x, y = r32.document["results"], r64.document["results"]
            counts = [occupations(z) for z in (x, y)]
            distance = max(projector_distances(spin_densities(r32), spin_densities(r64), overlap,
                                               oh="-oh-" in case.name))
            energy = [float(z["energy"]["total"]["value"].text) for z in (x, y)]
            delta = energy[0] - energy[1]
            relative = abs(delta / energy[1])
            if counts[0] != counts[1] or distance > PROJECTOR_BUDGET:
                outcome = "branch mismatch"
            elif relative > ENERGY_BUDGET:
                outcome = "energy disagreement"
            else:
                outcome = "pass"
            failed |= outcome != "pass"
            print(f"| {case.name} | {counts[0][1]}/{counts[1][1]} | "
                  f"{counts[0][2]}/{counts[0][3]}; {counts[1][2]}/{counts[1][3]} | "
                  f"{len(x['iterations'])}/{len(y['iterations'])} | "
                  f"{float(x['iterations'][-1]['max_residual']['value'].text):.3e}/"
                  f"{float(y['iterations'][-1]['max_residual']['value'].text):.3e} | "
                  f"{distance:.3e} | {delta:+.6e} | {relative:.3e} | {outcome} |", flush=True)
        except CheckError as error:
            print(f"{case.name}: {error}", file=sys.stderr)
            failed = True
    return int(failed)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bin_dir", type=Path, help="directory with mahoqc-scf and mahoqc-integrals")
    args = parser.parse_args()
    try:
        with tempfile.TemporaryDirectory(prefix="mahoqc-scf-cross-type-") as temp:
            return measure(args.bin_dir.resolve(), Path(temp))
    except (CheckError, DocumentError, QuantityError, OSError, KeyError, ValueError) as error:
        print(f"check-scf-cross-type: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
