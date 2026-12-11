#!/usr/bin/env python3
"""Measure SCF-05 defaults in serial, against an MPFR-512 RHF run.

Run with nice -n 19. This driver starts one executable at a time and
requires convergence with the defaults. A common M2 overlap is used to
compare occupied subspaces, not columns or
orbital signs. The reference runs here are not independent energy oracles.
"""

import argparse
from decimal import Decimal, localcontext
import json
from pathlib import Path
import shutil
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mahoqc_regression.jsontext import load_file
from mahoqc_regression.quantities import read_quantity


TYPES = [("binary32", None), ("binary64", None), ("binary128", None),
         ("mpfr", 256), ("mpfr", 512)]
GEOMETRIES = Path(__file__).resolve().parents[2] / "regressions" / "molecules"


def run(program, folder, input_name, output_name, document, reuse):
    path = folder / output_name
    if not reuse or not path.is_file():
        (folder / input_name).write_text(json.dumps(document), encoding="utf-8")
        with path.open("w", encoding="utf-8") as stream:
            subprocess.run([program, input_name], cwd=folder, stdout=stream, check=False)
    return path


def load(path):
    with path.open(encoding="utf-8") as stream:
        return json.load(stream, parse_float=Decimal)


def request(folder, molecule, basis, scalar, bits):
    folder.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(GEOMETRIES / f"{molecule}.xyz", folder / "molecule.xyz")
    numerics = {"scalar_type": scalar, "threads": 1}
    if bits is not None:
        numerics["precision_bits"] = bits
    return {
        "schema": {"name": "mahoqc-input", "version": 1},
        "system": {"geometry": {"file": "molecule.xyz"}, "charge": 0, "multiplicity": 1},
        "basis": {"name": basis}, "method": {"name": "rhf"}, "numerics": numerics,
    }


def density(path):
    doc = load_file(path)
    quantity = read_quantity(doc["results"]["densities"]["total"], "density", path.parent)
    return [Decimal(v.numerator) / Decimal(v.denominator) for v in quantity.values]


def projector_distance(p, reference, overlap, k):
    # Frobenius norm of S^(1/2) (P-P_ref) S^(1/2) / 2, evaluated
    # as tr((delta P S)^2) / 4 to avoid another eigendecomposition.
    delta = [a-b for a, b in zip(p, reference)]
    ds = [sum(delta[i+k*l] * overlap[l+k*j] for l in range(k))
          for j in range(k) for i in range(k)]
    return sum(ds[i+k*j] * ds[j+k*i] for j in range(k) for i in range(k)).sqrt() / 2


def fmt(x):
    return f"{x:.6E}" if x else "0"


def measure(program, directory, reuse):
    print("| Case | Type | Rank | Iterations | Last change | Residual | Energy minus MPFR-512 | Projector distance |")
    print("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |", flush=True)
    for molecule in ("h2", "water"):
        for basis in ("sto-3g", "6-31g", "cc-pvdz"):
            case = f"{molecule} {basis}"
            paths = {}
            for scalar, bits in TYPES:
                tag = scalar if bits is None else f"{scalar}-{bits}"
                folder = directory / f"{molecule}-{basis}" / tag
                doc = request(folder, molecule, basis, scalar, bits)
                path = run(program, folder, "input.json", "result.json", doc, reuse)
                data = load(path)
                if data["status"] != "success":
                    raise RuntimeError(f"{case}, {tag}: {data['error']}")
                paths[tag] = path
            ref_path = paths["mpfr-512"]
            reference = load(ref_path)["results"]
            e_ref = Decimal(reference["energy"]["total"]["value"])
            k = reference["orthogonalization"]["ao_count"]
            s_folder = directory / f"{molecule}-{basis}" / "overlap"
            s_doc = request(s_folder, molecule, basis, "binary64", None)
            s_doc["output"] = {"inline_limit": k**4}
            s_path = run(program.with_name("mahoqc-integrals"), s_folder, "input.json", "result.json", s_doc, reuse)
            overlap = list(map(Decimal, load(s_path)["results"]["spherical"]["overlap"]["values"]))
            p_ref = density(ref_path)
            for tag, path in paths.items():
                results = load(path)["results"]
                rows = results["iterations"]
                rank = results["orthogonalization"]["retained_count"]
                assert results["electron_counts"] == reference["electron_counts"]
                assert rank == reference["orthogonalization"]["retained_count"]
                change = Decimal(rows[-1]["energy_change"]["value"])
                residual = Decimal(rows[-1]["max_residual"]["value"])
                energy = Decimal(results["energy"]["total"]["value"])
                distance = projector_distance(density(path), p_ref, overlap, k)
                print(f"| {case} | {tag} | {rank} | {len(rows)} | {fmt(change)} | "
                      f"{fmt(residual)} | {fmt(energy-e_ref)} | {fmt(distance)} |", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("program", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--reuse", action="store_true", help="summarize existing results where available")
    args = parser.parse_args()
    with localcontext() as context:
        context.prec = 200
        measure(args.program.resolve(), args.directory.resolve(), args.reuse)


if __name__ == "__main__":
    main()
