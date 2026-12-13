#!/usr/bin/env python3
"""Measure SCF-05 defaults in serial, against same-method MPFR-512 runs.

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


def request(folder, molecule, basis, scalar, bits, method="rhf"):
    folder.mkdir(parents=True, exist_ok=True)
    if method == "rhf":
        shutil.copyfile(GEOMETRIES / f"{molecule}.xyz", folder / "molecule.xyz")
        geometry = {"file": "molecule.xyz"}
    else:
        atoms = [{"element": {"h": "H", "li": "Li", "oh": "O"}[molecule], "position": [0, 0, 0]}]
        if molecule == "oh":
            atoms.append({"element": "H", "position": [0, 0, "1.85"]})
        geometry = {"unit": "bohr", "atoms": atoms}
    numerics = {"scalar_type": scalar, "threads": 1}
    if bits is not None:
        numerics["precision_bits"] = bits
    return {
        "schema": {"name": "mahoqc-input", "version": 2},
        "system": {"geometry": geometry, "charge": 0, "multiplicity": 1 if method == "rhf" else 2},
        "symmetry": {"enabled": False},
        "basis": {"name": basis}, "method": {"name": method}, "numerics": numerics,
    }


def density(path, block="total"):
    doc = load_file(path)
    quantity = read_quantity(doc["results"]["densities"][block], "density", path.parent)
    return [Decimal(v.numerator) / Decimal(v.denominator) for v in quantity.values]


def projector_distance(p, reference, overlap, k, occupation=2):
    # Frobenius norm of S^(1/2) (P-P_ref) S^(1/2) / 2, evaluated
    # as tr((delta P S)^2) / 4 to avoid another eigendecomposition.
    delta = [a-b for a, b in zip(p, reference)]
    ds = [sum(delta[i+k*l] * overlap[l+k*j] for l in range(k))
          for j in range(k) for i in range(k)]
    return sum(ds[i+k*j] * ds[j+k*i] for j in range(k) for i in range(k)).sqrt() / occupation


def align_oh_azimuth(densities, k):
    # The real spherical O p shell has transverse m=-1,+1 at AO 2,4.
    # Align each run's occupied beta transverse line to the first axis,
    # using the same rotation on both spins. Do not discard any entries.
    a, b = 2, 4
    beta = densities["beta"]
    pivot = max((a, b), key=lambda i: beta[i+k*i])
    x, y = beta[a+k*pivot], beta[b+k*pivot]
    norm = (x*x+y*y).sqrt()
    assert norm > 0
    x, y = x/norm, y/norm
    trans = [[(i, 1)] for i in range(k)]
    trans[a], trans[b] = [(a, x), (b, y)], [(a, -y), (b, x)]
    return {block: [sum(u*v*p[l+k*m] for l, u in trans[i] for m, v in trans[j])
                    for j in range(k) for i in range(k)] for block, p in densities.items()}


def fmt(x):
    return f"{x:.6E}" if x else "0"


def measure(program, directory, reuse, method):
    molecules = ("h2", "water") if method == "rhf" else ("h", "li", "oh")
    bases = ("sto-3g", "6-31g", "cc-pvdz") if method == "rhf" else ("sto-3g",)
    extra = " OH azimuth-aligned distance |" if method != "rhf" else ""
    print("| Case | Type | Rank | Iterations | Last change | Residual | Energy minus MPFR-512 | Projector distance |" + extra)
    print("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |" + (" ---: |" if extra else ""), flush=True)
    for molecule in molecules:
        for basis in bases:
            case = f"{molecule} {basis}"
            paths = {}
            for scalar, bits in TYPES:
                tag = scalar if bits is None else f"{scalar}-{bits}"
                folder = directory / f"{molecule}-{basis}" / tag
                doc = request(folder, molecule, basis, scalar, bits, method)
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
            s_doc = request(s_folder, molecule, basis, "binary64", None, method)
            s_doc["output"] = {"inline_limit": k**4}
            s_path = run(program.with_name("mahoqc-integrals"), s_folder, "input.json", "result.json", s_doc, reuse)
            overlap = list(map(Decimal, load(s_path)["results"]["spherical"]["overlap"]["values"]))
            blocks = ("total",) if method == "rhf" else ("alpha", "beta")
            p_ref = {block: density(ref_path, block) for block in blocks}
            for tag, path in paths.items():
                results = load(path)["results"]
                rows = results["iterations"]
                rank = results["orthogonalization"]["retained_count"]
                assert results["electron_counts"] == reference["electron_counts"]
                assert rank == reference["orthogonalization"]["retained_count"]
                change = Decimal(rows[-1]["energy_change"]["value"])
                residual = Decimal(rows[-1]["max_residual"]["value"])
                energy = Decimal(results["energy"]["total"]["value"])
                p = {block: density(path, block) for block in blocks}
                distance = max(projector_distance(p[block], p_ref[block], overlap, k,
                                                  2 if method == "rhf" else 1) for block in blocks)
                aligned_column = ""
                if molecule == "oh":
                    aligned, aligned_ref = align_oh_azimuth(p, k), align_oh_azimuth(p_ref, k)
                    aligned_distance = max(projector_distance(aligned[block], aligned_ref[block], overlap, k, 1)
                                           for block in blocks)
                    aligned_column = f" {fmt(aligned_distance)} |"
                elif extra:
                    aligned_column = " — |"
                print(f"| {case} | {tag} | {rank} | {len(rows)} | {fmt(change)} | "
                      f"{fmt(residual)} | {fmt(energy-e_ref)} | {fmt(distance)} |" + aligned_column, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("program", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--reuse", action="store_true", help="summarize existing results where available")
    parser.add_argument("--method", choices=("rhf", "uhf", "rohf"), default="rhf")
    args = parser.parse_args()
    with localcontext() as context:
        context.prec = 200
        measure(args.program.resolve(), args.directory.resolve(), args.reuse, args.method)


if __name__ == "__main__":
    main()
