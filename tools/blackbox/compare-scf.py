#!/usr/bin/env python3
"""Compare the ten M3 SCF cases with PySCF's documented user interface.

Exit status: 0 agreement, 1 disagreement or unmatched branch, 2 tool error.
No PySCF basis library, source inspection, or CTest dependency.
"""

import argparse
from importlib import import_module
import json
import os
from pathlib import Path
import platform
import sys
import tempfile

TOOLS = Path(__file__).resolve().parents[1]
# Also support Python isolated mode (-I).
sys.path[:0] = [str(TOOLS), str(TOOLS / "blackbox")]
from boundary import finish, reason

ENERGY_LIMIT = 1e-8  # hartree; M3 plan
SPIN_LIMIT = 1e-8  # absolute; empirical for tightly converged UHF branches
BRANCH_LIMIT = 1e-7  # projector Frobenius distance, not an energy error bound
SETTINGS = ((1e-12, 1e-7), (1e-14, 1e-9))  # energy, gradient


def pyscf_solve(solver, molecule):
    previous = None
    energies = []
    for energy_tol, grad_tol in SETTINGS:
        mf = solver(molecule)
        mf.conv_tol, mf.conv_tol_grad = energy_tol, grad_tol
        mf.max_cycle = 200
        mf.init_guess = "1e"
        mf.direct_scf = False
        mf.chkfile = None
        energy = float(mf.kernel(dm0=previous))
        if not mf.converged:
            return None, None, energies + [energy]
        energies.append(energy)
        previous = mf.make_rdm1()
    return mf, previous, energies


def compare(bin_dir, work):
    import numpy as np
    import pyscf
    from pyscf import lib, scf
    from mahoqc_regression.scf_checks import (
        ROOT, array, occupations, projector_distances, run, spin_densities, successful_cases,
    )
    from mahoqc_regression.tree import Tree

    m2 = import_module("compare-integrals")
    lib.num_threads(1)
    tree = Tree(ROOT / "regressions")
    cases = successful_cases(tree)
    if len(cases) != 10:
        raise m2.ToolError(f"expected ten successful SCF cases, found {len(cases)}")
    print(f"PySCF {pyscf.__version__}, NumPy {np.__version__}, Python {platform.python_version()}")
    integrals = bin_dir / "mahoqc-integrals"
    calibration = {("spherical", l): m2.calibrate(integrals, "spherical", l, work) for l in (0, 1, 2)}
    print("Spherical AO calibration:", calibration, flush=True)
    rows = []
    for case in cases:
        native = run(tree, case, "binary64", bin_dir / "mahoqc-scf", work / "scf")
        integral_run = run(tree, case, "binary64", integrals, work / "integrals")
        output = json.loads(native.output_path.read_bytes())
        results = output["results"]
        atoms, geometry = m2.case_geometry(case.name, output, case.directory.parent)
        shells, basis_info = m2.shells_from_bse(output, atoms)
        m2.check_shells(shells, output)
        k, rank, alpha, beta = occupations(native.document["results"])
        system = output["input"]["system"]
        method = output["input"]["method"]["name"]
        basis = m2.nwchem_basis(atoms, shells)
        molecule = m2.pyscf_molecule(atoms, basis, False, system["charge"], system["multiplicity"])
        energy = results["energy"]["total"]["value"]

        def unmatched(reason, ds="—", dt="—"):
            return (f"| {case.name} | {energy:.15f} | — | — | — | — | "
                    f"{ds} | {dt} | — | — | {reason} |")

        print(f"{case.name}: {geometry['source']}, atoms in bohr {atoms}, charge {system['charge']}, "
              f"spin counts {alpha}/{beta}, AO/retained {k}/{rank}, "
              f"{basis_info['bse_name']} v{basis_info['bse_version']} SHA-256 {basis_info['pinned_sha256']}; "
              f"MahoQC revision {output['provenance']['source_revision']}", flush=True)
        record = results["basis"]
        if (not geometry["echo_matches"] or molecule.symmetry or molecule.cart
                or molecule.nao_nr() != k or tuple(molecule.nelec) != (alpha, beta)
                or not np.array_equal(molecule.atom_coords(unit="Bohr"), [p for _, p in atoms])
                or record != json.loads(integral_run.output_path.read_bytes())["results"]["basis"]
                or record["function_kinds"] != ["spherical"]
                or record["data"]["sha256"] != basis_info["pinned_sha256"]):
            rows.append(unmatched("inputs unmatched"))
            continue
        first = [s["first_spherical_function"] for s in record["shells"]]
        perm, signs = m2.signed_permutation(shells, "spherical", first, calibration)

        def mapped(matrix):
            return signs[:, None] * matrix[np.ix_(perm, perm)] * signs[None, :]

        native_arrays = integral_run.document["results"]["spherical"]
        overlap = array(native_arrays["overlap"], integral_run)
        kinetic = array(native_arrays["kinetic_energy"], integral_run)
        external_overlap = mapped(molecule.intor("int1e_ovlp"))
        ds = np.max(np.abs(overlap - external_overlap))
        dt = np.max(np.abs(kinetic - mapped(molecule.intor("int1e_kin"))))
        external_rank = np.count_nonzero(np.linalg.eigvalsh(external_overlap) >=
                                         output["thresholds"]["overlap_eigenvalue"])
        if (ds > m2.IDENTIFY_MATCH * np.max(np.abs(overlap))
                or dt > m2.IDENTIFY_MATCH * np.max(np.abs(kinetic))
                or rank != k or external_rank != rank):
            rows.append(unmatched("basis/rank unmatched", f"{ds:.2e}", f"{dt:.2e}"))
            continue
        solver = {"rhf": scf.RHF, "uhf": scf.UHF, "rohf": scf.ROHF}[method]
        mf, dm, energies = pyscf_solve(solver, molecule)
        if mf is None:
            rows.append(unmatched("PySCF not converged", f"{ds:.2e}", f"{dt:.2e}"))
            continue
        spins = np.stack([mapped(dm / 2)] * 2 if method == "rhf" else [mapped(p) for p in dm])
        distance = max(projector_distances(spin_densities(native), spins, overlap, oh="-oh-" in case.name))
        delta = energy - energies[-1]
        tightening = abs(energies[1] - energies[0])
        spin_columns = "— | —"
        spin_ok = True
        if method == "uhf":
            spin = float(mf.spin_square()[0])
            native_spin = results["spin_squared"]["value"]
            spin_delta = native_spin - spin
            spin_columns = f"{native_spin:.14f}/{spin:.14f} | {spin_delta:+.2e}"
            spin_ok = abs(spin_delta) <= SPIN_LIMIT
        if not np.isfinite([distance, delta, tightening, ds, dt]).all():
            raise m2.ToolError(f"{case.name}: nonfinite comparison")
        if distance > BRANCH_LIMIT:
            status = "branch unmatched"
        elif tightening > ENERGY_LIMIT / 100:
            status = "PySCF convergence sensitive"
        elif abs(delta) > ENERGY_LIMIT or not spin_ok:
            status = "disagree"
        else:
            status = "agree"
        rows.append(f"| {case.name} | {energy:.15f} | {energies[-1]:.15f} | {delta:+.2e} | "
                    f"{tightening:.2e} | {distance:.2e} | {ds:.2e} | {dt:.2e} | {spin_columns} | {status} |")
    print("\n| Case | MahoQC E | PySCF E | ΔE | PySCF tightening | Projector distance | "
          "Max ΔS | Max ΔT | S² MahoQC/PySCF | ΔS² | Result |")
    print("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |")
    print("\n".join(rows))
    return int(any(not line.endswith("| agree |") for line in rows))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bin_dir", type=Path, help="directory with mahoqc-scf and mahoqc-integrals")
    args = parser.parse_args()
    # Set before importing NumPy/PySCF or starting M2 calibration children.
    from mahoqc_regression.tree import REMOVED_VARIABLES, THREAD_VARIABLES
    for variable in THREAD_VARIABLES:
        os.environ[variable] = "1"
    for variable in REMOVED_VARIABLES:
        os.environ.pop(variable, None)
    try:
        with tempfile.TemporaryDirectory(prefix="mahoqc-compare-scf-") as temp:
            return compare(args.bin_dir.resolve(), Path(temp))
    except Exception as error:
        print(f"compare-scf: {reason(error)}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    finish("compare-scf", main)
