"""mahoqc-optimize (M5 part C): Hartree-Fock geometry optimizations of small
molecules to the documented thresholds, independent checks of the final
points, symmetry, invariance, the output contract, restart and the error
paths (docs/verification/gradients.md, "C. Optimization" and the
implementation record of part C).

Usage: test_mahoqc_optimize.py OPTIMIZE GRADIENT SCF KIND BITS MODE
MODE is one of: small, water, open-shell, ammonia, contract.

Independent checks of a converged point (none uses the optimizer):
  - mahoqc-scf-gradient (verified in part B) at the final geometry, symmetry
    disabled: its gradient agrees with final_gradient within the gradient
    tolerance of part B, and its largest component is within max_force plus
    that tolerance (at a symmetric stationary point the raw gradient is
    orthogonal to the rigid motions and symmetric, so it equals its
    projection to rounding);
  - H2: the bond length against the root of the derivative of the paired
    oracle energy (tools/reference/optimization-test-values.py), within
    2 max_force / E'' plus the gradient tolerance over E'';
  - water (binary64): the derivative of mahoqc-scf energies along the
    symmetric stretch (fourth-order difference, h = 2^-10 bohr) against the
    final gradient along it;
  - minima reached from different starts (symmetric and distorted, symmetry on
    and off, rotated) agree in energy and internal coordinates within the
    bounds implied by the force thresholds.
"""

import argparse
from copy import deepcopy
from decimal import Decimal as D, getcontext
import json
import math
from pathlib import Path
import subprocess
import tempfile

getcontext().prec = 120
HERE = Path(__file__).resolve().parent
REFERENCES = json.loads((HERE / "optimization-references.json").read_text(encoding="utf-8"))

# The gradient tolerance of part B (calibrated in its implementation record):
# 4 times the orbital-gradient threshold plus 64 e max(1, g_scale).
RESIDUAL_FACTOR = 4
ROUNDING_FACTOR = 64

ROOT3_875 = "1.51554445662276763183651554881763832107495459708408304954883110702044138979520003244600292"

# Starting geometries (bohr), constructed for these tests.
GEOMETRIES = {
    # C2v water in the yz plane.
    "water": [("O", ["0", "0", "0.25"]), ("H", ["0", "1.5", "-0.875"]), ("H", ["0", "-1.5", "-0.875"])],
    # Planar water without the C2 axis (Cs): unequal O-H lengths.
    "water-distorted": [("O", ["0", "0.0625", "0.25"]), ("H", ["0", "1.5", "-0.875"]),
                        ("H", ["0", "-1.375", "-0.9375"])],
    # OH with the axis off the coordinate axes.
    "oh": [("O", ["0.125", "0.25", "0"]), ("H", ["1.25", "1.3125", "0.375"])],
    # C3v ammonia: hydrogens at 120 degrees about the z axis.
    "ammonia": [("N", ["0", "0", "0.25"]), ("H", ["1.75", "0", "-0.5"]),
                ("H", ["-0.875", ROOT3_875, "-0.5"]), ("H", ["-0.875", "-" + ROOT3_875, "-0.5"])],
    # Ammonia without symmetry (C1).
    "ammonia-distorted": [("N", ["0.0625", "-0.03125", "0.25"]), ("H", ["1.8125", "0.125", "-0.5"]),
                          ("H", ["-0.9375", "1.5", "-0.4375"]), ("H", ["-0.875", "-1.625", "-0.5625"])],
    "h2": [("H", ["0", "0", "-0.875"]), ("H", ["0", "0", "0.875"])],
    "li": [("Li", ["0.5", "-0.25", "0.125"])],
}


def spacing(bits):
    return D(2) ** (1 - bits)


def request(geometry, kind, bits, method="rhf", multiplicity=1, symmetry=True, prefix="run", **sections):
    atoms = [{"element": e, "position": list(p)} for e, p in GEOMETRIES[geometry]] \
        if isinstance(geometry, str) else geometry
    numerics = {"scalar_type": kind, "threads": 1}
    if kind == "mpfr":
        numerics["precision_bits"] = bits
    doc = {
        "schema": {"name": "mahoqc-input", "version": 2},
        "system": {"geometry": {"unit": "bohr", "atoms": atoms}, "charge": 0, "multiplicity": multiplicity},
        "basis": {"name": "sto-3g"},
        "method": {"name": method},
        "numerics": numerics,
        "output": {"directory": ".", "prefix": prefix},
    }
    if not symmetry:
        doc["symmetry"] = {"enabled": False}
    doc.update(sections)
    return doc


def run(program, folder, name, doc, error=None):
    path = Path(folder) / f"{name}.json"
    path.write_text(json.dumps(doc), encoding="utf-8")
    process = subprocess.run([str(program), str(path)], capture_output=True, text=True, check=False)
    output = json.loads(process.stdout, parse_float=str)
    assert output["schema"] == {"name": "mahoqc-output", "version": 3}
    if error is None:
        assert process.returncode == 0 and output["status"] == "success", (name, output.get("error"))
        assert not process.stderr, process.stderr
    else:
        assert process.returncode == 1 and output["status"] == "error", (name, output)
        assert (output["error"]["kind"], output["error"]["location"]) == error, (name, output["error"])
        assert "results" not in output
    return output


def values(quantity):
    return [D(x) for x in quantity["values"]]


def positions(geometry):
    return [[D(x) for x in atom["position"]] for atom in geometry["atoms"]]


def distance(p, i, j):
    return math.sqrt(sum((p[i][k] - p[j][k]) ** 2 for k in range(3)))


def angle(p, i, j, k):
    u = [p[i][c] - p[j][c] for c in range(3)]
    v = [p[k][c] - p[j][c] for c in range(3)]
    dot = sum(a * b for a, b in zip(u, v))
    return math.acos(float(dot) / (distance(p, i, j) * distance(p, k, j)))


def gradient_tolerance(output, bits):
    return RESIDUAL_FACTOR * D(output["thresholds"]["orbital_gradient"]) + ROUNDING_FACTOR * spacing(bits) * D(10)


def check_converged(name, output, bits, log):
    """The measures of the last row satisfy OPT-EQ-006; rows are consistent."""
    results = output["results"]
    t = output["thresholds"]
    rows = results["iterations"]
    last = rows[-1]
    assert last["accepted"], name
    for key in ("max_force", "rms_force", "max_displacement", "rms_displacement"):
        assert D(last[key]["value"]) <= D(t[key]), (name, key, last[key], t[key])
    assert [r["iteration"] for r in rows] == list(range(1, len(rows) + 1))
    assert rows[0]["energy_change"] is None and rows[0]["ratio"] is None and rows[0]["branch_overlap"] is None
    assert rows[0]["hessian_update"] == "none" and rows[0]["accepted"]
    for r in rows[1:]:
        assert r["hessian_update"] in ("bfgs", "skipped")
        assert D(r["branch_overlap"]["value"]) >= 1 / D(2).sqrt(), (name, r["branch_overlap"])
    accepted = sum(r["accepted"] for r in rows)
    assert results["trajectory"]["shape"] == [3, len(results["final_geometry"]["atoms"]), accepted]
    energies = [D(r["energy"]["value"]) for r in rows if r["accepted"]]
    assert D(results["final_energy"]["total"]["value"]) == energies[-1]
    log.append(f"{name}: {len(rows)} evaluations ({accepted} accepted), final energy "
               f"{results['final_energy']['total']['value']}, max_force {last['max_force']['value']}, "
               f"max_displacement {last['max_displacement']['value']}")


def independent_gradient(programs, folder, name, output, kind, bits, method, multiplicity, log):
    """mahoqc-scf-gradient at the final geometry (symmetry disabled)."""
    atoms = [{"element": a["element"], "position": a["position"]}
             for a in output["results"]["final_geometry"]["atoms"]]
    doc = request(atoms, kind, bits, method=method, multiplicity=multiplicity, symmetry=False, prefix=name + "-check")
    check = run(programs["gradient"], folder, name + "-check", doc)
    g = values(check["results"]["gradient"])
    final = values(output["results"]["final_gradient"])
    tolerance = gradient_tolerance(check, bits)
    worst = max(abs(a - b) for a, b in zip(g, final))
    assert worst <= tolerance, (name, worst, tolerance)
    largest = max(abs(x) for x in g)
    assert largest <= D(output["thresholds"]["max_force"]) + tolerance, (name, largest)
    log.append(f"{name}: independent gradient: max |g - final_gradient| {worst:.3e} (tolerance {tolerance:.3e}), "
               f"max |g| {largest:.3e}")
    return check


def check_symmetric(name, output, bits):
    """Symmetric runs keep the working group: every defect within the cap of
    the gate, the final geometry invariant under the kept operations."""
    results = output["results"]
    symmetry = results["symmetry"]
    assert symmetry["kept_group"] == symmetry["working_group"], name
    cap = D(output["thresholds"]["max_force"]) / 4
    for row in results["iterations"]:
        assert row["symmetry_defect"] is not None and D(row["symmetry_defect"]["value"]) <= cap, (name, row)
    working = symmetry["working"]
    if "operations" in working:
        center = [D(x) for x in symmetry["center"]["values"]]
        p = positions(results["final_geometry"])
        scale = max(D(1), max(abs(x) for r in p for x in r))
        for op in working["operations"]:
            q = [D(x) for x in op["matrix"]["values"]]  # columns
            for a, image in enumerate(op["permutation"]):
                d = [p[a][k] - center[k] for k in range(3)]
                moved = [sum(q[c * 3 + r] * d[c] for c in range(3)) + center[r] for r in range(3)]
                assert max(abs(moved[r] - p[image][r]) for r in range(3)) <= 256 * spacing(bits) * scale, (name, op)


def check_same_minimum(name, a, b, pairs, angles, curvature=D("0.1")):
    """Two optimizations reach the same minimum: energies within the energy
    excess of the force thresholds, internal coordinates within their bound."""
    t = a["thresholds"]
    force = D(t["max_force"])
    ea, eb = (D(x["results"]["final_energy"]["total"]["value"]) for x in (a, b))
    atoms = len(a["results"]["final_geometry"]["atoms"])
    # |E - E*| <= g^2 / (2 k) for each of 3 N components, both runs.
    assert abs(ea - eb) <= 3 * atoms * force * force / curvature + 64 * spacing(precision(a)) * abs(ea), (name, ea, eb)
    pa, pb = positions(a["results"]["final_geometry"]), positions(b["results"]["final_geometry"])
    bound = 2 * math.sqrt(3 * atoms) * float(force / curvature)
    for i, j in pairs:
        assert abs(distance(pa, i, j) - distance(pb, i, j)) <= bound + 1e-14, (name, i, j)
    for i, j, k in angles:
        assert abs(angle(pa, i, j, k) - angle(pb, i, j, k)) <= 4 * bound + 1e-12, (name, i, j, k)


def precision(output):
    record = output["provenance"]["scalar_type"]
    return int(record["precision_bits"])


def mode_small(programs, folder, kind, bits, log):
    reference = REFERENCES["h2_sto3g"]
    target, curvature = D(reference["bond_length"]), D(reference["curvature"])
    for symmetry in (True, False):
        name = f"h2-{'on' if symmetry else 'off'}"
        output = run(programs["optimize"], folder, name, request("h2", kind, bits, symmetry=symmetry, prefix=name))
        check_converged(name, output, bits, log)
        check = independent_gradient(programs, folder, name, output, kind, bits, "rhf", 1, log)
        p = positions(output["results"]["final_geometry"])
        r = D(sum((p[0][k] - p[1][k]) ** 2 for k in range(3))).sqrt()
        # The gradient on an atom is dE/dR: |R - R*| <= (|dE/dR| + noise) / E''
        # with the curvature E'' of the oracle, doubled for the anharmonicity.
        limit = 2 * (D(output["thresholds"]["max_force"]) + gradient_tolerance(check, bits)) / curvature
        assert abs(r - target) <= limit, (name, r, target, limit)
        log.append(f"{name}: |R - R*| {abs(r - target):.3e} bohr (limit {limit:.3e}; R* from the paired oracle)")
        if symmetry:
            check_symmetric(name, output, bits)
            assert output["results"]["symmetry"]["kept_group"] == "Dinfh"
        else:
            assert output["results"]["symmetry"]["kept_group"] is None
            assert all(row["symmetry_defect"] is None for row in output["results"]["iterations"])
    # A single nucleus: one evaluation, converged at iteration 1, zero measures.
    output = run(programs["optimize"], folder, "li", request("li", kind, bits, method="uhf", multiplicity=2, prefix="li"))
    rows = output["results"]["iterations"]
    assert len(rows) == 1 and rows[0]["accepted"]
    assert all(D(rows[0][k]["value"]) == 0 for k in ("max_force", "rms_force", "max_displacement", "rms_displacement"))
    assert output["results"]["trajectory"]["shape"] == [3, 1, 1]
    # Symmetry is enabled (group O(3)), but the search space is empty: no
    # symmetric-optimization warning (design C8).
    assert not any(w.startswith("Symmetric optimization") for w in output["warnings"]), output["warnings"]
    log.append("li: single atom converged at iteration 1")


def mode_water(programs, folder, kind, bits, log):
    on = run(programs["optimize"], folder, "water", request("water", kind, bits, prefix="water"))
    check_converged("water", on, bits, log)
    check_symmetric("water", on, bits)
    assert on["results"]["symmetry"]["kept_group"] == "C2v"
    assert on["results"]["symmetry"]["larger_group_detected"] is None
    assert any(w.startswith("Symmetric optimization") for w in on["warnings"]), on["warnings"]
    independent_gradient(programs, folder, "water", on, kind, bits, "rhf", 1, log)
    # Distorted planar water with symmetry: the run keeps Cs and reaches the
    # C2v minimum, which detection reports as a larger group. The converged
    # point is C2v only within the displacement thresholds (about e^(1/2)
    # bohr), above the default detection tolerance (of order e^(3/4)), so the
    # detection distance is raised by input above the former and below the
    # asymmetry of the start (0.0625 bohr).
    doc = request("water-distorted", kind, bits, prefix="water-distorted")
    doc["numerics"]["thresholds"] = {"symmetry_distance": "0.005" if kind == "binary32" else "1e-4"}
    distorted = run(programs["optimize"], folder, "water-distorted", doc)
    check_converged("water-distorted", distorted, bits, log)
    check_symmetric("water-distorted", distorted, bits)
    assert distorted["results"]["symmetry"]["kept_group"] == "Cs"
    assert distorted["results"]["symmetry"]["larger_group_detected"] == "C2v", distorted["results"]["symmetry"]
    assert any(w.startswith("Larger point group C2v detected") for w in distorted["warnings"])
    check_same_minimum("water-distorted", on, distorted, [(0, 1), (0, 2), (1, 2)], [(1, 0, 2)])
    # A rigid rotation (3-4-5 about x) and translation of the start, symmetry
    # disabled: the same internal geometry.
    rotated = []
    for element, (x, y, z) in GEOMETRIES["water"]:
        y, z = D(y), D(z)
        rotated.append({"element": element, "position": [str(D(x) + D("0.5")), str((3 * y - 4 * z) / 5 - 1),
                                                         str((4 * y + 3 * z) / 5 + D("0.25"))]})
    off = run(programs["optimize"], folder, "water-rotated-off", request(rotated, kind, bits, symmetry=False,
                                                                           prefix="water-rotated-off"))
    check_converged("water-rotated-off", off, bits, log)
    check_same_minimum("water-rotated-off", on, off, [(0, 1), (0, 2), (1, 2)], [(1, 0, 2)])
    if kind == "binary64":
        # Energy differences of mahoqc-scf along the symmetric stretch at the
        # final geometry: the derivative against the final gradient along it.
        p = positions(on["results"]["final_geometry"])
        direction = [[D(0), D(0), D(0)], [D(0), p[1][1] - p[0][1], p[1][2] - p[0][2]],
                     [D(0), p[2][1] - p[0][1], p[2][2] - p[0][2]]]
        norm = D(sum(c * c for row in direction for c in row)).sqrt()
        direction = [[c / norm for c in row] for row in direction]
        h = D(2) ** -10
        energies = {}
        for n in (-2, -1, 1, 2):
            atoms = [{"element": a["element"], "position": [str(p[i][k] + n * h * direction[i][k]) for k in range(3)]}
                     for i, a in enumerate(on["results"]["final_geometry"]["atoms"])]
            doc = request(atoms, kind, bits, symmetry=False, prefix=f"stretch{n}")
            energies[n] = D(run(programs["scf"], folder, f"stretch{n}", doc)["results"]["energy"]["total"]["value"])
        derivative = (8 * (energies[1] - energies[-1]) - (energies[2] - energies[-2])) / (12 * h)
        g = values(on["results"]["final_gradient"])
        along = sum(g[3 * i + k] * direction[i][k] for i in range(3) for k in range(3))
        # Energy noise 10 e |E| per energy (calibration of c_E) over 12 h / 18,
        # truncation h^4 f^(5) / 30 with |f^(5)| below 10.
        limit = 18 * 10 * spacing(bits) * D(75) / (12 * h) + h ** 4 * 10 / 30 + gradient_tolerance(on, bits)
        assert abs(derivative - along) <= limit, (derivative, along, limit)
        assert abs(derivative) <= 3 * D(on["thresholds"]["max_force"]) + limit
        log.append(f"water: energy-difference derivative along the stretch {derivative:.3e}, gradient {along:.3e}")


def mode_open_shell(programs, folder, kind, bits, log):
    results = {}
    for method in ("uhf", "rohf"):
        name = f"oh-{method}"
        output = run(programs["optimize"], folder, name, request("oh", kind, bits, method=method, multiplicity=2,
                                                                 prefix=name))
        check_converged(name, output, bits, log)
        check_symmetric(name, output, bits)
        independent_gradient(programs, folder, name, output, kind, bits, method, 2, log)
        results[method] = output
    off = run(programs["optimize"], folder, "oh-uhf-off", request("oh", kind, bits, method="uhf", multiplicity=2,
                                                                  symmetry=False, prefix="oh-uhf-off"))
    check_converged("oh-uhf-off", off, bits, log)
    check_same_minimum("oh-uhf-off", results["uhf"], off, [(0, 1)], [])


def mode_ammonia(programs, folder, kind, bits, log):
    on = run(programs["optimize"], folder, "ammonia", request("ammonia", kind, bits, prefix="ammonia"))
    check_converged("ammonia", on, bits, log)
    check_symmetric("ammonia", on, bits)
    assert on["results"]["symmetry"]["kept_group"] == "C3v"
    independent_gradient(programs, folder, "ammonia", on, kind, bits, "rhf", 1, log)
    off = run(programs["optimize"], folder, "ammonia-off", request("ammonia-distorted", kind, bits, symmetry=False,
                                                                   prefix="ammonia-off"))
    check_converged("ammonia-off", off, bits, log)
    independent_gradient(programs, folder, "ammonia-off", off, kind, bits, "rhf", 1, log)
    check_same_minimum("ammonia", on, off, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)],
                       [(1, 0, 2), (1, 0, 3), (2, 0, 3)])


def mode_contract(programs, folder, kind, bits, log):
    output = run(programs["optimize"], folder, "h2", request("h2", kind, bits, prefix="h2"))
    results = output["results"]
    assert list(results) == ["iterations", "final_geometry", "final_energy", "final_gradient", "symmetry",
                             "final_scf", "trajectory"], list(results)
    row_keys = ["iteration", "energy", "energy_change", "max_force", "rms_force", "max_displacement",
                "rms_displacement", "trust_radius", "ratio", "accepted", "hessian_update", "scf_iterations",
                "symmetry_defect", "branch_overlap"]
    for row in results["iterations"]:
        assert list(row) == row_keys
    row = results["iterations"][-1]
    assert row["energy"]["unit"] == "hartree" and row["max_force"]["unit"] == "hartree_per_bohr"
    assert row["max_displacement"]["unit"] == "bohr" and row["trust_radius"]["unit"] == "bohr"
    assert row["ratio"] is None or row["ratio"]["unit"] == "dimensionless"
    assert results["final_geometry"]["unit"] == "bohr"
    assert list(results["final_energy"]) == ["total", "one_electron", "two_electron", "nuclear_repulsion"]
    assert results["final_gradient"]["shape"] == [3, 2] and results["final_gradient"]["unit"] == "hartree_per_bohr"
    assert list(results["final_scf"]) == ["energy", "orbitals", "densities", "electron_counts", "iterations",
                                          "orthogonalization", "basis"], list(results["final_scf"])
    assert results["final_scf"]["orbitals"]["spatial"]["coefficients"]["file"].startswith("h2.coefficients_spatial")
    assert results["final_scf"]["energy"] == results["final_energy"]
    symmetry = results["symmetry"]
    assert list(symmetry)[-2:] == ["kept_group", "larger_group_detected"]
    trajectory = results["trajectory"]
    assert trajectory["unit"] == "bohr" and "file" in trajectory
    assert (Path(folder) / trajectory["file"]).exists()
    thresholds = output["thresholds"]
    assert list(thresholds) == ["overlap_eigenvalue", "energy_change", "orbital_gradient", "symmetry_distance",
                                "symmetry_arithmetic", "max_force", "rms_force", "max_displacement",
                                "rms_displacement", "gradient_symmetry", "energy_resolution"], list(thresholds)
    e = spacing(bits)
    root = e.sqrt()
    for key, factor in (("max_force", 16), ("rms_force", 8), ("max_displacement", 64), ("rms_displacement", 32)):
        # e^(1/2) is evaluated as exp(log(e) / 2), as the M3 thresholds.
        assert abs(D(thresholds[key]) - factor * root) <= 64 * e * factor * root, (key, thresholds[key])
    # C18 (owner decision 2026-12-14): 16 e max(1, |E_1| + |E_2| + E_nuc) of the final evaluation;
    # the sum in Real (2 e S) and the decimal round trip of the components (e S) give 48 e^2 S.
    parts = {key: D(results["final_energy"][key]["value"]) for key in ("one_electron", "two_electron", "nuclear_repulsion")}
    scale = abs(parts["one_electron"]) + abs(parts["two_electron"]) + parts["nuclear_repulsion"]
    assert abs(D(thresholds["energy_resolution"]) - 16 * e * max(D(1), scale)) <= 64 * e * e * scale
    echo = output["input"]
    optimization = echo["optimization"]
    assert list(optimization) == ["max_iterations", "initial_trust_radius", "max_trust_radius",
                                  "initial_hessian_scale"]
    assert optimization["max_iterations"] == 100
    assert optimization["initial_trust_radius"]["unit"] == "bohr"
    assert abs(D(optimization["initial_trust_radius"]["value"]) - D("0.3")) <= e
    assert optimization["initial_hessian_scale"]["unit"] == "hartree_per_bohr_squared"
    assert list(echo["numerics"]["thresholds"]) == ["overlap_eigenvalue", "energy_change", "orbital_gradient",
                                                    "max_force", "rms_force", "max_displacement",
                                                    "rms_displacement"]
    assert output["provenance"]["program"] == "mahoqc-optimize"
    # User settings: echoed as given, an angstrom radius converted.
    custom = request("h2", kind, bits, prefix="custom",
                     optimization={"max_iterations": 50, "initial_trust_radius": {"value": "0.1", "unit": "angstrom"},
                                   "max_trust_radius": {"value": "0.5", "unit": "bohr"},
                                   "initial_hessian_scale": {"value": "1", "unit": "hartree_per_bohr_squared"}})
    custom["numerics"]["thresholds"] = {"max_force": thresholds["max_force"]}
    out = run(programs["optimize"], folder, "custom", custom)
    assert out["input"]["optimization"] == custom["optimization"]
    first = out["results"]["iterations"][0]
    assert abs(D(first["trust_radius"]["value"]) - D("0.1") / D("0.529177210544")) <= D("1e-6")
    # Loose thresholds: row 1 converges without a step, but H2 has a stretch.
    loose = request("h2", kind, bits, prefix="loose")
    loose["numerics"]["thresholds"] = {"max_force": "1", "rms_force": "1", "max_displacement": "1",
                                       "rms_displacement": "1"}
    out = run(programs["optimize"], folder, "loose", loose)
    assert len(out["results"]["iterations"]) == 1, out["results"]["iterations"]
    assert list(out["results"]) == list(results), list(out["results"])
    assert out["warnings"] == [
        "Symmetric optimization: the result is a stationary point within the symmetric subspace; "
        "check its minimum character with frequencies",
        "Constrained SCF excludes spatially broken branches; stability was not tested",
    ], out["warnings"]
    # Restart of the first evaluation from a mahoqc-scf document at the same geometry.
    scf_doc = request("h2", kind, bits, prefix="source")
    run(programs["scf"], folder, "source", scf_doc)
    restarted = request("h2", kind, bits, prefix="restarted")
    restarted["method"]["guess"] = {"kind": "restart", "file": "source.json.out"}
    source_output = subprocess.run([str(programs["scf"]), str(Path(folder) / "source.json")], capture_output=True,
                                   text=True, check=True).stdout
    (Path(folder) / "source.json.out").write_text(source_output, encoding="utf-8")
    out = run(programs["optimize"], folder, "restarted", restarted)
    assert out["input"]["method"]["guess"]["kind"] == "restart"
    assert out["results"]["iterations"][0]["scf_iterations"] <= output["results"]["iterations"][0]["scf_iterations"]
    # An output of mahoqc-optimize is not a restart source.
    optimize_output = subprocess.run([str(programs["optimize"]), str(Path(folder) / "h2.json")], capture_output=True,
                                     text=True, check=True).stdout
    (Path(folder) / "h2.json.out").write_text(optimize_output, encoding="utf-8")
    refused = request("h2", kind, bits, prefix="refused")
    refused["method"]["guess"] = {"kind": "restart", "file": "h2.json.out"}
    run(programs["optimize"], folder, "refused", refused, error=("invalid_input", "method.guess.file"))
    if kind != "binary64":
        return
    # Errors (binary64).
    bad = lambda **s: request("h2", kind, bits, prefix="bad", **s)  # noqa: E731
    run(programs["optimize"], folder, "e1", bad(optimization={"max_iterations": 0}),
        error=("invalid_input", "optimization.max_iterations"))
    run(programs["optimize"], folder, "e2", bad(optimization={"unknown": 1}),
        error=("invalid_input", "optimization.unknown"))
    run(programs["optimize"], folder, "e3", bad(optimization={"initial_trust_radius": {"value": "2", "unit": "bohr"}}),
        error=("invalid_input", "optimization.initial_trust_radius"))
    run(programs["optimize"], folder, "e4", bad(optimization={"max_trust_radius": {"value": "1", "unit": "meter"}}),
        error=("invalid_input", "optimization.max_trust_radius.unit"))
    run(programs["optimize"], folder, "e5",
        bad(optimization={"initial_hessian_scale": {"value": "-1", "unit": "hartree_per_bohr_squared"}}),
        error=("invalid_input", "optimization.initial_hessian_scale.value"))
    low = bad()
    low["numerics"]["thresholds"] = {"max_force": "1e-12"}
    out = run(programs["optimize"], folder, "e6", low, error=("invalid_input", "numerics.thresholds.max_force"))
    assert "orbital-gradient threshold" in out["error"]["message"]
    run(programs["optimize"], folder, "e7", bad(frequencies={}), error=("invalid_input", "frequencies"))
    # The section and the M5 thresholds belong to mahoqc-optimize only.
    for program in ("scf", "gradient"):
        run(programs[program], folder, f"e8-{program}", bad(optimization={}), error=("invalid_input", "optimization"))
        other = bad()
        other["numerics"]["thresholds"] = {"max_force": "1e-3"}
        run(programs[program], folder, f"e9-{program}", other, error=("invalid_input", "numerics.thresholds.max_force"))
    # The cap: not_converged without results or side-cars, the four measures in the message.
    capped = request("water-distorted", kind, bits, prefix="capped", optimization={"max_iterations": 2})
    before = set(Path(folder).iterdir())
    out = run(programs["optimize"], folder, "capped", capped, error=("not_converged", None))
    message = out["error"]["message"]
    assert "did not converge in 2 evaluations" in message and "rms_displacement=" in message, message
    created = {p.name for p in set(Path(folder).iterdir()) - before}
    assert created == {"capped.json"}, created
    # SCF nonconvergence at the first evaluation names the evaluation.
    scf_cap = request("water", kind, bits, prefix="scfcap")
    scf_cap["method"]["max_iterations"] = 2
    out = run(programs["optimize"], folder, "scfcap", scf_cap, error=("not_converged", None))
    assert out["error"]["message"].startswith("Detected group: C2v; Evaluation 1 (initial point): "), out["error"]
    log.append("contract: member order, units, echo, thresholds, restart and errors checked")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("optimize")
    parser.add_argument("gradient")
    parser.add_argument("scf")
    parser.add_argument("kind")
    parser.add_argument("bits", type=int)
    parser.add_argument("mode", choices=["small", "water", "open-shell", "ammonia", "contract"])
    args = parser.parse_args()
    programs = {"optimize": Path(args.optimize).resolve(), "gradient": Path(args.gradient).resolve(),
                "scf": Path(args.scf).resolve()}
    log = []
    with tempfile.TemporaryDirectory() as folder:
        {"small": mode_small, "water": mode_water, "open-shell": mode_open_shell, "ammonia": mode_ammonia,
         "contract": mode_contract}[args.mode](programs, folder, args.kind, args.bits, log)
    for line in log:
        print(line)
    print(f"{args.mode} {args.kind}: passed")


if __name__ == "__main__":
    main()
