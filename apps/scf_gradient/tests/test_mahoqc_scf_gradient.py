"""mahoqc-scf-gradient (M5 part B): gradients against the references of
tools/reference/scf-gradient-test-values.py, invariances, symmetry, the output
contract, restart and the error paths (docs/verification/gradients.md,
"B. Gradients" and the implementation record of part B).

Usage: test_mahoqc_scf_gradient.py GRADIENT SCF KIND BITS MODE
MODE is one of: references, references-631g, invariance, contract.
"""

import argparse
from copy import deepcopy
from decimal import Decimal as D, getcontext
from hashlib import sha256
import importlib.util
import json
from pathlib import Path
import shutil
import subprocess
import tempfile

getcontext().prec = 120
HERE = Path(__file__).resolve().parent
REFERENCES = json.loads((HERE / "gradient-references.json").read_text(encoding="utf-8"))
_spec = importlib.util.spec_from_file_location(
    "scf_gradient_test_values", HERE.parents[2] / "tools" / "reference" / "scf-gradient-test-values.py")
GENERATOR = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(GENERATOR)

# Calibrated in the implementation record of part B: the gradient error of a
# converged determinant is first order in the SCF residual (accuracy note of
# the derivation); measured over every case and type, |g - analytic_512| is
# at most 0.36 times the orbital-gradient threshold in effect (the residual
# itself stays below the threshold), so RESIDUAL_FACTOR = 4 leaves a margin
# of 11. When the residual is far below the rounding level the error is at
# most 2.4 e g_scale (e the spacing at one, g_scale the term scale), so
# ROUNDING_FACTOR = 64 leaves a margin of 26.
RESIDUAL_FACTOR = 4
ROUNDING_FACTOR = 64


def run(program, path, request, error=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(request), encoding="utf-8")
    process = subprocess.run([str(program), str(path)], capture_output=True, text=True, check=False)
    output = json.loads(process.stdout, parse_float=str)
    if error is None:
        assert process.returncode == 0 and output["status"] == "success", output.get("error")
        assert not process.stderr, process.stderr
    else:
        assert process.returncode == 1 and output["status"] == "error", output
        assert (output["error"]["kind"], output["error"]["location"]) == error, output["error"]
        assert "results" not in output
    assert output["schema"] == {"name": "mahoqc-output", "version": 3}
    return output


def request(case, kind, bits, symmetry=False, directory="."):
    doc = GENERATOR.document(case, kind=kind, bits=bits, symmetry=symmetry, directory=directory)
    return doc


def values(quantity):
    return [D(x) for x in quantity["values"]]


def spacing(bits):
    return D(2) ** (1 - bits)


def tolerance(output, bits):
    thresholds = output["thresholds"]
    scale = D(output["results"]["gradient_diagnostics"]["term_scale"]["value"])
    return (RESIDUAL_FACTOR * D(thresholds["orbital_gradient"]) +
            ROUNDING_FACTOR * spacing(bits) * max(D(1), scale))


def check_reference(case, output, bits, log, extra=D(0)):
    """Every component against analytic_512, which is checked against D(h) and
    the Richardson value R(h) of the generator (B1)."""
    reference = REFERENCES["cases"][case]
    results = output["results"]
    g = values(results["gradient"])
    assert results["gradient"]["shape"] == [3, reference["atoms"]]
    assert results["gradient"]["unit"] == "hartree_per_bohr"
    a512 = [D(x) for x in reference["analytic_512"]]
    fd = [D(x) for x in reference["difference"]]
    estimate = [D(x) for x in reference["difference_estimate"]]
    extrapolated = [D(x) for x in reference["extrapolated"]]
    extrapolated_estimate = [D(x) for x in reference["extrapolated_estimate"]]
    floor = D(REFERENCES["floor"])
    for a, f, s in zip(a512, fd, estimate):
        assert abs(a - f) <= 4 * s + floor, (case, a, f, s)
    for a, r, t in zip(a512, extrapolated, extrapolated_estimate):
        assert abs(a - r) <= 4 * t + floor, (case, a, r, t)
    limit = tolerance(output, bits) + extra
    worst = max(abs(x - y) for x, y in zip(g, a512))
    assert worst <= limit, (case, worst, limit)
    worst_fd = max(abs(x - y) for x, y in zip(g, fd))
    worst_r = max(abs(x - y) for x, y in zip(g, extrapolated))
    log.append(f"{case}: max |g - analytic_512| {worst:.3e}, max |g - D(h)| {worst_fd:.3e}, "
               f"max |g - R(h)| {worst_r:.3e}, "
               f"/tau_orb {worst / D(output['thresholds']['orbital_gradient']):.3e}, "
               f"/(e g_scale) {worst / (spacing(bits) * max(D(1), D(results['gradient_diagnostics']['term_scale']['value']))):.3e}")
    assert results["gradient_diagnostics"]["dropped_overlap_modes"] == reference["dropped_overlap_modes"]
    assert results["orthogonalization"]["dropped_count"] == reference["dropped_overlap_modes"]
    # GRD-EQ-005: the total is the sum of the five terms (rounding of four additions).
    terms = results["gradient_terms"]
    names = ("nuclear_repulsion", "one_electron", "two_electron", "overlap", "truncation")
    assert list(terms) == list(names)
    parts = [values(terms[n]) for n in names]
    for i, total in enumerate(g):
        magnitude = sum(abs(p[i]) for p in parts)
        assert abs(sum(p[i] for p in parts) - total) <= 8 * spacing(bits) * magnitude + D("1e-300")
    # GRD-EQ-006 per term: the translational sum rule within the gate.
    gate = D(output["thresholds"]["gradient_symmetry"])
    atoms = reference["atoms"]
    for p in parts + [g]:
        for d in range(3):
            assert abs(sum(p[d + 3 * a] for a in range(atoms))) <= gate, (case, d)
    net = values(results["gradient_diagnostics"]["net_force"])
    for d in range(3):
        assert abs(net[d] - sum(g[d + 3 * a] for a in range(atoms))) <= 8 * spacing(bits) * sum(
            abs(g[d + 3 * a]) for a in range(atoms)) + D("1e-300")
    if "truncation_512" in reference:
        # The complement term is necessary: without it the gradient misses the
        # reference by more than the tolerance.
        truncation = values(terms["truncation"])
        t512 = [D(x) for x in reference["truncation_512"]]
        assert max(abs(x - y) for x, y in zip(truncation, t512)) <= limit
        assert max(abs(x - t - y) for x, t, y in zip(g, truncation, a512)) > 4 * limit
        assert any("GRD-EQ-004" in w for w in output["warnings"])
    # The retained/dropped gap and its gate (GRD-AS-002): the gap agrees with
    # its 512-bit value within the gate, which it exceeds; null at full rank.
    diagnostics = results["gradient_diagnostics"]
    gap_gate = D(diagnostics["overlap_gap_gate"]["value"])
    if reference["overlap_gap_512"] is None:
        assert diagnostics["overlap_gap"] is None
    else:
        gap = D(diagnostics["overlap_gap"]["value"])
        assert gap >= gap_gate and abs(gap - D(reference["overlap_gap_512"])) <= gap_gate, (case, gap, gap_gate)
    return g


def references(gradient, root, kind, bits, cases, log):
    for case in cases:
        output = run(gradient, root / case / "input.json", request(case, kind, bits))
        g = check_reference(case, output, bits, log)
        if case == "h2-sto3g":
            oracle = REFERENCES["h2_paired_oracle"]
            component = oracle["component"][1] + 3 * oracle["component"][0]
            assert abs(D(REFERENCES["cases"][case]["analytic_512"][component]) - D(oracle["difference"])) <= \
                4 * D(oracle["estimate"]) + D(REFERENCES["floor"])
        if case == "li-atom-uhf":
            gate = D(output["thresholds"]["gradient_symmetry"])
            assert max(abs(x) for x in g) <= gate
        # Symmetry enabled (the default): the gradient at the projected
        # geometry agrees with the reference; the covariance defect is
        # reported and within the gate (GRD-EQ-007).
        if case in ("h2-sto3g", "water-sto3g", "water-distorted-631g", "li-atom-uhf", "oh-tilted-uhf"):
            symmetric = run(gradient, root / case / "symmetric.json", request(case, kind, bits, symmetry=True))
            record = symmetric["results"]["symmetry"]
            # A projection by at most max_displacement moves the gradient by
            # at most the Hessian norm times it; 16 hartree/bohr^2 bounds the
            # Hessian entries of these molecules (twice the largest diagonal
            # of the finite-difference data, rounded up).
            shift = 16 * 3 * D(record["max_displacement"]["value"])
            gs = check_reference(case, symmetric, bits, log, extra=shift)
            defect = D(symmetric["results"]["gradient_diagnostics"]["symmetry_defect"]["value"])
            gate = D(symmetric["thresholds"]["gradient_symmetry"])
            assert defect <= gate
            assert max(abs(x - y) for x, y in zip(g, gs)) <= 2 * tolerance(output, bits) + shift
            if case == "water-distorted-631g":
                assert record["working_group"] == "Cs"
                assert all(abs(gs[2 + 3 * a]) <= gate for a in range(3))
                assert all(abs(gs[d + 3 * a]) > 10 * tolerance(symmetric, bits) for a in range(3) for d in range(2))
            if case == "h2-sto3g":
                assert record["working_group"] == "Dinfh"
            if case == "li-atom-uhf":
                assert record["working_group"] == "O(3)"


ROTATION = [[D(2) / 3, D(-1) / 3, D(2) / 3], [D(2) / 3, D(2) / 3, D(-1) / 3], [D(-1) / 3, D(2) / 3, D(2) / 3]]
SHIFT = [D("0.75"), D("-1.25"), D("0.5")]


def invariance(gradient, root, kind, bits, log):
    """GRD-EQ-006 as invariance: a rigid rotation and translation of the
    geometry (spherical functions, full rank) rotates the gradient. mpfr uses
    the minimal-basis water to bound the run time."""
    case = "water-sto3g" if kind == "mpfr" else "water-distorted-631g"
    base = request(case, kind, bits)
    first = run(gradient, root / "original.json", base)
    moved = deepcopy(base)
    for atom in moved["system"]["geometry"]["atoms"]:
        r = [D(x) for x in atom["position"]]
        atom["position"] = [str(sum(ROTATION[i][j] * r[j] for j in range(3)) + SHIFT[i]) for i in range(3)]
    second = run(gradient, root / "moved.json", moved)
    g, h = values(first["results"]["gradient"]), values(second["results"]["gradient"])
    rotated = []
    for a in range(3):
        rotated += [sum(ROTATION[i][j] * g[j + 3 * a] for j in range(3)) for i in range(3)]
    # Both gradients carry their own error; the input of the rotated geometry
    # is rounded to the type (at most e times 2 bohr per coordinate).
    limit = 2 * tolerance(first, bits) + 16 * 3 * 2 * spacing(bits) * 4
    worst = max(abs(x - y) for x, y in zip(rotated, h))
    log.append(f"rotation and translation: max difference {worst:.3e} (limit {limit:.3e})")
    assert worst <= limit
    # RHF = UHF for the closed-shell determinant on the same branch.
    unrestricted = deepcopy(base)
    unrestricted["method"]["name"] = "uhf"
    u = values(run(gradient, root / "uhf.json", unrestricted)["results"]["gradient"])
    worst = max(abs(x - y) for x, y in zip(g, u))
    log.append(f"RHF - UHF closed shell: {worst:.3e}")
    assert worst <= 2 * tolerance(first, bits)


def side_car(directory, descriptor, kind, bits, unit):
    payload = (directory / descriptor["file"]).read_bytes()
    assert sha256(payload).hexdigest() == descriptor["sha256"]
    assert descriptor["element_type"] == kind and descriptor["unit"] == unit
    return payload


def archive_replay(gradient, scf, root):
    source = request("h2-sto3g", "binary64", 53, symmetry=True, directory="matrices")
    (root / "source" / "matrices").mkdir(parents=True)
    initial = run(scf, root / "source" / "input.json", source)
    (root / "source" / "result.json").write_text(json.dumps(initial), encoding="utf-8")
    target = root / "copies"
    target.mkdir()
    doc = request("h2-sto3g", "binary64", 53, symmetry=True, directory="copies")
    doc["method"]["guess"] = {"kind": "restart", "file": "source/result.json"}
    first = run(gradient, root / "input.json", doc)
    replay = first["input"]
    record = replay["method"]["guess"]["record"]
    spatial = initial["results"]["orbitals"]["spatial"]
    ortho = initial["results"]["orthogonalization"]
    expected = dict(initial["results"]["symmetry"], controls=initial["input"]["symmetry"],
                    distance_override=None, symmetry_distance=initial["thresholds"]["symmetry_distance"],
                    constants_set=initial["provenance"]["constants_set"], cutoff=ortho["cutoff"],
                    retained_count=ortho["retained_count"], labels={"spatial": spatial["labels"][:1]})
    assert record["symmetry"] == expected, "archive symmetry context and occupied labels"
    replay["output"]["prefix"] = "replay"
    again = run(gradient, root / "again.json", replay)
    assert again["results"]["gradient"] == first["results"]["gradient"]
    replay["output"]["prefix"] = "failed"
    path = root / "bad.json"
    invalid = ("invalid_input", "method.guess.record")
    position = record["atoms"][0]["position"]
    position["extra"] = 0
    assert 'Unknown key "extra"' in run(gradient, path, replay, invalid)["error"]["message"]
    del position["extra"]
    copy = target / record["orbitals"]["spatial"]["coefficients"]["file"]
    copy.write_bytes(bytes(len(copy.read_bytes())))
    run(gradient, path, replay, invalid)
    copy.unlink()
    run(gradient, path, replay, ("io_failure", "method.guess.record"))
    assert not list(target.glob("failed.*"))


def contract(gradient, scf, root, kind, bits):
    case = "oh-tilted-rohf"
    (root / "a").mkdir(parents=True)
    output = run(gradient, root / "a" / "input.json", request(case, kind, bits, symmetry=True))
    assert output["provenance"]["program"] == "mahoqc-scf-gradient"
    results = output["results"]
    scf_output = run(scf, root / "scf" / "input.json", request(case, kind, bits, symmetry=True))
    # The M3 members in their order, then the gradient members.
    m3 = list(scf_output["results"])
    assert list(results)[:len(m3)] == m3
    assert list(results)[len(m3):] == ["geometry", "gradient", "gradient_terms", "gradient_diagnostics",
                                       "energy_weighted_density"]
    assert scf_output["results"]["energy"] == results["energy"]
    assert list(output["thresholds"])[-1] == "gradient_symmetry"
    assert output["input"] == scf_output["input"]
    geometry = results["geometry"]
    assert geometry["unit"] == "bohr" and [a["element"] for a in geometry["atoms"]] == ["O", "H"]
    assert geometry["atoms"] == results["symmetry"]["symmetrized_geometry"]["atoms"]
    diagnostics = results["gradient_diagnostics"]
    assert list(diagnostics) == ["net_force", "net_torque", "term_scale", "symmetry_defect",
                                 "dropped_overlap_modes", "overlap_gap", "overlap_gap_gate"]
    assert diagnostics["overlap_gap"] is None and diagnostics["overlap_gap_gate"]["unit"] == "dimensionless"
    assert diagnostics["net_force"]["unit"] == "hartree_per_bohr" and diagnostics["net_torque"]["unit"] == "hartree"
    assert diagnostics["net_force"]["shape"] == [3] and diagnostics["term_scale"]["unit"] == "hartree_per_bohr"
    omega = results["energy_weighted_density"]
    k = results["orthogonalization"]["ao_count"]
    assert omega["shape"] == [k, k] and omega["file"].startswith(f"{case}.density_energy_weighted.")
    side_car(root / "a", omega, kind, bits, "hartree")
    # Restart (M3 restart for the single evaluation) from a mahoqc-scf and
    # from a mahoqc-scf-gradient document.
    (root / "scf" / "result.json").write_text(json.dumps(scf_output), encoding="utf-8")
    (root / "a" / "result.json").write_text(json.dumps(output), encoding="utf-8")
    for source in ("../scf/result.json", "../a/result.json"):
        restarted = request(case, kind, bits, symmetry=True)
        restarted["method"]["guess"] = {"kind": "restart", "file": source}
        again = run(gradient, root / "b" / "input.json", restarted)
        assert again["input"]["method"]["guess"]["kind"] == "restart"
        g, h = values(results["gradient"]), values(again["results"]["gradient"])
        assert max(abs(x - y) for x, y in zip(g, h)) <= 2 * tolerance(output, bits)
    # mahoqc-scf still refuses a gradient document as its restart source.
    restarted = request(case, kind, bits, symmetry=True)
    restarted["method"]["guess"] = {"kind": "restart", "file": "../a/result.json"}
    run(scf, root / "c" / "input.json", restarted, ("invalid_input", "method.guess.file"))
    if kind != "binary64":
        return
    # Errors: no results and no side-car accompany an error document.
    errors = root / "errors"
    bad = request("h2-sto3g", kind, bits)
    bad["method"]["name"] = "mp2"
    run(gradient, errors / "method.json", bad, ("invalid_input", "method.name"))
    bad = request("h2-sto3g", kind, bits)
    bad["method"]["extra"] = 1
    run(gradient, errors / "key.json", bad, ("invalid_input", "method.extra"))
    bad = request("h2-sto3g", kind, bits)
    bad["numerics"]["thresholds"] = {"max_force": "1e-3"}
    run(gradient, errors / "threshold.json", bad, ("invalid_input", "numerics.thresholds.max_force"))
    capped = request("water-sto3g", kind, bits)
    capped["method"]["max_iterations"] = 2
    run(gradient, errors / "cap.json", capped, ("not_converged", None))
    assert not [p for p in errors.iterdir() if p.suffix in (".bin", ".txt")]
    archive_replay(gradient, scf, root / "archive")
    gap_failure(gradient, root / "gap", kind, bits)


def gap_failure(gradient, root, kind, bits):
    """GRD-AS-002: two H2 units 11 bohr apart, one s function of exponent 1/2
    each (inline). The lower overlap pair is split by about 40 e; with the
    cutoff at its upper member the retained/dropped gap is below
    64 e max(1, s_max): numerical_failure, null location, no side-car."""
    atoms = [{"element": "H", "position": p} for p in (["0", "0", "0"], ["0", "0", "0.5"],
                                                        ["11", "0", "0"], ["11", "0", "0.5"])]
    doc = {"schema": {"name": "mahoqc-input", "version": 2},
           "system": {"geometry": {"unit": "bohr", "atoms": atoms}, "charge": 0, "multiplicity": 1},
           "basis": {"shells": [{"atom": i, "angular_momentum": 0, "exponents": ["0.5"], "coefficients": ["1"]}
                                for i in range(4)]},
           "method": {"name": "rhf"}, "symmetry": {"enabled": False},
           "numerics": {"scalar_type": kind, "threads": 1}}
    first = run(gradient, root / "full" / "input.json", doc)
    spectrum = first["results"]["orthogonalization"]["overlap_eigenvalues"]
    gate = 64 * spacing(bits) * max(D(1), D(spectrum[-1]))
    assert 0 < D(spectrum[1]) - D(spectrum[0]) < gate
    doc["numerics"]["thresholds"] = {"overlap_eigenvalue": spectrum[1]}
    output = run(gradient, root / "split" / "input.json", doc, ("numerical_failure", None))
    assert "GRD-AS-002" in output["error"]["message"]
    assert not [p for p in (root / "split").iterdir() if p.name != "input.json"]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("gradient", type=Path)
    parser.add_argument("scf", type=Path)
    parser.add_argument("kind")
    parser.add_argument("bits", type=int)
    parser.add_argument("mode", choices=("references", "references-631g", "invariance", "contract"))
    args = parser.parse_args()
    log = []
    with tempfile.TemporaryDirectory() as folder:
        root = Path(folder)
        if args.mode == "references":
            references(args.gradient, root, args.kind, args.bits,
                       ["h2-sto3g", "water-sto3g", "oh-tilted-uhf", "oh-tilted-rohf", "li-atom-uhf", "h4-diffuse",
                        "h4-diffuse-cation-rohf"],
                       log)
        elif args.mode == "references-631g":
            references(args.gradient, root, args.kind, args.bits,
                       ["water-distorted-631g", "ammonia-distorted-631g", "water-distorted-631gs-cartesian"], log)
        elif args.mode == "invariance":
            invariance(args.gradient, root, args.kind, args.bits, log)
        else:
            contract(args.gradient, args.scf, root, args.kind, args.bits)
    for line in log:
        print(f"[{args.kind}-{args.bits}] {line}")


if __name__ == "__main__":
    main()
