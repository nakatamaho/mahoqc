"""RHF executable, independent two-orbital expectations and restart contract."""

import argparse
from copy import deepcopy
from decimal import Decimal as D, localcontext
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import shutil
import subprocess
import tempfile


HERE = Path(__file__).resolve().parent
ORACLE = json.loads((HERE / "paired-oracle-values.json").read_text(encoding="utf-8"))


def document(kind, bits, right="H"):
    numerics = {"scalar_type": kind, "threads": 1}
    if kind == "mpfr":
        numerics["precision_bits"] = bits
    return {
        "schema": {"name": "mahoqc-input", "version": 1},
        "system": {"geometry": {"unit": "bohr", "atoms": [
            {"element": "H", "position": [0, 0, 0]},
            {"element": right, "position": [0, 0, "1.4"]},
        ]}, "charge": int(right == "He"), "multiplicity": 1},
        "basis": {"name": "sto-3g"}, "method": {"name": "rhf"},
        "numerics": numerics,
    }


def run(program, path, request, error=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(request), encoding="utf-8")
    process = subprocess.run([program, path], capture_output=True, text=True, check=False)
    output = json.loads(process.stdout, parse_float=str)
    if error is None:
        assert process.returncode == 0 and output["status"] == "success", output
        assert not process.stderr, process.stderr
    else:
        assert process.returncode == 1 and output["status"] == "error", output
        assert (output["error"]["kind"], output["error"]["location"]) == error, output["error"]
        assert "results" not in output
    assert output["schema"] == {"name": "mahoqc-output", "version": 2}
    return output


def side_car(directory, descriptor, kind, bits):
    payload = (directory / descriptor["file"]).read_bytes()
    assert sha256(payload).hexdigest() == descriptor["sha256"]
    assert descriptor["element_type"] == kind and descriptor["unit"] == "dimensionless"
    assert descriptor["complex"] is False and descriptor["symmetry"] == "none"
    if kind == "mpfr":
        assert descriptor["precision_bits"] == bits and "byte_order" not in descriptor
        return list(map(D, payload.decode("ascii").splitlines()))
    # Decode IEEE interchange values without rounding through a host float.
    assert descriptor["byte_order"] == "little" and "precision_bits" not in descriptor
    width, fraction, exponent = {"binary32": (4, 23, 8), "binary64": (8, 52, 11),
                                 "binary128": (16, 112, 15)}[kind]
    assert len(payload) % width == 0
    values = []
    for i in range(0, len(payload), width):
        encoding = int.from_bytes(payload[i:i+width], "little")
        sign = (-1) ** (encoding >> (fraction + exponent))
        biased = (encoding >> fraction) & ((1 << exponent) - 1)
        assert biased != (1 << exponent) - 1
        significand = encoding & ((1 << fraction) - 1)
        if biased:
            significand += 1 << fraction
        values.append(D(sign * significand) * D(2) ** (max(biased, 1) + 1 -
                                                       (1 << (exponent - 1)) - fraction))
    return values


def matrix(flat):
    return [[flat[i + 2*j] for j in range(2)] for i in range(2)]


def matmul(a, b):
    return [[sum(a[i][k]*b[k][j] for k in range(2)) for j in range(2)] for i in range(2)]


def matrix_distance(a, b):
    return max(abs(a[i][j] - b[i][j]) for i, j in product(range(2), repeat=2))


def transpose(a):
    return list(zip(*a))


def half_gap(a):
    return (((a[1][1] - a[0][0])/2)**2 + a[0][1]**2).sqrt()


def first_two_densities(s, h, physical_fock):
    # Analytic eigenvectors of the two-by-two overlap. Only signs of the
    # two distinct eigenvectors can differ from the program's fixed frame.
    gap = half_gap(s)
    midpoint = (s[0][0] + s[1][1])/2
    columns = []
    for offset in (-gap, gap):
        b, y = s[0][1], (s[1][1] - s[0][0])/2 + offset
        norm = ((b*b + y*y)*(midpoint + offset)).sqrt()
        columns.append([b/norm, y/norm])
    x = transpose(columns)

    def fill(operator):
        a = matmul(transpose(x), matmul(operator, x))
        # Twice the lower spectral projector is I minus the traceless
        # operator divided by half the eigenvalue gap. No trial eigenvectors.
        gap = half_gap(a)
        diagonal = (a[1][1] - a[0][0])/(2*gap)
        d = [[1 + diagonal, -a[0][1]/gap], [-a[1][0]/gap, 1 - diagonal]]
        return matmul(x, matmul(d, transpose(x)))

    initial = fill(h)
    return x, initial, fill(physical_fock(initial))


def check_history(rows, reconstructed, thresholds, rounding):
    for index, (energy, residual) in reconstructed.items():
        row = rows[index]
        assert row["iteration"] == index + 1
        assert abs(D(row["total_energy"]["value"]) - energy) < rounding * max(1, abs(energy))
        assert abs(D(row["max_residual"]["value"]) - residual) < rounding, (row, residual)
        if index - 1 in reconstructed:
            previous, _ = reconstructed[index - 1]
            change = energy - previous
            budget = rounding * max(1, abs(energy) + abs(previous))
            assert abs(D(row["energy_change"]["value"]) - change) < budget
            if index < len(rows) - 1:
                assert (abs(change) >= thresholds["energy_change"] or
                        residual >= thresholds["orbital_gradient"])
            else:
                assert abs(change) < thresholds["energy_change"]
                assert residual < thresholds["orbital_gradient"]


def paired(scf, integrals, directory, kind, bits, case, right):
    request = document(kind, bits, right)
    request["output"] = {"inline_limit": 4096}
    scf_output = run(scf, directory / "scf.json", request)
    assert scf_output["input"]["method"]["max_iterations"] == 200
    results = scf_output["results"]
    thresholds = {key: D(value) for key, value in scf_output["thresholds"].items()}
    assert results["electron_counts"] == {"n_alpha": 1, "n_beta": 1}
    ortho = results["orthogonalization"]
    assert ortho["ao_count"] == ortho["retained_count"] == 2 and ortho["dropped_count"] == 0
    assert results["orbitals"]["spatial"]["occupations"] == [2, 0]
    coeff = results["orbitals"]["spatial"]["coefficients"]
    density = results["densities"]["total"]
    assert coeff["shape"] == density["shape"] == [2, 2]
    c = matrix(side_car(directory, coeff, kind, bits))
    p = matrix(side_car(directory, density, kind, bits))
    spacing = D(2) ** (1-bits)
    # Two-AO overlap is well-conditioned. Each identity uses at most a few
    # short products with bounded coefficients. Allow 128 spacings for the
    # accumulated integral, solve, and reconstruction roundoff.
    rounding = 128 * spacing
    convergence = thresholds["orbital_gradient"]
    reference = ORACLE[case]
    for key, expected in reference.items():
        value = D(results["energy"][key]["value"])
        # The total is stationary; component errors can be first order in
        # the rotation left by the stopping criterion. Oracle digits are
        # stable to 140 significant digits between 768 and 1024 bits.
        limit = rounding * max(D(1), abs(D(expected))) + D("1e-139")
        if key in ("one_electron", "two_electron"):
            limit += 8 * convergence
        assert abs(value-D(expected)) < limit, (case, kind, bits, key, value, expected, limit)
    rows = results["iterations"]
    assert rows[0]["energy_change"] is None and rows[0]["diis_vectors"] == 1
    for before, after in zip(rows, rows[1:]):
        current = D(after["total_energy"]["value"])
        prev = D(before["total_energy"]["value"])
        reported = D(after["energy_change"]["value"])
        assert abs((current-prev)-reported) < rounding
    change = abs(D(rows[-1]["energy_change"]["value"]))
    assert change < thresholds["energy_change"] and D(rows[-1]["max_residual"]["value"]) < convergence
    assert all(rows[-1][key] == 0 for key in ("diis_vectors", "diis_evicted", "diis_pruned"))

    if right == "He" and kind == "binary64":
        tightened = deepcopy(request)
        tightened["numerics"]["thresholds"] = {
            key: str(thresholds[key] / 64) for key in ("energy_change", "orbital_gradient")}
        strict = run(scf, directory / "tightened.json", tightened)["results"]
        assert abs(D(strict["energy"]["total"]["value"]) - D(reference["total"])) < rounding
        assert D(strict["iterations"][-1]["max_residual"]["value"]) < convergence / 64

    integrals_request = {key: value for key, value in request.items() if key != "method"}
    m2 = run(integrals, directory / "integrals.json", integrals_request)["results"]["spherical"]
    s = matrix(list(map(D, m2["overlap"]["values"])))
    h = matrix([D(t)+D(v) for t, v in zip(m2["kinetic_energy"]["values"],
                                           m2["nuclear_attraction"]["values"])])
    eri = list(map(D, m2["electron_repulsion"]["values"]))
    orbital = [c[i][0] for i in range(2)]
    one = 2*sum(h[i][j]*orbital[i]*orbital[j] for i, j in product(range(2), repeat=2))
    two = sum(eri[i+2*j+4*k+8*l]*orbital[i]*orbital[j]*orbital[k]*orbital[l]
              for i, j, k, l in product(range(2), repeat=4))
    assert abs(one-D(results["energy"]["one_electron"]["value"])) < rounding
    assert abs(two-D(results["energy"]["two_electron"]["value"])) < rounding
    assert matrix_distance(p, [[2*x*y for y in orbital] for x in orbital]) < rounding
    ps = matmul(p, s)
    assert abs(ps[0][0]+ps[1][1]-2) < rounding
    assert matrix_distance(matmul(ps, p), [[2*x for x in row] for row in p]) < rounding
    def physical_fock(p):
        return [[h[i][j] + sum(p[k][l]*(eri[i+2*j+4*k+8*l] - eri[i+2*k+4*j+8*l]/2)
                               for k, l in product(range(2), repeat=2))
                 for j in range(2)] for i in range(2)]

    f = physical_fock(p)
    # The AO commutator is a congruence of the orthogonal commutator. On
    # these normalized two-AO inputs ||S||_2 <= 2, hence each AO entry is
    # bounded by 4 times the max orthogonal entry, plus reconstruction error.
    assert matrix_distance(matmul(f, ps), matmul(matmul(s, p), f)) < 4*convergence + rounding
    if right == "H":
        assert orbital[0]*orbital[1] > 0, "The even orbital is the occupied branch"
    else:
        x, initial, plain = first_two_densities(s, h, physical_fock)

        def evaluate(density):
            physical = physical_fock(density)
            # RHF-EQ-001 and SCF-EQ-004 in AO coordinates, then project.
            energy = D(2)/D("1.4") + sum(density[j][i] * (h[i][j] + physical[i][j])/2
                                         for i, j in product(range(2), repeat=2))
            fps = matmul(matmul(physical, density), s)
            spf = matmul(matmul(s, density), physical)
            commutator = [[a-b for a, b in zip(left, right)] for left, right in zip(fps, spf)]
            projected = matmul(transpose(x), matmul(commutator, x))
            return energy, max(abs(entry) for row in projected for entry in row)

        first, second = evaluate(initial), evaluate(plain)
        assert first[1] > 100*rounding and second[1] > 100*rounding
        assert len(rows) > 2
        check_history(rows, {0: first, 1: second, len(rows)-1: evaluate(p)}, thresholds, rounding)
        if kind == "binary64":
            # Accept the first eligible row so the full history consists
            # solely of independently reconstructed determinants.
            loose = deepcopy(request)
            loose["method"]["max_iterations"] = 2
            loose["numerics"]["thresholds"] = {"energy_change": 1, "orbital_gradient": 1}
            stopped = run(scf, directory / "plain.json", loose)["results"]
            assert len(stopped["iterations"]) == 2
            check_history(stopped["iterations"], {0: first, 1: second},
                          loose["numerics"]["thresholds"], rounding)
    return scf_output


def replay(scf, root, kind, bits):
    first = root / "first"
    second = root / "second"
    request = document(kind, bits, "He")
    (first / "data").mkdir(parents=True)
    request["output"] = {"directory": "data"}
    a = run(scf, first / "first.json", request)
    (first / "result.json").write_text(json.dumps(a), encoding="utf-8")
    request.pop("output")
    request["method"]["guess"] = {"kind": "restart", "file": "../first/result.json"}
    request["method"]["max_iterations"] = 30
    b = run(scf, second / "second.json", request)
    assert b["input"]["method"]["max_iterations"] == 30
    descriptor = b["input"]["method"]["guess"]["record"]["orbitals"]["spatial"]["coefficients"]
    assert descriptor["file"].startswith("second.guess_coefficients_spatial.")
    original = a["results"]["orbitals"]["spatial"]["coefficients"]
    assert (first / "data" / original["file"]).read_bytes() == (second / descriptor["file"]).read_bytes()
    shutil.rmtree(first)
    again = run(scf, second / "replay.json", b["input"])
    assert again["results"] == b["results"] and again["input"] == b["input"]
    equivalent = deepcopy(b["input"])
    equivalent["method"]["guess"]["record"]["atoms"][0]["position"]["values"][0] = "0.000e2"
    assert run(scf, second / "equivalent.json", equivalent)["results"] == b["results"]
    if kind != "binary64":
        return
    for field, replacement in (("method", "uhf"), ("n_alpha", 0), ("n_beta", 0)):
        invalid = deepcopy(b["input"])
        invalid["method"]["guess"]["record"][field] = replacement
        run(scf, second / "invalid.json", invalid, ("invalid_input", "method.guess.record"))
    for mutate in (lambda r: r["atoms"].reverse(), lambda r: r["basis"]["shells"].reverse(),
                   lambda r: r["basis"]["data"].update(sha256="0" * 64),
                   lambda r: r["atoms"][0].update(position=False),
                   lambda r: r["orbitals"]["spatial"].update(coefficients=False),
                   lambda r: r["scalar_type"].update(name="binary32")):
        invalid = deepcopy(b["input"])
        mutate(invalid["method"]["guess"]["record"])
        run(scf, second / "invalid.json", invalid, ("invalid_input", "method.guess.record"))
    path = second / descriptor["file"]
    data = path.read_bytes()
    path.write_bytes(bytes([data[0] ^ 1]) + data[1:])
    run(scf, second / "corrupt.json", b["input"], ("invalid_input", "method.guess.record"))
    path.unlink()
    run(scf, second / "missing.json", b["input"], ("io_failure", "method.guess.record"))


def inline_restart(scf, directory):
    request = document("binary64", 53, "He")
    request["basis"] = {"shells": [
        {"atom": 0, "angular_momentum": 0, "exponents": ["1"], "coefficients": ["1"]},
        {"atom": 1, "angular_momentum": 0, "exponents": ["2"], "coefficients": ["1"]},
    ]}
    a = run(scf, directory / "first.json", request)
    (directory / "source.json").write_text(json.dumps(a), encoding="utf-8")
    request["method"]["guess"] = {"kind": "restart", "file": "source.json"}
    request["basis"]["shells"][0]["exponents"] = ["1.0000"]
    run(scf, directory / "compatible.json", request)
    request["basis"]["shells"][0]["exponents"] = ["1.5"]
    run(scf, directory / "different.json", request, ("invalid_input", "method.guess.file"))


def validation(scf, directory):
    base = document("binary64", 53)
    for name, part in (("uhf", "B"), ("rohf", "C"), ("wrong", None)):
        request = deepcopy(base)
        request["method"] = {"name": name, "max_iterations": False}
        request["numerics"]["thresholds"] = {"energy_change": "bad"}
        result = run(scf, directory / "method.json", request,
                     ("unsupported" if part else "invalid_input", "method.name"))
        if part:
            assert result["error"]["message"] == f"available from M3 part {part}"
        request["system"]["charge"] = 1
        run(scf, directory / "parity.json", request, ("invalid_input", "system.multiplicity"))
        request["basis"] = False
        run(scf, directory / "envelope.json", request, ("invalid_input", "basis"))
    for bad in ("0", "-1", "nan", "1e9999", False):
        request = deepcopy(base)
        request["numerics"]["thresholds"] = {"orbital_gradient": bad}
        run(scf, directory / "threshold.json", request, ("invalid_input", "numerics.thresholds.orbital_gradient"))
    request = deepcopy(base)
    request["system"].update(charge=1, multiplicity=2)
    run(scf, directory / "doublet.json", request, ("invalid_input", "system.multiplicity"))
    request = document("binary64", 53, "He")
    request["method"]["max_iterations"] = 2
    run(scf, directory / "cap.json", request, ("not_converged", None))
    assert not list(directory.glob("cap.*.bin"))
    request = deepcopy(base)
    request["basis"]["functions"] = "both"
    run(scf, directory / "both.json", request, ("invalid_input", "basis.functions"))
    request = deepcopy(base)
    request["numerics"]["thresholds"] = {"overlap_eigenvalue": 3}
    request["method"]["guess"] = {"kind": "restart", "file": "nonexistent.json"}
    run(scf, directory / "rank-before-restart.json", request, ("invalid_input", "basis"))
    request = deepcopy(base)
    request["output"] = {"directory": "missing"}
    run(scf, directory / "missing-output.json", request, ("io_failure", "output.directory"))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("scf", type=Path)
    parser.add_argument("integrals", type=Path)
    parser.add_argument("kind")
    parser.add_argument("bits", type=int)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as directory, localcontext() as context:
        context.prec = 240
        root = Path(directory)
        for case, right in (("h2", "H"), ("heh_plus", "He")):
            result = paired(args.scf, args.integrals, root / case, args.kind, args.bits, case, right)
            if case == "heh_plus":
                assert max(row["diis_vectors"] for row in result["results"]["iterations"]) > 1
        replay(args.scf, root, args.kind, args.bits)
        if args.kind == "binary64":
            validation(args.scf, root / "errors")
            inline_restart(args.scf, root / "inline")


if __name__ == "__main__":
    main()
