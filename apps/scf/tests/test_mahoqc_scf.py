"""RHF/UHF executable, independent determinant expectations and restart contract."""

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
        "schema": {"name": "mahoqc-input", "version": 2},
        "system": {"geometry": {"unit": "bohr", "atoms": [
            {"element": "H", "position": [0, 0, 0]},
            {"element": right, "position": [0, 0, "1.4"]},
        ]}, "charge": int(right == "He"), "multiplicity": 1},
        "symmetry": {"enabled": False},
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
    assert output["schema"] == {"name": "mahoqc-output", "version": 3}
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
    return [[sum(x*y for x, y in zip(row, column)) for column in transpose(b)] for row in a]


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
        reported = D(row["total_energy"]["value"])
        assert abs(reported - energy) < rounding * max(1, abs(energy)), (index + 1, reported, energy)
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


def paired(scf, integrals, directory, kind, bits, case, right, symmetry=False):
    request = document(kind, bits, right)
    if symmetry:
        del request['symmetry']
    request["output"] = {"inline_limit": 4096}
    scf_output = run(scf, directory / "scf.json", request)
    assert scf_output["input"]["method"]["max_iterations"] == 200
    results = scf_output["results"]
    thresholds = {key: D(value) for key, value in scf_output["thresholds"].items() if not key.startswith("symmetry_")}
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

    integrals_request = {key: value for key, value in request.items() if key not in ("method", "symmetry")}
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


def open_shell_request(kind, bits, case):
    request = document(kind, bits)
    atoms = [{"element": {"h": "H", "li": "Li", "oh": "O"}[case], "position": [0, 0, 0]}]
    if case == "oh":
        atoms.append({"element": "H", "position": [0, 0, "1.85"]})
    request["system"] = {"geometry": {"unit": "bohr", "atoms": atoms}, "charge": 0, "multiplicity": 2}
    request["method"]["name"] = "uhf"
    request["output"] = {"inline_limit": 4096}
    return request


def unrestricted(scf, integrals, directory, kind, bits, case, oracle, rohf=False, symmetry=False):
    request = open_shell_request(kind, bits, case)
    if symmetry:
        del request['symmetry']
    method = "rohf" if rohf else "uhf"
    request["method"]["name"] = method
    out = run(scf, directory / f"{method}.json", request)
    r = out["results"]
    ints = run(integrals, directory / "integrals.json", {k: v for k, v in request.items() if k != "symmetry"})["results"]["spherical"]
    k = r["orthogonalization"]["retained_count"]
    assert k == {"h": 1, "li": 5, "oh": 6}[case]
    assert r["electron_counts"] == dict(zip(("n_alpha", "n_beta"), {"h": (1, 0), "li": (2, 1), "oh": (5, 4)}[case]))
    eps = D(2)**(1-bits)
    s = list(map(D, ints["overlap"]["values"]))
    h = [D(t)+D(v) for t, v in zip(ints["kinetic_energy"]["values"], ints["nuclear_attraction"]["values"])]
    eri = list(map(D, ints["electron_repulsion"]["values"]))
    indices = list(product(range(k), repeat=2))
    rows = r["iterations"]
    thresholds = {key: D(value) for key, value in out["thresholds"].items() if not key.startswith("symmetry_")}
    for i, row in enumerate(rows):
        change = row["energy_change"]
        residual = D(row["max_residual"]["value"])
        if i == 0:
            assert change is None and row["diis_vectors"] == 1
        else:
            assert (abs(D(change["value"])) < thresholds["energy_change"] and
                    residual < thresholds["orbital_gradient"]) == (i == len(rows)-1)
    assert rows[-1]["diis_vectors"] == 0
    occupied = {}
    densities = {}
    orbitals = {}
    na, nb = (r["electron_counts"][f"n_{spin}"] for spin in ("alpha", "beta"))
    if rohf:
        assert set(r["orbitals"]) == {"spatial", "orbital_energy_convention"}
        assert r["orbitals"]["orbital_energy_convention"] == "roothaan_1960"
    for spin in ("alpha", "beta"):
        block = r["orbitals"]["spatial" if rohf else spin]
        n = r["electron_counts"][f"n_{spin}"]
        assert block["occupations"] == ([2]*nb + [1]*(na-nb) + [0]*(k-na) if rohf else [1]*n + [0]*(k-n))
        assert block["coefficients"]["shape"] == [k, k]
        assert r["densities"][spin]["shape"] == [k, k]
        c = side_car(directory, block["coefficients"], kind, bits)
        p = side_car(directory, r["densities"][spin], kind, bits)
        orbital = [c[k*j:k*(j+1)] for j in range(k)]
        orbitals[spin] = orbital
        occupied[spin] = orbital[:n]
        densities[spin] = p
        # Generous accumulated roundoff for two length-k products, after
        # metric reduction and final class rotations in these small bases.
        for i, j in indices:
            assert abs(sum(c[i+k*q]*c[j+k*q] for q in range(n))-p[i+k*j]) < 256*eps
            assert abs(sum(orbital[i][l]*s[l+k*m]*orbital[j][m] for l, m in indices)-int(i == j)) < 256*eps
            assert abs(sum(p[i+k*l]*s[l+k*m]*p[m+k*j] for l, m in indices)-p[i+k*j]) < 256*eps
        assert abs(sum(p[i+k*j]*s[j+k*i] for i, j in indices)-n) < 256*eps
    total = side_car(directory, r["densities"]["total"], kind, bits)
    assert all(abs(t-a-b) < 8*eps for t, a, b in zip(total, *densities.values()))
    flat = [(c, spin) for spin, columns in occupied.items() for c in columns]

    def integral(a, b, c, d):
        return sum(a[i]*b[j]*c[l]*d[m]*eri[i+k*(j+k*(l+k*m))] for i, j in indices for l, m in indices)

    one = sum(sum(c[i]*h[i+k*j]*c[j] for i, j in indices) for c, _ in flat)
    two = sum(integral(c, c, d, d) - (integral(c, d, d, c) if spin == other else 0)
              for n, (c, spin) in enumerate(flat) for d, other in flat[:n])
    nuclear = 8/D("1.85") if case == "oh" else D(0)
    for key, value in (("one_electron", one), ("two_electron", two),
                       ("nuclear_repulsion", nuclear), ("total", one+two+nuclear)):
        assert abs(value-D(r["energy"][key]["value"])) < 512*eps*max(1, abs(value))
    assert rows[-1]["total_energy"] == r["energy"]["total"]
    def spin_fock(p):
        return [h[i+k*j] + sum(total[l+k*m]*eri[i+k*(j+k*(l+k*m))] -
                              p[l+k*m]*eri[i+k*(l+k*(j+k*m))] for l, m in indices)
                for j in range(k) for i in range(k)]

    residual_bound = k*D(rows[-1]["max_residual"]["value"])
    if rohf:
        if case in ("oh", "li"):
            # UHF-EQ-003 at the same determinant, not a separate UHF solve.
            # Build the trial densities from the returned occupied columns,
            # not from the ROHF density side-cars.
            pa, pb = ([sum(c[i]*c[j] for c in occupied[spin]) for j, i in indices]
                      for spin in ("alpha", "beta"))
            p = [a+b for a, b in zip(pa, pb)]
            uhf_one = sum(p[j+k*i]*h[i+k*j] for i, j in indices)
            uhf_two = sum(
                p[j+k*i]*p[l+k*m]*eri[i+k*(j+k*(l+k*m))] -
                (pa[j+k*i]*pa[l+k*m]+pb[j+k*i]*pb[l+k*m])*eri[i+k*(l+k*(j+k*m))]
                for i, j in indices for l, m in indices)/2
            # Same small-basis AO contraction roundoff budget as the
            # occupied-pair reconstruction above; no convergence allowance.
            for key, value in (("one_electron", uhf_one), ("two_electron", uhf_two),
                               ("total", uhf_one+uhf_two+nuclear)):
                reported = D(r["energy"][key]["value"])
                assert abs(value-reported) < 512*eps*max(1, abs(value)), (case, key, value, reported)
        orbital = orbitals["alpha"]
        fa, fb = (spin_fock(densities[spin]) for spin in ("alpha", "beta"))
        energies = list(map(D, r["orbitals"]["spatial"]["energies"]["values"]))
        occupation = r["orbitals"]["spatial"]["occupations"]
        rounding = 512*eps*max(1, *map(abs, energies))
        for i, j in indices:
            # ROH-EQ-002 evaluated in MOs: W is diagonal and B = Fb - Fa.
            a, b = (sum(orbital[i][l]*f[l+k*m]*orbital[j][m] for l, m in indices) for f in (fa, fb))
            n_i, n_j = occupation[i], occupation[j]
            mo = (a+b+(n_i+n_j-2)*(b-a))/2
            if n_i == n_j:
                assert abs(mo - (energies[i] if i == j else 0)) < rounding
                if i < j:
                    assert energies[i] <= energies[j]
            else:
                assert abs((n_j-n_i)*mo) < residual_bound + rounding
        if kind == "binary64" and case == "oh":
            def determinant(columns):
                states = [(columns[i], spin) for spin, n in enumerate((na, nb)) for i in range(n)]
                return (sum(sum(c[i]*h[i+k*j]*c[j] for i, j in indices) for c, _ in states) +
                        sum(integral(c, c, d, d) - (integral(c, d, d, c) if spin == other else 0)
                            for n, (c, spin) in enumerate(states) for d, other in states[:n]))

            def rotated(i, j, t):
                # Cayley rotation; angle = 2 atan(t), avoiding a float trig stage.
                cosine, sine = (1-t*t)/(1+t*t), 2*t/(1+t*t)
                columns = list(orbital)
                columns[i] = [cosine*a+sine*b for a, b in zip(orbital[i], orbital[j])]
                columns[j] = [-sine*a+cosine*b for a, b in zip(orbital[i], orbital[j])]
                return columns

            t = eps.sqrt()
            for i, j in ((0, nb), (0, na), (nb, na)):
                derivative = (determinant(rotated(i, j, t))-determinant(rotated(i, j, -t)))/(4*t)
                # The centered truncation is O(t^2); the roundoff allowance
                # covers that scale as well as finite-precision MO orthogonality.
                assert abs(derivative) < 2*residual_bound + rounding
            for i, j in ((0, 1),):  # OH has only one open and one virtual orbital.
                columns = rotated(i, j, D(1)/3)
                assert abs(determinant(columns) - (one+two)) < rounding
                for density, n in zip(densities.values(), (na, nb)):
                    for l, m in indices:
                        assert abs(sum(c[l]*c[m] for c in columns[:n])-density[l+k*m]) < rounding
    for spin, orbital in (() if rohf else orbitals.items()):
        f = spin_fock(densities[spin])
        energies = list(map(D, r["orbitals"][spin]["energies"]["values"]))
        n = len(occupied[spin])
        scale = max(1, *map(abs, energies))
        for i, j in indices:
            mo = sum(orbital[i][l]*f[l+k*m]*orbital[j][m] for l, m in indices)
            if (i < n) == (j < n):
                assert abs(mo - (energies[i] if i == j else 0)) < 512*eps*scale
            else:
                # An orthogonal change from the fixed frame to MOs can
                # enlarge an entry by at most rank times the max norm.
                assert abs(mo) < k*D(rows[-1]["max_residual"]["value"]) + 512*eps*scale
    spin = r["spin_squared"]
    assert spin["unit"] == "dimensionless"
    spin_overlap = sum(sum(a[i]*s[i+k*j]*b[j] for i, j in indices)**2
                       for a in occupied["alpha"] for b in occupied["beta"])
    spin_from_coefficients = D("0.75") + len(occupied["beta"]) - spin_overlap
    assert abs(D(spin["value"]) - spin_from_coefficients) < 256*eps
    if case == "h" or rohf:
        assert D(spin["value"]) == D("0.75")
    # Energy uses the empirical rounding budget, while spin changes to
    # first order in a rotation, so include the accepted gradient scale.
    e = D(oracle["total"])
    assert abs(D(r["energy"]["total"]["value"])-e) < max(256*eps*abs(e), D("1e-132"))
    assert abs(D(spin["value"])-D(oracle["spin_squared"])) < max(
        16*thresholds["orbital_gradient"], D("1e-132"))
    if kind == "binary64" and case == "oh":
        request["numerics"]["thresholds"] = {name: str(value/64) for name, value in thresholds.items()
                                               if name != "overlap_eigenvalue"}
        tighter = run(scf, directory / "tight.json", request)["results"]
        assert abs(D(tighter["energy"]["total"]["value"])-e) < 256*eps*abs(e)
        assert abs(D(tighter["spin_squared"]["value"])-D(oracle["spin_squared"])) < 16*thresholds["orbital_gradient"]/64
    return r


def joint_uhf_history(scf, integrals, directory):
    # Linear H3 doublet: reflection splits the AO space into a 2x2 even
    # block and a one-dimensional odd block. There are no overlap ties.
    request = open_shell_request("binary64", 53, "h")
    request["system"]["geometry"]["atoms"] = [
        {"element": "H", "position": [0, 0, z]} for z in ("-1.4", 0, "1.4")]
    ints = run(integrals, directory / "integrals.json", {k: v for k, v in request.items() if k != "symmetry"})["results"]["spherical"]
    # Stop at the first joint-DIIS determinant, before the two residuals
    # become comparable to rounding. Other cases exercise the defaults.
    request["method"]["max_iterations"] = 3
    request["numerics"]["thresholds"] = {"energy_change": "0.01", "orbital_gradient": "0.01"}
    out = run(scf, directory / "scf.json", request)
    r = out["results"]
    assert r["orthogonalization"]["retained_count"] == 3
    assert r["electron_counts"] == {"n_alpha": 2, "n_beta": 1}
    indices = list(product(range(3), repeat=2))

    def ao_matrix(flat):
        return [flat[i::3] for i in range(3)]

    s = ao_matrix(list(map(D, ints["overlap"]["values"])))
    h = ao_matrix([D(t)+D(v) for t, v in zip(ints["kinetic_energy"]["values"],
                                             ints["nuclear_attraction"]["values"])])
    eri = list(map(D, ints["electron_repulsion"]["values"]))
    q = 1/D(2).sqrt()
    reflection = [[q, 0, q], [0, 1, 0], [q, 0, -q]]
    overlap = matmul(transpose(reflection), matmul(s, reflection))
    gap = half_gap(overlap)
    center = (overlap[0][0] + overlap[1][1])/2
    columns = []
    for offset in (-gap, gap):
        b, y = overlap[0][1], overlap[1][1] - center + offset
        norm = ((b*b + y*y)*(center + offset)).sqrt()
        columns.append([b/norm, y/norm, 0])
    assert D("0.18") < center - gap < overlap[2][2] < center + gap < D("2.1")
    columns.append([0, 0, 1/overlap[2][2].sqrt()])
    x = matmul(reflection, transpose(columns))
    xt = transpose(x)

    def fill(operator, n):
        a = matmul(xt, matmul(operator, x))
        center = (a[0][0] + a[1][1])/2
        gap = half_gap(a)
        assert center - gap < a[2][2] < center + gap
        # Lower even spectral projector, plus the odd orbital for alpha.
        diagonal = (a[1][1] - a[0][0])/(2*gap)
        p = [[(1+diagonal)/2, -a[0][1]/(2*gap), 0],
             [-a[1][0]/(2*gap), (1-diagonal)/2, 0], [0, 0, n-1]]
        return matmul(x, matmul(p, xt))

    def evaluate(densities):
        alpha, beta = densities
        focks, errors = [], []
        energy = 5/D("2.8")  # Three unit charges at separations 1.4, 1.4, 2.8.
        for p in densities:
            f = [[h[i][j] + sum(
                (alpha[l][m]+beta[l][m])*eri[i+3*(j+3*(l+3*m))] -
                p[l][m]*eri[i+3*(l+3*(j+3*m))] for l, m in indices)
                  for j in range(3)] for i in range(3)]
            energy += sum(p[j][i]*(h[i][j]+f[i][j])/2 for i, j in indices)
            # SCF-EQ-004: evaluate the AO-metric products first, independently
            # of the projected Fock and density used by the production solver.
            fps = matmul(f, matmul(p, s))
            spf = matmul(s, matmul(p, f))
            projected = matmul(xt, matmul([[fps[i][j]-spf[i][j] for j in range(3)]
                                          for i in range(3)], x))
            focks.append(f)
            errors.append([projected[i][j] for i, j in indices])
        return focks, errors, energy

    first = evaluate([fill(h, n) for n in (2, 1)])
    second = evaluate([fill(f, n) for f, n in zip(first[0], (2, 1))])

    def weight(old, new):
        # Minimize ||new + w*(old-new)||^2 directly, no bordered solve.
        delta = [a-b for a, b in zip(old, new)]
        return -sum(b*d for b, d in zip(new, delta))/sum(d*d for d in delta)

    def outgoing(w):
        return evaluate([fill([[w*a[i][j]+(1-w)*b[i][j] for j in range(3)]
                               for i in range(3)], n)
                         for a, b, n in zip(first[0], second[0], (2, 1))])

    trial = outgoing(weight(sum(first[1], []), sum(second[1], [])))
    # 512 spacings cover the short AO sums, two metric products and the
    # modest overlap amplification (condition number < 12).
    rounding = 512 * D(2)**-52
    for spin in range(2):
        single = outgoing(weight(first[1][spin], second[1][spin]))
        assert abs(trial[2]-single[2]) > 100*rounding
    rows = r["iterations"]
    assert rows[1]["diis_vectors"] == 2 and rows[1]["diis_pruned"] == 0
    assert len(rows) == 3

    # Check the reported max directly from the accepted AO density side-cars.
    _, errors, _ = evaluate([ao_matrix(side_car(directory, r["densities"][spin], "binary64", 53))
                             for spin in ("alpha", "beta")])
    alpha_max, beta_max = (max(map(abs, block)) for block in errors)
    assert beta_max > alpha_max + rounding and alpha_max > rounding
    reported = D(rows[-1]["max_residual"]["value"])
    assert abs(reported - max(alpha_max, beta_max)) < rounding, (reported, alpha_max, beta_max)
    thresholds = {key: D(value) for key, value in out["thresholds"].items() if not key.startswith("symmetry_")}
    check_history(rows, {i: (energy, max(abs(v) for block in errors for v in block))
                         for i, (_, errors, energy) in enumerate((first, second, trial))},
                  thresholds, rounding)


def replay(scf, root, kind, bits, uhf=False, rohf=False):
    first = root / "first"
    second = root / "second"
    request = open_shell_request(kind, bits, "li") if uhf or rohf else document(kind, bits, "He")
    if rohf:
        request["method"]["name"] = "rohf"
    names = ("alpha", "beta") if uhf else ("spatial",)
    (first / "data").mkdir(parents=True)
    request["output"] = {"directory": "data"}
    a = run(scf, first / "first.json", request)
    (first / "result.json").write_text(json.dumps(a), encoding="utf-8")
    request.pop("output")
    request["method"]["guess"] = {"kind": "restart", "file": "../first/result.json"}
    request["method"]["max_iterations"] = 30
    b = run(scf, second / "second.json", request)
    assert b["input"]["method"]["max_iterations"] == 30
    for spin in names:
        descriptor = b["input"]["method"]["guess"]["record"]["orbitals"][spin]["coefficients"]
        assert descriptor["file"].startswith(f"second.guess_coefficients_{spin}.")
        original = a["results"]["orbitals"][spin]["coefficients"]
        assert (first / "data" / original["file"]).read_bytes() == (second / descriptor["file"]).read_bytes()
    shutil.rmtree(first)
    again = run(scf, second / "replay.json", b["input"])
    assert again["results"] == b["results"] and again["input"] == b["input"]
    equivalent = deepcopy(b["input"])
    equivalent["method"]["guess"]["record"]["atoms"][0]["position"]["values"][0] = "0.000e2"
    assert run(scf, second / "equivalent.json", equivalent)["results"] == b["results"]
    if kind != "binary64":
        return
    for field, replacement in (("method", "rhf" if uhf else "uhf"), ("n_alpha", 0), ("n_beta", 0)):
        invalid = deepcopy(b["input"])
        invalid["method"]["guess"]["record"][field] = replacement
        run(scf, second / "invalid.json", invalid, ("invalid_input", "method.guess.record"))
    if rohf:
        invalid = deepcopy(b["input"])
        occ = invalid["method"]["guess"]["record"]["orbitals"]["spatial"]["occupations"]
        occ[0], occ[1] = occ[1], occ[0]
        run(scf, second / "invalid.json", invalid, ("invalid_input", "method.guess.record"))
    for mutate in (lambda r: r["atoms"][0].update(atomic_number=1) if uhf or rohf else r["atoms"].reverse(),
                   lambda r: r["basis"]["shells"].reverse(),
                   lambda r: r["basis"]["data"].update(sha256="0" * 64),
                   lambda r: r["atoms"][0].update(position=False),
                   lambda r: r["orbitals"][names[-1]].update(coefficients=False),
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
    request = deepcopy(base)
    request["method"] = {"name": "wrong", "max_iterations": False}
    request["numerics"]["thresholds"] = {"energy_change": "bad"}
    run(scf, directory / "method.json", request, ("invalid_input", "method.name"))
    request["method"]["name"] = "rohf"
    run(scf, directory / "rohf-method.json", request, ("invalid_input", "method.max_iterations"))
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
    for multiplicity in (0, 2, 4):
        request = deepcopy(base)
        request["system"]["multiplicity"] = multiplicity
        for method in ("uhf", "rohf"):
            request["method"]["name"] = method
            run(scf, directory / "spin.json", request, ("invalid_input", "system.multiplicity"))
    # Same geometry, basis and electron counts do not authorize a method conversion.
    rhf = run(scf, directory / "rhf-source.json", base)
    (directory / "source-result.json").write_text(json.dumps(rhf), encoding="utf-8")
    request = deepcopy(base)
    request["method"] = {"name": "uhf", "guess": {"kind": "restart", "file": "source-result.json"}}
    run(scf, directory / "cross-method.json", request, ("invalid_input", "method.guess.file"))
    request = open_shell_request("binary64", 53, "li")
    request["method"]["max_iterations"] = 2
    run(scf, directory / "uhf-cap.json", request, ("not_converged", None))
    assert not list(directory.glob("uhf-cap.*.bin"))
    request = deepcopy(base)
    request["output"] = {"directory": "missing"}
    run(scf, directory / "missing-output.json", request, ("io_failure", "output.directory"))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("scf", type=Path)
    parser.add_argument("integrals", type=Path)
    parser.add_argument("kind")
    parser.add_argument("bits", type=int)
    parser.add_argument("--rohf", action="store_true")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as directory, localcontext() as context:
        context.prec = 240
        root = Path(directory)
        if args.rohf:
            oracle = json.loads((HERE / "rohf-oracle-values.json").read_text(encoding="utf-8"))
            uhf = json.loads((HERE / "uhf-oracle-values.json").read_text(encoding="utf-8"))
            for case in ("h", "li", "oh"):
                result = unrestricted(args.scf, args.integrals, root / case, args.kind, args.bits, case,
                                      oracle[case], rohf=True)
                # Compare the independently located same-problem branches.
                e = D(result["energy"]["total"]["value"])
                rounding = 256*D(2)**(1-args.bits)*abs(e)
                # Same reference serialization floor as the oracle test.
                assert e >= D(uhf[case]["total"]) - max(rounding, D("1e-132"))
                if case == "oh":
                    assert D(oracle[case]["total"]) > D(uhf[case]["total"])
                    if args.kind == "binary64":
                        request = open_shell_request(args.kind, args.bits, case)
                        result_u = run(args.scf, root / case / "compare-uhf.json", request)["results"]
                        e_u = D(result_u["energy"]["total"]["value"])
                        assert abs(e_u-D(uhf[case]["total"])) < rounding
                        assert e > e_u
            replay(args.scf, root / "rohf-restart", args.kind, args.bits, rohf=True)
            if args.kind == "binary64":
                for case, multiplicity in (("li", 1), ("oh", 10)):
                    request = open_shell_request(args.kind, args.bits, case)
                    request["method"]["name"] = "rohf"
                    request["system"]["multiplicity"] = multiplicity
                    error = ("invalid_input", "system.multiplicity" if case == "li" else "basis")
                    run(args.scf, root / "rohf-spin.json", request, error)
                request = open_shell_request(args.kind, args.bits, "li")
                request["method"] = {"name": "rohf", "max_iterations": 2}
                run(args.scf, root / "rohf-cap.json", request, ("not_converged", None))
                assert not list(root.glob("rohf-cap.*.bin"))
            return
        for case, right in (("h2", "H"), ("heh_plus", "He")):
            result = paired(args.scf, args.integrals, root / case, args.kind, args.bits, case, right)
            if case == "heh_plus":
                assert max(row["diis_vectors"] for row in result["results"]["iterations"]) > 1
        replay(args.scf, root, args.kind, args.bits)
        oracle = json.loads((HERE / "uhf-oracle-values.json").read_text(encoding="utf-8"))
        for case in ("h", "li", "oh"):
            unrestricted(args.scf, args.integrals, root / case, args.kind, args.bits, case, oracle[case])
        replay(args.scf, root / "uhf-restart", args.kind, args.bits, uhf=True)
        if args.kind == "binary64":
            joint_uhf_history(args.scf, args.integrals, root / "h3")
            validation(args.scf, root / "errors")
            inline_restart(args.scf, root / "inline")


if __name__ == "__main__":
    main()
