#!/usr/bin/env python3
"""Executable contract for MNDO, AM1 and PM3 (design/nddo.md, The program)."""
from copy import deepcopy
from decimal import Decimal, localcontext
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import struct
import subprocess
import sys
import tempfile

EXE, MODE, TYPE, BITS = sys.argv[1:]
EXE = Path(EXE).resolve()
BITS = int(BITS)
H2 = [("H", [0, 0, 0]), ("H", [0, 0, 0.6633])]
OH = [("O", [0, 0, 0]), ("H", [0.98, 0, 0])]
WATER = [("O", [-0.0028479002, -0.0008630677, -0.0085107093]),
         ("H", [-0.0184425626, -0.0145851582, 0.9525339595]),
         ("H", [0.897391853, 0.2654750142, -0.2150714348])]
P2 = [("P", [0.0188949672, 0.0032611768, 0.1016578764]),
      ("P", [0.0218238517, 0.0012063197, 1.816458832])]


def input_for(atoms=H2, method="mndo", charge=0, multiplicity=1, **options):
    numerics = {"scalar_type": TYPE}
    if TYPE == "mpfr":
        numerics["precision_bits"] = BITS
    return {"schema": {"name": "mahoqc-input", "version": 2},
            "system": {"geometry": {"atoms": [{"element": e, "position": p} for e, p in atoms]},
                       "charge": charge, "multiplicity": multiplicity},
            "method": {"name": method, **options}, "numerics": numerics,
            "output": {"prefix": "calc"}}


def invoke(work, doc=None, *, argument="-", error=None, env=None):
    if argument == "-":
        args = ["-"]
    else:
        args = argument
    done = subprocess.run([EXE, *args], input=None if doc is None else json.dumps(doc),
                          capture_output=True, text=True, cwd=work, env=env, timeout=20)
    assert not done.stderr, done.stderr
    output = json.loads(done.stdout)
    assert output["schema"] == {"name": "mahoqc-output", "version": 3}
    assert output["provenance"]["program"] == "mahoqc-nddo"
    assert output["status"] == ("error" if error else "success"), output
    assert done.returncode == (1 if error else 0), (done.returncode, output)
    if error:
        kind, location, text = error
        assert "results" not in output, output
        assert output["error"]["kind"] == kind, output["error"]
        assert output["error"]["location"] == location, output["error"]
        assert text in output["error"]["message"], output["error"]
    return output


def number(q, unit):
    assert q["unit"] == unit, q
    assert isinstance(q["value"], str) == (TYPE in ("binary128", "mpfr")), q
    value = Decimal(str(q["value"]))
    assert value.is_finite(), q
    return value


def close(a, b, spacing=64):
    # A few operations and shortest-roundtrip decimal output, relative to the
    # larger scale (absolute near zero). This does not set an SCF tolerance.
    assert abs(a-b) <= spacing * Decimal(2)**(1-BITS) * max(1, abs(a), abs(b)), (a, b)


def sidecar(work, desc, k):
    assert desc["shape"] == [k, k] and desc["unit"] == "dimensionless", desc
    assert desc["element_type"] == TYPE and not desc["complex"] and desc["symmetry"] == "none", desc
    data = (work / desc["file"]).read_bytes()
    assert hashlib.sha256(data).hexdigest() == desc["sha256"], desc
    if TYPE == "mpfr":
        assert len(data.splitlines()) == k*k and desc["precision_bits"] == BITS
        return [Decimal(line.decode()) for line in data.splitlines()]
    assert desc["byte_order"] == "little" and len(data) == k*k*{"binary32": 4, "binary64": 8, "binary128": 16}[TYPE]
    if TYPE in ("binary32", "binary64"):
        return list(map(Decimal, struct.unpack(f"<{k*k}{'f' if TYPE == 'binary32' else 'd'}", data)))
    numbers = []
    for i in range(0, len(data), 16):
        bits = int.from_bytes(data[i:i+16], "little")
        exponent = (bits >> 112) & 0x7fff
        assert exponent != 0x7fff
        fraction = (bits & ((1 << 112) - 1)) + ((1 << 112) if exponent else 0)
        numbers.append((-1 if bits >> 127 else 1) * Decimal(fraction) * Decimal(2)**(max(exponent, 1)-16383-112))
    return numbers


def uhf_levels_and_history(work):
    # The independently generated fixture has distinct alpha and beta levels
    # for AM1 ethyl. Use the documented binary64 fixture tolerance in hartree.
    fixture = Path(__file__).resolve().parents[3] / "modules/nddo/tests/data/nddo-reference.json"
    entry = json.loads(fixture.read_text())["species"]["AM1 | C2H5 | ethyl | 0 | 2 | UHF | lowest"]
    atoms = list(zip(entry["symbols"], entry["positions_angstrom"], strict=True))
    eh_ev = Decimal("4.3597447222060e-18") / Decimal("1.602176634e-19")
    out = invoke(work, input_for(atoms, "am1", multiplicity=2, reference="uhf"))
    for spin, expected in zip(("alpha", "beta"), entry["orbital_energies_electronvolt"], strict=True):
        levels = out["results"]["orbitals"][spin]["energies"]
        assert levels["unit"] == "hartree" and levels["shape"] == [len(expected)]
        for actual, ev in zip(levels["values"], expected, strict=True):
            target = Decimal(str(ev)) / eh_ev
            assert abs(Decimal(str(actual)) - target) < Decimal("1.5e-9"), (spin, actual, target)

    # At the second core iteration of AM1 water, the capped run exposes the
    # solver's raw residual. Scale it independently of the history serializer.
    doc = input_for(WATER, "am1", guess="core", max_iterations=2)
    failed = invoke(work, doc, error=("not_converged", None, "No start converged"))
    raw = re.search(r"energy change (\S+) MNDO1977 hartree, residual (\S+) MNDO1977 hartree$",
                    failed["error"]["message"])
    assert raw, failed["error"]
    raw_residual = Decimal(raw[2])
    assert raw_residual > Decimal("0.1")  # far from zero at this early iteration
    del doc["method"]["max_iterations"]
    row = invoke(work, doc)["results"]["iterations"][1]
    assert row["iteration"] == 2
    close(number(row["max_residual"], "hartree"), raw_residual * Decimal("27.21") / eh_ev)


def contract(work):
    for method in ("mndo", "am1", "pm3"):
        doc = input_for(method=method)
        out = invoke(work, doc)
        assert set(out) == {"schema", "status", "input", "provenance", "thresholds", "results", "warnings", "run"}
        assert out["input"]["method"] == {"name": method, "reference": "rhf", "max_iterations": 200, "guess": "all"}
        assert out["input"]["symmetry"] == {"enabled": False}
        assert out["input"]["numerics"]["thresholds"] == out["thresholds"]
        assert set(out["thresholds"]) == {"energy_change", "orbital_gradient"}
        spacing = Decimal(2)**(1-BITS)
        for key, factor, power in (("energy_change", 16, "0.8"), ("orbital_gradient", 8, "0.75")):
            expected = factor * spacing**Decimal(power)
            # The log and its exponentiation amplify a relative rounding by
            # the magnitude of the log, which is proportional to BITS.
            assert abs(Decimal(str(out["thresholds"][key])) / expected - 1) < 4*BITS*spacing
        provenance = out["provenance"]
        assert provenance["constants_set"] == "CODATA2022" and provenance["method_constants_set"] == "MNDO1977"
        assert provenance["scalar_type"]["precision_bits"] == BITS
        assert provenance["scalar_type"]["name"] == TYPE and provenance["scalar_type"]["rounding"] == "nearest_even"
        assert provenance["threads"] == {"linear_algebra": 1}
        r = out["results"]
        assert set(r) == {"energy", "heat_of_formation", "heat_of_formation_kilocalorie_per_mole", "starts",
                          "inferred_rules", "atoms", "parameter_set", "iterations", "orbitals", "densities",
                          "electron_counts"}, r.keys()
        assert provenance["data_files"] == [{**r["parameter_set"], "kind": "nddo_parameters"}]
        directory = out["run"]["data_directory"]
        assert directory["source"] == "executable", directory
        assert hashlib.sha256((Path(directory["path"]) / r["parameter_set"]["file"]).read_bytes()).hexdigest() == r["parameter_set"]["sha256"]
        assert out["warnings"] == []
        assert r["electron_counts"] == {"n_alpha": 1, "n_beta": 1}
        e = r["energy"]
        assert set(e) == {"total", "electronic", "core_repulsion", "total_electronvolt"}
        total = number(e["total"], "hartree")
        close(total, number(e["electronic"], "hartree") + number(e["core_repulsion"], "hartree"))
        # Exact defining SI ratio expressed by the CODATA 2022 values of Eh and e.
        close(number(e["total_electronvolt"], "electronvolt"),
              total * Decimal("4.3597447222060e-18") / Decimal("1.602176634e-19"))
        close(number(r["heat_of_formation_kilocalorie_per_mole"], "kilocalorie_per_mole"),
              number(r["heat_of_formation"], "hartree") * Decimal("4.3597447222060e-18") * Decimal("6.02214076e23") / 4184)
        starts = r["starts"]
        assert [s["name"] for s in starts] == ["core", "atoms", "shifted"]
        assert [s["selected"] for s in starts] == [True, False, False]
        assert all(s["converged"] for s in starts)
        close(total, number(starts[0]["total_energy"], "hartree"))
        close(total, number(r["iterations"][-1]["total_energy"], "hartree"))
        assert r["iterations"][0]["energy_change"] is None
        assert len(r["iterations"]) == starts[0]["iterations"]
        for atom in r["atoms"]:
            assert atom["core_charge"] == 1
            close(Decimal(str(atom["population"])), Decimal(1))
            close(Decimal(str(atom["net_charge"])), Decimal(0))
        orbital = r["orbitals"]["spatial"]
        assert orbital["occupations"] == [2, 0] and orbital["labels"] is None
        assert orbital["energies"]["unit"] == "hartree" and orbital["energies"]["shape"] == [2]
        c = sidecar(work, orbital["coefficients"], 2)
        p = sidecar(work, r["densities"]["total"], 2)
        for j in range(2):
            for i in range(2):
                close(p[i+j*2], 2*c[i]*c[j])
    # An ion with an empty beta block. Both density files must still be present.
    out = invoke(work, input_for(H2, "pm3", charge=1, multiplicity=2, reference="uhf", guess="core"))
    r = out["results"]
    assert r["electron_counts"] == {"n_alpha": 1, "n_beta": 0}
    close(number(r["spin_squared"], "dimensionless"), Decimal("0.75"))
    assert r["orbitals"]["alpha"]["occupations"] == [1, 0] and r["orbitals"]["beta"]["occupations"] == [0, 0]
    density = {spin: sidecar(work, r["densities"][spin], 2) for spin in ("total", "alpha", "beta")}
    for total, alpha, beta in zip(density["total"], density["alpha"], density["beta"]):
        assert beta == 0
        close(total, alpha)
    close(sum(Decimal(str(a["net_charge"])) for a in r["atoms"]), Decimal(1))
    if TYPE == "binary64":
        uhf_levels_and_history(work)
    doc = input_for(guess="core")
    requested = {"energy_change": "1e-8", "orbital_gradient": "2e-8"}
    doc["numerics"]["thresholds"] = requested
    out = invoke(work, doc)
    assert out["input"]["numerics"]["thresholds"] == requested
    for key, value in requested.items():
        assert abs(Decimal(str(out["thresholds"][key])) / Decimal(value) - 1) < 2*Decimal(2)**(1-BITS)


def restart(work):
    source = work / "source"
    source.mkdir()
    (source / "arrays").mkdir()
    # Heteronuclear so the test can detect changed order. Use a nondegenerate UHF
    # doublet with nonempty beta orbitals to exercise both occupied blocks.
    base = input_for(OH, "am1", multiplicity=2, reference="uhf", guess="core")
    base["output"] = {"directory": "arrays", "prefix": "original"}
    first = invoke(source, base)
    file = source / "output.json"
    file.write_text(json.dumps(first))
    doc = deepcopy(base)
    doc["output"] = {"prefix": "restart"}
    doc["method"]["guess"] = {"kind": "restart", "file": "source/output.json"}
    same = invoke(work, doc)
    assert [s["name"] for s in same["results"]["starts"]] == ["restart"]
    close(number(same["results"]["energy"]["total"], "hartree"), number(first["results"]["energy"]["total"], "hartree"))
    moved = deepcopy(doc)
    moved["system"]["geometry"]["atoms"][1]["position"] = [1.08, 0, 0]
    second = invoke(work, moved)
    assert second["results"]["energy"]["total"] != same["results"]["energy"]["total"]
    assert second["results"]["starts"][0]["name"] == "restart"
    replay = second["input"]
    assert set(replay["method"]["guess"]) == {"kind", "record"}
    assert invoke(work, replay)["results"] == second["results"]
    if TYPE != "binary64":
        return
    rhf = input_for(guess="core")
    (work / "rhf.json").write_text(json.dumps(invoke(work, rhf)))
    rhf["method"]["guess"] = {"kind": "restart", "file": "rhf.json"}
    out = invoke(work, rhf)
    assert list(out["results"]["orbitals"]) == ["spatial"]
    assert (work / "calc.guess_coefficients_spatial.bin").is_file()
    assert [s["name"] for s in out["results"]["starts"]] == ["restart"]

    def refuses(edit, text):
        changed = deepcopy(first)
        edit(changed)
        file.write_text(json.dumps(changed))
        invoke(work, doc, error=("invalid_input", "method.guess", text))

    for key, bad, message in (("name", "mndo", "method"), ("reference", "rhf", "reference")):
        def alter(s):
            s["input"]["method"][key] = bad
            if key == "name":
                s["results"]["parameter_set"]["name"] = bad
                s["provenance"]["data_files"][0]["name"] = bad
        refuses(alter, f"Restart {message} differs")
    for key, value in (("charge", 1), ("multiplicity", 4)):
        refuses(lambda s: s["input"]["system"].__setitem__(key, value), f"Restart {key} differs")
    refuses(lambda s: s["input"]["system"]["geometry"]["atoms"].reverse(), "element order differs")
    def wrong_digest(s):
        s["results"]["parameter_set"]["sha256"] = s["provenance"]["data_files"][0]["sha256"] = "0"*64

    refuses(wrong_digest, "SHA-256 differs")
    refuses(lambda s: s["provenance"]["data_files"][0].__setitem__("sha256", "0"*64), "disagrees with its provenance")
    refuses(lambda s: s["provenance"].__setitem__("program", "mahoqc-scf"), "successful version-3 mahoqc-nddo")
    refuses(lambda s: s.update(status="error"), "successful version-3 mahoqc-nddo")
    refuses(lambda s: s["results"]["orbitals"]["alpha"]["occupations"].reverse(), "occupations")
    refuses(lambda s: s["results"]["orbitals"]["alpha"]["coefficients"].__setitem__("shape", [4, 4]), "shape")
    refuses(lambda s: s["results"]["orbitals"]["alpha"]["coefficients"].__setitem__("file", "missing.bin"), "missing.bin")
    desc = first["results"]["orbitals"]["alpha"]["coefficients"]
    path = source / "arrays" / desc["file"]
    data = path.read_bytes()
    zero = bytes(8*desc["shape"][0]) + data[8*desc["shape"][0]:]
    path.write_bytes(zero)
    refuses(lambda s: None, "SHA-256")

    def checksum(s, bytes_):
        s["results"]["orbitals"]["alpha"]["coefficients"]["sha256"] = hashlib.sha256(bytes_).hexdigest()

    refuses(lambda s: checksum(s, zero), "overlap metric")
    nan = struct.pack("<d", float("nan")) + data[8:]
    path.write_bytes(nan)
    refuses(lambda s: checksum(s, nan), "not finite")


def errors(work):
    def check(kind, key, text, *, atoms=H2, method="mndo", charge=0, mult=1, edit=None, **options):
        doc = input_for(atoms, method, charge, mult, **options)
        if edit:
            edit(doc)
        invoke(work, doc, error=(kind, key, text))

    invalid = "invalid_input"
    unsupported = "unsupported"
    invoke(work, argument=[], error=(invalid, None, "usage:"))
    check(invalid, "schema.version", "version", edit=lambda d: d["schema"].__setitem__("version", 1))
    check(invalid, "method", "requires", edit=lambda d: d.pop("method"))
    check(invalid, "method.name", "Missing", edit=lambda d: d["method"].pop("name"))
    check(invalid, "method.name", "Unknown", method="PM3")
    check(unsupported, "method.name", "not available yet", method="pm6")
    check(invalid, "basis", "fixes its basis", edit=lambda d: d.update(basis={"name": "sto-3g"}))
    check(unsupported, "symmetry.enabled", "off", edit=lambda d: d.update(symmetry={"enabled": True}))
    check(invalid, "symmetry.enabled", "Missing", edit=lambda d: d.update(symmetry={}))
    check(invalid, "method.reference", "explicit", charge=1, mult=2)
    check(invalid, "method.reference", "rhf or uhf", reference="rohf")
    check(invalid, "system.multiplicity", "singlet", charge=1, mult=2, reference="rhf")
    check(invalid, "method.max_iterations", "at least 2", max_iterations=1)
    check(invalid, "method.guess", "Unknown", guess="sad")
    check(invalid, "method.guess", "requires a file", guess="restart")
    check(invalid, "method.guess", "exactly one", guess={"kind": "restart", "file": "x", "record": {}})
    check(invalid, "method.guess", "not-there.json", guess={"kind": "restart", "file": "not-there.json"})
    check(invalid, "method.extra", "Unknown", extra=True)
    check(invalid, "numerics.thresholds.energy_change", "positive", edit=lambda d: d["numerics"].update(thresholds={"energy_change": 0}))
    check(invalid, "numerics.thresholds.overlap_eigenvalue", "Unknown", edit=lambda d: d["numerics"].update(thresholds={"overlap_eigenvalue": 0.01}))
    for symbol in ("Ne", "Fe"):
        check(unsupported, "system.geometry.atoms[1].element",
              f"Atom 2 is {symbol}, which mndo does not have; its elements are H, B, C, N, O, F",
              atoms=[H2[0], (symbol, [1, 0, 0]), H2[1]])
    (work / "unsupported.xyz").write_text("3\nUnsupported atom\nH 0 0 0\n  Ne 1 0 0\nH 0 0 1\n")
    check(unsupported, "system.geometry.file",
          "unsupported.xyz, line 4, column 3: Atom 2 is Ne, which mndo does not have; its elements are H, B, C, N, O, F",
          edit=lambda d: d["system"].update(geometry={"file": "unsupported.xyz"}))
    for distance in (1e-200, 1e200, 7e153):
        check(invalid, "system.geometry", "1 and 2", atoms=[H2[0], ("H", [distance, 0, 0])])
    check(invalid, "system.charge", "sum of the core charges", atoms=[("O", [0, 0, 0])], charge=8)
    check(invalid, "system.charge", "only 2 functions", charge=-4)
    check(invalid, "system.multiplicity", "the system has 6", atoms=[("O", [0, 0, 0])], mult=9, reference="uhf")
    check(invalid, "system.multiplicity", "only 2 functions", charge=-2, mult=3, reference="uhf")
    check("not_converged", None, "No start converged", atoms=WATER, method="am1", max_iterations=2)
    check("io_failure", "output.directory", "missing", edit=lambda d: d["output"].update(directory="missing"))


def rules(work):
    def ids(atoms, method, expected, **opts):
        r = invoke(work, input_for(atoms, method, **opts))["results"]["inferred_rules"]
        assert {v["id"]: v["kind"] for v in r} == expected and len(r) == len(expected), r
        assert all(set(v) == {"id", "kind", "message"} and v["message"].endswith(".") for v in r)

    i, c = "inferred", "choice"
    ids(H2, "mndo", {})
    ids(WATER, "mndo", {"U-02": i})
    ids(WATER, "am1", {"U-03": i, "U-13": i, "U-23": i})
    ids([("N", [0, 0, 0]), ("H", [1, 0, 0])], "am1", {"U-03": i, "U-13": i, "U-23": i})
    ids(H2, "am1", {"U-13": i, "U-23": i})
    ids([("H", [0, 0, 0])], "am1", {"U-13": i}, multiplicity=2, reference="uhf")
    ids([("Cl", [0, 0, 0]), ("H", [1.27, 0, 0])], "pm3",
        {"U-01": i, "U-05": c, "U-13": c, "U-23": i})
    ids(P2, "pm3", {"U-05": c, "U-13": c, "U-23": i})
    ids(H2, "pm3", {"U-13": c, "U-23": i})


def starts(work):
    doc = input_for(P2, "pm3", max_iterations=12)
    full = invoke(work, doc)
    rows = full["results"]["starts"]
    assert [r["name"] for r in rows] == ["core", "atoms", "shifted"]
    assert [r["converged"] for r in rows] == [True, True, False]
    assert [r["selected"] for r in rows] == [False, True, False]
    assert rows[2]["iterations"] == 12 and rows[2]["shifted_steps"] == 6
    assert rows[2]["total_energy"] is None and "did not converge after 6 iterations" in rows[2]["message"]
    assert len(full["warnings"]) == 2, full["warnings"]
    assert "different solutions" in full["warnings"][0] and "core " in full["warnings"][0] and "atoms " in full["warnings"][0]
    assert "in hartree:" in full["warnings"][0]  # converged energies are already converted
    assert full["warnings"][1] == 'The start "shifted" failed: ' + rows[2]["message"]
    assert re.search(r"energy change \S+ MNDO1977 hartree, residual \S+ MNDO1977 hartree$", rows[2]["message"])
    core, atoms = (number(row["total_energy"], "hartree") for row in rows[:2])
    assert core-atoms > Decimal("0.1")  # well below the observed 0.237 hartree separation
    for row in rows[:2]:
        doc["method"]["guess"] = row["name"]
        assert invoke(work, doc)["results"]["starts"][0]["total_energy"] == row["total_energy"]
    doc["method"].update(guess="shifted", max_iterations=200)
    shifted = invoke(work, doc)["results"]["starts"][0]
    assert shifted["converged"] and shifted["shifted_steps"] > 0
    close(number(shifted["total_energy"], "hartree"), atoms)
    # Free, partially filled p levels tie in the unperturbed atomic start.
    amb = invoke(work, input_for([("O", [0, 0, 0])], "am1", guess="atoms"))
    assert amb["results"]["starts"][0]["ambiguous"] and "eigensolver decided" in amb["warnings"][0]


def data(work):
    assert "MAHOQC_NDDO_DATA_DIR" not in os.environ
    built = invoke(work, input_for())
    base = Path(built["run"]["data_directory"]["path"])
    # A relocated executable and the same relative data path, without build-tree lookup.
    relative = Path(os.path.relpath(base.resolve(), EXE.parent))
    root = work / "relocated"
    bindir = root / Path(*(["bin"] * (sum(p == ".." for p in relative.parts) or 1)))
    bindir.mkdir(parents=True)
    destination = (bindir / relative).resolve()
    shutil.copytree(base, destination)
    relocated = bindir / EXE.name
    shutil.copy2(EXE, relocated)
    result = subprocess.run([relocated, "-"], cwd=work, input=json.dumps(input_for()),
                            text=True, capture_output=True, timeout=20)
    assert result.returncode == 0, result.stderr or result.stdout
    assert json.loads(result.stdout)["results"] == built["results"]
    fixture = work / "fixture"
    shutil.copytree(base / "mndo", fixture / "mndo")
    env = os.environ | {"MAHOQC_NDDO_DATA_DIR": str(fixture)}
    assert invoke(work, input_for(), env=env)["run"]["data_directory"] == {"path": str(fixture), "source": "environment"}
    file = fixture / "mndo" / "mndo.json"
    provenance = file.with_suffix(".provenance.json")
    raw = file.read_bytes()
    stop = ("io_failure", "method.name")
    file.unlink()
    invoke(work, input_for(), env=env, error=(*stop, "mndo.json"))
    file.write_bytes(raw + b" ")
    invoke(work, input_for(), env=env, error=(*stop, "SHA-256"))
    ref = json.loads(provenance.read_text())

    def rewrite(content):
        file.write_bytes(content)
        ref["sha256"] = hashlib.sha256(content).hexdigest()
        provenance.write_text(json.dumps(ref))

    rewrite(b"[")
    invoke(work, input_for(), env=env, error=(*stop, "mndo.json"))
    # No shipped set lacks a verified heat. Remove it in a separate, valid set.
    doc = json.loads(raw)
    doc["atomic_heats"] = [a for a in doc["atomic_heats"] if a["symbol"] != "H"]
    rewrite(json.dumps(doc).encode())
    missing = invoke(work, input_for(), env=env)["results"]
    assert missing["energy"] == built["results"]["energy"]
    assert missing["heat_of_formation"] is None and missing["heat_of_formation_kilocalorie_per_mole"] is None
    assert missing["heat_of_formation_note"] == "No verified atomic heat of formation for: H"
    invoke(work, input_for(), env=env | {"MAHOQC_NDDO_DATA_DIR": "relative"}, error=(*stop, "absolute"))


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="mahoqc-nddo-") as directory, localcontext() as context:
        context.prec = 180
        {"contract": contract, "restart": restart, "errors": errors, "rules": rules,
         "starts": starts, "data": data}[MODE](Path(directory))
