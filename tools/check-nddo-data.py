#!/usr/bin/env python3
"""Check the parameter files of MNDO, AM1 and PM3 in modules/nddo/data.

docs/design/nddo.md, "Parameter sets". Rules, by the name used in the messages:

  schema      names, versions, members and units are those of the design
  digits      every parameter is a decimal string with the number of decimals of its source, signs are possible
  complete    the elements of the method are there, each once, with every number that it needs, and a heat
  electrons   core charge, quantum numbers and configuration belong to the element
  hash        the SHA-256 of the provenance record is that of the data file
  provenance  every block names a source and a DOI of the bibliography, a place, units, both readers and the owner decision;
              the blocks cover every number of every element; no absolute path
  integrals   AM1 has the one-center integrals of MNDO
  printed     MNDO gives the additive terms, charge separations and energies of atoms printed in its paper, within half a unit of
              the last digit (NDI-EQ-002, NDI-EQ-003, MND-EQ-102, MND-EQ-103). For N this check uses the historical h_pp = 0.70 eV
  reading     with --transcription SET=FILE (repeatable): a list kept elsewhere, tab-separated with the columns element, parameter
              and value, has the same digits. Two independent lists are the check of the transcription

Standard library only. --self-test plants one fault for each rule and requires that the rule finds it.
Usage: check-nddo-data.py [--data DIRECTORY] [--transcription SET=FILE ...] [--self-test]
Exit status: 0 valid, 1 problems, 2 usage.
"""

from __future__ import annotations

import argparse
import copy
import csv
import hashlib
import json
import re
import sys
import tempfile
from decimal import Decimal, getcontext
from pathlib import Path

getcontext().prec = 40
ROOT = Path(__file__).resolve().parent.parent
ELEMENTS = {"mndo": "H B C N O F", "am1": "H C N O", "pm3": "H C N O F Al Si P S Cl Br I"}
GAUSSIANS = {"mndo": {}, "am1": {"H": 3, "C": 4, "N": 3, "O": 2}, "pm3": dict.fromkeys(ELEMENTS["pm3"].split(), 2)}
# principal quantum number of the valence shell, valence electrons
SHELL = {"H": (1, 1), "B": (2, 3), "C": (2, 4), "N": (2, 5), "O": (2, 6), "F": (2, 7), "Al": (3, 3), "Si": (3, 4), "P": (3, 5),
         "S": (3, 6), "Cl": (3, 7), "Br": (4, 7), "I": (5, 7)}
UNITS = {"u": "electronvolt", "beta": "electronvolt", "g": "electronvolt", "zeta": "reciprocal_bohr", "alpha": "reciprocal_angstrom",
         "gaussian_b": "reciprocal_angstrom_squared", "gaussian_c": "angstrom"}
INTEGRALS = ("g_ss", "g_sp", "g_pp", "g_p2", "h_sp")
NUMBER = re.compile(r"-?(0|[1-9][0-9]*)\.([0-9]+)")
ABSOLUTE = re.compile(r"(?<![A-Za-z0-9.])/[A-Za-z]+/")
# Dewar and Thiel (1977), table IV, p. 4905: energy of the atom (eV), D1, D2, rho0, rho1, rho2 (angstrom)
PRINTED = {
    "H": ("-11.906276", None, None, "0.560345", None, None),
    "B": ("-64.315950", "0.506893", "0.430113", "0.679822", "0.539446", "0.476128"),
    "C": ("-120.500606", "0.427284", "0.362563", "0.588660", "0.430254", "0.395734"),
    "N": ("-202.581201", "0.338616", "0.287325", "0.529751", "0.337322", "0.324853"),
    "O": ("-317.868506", "0.282894", "0.240043", "0.466882", "0.275822", "0.278628"),
    "F": ("-476.683781", "0.268138", "0.227522", "0.425492", "0.243849", "0.255793")}
BOHR, HARTREE = Decimal("0.529167"), Decimal("27.21")  # PM6-EQ-001
HALF = Decimal("0.0000005")


def unique(items):
    result = dict(items)
    if len(result) != len(items):
        raise ValueError("a member occurs twice")
    return result


def numbers(element: dict) -> dict[str, str]:
    """Every parameter of an element under a flat name."""
    flat = {f"{name}_{shell}": value for name in ("u", "beta", "zeta") for shell, value in element[name].items()}
    flat |= {name: element[name] for name in (*INTEGRALS, "alpha") if name in element}
    for k, term in enumerate(element["gaussians"], 1):
        flat |= {f"{name}{k}": term[name] for name in "abc"}
    return flat


def decimals(name: str, parameter: str, symbol: str) -> int:
    if parameter in INTEGRALS and name != "pm3":
        return 3 if symbol == "H" else 2
    return 6


def check_element(name: str, element: dict) -> list[str]:
    symbol, found = element["symbol"], []
    hydrogen = symbol == "H"
    shells = {"s"} if hydrogen else {"s", "p"}
    members = {"symbol", "core_charge", "n", "ground_configuration", "u", "beta", "zeta", "alpha", "gaussians",
               *(INTEGRALS[:1] if hydrogen else INTEGRALS)}
    if set(element) != members or any(set(element[k]) != shells for k in ("n", "ground_configuration", "u", "beta", "zeta")):
        return [f"complete: {symbol} has members missing or too many"]
    if len(element["gaussians"]) != GAUSSIANS[name].get(symbol, 0) or any(set(t) != set("abc") for t in element["gaussians"]):
        return [f"complete: {symbol} has the wrong Gaussian terms"]
    n, valence = SHELL[symbol]
    configuration = {"s": 1} if hydrogen else {"s": 2, "p": valence - 2}
    if element["core_charge"] != valence or element["ground_configuration"] != configuration or set(element["n"].values()) != {n}:
        found.append(f"electrons: {symbol}")
    for parameter, text in numbers(element).items():
        match = NUMBER.fullmatch(text) if isinstance(text, str) else None
        if not match or len(match[2]) != decimals(name, parameter, symbol):
            found.append(f"digits: {symbol} {parameter} is {text!r}")
        elif parameter[:2] in ("u_", "be") and Decimal(text) >= 0 or not re.match("u_|beta|a[0-9]", parameter) and Decimal(text) <= 0:
            found.append(f"digits: {symbol} {parameter} has the wrong sign")
    return found


def check_printed(elements: dict[str, dict]) -> list[str]:
    found = []

    def compare(symbol, what, value, text):
        if text is not None and abs(value - Decimal(text)) > HALF:
            found.append(f"printed: {symbol} {what} is {value:.8f}, printed {text}")

    def between(symbol, what, function, rho, d, text):
        """The integral falls with rho: the value of the file must lie between those of both ends of the rounding."""
        low, high = function(Decimal(rho) + HALF, d), function(Decimal(rho) - HALF, d)
        if not low <= Decimal(text) <= high:
            found.append(f"printed: {symbol} {what} is {text}, the printed additive term gives {low:.6f} to {high:.6f}")

    k = BOHR * HARTREE
    for symbol, (energy, d1, d2, rho0, rho1, rho2) in PRINTED.items():
        e = elements[symbol]
        between(symbol, "g_ss", lambda r, _: k / (2 * r), rho0, None, e["g_ss"])
        u_s = Decimal(e["u"]["s"])
        if symbol == "H":
            compare(symbol, "energy of the atom", u_s, energy)
            continue
        zeta = Decimal(e["zeta"]["s"])
        exact1 = (Decimal(25) / 12).sqrt() / zeta * BOHR      # NDI-EQ-002 for n = 2 and equal exponents
        exact2 = (Decimal(3) / 2).sqrt() / zeta * BOHR        # NDI-EQ-003
        compare(symbol, "D1", exact1, d1)
        compare(symbol, "D2", exact2, d2)
        g_ss, g_sp, g_pp, g_p2, h_sp = (Decimal(e[name]) for name in INTEGRALS)
        h_pp = Decimal("0.70") if symbol == "N" else (g_pp - g_p2) / 2
        between(symbol, "h_sp", lambda r, d: k / 4 * (1 / r - 1 / (r * r + d * d).sqrt()), rho1, exact1, h_sp)
        between(symbol, "h_pp", lambda r, d: k / 8 * (1 / r - 2 / (r * r + d * d).sqrt() + 1 / (r * r + 2 * d * d).sqrt()),
                rho2, exact2, h_pp)
        # NDO-EQ-010 as a sum over pairs of electrons: s alpha and beta, p functions alpha first
        p = [(i % 3, i // 3) for i in range(e["ground_configuration"]["p"])]
        total = 2 * u_s + len(p) * (Decimal(e["u"]["p"]) + 2 * g_sp - h_sp) + g_ss
        for i, (a, s) in enumerate(p):
            for b, t in p[:i]:
                total += g_pp if a == b else g_p2 - (h_pp if s == t else 0)
        compare(symbol, "energy of the atom", total, energy)
    return found


def check_record(name: str, record: dict, raw: bytes, symbols: list[str], bibliography: str) -> list[str]:
    found = []
    members = {"schema", "name", "file", "sha256", "date", "blocks", "corrections", "not_printed", "other_programs", "decision"}
    if (set(record) != members or record["schema"] != {"name": "mahoqc-nddo-parameters-provenance", "version": 1} or
            record["name"] != name or record["file"] != f"{name}.json"):
        return ["schema: the provenance record"]
    if record["sha256"] != hashlib.sha256(raw).hexdigest():
        found.append("hash: the SHA-256 of the record is not that of the data file")
    covered: dict[str, set[str]] = {}
    for block in record["blocks"]:
        if any(not block.get(key) for key in ("content", "elements", "source", "doi", "place", "units_as_printed", "entered_by", "seen_again_by")):
            found.append("provenance: a block is not complete")
            continue
        entry = bibliography.partition(f'<a id="{block["source"]}"></a>')[2].partition('<a id="')[0]
        if f"`{block['doi']}`" not in entry:
            found.append(f"provenance: {block['source']} with {block['doi']} is not in the bibliography")
        for symbol in block["elements"]:
            covered.setdefault(symbol, set()).update(block["content"].split(", "))
    for symbol in symbols:
        has = covered.get(symbol, set())
        needed = {"u", "zeta", "beta", "alpha", "atomic_heats"} | ({"gaussians"} if GAUSSIANS[name] else set())
        if not needed <= has or not ({"g", "h"} <= has or set(INTEGRALS) <= has):
            found.append(f"provenance: no source for every number of {symbol}")
    if "2027-01-01" not in record["decision"] or not re.fullmatch(r"[0-9]{4}-[0-9]{2}-[0-9]{2}", record["date"]):
        found.append("provenance: date or owner decision")
    if ABSOLUTE.search(json.dumps(record)):
        found.append("provenance: absolute path of a file")
    if name == "mndo" and [(c["element"], c["value"], c["printed"], c["stored"]) for c in record["corrections"]] != [
            ("O", "u.s", "-99.643.09", "-99.644309")]:
        found.append("provenance: the correction of O")
    return found


def check(files: dict[str, tuple[bytes, bytes]], bibliography: str) -> list[str]:
    problems, sets = [], {}
    for name, (raw, record_raw) in files.items():
        try:
            data = json.loads(raw, object_pairs_hook=unique)
            record = json.loads(record_raw, object_pairs_hook=unique)
            found = []
            if (set(data) != {"schema", "name", "units", "elements", "atomic_heats"} or data["name"] != name or data["units"] != UNITS or
                    data["schema"] != {"name": "mahoqc-nddo-parameters", "version": 1}):
                found.append("schema: the data file")
            symbols = [element["symbol"] for element in data["elements"]]
            heats = [heat["symbol"] for heat in data["atomic_heats"]]
            if symbols != ELEMENTS[name].split() or heats != symbols:
                found.append("complete: elements or heats are missing, in another order or too many")
            else:
                for element in data["elements"]:
                    found += check_element(name, element)
                for heat in data["atomic_heats"]:
                    if (set(heat) != {"symbol", "value", "unit", "source"} or heat["unit"] != "kilocalorie_per_mole" or
                            not NUMBER.fullmatch(heat["value"]) or f'<a id="{heat["source"]}"></a>' not in bibliography):
                        found.append(f"complete: heat of {heat['symbol']}")
                sets[name] = {element["symbol"]: element for element in data["elements"]}
            found += check_record(name, record, raw, symbols, bibliography)
        except (ValueError, KeyError, TypeError, AttributeError) as error:
            found = [f"schema: cannot be read ({type(error).__name__}: {error})"]
        problems += [f"{name}: {text}" for text in found]
    if not problems:
        problems += [f"mndo: {text}" for text in check_printed(sets["mndo"])]
        problems += [f"am1: integrals: {symbol} {k} is not that of MNDO" for symbol, element in sets["am1"].items()
                     for k in INTEGRALS if element.get(k) != sets["mndo"][symbol].get(k)]
    return problems


ALIASES = {"u_ss": "u_s", "u_pp": "u_p", **{f"{old}{k}": f"{new}{k}" for k in range(1, 5) for old, new in zip("klm", "abc")}}


def compare_list(name: str, data: dict, path: Path) -> tuple[int, list[str]]:
    """The rule "reading". Values that the file does not have (derived ones, the damaged print of O) are skipped."""
    have = {(e["symbol"], k): v for e in data["elements"] for k, v in numbers(e).items()}
    have |= {(h["symbol"], "h_f"): h["value"] for h in data["atomic_heats"]}
    seen, found = set(), []
    with path.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            parameter = row["parameter"].lower()
            names = {"zeta": ["zeta_s", "zeta_p"], "beta_sp": ["beta_s", "beta_p"]}.get(parameter, [ALIASES.get(parameter, parameter)])
            for key in ((row["element"], k) for k in names):
                if key not in have or (name, *key) == ("mndo", "O", "u_s"):
                    continue
                seen.add(key)
                if have[key] != row["value"]:
                    found.append(f"{name}: reading: {key[0]} {key[1]} is {have[key]}, the list has {row['value']}")
    return len(seen), found


def read(directory: Path) -> dict[str, tuple[bytes, bytes]]:
    return {name: ((directory / name / f"{name}.json").read_bytes(), (directory / name / f"{name}.provenance.json").read_bytes())
            for name in ELEMENTS}


def self_test(files: dict[str, tuple[bytes, bytes]], bibliography: str) -> list[str]:
    """One fault for each rule. A changed data file gets a new hash, so that its own rule has to find the fault."""

    def planted(name, change=None, change_record=None, rehash=True):
        data, record = (json.loads(part) for part in files[name])
        if change:
            change(data)
        raw = json.dumps(data).encode()
        if rehash:
            record["sha256"] = hashlib.sha256(raw).hexdigest()
        if change_record:
            change_record(record)
        return {**files, name: (raw, json.dumps(record).encode())}

    def put(symbol, *path_value):
        def change(data):
            target = next(e for e in data["elements"] if e["symbol"] == symbol)
            for key in path_value[:-2]:
                target = target[key]
            target[path_value[-2]] = path_value[-1]
        return change

    faults = {
        "schema": planted("pm3", lambda d: d["units"].update(zeta="reciprocal_angstrom")),
        "digits": planted("pm3", put("Cl", "g_pp", "7.52222")),
        "complete": planted("am1", lambda d: d["elements"].pop()),
        "electrons": planted("pm3", put("Br", "n", "p", 5)),
        "hash": planted("am1", put("C", "alpha", "2.648275"), rehash=False),
        "provenance": planted("am1", None, lambda r: r["blocks"].pop(1)),
        "integrals": planted("am1", put("O", "g_p2", "12.34")),
        "printed: O energy": planted("mndo", put("O", "u", "s", "-99.643309")),
        "printed: N h_sp": planted("mndo", put("N", "h_sp", "3.15")),
        "printed: F D1": planted("mndo", put("F", "zeta", "s", "2.848497")),
    }
    missed = []
    for rule, changed in faults.items():
        problems = check(changed, bibliography)
        wanted = rule.split(" ")
        if not any(wanted[0].rstrip(":") + ":" in p and all(word in p for word in wanted[1:]) for p in problems):
            missed.append(f"self-test: the fault for {rule!r} was not found: {problems}")
    # the rule "reading"
    data = json.loads(files["pm3"][0])
    other = copy.deepcopy(data)
    other["elements"][1]["h_sp"] = "2.290908"
    with tempfile.TemporaryDirectory() as scratch:
        path = Path(scratch) / "list.tsv"
        path.write_text("element\tparameter\tvalue\n" + "".join(
            f"{e['symbol']}\t{k}\t{v}\n" for e in data["elements"] for k, v in numbers(e).items()), encoding="utf-8")
        if compare_list("pm3", data, path)[1] or not compare_list("pm3", other, path)[1]:
            missed.append("self-test: the rule reading")
    print(f"self-test: {len(faults) + 1} faults planted, {len(missed)} not found")
    return missed


def main(arguments: list[str]) -> int:
    parser = argparse.ArgumentParser(prog="check-nddo-data", description=__doc__.split("\n", 1)[0])
    parser.add_argument("--data", type=Path, default=ROOT / "modules/nddo/data")
    parser.add_argument("--transcription", action="append", default=[], metavar="SET=FILE")
    parser.add_argument("--self-test", action="store_true")
    options = parser.parse_args(arguments)
    bibliography = (ROOT / "docs/references/bibliography.md").read_text(encoding="utf-8")
    files = read(options.data)
    problems = check(files, bibliography)
    for item in options.transcription:
        name, _, path = item.partition("=")
        if name not in ELEMENTS:
            parser.error(f"unknown set {name}")
        count, found = compare_list(name, json.loads(files[name][0]), Path(path))
        print(f"{name}: {count} values compared with a transcription")
        problems += found
    if options.self_test and not problems:
        problems += self_test(files, bibliography)
    for problem in problems:
        print(f"ERROR {problem}")
    for name, (raw, _) in files.items():
        print(f"{name}: {hashlib.sha256(raw).hexdigest()}")
    print(f"check-nddo-data: {len(files)} sets, {len(problems)} problem(s)")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
