#!/usr/bin/env python3
"""Check the list of printed values for MNDO, AM1, PM3 and PM6.

docs/verification/nddo-cases.tsv, described in docs/verification/nddo.md
("Cases"). Rules, by the name used in the messages:

  ascii      the file is ASCII and ends with a newline
  columns    the header and the number of fields are right, no field is empty
  id         the id is METHOD-NNN and unique
  values     method, test, reference, status, trial and unit have allowed values
  number     printed, sum_of and limit are decimal numbers, the limit is positive
  sum        printed is the sum of the two numbers of sum_of, if there are any
  elements   the formula can be read and its elements belong to the method
  electrons  charge and multiplicity are possible for the valence electrons and
             functions, and agree with the reference
  source     the source is an anchor of the bibliography, the place has a page
             or a table, and the row where the table has rows
  status     required cases were met in the trial calculations, holdouts were
             not calculated, diagnostics were
  twice      no value is listed twice, no holdout is a calculated species
  holdouts   at least 8 for MNDO, AM1 and PM3 and 12 for PM6

No value is compared with a calculation. Standard library only.
Usage: check-nddo-cases.py [--cases FILE]. Exit status: 0 valid, 1 problems, 2 usage.
"""

from __future__ import annotations

import argparse
import re
import sys
from collections import Counter
from decimal import Decimal
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
COLUMNS = ("id method test formula isomer charge multiplicity reference solution observable printed sum_of unit "
           "source place geometry limit status trial note").split()
HOLDOUTS = {"MNDO": 8, "AM1": 8, "PM3": 8, "PM6": 12}
# Valence electrons of the neutral atom; 6 for Ne, Ar, Kr and Xe (docs/notes/nddo/m14-pm6-notes.md, point 8).
VALENCE = {symbol: count for count, symbols in {
    1: "H Li Na K Rb Cs", 2: "He Be Mg Ca Sr Ba Zn Cd Hg", 3: "B Al Ga In Tl", 4: "C Si Ge Sn Pb",
    5: "N P Bi", 6: "O S Ne Ar Kr Xe", 7: "F Cl Br I"}.items() for symbol in symbols.split()}
PM6 = set(VALENCE) - set("Al Si P S Cl Br I".split())
ELEMENTS = {"MNDO": set("H B C N O F".split()), "AM1": set("H C N O".split()),
            "PM3": set("H C N O F Al Si P S Cl Br I".split()), "PM6": PM6}
TESTS = {method: {f"T{k}" for k in range(8)} if method == "PM6" else {f"M{k}" for k in range(1, 9)}
         for method in HOLDOUTS}
UNITS = {"heat_of_formation": "kilocalorie_per_mole", "bond_length": "angstrom", "rho0": "angstrom",
         "rho1": "angstrom", "rho2": "angstrom", "u_s": "electronvolt"}
TRIALS = {"required": {"met"}, "holdout": {"not_calculated"}, "diagnostic": {"met", "missed"}}
NUMBER = re.compile(r"-?[0-9]+\.[0-9]+")
TERM = re.compile(r"([A-Z][a-z]?)([1-9][0-9]*)?")


def composition(formula: str) -> Counter[str] | None:
    atoms: Counter[str] = Counter()
    for symbol, count in TERM.findall(formula):
        atoms[symbol] += int(count or 1)
    return atoms if atoms and TERM.sub("", formula) == "" else None


def check_row(row: dict[str, str], anchors: set[str]) -> list[str]:
    found = []
    method, reference, observable = row["method"], row["reference"], row["observable"].split(" ")[0]
    if method not in HOLDOUTS:
        return [f"values: unknown method {method}"]
    if not re.fullmatch(re.escape(method) + r"-[0-9]{3}", row["id"]):
        found.append("id: not METHOD-NNN")
    if (not set(row["test"].split(",")) <= TESTS[method] or
            reference not in ("RHF", "UHF", "half-electron", "none") or row["status"] not in TRIALS or
            row["trial"] not in set().union(*TRIALS.values()) or UNITS.get(observable) != row["unit"]):
        found.append("values: test, reference, status, trial or unit is not allowed")
    parts = [] if row["sum_of"] == "-" else row["sum_of"].split(" ")
    if not all(NUMBER.fullmatch(text) for text in [row["printed"], row["limit"], *parts]) or len(parts) not in (0, 2):
        found.append("number: printed, sum_of or limit is no decimal number")
    else:
        if Decimal(row["limit"]) <= 0:
            found.append("number: the limit is not positive")
        if parts and sum(map(Decimal, parts)) != Decimal(row["printed"]):
            found.append("sum: printed is not the sum of sum_of")
    atoms = composition(row["formula"])
    if atoms is None or not set(atoms) <= ELEMENTS[method]:
        found.append("elements: the formula is wrong or has an element the method does not have")
    elif not re.fullmatch(r"-?[0-9]+", row["charge"]) or not re.fullmatch(r"[1-9][0-9]*", row["multiplicity"]):
        found.append("electrons: charge or multiplicity is no integer")
    else:
        electrons = sum(VALENCE[symbol] * count for symbol, count in atoms.items()) - int(row["charge"])
        unpaired = int(row["multiplicity"]) - 1
        functions = sum(count if symbol == "H" else 4 * count for symbol, count in atoms.items())
        if (electrons < 1 or unpaired > electrons or (electrons - unpaired) % 2 or
                electrons + unpaired > 2 * functions):
            found.append("electrons: charge and multiplicity are not possible")
        if (reference == "RHF" and unpaired) or (reference == "half-electron" and not unpaired):
            found.append("electrons: the multiplicity does not fit the reference")
    if row["source"] not in anchors:
        found.append("source: no such anchor in the bibliography")
    if not re.fullmatch(r"(p\. [0-9]+, )?table [IVXS0-9]+, (row|column) \S.*", row["place"]):
        found.append("source: the place has no table with a row")
    if row["status"] in TRIALS and row["trial"] not in TRIALS[row["status"]]:
        found.append("status: status and trial do not fit")
    return found


def check(path: Path, bibliography: Path) -> tuple[Counter[tuple[str, str]], list[str]]:
    counts: Counter[tuple[str, str]] = Counter()
    raw = path.read_bytes()
    if not raw.isascii() or not raw.endswith(b"\n") or b"\r" in raw:
        return counts, ["ascii: the file is not ASCII, has carriage returns or does not end with a newline"]
    lines = [(number, line.split("\t")) for number, line in enumerate(raw.decode("ascii").splitlines(), 1)
             if not line.startswith("#")]
    if not lines or lines[0][1] != COLUMNS:
        return counts, ["columns: wrong header"]
    anchors = set(re.findall(r'<a id="([^"]+)"></a>', bibliography.read_text(encoding="utf-8")))
    problems, ids, values, species = [], set(), set(), {}
    for number, fields in lines[1:]:
        if len(fields) != len(COLUMNS) or any(not field or field != field.strip() for field in fields):
            problems.append(f"line {number}: columns: wrong number of fields, or an empty one")
            continue
        row = dict(zip(COLUMNS, fields))
        problems += [f"line {number}: {text}" for text in check_row(row, anchors)]
        if row["id"] in ids:
            problems.append(f"line {number}: id: {row['id']} is used twice")
        ids.add(row["id"])
        value = tuple(row[name] for name in ("method", "formula", "isomer", "charge", "multiplicity", "reference",
                                             "solution", "observable", "source", "place"))
        if value in values:
            problems.append(f"line {number}: twice: the value is listed twice")
        values.add(value)
        atoms = tuple(sorted((composition(row["formula"]) or Counter()).items()))
        species.setdefault((row["method"], atoms, row["isomer"], row["charge"], row["multiplicity"]),
                           set()).add(row["status"] == "holdout")
        counts[row["method"], row["status"]] += 1
    problems += [f"twice: {key[0]} {key[2]} is a holdout and a calculated species"
                 for key, kinds in species.items() if len(kinds) == 2]
    problems += [f"holdouts: {method} has {counts[method, 'holdout']}, at least {least} are needed"
                 for method, least in HOLDOUTS.items() if counts[method, "holdout"] < least]
    return counts, problems


def main(arguments: list[str]) -> int:
    parser = argparse.ArgumentParser(prog="check-nddo-cases", description=__doc__.split("\n", 1)[0])
    parser.add_argument("--cases", type=Path, default=ROOT / "docs/verification/nddo-cases.tsv")
    options = parser.parse_args(arguments)
    counts, problems = check(options.cases, ROOT / "docs/references/bibliography.md")
    for problem in problems:
        print(f"ERROR {problem}")
    for method in HOLDOUTS:
        print(f"{method}: " + ", ".join(f"{counts[method, status]} {status}" for status in TRIALS))
    print(f"check-nddo-cases: {sum(counts.values())} value(s), {len(problems)} problem(s)")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
