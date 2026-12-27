#!/usr/bin/env python3
"""Run measure_response on the molecules with which the settings of the orbital response were
calibrated, docs/verification/mp2-gradients.md, "Part B, step 2: results" and "Part B2: results",
and print a table.

Usage: response-calibration.py PROGRAM DIRECTORY [--group GROUP ...] [--types TYPE ...] [--jobs N]
                               [--cases NAME ...] [--all]

PROGRAM is measure_response of a build with the wanted types (target measure_response, no test).
DIRECTORY must not exist; it gets one directory for each run with input.json and the tables.
Every geometry follows from the parameters below, so that nothing else has to be kept.

  stretched   55 regular and 140 distorted closed shells of light atoms, STO-3G, no core
  chain       H4 chain with one diffuse s function for each atom, nearly dependent
  modes       several overlap modes dropped, clustered at the cutoff
  anions      6-31G with one or two more s and p sets for each atom, each with a
              third of the exponent before. This is no published basis set
  open        open shells with many levels close together, STO-3G
  cores       frozen cores of 5 to 28 orbitals
  rohf        ROHF: the molecules of its tests with and without symmetry, two of them with a null
              vector and Li3, whose solution is no minimum; then the open shells of `anions` and
              `open` as ROHF, which have small gaps. A second table gives the three kinds of pairs

For `stretched` only the exceptional cases are printed, unless --all is given: a negative or
nearly zero eigenvalue, a flag, a number of steps that depends on the floor, or no result.
`mpfr` has 256 bits. The random numbers are those of the generator of Python with seed 1.
"""

import argparse
import concurrent.futures
import json
import pathlib
import random
import re
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
BASIS = ROOT / "modules" / "basis" / "data" / "bse"
NUMBER = {"H": 1, "Li": 3, "C": 6, "N": 7, "O": 8, "F": 9, "Na": 11}


def document(atoms, *, basis=None, method="rhf", multiplicity=1, charge=0, core=0, cutoff=None,
             symmetry=True, iterations=None):
    result = {
        "schema": {"name": "mahoqc-input", "version": 2},
        "system": {
            "geometry": {"unit": "bohr",
                         "atoms": [{"element": e, "position": list(p)} for e, p in atoms]},
            "charge": charge, "multiplicity": multiplicity},
        "basis": basis or {"name": "sto-3g"},
        "method": {"name": method},
        "symmetry": {"enabled": symmetry},
        "mp2": {"frozen_core": core},
        "numerics": {"scalar_type": "binary64"}}
    if iterations:
        result["method"]["max_iterations"] = iterations
    if cutoff:
        result["numerics"]["thresholds"] = {"overlap_eigenvalue": cutoff}
    return result


def line(first, second, r):
    return [(first, (0, 0, 0)), (second, (0, 0, r))]


def stretched():
    cases = {}

    def add(name, atoms):
        cases[name] = document(atoms)

    for r in (2.0, 2.5, 3, 3.5, 4, 5, 6):
        add(f"n2-{r}", line("N", "N", r))
    for r in (3, 4, 5, 6, 7, 8, 9):
        add(f"lih-{r}", line("Li", "H", r))
    for r in (1.7, 2.0, 2.5, 3, 3.5, 4, 5):
        add(f"h4-{r}", [("H", (0, 0, i * r)) for i in range(4)])
    for f in (1, 1.5, 2, 2.5, 3):
        add(f"water-{f}", [("O", (0, 0, 0)), ("H", (1.43 * f, 1.11 * f, 0)),
                           ("H", (-1.43 * f, 1.11 * f, 0))])
    for r in (2.5, 3, 3.5, 4, 5, 6):
        add(f"c2-{r}", line("C", "C", r))
    for r in (2.5, 3, 4, 5, 6):
        add(f"beh2-{r}", [("Be", (0, 0, 0)), ("H", (0, 0, r)), ("H", (0, 0, -r))])
    for r in (1.8, 2.2, 2.6, 3, 3.5, 4):
        add(f"h4sq-{r}", [("H", (0, 0, 0)), ("H", (r, 0, 0)), ("H", (0, r, 0)), ("H", (r, r, 0))])
    for r in (2.4, 2.6, 2.8, 3.0, 3.4, 4):
        add(f"f2-{r}", line("F", "F", r))
    for r in (2.4, 2.6, 2.8, 3.0, 3.4, 4):
        add(f"o3-{r}", [("O", (0, 0, 0)), ("O", (r * 0.89, r * 0.456, 0)),
                        ("O", (-r * 0.89, r * 0.456, 0))])

    source = random.Random(1)

    def j(size=0.35):
        return source.uniform(-size, size)

    def rounded(name, atoms):
        add(name, [(e, tuple(round(x, 3) for x in p)) for e, p in atoms])

    for i in range(60):
        r = source.choice([2.0, 2.5, 3, 3.5])
        rounded(f"q{i}", [("H", (j(), j(), j())), ("H", (r + j(), j(), j())),
                          ("H", (j(), r + j(), j())), ("H", (r + j(), r + j(), j()))])
    for i in range(40):
        r = source.choice([2.8, 3.0, 3.4])
        rounded(f"z{i}", [("O", (0, 0, 0)), ("O", ((r + j(0.2)) * 0.89, r * 0.456, 0)),
                          ("O", (-(r + j(0.2)) * 0.89, r * 0.456, 0))])
    for i in range(40):
        r = source.choice([3, 3.5, 4])
        rounded(f"h{i}", [("H", (j(), 0, 0)), ("H", (r + j(), j(), j())),
                          ("H", (2 * r + j(), j(), j())), ("H", (3 * r + j(), j(), j()))])
    return cases


CHAIN = [("H", (0, 0, z)) for z in ("0", "0.5", "0.9", "1.5")]


def shells(rows):
    return {"functions": "spherical",
            "shells": [{"atom": a, "angular_momentum": l, "exponents": list(e),
                        "coefficients": list(c)} for a, l, e, c in rows]}


def chain():
    return {f"h4-chain-{x}": document(CHAIN, basis=shells([(a, 0, [x], ["1"]) for a in range(4)]))
            for x in ("0.25", "0.2", "0.15", "0.12", "0.1", "0.08", "0.06")}


def modes():
    cases = {}
    six = [("H", (0, 0, 1.4 * i)) for i in range(6)]
    for cutoff in (1e-4, 1e-3, 1e-2):
        cases[f"h6-two-{cutoff:g}"] = document(
            six, basis=shells([(a, 0, [x], ["1"]) for a in range(6) for x in ("0.4", "0.05")]),
            cutoff=cutoff)
    bent = [("O", (0, 0, 0)), ("H", (1.43, 1.11, 0)), ("H", (-1.43, 1.11, 0))]
    for cutoff in (1e-3, 1e-2, 5e-2):
        cases[f"water-diffuse-{cutoff:g}"] = document(bent, basis=augmented(bent, 2), cutoff=cutoff)
    return cases


def augmented(atoms, sets=1):
    """6-31G and `sets` further s and p functions, each with a third of the exponent before."""
    data = json.loads((BASIS / "6-31g.json").read_text(encoding="utf-8"))["elements"]
    rows = []
    for a, (element, _) in enumerate(atoms):
        least = None
        for shell in data[str(NUMBER[element])]["electron_shells"]:
            exponents = shell["exponents"]
            momenta = shell["angular_momentum"]
            for column, coefficients in enumerate(shell["coefficients"]):
                l = momenta[column] if len(momenta) > 1 else momenta[0]
                rows.append((a, l, exponents, coefficients))
            least = min([least or 1e9, *map(float, exponents)])
        for _ in range(sets):
            least /= 3
            for l in (0, 1):
                rows.append((a, l, [f"{least:.6f}"], ["1"]))
    return shells(rows)


def anions():
    cases = {}
    for name, atoms, options in (
            ("h-minus", [("H", (0, 0, 0))], {}),
            ("f-minus", [("F", (0, 0, 0))], {"core": 1}),
            ("oh-minus", line("O", "H", 1.83), {"core": 1}),
            ("cn-minus", line("C", "N", 2.22), {"core": 2}),
            ("li-minus", [("Li", (0, 0, 0))], {"core": 1}),
            ("na-minus", [("Na", (0, 0, 0))], {"core": 5}),
            ("li2-minus", line("Li", "Li", 5.8), {"core": 2, "method": "uhf", "multiplicity": 2}),
            ("na2-minus", line("Na", "Na", 6.6), {"core": 10, "method": "uhf", "multiplicity": 2}),
            ("o2-minus", line("O", "O", 2.55), {"core": 2, "method": "uhf", "multiplicity": 2})):
        for sets in (1, 2):
            cases[f"{name}-{sets}"] = document(atoms, basis=augmented(atoms, sets), charge=-1,
                                               **options)
    return cases


def open_shells():
    cases = {}
    for name, atoms, multiplicity, core in (
            ("cr", [("Cr", (0, 0, 0))], 7, 5), ("fe", [("Fe", (0, 0, 0))], 5, 5),
            ("tio", line("Ti", "O", 3.06), 3, 6), ("vo", line("V", "O", 3.0), 4, 6),
            ("feo", line("Fe", "O", 3.05), 5, 6), ("crh", line("Cr", "H", 3.13), 6, 5),
            ("ti2", line("Ti", "Ti", 3.7), 3, 10), ("cn", line("C", "N", 2.21), 2, 2),
            ("b2", line("B", "B", 3.0), 3, 2)):
        cases[name] = document(atoms, method="uhf", multiplicity=multiplicity, core=core,
                               iterations=1000)
    return cases


def cores():
    tetrahedral = [(1.62 * x, 1.62 * y, 1.62 * z)
                   for x, y, z in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))]
    return {
        "hcl": document(line("Cl", "H", 2.41), core=5),
        "sih4": document([("Si", (0, 0, 0))] + [("H", p) for p in tetrahedral], core=5),
        "hbr": document(line("Br", "H", 2.67), core=14),
        "cl2": document(line("Cl", "Cl", 3.76), core=10),
        "hi": document(line("I", "H", 3.04), core=23),
        "br2": document(line("Br", "Br", 4.31), core=28),
        "seh": document(line("Se", "H", 2.77), core=14, method="uhf", multiplicity=2)}


def rohf():
    x, z = 1.50021855902478644239847278871, 1.18905857789129001224275295872
    a, b = 3.25930362247921706486812974563, 4.30176393603174204875287869158
    split, polarized = {"name": "6-31g"}, {"name": "6-31g*", "functions": "cartesian"}
    cases = {}
    for name, atoms, multiplicity, core, basis in (
            ("nh2", [("N", (0, 0, 0)), ("H", (x, 0, z)), ("H", (-x, 0, z))], 2, 1, None),
            ("ch2", [("C", (0, 0, 0)), ("H", (1.87, 0.02, 0.8)), ("H", (-1.8, 0, 0.92))], 3, 1,
             None),
            ("o2", line("O", "O", 2.28), 3, 2, None),
            ("n", [("N", (0, 0, 0))], 4, 1, None),
            ("water", [("O", (0, 0, 0)), ("H", (1.43, 1.11, 0)), ("H", (-1.43, 1.11, 0))], 1, 1,
             None),
            ("oh-split", line("O", "H", 1.85), 2, 1, split),
            ("ch-split", line("C", "H", 2.12), 2, 1, split),
            ("li3", [("Li", (0, 0, 0)), ("Li", (a, 0, b)), ("Li", (-a, 0, b))], 2, 0, polarized)):
        for symmetry in (True, False):
            cases[f"{name}-{'on' if symmetry else 'off'}"] = document(
                atoms, basis=basis, method="rohf", multiplicity=multiplicity, core=core,
                symmetry=symmetry)
    for name, case in (*anions().items(), *open_shells().items()):
        if case["system"]["multiplicity"] > 1:
            case["method"] = {"name": "rohf", "max_iterations": 1000}
            cases[name] = case
    return cases


def kinds_of(where):
    """The rows of one run for the three kinds of pairs, or nothing for RHF and UHF."""
    rows = []
    lines = (where / "table").read_text(encoding="utf-8").splitlines()
    for kind in ("vc", "vo", "oc"):
        gaps = [x for x in lines if x.startswith(f"gaps {kind} ")]
        floor = [x for x in lines if x.startswith(f"floor {kind} ")]
        if gaps and floor:
            steps = "/".join(n + ("" if how == "solved" else "!")
                             for n, how in re.findall(r"  \S+ (\d+) (\w+)", floor[0]))
            count, least, tenth, three = re.search(
                r"(\d+) smallest (\S+) below 0.1 (\d+) below 0.3 (\d+)", gaps[0]).groups()
            rows.append(f"{kind} {count}: {least}; {tenth}, {three}; {steps}")
    return rows


GROUPS = {"stretched": stretched, "chain": chain, "modes": modes, "anions": anions,
          "open": open_shells, "cores": cores, "rohf": rohf}


def run(program, folder, name, case, scalar):
    where = folder / f"{name}.{scalar}"
    where.mkdir(parents=True)
    case = json.loads(json.dumps(case))
    case["numerics"]["scalar_type"] = scalar.partition("-")[0]
    if scalar == "mpfr-512":
        case["numerics"]["precision_bits"] = 512
    (where / "input.json").write_text(json.dumps(case, indent=1), encoding="utf-8")
    done = subprocess.run([program, "input.json"], cwd=where, capture_output=True, text=True,
                          check=False)
    (where / "table").write_text(done.stderr, encoding="utf-8")
    error = ""
    if done.returncode:
        try:
            found = json.loads(done.stdout)["error"]
            error = found.get("message", "") if isinstance(found, dict) else str(found)
        except (ValueError, KeyError, TypeError):
            error = done.stderr.strip()[-200:]
    return where, error or None


def summary(where, error):
    """One line of the table, and whether the case is exceptional."""
    text = (where / "table").read_text(encoding="utf-8")
    name, scalar = where.name.rsplit(".", 1)
    if error is not None or not text.startswith("run "):
        return f"| {name} | {scalar} | {error or 'no table'} |", True
    rows = {key: [x for x in text.splitlines() if x.startswith(key + " ")]
            for key in ("run", "gaps", "floor", "threshold", "flags")}

    def value(key, word, default="-"):
        found = re.search(rf"(?:^|\s){re.escape(word)} (\S+)", rows[key][0]) if rows[key] else None
        return found.group(1) if found else default

    floors = re.findall(r"  \S+ (\d+) (\w+)", rows["floor"][0])
    steps = "/".join(n + ("" if how == "solved" else "!") for n, how in floors)
    reached = [re.search(r"  100: (\w+) (\d+) (\S+)", x).groups() for x in rows["threshold"]]
    solved = 0
    while solved < len(reached) and reached[solved][0] == "solved":
        solved += 1
    last = "" if solved == len(reached) else f", then {reached[solved][0]} {reached[solved][2]}"
    refused = " refused: " in rows["run"][0]
    flags = value("run", "flags")
    lowest, nearest = value("flags", "lowest"), value("flags", "nearest")
    exceptional = (refused or flags != "00" or len({n for n, _ in floors}) > 1
                   or lowest.startswith("-") or (nearest != "-" and abs(float(nearest)) < 1e-3))
    first = rows["run"][0].split("refused: ")[1] if refused else \
        f"{value('run', 'steps')} ({value('run', 'checks')}); {value('run', 's_z')}"
    return (f"| {name} | {scalar} | {value('run', 'K')}; {value('run', 'dropped')}; "
            f"{value('run', 'cond')} | {value('gaps', 'gaps')}: {value('gaps', 'smallest')}; "
            f"{value('gaps', 'below 0.1')}, {value('gaps', 'below 0.3')} | {first} | "
            f"{value('run', 'max|z|')} | {value('run', 'r_F')}; {value('run', 'scf')} | {lowest}; {nearest} | {flags} | "
            f"{steps} | {solved - 1}{last} | {value('run', 'D')}; {value('run', 'Omega')} |",
            exceptional)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("program", type=pathlib.Path)
    parser.add_argument("directory", type=pathlib.Path)
    parser.add_argument("--group", nargs="+", choices=GROUPS, default=list(GROUPS))
    parser.add_argument("--types", nargs="+", default=["binary64"],
                        choices=["binary32", "binary64", "binary128", "mpfr", "mpfr-512"])
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--cases", nargs="+", default=[])
    parser.add_argument("--all", action="store_true")
    options = parser.parse_args()
    options.directory.mkdir(parents=True)
    program = str(options.program.resolve())
    for group in options.group:
        folder = options.directory / group
        jobs = [(name, case, scalar) for name, case in GROUPS[group]().items()
                if not options.cases or name in options.cases
                for scalar in options.types]
        with concurrent.futures.ThreadPoolExecutor(options.jobs) as pool:
            done = list(pool.map(lambda job: run(program, folder, *job), jobs))
        rows = [summary(where, error) for where, error in done]
        shown = [text for text, exceptional in rows
                 if exceptional or options.all or group != "stretched"]
        print(f"\n{group}: {len(rows)} runs, {sum(e is None for _, e in done)} with a table, "
              f"{len(shown)} shown\n")
        print("| Case | Type | K; dropped; cond | Gaps: smallest; below 0.1, 0.3 | "
              "Steps (checks); s_z | max z | r_F; SCF residual | Lowest; nearest | Flags | "
              "Steps for m_0 0.01/0.03/0.1/0.3/1 | Solved to tau/4^ | D; Omega |")
        print("| " + "--- | " * 12)
        print("\n".join(shown), flush=True)
        for where, error in done if group == "rohf" else ():
            if error is None and kinds_of(where):
                name, scalar = where.name.rsplit(".", 1)
                print(f"| {name} | {scalar} | " + " | ".join(kinds_of(where)) + " |", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
