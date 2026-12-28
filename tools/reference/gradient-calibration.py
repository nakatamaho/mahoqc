#!/usr/bin/env python3
"""Run measure_mp2_gradient for the calibrations of the MP2 gradient,
docs/verification/mp2-gradients.md, "Open calibrations of part C", and print their tables.

Usage: gradient-calibration.py PROGRAM DATA DIRECTORY [--group GROUP ...] [--jobs N]
                               [--kernels NAME ...] [--tables]

PROGRAM is measure_mp2_gradient of a build with all types (a target that no test needs), DATA the
directory of the basis sets of that build. DIRECTORY gets one file with the raw lines of each run;
a run whose file is complete is not repeated, so that an interrupted command can be given again.
The file `inputs` there holds the SHA-256 of the program and of the basis data; a directory with
other ones, or with results and without this file, is refused. --tables reads the files alone.
A table is printed only if every run of its group is there and complete; with --partial it is
printed from what is there, marked as partial, and names no constant.

  noise     (1) and (2): c_S, c_R and the factor 16 of the torque
  types     (4): errors in four types with the default thresholds
  symmetry  (3): covariance defect in units of e g_scale, for each kernel of --kernels
  time      (5): seconds of each phase in binary64, one run at a time after all others

Ratios are formed as the plan says: only for a positive denominator and an error above ten times
the floor, which is the largest error of a component in the tightest run of the same series. A
denominator of zero is printed with its run and its error. The constants are those of the molecules
of the plan. The higher state of NH2, which the default start finds, OH, whose response has a null
vector, and H2 near its instability are in tables of their own.
"""

import argparse
import concurrent.futures
import decimal
import hashlib
import os
import pathlib
import subprocess
import sys

NOISE = [("water", 0), ("water", 1), ("ammonia", 1), ("h4", 0), ("h4-cation-uhf", 0), ("h4-cation-rohf", 0),
         ("h4-cation-rohf", 1), ("nh2-uhf", 0), ("nh2-uhf", 1), ("nh2-rohf", 0), ("nh2-rohf", 1),
         ("ch2-rohf", 0), ("ch2-rohf", 1), ("o2-rohf", 0), ("o2-rohf", 2), ("water-cartesian", 1),
         ("water-spherical", 1)]
HIGHER = [("nh2-uhf-2a1", 0), ("nh2-uhf-2a1", 1), ("nh2-rohf-2a1", 0), ("nh2-rohf-2a1", 1)]
APART = [("oh-uhf", 0), ("oh-uhf", 1), ("h2+1", 0), ("h2+0.1", 0), ("h2+0.01", 0),
         ("h2+0.001", 0)]
TYPES = NOISE + HIGHER + APART[:2]
ATOMS = [("he", 0), ("li-uhf", 0), ("li-rohf", 0)]  # no gradient, no noise to measure
CANDIDATES = ((1, 1), (2, 2.5), (2, 5))  # pairs of constants for which the table counts runs
SERIES = ("accepted", "below")
SYMMETRY = [(f"{molecule}:{basis}", core) for molecule, frozen in
            (("water", 1), ("ammonia", 1), ("methane", 1), ("o2-uhf", 2), ("o2-rohf", 2))
            for basis in ("sto-3g", "6-31g") for core in (0, frozen)]
TIME = [("water", 1), ("ammonia", 1), ("nh2-uhf", 1), ("nh2-rohf", 1), ("ch2-rohf", 1),
        ("o2-rohf", 2), ("water-cartesian", 1), ("water-spherical", 1)]


def file_of(folder, mode, name, core, kernel=""):
    return folder / f"{mode.replace(':', '-')}.{name.replace(':', '_').replace('*', 's')}.{core}" \
                    f"{'.' + kernel if kernel else ''}.txt"


def complete(file):
    return file.exists() and file.read_text(encoding="utf-8").endswith("\nend\n")


def inputs_of(program, data):
    """SHA-256 of the program and of every file of the basis data."""
    out = []
    for name, file in [("program", program), *((x.name, x) for x in sorted(data.iterdir()))]:
        out.append(f"{hashlib.sha256(file.read_bytes()).hexdigest()} {name}\n")
    return "".join(out)


def run(program, data, folder, mode, name, core, kernel=""):
    """The file of one run; the calculation only if the file is not there."""
    file = file_of(folder, mode, name, core, kernel)
    if not complete(file):
        environment = dict(os.environ, OPENBLAS_NUM_THREADS="1")
        if kernel:
            environment["OPENBLAS_CORETYPE"] = kernel
        done = subprocess.run([program, data, mode, name, str(core)], capture_output=True, text=True,
                              check=False, env=environment)
        if done.returncode:
            return file, done.stderr.strip()[-200:] or f"status {done.returncode}"
        part = file.with_suffix(".part")
        part.write_text(done.stdout, encoding="utf-8")
        part.rename(file)
        if not complete(file):
            return file, "incomplete output"
    return file, None


def lines(file, word):
    return [x.split() for x in file.read_text(encoding="utf-8").splitlines()
            if x.startswith(word + " ")] if file.exists() else []


def after(row, word, count=1):
    at = row.index(word) + 1
    values = [float(x) for x in row[at:at + count]]
    return values[0] if count == 1 else values


def number(x):
    return "–" if x is None else "0" if x == 0 else f"{x:.2g}".replace("e-0", "e-")


class Run:
    def __init__(self, row):
        _, self.series, self.source, self.kind = row[:4]
        self.asked = after(row, "asked", 2)
        # Multipliers changed by the solution for a random residual vector that has none: the null
        # vector of the matrix is in it. The residual then stays where it was.
        self.aimed = "change" in row and row[row.index("change") + 2] != "-"
        self.solved = not self.aimed or row[row.index("change") + 2] == "solved"
        self.r, self.r_f, self.s_z = after(row, "r"), after(row, "r_F"), after(row, "s_z")
        self.torque, self.rounding = after(row, "torque"), after(row, "rounding")
        self.rule = row[row.index("rule") + 1] == "1"
        self.errors = [float(x) for x in row[row.index("errors") + 1:]]
        self.error = max(self.errors)
        self.missed = self.aimed and abs(self.s_z - self.asked[1]) > 0.1 * self.asked[1]
        self.excess = max(0.0, self.torque - self.rounding)


class Case:
    """The runs of one molecule and core, and the ratios that the plan forms."""

    def __init__(self, name, core, file):
        self.name, self.core = name, core
        self.runs = [Run(x) for x in lines(file, "run")]
        self.refused = lines(file, "refused")
        self.floor = {x.series: x.error for x in self.runs if x.source == "floor"}

    def of(self, series, source):
        return [x for x in self.runs if x.series == series and x.source == source]

    def ratio(self, series, source, denominator):
        """Largest ratio, number of ratios of components, components at the floor, runs whose
        denominator is zero, the run of the largest ratio."""
        most, count, low, zero, where = None, 0, 0, [], None
        for x in self.of(series, source):
            below = denominator(x)
            if below <= 0:
                zero.append(x)
                continue
            for error in x.errors:
                if error > 10 * self.floor[series]:
                    if most is None or error / below > most:
                        most, where = error / below, x
                    count += 1
                else:
                    low += 1
        return most, count, low, zero, where

    def torque(self, sources):
        """Largest part of the torque above the rounding term over r + s_z; that part where the sum
        is zero; runs above the gate."""
        most, alone, above, count = None, None, 0, 0
        for x in self.runs:
            if x.source not in sources or not x.rule:
                continue
            count += 1
            both = x.r + x.s_z
            if both > 0:
                most = max(most or 0, x.excess / both)
            else:
                alone = max(alone or 0, x.excess)
            above += x.torque > x.rounding + 16 * both
        return most, alone, above, count


def largest(values):
    return max((x for x in values if x is not None), default=None)


def noise_tables(folder, names, title, constants=None):
    cases = [Case(name, core, file_of(folder, "noise", name, core)) for name, core in names]
    cases = [x for x in cases if x.runs]
    if not cases:
        print(f"\n{title}: no run")
        return None
    found = {}
    for source, denominator in (("scf", lambda x: x.r), ("response", lambda x: x.s_z)):
        for x in cases:
            for series in SERIES:
                found[x.name, x.core, series, source] = x.ratio(series, source, denominator)
    own = [largest(v[0] for k, v in found.items() if k[3] == source)
           for source in ("scf", "response")]
    c_s, c_r = constants or own
    print(f"\n{title}\n")
    print("| Case, frozen | Default: r; r_F; s_z; error | Floor accepted; below | "
          "Error/r accepted; below | Error/s_z accepted; below | "
          "Together: error/(c_S r + c_R s_z) accepted; below | Error/(r + s_z) | "
          "Torque/(r + s_z): SCF; response; together | Above the gate |")
    print("| " + "--- | " * 9)
    for x in cases:
        default = [y for y in x.of("accepted", "both") if y.kind == "0,0"]
        first = default[0] if default else None
        shown = "refused" if first is None else \
            f"{number(first.r)}; {number(first.r_f)}; {number(first.s_z)}; {number(first.error)}"
        ratios = ["; ".join(number(found[x.name, x.core, series, source][0]) for series in SERIES)
                  for source in ("scf", "response")]
        together = ["–", "–"] if c_s is None or c_r is None else \
            [number(x.ratio(series, "both", lambda y: c_s * y.r + c_r * y.s_z)[0])
             for series in SERIES]
        plain = largest(x.ratio(series, "both", lambda y: y.r + y.s_z)[0] for series in SERIES)
        torque = [x.torque([source]) for source in ("scf", "response", "both")]
        above, count = sum(y[2] for y in torque), sum(y[3] for y in torque)
        print(f"| {x.name}, {x.core} | {shown} | "
              f"{'; '.join(number(x.floor.get(y)) for y in SERIES)} | {ratios[0]} | "
              f"{ratios[1]} | {'; '.join(together)} | {number(plain)} | "
              f"{'; '.join(number(y[0]) for y in torque)} | {above} of {count} |")
    print(f"\n{sum(len(x.runs) for x in cases)} runs, {sum(len(x.refused) for x in cases)} refused; "
          f"{sum(v[1] for v in found.values())} ratios of components, "
          f"{sum(v[2] for v in found.values())} components at the floor.")
    for source, sign in (("scf", "r"), ("response", "s_z")):
        for series in SERIES:
            rows = sorted(((v[0], k, v[4]) for k, v in found.items()
                           if k[2:] == (series, source) and v[0] is not None), key=lambda y: -y[0])
            if rows:
                most, key, x = rows[0]
                print(f"Largest error/{sign}, {series}: {most:.4g}, {key[0]}, {key[1]}, {x.kind}, "
                      f"r {x.r:.4g}, s_z {x.s_z:.4g}, error {x.error:.4g}")
    for pair in CANDIDATES:
        rows = [x.ratio(series, "both", lambda y, p=pair: p[0] * y.r + p[1] * y.s_z)[0]
                for x in cases for series in SERIES]
        runs = [(source, y) for x in cases for source in ("scf", "response", "both")
                for series in SERIES for y in x.of(series, source)
                if max(y.errors) > 10 * x.floor[series]]
        beyond = {source: sum(max(y.errors) > pair[0] * y.r + pair[1] * y.s_z
                              for name, y in runs if name == source)
                  for source in ("scf", "response", "both")}
        print(f"With c_S = {pair[0]} and c_R = {pair[1]}: both together at most "
              f"{number(largest(rows))}; of {len(runs)} runs above the floor "
              f"{sum(beyond.values())} have a larger error, "
              f"{', '.join(f'{k} {v}' for k, v in beyond.items())}.")
    for x in cases:
        missed = [y for y in x.runs if y.missed]
        if missed:
            print(f"{x.name}, {x.core}: {len(missed)} of {sum(y.aimed for y in x.runs)} changed "
                  f"multipliers miss the residual asked for by more than a tenth, "
                  f"{sum(not y.solved for y in missed)} without a solution for the random vector.")
        for source, denominator in (("scf", lambda y: y.r), ("response", lambda y: y.s_z),
                                    ("both", lambda y: y.r + y.s_z)):
            for series in SERIES:
                for y in x.ratio(series, source, denominator)[3]:
                    print(f"Denominator zero: {x.name}, {x.core}, {series}, {source}, {y.kind}, "
                          f"asked {y.asked}: error {number(y.error)}, torque above the rounding "
                          f"term {number(y.excess)}")
    return own


def types_table(folder):
    print("\nErrors with the default thresholds: largest error of a component; over the threshold of "
          "the SCF; over e g_scale\n")
    print("| Case, frozen | binary32 | binary64 | binary128 | 256 bits |")
    print("| " + "--- | " * 5)
    most = {}
    if not any(file_of(folder, "types", *x).exists() for x in TYPES):
        print("no run")
        return
    for name, core in TYPES:
        cells = []
        for row in lines(file_of(folder, "types", name, core), "type"):
            if row[2] == "refused":
                cells.append(" ".join(row[3:]))
                continue
            values = [after(row, x) for x in ("error", "error/threshold", "error/(e_scale)")]
            most.setdefault(row[1], []).append(values)
            cells.append("; ".join(map(number, values)))
        both = [lines(file_of(folder, f"gradient:{bits}", name, core), "gradient")
                for bits in (256, 512)]
        if all(both):
            decimal.getcontext().prec = 200
            a, b = ([decimal.Decimal(x) for x in y[0][y[0].index("values") + 1:]] for y in both)
            row = both[0][0]
            error = max(abs(x - y) for x, y in zip(a, b, strict=True))
            unit = decimal.Decimal(row[row.index("epsilon") + 1]) * \
                decimal.Decimal(row[row.index("scale") + 1])
            values = [float(x) for x in (
                error, error / decimal.Decimal(row[row.index("threshold") + 1]), error / unit)]
            most.setdefault("256 bits", []).append(values)
            cells.append("; ".join(map(number, values)))
        print(f"| {name}, {core} | " + " | ".join(cells) + " |")
    print("| Largest | " + " | ".join("; ".join(number(max(y[i] for y in x)) for i in range(3))
                                      for x in most.values()) + " |")


def symmetry_table(folder, kernels):
    print("\nCovariance defect in units of e g_scale, total and, in brackets, reference alone; "
          "largest over the kernels\n")
    print("| Case, frozen | Group | binary32 | binary64 | binary128 | 512 bits | "
          "Defect/gate, largest |")
    print("| " + "--- | " * 7)
    for name, core in SYMMETRY:
        cells, group, gate = [], "", 0
        files = [file_of(folder, "symmetry", name, core, k) for k in kernels]
        for kind in ("binary32", "binary64", "binary128", "mpfr"):
            rows = [x for f in files for x in lines(f, "symmetry") if x[1] == kind]
            good = [x for x in rows if x[2] != "refused"]
            if not good:
                cells.append(" ".join(rows[0][3:]) if rows else "–")
                continue
            group = good[0][2]
            gate = max(gate, *(after(x, "defect") / after(x, "gate") for x in good))
            refused = f", {len(rows) - len(good)} refused" if len(good) < len(rows) else ""
            cells.append(f"{number(max(after(x, 'units') for x in good))} "
                         f"({number(max(after(x, 'reference') for x in good))}){refused}")
        print(f"| {name}, {core} | {group} | " + " | ".join(cells) + f" | {number(gate)} |")


def time_table(folder):
    words = ("integrals", "scf", "energy", "densities", "response", "contraction", "derivatives",
             "hf_gradient", "run")
    print("\nMilliseconds, binary64, the least of five\n")
    print("| Case, frozen | K | " + " | ".join(words) + " | derivatives/contraction |")
    print("| " + "--- | " * 12)
    for name, core in TIME:
        for row in lines(file_of(folder, "time", name, core), "time"):
            x = {w: 1000 * after(row, w) for w in words}
            print(f"| {name}, {core} | {row[2]} | " + " | ".join(f"{x[w]:.3g}" for w in words) +
                  f" | {x['derivatives'] / x['contraction']:.3f} |")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("program", type=pathlib.Path)
    parser.add_argument("data", type=pathlib.Path)
    parser.add_argument("directory", type=pathlib.Path)
    groups = ("noise", "types", "symmetry", "time")
    parser.add_argument("--group", nargs="+", choices=groups, default=list(groups))
    parser.add_argument("--kernels", nargs="+", default=[""])
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--tables", action="store_true")
    parser.add_argument("--partial", action="store_true")
    options = parser.parse_args()
    folder = options.directory
    folder.mkdir(parents=True, exist_ok=True)
    program, data = str(options.program.resolve()), str(options.data.resolve())
    jobs, alone = [], []
    if "noise" in options.group:
        jobs += [("noise", *x) for x in NOISE + HIGHER + APART]
    if "types" in options.group:
        jobs += [(mode, *x) for x in TYPES for mode in ("types", "gradient:256", "gradient:512")]
    if "symmetry" in options.group:
        jobs += [("symmetry", *x, kernel) for x in SYMMETRY for kernel in options.kernels]
    if "time" in options.group:
        alone += [("time", *x) for x in TIME]
    failed = 0
    here = folder / "inputs"
    if here.exists():
        if not options.tables and \
                here.read_text(encoding="utf-8") != inputs_of(options.program, options.data):
            sys.exit(f"{folder} has results of another program or of other basis data")
    elif options.tables or any(folder.glob("*.txt")):
        sys.exit(f"{folder} has no record of the program of its results")
    else:
        here.write_text(inputs_of(options.program, options.data), encoding="utf-8")
    if not options.tables:
        listed = subprocess.run([program, data, "cases", "all", "0"], capture_output=True,
                                text=True, check=True).stdout.splitlines()
        if {tuple(x.split()[1:]) for x in listed[:-1]} != \
                {(name, str(core)) for name, core in TYPES + ATOMS}:
            sys.exit("the cases of this tool are not those of the program")
        for some, workers in ((jobs, options.jobs), (alone, 1)):
            with concurrent.futures.ThreadPoolExecutor(workers) as pool:
                for file, error in pool.map(lambda job: run(program, data, folder, *job), some):
                    if error:
                        failed += 1
                        print(f"{file.stem}: {error}", file=sys.stderr, flush=True)
    ready = {}
    for group in options.group:
        rows = [x for x in jobs + alone if x[0].split(":")[0] == group or
                (group == "types" and x[0].startswith("gradient"))]
        absent = [x for x in rows if not complete(file_of(folder, *x))]
        ready[group] = not absent
        if absent:
            failed += 1
            print(f"{group}: {len(absent)} of {len(rows)} runs are missing or incomplete, the "
                  f"first {' '.join(map(str, absent[0]))}", file=sys.stderr)
            if options.partial:
                print(f"\nPARTIAL, {len(absent)} of {len(rows)} runs of the group {group} are "
                      "missing: no result of the calibration")
    tables = [x for x in options.group if ready[x] or options.partial]
    if "noise" in tables:
        constants = noise_tables(folder, NOISE, "Molecules of the plan, binary64 against 512 bits")
        if ready["noise"]:
            print("c_S = {:.4g}, c_R = {:.4g} hartree/bohr per hartree.".format(*constants))
        noise_tables(folder, HIGHER, "Additional: the higher state of NH2", constants)
        noise_tables(folder, APART, "Apart: OH, and H2 with UHF beyond its instability", constants)
    if "types" in tables:
        types_table(folder)
    if "symmetry" in tables:
        symmetry_table(folder, options.kernels)
    if "time" in tables:
        time_table(folder)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
