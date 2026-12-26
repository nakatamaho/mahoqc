#!/usr/bin/env python3
"""Converged CCSD solutions of small molecules against the verifier.

Usage: check_converged_oracle.py [--triples|--root] TEST_CC_MOLECULES CC_ORACLE CASE [CASE ...]

The cases are recipes of molecule.hpp: `h3` by UHF; `beh-uhf` and `beh` (ROHF) with
one frozen orbital, which is not the same for both spins; `lih-triplet` (ROHF) with
two active electrons of equal spin over such a core.

The first program writes its integrals over its final orbitals, its converged
amplitudes, its energies and its residual in binary64. The second one evaluates
CC-EQ-001, CC-EQ-008, CC-EQ-009 and CC-EQ-011 for these data with exact arithmetic and
shares no code with it. It only reports, so the numbers are judged here:

- the reference energy, the total energy and every element of Omega_1 and Omega_2
  agree within 64 e max(1, |E_ref|) hartree, e = 2^-52. This is an allowance for the
  rounding of one evaluation in binary64;
- the largest elements and the norm of CC-EQ-022 of the residual of the verifier
  are below the default threshold 8 e^(3/4) of the solver. The records name every
  excitation once, so that their squares are summed without a factor. A record
  that is not there is zero; the largest elements are compared with the records;
- the cores of the two spins differ, where the case has a core;
- with --root, for two active electrons over a core, only this: the energy is a root of
  the full CI matrix that the verifier makes of the same data, within 4 times its
  allowance. Only this mode needs mpmath. It is a test of its own, so
  that a missing mpmath skips it alone and not the comparisons that were made;
- with --triples the correction and its three parts agree within the same allowance
  with CC-EQ-030, which the verifier solves for the same data, Fock elements left by
  rounding included. Each part must exceed 1000 times the allowance, so that none of
  them can be missing.

Exit status: 0, 77 with --root for a missing mpmath, or 1 with a message.
"""

import importlib.util
import io
import math
import subprocess
import sys

EPSILON = 2.0**-52
AGREEMENT = 64 * EPSILON
THRESHOLD = 8 * EPSILON**0.75
KINDS = {"reference", "energy", "omega1", "omega2"}
PARTS = {"doubles", "singles", "fock", "total"}


class Wrong(Exception):
    pass


def number(text):
    try:
        value = float(text)
    except ValueError:
        raise Wrong(f"not a number: {text!r}") from None
    if not math.isfinite(value):
        raise Wrong(f"not finite: {text!r}")
    return value


def add(table, key, value):
    if key in table:
        raise Wrong(f"twice: {key}")
    table[key] = value


def excitation(kind, words):
    """The key of a record, which must name an excitation in canonical order."""
    spins = 1 if kind == "omega1" else 2
    if len(words) != 3 * spins or any(s not in ("alpha", "beta") for s in words[:spins]):
        raise Wrong(f"malformed {kind}: {words}")
    if not all(w.isdigit() for w in words[spins:]):
        raise Wrong(f"malformed {kind}: {words}")
    orbitals = tuple(map(int, words[spins:]))
    if spins == 2:
        i, j, a, b = orbitals
        if words[:2] == ["beta", "alpha"] or (words[0] == words[1] and (i >= j or a >= b)):
            raise Wrong(f"not a unique {kind}: {words}")
    return (kind, *words[:spins], *orbitals)


def judge(text, case, triples=False):
    """The summary of the results, or Wrong."""
    lines = [line.split() for line in text.splitlines()]
    if not lines or lines[0] != ["case", case, "real"]:
        raise Wrong("the first record is not that of the case")
    if lines[-1] != ["end", case, str(len(lines) - 1)]:
        raise Wrong("the last record is not the end of the case")
    values, differences, largest, omega, parts = {}, {}, {}, {}, {}
    for kind, *words in lines[1:-1]:
        if kind in ("reference", "energy") and len(words) == 1:
            add(values, kind, number(words[0]))
        elif kind in ("difference", "largest") and len(words) == 2:
            add(differences if kind == "difference" else largest, words[0], number(words[1]))
        elif kind in ("omega1", "omega2") and words:
            add(omega, excitation(kind, words[:-1]), number(words[-1]))
        elif triples and kind == "numeric" and len(words) == 3 and words[0] == "triples":
            add(parts, words[1], number(words[2]))
        elif triples and kind in ("w", "u"):
            number(words[-1])
        elif kind == "fock" and len(words) == 4:
            number(words[-1])
        else:
            raise Wrong(f"unexpected record {kind} {' '.join(words)}")
    if set(values) != {"reference", "energy"}:
        raise Wrong("an energy is missing")
    if set(differences) != (KINDS | {"numeric"} if triples else KINDS):
        raise Wrong(f"differences of {sorted(differences)}")
    if set(largest) != {"omega1", "omega2"}:
        raise Wrong(f"largest elements of {sorted(largest)}")
    allowed = AGREEMENT * max(1.0, abs(values["reference"]))
    if triples and set(parts) != PARTS:
        raise Wrong(f"parts of the triples: {sorted(parts)}")
    for kind, value in parts.items():
        if not abs(value) > 1000 * allowed:
            raise Wrong(f"triples {kind} {value:.3g} is too small to be compared")
    for kind, value in differences.items():
        if not 0 <= value <= allowed:
            raise Wrong(f"{kind} differs by {value:.3g}, allowed {allowed:.3g}")
    for kind, value in largest.items():
        found = max((abs(x) for key, x in omega.items() if key[0] == kind), default=0.0)
        if abs(found - value) > 1e-12 * value:
            raise Wrong(f"the largest {kind} is {value:.3g}, the records give {found:.3g}")
        if not value < THRESHOLD:
            raise Wrong(f"largest {kind} {value:.3g}, allowed {THRESHOLD:.3g}")
    norm = math.sqrt(math.fsum(x * x for x in omega.values()))
    if not norm < THRESHOLD:
        raise Wrong(f"residual {norm:.3g}, allowed {THRESHOLD:.3g}")
    worst = max(differences.values())
    return (f"{case}: {len(omega)} elements, residual {norm:.6g} below {THRESHOLD:.4g}, "
            f"largest difference {worst:.3g} of {allowed:.3g}"
            + (f", triples {parts['total']:.6g} with Fock part {parts['fock']:.6g}, "
               f"difference {differences['numeric']:.3g}" if triples else ""))


def run(command, given=None):
    done = subprocess.run(command, input=given, capture_output=True, text=True, check=False)
    if done.returncode != 0:
        raise Wrong(f"{command[0]} returned {done.returncode}: {done.stderr.strip()}")
    return done.stdout


def check_core(dump, case):
    """The one-electron integrals of the frozen orbitals tell two cores apart."""
    space, h = {}, {}
    for line in dump.splitlines():
        kind, *words = line.split()
        if kind == "space":
            space[words[0]] = list(map(int, words[1:]))
        elif kind == "h":
            h[words[0], *map(int, words[1:3])] = float.fromhex(words[3])
    frozen = {s[2] for s in space.values()}
    if len(frozen) != 1:
        raise Wrong("the spins freeze different numbers of orbitals")
    if frozen == {1}:
        off = abs(h["alpha", 0, 0] - h["beta", 0, 0])
        if not off > 1e-8:
            raise Wrong(f"{case}: the cores of the two spins do not differ")
    return sum(occupied - core for _, occupied, core in space.values()), frozen == {1}


def check_root(dump, verifier, case):
    """The energy of two active electrons over a core, as a root of full CI."""
    specification = importlib.util.spec_from_file_location("cc_oracle", verifier)
    oracle = importlib.util.module_from_spec(specification)
    specification.loader.exec_module(oracle)
    model, given = next(oracle.read_cases(io.StringIO(dump)))
    if oracle.mpmath is None:
        return None
    oracle.mpmath.mp.dps = 40
    model.prepare()
    roots, _ = oracle.roots(model)
    energy = oracle.to_mp(given["energy"][()])
    allowed = 4 * AGREEMENT * max(1.0, abs(float(energy)))
    off = float(min((root - energy for root in roots), key=abs))
    if abs(off) > allowed:
        raise Wrong(f"{case}: full CI root differs by {off:.3g}, allowed {allowed:.3g}")
    return f"{case}: root of {len(roots)} determinants, difference {off:.3g} of {allowed:.3g}"


def main():
    arguments = sys.argv[1:]
    triples, root = (arguments[:1] == [mode] for mode in ("--triples", "--root"))
    if len(arguments) < 3 + triples + root:
        print(__doc__, file=sys.stderr)
        return 1
    program, verifier, *cases = arguments[triples + root:]
    try:
        for case in cases:
            dump = run([program, "dump", case])
            electrons, core = check_core(dump, case)
            if root:
                if not core or electrons != 2:
                    raise Wrong(f"{case}: {electrons} active electrons, core: {core}")
                found = check_root(dump, verifier, case)
                if found is None:
                    print(f"{case}: no mpmath, the root was not compared")
                    return 77
                print(found)
                continue
            command = [sys.executable, verifier, "--evaluate", "-"]
            if not triples:
                command.append("--skip-triples")
            print(judge(run(command, dump), case, triples))
    except Wrong as error:
        print(f"check_converged_oracle.py: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
