#!/usr/bin/env python3
"""The converged CCSD solution of the UHF H3 molecule against the verifier.

Usage: check_converged_oracle.py TEST_CC_MOLECULES CC_ORACLE

The first program writes its integrals over the SCF orbitals, its converged
amplitudes, its energies and its residual in binary64. The second one evaluates
CC-EQ-001, CC-EQ-008, CC-EQ-009 and CC-EQ-011 for these data with exact arithmetic and
shares no code with it. It only reports, so the numbers are judged here:

- the reference energy, the total energy and every element of Omega_1 and Omega_2
  agree within 64 e hartree, e = 2^-52. This is an allowance for the rounding of
  one evaluation in binary64;
- the largest elements and the norm of CC-EQ-022 of the residual of the verifier
  are below the default threshold 8 e^(3/4) of the solver. The records name every
  excitation once, so that their squares are summed without a factor. A record
  that is not there is zero; the largest elements are compared with the records.

Exit status: 0, or 1 with a message.
"""

import math
import subprocess
import sys

EPSILON = 2.0**-52
AGREEMENT = 64 * EPSILON
THRESHOLD = 8 * EPSILON**0.75
CASE = "h3"
KINDS = {"reference", "energy", "omega1", "omega2"}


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


def judge(text):
    """The summary of the results, or Wrong."""
    lines = [line.split() for line in text.splitlines()]
    if not lines or lines[0] != ["case", CASE, "real"]:
        raise Wrong("the first record is not that of the case")
    if lines[-1] != ["end", CASE, str(len(lines) - 1)]:
        raise Wrong("the last record is not the end of the case")
    values, differences, largest, omega = {}, {}, {}, {}
    for kind, *words in lines[1:-1]:
        if kind in ("reference", "energy") and len(words) == 1:
            add(values, kind, number(words[0]))
        elif kind in ("difference", "largest") and len(words) == 2:
            add(differences if kind == "difference" else largest, words[0], number(words[1]))
        elif kind in ("omega1", "omega2") and words:
            add(omega, excitation(kind, words[:-1]), number(words[-1]))
        elif kind == "fock" and len(words) == 4:
            number(words[-1])
        else:
            raise Wrong(f"unexpected record {kind} {' '.join(words)}")
    if set(values) != {"reference", "energy"}:
        raise Wrong("an energy is missing")
    if set(differences) != KINDS:
        raise Wrong(f"differences of {sorted(differences)}")
    if set(largest) != {"omega1", "omega2"}:
        raise Wrong(f"largest elements of {sorted(largest)}")
    for kind, value in differences.items():
        if not 0 <= value <= AGREEMENT:
            raise Wrong(f"{kind} differs by {value:.3g}, allowed {AGREEMENT:.3g}")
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
    return (f"{CASE}: {len(omega)} elements, residual {norm:.6g} below {THRESHOLD:.4g}, "
            f"largest difference {worst:.3g} of {AGREEMENT:.3g}")


def run(command, given=None):
    done = subprocess.run(command, input=given, capture_output=True, text=True, check=False)
    if done.returncode != 0:
        raise Wrong(f"{command[0]} returned {done.returncode}: {done.stderr.strip()}")
    return done.stdout


def main():
    if len(sys.argv) != 3:
        print(__doc__, file=sys.stderr)
        return 1
    program, verifier = sys.argv[1:]
    try:
        dump = run([program, "dump", CASE])
        print(judge(run([sys.executable, verifier, "--evaluate", "-", "--skip-triples"], dump)))
    except Wrong as error:
        print(f"check_converged_oracle.py: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
