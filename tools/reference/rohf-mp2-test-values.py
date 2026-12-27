#!/usr/bin/env python3
"""Exact reference values for the ROHF second-order energy, milestone M10, part A0.

docs/verification/mp2.md, "Step 2: independent references". Every case is one determinant
over at most seven orthonormal orbitals with chosen rational integrals. The five components,
singles of alpha and beta and doubles aa, bb, ab, are solutions of the first-order equation
between determinants (MP2-EQ-102 with MP2-EQ-009), solved in fractions. No formula of the
program is used for them: no amplitude by division, no spin block of the integrals, no
semicanonical energy.

Models and determinants are those of tools/symbolic/verify_rohf_mp2.py, which this program
imports; that program knows the definition of the energy and no code of MahoQC. The orbitals
of the equation are the common ones of the determinant. With a frozen core these couple
frozen and active orbitals; then every spin has its core and, beside it, orbitals turned at
random by a rational rotation, over which f is not diagonal.

Only the budget of the comparison uses the semicanonical orbitals: for each component x the
two numbers of A_x = weight + 64 K e M * count, with

  weight = sum w |x| M / |D|,  count = sum w M / |D|

over the terms w x^2 / D (w = 1; doubles of equal spins with i < j and a < b), M, the scale L
and the smallest gap. The components are compared with the sums of these terms as well.

Cases named *-ov, *-co, *-cv and closed-residual have a block of f that ought to vanish with
the norm d_s / 4 = 2 sqrt(e) L_s. It depends on the type, so that there is one case for each
number of bits. For the open shell the exact singles without this block must differ by at
least ten budgets, for at least one spin; this is checked here.

Usage:
  rohf-mp2-test-values.py > modules/posthf/tests/data/rohf-mp2-fixture.txt   regenerate
  rohf-mp2-test-values.py --check FILE   compare with FILE; exit status 1 if it differs
Every run makes the checks. Standard library only.

Fixture format: one record on a line, the first word being its kind; `#` starts a comment.
  case NAME ORBITALS N_ALPHA N_BETA FROZEN BITS   BITS 0 is for every type
  h P Q X;  eri P Q R S X   (pq|rs), one of the equivalent elements; absent ones are zero
  orbital SPIN P Q X;  level SPIN P X   semicanonical orbitals (columns Q) and energies
  budget M L GAP            GAP is `none` if there is no gap and no cut
  component NAME X WEIGHT COUNT   NAME is a, b, aa, bb or ab
  end NAME
X is a fraction of two integers; the numbers for the budget have 17 digits.
"""

import argparse
import importlib.util
import itertools
import math
import random
import sys
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools" / "symbolic"))
sys.dont_write_bytecode = True
import verify_rohf_mp2 as model  # noqa: E402

SPINS = (0, 1)
NAMES = ("a", "b", "aa", "bb", "ab")
BITS = (24, 53, 113, 256, 512)


def require(ok, what):
    if not ok:
        raise SystemExit(f"rohf-mp2-test-values: {what}")


# ---- models ------------------------------------------------------------------------------
def small_open_shell(block, size):
    """One closed, one open and one virtual orbital, all levels between -1 and 1. `size` is
    added to one element: `ov` f_ov of alpha, `co` f_co of beta, `cv` f_cv of alpha. The levels
    of the mixed classes are one apart, so that the first two act on the singles."""
    coupling, turn = F(1, 2), [[F(3, 5), F(4, 5)], [F(-4, 5), F(3, 5)]]
    one = lambda name: size if block == name else F(0)
    levels = [F(-1), F(0), F(1)], [F(-1), F(0), F(1)]
    q_alpha, f_alpha = model.prescribed((turn, model.unit(1)), levels[0], [[one("cv") - coupling], [one("ov")]])
    q_beta, f_beta = model.prescribed((model.unit(1), turn), levels[1], [[one("co"), coupling]])
    g = {key: x / 4 for key, x in model.random_repulsion(3, random.Random(3)).items()}
    return model.with_focks(g, (2, 1), f_alpha, f_beta, (q_alpha, q_beta), levels)


def uncoupled(seed):
    """An open shell without any occupied-virtual element of f: stationary for UHF as well."""
    numbers, k, n = random.Random(seed), 5, (3, 2)
    levels = ([F(-5), F(-4), F(-2), F(1), F(3)], [F(-9, 2), F(-3), F(1, 2), F(2), F(3)])
    frames = []
    for s, coupling in zip(SPINS, ([[F(0)] * 2] * 3, [[F(0)] * 3] * 2)):
        turns = model.orthogonal(n[s], numbers), model.orthogonal(k - n[s], numbers)
        frames.append(model.prescribed(turns, levels[s], coupling))
    (q_alpha, f_alpha), (q_beta, f_beta) = frames
    return model.with_focks(model.random_repulsion(k, numbers), n, f_alpha, f_beta, (q_alpha, q_beta), levels)


def closed_residual(size):
    """Two closed and two virtual orbitals; the Frobenius norm of f_ia is `size` for each spin."""
    numbers = random.Random(9)
    levels = [F(-1), F(-3, 4), F(3, 4), F(1)]
    coupling = [[size * F(1, 5), size * F(-2, 5)], [size * F(2, 5), size * F(4, 5)]]
    q, f = model.prescribed((model.orthogonal(2, numbers), model.orthogonal(2, numbers)), levels, coupling)
    g = {key: x / 4 for key, x in model.random_repulsion(4, numbers).items()}
    field = model.mean_field(g, (2, 2), 4, 0)
    h = [[f[p][r] - field[p][r] for r in range(4)] for p in range(4)]
    return model.Model(h, g, (2, 2), (q, q), (levels, levels))


# ---- one case ----------------------------------------------------------------------------
def focks(m):
    out = []
    for s in SPINS:
        field = model.mean_field(m.g, m.n, m.k, s)
        out.append([[x + y for x, y in zip(*rows)] for rows in zip(m.h, field)])
    return out


def lowest(m, count):
    """The numbers of the `count` lowest occupied levels of each spin, with a cut."""
    out = []
    for s in SPINS:
        order = sorted(range(m.n[s]), key=lambda i: m.levels[s][i])
        require(count in (0, m.n[s]) or m.levels[s][order[count]] > m.levels[s][order[count - 1]], "a degenerate cut")
        out.append(tuple(sorted(order[:count])))
    return tuple(out)


def terms(m, frozen):
    """name -> list of (coupling, denominator) in semicanonical orbitals, for the budget."""
    f, c, e, n, k = focks(m), m.frame, m.levels, m.n, m.k
    hol = [[i for i in range(n[s]) if i not in frozen[s]] for s in SPINS]
    vir = [range(n[s], k) for s in SPINS]
    out = {}
    for s in SPINS:
        fs = model.congruent(c[s], f[s])
        for p, q in itertools.product(range(k), repeat=2):
            if (p < n[s]) == (q < n[s]):
                require(fs[p][q] == (e[s][p] if p == q else 0), "the orbitals are not semicanonical")
        out["ab"[s]] = [(fs[i][a], e[s][i] - e[s][a]) for i in hol[s] for a in vir[s]]
        g = model.transformed(m.g, k, c[s], c[s])
        out["ab"[s] * 2] = [(g[i, a, j, b] - g[i, b, j, a], e[s][i] + e[s][j] - e[s][a] - e[s][b])
                            for i, j in itertools.combinations(hol[s], 2) for a, b in itertools.combinations(vir[s], 2)]
    g = model.transformed(m.g, k, c[0], c[1])
    out["ab"] = [(g[i, a, j, b], e[0][i] + e[1][j] - e[0][a] - e[1][b])
                 for i in hol[0] for j in hol[1] for a in vir[0] for b in vir[1]]
    return out


def solved(m, frozen):
    """The five components from the equation between determinants."""
    if any(frozen):
        numbers, frame = random.Random(77), []
        for s in SPINS:
            # The core first, then the other occupied and the virtual orbitals, each turned.
            order = list(frozen[s]) + [p for p in range(m.k) if p not in frozen[s]]
            sorted_frame = [[row[p] for p in order] for row in m.frame[s]]
            turn = model.direct_sum(model.unit(len(frozen[s])), model.orthogonal(m.n[s] - len(frozen[s]), numbers),
                                    model.orthogonal(m.k - m.n[s], numbers))
            frame.append(model.times(sorted_frame, turn))
        first = tuple(tuple(range(len(ids))) for ids in frozen)
        x = model.Orbitals(m, frame, first)
    else:
        x = model.Orbitals(m, [model.unit(m.k)] * 2)
    coupled, psi, _ = model.oracle(x)
    return model.components(x, coupled, psi)


class Case:
    def __init__(self, name, m, count, bits=0):
        self.name, self.m, self.count, self.bits = name, m, count, bits
        frozen = lowest(m, count)
        self.value = solved(m, frozen)
        self.terms = terms(m, frozen)
        for key in NAMES:
            require(self.value[key] == sum((x * x / d for x, d in self.terms[key]), F(0)), f"{name}: component {key}")
        f = focks(m)
        self.stationary = max([F(1)] + [abs(f[s][p][p]) for s in SPINS for p in range(m.k)])
        self.scale = max([self.stationary] + [abs(x) for s in SPINS for x in m.levels[s]])
        self.largest = max([self.scale] + [abs(x) for x in m.g.values()])
        gaps = []
        for s in SPINS:
            occupied, virtual = m.levels[s][:m.n[s]], m.levels[s][m.n[s]:]
            if occupied and virtual:
                gaps.append(min(virtual) - max(occupied))
            if 0 < count < m.n[s]:
                kept = [x for i, x in enumerate(occupied) if i not in frozen[s]]
                gaps.append(min(kept) - max(occupied[i] for i in frozen[s]))
        self.gap = min(gaps) if gaps else None
        require(self.gap is None or self.gap > 0, f"{name}: a gap")
        self.weight = {key: sum((abs(x) * self.largest / abs(d) for x, d in t), F(0)) for key, t in self.terms.items()}
        self.number = {key: sum((self.largest / abs(d) for _, d in t), F(0)) for key, t in self.terms.items()}

    def budget(self, key, bits):
        """64 K e (L / gap) A_x of docs/verification/mp2.md, "Budgets"."""
        if not self.terms[key]:
            return F(0)
        unit = 64 * self.m.k * F(2) ** (1 - bits)
        return unit * self.scale / self.gap * (self.weight[key] + unit * self.largest * self.number[key])

    def records(self):
        m = self.m
        yield f"case {self.name} {m.k} {m.n[0]} {m.n[1]} {self.count} {self.bits}"
        for p, q in itertools.combinations_with_replacement(range(m.k), 2):
            require(m.h[p][q] == m.h[q][p], "h is not symmetric")
            if m.h[p][q]:
                yield f"h {p} {q} {m.h[p][q]}"
        pairs = list(itertools.combinations_with_replacement(range(m.k), 2))
        for (p, q), (r, s) in itertools.combinations_with_replacement(pairs, 2):
            x = m.g[p, q, r, s]
            for key in ((q, p, r, s), (p, q, s, r), (r, s, p, q)):
                require(m.g[key] == x, "the integrals are not symmetric")
            if x:
                yield f"eri {p} {q} {r} {s} {x}"
        for s, spin in enumerate(("alpha", "beta")):
            for p, q in itertools.product(range(m.k), repeat=2):
                if m.frame[s][p][q]:
                    yield f"orbital {spin} {p} {q} {m.frame[s][p][q]}"
            for p, x in enumerate(m.levels[s]):
                yield f"level {spin} {p} {x}"
        number = lambda x: "none" if x is None else f"{float(x):.17g}"
        yield f"budget {number(self.largest)} {number(self.scale)} {number(self.gap)}"
        for key in NAMES:
            yield f"component {key} {self.value[key]} {number(self.weight[key])} {number(self.number[key])}"
        yield f"end {self.name}"


def quarter(bits):
    """2 sqrt(e), a quarter of d_s for the scale one, to 32 digits below the type."""
    digits = 2 * bits + 64
    return F(math.isqrt(4 * 2 ** (1 - bits + 2 * digits)), 2 ** digits)


def cases():
    mixed = model.open_shell(2, 2, 11)
    yield Case("open", mixed, 0)
    yield Case("open-core", mixed, 1)
    two = model.open_shell(2, 2, 13, 2)
    yield Case("two-open", two, 0)
    yield Case("two-open-core", two, 1)
    alone = Case("alpha-singles", model.open_shell(1, 3, 12), 1)
    require(alone.value["a"] < 0 and not any(alone.terms[key] for key in ("b", "aa", "bb", "ab")), "alpha singles alone")
    yield alone
    triplet = Case("no-beta", model.open_shell(0, 3, 14, 2), 0)
    require(triplet.value["aa"] < 0 and not any(triplet.terms[key] for key in ("b", "bb", "ab")), "no beta electron")
    yield triplet
    full = Case("no-alpha-virtual", model.open_shell(2, 0, 15, 2), 0)
    require(full.value["bb"] < 0 and not any(full.terms[key] for key in ("a", "aa", "ab")), "no alpha virtual")
    yield full
    pair = Case("conjugate-pair", model.conjugate_pair(41, F(1, 8), F(3, 8))[0], 0)
    fs = model.congruent(pair.m.frame[0], focks(pair.m)[0])
    require(all(abs(fs[i][a]) == F(3, 8) for i, a in ((0, 4), (1, 3))), "different rows of the pair")
    yield pair
    yield Case("pair-uncoupled", model.conjugate_pair(41, F(0), F(0))[0], 0)
    one, other = model.open_shell(1, 1, 31), model.open_shell(1, 2, 32)
    both, place = model.side_by_side(one, other)
    for count in (0, 1):
        parts = [Case(f"system-{i}-{count}", m, count) for i, m in ((1, one), (2, other))]
        whole = Case(f"systems-{count}", both, 2 * count)
        union = tuple(tuple(i for i, (_, p) in enumerate(place) if p < count) for _ in SPINS)
        require(lowest(both, 2 * count) == union, "the core is not the union of both")
        require(all(whole.value[key] == sum(p.value[key] for p in parts) for key in NAMES), "the systems do not add")
        yield from (*parts, whole)
    same = Case("uhf-too", uncoupled(51), 0)
    require(not any(x for key in "ab" for x, _ in same.terms[key]), "singles of a UHF solution")
    yield same
    yield Case("uhf-too-core", uncoupled(51), 1)
    closed = Case("closed", closed_residual(F(0)), 0)
    require(closed.value["a"] == closed.value["b"] == 0 > closed.value["ab"], "singles of a stationary closed shell")
    yield closed
    for bits in BITS:
        size = quarter(bits)
        clean = Case("clean", small_open_shell("", F(0)), 0)
        require(clean.stationary == clean.scale == 1, "the scale of the small model")
        for block in ("ov", "co", "cv"):
            case = Case(f"open-{block}", small_open_shell(block, size), 0, bits)
            require(case.stationary == 1, "the scale of the small model")
            f = focks(case.m)
            found = {"ov": f[0][1][2], "co": f[1][0][1], "cv": f[0][0][2] + f[1][0][2]}
            require(all(x == (size if key == block else 0) for key, x in found.items()), "the block is not the chosen one")
            seen = [abs(case.value[key] - clean.value[key]) >= 10 * case.budget(key, bits) for key in "ab"]
            require(any(seen), f"open-{block}, {bits} bits: the block is not seen in the singles")
            yield case
        case = Case("closed-residual", closed_residual(size), 0, bits)
        require(case.stationary == 1, "the scale of the closed shell")
        require(all(-case.value[key] >= 10 * case.budget(key, bits) for key in "ab"), "singles of the closed shell")
        yield case


def text():
    lines = ["# Written by tools/reference/rohf-mp2-test-values.py, which describes the format."]
    for case in cases():
        lines += case.records()
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(prog="rohf-mp2-test-values")
    parser.add_argument("--check", type=Path, metavar="FILE")
    options = parser.parse_args()
    made = text()
    if options.check is None:
        sys.stdout.write(made)
        return 0
    if options.check.read_text(encoding="utf-8") != made:
        print(f"{options.check} differs from the values of this program", file=sys.stderr)
        return 1
    print(f"{made.count(chr(10) + 'case ')} cases, equal")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
