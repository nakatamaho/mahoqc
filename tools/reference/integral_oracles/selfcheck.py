"""Cross-checks of the oracles (docs/verification/integrals.md, "Independent
oracles"), run before the oracles are used.

Checks (each records the largest disagreement):

boys        F_n(w) by gammainc and quad (and erf for n = 0) agree (inside
            boys_reference), and F_0 against erf (BOY-EQ-016) once more
            through the comparison rule below.
norm        Normalized primitives (GBS-EQ-005, GBS-EQ-006) have unit
            self-overlap under oracle 3, for every component with l <= 6.
os-exact    Oracle 3 against oracle 1 for the overlap and kinetic energy of
            all component pairs with l_a, l_b <= 3, and of sampled pairs with
            powers <= 3 per direction and l up to 6: exactly (rational
            cofactors), and the mpmath path (overlap, kinetic, and
            one_electron_blocks, unnormalized and normalized) against
            exact.evaluate of the exact integral at dps digits.
kin-sym     Kinetic symmetry KIN-EQ-103 of oracle 3, exactly, up to l = 6.
os-s        Oracle 3 against the s-type closed forms of oracle 1 (Boys (1950),
            Eqs. (17), (26)), numerically.
os-nai      Oracle 3 against oracle 2, nuclear attraction, l_a, l_b <= 6,
            sampled components.
os-eri      Oracle 3 against oracle 2, repulsion, l <= 6 on one, two, and
            four centers, including tight and diffuse exponents, sampled
            components.
eri-perm    Oracle 3 is invariant under the eight permutations of ERI-EQ-005
            on sampled components (an independent evaluation per order).
verify      The self-verification of oracle 3 works: a case with a loss of
            about 33 digits raises PrecisionLossError at guard 10 and passes
            at the default guard with the value of a guard-150 evaluation; a
            value that vanishes by symmetry but is computed as rounding noise
            is accepted as zero-level below 10^-dps times its bound.

Every oracle-3 value of the self-check is computed with verify=True, so the
double evaluation runs on the whole sample. The quick mode works at 30
digits, the full mode at 50; the full mode adds a few cases at 100 digits
(the precision used for binary128 references) to show that the guard
digits needed do not depend on dps.

Tolerance: two values x (oracle 3) and y (other oracle) at dps digits agree
if |x - y| <= 10^-(dps - 10) max(|x|, |y|), the oracle precision minus 10
digits, relative to the value. A component whose two values are both below
10^-(dps - 10) S is zero at this precision (for example an integral that
vanishes by symmetry); it must satisfy |x - y| <= 10^-(dps - 10) S and is
counted separately. S is the absolute companion of oracle 2 (an upper bound
of the integral of |integrand|) for os-nai and os-eri, and the largest
magnitude in the comparison group otherwise.
"""

from __future__ import annotations

import os
import random
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass, field
from fractions import Fraction as Fr
from typing import List

import mpmath

from . import exact, obara_saika, transform
from .boys_reference import boys, boys_erf
from .common import Primitive, Shell, cartesian_components, normalization_product

# ---------------------------------------------------------------------------
# Test data: rational centers and exponents (exact in every oracle).
# ---------------------------------------------------------------------------

R_A = (Fr(1, 10), Fr(-1, 5), Fr(3, 10))
R_B = (Fr(1, 2), Fr(7, 10), Fr(-2, 5))
R_C = (Fr(-3, 5), Fr(1, 4), Fr(9, 10))
R_D = (Fr(0), Fr(-4, 5), Fr(-1, 10))
# Two centers along the general direction (2, 3, 6)/7, 1.4 and 6 bohr apart.
R_NEAR = (R_A[0] + Fr(2, 5), R_A[1] + Fr(3, 5), R_A[2] + Fr(6, 5))
R_FAR = (R_A[0] + Fr(12, 7), R_A[1] + Fr(18, 7), R_A[2] + Fr(36, 7))

EXPONENT_PAIRS = ((Fr(3, 10), Fr(17, 10)), (Fr(50), Fr(1, 20)))
TIGHT, DIFFUSE = Fr(10000), Fr(1, 20)


def _pcenter(xa, ra, xb, rb):
    return tuple((xa * ra[i] + xb * rb[i]) / (xa + xb) for i in range(3))


@dataclass
class Result:
    name: str
    count: int = 0
    zero_count: int = 0
    max_rel: object = 0
    worst: str = ""
    failures: List[str] = field(default_factory=list)
    seconds: float = 0.0

    def merge(self, other: "Result") -> None:
        self.count += other.count
        self.zero_count += other.zero_count
        if other.max_rel > self.max_rel:
            self.max_rel = other.max_rel
            self.worst = other.worst
        self.failures.extend(other.failures)


def _compare_group(name, pairs, dps):
    """pairs: list of (label, x, y) or (label, x, y, scale); returns a Result.

    ``scale`` is the absolute companion of oracle 2 where available; the
    largest magnitude of the group is used otherwise.
    """
    res = Result(name)
    with mpmath.workdps(dps + 10):
        tol = mpmath.mpf(10) ** (-(dps - 10))
        group = max([max(abs(p[1]), abs(p[2])) for p in pairs] + [0])
        for item in pairs:
            label, x, y = item[:3]
            scale = item[3] if len(item) > 3 else group
            res.count += 1
            big = max(abs(x), abs(y))
            diff = abs(x - y)
            if big <= tol * scale:
                # Zero at this precision relative to the scale.
                res.zero_count += 1
                if diff > tol * scale:
                    res.failures.append(f"{name}: {label}: zero-level values differ by "
                                        f"{mpmath.nstr(diff, 3)} (scale {mpmath.nstr(scale, 3)})")
                continue
            rel = diff / big
            if rel > res.max_rel:
                res.max_rel = rel
                res.worst = label
            if diff > tol * big:
                res.failures.append(f"{name}: {label}: {mpmath.nstr(x, dps)} vs "
                                    f"{mpmath.nstr(y, dps)} (rel {mpmath.nstr(rel, 3)})")
    return res


# ---------------------------------------------------------------------------
# Individual checks (top-level functions, so that they can run in workers).
# ---------------------------------------------------------------------------

def task_boys(nmax, ws, dps):
    res = Result("boys")
    pairs = []
    for w in ws:
        wm = mpmath.mpf(w) if not isinstance(w, Fr) else mpmath.mpf(w.numerator) / w.denominator
        for n in range(nmax + 1):
            boys(n, wm, dps)  # raises BoysMismatch on disagreement
            res.count += 1
        with mpmath.workdps(dps + 30):
            pairs.append((f"F_0({mpmath.nstr(wm, 8)}) erf", boys(0, wm, dps), boys_erf(wm)))
    grp = _compare_group("boys", pairs, dps)
    grp.count += res.count
    return grp


def task_norm(lmax, dps):
    pairs = []
    for l in range(lmax + 1):
        for a in cartesian_components(l):
            for xi in (Fr(3, 10), Fr(50)):
                g = Primitive(a, xi, R_C)
                pairs.append((f"norm {a} xi={xi}", obara_saika.overlap(g, g, dps, normalized=True),
                              mpmath.mpf(1)))
    return _compare_group("norm", pairs, dps)


def task_exact(pairs_spec, block_specs, dps):
    """pairs_spec: list of (powers_a, xa, ra, powers_b, xb, rb);
    block_specs: list of (la, xa, ra, lb, xb, rb, normalized)."""
    res = Result("os-exact")
    pairs = []
    for pa, xa, ra, pb, xb, rb in pairs_spec:
        ga, gb = Primitive(pa, xa, ra), Primitive(pb, xb, rb)
        for kind, f3, f1, n3, n1 in (
                ("S", obara_saika.overlap_rational, exact.overlap_cofactor,
                 obara_saika.overlap, exact.overlap),
                ("T", obara_saika.kinetic_rational, exact.kinetic_cofactor,
                 obara_saika.kinetic, exact.kinetic)):
            # Exact path.
            c3 = f3(ga, gb)[0]
            c1 = f1(ga, gb)
            res.count += 1
            if c3 != c1:
                res.failures.append(f"os-exact {kind} {pa} {pb} xa={xa} xb={xb}: {c3} != {c1}")
            # mpmath path of the generator interface.
            pairs.append((f"{kind} mpf {pa} {pb} xa={xa} xb={xb}", n3(ga, gb, dps),
                          exact.evaluate(n1(ga, gb), dps)))
    for la, xa, ra, lb, xb, rb, normalized in block_specs:
        sa, sb = Shell(la, xa, ra), Shell(lb, xb, rb)
        blocks = obara_saika.one_electron_blocks(sa, sb, dps=dps, normalized=normalized)
        for i, ga in enumerate(sa.primitives()):
            for j, gb in enumerate(sb.primitives()):
                with mpmath.workdps(dps + 10):
                    f = normalization_product((ga, gb)) if normalized else 1
                for kind, n1 in (("overlap", exact.overlap), ("kinetic", exact.kinetic)):
                    with mpmath.workdps(dps + 10):
                        ref = exact.evaluate(n1(ga, gb), dps + 10) * f
                    pairs.append((f"block {kind} norm={normalized} {ga.powers} {gb.powers} "
                                  f"xa={xa} xb={xb}", blocks[kind][i][j], ref))
    grp = _compare_group("os-exact", pairs, dps)
    grp.count += res.count
    grp.failures = res.failures + grp.failures
    return grp


def task_kinetic_symmetry(spec):
    res = Result("kin-sym")
    for pa, xa, ra, pb, xb, rb in spec:
        ga, gb = Primitive(pa, xa, ra), Primitive(pb, xb, rb)
        t1 = obara_saika.kinetic_rational(ga, gb)[0]
        t2 = obara_saika.kinetic_rational(gb, ga)[0]
        res.count += 1
        if t1 != t2:
            res.failures.append(f"kin-sym {pa} {pb}: {t1} != {t2}")
    return res


def task_s_type(dps):
    pairs = []
    s = lambda x, r: Primitive((0, 0, 0), x, r)  # noqa: E731
    for xa, xb in EXPONENT_PAIRS:
        for rb in (R_A, R_B, R_FAR):
            ga, gb = s(xa, R_A), s(xb, rb)
            p = _pcenter(xa, R_A, xb, rb)
            for nuclei in ([(1, R_C)], [(Fr(3), p)], [(Fr(2), R_A), (Fr(1, 2), R_D)]):
                v3 = obara_saika.nuclear_attraction(ga, gb, nuclei, dps)
                v1 = exact.evaluate(exact.nuclear_attraction_s(ga, gb, nuclei), dps)
                pairs.append((f"NAI s xa={xa} xb={xb} Rb={rb} nuc={nuclei}", v3, v1))
    quartets = [
        (s(Fr(3, 10), R_A), s(Fr(17, 10), R_B), s(Fr(1, 2), R_C), s(Fr(2), R_D)),
        (s(Fr(3, 10), R_A), s(Fr(17, 10), R_A), s(Fr(1, 2), R_A), s(Fr(2), R_A)),
        (s(TIGHT, R_A), s(DIFFUSE, R_FAR), s(DIFFUSE, R_C), s(TIGHT, R_D)),
        (s(Fr(1), R_A), s(Fr(1), R_B), s(Fr(1), R_A), s(Fr(1), R_B)),  # P = Q
    ]
    for q in quartets:
        v3 = obara_saika.electron_repulsion(*q, dps)
        v1 = exact.evaluate(exact.electron_repulsion_s(*q), dps)
        pairs.append((f"ERI s {[(g.exponent, g.center) for g in q]}", v3, v1))
    return _compare_group("os-s", pairs, dps)


def task_nai(la, lb, xa, ra, xb, rb, nuclei, comps, dps, label):
    sa, sb = Shell(la, xa, ra), Shell(lb, xb, rb)
    ca, cb = cartesian_components(la), cartesian_components(lb)
    pairs = []
    for i, j in comps:
        ga, gb = sa.primitive(ca[i]), sb.primitive(cb[j])
        v3 = obara_saika.nuclear_attraction(ga, gb, nuclei, dps)
        v2, scale = transform.nuclear_attraction_with_scale(ga, gb, nuclei, dps)
        pairs.append((f"NAI {label} ({la}{lb}) {ca[i]} {cb[j]}", v3, v2, scale))
    return _compare_group("os-nai", pairs, dps)


def task_eri(shells, comps, dps, label):
    sh = [Shell(*s) for s in shells]
    cs = [cartesian_components(s.l) for s in sh]
    v3s = obara_saika.repulsion_components(*sh, components=comps, dps=dps)
    pairs = []
    for pos in comps:
        gs = [sh[n].primitive(cs[n][pos[n]]) for n in range(4)]
        v2, scale = transform.electron_repulsion_with_scale(*gs, dps=dps)
        pairs.append((f"ERI {label} l={[s.l for s in sh]} {[cs[n][pos[n]] for n in range(4)]}",
                      v3s[tuple(pos)], v2, scale))
    return _compare_group("os-eri", pairs, dps)


def task_verify(dps):
    """The double evaluation of oracle 3 detects a loss of digits and accepts
    zero-level values (module documentation of obara_saika)."""
    res = Result("verify")
    # l = 6 quartet, exponents 0.05 and 10^4 (diffuse first in each pair),
    # 6 bohr apart: these components lose about 33 digits.
    sh = [Shell(6, DIFFUSE, R_A), Shell(6, TIGHT, R_FAR), Shell(6, DIFFUSE, R_A),
          Shell(6, TIGHT, R_FAR)]
    comps = [(7, 7, 7, 7), (14, 14, 14, 14), (21, 21, 21, 21)]
    res.count += 1
    try:
        obara_saika.repulsion_components(*sh, components=comps, dps=dps, guard=10)
        res.failures.append("verify: guard 10 did not raise PrecisionLossError for a "
                            "case that loses about 33 digits")
    except obara_saika.PrecisionLossError:
        pass
    got = obara_saika.repulsion_components(*sh, components=comps, dps=dps)
    ref = obara_saika.repulsion_components(*sh, components=comps, dps=dps, guard=150,
                                           verify=False)
    pairs = [(f"guard 50 vs 150 {c}", got[c], ref[c]) for c in comps]
    # Overlap, kinetic and nuclear attraction of s and p_z functions whose centers
    # share a z coordinate that makes the rounded pair center differ from it:
    # the integrals vanish by symmetry but are computed as rounding noise.
    z = Fr(68, 621)
    ga = Primitive((0, 0, 0), Fr(78, 61), (0, 0, z))
    gb = Primitive((0, 0, 1), Fr(27, 25), (1, 0, z))
    for kind, fn, extra in (("overlap", obara_saika.overlap, ()),
                            ("kinetic", obara_saika.kinetic, ()),
                            ("nuclear attraction", obara_saika.nuclear_attraction,
                             ([(1, (Fr(1, 2), Fr(1, 3), z))],))):
        res.count += 1
        info = {}
        v = fn(ga, gb, *extra, dps, info=info)
        noise = fn(ga, gb, *extra, dps, verify=False)
        bound = info["bound"].get(())
        if noise == 0:
            res.failures.append(f"verify: {kind} zero test case is an exact zero; it does "
                                f"not exercise the zero-level rule")
        elif info["zero_level"] != [()] or not abs(v) <= mpmath.mpf(10) ** (-dps) * bound:
            res.failures.append(f"verify: {kind} symmetry zero not accepted as zero-level "
                                f"({mpmath.nstr(v, 5)}, info {info})")
    grp = _compare_group("verify", pairs, dps)
    grp.count += res.count
    grp.failures = res.failures + grp.failures
    return grp


def task_eri_perm(shells, comps, dps, label):
    sh = [Shell(*s) for s in shells]
    cs = [cartesian_components(s.l) for s in sh]
    pairs = []
    for pos in comps:
        a, b, c, d = (sh[n].primitive(cs[n][pos[n]]) for n in range(4))
        ref = obara_saika.electron_repulsion(a, b, c, d, dps)
        for order in ((b, a, c, d), (a, b, d, c), (b, a, d, c),
                      (c, d, a, b), (d, c, a, b), (c, d, b, a), (d, c, b, a)):
            pairs.append((f"perm {label} {[g.powers for g in order]}", ref,
                          obara_saika.electron_repulsion(*order, dps)))
    return _compare_group("eri-perm", pairs, dps)


# ---------------------------------------------------------------------------
# Plan
# ---------------------------------------------------------------------------

def _exact_specs(quick: bool, rng: random.Random):
    specs = []
    lmax = 2 if quick else 3
    geoms = [(R_A, R_B), (R_A, R_A), (R_A, R_NEAR)]
    if quick:
        geoms = geoms[:2]
    for ra, rb in geoms:
        for xa, xb in EXPONENT_PAIRS:
            for la in range(lmax + 1):
                for lb in range(lmax + 1):
                    for a in cartesian_components(la):
                        for b in cartesian_components(lb):
                            specs.append((a, xa, ra, b, xb, rb))
    # Powers <= 3 per direction with l up to 6 (and l = 3 in quick mode).
    hi = [a for l in range(3 if quick else 4, 7) for a in cartesian_components(l) if max(a) <= 3]
    nsample = 20 if quick else 150
    for _ in range(nsample):
        ra, rb = geoms[rng.randrange(len(geoms))]
        xa, xb = EXPONENT_PAIRS[rng.randrange(2)]
        specs.append((rng.choice(hi), xa, ra, rng.choice(hi), xb, rb))
    return specs


def _block_specs(quick: bool):
    """Shell pairs for the one_electron_blocks comparison with oracle 1."""
    lpairs = [(1, 2), (2, 2)] if quick else [(0, 0), (1, 0), (1, 2), (2, 1), (2, 3), (3, 3)]
    geoms = [(R_A, R_B), (R_A, R_A)] + ([] if quick else [(R_A, R_NEAR)])
    specs = []
    n = 0
    for ra, rb in geoms:
        for xa, xb in EXPONENT_PAIRS:
            for la, lb in lpairs:
                specs.append((la, xa, ra, lb, xb, rb, n % 2 == 1))
                n += 1
    return specs


def _kin_sym_specs(rng: random.Random, n: int):
    specs = []
    for _ in range(n):
        la, lb = rng.randrange(7), rng.randrange(7)
        specs.append((rng.choice(cartesian_components(la)), Fr(3, 10), R_A,
                      rng.choice(cartesian_components(lb)), Fr(17, 10), R_FAR))
    return specs


def _sample(rng, sizes, n):
    total = 1
    for s in sizes:
        total *= s
    if total <= n:
        out = [()]
        for s in sizes:
            out = [o + (i,) for o in out for i in range(s)]
        return out
    seen = set()
    while len(seen) < n:
        seen.add(tuple(rng.randrange(s) for s in sizes))
    return sorted(seen)


def build_plan(quick: bool, seed: int = 20261209):
    """List of (function, args) tasks."""
    rng = random.Random(seed)
    dps = 30 if quick else 50
    tasks = []

    # Boys function references.
    ws = [0, Fr(1, 10 ** 20), Fr(1, 1000), Fr(1, 2), 1, 7, 25, Fr(375, 10), 49, 100, 1000, 10 ** 5]
    tasks.append((task_boys, (12 if quick else 24, ws, dps)))
    tasks.append((task_norm, (6, dps)))

    # Oracle 3 against oracle 1, exact and through the mpmath path.
    specs = _exact_specs(quick, rng)
    blocks = _block_specs(quick)
    chunk = 60
    starts = list(range(0, len(specs), chunk))
    for n, k in enumerate(starts):
        tasks.append((task_exact, (specs[k:k + chunk], blocks[n::len(starts)], dps)))
    tasks.append((task_verify, (dps,)))
    tasks.append((task_kinetic_symmetry, (_kin_sym_specs(rng, 40 if quick else 300),)))
    tasks.append((task_s_type, (dps,)))

    # Oracle 3 against oracle 2, nuclear attraction.
    nai_geoms = [
        ("general", R_A, R_B, lambda xa, xb: [(1, R_C), (Fr(3), R_D)]),
        ("one-center", R_A, R_A, lambda xa, xb: [(Fr(2), R_A), (1, R_C)]),
        ("near", R_A, R_NEAR, lambda xa, xb: [(1, _pcenter(xa, R_A, xb, R_NEAR))]),
        ("far", R_A, R_FAR, lambda xa, xb: [(Fr(6), R_FAR), (1, R_D)]),
    ]
    per_pair = 2 if quick else 6
    lpairs = [(la, lb) for la in range(7) for lb in range(7)]
    if quick:
        lpairs = [(0, 0), (1, 2), (3, 1), (2, 4), (6, 0), (0, 6), (6, 6), (5, 3)]
    for n, (la, lb) in enumerate(lpairs):
        geos = nai_geoms if not quick else [nai_geoms[n % len(nai_geoms)]]
        for gi, (label, ra, rb, nuc) in enumerate(geos):
            xa, xb = EXPONENT_PAIRS[(n + gi) % 2]
            nla, nlb = (la + 1) * (la + 2) // 2, (lb + 1) * (lb + 2) // 2
            comps = _sample(rng, (nla, nlb), per_pair)
            tasks.append((task_nai, (la, lb, xa, ra, xb, rb, nuc(xa, xb), comps, dps, label)))

    # Oracle 3 against oracle 2, repulsion.
    def quartet(ls, kind, exps):
        if kind == "one":
            rs = (R_A,) * 4
        elif kind == "two":
            rs = (R_A, R_FAR, R_A, R_FAR) if exps[0] == TIGHT else (R_A, R_B, R_B, R_A)
        else:
            rs = (R_A, R_B, R_C, R_D)
        return tuple((ls[n], exps[n], rs[n]) for n in range(4))

    std = (Fr(3, 10), Fr(17, 10), Fr(1, 2), Fr(2))
    eri_cases = []
    lsets_low = [(1, 0, 0, 0), (1, 1, 0, 0), (1, 0, 1, 0), (2, 1, 1, 0), (2, 2, 2, 2),
                 (3, 2, 1, 0), (3, 3, 1, 1)]
    for ls in lsets_low if not quick else lsets_low[::3]:
        eri_cases.append((ls, "four", std))
    for l in (4, 5, 6) if not quick else (4, 6):
        shapes = [(l, 0, 0, 0), (0, 0, 0, l), (l, l, 0, 0), (l, 0, l, 0), (l, l, l, l)]
        if quick:
            shapes = [(l, 0, l, 0), (l, l, l, l)]
        for ls in shapes:
            for kind in ("one", "two", "four"):
                if quick and kind == "two" and ls != (l, l, l, l):
                    continue
                eri_cases.append((ls, kind, std))
    # Widely different exponents: tight and diffuse pairs, two and four centers.
    for l in (4, 5, 6) if not quick else (6,):
        combos = [(TIGHT, TIGHT, DIFFUSE, DIFFUSE), (DIFFUSE, DIFFUSE, TIGHT, TIGHT),
                  (TIGHT, DIFFUSE, TIGHT, DIFFUSE), (DIFFUSE, TIGHT, DIFFUSE, TIGHT)]
        if quick:
            combos = combos[2:3]
        for exps in combos:
            for kind in ("two", "four"):
                eri_cases.append(((l, l, l, l) if not quick else (l, 0, l, 0), kind, exps))
    per_quartet = 2 if quick else 5
    for ls, kind, exps in eri_cases:
        sh = quartet(ls, kind, exps)
        sizes = [(l + 1) * (l + 2) // 2 for l in ls]
        comps = _sample(rng, sizes, per_quartet)
        tasks.append((task_eri, (sh, comps, dps, f"{kind}-center exps={tuple(map(str, exps))}")))

    # Permutational symmetry of oracle 3.
    perm_cases = [((2, 1, 3, 0), "four", std), ((4, 2, 1, 3), "four", std)]
    if not quick:
        perm_cases.append(((6, 5, 4, 6), "four", std))
        perm_cases.append(((6, 6, 6, 6), "two", (TIGHT, DIFFUSE, TIGHT, DIFFUSE)))
    for ls, kind, exps in perm_cases:
        sh = quartet(ls, kind, exps)
        sizes = [(l + 1) * (l + 2) // 2 for l in ls]
        tasks.append((task_eri_perm, (sh, _sample(rng, sizes, 2 if quick else 4), dps, kind)))

    # Full mode: a few cases at 100 digits (binary128 references use up to
    # 100 digits); the default guard must suffice there as at 50 digits.
    if not quick:
        hi = 100
        for la, lb, (label, ra, rb, nuc), (xa, xb) in (
                (6, 6, nai_geoms[3], (TIGHT, DIFFUSE)),
                (6, 5, nai_geoms[2], EXPONENT_PAIRS[0])):
            nla, nlb = (la + 1) * (la + 2) // 2, (lb + 1) * (lb + 2) // 2
            tasks.append((task_nai, (la, lb, xa, ra, xb, rb, nuc(xa, xb),
                                     _sample(rng, (nla, nlb), 1), hi, f"{label} {hi} digits")))
        for ls, kind, exps in (((6, 0, 6, 0), "two", (DIFFUSE, TIGHT, DIFFUSE, TIGHT)),
                               ((6, 0, 6, 0), "four", std)):
            sh = quartet(ls, kind, exps)
            sizes = [(l + 1) * (l + 2) // 2 for l in ls]
            tasks.append((task_eri, (sh, _sample(rng, sizes, 1), hi,
                                     f"{kind}-center {hi} digits exps={tuple(map(str, exps))}")))
    return dps, tasks


def _run_task(task):
    fn, args = task
    t0 = time.time()
    try:
        res = fn(*args)
    except Exception as exc:  # report, do not hide
        res = Result(fn.__name__.replace("task_", ""))
        res.failures.append(f"{fn.__name__}: exception {type(exc).__name__}: {exc}")
    res.seconds = time.time() - t0
    return res


#: Default number of worker processes: small, so that the self-check does
#: not oversubscribe the processors when CTest runs tests in parallel.
DEFAULT_JOBS = 2


def run(quick: bool, jobs: int = DEFAULT_JOBS, verbose: bool = False, out=sys.stdout) -> int:
    dps, tasks = build_plan(quick)
    jobs = jobs or (os.cpu_count() or 1)
    t0 = time.time()
    print(f"integral oracles self-check: mode={'quick' if quick else 'full'}, "
          f"dps={dps}, tolerance=1e-{dps - 10} relative, tasks={len(tasks)}, jobs={jobs}",
          file=out, flush=True)
    totals = {}
    order = []
    # Longest tasks first for a better load balance.
    weighted = sorted(range(len(tasks)), key=lambda k: _weight(tasks[k]), reverse=True)
    def collect(res, done):
        if res.name not in totals:
            totals[res.name] = Result(res.name)
            order.append(res.name)
        totals[res.name].merge(res)
        totals[res.name].seconds += res.seconds
        if verbose:
            print(f"  [{done}/{len(tasks)}] {res.name}: {res.count} values, "
                  f"{len(res.failures)} failure(s), {res.seconds:.1f} s", file=out, flush=True)

    if jobs == 1:
        for n, k in enumerate(weighted, 1):
            collect(_run_task(tasks[k]), n)
    else:
        with ProcessPoolExecutor(max_workers=jobs) as pool:
            futures = [pool.submit(_run_task, tasks[k]) for k in weighted]
            for n, fut in enumerate(as_completed(futures), 1):
                collect(fut.result(), n)
    failed = 0
    for name in sorted(order):
        r = totals[name]
        status = "FAIL" if r.failures else "ok"
        rel = mpmath.nstr(r.max_rel, 3) if r.max_rel else "0 (identical values)"
        extra = f", treated as zero: {r.zero_count}" if r.zero_count else ""
        print(f"{status:4} {name:9} values={r.count}{extra}, largest relative "
              f"disagreement={rel}, cpu={r.seconds:.1f} s", file=out)
        if r.worst:
            print(f"     worst: {r.worst}", file=out)
        for f in r.failures[:20]:
            print(f"     {f}", file=out)
        failed += len(r.failures)
    print(f"elapsed {time.time() - t0:.1f} s; "
          f"{'FAILED with ' + str(failed) + ' disagreement(s)' if failed else 'all checks passed'}",
          file=out, flush=True)
    return 1 if failed else 0


def _weight(task):
    fn, args = task
    if fn is task_eri:
        shells, comps = args[0], args[1]
        return 10 + sum(s[0] for s in shells) * len(comps) * (args[2] / 25)
    if fn is task_nai:
        return 5 + (args[0] + args[1]) * len(args[7]) / 4 * (args[8] / 25)
    if fn is task_exact:
        return 8
    if fn is task_eri_perm:
        return 20
    if fn is task_verify:
        return 15
    return 1
