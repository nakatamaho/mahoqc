#!/usr/bin/env python3
"""Symbolic and exact verification of the trust-region BFGS derivation.

Derivation: docs/derivations/gradients/geometry-optimization.md. Normative
results: OPT-EQ-003 and OPT-EQ-005 of
docs/formulation/gradients/geometry-optimization.md. Plan:
docs/verification/gradients.md, "Mathematical correctness".

Every check uses exact arithmetic (SymPy symbols and rationals); no
floating-point number enters them, and each identity is checked by
simplifying the difference of its two sides to exactly zero.

Assumptions, as in the derivation ("Symbolic verification"): real entries;
B symmetric (positive definite where stated: OPT-EQ-105 is checked for
symbolic B, and positivity for exact positive definite rational instances);
y^T s > 0 for the update; eta >= 0. In SymPy every matrix entry is a real
symbol; positive definiteness enters only the rational instances.

OPT-TR-001  OPT-EQ-101 -> OPT-EQ-103. For a symbolic symmetric 3 x 3 matrix
            B, a symbolic eta and a symbolic step p, with g defined by the
            optimality condition (B + eta I) p = -g, the model change
            g^T p + p^T B p / 2 equals -p^T B p / 2 - eta |p|^2.
OPT-TR-002  OPT-EQ-102. For a diagonal positive B (eigenbasis) and symbolic
            g, p(eta) = -(B + eta I)^(-1) g has |p(eta)|^2 equal to
            sum_k g_k^2 / (b_k + eta)^2, and d|p|^2/d eta =
            -2 sum_k g_k^2 / (b_k + eta)^3 (strictly decreasing for b_k > 0,
            eta >= 0, g != 0); at eta = |g| / Delta every term is at most
            g_k^2 Delta^2 / |g|^2, so |p| <= Delta (checked on rational
            instances).
OPT-TR-003  OPT-EQ-005 -> OPT-EQ-104. For symbolic symmetric B and symbolic
            s, y: B_+ s = y, and B_+ is symmetric.
OPT-TR-004  OPT-EQ-105. For symbolic symmetric B and symbolic s, y, z:
            z^T B_+ z = [z^T B z - (z^T B s)^2 / (s^T B s)] + (y^T z)^2 / (y^T s);
            and for exact positive definite rational B with y^T s > 0, B_+ is
            positive definite (leading principal minors positive).
OPT-TR-005  OPT-EQ-106. For an orthogonal involution T (a mirror that
            exchanges the first two coordinates), a symbolic symmetric B with
            T B T^T = B and fixed vectors s, y (T s = s, T y = y):
            T B_+ T^T = B_+.

Exit status 0 when every check holds, 1 when one fails, and 77 when SymPy is
not installed (registered with CTest as SKIP_RETURN_CODE).
"""

import sys

try:
    import sympy as sp
except ImportError:  # pragma: no cover
    print("SymPy is not installed; skipped")
    sys.exit(77)

FAILURES = []
CHECKS = 0


def check(condition, message):
    global CHECKS
    CHECKS += 1
    if not condition:
        FAILURES.append(message)
        print("FAILED:", message)


def zero(expression):
    return sp.simplify(sp.expand(expression)) == 0


def symmetric(name, n=3):
    entries = {}
    for i in range(n):
        for j in range(i, n):
            entries[i, j] = entries[j, i] = sp.Symbol(f"{name}{i}{j}", real=True)
    return sp.Matrix(n, n, lambda i, j: entries[i, j])


def vector(name, n=3):
    return sp.Matrix(n, 1, lambda i, _: sp.Symbol(f"{name}{i}", real=True))


def bfgs(b, s, y):
    bs = b * s
    return b - (bs * bs.T) / (s.T * bs)[0] + (y * y.T) / (y.T * s)[0]


def tr_001():
    b, p = symmetric("b"), vector("p")
    eta = sp.Symbol("eta", real=True)
    g = -(b + eta * sp.eye(3)) * p
    model = (g.T * p)[0] + (p.T * b * p)[0] / 2
    check(zero(model - (-(p.T * b * p)[0] / 2 - eta * (p.T * p)[0])), "OPT-TR-001: OPT-EQ-103")


def tr_002():
    eta = sp.Symbol("eta", nonnegative=True)
    bk = [sp.Symbol(f"c{k}", positive=True) for k in range(3)]
    g = vector("g")
    b = sp.diag(*bk)
    p = -(b + eta * sp.eye(3)).inv() * g
    length = (p.T * p)[0]
    check(zero(length - sum(g[k] ** 2 / (bk[k] + eta) ** 2 for k in range(3))), "OPT-TR-002: |p(eta)|^2")
    check(zero(sp.diff(length, eta) + 2 * sum(g[k] ** 2 / (bk[k] + eta) ** 3 for k in range(3))),
          "OPT-TR-002: d|p|^2/d eta")
    # Rational instances: at eta = |g| / Delta the step lies in the ball.
    for curvatures, gradient, radius in (((1, 2, 4), (3, -1, 2), sp.Rational(1, 2)),
                                         ((sp.Rational(1, 10), 5, 7), (1, 1, 1), sp.Rational(1, 3))):
        gv = sp.Matrix(gradient)
        upper = sp.sqrt((gv.T * gv)[0]) / radius
        pv = -(sp.diag(*curvatures) + upper * sp.eye(3)).inv() * gv
        check(sp.simplify((pv.T * pv)[0] - radius ** 2) <= 0, "OPT-TR-002: bracket end inside the ball")


def tr_003():
    b, s, y = symmetric("b"), vector("s"), vector("y")
    plus = bfgs(b, s, y)
    check(all(zero(v) for v in (plus * s - y)), "OPT-TR-003: secant B+ s = y (OPT-EQ-104)")
    check(all(zero(v) for v in (plus - plus.T)), "OPT-TR-003: B+ symmetric")


def tr_004():
    b, s, y, z = symmetric("b"), vector("s"), vector("y"), vector("z")
    plus = bfgs(b, s, y)
    left = (z.T * plus * z)[0]
    bracket = (z.T * b * z)[0] - (z.T * b * s)[0] ** 2 / (s.T * b * s)[0]
    right = bracket + (y.T * z)[0] ** 2 / (y.T * s)[0]
    check(zero(left - right), "OPT-TR-004: OPT-EQ-105")
    # Positive definiteness on exact instances with y^T s > 0.
    instances = (
        (sp.Matrix([[2, 1, 0], [1, 3, 1], [0, 1, 4]]), sp.Matrix([1, -1, 2]), sp.Matrix([3, 1, 1])),
        (sp.Matrix([[sp.Rational(1, 2), 0, 0], [0, sp.Rational(1, 2), 0], [0, 0, sp.Rational(1, 2)]]),
         sp.Matrix([1, 0, 0]), sp.Matrix([sp.Rational(1, 1000), 5, -7])),
    )
    for bv, sv, yv in instances:
        assert (yv.T * sv)[0] > 0
        pv = bfgs(bv, sv, yv)
        minors = [pv[:k, :k].det() for k in range(1, 4)]
        check(all(m > 0 for m in minors), "OPT-TR-004: B+ positive definite for y^T s > 0")
        check(pv * sv == yv, "OPT-TR-004: exact secant on the instance")
    # Necessity: y^T s <= 0 gives s^T B+ s = y^T s <= 0.
    bv, sv, yv = instances[0][0], sp.Matrix([1, 0, 0]), sp.Matrix([-1, 2, 0])
    check((sv.T * bfgs(bv, sv, yv) * sv)[0] == (yv.T * sv)[0], "OPT-TR-004: s^T B+ s = y^T s")


def tr_005():
    t = sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 1]])
    a, c, d, f = (sp.Symbol(name, real=True) for name in ("a", "c", "d", "f"))
    b = sp.Matrix([[a, c, d], [c, a, d], [d, d, f]])
    check(t * b * t.T == b, "OPT-TR-005: B commutes with T")
    u, v, w, x = (sp.Symbol(name, real=True) for name in ("u", "v", "w", "x"))
    s, y = sp.Matrix([u, u, v]), sp.Matrix([w, w, x])
    check(t * s == s and t * y == y, "OPT-TR-005: s and y fixed")
    plus = bfgs(b, s, y)
    bs = b * s
    check(all(zero(e) for e in (t * bs * bs.T * t.T - bs * bs.T)), "OPT-TR-005: T B s s^T B T^T = B s s^T B")
    check(all(zero(e) for e in (t * y * y.T * t.T - y * y.T)), "OPT-TR-005: T y y^T T^T = y y^T")
    check(all(zero(e) for e in (t * plus * t.T - plus)), "OPT-TR-005: T B+ T^T = B+ (OPT-EQ-106)")


def main():
    for transformation in (tr_001, tr_002, tr_003, tr_004, tr_005):
        transformation()
    print(f"{CHECKS} checks, {len(FAILURES)} failures")
    return 1 if FAILURES else 0


if __name__ == "__main__":
    sys.exit(main())
