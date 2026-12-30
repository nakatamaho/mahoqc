#!/usr/bin/env python3
"""Exact checks of the second-order energy in the product basis of gausslets (G5).

Derivation: docs/derivations/gausslet/gausslet-mp2.md.

Exact algebra with SymPy: every identity difference simplifies to zero. Assumptions: all numbers are
real; F is symmetric with undetermined elements; the occupied orbital is a rational
unit vector, among three functions, or with the space X among the columns of a rational orthogonal
matrix of order four; G and all trial functions are undetermined. G is written with the solution of the pair equation, which exists because
GMP-AS-001 makes the operator positive. Spin parts are S (symmetric) and T (antisymmetric).

GMP-TR-001  MP2-EQ-006 to GMP-EQ-101 and GMP-EQ-003, with the parts of equal and opposite spin.
GMP-TR-002  GMP-EQ-102: the operator is symmetric and does not mix S and T; the functional around its
            minimum. GMP-EQ-005: the amplitudes make the functional in a space stationary, and its
            value is the sum of GMP-EQ-005.
GMP-TR-003  GMP-EQ-103 and GMP-EQ-006: no residual inside the space; the functional for any change;
            the exact remainder. GMP-EQ-007: the energy for any length of the step and its minimum.
GMP-TR-006  GMP-EQ-106: mean and variance over all sign vectors of three components, and the relation
            for the trace a of a symmetric and an antisymmetric matrix.
GMP-TR-009  GMP-EQ-109: the residual after a step; what is left less the lowering by a second step is a
            positive form of the pair operator, for any length and any direction.

Not checked here: that the operator is positive, and so every inequality, which are argued in the
derivation; GMP-TR-004, 005, 007, 008 and 010 to 012, which are no exact algebra or belong to other
programs.

Usage: verify_gausslet_mp2.py
"""
import itertools
import sys

try:
    import sympy as sp
except ImportError:
    print('verify_gausslet_mp2: SymPy is not available')
    sys.exit(77)


def zero(name, expression):
    entries = expression if isinstance(expression, sp.MatrixBase) else [expression]
    if any(sp.expand(x) != 0 and sp.cancel(sp.together(x)) != 0 for x in entries):
        raise SystemExit(f'{name}: difference is not zero')
    print(f'{name}: exact')


def matrix(name, rows, columns=None):
    return sp.Matrix(rows, columns or rows, lambda i, j: sp.Symbol(f'{name}{i}{j}', real=True))


def symmetric(name, n):
    return sp.Matrix(n, n, lambda i, j: sp.Symbol(f'{name}{min(i, j)}{max(i, j)}', real=True))


def colon(a, b):
    """A : B."""
    return sum(x*y for x, y in zip(a, b))


def parts(x):
    return (x+x.T)/2, (x-x.T)/2


# Orthogonal, no two columns alike: c, X and the rest.
Q = sp.Matrix([[1, 1, 1, 1], [1, -1, 1, -1], [1, 1, -1, -1], [1, -1, -1, 1]])/2
C, PI = Q[:, 0], sp.eye(4)-Q[:, 0]*Q[:, 0].T
PAIR = sp.Symbol('e', real=True)  # e_i + e_j


def operator(f, t, projector=PI):
    """GMP-EQ-002. Products are expanded at once, which keeps the later ones short."""
    left = (projector*f).expand()
    turned = (projector*t.T).expand().T
    return (left*turned+(projector*t).expand()*left.T-PAIR*t).expand()


def functional(g, f, u, projector=PI):
    """GMP-EQ-004."""
    return 2*colon(g, u)+colon(u, operator(f, u, projector))


def pairs():
    n = 3
    g, d = matrix('g', n), symmetric('d', n)  # (ia|jb), and the denominators, symmetric in a, b
    t = g.applyfunc(lambda x: x)
    for a, b in itertools.product(range(n), repeat=2):
        t[a, b] = g[a, b]/d[a, b]
    gs, gt = parts(g)
    ts, tt = parts(t)
    singlet, triplet = colon(gs, ts), colon(gt, tt)
    zero('GMP-EQ-101', colon(t, 2*g-g.T)-singlet-3*triplet)
    zero('GMP-EQ-101, second relation', colon(t, g)-singlet-triplet)
    # MP2-EQ-006 for one ordered pair i, j: both opposite spins, and for each spin the square of the
    # antisymmetrized integral over all a, b with the factor 1/4.
    same = 2*sum((g[a, b]-g[b, a])**2/d[a, b] for a in range(n) for b in range(n))/4
    zero('E_SS', same-2*triplet)
    zero('E_OS + E_SS', colon(t, g)+same-singlet-3*triplet)
    # The pair j, i has the transposed integrals and gives the same.
    zero('pair j, i', sp.Matrix([colon(parts(g.T)[k], parts(t.T)[k])-x for k, x in
                                 enumerate((singlet, triplet))]))


def around_minimum():
    c = sp.Matrix([1, 2, 2])/3  # one occupied orbital among three functions
    pi = sp.eye(3)-c*c.T

    def act(t):
        return operator(f, t, pi)
    f = symmetric('f', 3)
    s, u = ((pi*matrix(name, 3)*pi).expand() for name in 'su')
    zero('the operator is symmetric', colon(u, act(s))-colon(act(u), s))
    zero('the operator does not mix S and T', act(s.T)-act(s).T)
    # G with Pi G Pi = -A t for a given t, and anything outside.
    outside = matrix('o', 3)
    g = -act(s)+outside-pi*outside*pi
    zero('Pi G Pi = -A t', (pi*g*pi)+act(s))
    zero('GMP-EQ-102', functional(g, f, s+u, pi)-colon(g, s)-colon(u, act(u)))


def space(m):
    """F with a diagonal in X = columns 1 to m of Q, coupled to all else."""
    inner = symmetric('f', 4)
    for a, b in itertools.product(range(1, m+1), repeat=2):
        if a != b:
            inner[a, b] = 0
    return Q*inner*Q.T, Q[:, 1:m+1], [inner[a, a] for a in range(1, m+1)]


def in_space():
    f, x, levels = space(2)
    tau, change, outside = matrix('t', 2), matrix('u', 2), matrix('o', 4)

    def denominator(a, b):
        return PAIR-levels[a]-levels[b]
    # Any G, written with the amplitudes tau_ab = (x_a . G x_b) / (e_i + e_j - e_a - e_b), so that no
    # quotient occurs.
    inside = sp.Matrix(2, 2, lambda a, b: tau[a, b]*denominator(a, b))
    g = outside-x*x.T*outside*x*x.T+x*inside*x.T
    zero('integrals in the space', x.T*g*x-inside)
    value = functional(g, f, x*change*x.T)
    for a, b in itertools.product(range(2), repeat=2):
        zero(f'GMP-EQ-005, derivative {a}{b}',
             sp.diff(value, change[a, b]).subs({change[k]: tau[k] for k in range(4)}, simultaneous=True))
    zero('GMP-EQ-005, value', functional(g, f, x*tau*x.T)-colon(inside, tau))
    zero('GMP-EQ-006, no residual in the space', x.T*(PI*g*PI+operator(f, x*tau*x.T))*x)


def remainder():
    """An empty space of two functions, in whose coordinates everything is written."""
    f, t, u = symmetric('f', 2), matrix('t', 2), matrix('u', 2)
    d, second = matrix('d', 2), matrix('h', 2)
    theta, hat = sp.symbols('theta thetahat', real=True)

    def act(v):
        return f*v+v*f-PAIR*v
    g = -act(t)  # any G, written with the solution t of GMP-EQ-002

    def value(v):
        return 2*colon(g, v)+colon(v, act(v))
    exact, residual = colon(g, t), g+act(u)
    zero('GMP-EQ-103', value(u+d)-value(u)-2*colon(d, residual)-colon(d, act(d)))
    inverse = u-t  # of the residual
    zero('inverse of the residual', act(inverse)-residual)
    zero('GMP-EQ-006, remainder', value(u)-colon(residual, inverse)-exact)
    b, a = sp.symbols('b a', real=True)
    one = value(u-theta*d)
    zero('GMP-EQ-007', one-value(u)+2*theta*colon(residual, d)-theta**2*colon(d, act(d)))
    zero('GMP-EQ-007, minimum', -2*theta*b+theta**2*a+b**2/a-(theta-b/a)**2*a)
    # The second step.
    left, inverse = residual-theta*act(d), u-theta*d-t
    zero('GMP-EQ-109, residual after a step', left-g-act(u-theta*d))
    zero('GMP-EQ-109, inverse', act(inverse)-left)
    zero('GMP-EQ-109, what is left', one-exact-colon(left, inverse))
    lowering = 2*hat*colon(left, second)-hat**2*colon(second, act(second))
    rest = hat*second-inverse
    zero('GMP-EQ-109', colon(left, inverse)-lowering-colon(rest, act(rest)))


def signs():
    n = 3
    a, b = matrix('a', n), matrix('b', n)
    m = (a.T*b+b.T*a)/2
    values = []
    for z in itertools.product((1, -1), repeat=n):
        z = sp.Matrix(z)
        values.append(sp.expand(colon(a*z, b*z)))
    mean = sum(values)/len(values)
    zero('GMP-EQ-106, mean', mean-colon(a, b))
    variance = sum(sp.expand(v**2) for v in values)/len(values)-sp.expand(mean**2)
    zero('GMP-EQ-106, variance', variance-2*(colon(m, m)-sum(m[i, i]**2 for i in range(n))))
    f = symmetric('f', n)
    for name, d in zip(('S', 'T'), parts(a)):
        zero(f'GMP-EQ-009, trace a for {name}', colon(d, f*d+d*f)-2*(d.T*f*d).trace())


if __name__ == '__main__':
    pairs()
    around_minimum()
    in_space()
    remainder()
    signs()
