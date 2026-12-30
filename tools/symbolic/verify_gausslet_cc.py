#!/usr/bin/env python3
"""Checks of the derivations of coupled cluster in the product basis of gausslets (G6).

Derivation: docs/derivations/gausslet/gausslet-cc.md.

Exact with SymPy: every difference simplifies to zero. Assumptions are stated at each check.

GCL-TR-004  GCL-EQ-104: source and ladder of CC-EQ-020 on the sites, for undetermined orbitals,
            amplitudes and interaction. GCL-EQ-105: action of the ladder on a vector.
GCL-TR-006  GCL-EQ-106: the variance of the estimate to first order, for undetermined moments, and the
            next order, the bias.
GCL-TR-007  GCL-EQ-107 by integration for all exponents up to three; the kinetic form for the three
            distances from the chain rule.
GCL-TR-008  GCL-EQ-108 and GCL-EQ-109 for undetermined positive exponents and places: norm, mean and
            covariance of the product; the kinetic elements by differentiation; the mean of 1/r over a
            normal distribution through its transform.

Numerical, with 40 digits, and no proof:

GCL-TR-002  GCL-EQ-102: on a random model with two occupied and six other orbitals, of which three
            combinations are active, the rest falls with the fourth power of the interaction, and
            without the missing term with the third.

Not checked here: which terms of CC-EQ-020 vanish outside of the active space (GCL-TR-004), which the
dense program compares element by element; GCL-TR-001, whose orders the numerical check supports.

Usage: verify_gausslet_cc.py
"""
import itertools
import random
import sys
from decimal import Decimal, getcontext

try:
    import sympy as sp
except ImportError:
    print('verify_gausslet_cc: SymPy is not available')
    sys.exit(77)


def zero(name, expression):
    entries = expression if isinstance(expression, sp.MatrixBase) else [expression]
    if any(sp.expand(x) != 0 and sp.cancel(sp.together(x)) != 0 and sp.simplify(x) != 0 for x in entries):
        raise SystemExit(f'{name}: difference is not zero')
    print(f'{name}: exact', flush=True)


def matrix(name, rows, columns):
    return sp.Matrix(rows, columns, lambda i, j: sp.Symbol(f'{name}{i}{j}', real=True))


def ladder():
    """Two occupied, two active orbitals and any two bras on two sites; nothing is orthogonal here,
    because the relation does not need it."""
    n = 2
    c, x, bras = matrix('c', n, 2), matrix('x', n, 2), matrix('b', n, 2)
    s, t = matrix('s', 2, 2), matrix('t', 2, 2)  # t_i^a in row a; t_ij^cd for one pair
    v = sp.Matrix(n, n, lambda i, j: sp.Symbol(f'v{min(i, j)}{max(i, j)}', real=True))
    y = c+x*s
    # Pi~ of GCL-EQ-002 on a function of the empty space, for which Pi is the identity.
    turned = (sp.eye(n)-x*s*c.T).T*bras

    def integral(p, q, r, u):
        """(pq|ru) of four vectors for the two-index interaction."""
        return sum(p[i]*q[i]*v[i, k]*r[k]*u[k] for i in range(n) for k in range(n))
    # CC-EQ-004: the creation index of a bra b loses sum_k (b . X s)_k c_k.
    dressed = bras-c*(bras.T*x*s).T
    zero('dressing of a creation index', turned-dressed)
    i, j = 0, 1
    a, b = dressed[:, 0], dressed[:, 1]
    left = integral(a, y[:, i], b, y[:, j])
    left += sum(integral(a, x[:, k], b, x[:, m])*t[k, m] for k in range(2) for m in range(2))
    pair = y[:, i]*y[:, j].T+x*t*x.T
    right = (turned[:, 0].T*v.multiply_elementwise(pair)*turned[:, 1])[0]
    zero('GCL-EQ-104', left-right)
    z = turned[:, 1]
    image = sp.Matrix([y[r, i]*sum(v[r, k]*y[k, j]*z[k] for k in range(n)) for r in range(n)])
    for p in range(2):
        potentials = [[sum(v[r, k]*x[k, q]*z[k] for k in range(n)) for q in range(2)] for r in range(n)]
        image += sp.Matrix([x[r, p]*sum(t[p, q]*potentials[r][q] for q in range(2)) for r in range(n)])
    zero('GCL-EQ-105, ladder', (turned[:, 0].T*image)[0]-right)


def ratio():
    """q = f m + u, q' = m + w with means zero of u, w; orders in a parameter e."""
    f, m, e, u, w = sp.symbols('f m e u w', real=True)
    vq, vs, cov, n = sp.symbols('Vq Vs C n', positive=True)
    series = sp.series((f*m+e*u)/(m+e*w), e, 0, 3).removeO()
    first, second = (sp.expand(series.coeff(e, k)) for k in (1, 2))

    def mean(x):
        """Second moments of means of n independent samples."""
        x = sp.Poly(sp.expand(x), u, w)
        known = {(2, 0): vq/n, (0, 2): vs/n, (1, 1): cov/n}
        return sum(coefficient*known[powers] for powers, coefficient in x.terms())
    zero('GCL-EQ-106', mean(first**2)-(vq+f**2*vs-2*f*cov)/(n*m**2))
    zero('GCL-TR-006, bias', mean(second)-(f*vs-cov)/(n*m**2))


def three_distances():
    s, u, t = sp.symbols('s u t', positive=True)
    zeta = sp.Symbol('zeta', positive=True)
    for a, b, c in itertools.product(range(4), repeat=3):
        inner = sp.integrate(sp.integrate(t**b*u**c, (t, 0, u)), (u, 0, s))
        value = sp.integrate(sp.expand(inner*s**a)*sp.exp(-2*zeta*s), (s, 0, sp.oo))
        k = a+b+c+2
        if sp.simplify(value-sp.factorial(k)/((b+1)*(b+c+2)*(2*zeta)**(k+1))) != 0:
            raise SystemExit(f'GCL-EQ-107: {a} {b} {c}')
    print('GCL-EQ-107: exact for 64 exponents')
    # grad_1 phi . grad_1 phi' + grad_2 phi . grad_2 phi' with phi a function of r1, r2 and u: the cross
    # terms are the cosines between r_1, r_2 and r_12. With the volume element r1 r2 u, up to a factor.
    r1, r2 = (s+t)/2, (s-t)/2
    p1, p2, pu, q1, q2, qu = sp.symbols('p1 p2 pu q1 q2 qu', real=True)
    cos1 = (r1**2+u**2-r2**2)/(2*r1*u)
    cos2 = (r2**2+u**2-r1**2)/(2*r2*u)
    form = p1*q1+p2*q2+2*pu*qu+cos1*(p1*qu+pu*q1)+cos2*(p2*qu+pu*q2)
    ps, pt, qs, qt = sp.symbols('ps pt qs qt', real=True)
    form = form.subs({p1: ps+pt, p2: ps-pt, q1: qs+qt, q2: qs-qt}, simultaneous=True)
    stated = (u*(s**2-t**2)*(ps*qs+pt*qt+pu*qu)+s*(u**2-t**2)*(pu*qs+ps*qu)+t*(s**2-u**2)*(pu*qt+pt*qu))
    # Half of the form times r1 r2 u, and the same constant for norm and potential: r1 r2 = (s^2-t^2)/4.
    zero('GCL-TR-007, kinetic form', sp.together(form/2*4*r1*r2*u-stated))
    charge = sp.Symbol('Z', positive=True)
    zero('GCL-TR-007, potential', sp.together((-charge/r1-charge/r2+1/u)*4*r1*r2*u
                                              - (-4*charge*s*u+s**2-t**2)))


def gaussians():
    """One direction on the axis with places A, B, and one across it with places zero: a power of each."""
    a, b, c, d, e, f = sp.symbols('a b c d e f', positive=True)
    A, B, C, D, x, y = sp.symbols('A B C D x y', real=True)
    n1, n2 = sp.Matrix([[a+c, -c], [-c, b+c]]), sp.Matrix([[d+f, -f], [-f, e+f]])
    v1, v2 = sp.Matrix([a*A, b*B]), sp.Matrix([d*C, e*D])
    k1, k2 = a*A**2+b*B**2, d*C**2+e*D**2
    r = sp.Matrix([x, y])

    def exponent(n, v, k):
        return -(r.T*n*r)[0]+2*(v.T*r)[0]-k
    zero('quadratic form', exponent(n1, v1, k1)+a*(x-A)**2+b*(y-B)**2+c*(x-y)**2)
    # The product has M = N + N' and v + v', here any symmetric matrix and any vector.
    m11, m12, m22, w1, w2 = sp.symbols('m11 m12 m22 w1 w2', real=True)
    m, total = sp.Matrix([[m11, m12], [m12, m22]]), sp.Matrix([w1, w2])
    mu = m.LUsolve(total)
    zero('GCL-EQ-108, exponent', exponent(m, total, 0)+((r-mu).T*m*(r-mu))[0]-(total.T*mu)[0])
    # The integral of exp(-r . M r) over the plane is pi / sqrt(det M), and its covariance M^-1 / 2.
    p, q, g = sp.symbols('p q g', real=True)
    big, small = sp.symbols('big small', positive=True)  # M = [[big, g], [g, small + g^2 / big]]
    inner = sp.integrate(sp.exp(-big*p**2), (p, -sp.oo, sp.oo))
    outer = sp.integrate(sp.exp(-small*q**2), (q, -sp.oo, sp.oo))
    square = big*(p+g*q/big)**2+small*q**2
    form = sp.Matrix([[big, g], [g, small+g**2/big]])
    zero('GCL-EQ-108, squares', square-(sp.Matrix([[p, q]])*form*sp.Matrix([p, q]))[0])
    zero('GCL-EQ-108, norm', (inner*outer)**2-sp.pi**2/form.det())
    # Moments in p' = p + g q / big and q, which are independent.
    moment = [sp.integrate(z**2*sp.exp(-w*z**2), (z, -sp.oo, sp.oo))*sp.sqrt(w/sp.pi)
              for z, w in ((p, big), (q, small))]
    covariance = sp.Matrix([[moment[0]+g**2/big**2*moment[1], -g/big*moment[1]],
                            [-g/big*moment[1], moment[1]]])
    zero('GCL-EQ-109, covariance', (covariance-form.inv()/2).applyfunc(sp.together))
    # Gradients: grad phi = -2 (N r - v) phi. Its mean product for one direction.
    left, right = (sp.Matrix([sp.diff(exponent(n, v, k), z) for z in (x, y)]) for n, v, k in
                   ((n1, v1, k1), (n2, v2, k2)))
    zero('GCL-EQ-109, gradients', (left+2*(n1*r-v1)).row_join(right+2*(n2*r-v2)))
    # For any mean and any covariance S / 2, of which those above are a case.
    s11, s12, s22, u1, u2 = sp.symbols('s11 s12 s22 u1 u2', real=True)
    inverse, mu = sp.Matrix([[s11, s12], [s12, s22]]), sp.Matrix([u1, u2])
    z1, z2 = sp.symbols('z1 z2', real=True)  # r - mu
    z = sp.Matrix([z1, z2])
    for electron in (0, 1):
        product = (2*(n1*(z+mu)-v1)[electron])*(2*(n2*(z+mu)-v2)[electron])
        poly = sp.Poly(sp.expand(product), z1, z2)
        known = {(0, 0): 1, (2, 0): inverse[0, 0]/2, (0, 2): inverse[1, 1]/2, (1, 1): inverse[0, 1]/2,
                 (1, 0): 0, (0, 1): 0}
        value = sum(co*known[powers] for powers, co in poly.terms())/2
        # A third of the first term for each direction; only that of the axis has the second one.
        stated = 2*((n1*inverse*n2)[electron, electron]/2
                    + (n1*mu-v1)[electron]*(n2*mu-v2)[electron])
        zero(f'GCL-EQ-109, kinetic element of electron {electron+1}', sp.together(value-stated))
    # 1/r = (2/sqrt(pi)) int exp(-w^2 r^2) dw; its mean over a normal distribution with the variance
    # sigma/2 in each direction and the distance d of its center.
    w, sigma, distance, h = sp.symbols('w sigma d h', positive=True)
    one = sp.integrate(sp.exp(-(h-distance)**2/sigma-w**2*h**2), (h, -sp.oo, sp.oo))/sp.sqrt(sp.pi*sigma)
    zero('GCL-EQ-109, one direction', sp.simplify(one-sp.exp(-distance**2*w**2/(1+sigma*w**2))
                                                  / sp.sqrt(1+sigma*w**2)))
    # The product of three directions with d on one of them. New variable k = w / sqrt(1 + sigma w^2),
    # 0 < k < 1/sqrt(sigma), with dk = dw / (1 + sigma w^2)^(3/2).
    k = w/sp.sqrt(1+sigma*w**2)
    zero('GCL-EQ-109, substitution', sp.simplify(sp.diff(k, w)-(1+sigma*w**2)**sp.Rational(-3, 2)))
    k = sp.Symbol('k', positive=True)
    value = 2/sp.sqrt(sp.pi)*sp.integrate(sp.exp(-distance**2*k**2), (k, 0, 1/sp.sqrt(sigma)))
    zero('GCL-EQ-109, repulsion', sp.simplify(value-sp.erf(distance/sp.sqrt(sigma))/distance))
    zero('GCL-EQ-109, limit', sp.limit(sp.erf(distance/sp.sqrt(sigma))/distance, distance, 0)
         - 2/sp.sqrt(sp.pi*sigma))


def missing_term():
    """The CCSD equations are those in spin orbitals of the dense program, which has its tests."""
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from cc_gausslet import SpinOrbitals
    from mp2_gausslet import dot, normalized, times, turned
    getcontext().prec = 40
    generator = random.Random(4)

    def number(scale=1):
        return Decimal(round(generator.gauss(0, 1)*10**6))*scale/10**6
    n, v, active = 2, 6, 3
    m, every, empty = n+v, range(n+v), range(v)
    levels = [Decimal(x) for x in ('-1.2', '-0.7', '0.4', '0.9', '1.5', '1.9', '2.5', '3')]
    factors = [[[number() for _ in range(4)] for _ in every] for _ in every]
    g0 = [[[[sum((factors[p][q][k]+factors[q][p][k])*(factors[r][s][k]+factors[s][r][k])
                 for k in range(4))/20 for s in every] for r in every] for q in every] for p in every]
    x = []  # orthonormal active orbitals in the empty ones
    for _ in range(active):
        f = [number() for _ in empty]
        for o in x+x:
            f = [a-b*k for k in [dot(o, f)] for a, b in zip(f, o)]
        x.append(normalized(f))
    small = Decimal(10)**-30

    def closed(problem, single, double):
        """Residuals of the closed shell from those in spin orbitals, dressed by the singles."""
        t = {}
        for i in range(n):
            for j in range(n):
                for a in range(v):
                    for b in range(v):
                        ab, ba = double[i, j][a][b], double[i, j][b][a]
                        for s in (0, 1):
                            p, q, c, d = (i, s), (j, 1-s), (a+n, s), (b+n, 1-s)
                            t[p, q, c, d], t[p, q, d, c] = ab, -ab
                            t[p, (j, s), c, (b+n, s)] = ab-ba
        h, g = problem.dressed(single)
        one, two = problem.residual(problem.fock(h, g), g, t, list(itertools.combinations(problem.o, 2)),
                                    list(itertools.combinations(problem.v, 2)))

        def element(i, j, a, b):
            for sign, p, q in ((1, i, j), (-1, j, i)):
                for turn, c, d in ((1, a, b), (-1, b, a)):
                    if (p, q, c, d) in two:
                        return sign*turn*two[p, q, c, d]
            raise KeyError
        return ([[one[(i, 0), (a+n, 0)] for a in empty] for i in range(n)],
                {(i, j): [[element((i, 0), (j, 1), (a+n, 0), (b+n, 1)) for b in empty] for a in empty]
                 for i in range(n) for j in range(n)})

    def product(p, q):
        """CC-EQ-022 for doubles."""
        return sum(p[k][a][b]*(2*q[k][a][b]-q[k][b][a]) for k in p for a in empty for b in empty)
    rests = []
    for strength in (Decimal('0.05'), Decimal('0.025')):
        g = [[[[strength*w for w in r] for r in q] for q in p] for p in g0]
        # So that the Fock matrix is the diagonal one of the levels for every strength.
        h = [[(levels[p] if p == q else 0)-sum(2*g[p][q][k][k]-g[p][k][k][q] for k in range(n))
              for q in every] for p in every]
        problem = SpinOrbitals(h, g, n)
        problem.solve(small)
        exact = sum(problem.energy())
        u = [[Decimal(p == q) for q in range(n+active)] for p in range(n)]
        u += [[Decimal(0)]*n+[f[a] for f in x] for a in empty]
        ut = turned(u)
        half = [[times(times(ut, [[g[p][q][r][s] for q in every] for p in every]), u) for s in every]
                for r in every]
        k = range(n+active)
        inner = [[times(times(ut, [[half[r][s][p][q] for s in every] for r in every]), u) for q in k]
                 for p in k]
        part = SpinOrbitals(times(times(ut, h), u), inner, n)
        single, double = part.solve(small)
        xt = turned(x)
        single = [[dot(row, s) for row in xt] for s in single]
        double = {key: times(times(xt, t), x) for key, t in double.items()}
        one, two = closed(problem, single, double)
        inside = max(abs(w) for t in two.values() for r in times(times(x, t), xt) for w in r)
        if inside > small*1000:
            raise SystemExit('GCL-EQ-102: residual in the active space')
        gap = {key: [[levels[key[0]]+levels[key[1]]-levels[n+a]-levels[n+b] for b in empty] for a in empty]
               for key in two}
        d = {key: [[w/e for w, e in zip(*r)] for r in zip(two[key], gap[key])] for key in two}
        outside = product(two, d)+2*sum(w*w/(levels[i]-levels[n+a]) for i, r in enumerate(one)
                                        for a, w in enumerate(r))
        # w d: the part of the residual that is linear in the doubles, without the levels. The residual is
        # quadratic in them, so the difference of two values is exact.
        nothing = [[Decimal(0)]*v for _ in range(n)]
        up, down = (closed(problem, nothing, {key: [[s*w for w in r] for r in t] for key, t in d.items()})[1]
                    for s in (1, -1))
        linear = {key: [[(up[key][a][b]-down[key][a][b])/2+gap[key][a][b]*d[key][a][b] for b in empty]
                        for a in empty] for key in d}
        rest = exact-sum(part.energy())-outside
        rests.append((rest, rest-product(d, linear)))
    orders = [[float((abs(a/b)).ln()/Decimal(2).ln()) for a, b in zip(*pair)]
              for pair in zip(rests, rests[1:])]
    print('GCL-EQ-102, numerical: orders of the rest without and with the missing term',
          [[round(w, 2) for w in pair] for pair in orders])
    if not (abs(orders[-1][0]-3) < 0.3 and abs(orders[-1][1]-4) < 0.3):
        raise SystemExit('GCL-EQ-102: another order')


if __name__ == '__main__':
    ladder()
    ratio()
    three_distances()
    gaussians()
    missing_term()
