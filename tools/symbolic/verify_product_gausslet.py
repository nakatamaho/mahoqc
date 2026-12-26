#!/usr/bin/env python3
"""Exact checks of the product basis of mapped gausslets (G2;
it continues G1; both were accepted on 2026-12-26, G2 as documents).

Derivation: docs/derivations/gausslet/product-basis.md.

Exact algebra with SymPy: every identity difference simplifies to zero. Assumptions:
errors e, magnitudes a, core sizes, radii, lambda, delta, tau_0 positive; rho_s and L_s
positive; indices integer; matrices of small fixed order with undetermined elements.
Inequalities that rest on the Schwarz inequality, on traces or on the variational principle
are argued in the derivation and are not proved here.

GPB-TR-001  GPB-EQ-101: the telescoping sum for signed factors; its bound is the
            difference of two products and contains each cross term once.
GPB-EQ-003  the spacing at a merged nucleus: 17/16 below 1.031^2.
GPB-TR-002  GPB-EQ-102: the transform of a Gaussian gives sqrt(pi/zeta) at k = 0.
GPB-TR-003  GPB-EQ-104: the optimal lambda in the hydrogenic lower bound for any norm.
GPB-TR-004  GPB-EQ-114, GPB-EQ-105: the split of the kinetic form with the metric, the
            metric form for negative energies, and one nucleus with a scaled charge.
GPB-EQ-005, GPB-EQ-006, GPB-EQ-008
            action axis by axis against the Kronecker product, with the order of
            GPB-EQ-001; the interaction; the shifted inverse. Order 2 on each axis.
GPB-EQ-009  one and two orbitals: the Coulomb and exchange parts.
GPB-TR-005  GPB-EQ-107: the change of both vectors by the weights.
GPB-TR-006  GPB-EQ-108: the integral of 1/r^2 inside a sphere is 4 pi a.
GPB-TR-007  GPB-EQ-109: both ends as sums of nonnegative differences.
GPB-TR-008  GPB-EQ-110: product of two primitives, the integral of one product
            function, and the number of product functions for one site.
GPB-TR-009  GPB-EQ-111: the factor for the computed positive sum.
GPB-TR-011  GPB-EQ-113: overlap of two primitives without the Jacobian, the loss of one
            density, and the change of the bilinear form with its mixed term.
GPB-TR-010  GPB-EQ-112: the Laplacian from the coordinates, and the separation.

Usage: verify_product_gausslet.py
"""
import itertools

import sympy as sp


def zero(name, expression):
    if sp.simplify(expression) != 0:
        raise SystemExit(f'{name}: difference is not zero')
    print(f'{name}: exact')


def true(name, condition):
    if condition is not True and condition != sp.true:
        raise SystemExit(f'{name}: not shown')
    print(f'{name}: shown')


def products():
    a, b = sp.symbols('a1:4', real=True), sp.symbols('b1:4', real=True)  # exact, computed
    steps = [sp.prod(b[:k]) * (a[k] - b[k]) * sp.prod(a[k + 1:]) for k in range(3)]
    zero('GPB-EQ-101 telescoping sum', sum(steps) - (sp.prod(a) - sp.prod(b)))
    m, e = sp.symbols('m1:4', positive=True), sp.symbols('e1:4', positive=True)
    parts = [e[k] * sp.prod(m[:k]) * sp.prod(m[j] + e[j] for j in range(k + 1, 3))
             for k in range(3)]
    zero('GPB-EQ-101 bound', sum(parts) - (sp.prod(m[k] + e[k] for k in range(3)) - sp.prod(m)))


def factors():
    x, k = sp.symbols('x k', real=True)
    zeta = sp.symbols('zeta', positive=True)
    transform = sp.integrate(sp.exp(-zeta * x**2), (x, -sp.oo, sp.oo))
    zero('GPB-EQ-102 largest Fourier factor', transform - sp.sqrt(sp.pi / zeta))
    square = -zeta * (x + sp.I * k / (2 * zeta))**2 - k**2 / (4 * zeta)
    zero('GPB-EQ-102 exponent of the transform', sp.expand(square + zeta * x**2 + sp.I * k * x))
    true('GPB-EQ-003 spacing at a merged nucleus',
         sp.Rational(17, 16) < sp.Rational(1031, 1000)**2)


def sums():
    # n and s are the norms of grad f and f
    n, s, lam, a, r = sp.symbols('n s lambda a r', positive=True)
    bound = n**2 / (2 * lam) + lam * s**2 / 2
    zero('GPB-EQ-104 value at the optimum', bound.subs(lam, n / s) - n * s)
    zero('GPB-EQ-104 excess elsewhere', bound - n * s - (n - s * lam)**2 / (2 * lam))
    inner = sp.integrate(4 * sp.pi * r**2 / r**2, (r, 0, a))
    zero('GPB-EQ-108 inner part', inner - 4 * sp.pi * a)


def energies():
    # exact kinetic form k <= k^ + e (computed k^, error e), metric factor 1 + m, |m| <= delta
    k, e, delta, m, p, eps, charge = sp.symbols('k e delta m p varepsilon Z', positive=True)
    computed = sp.symbols('k_computed', real=True)
    zero('GPB-EQ-114 split', k * (1 + m) - computed - ((k - computed) + m * k))
    zero('GPB-EQ-114 bound', e + delta * (computed + e) - ((1 + delta) * e + delta * computed))
    # lowest root -p, metric form 1 + delta - t with t >= 0
    t = sp.symbols('t', nonnegative=True)
    zero('GPB-EQ-105 metric form', -p * (1 + delta - t) + p * (1 + delta) - p * t)
    zero('GPB-EQ-105 shift by the kernel',
         (1 + eps)**2 * charge**2 / 2 - charge**2 / 2 - charge**2 * (eps + eps**2 / 2))
    x = sp.symbols('x', positive=True)  # norm of grad f for norm 1, GPB-EQ-104
    lower = x**2 / 2 - (1 + eps) * charge * x
    zero('GPB-EQ-105 one nucleus',
         lower + (1 + eps)**2 * charge**2 / 2 - (x - (1 + eps) * charge)**2 / 2)
    c = sp.symbols('c', positive=True)  # count times unit roundoff, below 1/2
    gamma = c / (1 - c)
    zero('GPB-EQ-111 computed positive sum', gamma / (1 - gamma) - c / (1 - 2 * c))
    # y = (1 + a) y^, y' = (1 + b) y'^ with |a|, |b| <= v
    a, b, v = sp.symbols('a b v', real=True)
    zero('GPB-EQ-107 both vectors', (1 + a) * (1 + b) - 1 - (a + b + a * b))
    zero('GPB-EQ-107 largest change', (a + b + a * b).subs({a: v, b: v}) - ((1 + v)**2 - 1))
    # index d and f name the orbitals; m_d, m_f the minima; u_d, u the allowed distances
    fdd, fdf, ffd, fff, md, mf = sp.symbols('F_dd F_df F_fd F_ff m_d m_f', real=True)
    ud, uf = sp.symbols('eta_d eta', nonnegative=True)
    zero('GPB-EQ-109 lower end',
         (md - mf) - (fdd - ffd - ud) - ((ud - (fdd - md)) + (ffd - mf)))
    zero('GPB-EQ-109 upper end',
         (fdf - fff + uf) - (md - mf) - ((fdf - md) + (uf - (fff - mf))))
    zero('GPB-EQ-109 width for minimizers',
         (fdf - fff) - (fdd - ffd) - ((fdf - fdd) + (ffd - fff)))


def matrix(name):
    a = sp.symbols(f'{name}0:3', real=True)
    return sp.Matrix([[a[0], a[1]], [a[1], a[2]]])


def kron(a, b, c):
    """A x B x C with GPB-EQ-001: x runs fastest."""
    return sp.kronecker_product(c, b, a)


def operators():
    n, order = 2, lambda i: i[0] + 2 * (i[1] + 2 * i[2])
    triples = list(itertools.product(range(n), repeat=3))
    a, b, c = matrix('a'), matrix('b'), matrix('c')
    v = sp.Matrix(sp.symbols('v0:8', real=True))
    dense = kron(a, b, c) * v
    for i in triples:
        value = sum(c[i[2], z] * sum(b[i[1], y] * sum(a[i[0], x] * v[order((x, y, z))]
                                                     for x in range(n)) for y in range(n))
                    for z in range(n))
        if sp.expand(value - dense[order(i)]) != 0:
            raise SystemExit('GPB-EQ-005: wrong element')
    print('GPB-EQ-005 action axis by axis: exact')

    wx, wy, wz = (sp.symbols(f'w{t}0:2', positive=True) for t in 'xyz')
    w = [None] * 8
    for i in triples:
        w[order(i)] = wx[i[0]] * wy[i[1]] * wz[i[2]]
    left = sp.diag(*[1 / t for t in w]) * kron(a, b, c) * sp.diag(*[1 / t for t in w])
    scaled = [sp.diag(*[1 / t for t in u]) * m * sp.diag(*[1 / t for t in u])
              for u, m in ((wx, a), (wy, b), (wz, c))]
    zero('GPB-EQ-006 division on each axis', (left - kron(*scaled)).applyfunc(sp.simplify).norm())

    tau = sp.symbols('tau_0', positive=True)
    t = [sp.symbols(f't{s}0:2', nonnegative=True) for s in 'xyz']
    turn = [sp.Matrix([[sp.Rational(p, h), -sp.Rational(q, h)],
                       [sp.Rational(q, h), sp.Rational(p, h)]])
            for p, q, h in ((3, 4, 5), (5, 12, 13), (8, 15, 17))]
    kinetic = [u * sp.diag(*x) * u.T for u, x in zip(turn, t)]
    one = sp.eye(2)
    total = (kron(kinetic[0], one, one) + kron(one, kinetic[1], one) + kron(one, one, kinetic[2])
             + tau * sp.eye(8))
    diagonal = [None] * 8
    for i in triples:
        diagonal[order(i)] = 1 / (t[0][i[0]] + t[1][i[1]] + t[2][i[2]] + tau)
    u = kron(*turn)
    zero('GPB-EQ-008 shifted inverse',
         (total * u * sp.diag(*diagonal) * u.T - sp.eye(8)).applyfunc(sp.simplify).norm())


def closed_shell():
    n = 2
    d = {}
    for a, b, c, e in itertools.product(range(n), repeat=4):  # symmetry of real orbitals
        pair = tuple(sorted((tuple(sorted((a, b))), tuple(sorted((c, e))))))
        d[a, b, c, e] = sp.Symbol('d' + ''.join(map(str, sum(pair, ()))), real=True)

    def error(count):
        return sum(2 * d[a, a, b, b] - d[a, b, a, b]
                   for a in range(count) for b in range(count))
    zero('GPB-EQ-009 one orbital', error(1) - d[0, 0, 0, 0])
    zero('GPB-EQ-009 two orbitals', error(2) - (d[0, 0, 0, 0] + d[1, 1, 1, 1]
                                               + 4 * d[0, 0, 1, 1] - 2 * d[0, 1, 0, 1]))


def primitives():
    u, y, m, n = sp.symbols('u y m n', real=True)
    rho, stride = sp.symbols('rho_s L_s', positive=True)
    exponent = -((y - m)**2 + (y - n)**2) / (2 * rho**2)
    zero('GPB-EQ-110 product of two primitives',
         sp.expand(exponent + (y - (m + n) / 2)**2 / rho**2 + (m - n)**2 / (4 * rho**2)))
    one = sp.integrate(sp.exp(-(stride * u)**2 / rho**2), (u, -sp.oo, sp.oo))
    zero('GPB-EQ-110 charge of one function', one - sp.sqrt(sp.pi) * rho / stride)
    amplitude = (sp.pi * rho**2 / stride**2)**sp.Rational(-1, 4)
    overlap = sp.integrate(sp.exp(-(y - (m + n) / 2)**2 / rho**2), (y, -sp.oo, sp.oo)) / stride
    zero('GPB-EQ-113 overlap of two primitives',
         sp.simplify(amplitude**2 * overlap * sp.exp(-(m - n)**2 / (4 * rho**2)))
         - sp.exp(-(m - n)**2 / (4 * rho**2)))
    f, g, fc, gc = sp.symbols('f g f_c g_c', real=True)
    zero('GPB-EQ-113 discarded density', f * g - fc * gc - ((f - fc) * g + fc * (g - gc)))
    sa, sb, ta, tb = sp.symbols('s_a s_b t_a t_b', nonnegative=True)
    zero('GPB-EQ-113 loss of one density',
         ta * sb + (sa + ta) * tb - (ta * sb + sa * tb + ta * tb))
    # complete densities r, s and discarded ones p, q with any symmetric kernel, order 2
    kernel = matrix('k')
    r, s, p, q = (sp.Matrix(sp.symbols(f'{t}0:2', real=True)) for t in 'rspq')
    change = (r.T * kernel * s - (r - p).T * kernel * (s - q))[0]
    zero('GPB-EQ-113 both legs and mixed term',
         sp.expand(change - (p.T * kernel * s + r.T * kernel * q - p.T * kernel * q)[0]))
    for steps in (3, 9):  # centers a/(2 L_s) in one site
        true(f'GPB-EQ-110 functions for each site, stride {steps}',
             len({sp.Rational(a, 2 * steps) % 1 for a in range(4 * steps)}) == 2 * steps)


def two_centers():
    xi, eta, a, p = sp.symbols('xi eta A p', real=True)
    length = sp.symbols('R', positive=True)
    z1, z2 = sp.symbols('Z_1 Z_2', positive=True)
    # rho^2 and z of a point between the foci at -R/2 and R/2; tangents by differentiation
    rho = length / 2 * sp.sqrt((xi**2 - 1) * (1 - eta**2))
    z = length / 2 * xi * eta
    r1, r2 = length / 2 * (xi + eta), length / 2 * (xi - eta)
    zero('GPB-EQ-112 first distance', sp.expand(rho**2 + (z + length / 2)**2 - r1**2))
    zero('GPB-EQ-112 second distance', sp.expand(rho**2 + (z - length / 2)**2 - r2**2))
    zero('GPB-EQ-112 orthogonal coordinates',
         sp.diff(rho, xi) * sp.diff(rho, eta) + sp.diff(z, xi) * sp.diff(z, eta))
    h1 = sp.simplify(sp.diff(rho, xi)**2 + sp.diff(z, xi)**2)
    h2 = sp.simplify(sp.diff(rho, eta)**2 + sp.diff(z, eta)**2)
    unit = length**2 / 4 * (xi**2 - eta**2)
    zero('GPB-EQ-112 first scale', h1 - unit / (xi**2 - 1))
    zero('GPB-EQ-112 second scale', h2 - unit / (1 - eta**2))
    # sqrt(h1 h2) rho = R/2 unit, and rho sqrt(h2/h1) = R/2 (xi^2 - 1), squared
    zero('GPB-EQ-112 volume', h1 * h2 * rho**2 - (length / 2 * unit)**2)
    zero('GPB-EQ-112 first flux', rho**2 * h2 / h1 - (length / 2 * (xi**2 - 1))**2)
    zero('GPB-EQ-112 second flux', rho**2 * h1 / h2 - (length / 2 * (1 - eta**2))**2)
    x, y = sp.Function('X')(xi), sp.Function('Y')(eta)
    psi = x * y
    laplace = (sp.diff((xi**2 - 1) * sp.diff(psi, xi), xi)
               + sp.diff((1 - eta**2) * sp.diff(psi, eta), eta)) / unit
    residual = -laplace / 2 - (z1 / r1 + z2 / r2 - 2 * p**2 / length**2) * psi
    first = (sp.diff((xi**2 - 1) * sp.diff(x, xi), xi)
             + (length * (z1 + z2) * xi - p**2 * xi**2 + a) * x)
    second = (sp.diff((1 - eta**2) * sp.diff(y, eta), eta)
              + (length * (z2 - z1) * eta + p**2 * eta**2 - a) * y)
    zero('GPB-EQ-112 separation', residual + (first * y + second * x) / (2 * unit))


if __name__ == '__main__':
    products()
    factors()
    sums()
    energies()
    operators()
    closed_shell()
    primitives()
    two_centers()
