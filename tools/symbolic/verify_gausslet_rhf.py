#!/usr/bin/env python3
"""Exact checks of the closed-shell Hartree-Fock equations in the product basis of
gausslets (G3, proposed).

Derivation: docs/derivations/gausslet/gausslet-rhf.md.

Exact algebra with SymPy: every identity difference simplifies to zero. Assumptions:
h and V are real symmetric matrices of small fixed order with undetermined elements;
orthonormal vectors are rational examples, all other vectors are undetermined; radii,
exponents and the distance R are positive. The coordinates of two centers are real with
xi > 1 and -1 < eta < 1, so the volume R^3 (xi^2 - eta^2) / 8 is the positive root of the
Gram determinant that is compared.
Inequalities that rest on the variational principle, on positive elements or on an
eigenvalue, and all estimates to leading order, are argued in the derivation and are not
proved here.

GRH-TR-001  GRH-EQ-003, GRH-EQ-101: expectation values from the wave functions of two
            paired, two parallel and one electron.
GRH-EQ-004  the derivative of GRH-EQ-002, two orbitals on three sites.
GRH-EQ-005  invariance of the energy under a rotation of the orbitals.
GRH-EQ-006  the functional in a trial space from the transformed integrals.
GRH-EQ-010  J and K on the occupied orbital.
GRH-TR-002  GRH-EQ-102, GRH-EQ-103: both orders for one orbital on three sites and two
            orbitals on four sites, and the symmetry of the second.
            GRH-EQ-115: the square sum of the commutator, two orbitals of order four.
GRH-TR-003  GRH-EQ-104: the minimum of the quadratic model.
GRH-TR-007  GRH-EQ-108: identity and relaxation for two quadratic models with one variable
            and the same second derivative, at any point.
GRH-TR-004  GRH-EQ-105: the sum of squares.
GRH-TR-005  GRH-EQ-106: the change by the metric in first order.
GRH-TR-009  GRH-EQ-110: the derivative of the scaled energy.
GRH-TR-010  GRH-EQ-111: potential and repulsion of the hydrogenic density.
GRH-TR-011  GRH-EQ-112: volume, gradient and attraction from the coordinates.
            GRH-EQ-113: the equation for each l up to 6; the monopole of a density whose
            potential is known.
GRH-TR-012  GRH-EQ-114: the form with x = 1/xi, and the inequality for one trial function
            from the square of the difference.

Not checked here: GRH-EQ-107 (a sum of earlier results), the assumptions of the estimate
in GRH-EQ-108, and GRH-EQ-109 (the transpose of GPB-EQ-110).

Usage: verify_gausslet_rhf.py
"""
import sympy as sp


def zero(name, expression):
    entries = expression if isinstance(expression, sp.MatrixBase) else [expression]
    if any(sp.expand(x) != 0 and sp.simplify(x) != 0 for x in entries):
        raise SystemExit(f'{name}: difference is not zero')
    print(f'{name}: exact')


def symmetric(name, n):
    return sp.Matrix(n, n, lambda i, j: sp.Symbol(f'{name}{min(i, j)}{max(i, j)}', real=True))


def times(a, b):
    """Product element by element."""
    return a.multiply_elementwise(b)


def dot(a, b):
    return (a.T * b)[0]


def energy(h, v, c):
    """GRH-EQ-002 without the nuclear repulsion."""
    n = c.cols
    total = sum(2 * dot(c[:, a], h * c[:, a]) for a in range(n))
    for a in range(n):
        for b in range(n):
            total += 2 * dot(times(c[:, a], c[:, a]), v * times(c[:, b], c[:, b]))
            total -= dot(times(c[:, a], c[:, b]), v * times(c[:, a], c[:, b]))
    return total


def energy_orders(h, v, parts):
    """The orders 1 and 2 in t of GRH-EQ-002 for the orbitals parts[0] + t parts[1] + ..."""
    m, orders = parts[0].cols, range(3)
    result = [0, 0, 0]
    for a in range(m):
        for i in orders:
            for j in range(3 - i):
                result[i + j] += 2 * dot(parts[i][:, a], h * parts[j][:, a])

    def charges(a, b):
        return [sum((times(parts[i][:, a], parts[k - i][:, b]) for i in range(k + 1)),
                    sp.zeros(parts[0].rows, 1)) for k in orders]
    for a in range(m):
        for b in range(m):
            for left, right, factor in ((charges(a, a), charges(b, b), 2),
                                        (charges(a, b), charges(a, b), -1)):
                for i in orders:
                    for j in range(3 - i):
                        result[i + j] += factor * dot(left[i], v * right[j])
    return result[1:]


def fock(h, v, c, x):
    """GRH-EQ-004."""
    result = h * x
    for b in range(c.cols):
        result += times(2 * v * times(c[:, b], c[:, b]), x)
        result -= times(c[:, b], v * times(c[:, b], x))
    return result


def determinants():
    n = 3
    v = symmetric('v', n)
    c = sp.Matrix([sp.Rational(2, 7), sp.Rational(3, 7), sp.Rational(6, 7)])
    d = sp.Matrix([sp.Rational(3, 7), sp.Rational(-6, 7), sp.Rational(2, 7)])
    zero('orthonormal example', sp.Matrix([dot(c, c) - 1, dot(d, d) - 1, dot(c, d)]))

    def site_form(density, matrices):
        """The second line of GRH-EQ-003."""
        exchange = sum(v[i, k] * m[i, k]**2 for m in matrices for i in range(n)
                       for k in range(n))
        return dot(density, v * density) / 2 - exchange / 2

    # A pair: the amplitude for spin up on i and down on k is c_i c_k.
    pair = sum(v[i, k] * (c[i] * c[k])**2 for i in range(n) for k in range(n))
    zero('GRH-EQ-003 pair', pair - site_form(2 * times(c, c), [c * c.T, c * c.T]))
    # Two parallel electrons: the amplitude for i < k is a minor.
    minors = {(i, k): c[i] * d[k] - c[k] * d[i] for i in range(n) for k in range(i + 1, n)}
    parallel = sum(v[i, k] * x**2 for (i, k), x in minors.items())
    both = c * c.T + d * d.T
    charge = sp.Matrix([both[i, i] for i in range(n)])
    zero('GRH-EQ-003 parallel', parallel - site_form(charge, [both]))
    # One electron has no interaction. The operator with site charges needs its one-body term.
    charge = times(c, c)
    zero('GRH-EQ-003 one electron', site_form(charge, [c * c.T]))
    zero('GRH-EQ-101 one electron', sp.Matrix(n, n, lambda i, k: (
        charge[i] if i == k else 0) - charge[i] * charge[k]
        - (charge[i] if i == k else 0) + (c[i] * c[k])**2))
    for i in range(n):  # the fluctuation of parallel electrons, for each pair of sites
        for k in range(n):
            joint = sum(x**2 for p, x in minors.items() if i in p and k in p)
            own = sp.Matrix([both[j, j] for j in range(n)])
            zero(f'GRH-EQ-101 parallel {i}{k}',
                 joint - own[i] * own[k] - (both[i, i] if i == k else 0) + both[i, k]**2)


def operators():
    n, m = 3, 2
    h, v = symmetric('h', n), symmetric('v', n)
    c = sp.Matrix(n, m, sp.symbols('c0:6', real=True))
    e = energy(h, v, c)
    for a in range(m):
        gradient = sp.Matrix([sp.diff(e, c[i, a]) for i in range(n)])
        zero(f'GRH-EQ-004 derivative {a}', (gradient - 4 * fock(h, v, c, c[:, a])).expand())
    turn = sp.Matrix([[3, -4], [4, 3]]) / 5
    zero('GRH-EQ-005 rotation', (energy(h, v, c * turn) - e).expand())

    trial = sp.Matrix(n, m, sp.symbols('x0:6', real=True))
    y = sp.Matrix(m, 1, sp.symbols('y0:2', real=True))
    pairs = {(p, q): times(trial[:, p], trial[:, q]) for p in range(m) for q in range(m)}
    small = 2 * dot(y, trial.T * h * trial * y)
    small += sum(y[p] * y[q] * y[r] * y[s] * dot(pairs[p, q], v * pairs[r, s])
                 for p in range(m) for q in range(m) for r in range(m) for s in range(m))
    zero('GRH-EQ-006', (small - energy(h, v, trial * y)).expand())

    one, x = c[:, 0], c[:, 1]
    zero('GRH-EQ-010', times(v * times(one, one), one) - times(one, v * times(one, one)))
    left = dot(times(one, one), v * times(x, x)) - dot(times(one, x), v * times(one, x))
    square = sum(v[i, k] * (one[i] * x[k] - x[i] * one[k])**2 for i in range(n)
                 for k in range(n)) / 2
    zero('GRH-EQ-105', (left - square).expand())
    j_minus_k = times(x, v * times(one, one)) - times(one, v * times(one, x))
    zero('GRH-EQ-105 for J - K', (dot(x, j_minus_k) - square).expand())


def second_order(name, c, others):
    """GRH-EQ-102 for orthonormal c and displacements in the span of `others`."""
    n, m = c.rows, c.cols
    h, v = symmetric('h', n), symmetric('v', n)
    zero(f'{name}: orthonormal',
         sp.Matrix.hstack(c, others).T * sp.Matrix.hstack(c, others) - sp.eye(n))
    k = sp.Matrix(n - m, m, sp.symbols(f'k0:{(n - m) * m}', real=True))
    d = others * k
    # (c + t d)(1 + t^2 d^T d)^(-1/2) to second order.
    orders = energy_orders(h, v, [c, d, -c * (d.T * d) / 2])
    eps = sp.Matrix(m, m, lambda a, b: dot(c[:, a], fock(h, v, c, c[:, b])))
    projector = sp.eye(n) - c * c.T

    def hessian(x):
        """GRH-EQ-103."""
        s = sum((times(c[:, b], x[:, b]) for b in range(m)), sp.zeros(n, 1))
        columns = []
        for a in range(m):
            y = fock(h, v, c, x[:, a]) + 4 * times(c[:, a], v * s)
            for b in range(m):
                y -= x[:, b] * eps[b, a] + times(x[:, b], v * times(c[:, a], c[:, b]))
                y -= times(c[:, b], v * times(c[:, a], x[:, b]))
            columns.append(projector * y)
        return sp.Matrix.hstack(*columns)

    # GRH-EQ-115, with c as the orbitals of a small problem.
    f = sp.Matrix.hstack(*[fock(h, v, c, sp.eye(n)[:, i]) for i in range(n)])
    density = 2 * c * c.T
    commutator = f * density - density * f
    inside = f * c - c * eps
    zero(f'{name}: GRH-EQ-115',
         sum(x**2 for x in commutator) - 8 * sum(x**2 for x in inside))

    first = second = 0
    image = hessian(d)
    for a in range(m):
        r = fock(h, v, c, c[:, a]) - c * eps[:, a]
        first += 4 * dot(d[:, a], r)
        second += 2 * dot(d[:, a], image[:, a])
    zero(f'{name}: GRH-EQ-102 first order', orders[0] - first)
    zero(f'{name}: GRH-EQ-102 second order', orders[1] - second)
    other = others * sp.Matrix(n - m, m, sp.symbols(f'l0:{(n - m) * m}', real=True))
    image_other = hessian(other)
    zero(f'{name}: GRH-EQ-103 symmetric',
         sum(dot(other[:, a], image[:, a]) - dot(d[:, a], image_other[:, a])
             for a in range(m)))

    # GRH-EQ-106: functions with the overlaps 1 + t w.
    w = symmetric('w', m)
    slope = energy_orders(h, v, [c, -c * w / 2, sp.zeros(n, m)])[0]
    zero(f'{name}: GRH-EQ-106', slope + 2 * (eps * w).trace())


def quadratic():
    a = sp.Symbol('a', positive=True)
    r, d = sp.symbols('r d', real=True)
    model = 4 * d * r + 2 * a * d**2
    least = sp.solve(sp.diff(model, d), d)[0]
    zero('GRH-EQ-104', model.subs(d, least) + 2 * r**2 / a)
    # GRH-EQ-108: F = 2 a d^2 and F_d = 2 a (d - e)^2 with the residuals F'/4 and F_d'/4.
    e = sp.Symbol('e', real=True)
    complete, diagonal = 2 * a * d**2, 2 * a * (d - e)**2
    own, both = sp.diff(diagonal, d) / 4, sp.diff(complete, d) / 4
    zero('GRH-EQ-108 relaxation', complete - 2 * (own + (both - own))**2 / a)
    at_minimum = {d: e}
    zero('GRH-EQ-108 at the minimum of F_d',
         (diagonal - (diagonal - complete) - 2 * (both - own)**2 / a).subs(at_minimum))
    s, length, t = sp.symbols('s R T', positive=True)
    potential = sp.Function('V')
    scaled = s**2 * t + s * potential(s * length)
    slope = sp.diff(scaled, s).doit().subs(s, 1).doit()
    total = t + potential(length)
    zero('GRH-EQ-110', slope - (2 * t + potential(length) + length * sp.diff(total, length)))


def atoms():
    r, x, z = sp.symbols('r x Z', positive=True)
    density = 4 * z**3 * x**2 * sp.exp(-2 * z * x)
    charge = sp.simplify(sp.integrate(density, (x, 0, r)))
    potential = 1 / r - sp.exp(-2 * z * r) * (z + 1 / r)
    zero('GRH-EQ-111 potential', sp.diff(potential, r) + charge / r**2)
    if sp.limit(potential, r, sp.oo) != 0:
        raise SystemExit('GRH-EQ-111: potential does not vanish at infinity')
    # By parts: both forms of the repulsion, with vanishing end terms.
    zero('GRH-EQ-111 by parts',
         sp.diff(potential * charge, r) - (-charge**2 / r**2
                                           + potential * density.subs(x, r)))
    ends = [sp.limit(potential * charge, r, 0), sp.limit(potential * charge, r, sp.oo)]
    if ends != [0, 0]:
        raise SystemExit('GRH-EQ-111: end terms do not vanish')
    value = sp.integrate(sp.expand(potential * density.subs(x, r)), (r, 0, sp.oo))
    zero('GRH-EQ-111 hydrogenic', value - sp.Rational(5, 8) * z)


def two_centers():
    xi, length = sp.symbols('xi R', positive=True)  # xi > 1
    eta, phi = sp.symbols('eta phi', real=True)     # -1 < eta < 1
    root = sp.sqrt((xi**2 - 1) * (1 - eta**2))
    place = sp.Matrix([length / 2 * root * sp.cos(phi), length / 2 * root * sp.sin(phi),
                       length / 2 * xi * eta])
    tangent = place.jacobian([xi, eta, phi])
    gram = (tangent.T * tangent).applyfunc(sp.simplify)
    zero('GRH-EQ-112 orthogonal', sp.Matrix([gram[0, 1], gram[0, 2], gram[1, 2]]))
    volume = length**3 / 8 * (xi**2 - eta**2)
    zero('GRH-EQ-112 volume', gram[0, 0] * gram[1, 1] * gram[2, 2] - volume**2)
    zero('GRH-EQ-112 gradient xi', volume / gram[0, 0] - length / 2 * (xi**2 - 1))
    zero('GRH-EQ-112 gradient eta', volume / gram[1, 1] - length / 2 * (1 - eta**2))
    # r_1 = R (xi + eta)/2 belongs to the nucleus at z = -R/2.
    near = place[0]**2 + place[1]**2 + (place[2] + length / 2)**2
    zero('GRH-EQ-112 distance', near - (length * (xi + eta) / 2)**2)
    zero('GRH-EQ-112 attraction',
         volume / (length * (xi + eta) / 2) - length**2 / 4 * (xi - eta))
    g = sp.Function('g')(xi)
    for order in range(7):
        p = sp.legendre(order, xi)
        left = sp.diff((xi**2 - 1) * sp.diff(p * g, xi), xi) - order * (order + 1) * p * g
        right = sp.diff((xi**2 - 1) * p**2 * sp.diff(g, xi), xi) / p
        zero(f'GRH-EQ-113 l = {order}', left - right)
    # A charge on the segment between the foci, uniform in eta at xi = 1: outside,
    # Q_0 is constant and the potential is that of a uniform line of length R.
    total = sp.Symbol('q', positive=True)  # integral of sigma_0
    potential = sp.pi * length**2 / 2 * total * sp.log((xi + 1) / (xi - 1)) / 2
    zero('GRH-EQ-113 tail, l = 0',
         sp.diff(potential, xi) + sp.pi * length**2 / 2 * total / (xi**2 - 1))
    # Far away xi -> 2 r/R; the charge is 2 pi (R^3/8) times the integral of sigma_0.
    charge = sp.pi * length**3 / 4 * total
    zero('GRH-EQ-113 charge',
         sp.limit(potential * length * xi / 2, xi, sp.oo) - charge)


def weak_form():
    x, xi, length = sp.symbols('x xi R', positive=True)
    eta = sp.Symbol('eta', real=True)
    f, g = sp.Function('f'), sp.Function('g')
    # GRH-EQ-112 for the double of the kinetic form, in xi, with functions of x = 1/xi.
    outer = sp.pi * length * ((xi**2 - 1) * sp.diff(f(1 / xi, eta), xi) *
                              sp.diff(g(1 / xi, eta), xi) +
                              (1 - eta**2) * sp.diff(f(1 / xi, eta), eta) *
                              sp.diff(g(1 / xi, eta), eta))
    # Examples of degree three with undetermined coefficients.
    a = sp.symbols('a0:4', real=True)
    b = sp.symbols('b0:4', real=True)
    left = sum(a[k] * x**k * eta**(3 - k) for k in range(4))
    right = sum(b[k] * x**k * eta**(3 - k) for k in range(4))
    direct = outer.subs({f: sp.Lambda((x, eta), left), g: sp.Lambda((x, eta), right)}).doit()
    inner = sp.pi * length * ((1 - x**2) * sp.diff(left, x) * sp.diff(right, x) +
                              (1 - eta**2) / x**2 * sp.diff(left, eta) * sp.diff(right, eta))
    zero('GRH-EQ-114 form', direct.subs(xi, 1 / x) / x**2 - inner)
    # One function v, potential P: int |grad(P - s v)|^2 = 4 pi (E - 2 s b) + s^2 A >= 0 with
    # E = (rho|rho); at s = 4 pi b / A it is 4 pi (E - 4 pi b^2 / A).
    energy_, moment, s = sp.symbols('E b s', real=True)
    form = sp.Symbol('A', positive=True)
    square = 4 * sp.pi * (energy_ - 2 * s * moment) + s**2 * form
    zero('GRH-EQ-114 inequality', square.subs(s, 4 * sp.pi * moment / form)
         - 4 * sp.pi * (energy_ - 4 * sp.pi * moment**2 / form))


def main():
    determinants()
    operators()
    q = sp.Rational
    second_order('one orbital', sp.Matrix([q(2, 7), q(3, 7), q(6, 7)]),
                 sp.Matrix([[q(3, 7), q(6, 7)], [q(-6, 7), q(2, 7)], [q(2, 7), q(-3, 7)]]))
    half = sp.Matrix([[1, 1, 1, 1], [1, -1, 1, -1], [1, 1, -1, -1], [1, -1, -1, 1]]) / 2
    second_order('two orbitals', half[:, :2], half[:, 2:])
    quadratic()
    atoms()
    two_centers()
    weak_form()


if __name__ == '__main__':
    main()
