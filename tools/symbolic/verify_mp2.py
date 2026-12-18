"""docs/derivations/mp2/mp2.md, exact finite examples.
MP2-TR-001: MP2-EQ-101 -> MP2-EQ-102 -> MP2-EQ-103, isolated reference,
real symmetric perturbation, intermediate normalization, nonzero gaps.
MP2-TR-002: MP2-EQ-106,107 -> MP2-EQ-004..006, orthogonal spin labels,
real spatial integrals with electron interchange symmetry; identical
spatial frames only for the final closed-shell reduction.
MP2-TR-003: MP2-EQ-109 -> MP2-EQ-002.

Real coefficients, two AO rows, independent formal AO entries (no ERI
symmetry). Check each coefficient separately for rectangular output.
MP2-TR-004, MP2-EQ-110 -> MP2-EQ-008: orthogonal real C3 and C3v planes,
axial planes with mirror and polar atomic vectors including inversion.
Only these examples; the continuous generators act on every tensor slot.
"""

from itertools import product

try:
    from sympy import Matrix, diag, eye, kronecker_product, sqrt, symbols, zeros
except ImportError:
    raise SystemExit(77)


def projection():
    z, e, first, second = symbols('z e first second', real=True)
    a, b = symbols('a b', nonzero=True, real=True)
    x, y, w, u, v, t = symbols('x y w u v t', real=True)
    c, d, f, g = symbols('c d f g', real=True)
    h = diag(e, e+a, e+b) + z*Matrix([[w, x, y], [x, u, t], [y, t, v]])
    psi = Matrix([1, z*c+z**2*f, z*d+z**2*g])
    residual = h*psi - (e+z*first+z**2*second)*psi
    linear = [r.expand().coeff(z) for r in residual]
    if linear != [w-first, a*c+x, b*d+y]:
        raise AssertionError('first order')
    quadratic = residual[0].expand().coeff(z, 2)
    if quadratic != x*c+y*d-second:
        raise AssertionError('second order')
    if quadratic.subs({c: -x/a, d: -y/b, second: -x**2/a-y**2/b}).expand():
        raise AssertionError('spectral sum')
    print('MP2-TR-001: two orthogonal components and reference projection')


def spin():
    x, y = symbols('direct exchange', real=True)
    by_spin = [0, 0, 0]
    for i, j, a, b in product(range(2), repeat=4):
        coupling = int((i, j) == (a, b))*x - int((i, j) == (b, a))*y
        by_spin[i+j] += coupling**2
    # Each unlike-spin assignment is relabelled into alpha-first order;
    # exchange-ordered y then denotes the same alpha-first direct integral.
    if by_spin[0] != (x-y)**2 or by_spin[2] != (x-y)**2:
        raise AssertionError('same spin')
    if by_spin[1] != 2*x**2+2*y**2 or by_spin[1].subs(y, x)/4 != x**2:
        raise AssertionError('opposite spin')
    # Average the closed-shell integrand over both virtual orders.
    ordered = x*(2*x-y) + y*(2*y-x)
    if (ordered - x**2 - y**2 - (by_spin[0]+by_spin[2])/2).expand():
        raise AssertionError('closed shell')
    print('MP2-TR-002: sixteen spin assignments and closed-shell pairing')


def verify():
    rows = range(2)
    ao = list(product(rows, repeat=4))
    eri = dict(zip(ao, symbols('g:16', real=True)))
    widths = (1, 2, 2, 1)
    factors = [symbols(f'c{s}_:{2 * n}', real=True) for s, n in enumerate(widths)]
    for i, a, j, b in product(*(range(n) for n in widths)):
        x, y, z, w = [c[2 * p:2 * p + 2] for c, p in zip(factors, (i, a, j, b))]
        one = {(v, l, k): sum(x[m] * eri[m, v, l, k] for m in rows)
               for v, l, k in product(rows, repeat=3)}
        two = {(v, k): sum(z[l] * one[v, l, k] for l in rows)
               for v, k in product(rows, repeat=2)}
        three = [sum(y[v] * two[v, k] for v in rows) for k in rows]
        result = sum(w[k] * three[k] for k in rows).expand()
        for (m, v, l, k), entry in eri.items():
            if result.coeff(entry) - x[m] * y[v] * z[l] * w[k] != 0:
                raise AssertionError((i, a, j, b, entry))
    print('MP2-TR-003: 64 exact AO coefficients verified')


def fixed_space():
    turn = Matrix([[-1, -sqrt(3)], [sqrt(3), -1]]) / 2
    mirror = diag(1, -1)
    for reflect, expected in ((False, 6), (True, 3)):
        group = [eye(2), turn, turn.T]
        if reflect:
            group += [g * mirror for g in group]
        actions = [kronecker_product(*([g] * 4)) for g in group]
        p = sum(actions, zeros(16)) / len(group)
        constraints = Matrix.vstack(*(a - eye(16) for a in actions[1:]))
        if not (p == p.T == p*p and constraints*p == zeros(constraints.rows, 16)
                and 16 - constraints.rank() == p.trace() == expected):
            raise AssertionError(('C3', reflect))

    def derivative(generators):
        size = kronecker_product(*(eye(g.rows) for g in generators)).rows
        return sum((kronecker_product(*(g if j == i else eye(g.rows)
                                       for j, g in enumerate(generators)))
                    for i in range(4)), zeros(size))

    j = Matrix([[0, -1], [1, 0]])
    for weights, expected in (((1, 1, 1, 1), 3), ((1, 1, 1, 4), 0), ((1, 1, 2, 4), 1)):
        constraints = derivative([w*j for w in weights]).col_join(
            kronecker_product(*([mirror] * 4)) - eye(16))
        if 16 - constraints.rank() != expected:
            raise AssertionError(weights)
    x, z = diag(0, j), diag(j, 0)
    for count, expected in ((3, 0), (4, 3)):
        rows = 3**count
        constraints = Matrix.vstack(*(derivative([g]*count + [zeros(1)]*(4-count))
                                      for g in (x, z)))
        if rows - constraints.rank() != (1 if count == 3 else 3):
            raise AssertionError('proper rotations')
        if rows - constraints.col_join(((-1)**count - 1)*eye(rows)).rank() != expected:
            raise AssertionError('inversion')
    print('MP2-TR-004: exact finite projectors and continuous generator nullities verified')


if __name__ == '__main__':
    projection()
    spin()
    verify()
    fixed_space()
