"""MP2-TR-003, docs/derivations/mp2/mp2.md: MP2-EQ-109 -> MP2-EQ-002.

Real coefficients, two AO rows, independent formal AO entries (no ERI
symmetry). Check each coefficient separately for rectangular output.
"""

from itertools import product

try:
    from sympy import symbols
except ImportError:
    raise SystemExit(77)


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


if __name__ == '__main__':
    verify()
