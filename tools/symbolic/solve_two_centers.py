#!/usr/bin/env python3
"""Ground state of one electron and two nuclei, the reference of G2.

GPB-EQ-112 and GPB-TR-010, docs/derivations/gausslet/product-basis.md. Assumptions: R > 0,
Z_1 > 0, Z_2 >= 0; the functions of the ground state have no node. This is high-precision
numerics, not symbolic proof. It uses no gausslet, no Gaussian sum and no grid, and shares
nothing with production.

Matrices. For Y the normalized Legendre polynomials: eta |l> = a_l |l+1> + a_(l-1) |l-1> with
a_l = (l+1)/sqrt((2l+1)(2l+3)). For X the orthonormal f_k = exp(-t/2) L_k(t), t = 2p(xi-1):

  t f_k   = (2k+1) f_k - (k+1) f_(k+1) - k f_(k-1),
  t f_k'  = ((k+1) f_(k+1) - f_k - k f_(k-1))/2,
  -(t f_k')' = (k + 1/2 - t/4) f_k,

all three from the recurrences and the differential equation of the Laguerre polynomials. With
xi^2 - 1 = t/p + t^2/(4p^2) the first operator of GPB-EQ-112 without A becomes

  -4p(k + 1/2) - G^T G - t^2/4 + R(Z_1+Z_2)(1 + t/(2p)) - p^2,   G = t d/dt.

A is the largest eigenvalue of the matrix of Y and -A that of X. An eigenvalue is found by
Rayleigh quotients; the signs of the pivots on both sides of it are a numerical check, not a
proof, that it is the largest one. The two largest eigenvalues must cancel at the final p.

Uncertainty: ten times the last change when both orders grow by 10. An estimate, no enclosure.

Usage: solve_two_centers.py    run the checks
"""
import math

from mpmath import mp, mpf

DIGITS = 40
STEP = 10
CHANGE = mpf(10)**-12
TINY = mpf(10)**-60


def product(a, b):
    """Product of two band matrices as dictionaries of rows."""
    result = [{} for _ in a]
    for i, row in enumerate(a):
        for k, x in row.items():
            if k < len(b):
                for j, y in b[k].items():
                    result[i][j] = result[i].get(j, 0)+x*y
    return result


def legendre_matrix(p, b, n):
    """d/d eta (1 - eta^2) d/d eta + b eta + p^2 eta^2."""
    def a(k):
        return (k+1)/mp.sqrt(mpf((2*k+1)*(2*k+3)))
    m = n+2
    eta = [{} for _ in range(m)]
    for k in range(m-1):
        eta[k][k+1] = eta[k+1][k] = a(k)
    square = product(eta, eta)
    return [[(-k*(k+1) if j == k else 0)+b*eta[k].get(j, 0)+p*p*square[k].get(j, 0)
             for j in range(n)] for k in range(n)]


def laguerre_matrix(p, c, n):
    """The operator of X with c = R (Z_1 + Z_2)."""
    m = n+3
    t, g = [{} for _ in range(m)], [{} for _ in range(m)]  # rows
    for k in range(m):
        t[k][k], g[k][k] = mpf(2*k+1), mpf(-1)/2
        if k+1 < m:
            t[k][k+1] = t[k+1][k] = mpf(-(k+1))
            g[k+1][k], g[k][k+1] = mpf(k+1)/2, mpf(-(k+1))/2
    transposed = [{} for _ in range(m)]
    for i, row in enumerate(g):
        for j, x in row.items():
            transposed[j][i] = x
    square, slopes = product(t, t), product(transposed, g)
    return [[(-4*p*(k+mpf(1)/2)+c-p*p if j == k else 0)-slopes[k].get(j, 0)
             - square[k].get(j, 0)/4+c/(2*p)*t[k].get(j, 0) for j in range(n)] for k in range(n)]


def factor(a, shift, band=2):
    """Pivots and rows of a - shift without exchange of rows, for a band matrix."""
    n = len(a)
    u = [[a[i][j]-(shift if i == j else 0) for j in range(n)] for i in range(n)]
    lower = [{} for _ in range(n)]
    for k in range(n):
        if u[k][k] == 0:  # the shift is an eigenvalue of a leading part
            u[k][k] += TINY
        for i in range(k+1, min(n, k+band+1)):
            r = u[i][k]/u[k][k]
            lower[i][k] = r
            for j in range(k, min(n, k+band+1)):
                u[i][j] -= r*u[k][j]
    return u, lower


def largest(a, band=2):
    """Largest eigenvalue: bisection in floating point, Rayleigh quotients, check of pivots."""
    n = len(a)
    rough = [[float(x) for x in row] for row in a]
    high = max(sum(map(abs, row)) for row in rough)
    low = -high

    def above(x, matrix):  # no eigenvalue above x
        return all(row[k] < 0 for k, row in enumerate(factor(matrix, x, band)[0]))
    for _ in range(40):
        middle = (low+high)/2
        low, high = (low, middle) if above(middle, rough) else (middle, high)
    value, vector = mpf(high)+abs(mpf(high))*mpf(2)**-30, [mpf(1)]*n
    for _ in range(12):
        u, lower = factor(a, value, band)
        for i in range(n):
            vector[i] -= sum(x*vector[k] for k, x in lower[i].items())
        for i in reversed(range(n)):
            vector[i] = (vector[i]-sum(u[i][j]*vector[j]
                                       for j in range(i+1, min(n, i+band+1))))/u[i][i]
        norm = mp.sqrt(sum(x*x for x in vector))
        vector = [x/norm for x in vector]
        old, value = value, sum(vector[i]*a[i][j]*vector[j] for i in range(n)
                                for j in range(max(0, i-band), min(n, i+band+1)))
        if abs(value-old) <= abs(value)*mpf(10)**(6-DIGITS):
            break
    size = abs(value)+1
    if not above(value+size*mpf(10)**(12-DIGITS), a) or above(value-size*mpf(10)**(12-DIGITS), a):
        raise AssertionError('not the largest eigenvalue')
    return value


def at_order(distance, z1, z2, n, guess):
    """Electronic energy with n functions for each equation."""
    def mismatch(p):
        return (largest(legendre_matrix(p, distance*(z2-z1), n)) +
                largest(laguerre_matrix(p, distance*(z1+z2), n)))
    p, q = guess, guess*(1+mpf(10)**-3)
    f, g = mismatch(p), mismatch(q)
    for _ in range(30):
        if g == f:
            break
        p, q, f = q, q-g*(q-p)/(g-f), g
        if abs(q-p) < q*mpf(10)**(10-DIGITS):
            break
        g = mismatch(q)
    else:
        raise AssertionError('separation constants do not meet')
    # The end of the iteration alone would also accept two equal values far from zero.
    if not (q > 0 and abs(mismatch(q)) <= (1+q*q)*mpf(10)**(14-DIGITS)):
        raise AssertionError('separation constants differ')
    return q


def energy(distance, z1, z2):
    """Electronic energy in hartree and its uncertainty."""
    with mp.workdps(DIGITS):
        distance, z1, z2 = mpf(distance), mpf(z1), mpf(z2)
        # Between the separated and the united atoms.
        big, small = max(z1, z2), min(z1, z2)
        start = -(big**2/2+small/distance*(1-mp.exp(-distance*(big+small)))) \
            if small else -big**2/2
        p, old = mp.sqrt(-start*distance**2/2), None
        for n in range(10, 101, STEP):
            p = at_order(distance, z1, z2, n, p)
            value = -2*p*p/distance**2
            if old is not None and abs(value-old) < CHANGE:
                return value, 10*abs(value-old)
            old = value
        raise AssertionError('orders of the matrices do not suffice')


def check(good, message):
    if not good:
        raise AssertionError(message)


def main():
    mp.dps = DIGITS
    # One nucleus: the separated equations must give -Z^2/2 at every distance.
    for z1, z2, r in ((1, 0, 2), (3, 0, mpf('1.4')), (0, 2, 1)):
        value, doubt = energy(r, z1, z2)
        exact = -mpf(max(z1, z2))**2/2
        check(abs(value-exact) <= doubt+mpf(10)**-25, f'one nucleus {z1}, {z2}')
        print(f'  one nucleus, Z = {max(z1, z2)}, second focus at {mp.nstr(mpf(r), 4)}: error '
              f'{mp.nstr(value-exact, 3)}, uncertainty {mp.nstr(doubt, 3)}')
    # Exchange of the nuclei, scaling of all lengths, and both limits of the distance.
    a, da = energy(mpf('3.015'), 3, 1)
    b, db = energy(mpf('3.015'), 1, 3)
    check(abs(a-b) <= da+db+mpf(10)**-25, 'exchange of the nuclei')
    c, dc = energy(mpf('3.015')/2, 6, 2)
    check(abs(c/4-a) <= da+dc+mpf(10)**-25, 'scaling')
    # The electronic energy grows with the distance, from the united to the separated atoms.
    values = [energy(r, 1, 1)[0] for r in (mpf(1)/2, 1, 2, 4)]
    check(all(-2 < x < y < mpf(-1)/2 for x, y in zip(values, values[1:])), 'order in the distance')
    far, _ = energy(12, 1, 1)
    check(0 < mpf(-1)/2-mpf(1)/12-far < mpf(10)**-3, 'separated atoms')
    # The variational limits of the total charge and of one nucleus alone.
    for r, z1, z2 in ((2, 1, 1), (mpf('1.4'), 1, 1), (mpf('3.015'), 3, 1)):
        value, doubt = energy(r, z1, z2)
        check(-mpf(z1+z2)**2/2 < value < -mpf(z1)**2/2, 'order of the energies')
        check(doubt < mpf(10)**-11, 'uncertainty')
        print(f'  Z = {z1}, {z2}, R = {mp.nstr(mpf(r), 5)}: {mp.nstr(value, 18)}, uncertainty '
              f'{mp.nstr(doubt, 3)}')
    print('two centers: one nucleus, exchange, scaling and limits agree')


if __name__ == '__main__':
    main()
