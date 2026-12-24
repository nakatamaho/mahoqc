#!/usr/bin/env python3
"""Verification of the coordinate map of the mapped gausslets, G1 part A.

Derivation: docs/derivations/gausslet/mapped-integrals.md. Later parts extend
this program by their own equations.

Exact algebra (SymPy, every difference simplifies to zero), with these
assumptions: x, X real; c, gamma, ell, rho positive; 0 <= q < 1/2; GCM-AS-001.

GCM-EQ-001  du/dx = kappa, and the two closed derivatives of one term of kappa
            that the design uses.
GCM-TR-001  GCM-EQ-001 -> GCM-EQ-101 for m = 1, 2, 3: the m-th derivative of a
            term is (-1)^m m! rho^(-m-1) P_m(cos theta); 1 - P_m^2 >= 0 by
            explicit factors for m = 1, 2; the sum of squares of two positive
            terms is at most the square of their sum.
GCM-EQ-102  d(1/kappa)/dx = -kappa'/kappa^2 and d ln(kappa)/du = kappa'/kappa^2,
            the two quantities that GCM-EQ-101 bounds. The position radius of
            the design: (exp(g)-1)/g <= 1/(1-g) for 0 < g < 1, by comparison of
            the power series, whose coefficients 1/(k+1)! are at most one.
GCM-TR-002  GCM-EQ-103: phi' is the inverse of the separated right side,
            phi(0) = 0, phi(1/2) = 1 - ln 2, phi increases on [0, 1/2); the
            first zero of dx/du for one center without outer spacing.
GCM-EQ-003  u(X_2) - u(X_1) = n for the lowered strength, both orders.

Numerical, not proof: GCM-EQ-101 to GCM-EQ-103 on random admissible maps with
one to five centers (fixed seed) in 40 digits, GCM-EQ-103 for 0 <= q < 1/2 in
complex directions by continuation of the inverse.
"""
import random
import sys

try:
    import sympy as sp
    from mpmath import mp, mpc, mpf
except ImportError as error:
    print(f'SKIP: {error}')
    sys.exit(77)

SEED = 20261224


def zero(expression, label):
    if sp.simplify(expression) != 0:
        raise AssertionError(label)
    print(f'exact: {label}')


def check(good, label):
    if not good:
        raise AssertionError(label)


def exact():
    x, X, Y = sp.symbols('x X Y', real=True)
    c, d, g, ell, a, b = sp.symbols('c d gamma ell a b', positive=True)
    offset = sp.symbols('u0', real=True)
    q, t = sp.symbols('q t', real=True)
    term = 1/sp.sqrt((x-X)**2+c**2)

    def u(z):
        return z/ell+(sp.asinh((z-X)/c)+sp.asinh((z-Y)/d))/g-offset
    kappa = 1/ell+(term+term.subs({X: Y, c: d}, simultaneous=True))/g
    zero(sp.diff(u(x), x)-kappa, 'GCM-EQ-001 du/dx = kappa')

    rho = sp.sqrt((x-X)**2+c**2)
    cosine = (x-X)/rho
    for m in (1, 2, 3):
        zero(sp.diff(term, x, m)-(-1)**m*sp.factorial(m)*sp.legendre(m, cosine)/rho**(m+1),
             f'GCM-TR-001 derivative {m} of a term')
    zero(sp.diff(term, x)+cosine/rho**2, 'design form of the first derivative')
    zero(sp.diff(term, x, 2)-(3*cosine**2-1)/rho**3, 'design form of the second derivative')
    zero(1-cosine**2-c**2/rho**2, 'GCM-TR-001 |cos theta| < 1')
    zero(1-sp.legendre(2, t)-sp.Rational(3, 2)*(1-t**2), 'GCM-TR-001 upper bound of P_2')
    zero(1+sp.legendre(2, t)-(1+3*t**2)/2, 'GCM-TR-001 lower bound of P_2')
    zero((a+b)**2-(a**2+b**2)-2*a*b, 'GCM-EQ-101 sum of squares')

    slope = sp.diff(kappa, x)
    zero(sp.diff(1/kappa, x)+slope/kappa**2, 'GCM-EQ-102 derivative of the spacing')
    # d/du = (1/kappa) d/dx
    zero(sp.diff(sp.log(kappa), x)/kappa-slope/kappa**2, 'GCM-EQ-102 logarithmic derivative')
    k = sp.symbols('k', integer=True, nonnegative=True)
    zero(sp.integrate(sp.exp(t), (t, 0, a))-(sp.exp(a)-1), 'position radius, integral of the bound')
    zero(sp.summation(a**k/sp.factorial(k+1), (k, 0, sp.oo))-(sp.exp(a)-1)/a,
         'position radius, series with coefficients 1/(k+1)!')

    phi = 2*q+sp.log(1-q)
    zero(sp.diff(phi, q)*(1-q)/(1-2*q)-1, 'GCM-TR-002 separated equation')
    zero(phi.subs(q, 0), 'GCM-TR-002 phi(0)')
    zero(phi.subs(q, sp.Rational(1, 2))-(1-sp.log(2)), 'GCM-TR-002 phi(1/2)')
    zero(sp.diff(phi, q)-(1-2*q)/(1-q), 'GCM-TR-002 phi increases below 1/2')
    v = sp.symbols('v')
    velocity = sp.diff(X+c*sp.sinh(g*v), v)
    zero(velocity.subs(v, sp.I*sp.pi/(2*g)), 'one center, zero of dx/du at pi/(2 gamma)')

    n, r = sp.symbols('n R', positive=True)
    strength = (sp.asinh(r/c)+sp.asinh(r/d))/(n-r/ell)
    for sign in (1, -1):
        step = (u(X+sign*r)-u(X)).subs(Y, X+sign*r).subs(g, strength)
        zero(step-sign*n, f'GCM-EQ-003 second center on site {"n" if sign == 1 else "-n"}')


def numerical():
    mp.dps = 40
    source = random.Random(SEED)
    slack = 1+mpf(10)**-25
    worst = [mpf(0)]*5
    for i in range(60):
        centers = [(mpf(source.uniform(-10, 10)), mpf(10)**source.uniform(-2, 0.3))
                   for _ in range(i % 5+1)]
        g, ell = mpf(source.uniform(0.1, 1)), mpf(source.uniform(1, 30))

        def u(z):
            return z/ell+mp.fsum(mp.asinh((z-X)/c) for X, c in centers)/g

        def kappa(z):
            return 1/ell+mp.fsum(1/mp.sqrt((z-X)**2+c**2) for X, c in centers)/g
        for _ in range(4):
            X, c = source.choice(centers)
            x = X+c*mpf(source.uniform(-1, 1))*mpf(10)**source.uniform(-1, 1)
            here = kappa(x)
            for m, value in enumerate(mp.taylor(kappa, x, 4)[1:], 1):
                middle = mp.fsum(mp.hypot(x-X, c)**(-m-1) for X, c in centers)/g
                last = g**m*here**(m+1)
                check(abs(value) <= middle*slack and middle <= last*slack, 'GCM-EQ-101')
                worst[0] = max(worst[0], abs(value)/last)
            y = mpf(source.uniform(-3, 3))/here
            change = abs(1/kappa(x+y)-1/here)
            check(change <= g*abs(y)*slack and 1/here <= ell, 'GCM-EQ-102 spacing')
            worst[1] = max(worst[1], change/(g*abs(y)))
            ratio = abs(mp.log(kappa(x+y)/here))/(g*abs(u(x+y)-u(x)))
            check(ratio <= slack, 'GCM-EQ-102 ratio')
            worst[2] = max(worst[2], ratio)
            # Continue x(u+v) along a straight complex line by Newton steps.
            q = mpf(source.uniform(0.05, 0.49))
            v = (2*q+mp.log(1-q))/g*mp.expjpi(source.choice((0.5, source.uniform(0, 2))))
            z, start = mpc(x), u(x)
            for k in range(1, 17):
                for _ in range(40):
                    move = (u(z)-start-v*k/16)/kappa(z)
                    z -= move
                    if abs(move) < mpf(10)**-34*(1+abs(z)):
                        break
                else:
                    raise AssertionError('continuation did not converge')
            shift, growth = abs(z-x)*g*here/q, here/abs(kappa(z))*(1-2*q)/(1-q)
            check(shift <= slack and growth <= slack, 'GCM-EQ-103')
            worst[3], worst[4] = max(worst[3], shift), max(worst[4], growth)
    names = ('GCM-EQ-101', 'GCM-EQ-102 spacing', 'GCM-EQ-102 ratio', 'GCM-EQ-103 position',
             'GCM-EQ-103 spacing')
    for name, value in zip(names, worst):
        print(f'numerical, 60 random maps: {name} reached to {mp.nstr(value, 3)}')


if __name__ == '__main__':
    exact()
    numerical()
