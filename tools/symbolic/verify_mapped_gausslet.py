#!/usr/bin/env python3
"""Verification of the mapped gausslets: coordinate map (G1 part A) and Coulomb
sum (G1 part B).

Derivation: docs/derivations/gausslet/mapped-integrals.md. Later parts extend
this program by their own equations.

Exact algebra (SymPy, every difference simplifies to zero), with these
assumptions: x, X real; c, gamma, ell, rho positive; 0 <= q < 1/2; GCM-AS-001.
For the sum: r, h, R_max, the nodes tau_- and tau_+, Z positive.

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
CGS-EQ-101  the Gaussian integral and the substitution tau = exp(y).
CGS-TR-001  CGS-EQ-101 -> CGS-EQ-102: cosh t - exp(t)/2 = exp(-t)/2, the
            geometric series, and the step as the inverse of the bound.
CGS-TR-002  CGS-EQ-103: the moments n = 0, 1, 2 of the omitted small nodes, the
            merged weight and exponent of CGS-EQ-001, the design form of its
            ratio, and the bound as half of r^4 times the second moment; the
            design form of the bound and the constant 2/e of its estimate.
CGS-TR-003  CGS-EQ-104: the integral behind erfc and the sign of the slope.
            CGS-EQ-105: the geometric series; 2h <= exp(2h) - 1 by its series.
CGS-TR-004  the attraction Z^2 and the self-repulsion 5Z/8 of one 1s density, from
            the radial forms that the numerical checker uses.

Numerical, not proof: GCM-EQ-101 to GCM-EQ-103 on random admissible maps with
one to five centers (fixed seed) in 40 digits, GCM-EQ-103 for 0 <= q < 1/2 in
complex directions by continuation of the inverse. CGS-TR-001: the Fourier
transform of CGS-EQ-101 and the magnitude of the gamma function at five points.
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


def coulomb():
    r, h, t, low, high, Z, x = sp.symbols('r h t tau_m tau_p Z x', positive=True)
    y, z = sp.symbols('y z', real=True)
    k, n = sp.symbols('k n', integer=True, positive=True)
    scale = 2/sp.sqrt(sp.pi)

    # CGS-EQ-101
    gauss = scale*sp.exp(-r**2*t**2)
    zero(sp.integrate(gauss, (t, 0, sp.oo))-1/r, 'CGS-EQ-101 Gaussian integral')
    zero(gauss.subs(t, sp.exp(y))*sp.exp(y)-scale*sp.exp(y-r**2*sp.exp(2*y)),
         'CGS-EQ-101 substitution')

    # A geometric series of ratio x < 1, by its telescoping partial sums.
    partial = x*(1-x**n)/(1-x)
    zero(partial.subs(n, 1)-x, 'geometric series, first partial sum')
    zero(partial.subs(n, n+1)-partial-x**(n+1), 'geometric series, induction step')
    series = x/(1-x)  # the limit, since x^n vanishes

    # CGS-EQ-102, with x = exp(-pi^2/(2h))
    zero((sp.cosh(z)-sp.exp(z)/2-sp.exp(-z)/2).rewrite(sp.exp), 'CGS-TR-001 lower bound of cosh')
    zero(2/sp.sqrt(sp.exp(z)/2)-2*sp.sqrt(2)*sp.exp(-z/2), 'CGS-TR-001 one alias term')
    alias = 2*sp.sqrt(2)/(sp.exp(sp.pi**2/(2*h))-1)
    zero(2*sp.sqrt(2)*series.subs(x, sp.exp(-sp.pi**2/(2*h)))-alias, 'CGS-EQ-102 alias bound')
    step = sp.pi**2/(2*sp.log(1+2*sp.sqrt(2)/t))
    zero(alias.subs(h, step)-t, 'CGS-EQ-102 step for a wanted bound')

    # CGS-EQ-103. Nodes low*exp(-k h), k >= 1, with weights scale*h*node.
    def moment(order):
        power = 2*order+1
        return scale*h*low**power*series.subs(x, sp.exp(-power*h))
    for order in (0, 1, 2):
        node = low*sp.exp(-k*h)
        zero(scale*h*node*node**(2*order)-scale*h*low**(2*order+1)*sp.exp(-(2*order+1)*h)**k,
             f'CGS-TR-002 term of moment {order}')
        zero(moment(order)-scale*h*low**(2*order+1)/(sp.exp((2*order+1)*h)-1),
             f'CGS-TR-002 moment {order}')
    zero(moment(0)-scale*h*low/(sp.exp(h)-1), 'CGS-EQ-001 merged weight')
    ratio = low**2*(sp.exp(h)-1)/(sp.exp(3*h)-1)
    zero(moment(1)/moment(0)-ratio, 'CGS-EQ-001 merged exponent')
    zero(ratio-low**2/(sp.exp(2*h)+sp.exp(h)+1), 'design form of the merged exponent')
    zero(r**4/2*moment(2)-h*r**4/sp.sqrt(sp.pi)*low**5/(sp.exp(5*h)-1), 'CGS-EQ-103 bound')
    # The form that the design evaluates, b = R_max times the node before.
    zero(h/(sp.sqrt(sp.pi)*(1-sp.exp(-5*h)))*(r*low*sp.exp(-h))**5
         - h*(r*low)**5/(sp.sqrt(sp.pi)*(sp.exp(5*h)-1)), 'design form of CGS-EQ-103')
    # Its error estimate: z exp(-z/2) has its only maximum 2/e at z = 2, and the
    # sum with half exponents is the sum at the distance r/sqrt(2).
    share = x*sp.exp(-x/2)
    zero(sp.diff(share, x)-(1-x/2)*sp.exp(-x/2), 'design estimate, slope')
    zero(share.subs(x, 2)-2/sp.E, 'design estimate, maximum')
    zero(gauss.subs(r, r/sp.sqrt(2))-scale*sp.exp(-r**2*t**2/2), 'design estimate, half exponent')

    # CGS-EQ-104 and CGS-EQ-105
    zero(r*sp.integrate(gauss, (t, high, sp.oo))-sp.erfc(r*high).rewrite(sp.erf),
         'CGS-EQ-104 integral')
    integrand = sp.exp(y-r**2*sp.exp(2*y))
    zero(sp.diff(integrand, y)-integrand*(1-2*r**2*sp.exp(2*y)), 'CGS-TR-003 slope')
    zero(sp.integrate(4*sp.pi*r**2*sp.exp(-t*r**2), (r, 0, sp.oo))-(sp.pi/t)**sp.Rational(3, 2),
         'CGS-EQ-105 one Gaussian')
    node = high*sp.exp(k*h)
    zero(scale*h*node*(sp.pi/node**2)**sp.Rational(3, 2)
         - 2*sp.pi*h/high**2*sp.exp(-2*h)**k, 'CGS-EQ-105 term')
    zero(2*sp.pi*h/high**2*series.subs(x, sp.exp(-2*h))
         - 2*sp.pi*h/(high**2*(sp.exp(2*h)-1)), 'CGS-EQ-105 closed form')
    zero(sp.integrate(sp.exp(z)-1, (z, 0, 2*h))-(sp.exp(2*h)-1-2*h), 'CGS-EQ-105 2h <= exp(2h)-1')

    # CGS-TR-004, density a^3 exp(-a r)/(8 pi) with a = 2Z; its autocorrelation
    # a^3 exp(-a d)(1 + a d + a^2 d^2/3)/(64 pi) has the Fourier transform squared.
    a = 2*Z

    def transform(radial):
        return sp.integrate(sp.expand(4*sp.pi*r*radial*sp.sin(x*r)/x), (r, 0, sp.oo))
    density = a**3*sp.exp(-a*r)/(8*sp.pi)
    pairs = a**3*sp.exp(-a*r)*(1+a*r+a**2*r**2/3)/(64*sp.pi)
    zero(transform(density)**2-transform(pairs), 'CGS-TR-004 autocorrelation')
    for f, value, label in ((Z*density, Z**2, 'attraction'),
                            (pairs, 5*Z/8, 'self-repulsion')):
        zero(sp.integrate(sp.expand(4*sp.pi*r*f), (r, 0, sp.oo))-value, f'CGS-TR-004 1s {label}')


def coulomb_numerical():
    mp.dps = 40
    for r, k in (('0.3', 1), ('1', '3.7'), ('2', -6), ('5', '0.2'), ('11', 9)):
        r, k = mpf(r), mpf(k)
        # y - ln(1/r) from -100, where exp(y) is below 1e-43, to 5.
        value = mp.quad(lambda y: mp.exp(y-r*r*mp.exp(2*y)-1j*k*y),
                        [y-mp.log(r) for y in mp.linspace(-100, 5, 106)])*2/mp.sqrt(mp.pi)
        gamma = mp.gamma(mpc(0.5, -k/2))
        check(abs(value-r**mpc(-1, k)*gamma/mp.sqrt(mp.pi)) < mpf(10)**-30, 'CGS-TR-001 transform')
        check(abs(abs(gamma)**2-mp.pi/mp.cosh(mp.pi*k/2)) < mpf(10)**-35, 'CGS-TR-001 gamma')
    print('numerical, five points: CGS-TR-001 Fourier transform and gamma function')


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
    coulomb()
    numerical()
    coulomb_numerical()
