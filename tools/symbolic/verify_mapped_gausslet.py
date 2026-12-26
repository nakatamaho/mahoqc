#!/usr/bin/env python3
"""Verification of the mapped gausslets: coordinate map (G1 part A), Coulomb
sum (G1 part B), one-body integrals (G1 part C), pair factors (G1 part D) and the
diagonal rule with the cusp scale (G1 part E).

Derivation: docs/derivations/gausslet/mapped-integrals.md.

Exact algebra (SymPy, every difference simplifies to zero), with these
assumptions: x, X real; c, gamma, ell, rho positive; 0 <= q < 1/2; GCM-AS-001.
For the sum: r, h, R_max, the nodes tau_- and tau_+, Z positive.
For the integrals: GIN-AS-001; kappa positive and twice differentiable, G_i and G_j
differentiable, otherwise arbitrary; eta, h_v, sigma, s, zeta, a positive.
For the map estimate: 1 <= N <= 1024 and 0 <= lambda <= 3.
For the pair factors: rho_s, s, ell, gamma, kappa, delta positive, 0 < q < 1,
0 < alpha <= 1, y, f real, K and i nonnegative integers.
For the diagonal rule: w_j nonzero, E_j linear, one bilinear kernel in every term of
the two-leg expansion. For the cusp: Z and delta positive. Its sharp spherical cutoff and
the density 64 pi Z^5/k^8, for pi/delta far above Z, are a model and are not proved here.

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
GCM-TR-003  GCM-EQ-105 -> GCM-EQ-106: the point products cancel; the first line is E_j
            of b (f-f_j)(phi-phi_j); a constant potential or partner gives zero.
            The two-leg expansion after it, for densities with two components
            and the same undetermined kernel in every term, about both pairs of densities.
GCM-EQ-108  the integral of the model density over the momenta above pi/delta.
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
GIN-EQ-101  derivative of sqrt(kappa) G(u(x)); two of them over kappa give the
            integrand of GIN-EQ-002, which is the product B_i B_j / 2 of the design.
GIN-TR-001  GIN-EQ-002 -> GIN-EQ-102: the integrands differ by a derivative in u.
            The two derivatives in the position error of the design.
GIN-EQ-103  the geometric series of the bound; the phases of the even and odd nodes.
GIN-TR-002  GIN-EQ-104 for I: the smallest exponent, the growth of both rules for an
            affine map, and the same law from the transform of a Gaussian.
            Rule V: its substitution, and the bound of the omitted nodes.
GCM-TR-005  GCM-EQ-109 is not above the older estimate: each coefficient of a term,
            with the factor 1+2^-10, against 8N+10 for N <= 1024.
GIN-EQ-106  the coefficients of the expansion of the Gaussian in Fourier space.
GIN-EQ-107  the norm of one primitive, and its integral in GIN-EQ-117.
GIN-TR-003  GIN-EQ-108 for finite sums with undetermined values.
GIN-EQ-109  the product of the two exponentials and the table.
GIN-TR-004  GIN-EQ-110: the lower bound of the squares and the geometric series.
GIN-EQ-111  the identity behind the three terms.
GIN-TR-005  GIN-EQ-112: both forms of B, that B is the largest of the four possible
            changes, and the integral that bounds the change of u.
GIN-TR-006  GIN-EQ-113: the extrema of the second derivative of a primitive.
GIN-TR-007  GIN-EQ-114: the change of the exponent, and exp(a)-1 <= a(1+a) by its series.

Numerical, not proof: GIN-EQ-103 and the even and odd sums for a Gaussian at six
steps and shifts. GCM-EQ-101 to GCM-EQ-103 on random admissible maps with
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


def one_body():
    x, w, t = sp.symbols('x w t', real=True)
    s, sigma, eta, zeta, a, alpha, v = sp.symbols('s sigma eta zeta a alpha v', positive=True)
    u, F, H = (sp.Function(name) for name in ('u', 'G_i', 'G_j'))
    K = sp.Function('kappa', positive=True)
    k, k1, k2 = K(x), K(x).diff(x), K(x).diff(x, 2)

    def along(f):  # d/dx with du/dx = kappa
        return f.diff(x).subs(u(x).diff(x), k)

    def slope(f):
        return f(w).diff(w).subs(w, u(x))

    def mapped(f):
        return k**sp.Rational(3, 2)*slope(f)+k1/(2*sp.sqrt(k))*f(u(x))
    for f in (F, H):
        zero((along(sp.sqrt(k)*f(u(x)))-mapped(f)).doit(), 'GIN-EQ-101')

    def row(f):
        return k*slope(f)+k1/(2*k)*f(u(x))
    first = (k**2*slope(F)*slope(H)+k1/2*(slope(F)*H(u(x))+F(u(x))*slope(H))
             + k1**2/(4*k**2)*F(u(x))*H(u(x)))/2
    zero(sp.expand(mapped(F)*mapped(H)/k/2-first), 'GIN-EQ-101 -> GIN-EQ-002')
    zero(sp.expand(row(F)*row(H)/2-first), 'design form of GIN-EQ-002')
    second = (k**2*slope(F)*slope(H)
              + (k1**2/(4*k**2)-k2/(2*k))*F(u(x))*H(u(x)))/2
    boundary = along(k1/4*F(u(x))*H(u(x)))/k
    zero(sp.expand((first-second-boundary).doit()), 'GIN-TR-001 total derivative')
    c = k1/(2*k)
    zero(k1-2*c*k, 'design, derivative of kappa in the position error')
    zero(c.diff(x)-(k2/(2*k)-2*c**2), "design, derivative of kappa'/(2 kappa)")

    # GIN-EQ-103: both signs of a frequency, and a geometric series.
    n = sp.symbols('n', integer=True, positive=True)
    ratio = sp.exp(-2*sp.pi*a/eta)
    zero(ratio**n-sp.exp(-2*sp.pi*a*n/eta), 'GIN-EQ-103 one frequency')
    zero(2*ratio/(1-ratio)-2/(sp.exp(2*sp.pi*a/eta)-1), 'GIN-EQ-103 sum')
    # Step 2 eta: the frequencies pi n/eta, and the odd nodes shifted by eta.
    even, odd = 1, sp.exp(sp.I*sp.pi*n)
    zero((even+odd)/2-(1+(-1)**n)/2, 'even and odd nodes, mean')
    zero((even-odd)/2-(1-(-1)**n)/2, 'even and odd nodes, half the difference')

    # GIN-EQ-104
    exponent = alpha*a**2-2*sp.pi*a/eta
    best = sp.pi/(alpha*eta)
    zero(exponent.diff(a).subs(a, best), 'GIN-TR-002 best height')
    zero(exponent.subs(a, best)+(sp.pi/eta)**2/alpha, 'GIN-TR-002 smallest exponent')
    # One gausslet exp(-u^2/(2 s^2)); at height a its magnitude grows by exp(a^2/(2 s^2)).
    growth = sp.exp(-(t+sp.I*a)**2/(2*s**2))
    zero(sp.expand(growth*sp.conjugate(growth), complex=True)
         - sp.exp(-t**2/s**2+a**2/s**2), 'GIN-TR-002 growth of a Gaussian')
    uniform = 1/s**2+1/(2*sigma**2)
    local = 1+2*sigma**2/s**2
    move = sp.sqrt(2)*sigma*v  # of u for a step v, kappa/sqrt(zeta) = sqrt(2) sigma
    zero(move.subs(sigma, a/sp.sqrt(2*zeta))-a/sp.sqrt(zeta)*v, 'rule V, units of sigma')
    zero(v**2+2*move**2/(2*s**2)-local*v**2, 'GIN-TR-002 exponent of rule V')
    zero(local-2*sigma**2*uniform, 'GIN-TR-002 same integrand by both rules')
    for beta, step, label in ((uniform, eta, 'U'), (local, eta, 'V')):
        B, q = sp.symbols('B q', positive=True)
        transform = sp.integrate(sp.exp(-B*t**2)*sp.cos(q*t), (t, -sp.oo, sp.oo))
        zero(sp.simplify(transform/sp.sqrt(sp.pi/B))-sp.exp(-q**2/(4*B)), 'Gaussian transform')
        law = (-q**2/(4*B)).subs({q: 2*sp.pi/step, B: beta}, simultaneous=True)
        zero(law+(sp.pi/step)**2/beta, f'GIN-EQ-104 rule {label}')
    # Rule V: x = A + v/sqrt(zeta), and its omitted nodes.
    zero(sp.exp(-zeta*(v/sp.sqrt(zeta))**2)-sp.exp(-v**2), 'rule V, Gaussian')
    zero((v/sp.sqrt(zeta)).diff(v)-1/sp.sqrt(zeta), 'rule V, factor')
    tail = sp.exp(-v**2)/(2*v)
    zero(-tail.diff(v)-sp.exp(-v**2)*(1+1/(2*v**2)), 'rule V, integral below exp(-v^2)/(2v)')
    zero(sp.exp(-v**2).diff(v, 2)-(4*v**2-2)*sp.exp(-v**2), 'rule V, convex from 1/sqrt(2) on')
    zero((v*sp.exp(-v**2/2)).diff(v)-(1-v**2)*sp.exp(-v**2/2), 'cells, y exp(-y^2/2) falls from 1')


def map_estimate():
    # GCM-EQ-109 against 2(4N+5). The differences are linear in N and in lambda, so their
    # least values over 1 <= N <= 1024 and 0 <= lambda <= 3 are at the corners.
    N, lam, factor = *sp.symbols('N lambda', nonnegative=True), 1+sp.Rational(1, 1024)
    for label, units in (('centers', N+4+2*lam), ('constant', 1+N*(2*lam+2)), ('linear', sp.Integer(3))):
        rest = sp.expand(8*N+10-factor*units)
        zero(sp.diff(rest, N, 2), f'GCM-TR-005 {label}, linear in N')
        zero(sp.diff(rest, lam, 2), f'GCM-TR-005 {label}, linear in lambda')
        check(all(rest.subs({N: a, lam: b}) > 0 for a in (1, 1024) for b in (0, 3)),
              f'GCM-TR-005 {label}')
        print(f'exact: GCM-TR-005 {label}, positive at the corners')


def pair_factors():
    y, f, t = sp.symbols('y f t', real=True)
    rho, s, zeta, g, k, delta, q, a = sp.symbols('rho s zeta gamma kappa delta q a', positive=True)
    K, i, m, j = sp.symbols('K i m j', integer=True, nonnegative=True)

    x = sp.symbols('x', nonnegative=True)
    series = sp.series(sp.exp(-x), x, 0, 4).removeO().subs(x, t**2/(4*zeta))
    zero(series-(1-t**2/(4*zeta)+t**4/(32*zeta**2)-t**6/(384*zeta**3)), 'GIN-EQ-106 coefficients')
    heat = sp.integrate(sp.exp(-zeta*y**2)*sp.cos(t*y), (y, -sp.oo, sp.oo))
    zero(sp.simplify(heat/sp.sqrt(sp.pi/zeta))-sp.exp(-t**2/(4*zeta)), 'GIN-EQ-106 transform')

    primitive = sp.exp(-y**2/(2*s**2))  # g(L u - m) around its center, s = rho/L
    zero(sp.integrate(primitive**2, (y, -sp.oo, sp.oo))-sp.sqrt(sp.pi)*s, 'GIN-EQ-107 norm')
    zero(sp.integrate(primitive, (y, -sp.oo, sp.oo))-sp.sqrt(2*sp.pi)*s, 'GIN-EQ-117 integral')
    zero(sp.integrate(sp.exp(-zeta*y**2), (y, -sp.oo, sp.oo))-sp.sqrt(sp.pi/zeta), 'GIN-EQ-117 Gaussian')

    # Three points and amplitudes c_{m-3k} for two sites, on all shifted ranges.
    c, G, w = sp.IndexedBase('c'), sp.IndexedBase('G'), sp.IndexedBase('w')
    for site in (0, 1):
        direct = sum(w[p]*sum(c[r]*G[p, r+3*site] for r in range(-2, 3)) for p in range(3))
        sums = {r: sum(w[p]*G[p, r] for p in range(3)) for r in range(-2, 6)}
        swapped = sum(c[r-3*site]*sums[r] for r in sums if abs(r-3*site) <= 2)
        zero(sp.expand(direct-swapped), f'GIN-TR-003 site {site}')
    zero(sp.expand(-a*(f-i)**2-(-a*f**2+2*a*f*i-a*i**2)), 'GIN-EQ-109 exponent')
    half = sp.Rational(1, 2)
    zero(sp.expand((K+half+j)**2-(K+half)**2-2*(K+1)*j-j*(j-1)), 'GIN-TR-004 squares, rest j(j-1)')
    zero(sp.summation(q**m, (m, 0, sp.oo)).args[0][0]-1/(1-q), 'GIN-TR-004 geometric series')

    X, J, dX, dJ = sp.symbols('X J dX dJ')
    zero(sp.expand((X+dX)*(J+dJ)-X*J-(X*dJ+dX*J+dX*dJ)), 'GIN-EQ-111 identity')

    # GIN-TR-005 with r = sqrt(1-q) and p = sqrt(1+q): B = 1/r-1 is the largest change.
    r = sp.sqrt(1-q)
    B = 1/r-1
    zero(B-q/(r*(1+r)), 'GIN-EQ-112 second form of B')
    zero(B-(1-r)-(1-r)**2/r, 'GIN-TR-005 increase above decrease, 1/r')
    zero(1-(1-q)*(1+q)-q**2, 'GIN-TR-005 sqrt(1+q) <= 1/sqrt(1-q)')
    grown = sp.integrate(k/(1-g*k*t), (t, 0, delta), conds='none')
    zero(sp.simplify(sp.diff(grown, delta)-k/(1-g*k*delta)), 'GIN-TR-005 integral of the density')
    zero(sp.series(q/(1-q)+sp.log(1-q), q, 0, 8).removeO() -
         sum(q**p*(1-sp.Rational(1, p)) for p in range(1, 8)), 'GIN-TR-005 -ln(1-q) <= q/(1-q)')

    bend = (y**2-1)*sp.exp(-y**2/2)
    zero(bend.diff(y)-y*(3-y**2)*sp.exp(-y**2/2), 'GIN-TR-006 extrema at 0 and z^2 = 3')
    zero((sp.exp(-y**2/2)).diff(y)+y*sp.exp(-y**2/2), 'GIN-TR-006 slope')
    zero(sp.expand((a+delta)**2-a**2-delta*(2*a+delta)), 'GIN-TR-007 exponent')
    p = sp.symbols('p', integer=True, nonnegative=True)
    zero(sp.summation(1/sp.factorial(p+2), (p, 0, sp.oo))-(sp.E-2), 'GIN-TR-007 e - 2 below one')


def diagonal_rule():
    """One leg with sampling defects, both legs as a bilinear form, and the cusp scale."""
    area, b, f, potential = sp.symbols('wbar b_j f_j phi_j')
    e0, e1, e2, e3 = sp.symbols('E0:4')
    weight = area*b+e0
    both, left, right = area*b*f*potential+e1, area*b*f+e2, area*b*potential+e3
    zero(left-(weight*f+e2-f*e0), 'GCM-EQ-105 integral with one smooth partner')
    line = e1-f*e3-potential*e2+f*potential*e0
    result = line-(e2-f*e0)*(e3-potential*e0)/weight
    zero(both-left*right/weight-result, 'GCM-EQ-106 point products cancel')
    # A linear functional is determined by its values on b, b f phi, b f and b phi.
    g, h = sp.symbols('f phi')
    product = sp.Poly(sp.expand((g-f)*(h-potential)), g, h)
    values = {(0, 0): e0, (1, 1): e1, (1, 0): e2, (0, 1): e3}
    zero(sum(c*values[m] for m, c in product.terms())-line,
         'GCM-EQ-106 first line as one sampling defect')
    zero(result.subs({e1: potential*e2, e3: potential*e0}, simultaneous=True),
         'GCM-EQ-106 constant potential, the charge')
    zero(result.subs({e1: f*e3, e2: f*e0}, simultaneous=True), 'GCM-EQ-106 constant partner')

    kernel = sp.Matrix(2, 2, sp.symbols('K:4'))
    p, q, p1, q1 = (sp.Matrix(sp.symbols(f'{name}:2')) for name in ('p', 'q', 'r', 's'))

    def pair(a, c):
        return (a.T*kernel*c)[0]
    change = pair(p, q)-pair(p1, q1)
    zero(sp.expand(change-pair(p-p1, q)-pair(p1, q-q1)), 'both legs, two terms')
    zero(sp.expand(change-pair(p-p1, q)-pair(p, q-q1)+pair(p-p1, q-q1)),
         'both legs, about the unreplaced densities')

    k, charge, spacing = sp.symbols('k Z delta', positive=True)
    energy = sp.integrate(4*sp.pi*k**2*k**2/2*64*sp.pi*charge**5/k**8,
                          (k, sp.pi/spacing, sp.oo))/(2*sp.pi)**3
    zero(energy-16*charge**2*(charge*spacing)**3/(3*sp.pi**4), 'GCM-EQ-108 cusp scale')


def one_body_numerical():
    mp.dps = 40
    beta = mpf(7)/10
    exact = mp.sqrt(mp.pi/beta)

    def rule(eta, shift):
        return eta*mp.fsum(mp.exp(-beta*(p*eta+shift)**2) for p in range(-400, 401))
    for eta in (mpf(1)/2, mpf(3)/4, mpf(1)):
        for shift in (mpf(0), mpf('0.3')):
            for a in (mpf(1), mpf(2), mpf(4)):
                bound = 2*exact*mp.exp(beta*a**2)/mp.expm1(2*mp.pi*a/eta)
                check(abs(rule(eta, shift)-exact) <= bound, 'GIN-EQ-103')
            even, odd = rule(2*eta, shift), rule(2*eta, shift+eta)
            check(abs((even+odd)/2-rule(eta, shift)) < mpf(10)**-35, 'even and odd, mean')
            series = 2*exact*mp.fsum(mp.exp(-(mp.pi*n/eta)**2/(4*beta))*mp.cos(mp.pi*n*shift/eta)
                                     for n in range(1, 60, 2))
            check(abs((even-odd)/2-series) < mpf(10)**-35, 'even and odd, difference')
    print('numerical, six Gaussian sums: GIN-EQ-103, even and odd nodes')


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
    one_body()
    map_estimate()
    pair_factors()
    diagonal_rule()
    numerical()
    coulomb_numerical()
    one_body_numerical()
