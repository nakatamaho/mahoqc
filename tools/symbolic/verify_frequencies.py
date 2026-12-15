#!/usr/bin/env python3
"""docs/derivations/gradients/harmonic-frequencies.md, FRQ-EQ-104..106.
From GRD-EQ-006 and OPT-EQ-001 check translations and rotations on a
smooth three-site energy (not a proof for arbitrary surfaces). From
FRQ-EQ-003 check translation/rotation overlap; from FRQ-EQ-001 check
the leading central difference error on a Taylor polynomial. Real
coordinates and derivatives, positive masses, nonzero real step.
"""
import sys
try:
    import sympy as s
except ImportError:
    sys.exit(77)


def zero(expr):
    if s.expand(expr) != 0:
        raise ArithmeticError(expr)


x = s.Matrix(s.symbols('x:9', real=True))
p = [x[i:i+3, :] for i in (0, 3, 6)]
m = s.symbols('m:3', positive=True)
origin = s.Matrix(s.symbols('o:3', real=True))
energy = sum((i+1)*(p[i]-p[i-1]).dot(p[i]-p[i-1])**2 for i in range(3))
g = s.Matrix([s.diff(energy, q) for q in x])
H = g.jacobian(x)
for axis in s.eye(3).columnspace():
    t = s.Matrix.vstack(axis, axis, axis)
    w = [axis.cross(r-origin) for r in p]
    zero(g.dot(t))
    zero(g.dot(s.Matrix.vstack(*w)))
    for item in H*t:
        zero(item)
    for i, item in enumerate(H*s.Matrix.vstack(*w)):
        j = i-i%3
        zero(item-axis.cross(g[j:j+3, :])[i%3])
    for direction in s.eye(3).columnspace():
        weighted = sum((s.sqrt(a)*direction).dot(s.sqrt(a)*v) for a, v in zip(m, w))
        moment = sum((a*(r-origin) for a, r in zip(m, p)), s.zeros(3, 1))
        zero(weighted-direction.dot(axis.cross(moment)))

h = s.Symbol('h', real=True, nonzero=True)
d = s.symbols('d:6', real=True)
taylor = sum(a*h**i/s.factorial(i) for i, a in enumerate(d))
zero((taylor-taylor.subs(h, -h))/(2*h)-d[1]-h**2*d[3]/6-h**4*d[5]/120)
print('FRQ-EQ-104 model, FRQ-EQ-105 and FRQ-EQ-106 leading term verified')
