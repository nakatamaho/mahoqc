"""M6 determinant oracle, MP2-EQ-101..105. Run with python3, no inputs.

Five orthonormal sites; rational sparse interaction, one electron on site
2 and two each on 0 and 1. Work in site determinants, not the rotated
beta virtual frame of the C++ test. All four interaction indices differ,
so both occupied contractions vanish and the mean field is diagonal.
"""
import re
import sys
from pathlib import Path
from fractions import Fraction as Q
from itertools import combinations, product


def mask(ids):
    return sum(1 << i for i in ids)


def act(state, ops):
    sign = 1
    for create, i in ops:
        bit = 1 << i
        if bool(state & bit) == create:
            return state, 0
        if (state & (bit - 1)).bit_count() % 2:
            sign = -sign
        state ^= bit
    return state, sign


basis = [mask(a+b) for a in combinations(range(5), 3)
         for b in combinations(range(5, 10), 2)]
ref = mask([0, 1, 2, 5, 6])  # only nonzero occupied minor, +1
h = [-3, -1, 0, 2, 2]
eri = {}
for i, j, k, l, x in [(0, 3, 1, 4, 5), (0, 4, 1, 3, 2),
                       (0, 3, 2, 4, 3), (0, 2, 1, 4, 7), (1, 3, 2, 4, 1)]:
    for a, b in [(i, j), (j, i)]:
        for c, d in [(k, l), (l, k)]:
            eri[a, b, c, d] = eri[c, d, a, b] = Q(x, 32)


def number(state, i):
    return act(state, [(False, i), (True, i)])[1]


aux = {s: sum(h[i % 5]*number(s, i) for i in range(10)) for s in basis}
H = {(s, s): Q(aux[s]) for s in basis}
for s, a, b in product(basis, [0, 5], [0, 5]):
    for (i, j, k, l), x in eri.items():
        t, sign = act(s, [(False, j+a), (False, l+b), (True, k+b), (True, i+a)])
        if sign:
            H[t, s] = H.get((t, s), 0) + sign*x/2
assert all(H[t, s] == x for (s, t), x in H.items())
assert all(aux[s] > aux[ref] for s in basis if s != ref)
assert not any(H.get((s, ref)) for s in basis if (s ^ ref).bit_count() == 2)
truth = []
for frozen in [False, True]:
    result = {(2, 0): Q(), (0, 2): Q(), (1, 1): Q()}
    for s in basis:
        if s == ref or (frozen and not number(s, 0)*number(s, 5)):
            continue
        # Exact diagonal solve on the projected complement.
        response = -H.get((s, ref), Q()) / (aux[s]-aux[ref])
        if response:
            counts = (sum(number(s, i) for i in [3, 4]),
                      sum(number(s, i) for i in [7, 8, 9]))
            result[counts] += H[ref, s]*response
    print(frozen, result)
    truth.append(tuple(result.values()))

# Only after the solve: check both rows actually compiled into the typed test.
source = Path(__file__).resolve().parents[2] / 'modules/posthf/tests/test_energy.cpp'
rows = source.read_text().split('response[2][6] =', 1)[1].split(';', 1)[0]
expected = [[int(x) for x in row.split(',')] for row in re.findall(r'\{([^{}]+)\}', rows)]
if expected != [[n for x in row for n in (x.numerator, x.denominator)] for row in truth]:
    raise SystemExit('C++ determinant tuple drift')


def products(frozen, c, s):
    """Error analysis only: literal AO expansion with rotated beta particles."""
    def column(beta, a):
        if not beta or a < 3:
            return {a: Q(1)}
        return {3: c, 4: s} if a == 3 else {3: -s, 4: c}

    for left, right in [(3, 3), (2, 2), (3, 2)]:
        energy = scale = Q()
        for i, j, a, b in product(range(frozen, left), range(frozen, right),
                                  range(left, 5), range(right, 5)):
            if left == right and (i >= j or a >= b):
                continue
            denominator = h[a]+h[b]-h[i]-h[j]
            assert 2 <= denominator <= 10
            terms = []
            for x, y, sign in [(a, b, 1), (b, a, -1)]:
                if sign < 0 and left != right:
                    continue
                for k, u in column(left == 2, x).items():
                    for l, v in column(right == 2, y).items():
                        terms.append(sign*u*v*eri.get((i, k, j, l), 0))
            energy -= sum(terms)**2/denominator
            scale += sum(map(abs, terms))**2/denominator
        yield energy, scale


def audit(bits, budget, frozen):
    u = Q(1, 2**bits)
    c, s = Q(3, 5), Q(4, 5)
    rounded = products(frozen, round(c/u)*u, round(s/u)*u)
    caps = (1, 0, 1) if frozen else (10, 30, 40)
    for target, (ideal, scale), (fixed, _), cap in zip(
            truth[frozen], products(frozen, c, s), rounded, caps, strict=True):
        limit = Q(cap, 1000)
        assert ideal == target and (scale < limit if limit else scale == 0)
        assert abs(fixed-ideal) <= ((1+u)**4-1)*scale
        assert (1+u)**16-1 < 17*u
        assert (1+17*u)*(1+4*u)**2-1 < 26*u
        assert 27*u*limit < Q(9, 10)*Q(budget) and u*abs(target) < Q(budget)/10
        yield fixed, 26*u*limit


def binary(text):
    return Q(int(text, 2), 2**len(text))


def transcript(path, bounds):
    for line in Path(path).read_text().splitlines():
        fields = line.split()
        if line.startswith('det '):
            bits, frozen = map(int, fields[1:3])
            errors, evaluation = [], []
            for value, target, (fixed, bound) in zip(fields[4:], truth[frozen],
                                                      bounds[bits, frozen], strict=True):
                actual = -binary(value)
                errors.append(abs(actual-target))
                evaluation.append(abs(actual-fixed))
                assert max(errors[-1], evaluation[-1]) <= bound
            print(*fields[:4], 'ideal then fixed',
                  *(f'{float(x):.5g}' for x in errors+evaluation))
        elif line.startswith('confirm ') and fields[4] == '1':
            gap, actual = map(binary, fields[6:])
            target = gap/131072 if int(fields[3]) else Q(1, 81920)
            u = Q(1, 2**int(fields[1]))
            assert abs(actual-target) <= (2*u+u*u)*target
            print(*fields[:4], 'OS error', f'{float(abs(actual-target)):.5g}')


def sign_envelope(bits, ceiling):
    """Absolute budgets at identical rounded inputs; all quantities rational."""
    e = Q(2, 2**bits)
    x, y = Q(1, 64), Q(1, 128)
    c = 1+e
    # Off-axis mixing remains in dense virtual 1. Classify the cross
    # contribution in the adapted frame BEFORE applying that mixing.
    diagonal = x*c*c + 2*c*e*e + e*e*y
    mixed = c*e + e*y
    dense = diagonal**2/2 + y*y/4 + 2*mixed**2/3
    adapted = (x*c*c)**2/2 + y*y/4 + 2*(c*e)**2/3
    frame = abs(adapted-dense)
    forbidden = 2*(c*e)**2/3
    # Identity pullback, exact fusion, selectors and powers of two.
    # There is just one nontrivial product in the fourth quarter.
    # Bound its error and the square's rounding, then propagate through
    # the exact divisions and the two Kahan levels. No exchange in OS.
    fourth = x*(1+2*e)
    assert x*c*c - fourth == x*e*e < x*e/2
    square = x*x*(1+4*e)
    assert fourth**2-square == 4*x*x*e*e < x*x*e/2
    # The combined numerator after scaling is a p-bit multiple of the
    # spacing, as are both increments; both recovered errors are zero.
    unit = x*x*e/2
    rounded = square/2 + y*y/4
    for value in (square/2, y*y/4, rounded):
        assert (value/unit).denominator == 1 and value/unit < 2**bits
    arithmetic = (x*c*c+fourth)*x*e*e/2 + 2*x*x*e*e
    assert abs(dense-rounded) <= frame + forbidden + arithmetic
    assert max(frame, forbidden, arithmetic) < Q(9, 10)*Q(ceiling)
    print(bits, 'frame, forbidden, rounding:',
          *(f'{float(v):.4g}' for v in (frame, forbidden, arithmetic)))


bounds = {}
for precision, budget in [(24, '1e-5'), (53, '2e-14'), (113, '2e-32'),
                          (256, '2e-75'), (512, '2e-152')]:
    sign_envelope(precision, budget)
    for core in (0, 1):
        bounds[precision, core] = list(audit(precision, budget, core))

for arg in sys.argv[1:]:
    if arg != '--curvature':
        transcript(arg, bounds)


def curvature(bits):
    # Independent small-coupling check on the paired two-site model with
    # unit hole-particle separation and transition integral 1/4. Follow
    # the reference by overlap; do not choose a root by eigenvalue order.
    from mpmath import mp
    with mp.workprec(bits):
        def branch(z):
            values, columns = mp.eigsy(mp.matrix([[0, z/4], [z/4, 2]]))
            column = max(range(2), key=lambda j: abs(columns[0, j]))
            assert abs(columns[0, column]) > mp.mpf(3)/4
            return values[column]

        errors = []
        for exponent in (8, 9, 10):
            step = mp.ldexp(mp.mpf(1), -exponent)
            coefficient = (branch(step)+branch(-step)-2*branch(mp.mpf(0)))/(2*step**2)
            errors.append(abs(coefficient+mp.mpf(1)/32))
        # A halved step quarters the leading error; allow the next
        # relative correction of order step squared at the largest step.
        for a, b in zip(errors, errors[1:]):
            assert abs(a/b-4) < mp.mpf(1)/2**16
        print('curvature', bits, [mp.nstr(x, 12) for x in errors])
        return errors


if '--curvature' in sys.argv:
    try:
        low, high = curvature(128), curvature(256)
    except ImportError:
        raise SystemExit(77)
    # Allow the 20-bit cancellation amplification plus eight bits for
    # the two small eigenproblems and the difference calculation.
    from mpmath import mp
    with mp.workprec(256):
        assert all(abs(a-b) < mp.ldexp(mp.mpf(1), -100) for a, b in zip(low, high))
