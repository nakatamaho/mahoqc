#!/usr/bin/env python3
"""Independent reader of an exported Hamiltonian of gausslets, with exact fractions (G4, part A).

Format: docs/design/gausslet-executable.md, "Format of the export", and
docs/design/side-car-format.md. Equations: GPB-EQ-001, GPB-EQ-004 and GPB-EQ-006 of
docs/formulation/gausslet/product-basis.md; GRH-EQ-002, GRH-EQ-004 and GRH-EQ-005 of
docs/formulation/gausslet/gausslet-rhf.md. Counts of the roundings: docs/design/gausslet-rhf.md,
"Rounding", and docs/design/gausslet-product.md, "Rounding". Criteria:
docs/verification/gausslet-executable.md. This is exact arithmetic on given numbers, not a
symbolic proof.

It uses the document and its files only: no code of MahoQC and no package. Every number becomes
the binary number that the document means, an integer times a power of two, and all sums are
exact. From the arrays it forms

actions     h c and V (c c) for each orbital, compared with those that the document gives, if any
            (the probe of the tests writes them, mahoqc-gausslet-scf does not);
energy      its parts, the Fock matrix among the orbitals and the norm of the residual;
matrices    h and V element by element for a small set (--dense), which must give the same
            actions exactly, and are compared with exported dense matrices.

A computed number may differ by nu eps/(1-2 nu eps) times the sum of the absolute terms, with the
count nu of the design and eps = 2^-p. The sums of the absolute terms are formed here as well.
Assumptions: all numbers real, weights positive.
"""
import argparse
import hashlib
import json
import math
import re
from fractions import Fraction
from pathlib import Path

PRECISION = {'binary32': 24, 'binary64': 53, 'binary128': 113}
SMALLEST = {24: -149, 53: -1074, 113: -16494}  # exponent of the smallest number of the type
GROUPS = ['format', 'system', 'line', 'axes', 'sets', 'metric', 'sum', 'one_body', 'interaction',
          'conventions', 'errors', 'dense']


def check(good, message):
    if not good:
        raise SystemExit(f'read_gausslet: {message}')


def nearest(text, p):
    """The number with p bits that a decimal text means: to nearest, ties to even."""
    exact = Fraction(text)
    if exact == 0:
        return exact
    size = abs(exact)
    e = size.numerator.bit_length()-size.denominator.bit_length()-p
    while size >= Fraction(2)**(e+p):
        e += 1
    while size < Fraction(2)**(e+p-1):
        e -= 1
    e = max(e, SMALLEST.get(p, e))
    result = round(size/Fraction(2)**e)*Fraction(2)**e  # round() takes the even one of a tie
    return result if exact > 0 else -result


def binary(data, p):
    """The numbers of a file: IEEE 754 interchange format, least significant byte first."""
    size = {24: 4, 53: 8, 113: 16}[p]
    top = (1 << (8*size-p))-1  # the largest exponent field, not a number
    result = []
    for k in range(0, len(data), size):
        word = int.from_bytes(data[k:k+size], 'little')
        field, fraction = word >> (p-1) & top, word & ((1 << (p-1))-1)
        check(field != top, 'a file holds a number that is not finite')
        value = Fraction(fraction+(1 << (p-1) if field else 0))
        value *= Fraction(2)**(max(field, 1)+SMALLEST[p]-1)
        result.append(-value if word >> (8*size-1) else value)
    return result


class Array:
    """Numbers as integers over one denominator, and the shape. The first index is fastest."""

    def __init__(self, values, shape):
        check(math.prod(shape) == len(values), 'numbers and shape')
        self.scale = math.lcm(*(v.denominator for v in values))
        self.values = [v.numerator*(self.scale//v.denominator) for v in values]
        self.shape = shape

    def matrix(self, *indices):
        """Rows of the matrix with these last indices; the matrices are symmetric."""
        n, m = self.shape[:2]
        k = 0
        for i, count in reversed(list(zip(indices, self.shape[2:], strict=True))):
            k = k*count+i
        part = self.values[k*n*m:(k+1)*n*m]
        rows = [part[j*n:(j+1)*n] for j in range(m)]
        check(rows == [list(c) for c in zip(*rows)], 'matrix is not symmetric')
        return rows


def product(matrices, shape, vector):
    """(A x B x C) v for the axes x, y, z, x fastest: GPB-EQ-005."""
    nx, ny, nz = shape
    x, y, z = matrices
    a = [sum(row[k]*v for k, v in enumerate(vector[s:s+nx]))
         for s in range(0, nx*ny*nz, nx) for row in x]
    b = [sum(row[k]*a[i+nx*(k+ny*l)] for k in range(ny))
         for l in range(nz) for row in y for i in range(nx)]
    return [sum(row[k]*b[i+nx*ny*k] for k in range(nz)) for row in z for i in range(nx*ny)]


class Export:
    """The document of one export, with orbitals and results beside it."""

    def __init__(self, path):
        self.directory = Path(path).parent
        self.document = json.loads(Path(path).read_bytes(), parse_float=str)
        h = self.document['hamiltonian']
        check(list(h) == GROUPS, 'members of the export and their order')
        check(h['format'] == {'name': 'mahoqc-gausslet-hamiltonian', 'version': 1}, 'format')
        c = h['conventions']
        self.name, self.p = c['array_type'], c['array_precision']
        check(PRECISION.get(self.name, self.p) == self.p, 'precision of the arrays')
        self.eps = Fraction(1, 2**self.p)

        self.charges, self.electrons = h['system']['charges'], h['system']['electrons']
        check(self.electrons['total'] == sum(self.charges)-h['system']['charge'], 'electrons')
        self.repulsion = self.number(h['system']['nuclear_repulsion'], 'hartree')
        axes, self.sets = h['axes'], [axis['set'] for axis in h['axes']]
        self.shape = [axis['sites']['last']-axis['sites']['first']+1 for axis in axes]
        self.size = math.prod(self.shape)
        # The projection of each nucleus on each axis.
        self.place = [[next(k for k, group in enumerate(axis['nuclei']) if a in group)
                       for a in range(len(self.charges))] for axis in axes]
        self.groups = len(h['one_body']['groups'])
        self.omega = self.inline(h['sum']['weights'], 'reciprocal_bohr')
        self.terms = len(self.omega.values)
        check(self.terms == len(h['sum']['exponents']['values']), 'terms of the sum')
        self.weights = [self.inline(s['weights'], 'square_root_bohr') for s in h['sets']]
        self.kinetic = [self.file(s['kinetic'], 'hartree') for s in h['sets']]
        self.gaussian = [self.file(s['gaussian'], 'dimensionless') for s in h['sets']]
        check(h['interaction']['status'] == 'present', 'interaction')
        self.pair = [self.file(s['factors'], 'bohr') for s in h['interaction']['operator']['pairs']]
        for s in range(len(h['sets'])):
            n = len(self.weights[s].values)
            check(self.kinetic[s].shape == [n, n] and self.pair[s].shape == [n, n, self.terms] and
                  self.gaussian[s].shape[:3] == [n, n, self.terms], 'shapes of the arrays')
        self.dense = {key: x and self.file(x['values'], 'hartree') for key, x in h['dense'].items()}
        self.powers()

    # Numbers ----------------------------------------------------------------------------------

    def number(self, x, unit=None):
        if unit is not None:
            check(x['unit'] == unit, f'unit {x["unit"]} for {unit}')
            x = x['value']
        return nearest(str(x), self.p)

    def inline(self, x, unit):
        check(x['unit'] == unit, f'unit {x["unit"]} for {unit}')
        return Array([self.number(v) for v in x['values']], x['shape'])

    def file(self, x, unit):
        check(x['unit'] == unit and x['element_type'] == self.name and x['symmetry'] == 'none' and
              x['complex'] is False, 'description of a file')
        data = (self.directory/x['file']).read_bytes()
        check(hashlib.sha256(data).hexdigest() == x['sha256'], f'checksum of {x["file"]}')
        if self.name in PRECISION:
            return Array(binary(data, self.p), x['shape'])
        check(x['precision_bits'] == self.p, 'precision of a file')
        return Array([self.number(line) for line in data.decode().splitlines()], x['shape'])

    def powers(self):
        """Common denominators of h, of q/w and of the interaction, and 1/w as integers."""
        ks = [self.kinetic[s].scale for s in self.sets]
        self.kinetic_scale = math.lcm(*ks)
        self.kinetic_factor = [self.kinetic_scale//k for k in ks]
        self.attraction_scale = self.omega.scale*math.prod(self.gaussian[s].scale for s in self.sets)
        # w_i = v_i/s with integers v: s/v_i = s (V/v_i)/V with the product V of all v.
        inverse, self.inverse_scale = [], 1
        for s in self.sets:
            w = self.weights[s]
            check(min(w.values) > 0, 'weight is not positive')
            whole = math.prod(w.values)
            inverse.append([w.scale*(whole//v) for v in w.values])
            self.inverse_scale *= whole
        x, y, z = inverse
        self.inverse = [a*b*c for c in z for b in y for a in x]
        self.interaction_scale = (self.omega.scale*self.inverse_scale**2 *
                                  math.prod(self.pair[s].scale for s in self.sets))

    # Operators --------------------------------------------------------------------------------

    def one_body(self, c, sign=1, kinetic_only=False):
        """GPB-EQ-004 on integers c. With sign -1 the sum of all absolute terms."""
        size = (lambda m: m) if sign == 1 else lambda m: [[abs(v) for v in row] for row in m]
        nx, ny, nz = self.shape
        result = [0]*self.size
        steps = 1, nx, nx*ny
        for i, s in enumerate(self.sets):
            t, n, step = size(self.kinetic[s].matrix()), self.shape[i], steps[i]
            for j in range(self.size):
                k = j//step % n
                result[j] += self.kinetic_factor[i]*sum(
                    t[k][m]*c[j+(m-k)*step] for m in range(n))
        result = [v*self.attraction_scale for v in result]
        for q in range(0 if kinetic_only else self.terms):
            for a, charge in enumerate(self.charges):
                part = product([size(self.gaussian[s].matrix(q, self.place[i][a]))
                                for i, s in enumerate(self.sets)], self.shape, c)
                factor = -sign*charge*self.omega.values[q]*self.kinetic_scale
                result = [r+factor*v for r, v in zip(result, part)]
        return result, self.kinetic_scale*self.attraction_scale

    def interaction(self, charges, sign=1):
        """GPB-EQ-006 on integers."""
        size = (lambda m: m) if sign == 1 else lambda m: [[abs(v) for v in row] for row in m]
        y = [q*v for q, v in zip(charges, self.inverse)]
        result = [0]*self.size
        for q in range(self.terms):
            part = product([size(self.pair[s].matrix(q)) for s in self.sets], self.shape, y)
            result = [r+self.omega.values[q]*v for r, v in zip(result, part)]
        return [r*v for r, v in zip(result, self.inverse)], self.interaction_scale

    def counts(self):
        nx, ny, nz = self.shape
        return (2*(nx+ny)+(self.terms*self.groups+1)*nz+len(self.charges)+2,
                nx+ny+self.terms*nz+8)

    def share(self, count):
        x = count*self.eps
        check(2*x < 1, 'count of the roundings')
        return x/(1-2*x)


def root(x):
    """The square root of a fraction to more than 200 digits."""
    shift = 2**1600
    return Fraction(math.isqrt(x.numerator*x.denominator*shift*shift), x.denominator*shift)


class Report:
    def __init__(self):
        self.worst = {}

    def within(self, label, found, exact, limit):
        error = abs(found-exact)
        ratio = 0.0 if error == 0 else float(error/limit) if limit else math.inf
        self.worst[label] = max(self.worst.get(label, 0.0), ratio)
        check(error <= limit, f'{label}: {float(found)!r} for {float(exact)!r}, '
                              f'{ratio:.3g} times the limit')

    def show(self):
        return ', '.join(f'{k} {v:.2g}' for k, v in self.worst.items())


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def verify(path, dense=False):
    """All that the document says about its orbitals. Returns the shares of the limits."""
    x, report = Export(path), Report()
    d = x.document
    c = x.file(d['orbitals'], 'dimensionless')
    n, orbitals = c.shape
    check(n == x.size and x.electrons == {'total': 2*orbitals, 'alpha': orbitals, 'beta': orbitals},
          'shape of the orbitals')
    columns = [c.values[a*n:(a+1)*n] for a in range(orbitals)]
    absolute = [[abs(v) for v in column] for column in columns]
    count_h, count_v = x.counts()

    # Every action once, exactly, and with all terms positive: [column][site].
    def acted(vectors, action, scale, *more):
        result = []
        for vector in vectors:
            values, s = action(vector, *more)
            result.append([Fraction(v, s*scale) for v in values])
        return result

    hc, hc_size = acted(columns, x.one_body, c.scale), acted(absolute, x.one_body, c.scale, -1)
    tc = acted(columns, x.one_body, c.scale, 1, True)
    tc_size = acted(absolute, x.one_body, c.scale, -1, True)
    pairs = [(a, b) for a in range(orbitals) for b in range(a+1)]
    q = [[u*v for u, v in zip(columns[a], columns[b])] for a, b in pairs]
    q_size = [[abs(v) for v in charges] for charges in q]
    vq = acted(q, x.interaction, c.scale**2)
    vq_size = acted(q_size, x.interaction, c.scale**2, -1)
    at = {pair: k for k, pair in enumerate(pairs)}
    at.update({(b, a): k for (a, b), k in at.items()})

    # One more rounding: the charges of the document are products.
    for label, key, exact, size, count in (
            ('action of h', 'one_body_action', hc, hc_size, count_h),
            ('action of V', 'interaction_action', [vq[at[a, a]] for a in range(orbitals)],
             [vq_size[at[a, a]] for a in range(orbitals)], count_v+1)):
        if key not in d:
            continue
        given = [x.number(v) for v in d[key]['values']]
        check(d[key]['shape'] == [n, orbitals], f'shape of {key}')
        for k, value in enumerate(given):
            a, i = divmod(k, n)
            report.within(label, value, exact[a][i], x.share(count)*size[a][i])

    # GRH-EQ-002 and GRH-EQ-005.
    real = [[Fraction(v, c.scale) for v in column] for column in columns]
    real_size = [[abs(v) for v in column] for column in real]
    charges = [[Fraction(v, c.scale**2) for v in part] for part in q]
    charges_size = [[abs(v) for v in part] for part in charges]

    def parts(c, h, t, q, vq, sign):
        both = [(a, b) for a in range(orbitals) for b in range(orbitals)]
        return {'nuclear_repulsion': x.repulsion,
                'one_electron': 2*sum(dot(c[a], h[a]) for a in range(orbitals)),
                'kinetic': 2*sum(dot(c[a], t[a]) for a in range(orbitals)),
                'coulomb': 2*sum(dot(q[at[a, a]], vq[at[b, b]]) for a, b in both),
                'exchange': -sign*sum(dot(q[at[a, b]], vq[at[a, b]]) for a, b in both)}

    def total(e):
        return e['nuclear_repulsion']+e['one_electron']+e['coulomb']+e['exchange']

    exact = parts(real, hc, tc, charges, vq, 1)
    size = parts(real_size, hc_size, tc_size, charges_size, vq_size, -1)
    count = max(count_h, count_v)+n+orbitals**2+8
    exact['total'], size['total'] = total(exact), total(size)
    check(list(d['energy']) == ['total', 'nuclear_repulsion', 'one_electron', 'kinetic', 'coulomb',
                                'exchange'], 'parts of the energy')
    for key, value in d['energy'].items():
        report.within(f'energy {key}', x.number(value), exact[key], x.share(count)*size[key])

    def fock(c, h, vq, sign):
        """GRH-EQ-004 on the occupied orbitals."""
        phi = [2*sum(vq[at[b, b]][i] for b in range(orbitals)) for i in range(n)]
        return [[h[a][i]+phi[i]*c[a][i]-sign*sum(c[b][i]*vq[at[a, b]][i] for b in range(orbitals))
                 for i in range(n)] for a in range(orbitals)]

    image, image_size = fock(real, hc, vq, 1), fock(real_size, hc_size, vq_size, -1)
    epsilon = [[dot(real[a], image[b]) for b in range(orbitals)] for a in range(orbitals)]
    epsilon_size = [[dot(real_size[a], image_size[b]) for b in range(orbitals)]
                    for a in range(orbitals)]
    check(d['fock']['shape'] == [orbitals, orbitals], 'shape of the Fock matrix')
    for k, value in enumerate(d['fock']['values']):  # row a runs fastest
        b, a = divmod(k, orbitals)
        report.within('Fock matrix', x.number(value), epsilon[a][b],
                      x.share(count)*epsilon_size[a][b])
    squares = bound = Fraction(0)
    for a in range(orbitals):
        for i in range(n):
            r = image[a][i]-sum(real[b][i]*epsilon[b][a] for b in range(orbitals))
            squares += r*r
            bound += (image_size[a][i]+sum(real_size[b][i]*epsilon_size[b][a]
                                           for b in range(orbitals)))**2
    # Twice the count, because the sums above have the count of the elements of the image only.
    report.within('norm of the residual', x.number(d['residual']), root(squares),
                  2*x.share(count)*root(bound))
    rounding = d.get('rounding')
    if rounding is not None:  # an estimate of the program from the same counts, in the record type
        check(Fraction(str(rounding)) >= abs(x.number(d['energy']['total'])-exact['total']),
              'rounding of the energy is larger than its estimate')
    if dense:
        matrices(x, columns, (hc, vq, at), c.scale, report)
    return x, exact, report


def matrices(x, columns, actions, scale, report):
    """h and V as dense matrices, by their elements."""
    nx, ny, nz = x.shape
    index = [(i, j, k) for k in range(nz) for j in range(ny) for i in range(nx)]
    t = [x.kinetic[s].matrix() for s in x.sets]
    gauss = [[[x.gaussian[s].matrix(q, p) for s, p in zip(x.sets, place)]
              for q in range(x.terms)] for place in zip(*x.place)]
    pair = [[x.pair[s].matrix(q) for s in x.sets] for q in range(x.terms)]
    h, v, h_size, v_size = [], [], [], []
    for r, (i, j, k) in enumerate(index):
        rows = [], [], [], []
        for s, (l, m, o) in enumerate(index):
            kinetic = [x.kinetic_factor[0]*t[0][i][l]*(j == m)*(k == o),
                       x.kinetic_factor[1]*t[1][j][m]*(i == l)*(k == o),
                       x.kinetic_factor[2]*t[2][k][o]*(i == l)*(j == m)]
            terms = [-charge*x.omega.values[q]*g[q][0][i][l]*g[q][1][j][m]*g[q][2][k][o]
                     for charge, g in zip(x.charges, gauss) for q in range(x.terms)]
            both = [p[0][i][l]*p[1][j][m]*p[2][k][o]*w for p, w in zip(pair, x.omega.values)]
            weight = x.inverse[r]*x.inverse[s]
            rows[0].append(sum(kinetic)*x.attraction_scale+sum(terms)*x.kinetic_scale)
            rows[1].append(sum(both)*weight)
            rows[2].append(sum(map(abs, kinetic))*x.attraction_scale +
                           sum(map(abs, terms))*x.kinetic_scale)
            rows[3].append(sum(map(abs, both))*weight)
        for whole, row in zip((h, v, h_size, v_size), rows):
            whole.append(row)
    hc, vq, at = actions
    one = x.kinetic_scale*x.attraction_scale
    for a, column in enumerate(columns):
        charges = [u*u for u in column]
        for i in range(x.size):
            check(Fraction(dot(h[i], column), one*scale) == hc[a][i], 'dense h and factors')
            check(Fraction(dot(v[i], charges), x.interaction_scale*scale**2) == vq[at[a, a]][i],
                  'dense V and factors')
    # Two products and the charge for a term, the sum, and the kinetic terms or the weights.
    for key, exact, size, s, count in (
            ('one_body', h, h_size, one, x.terms*len(x.charges)+8),
            ('interaction', v, v_size, x.interaction_scale, x.terms+12)):
        if x.dense[key] is None:
            continue
        given = x.dense[key]
        check(given.shape == [x.size, x.size], 'shape of a dense matrix')
        for k, value in enumerate(given.values):
            j, i = divmod(k, x.size)
            report.within(f'dense {key}', Fraction(value, given.scale), Fraction(exact[i][j], s),
                          x.share(count)*Fraction(size[i][j], s))


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('documents', nargs='+')
    parser.add_argument('--dense', action='store_true', help='all elements, for small sets')
    args = parser.parse_args()
    for path in args.documents:
        x, exact, report = verify(path, args.dense)
        digits = max(17, round(x.p*math.log10(2))+1)
        value = exact['total']
        text = f'{abs(value)*10**digits//1}'
        text = re.sub(rf'(\d{{{digits}}})$', r'.\1', text)
        error = float(abs(x.number(x.document['energy']['total'])-value))
        print(f'{Path(path).name}: {x.name}, {x.size} functions, {x.terms} terms, exact energy '
              f'{"-" if value < 0 else ""}{text} hartree, error of the returned one {error:.2g}, '
              f'{error/(abs(float(value))*2.0**-x.p):.2g} units; shares of the limits: {report.show()}')


if __name__ == '__main__':
    main()
