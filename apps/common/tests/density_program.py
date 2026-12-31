"""The density files of a program with the gradient of a correlated energy against each other and against its output:
mahoqc-mp2-gradient (M10 part D) and mahoqc-cc-gradient (M11 part E). Nothing here runs a program."""
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import comb
from pathlib import Path
import json
import sys

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / 'tools'), str(ROOT / 'apps/ci/tests')]
from density_reader import Density, full_array  # noqa: E402
from mahoqc_regression import exact, jsontext  # noqa: E402

NAMES = ['unrelaxed_mo', 'relaxed_mo', 'relaxed_ao', 'energy_weighted_ao', 'two_particle_unrelaxed',
         'two_particle_relaxed']


def quantities(method):
    """The names in the files but those of relaxed_ao."""
    return {'unrelaxed_mo': f'{method}_rdm1_unrelaxed', 'relaxed_mo': f'{method}_rdm1_relaxed',
            'energy_weighted_ao': f'density_{method}_energy_weighted',
            'two_particle_unrelaxed': f'{method}_rdm2_unrelaxed', 'two_particle_relaxed': f'{method}_rdm2_relaxed'}


def number(node):
    return float(node['value'] if isinstance(node, dict) else node)


def exactly(node):
    return exact.real_of_json(jsontext.loads(json.dumps(node['value'] if isinstance(node, dict) else node)))


def side_files(node):
    """The descriptions of all files in a part of an output."""
    if isinstance(node, dict) and 'sha256' in node and 'file' in node:
        return [node]
    children = node.values() if isinstance(node, dict) else node if isinstance(node, list) else []
    return [d for child in children for d in side_files(child)]


def fixed(values, bits):
    """Integers in units of 2^-bits."""
    return [round(x * 2**bits) for x in values]


class Matrices:
    """Files of one run with the integrals of mahoqc-integrals. Numbers are integers in units of
    2^-bits, far finer than the scalar type; a product is brought back to the unit at once."""

    def __init__(self, out, folder, integrals, method, targets):
        """`out` was run in `folder`; `integrals` gives the output of mahoqc-integrals for an input. `method`
        is `mp2` or `cc`, as in the names of the quantities, and `targets` the energies of both pairs."""
        self.folder, self.out, self.method, self.targets = Path(folder), out, method, targets
        self.record, self.quantities = out['results'][method + '_gradient'], quantities(method)
        r = out['results']
        self.scalar = self.out['provenance']['scalar_type']
        self.bits = self.scalar['precision_bits'] + 80
        self.k, self.n = (r['orthogonalization'][key] for key in ('ao_count', 'retained_count'))
        self.electrons = [r['electron_counts'][s] for s in ('n_alpha', 'n_beta')]
        density = self.record['density']
        self.cars = density['side_cars']
        orbitals = r['orbitals']
        self.c = []
        for spin in ('alpha', 'beta'):
            name = density['frame'][spin]
            desc = orbitals[name.removeprefix('coefficients_')]['coefficients']
            assert desc['file'].startswith(f'run.{name}.')
            self.c.append(self.matrix(desc, 'dimensionless', self.n))
        numerics = {'scalar_type': self.scalar['name']}
        inputs = {'schema': out['input']['schema'], 'numerics': numerics, 'output': {'prefix': 'ints', 'inline_limit': 0},
                  'system': out['input']['system'] | {'geometry': r['geometry']},
                  'basis': self.out['input']['basis']}
        ints = integrals(inputs)
        self.sets = ints['results'][self.out['input']['basis']['functions']]

    def matrix(self, desc, unit, columns=None):
        columns = columns or self.k
        at = full_array(desc, self.folder, [self.k, columns], self.scalar, unit)
        return [fixed((at(m, p) for p in range(columns)), self.bits) for m in range(self.k)]

    def packed(self, name, order):
        desc = self.cars[name]
        assert desc['file'].startswith(f'run.{self.quantities[name]}.')
        return Density(desc, self.folder, self.n, order, self.scalar)

    def times(self, a, b):
        columns = list(zip(*b))
        return [[sum(x * y for x, y in zip(row, column)) >> self.bits for column in columns] for row in a]

    def over_functions(self, density):
        """C gamma C^T for each spin and its scale |C| |gamma| |C|^T."""
        result = []
        for s in (0, 1):
            gamma = [fixed((density.element((p + s * self.n,), (q + s * self.n,)) for q in range(self.n)), self.bits)
                     for p in range(self.n)]
            size = [[abs(x) for x in row] for row in gamma]
            c, a = self.c[s], [[abs(x) for x in row] for row in self.c[s]]
            result.append((self.times(self.times(c, gamma), list(zip(*c))), self.times(self.times(a, size), list(zip(*a)))))
        return result

    def orbital_integrals(self, first, second):
        """h of the first orbitals, and (pr|qs) with p, r of the first and q, s of the second set."""
        k, n, bits = self.k, self.n, self.bits
        kinetic, attraction = (self.matrix(self.sets[key], 'hartree') for key in ('kinetic_energy', 'nuclear_attraction'))
        h = [[x + y for x, y in zip(*rows)] for rows in zip(kinetic, attraction)]
        h = self.times(self.times(list(zip(*first)), h), first)
        at = full_array(self.sets['electron_repulsion'], self.folder, [k] * 4, self.scalar, 'hartree')
        pairs = [(m, v) for m in range(k) for v in range(k)]
        table = [fixed((at(m, v, x, y) for x, y in pairs), bits) for m, v in pairs]
        for c in (second, first):  # both indices of the ket, then the bra
            weights = [[c[x][p] * c[y][r] >> bits for p in range(n) for r in range(n)] for x, y in pairs]
            table = [list(column) for column in zip(*self.times(table, weights))]
        # Now rows (p r) of the first and columns (q s) of the second set.
        return h, table

    def energy(self, one, two):
        """MPG-EQ-014 from the elements of the files."""
        n, total = self.n, 0
        for s in (0, 1):
            h, _ = self.integrals(s, s)
            total += sum(h[p][q] * self.whole(one.element((p + s * n,), (q + s * n,))) for p in range(n) for q in range(n))
        for s, t in product((0, 1), repeat=2):
            _, g = self.integrals(s, t)
            for p, q, r, x in product(range(n), repeat=4):
                value = two.element((p + s * n, q + t * n), (r + s * n, x + t * n))
                if value:
                    total += g[p * n + r][q * n + x] * self.whole(value) // 2
        nuclear = exactly(self.out['results']['energy']['nuclear_repulsion'])
        return nuclear + Fraction(total, 2**(2 * self.bits))

    def whole(self, x):
        return round(x * 2**self.bits)

    def integrals(self, s, t):
        if not hasattr(self, 'cache'):
            self.cache = {}
        key = (s, t) if self.c[0] != self.c[1] else (0, 0)
        if key not in self.cache:
            self.cache[key] = self.orbital_integrals(self.c[s], self.c[t])
        return self.cache[key]


def limit_of(record, check, matrix):
    found = [c for c in record['density']['checks'] if (c['check'], c['matrix']) == (check, matrix)]
    assert len(found) == 1
    return exactly(found[0]['limit'])


def check_relaxation(m, one, two):
    """MPG-EQ-018 in every packed place: the matrices of order two differ by the antisymmetric product of the change
    of order one with the determinant, whose orbitals come first in the frame. Traces and energies alone do not see
    two exchanged elements. Limit: an element is the sum of at most five numbers of the size one, and the change comes
    from two files that are rounded themselves; 16 units of the type are enough for all of it."""
    n, limit = m.n, 16 * Fraction(2)**(1 - m.scalar['precision_bits'])
    spin_orbitals = range(2 * n)

    def change(p, q):
        return (one['relaxed'].element((p,), (q,)) - one['unrelaxed'].element((p,), (q,))) if p // n == q // n else 0
    delta = [[change(p, q) for q in spin_orbitals] for p in spin_orbitals]
    filled = [[int(p == q and p % n < m.electrons[p // n]) for q in spin_orbitals] for p in spin_orbitals]
    largest = 0
    for p, q, r, s in product(spin_orbitals, repeat=4):
        if p < q and r < s and p // n + q // n == r // n + s // n:
            wanted = (delta[p][r] * filled[q][s] + filled[p][r] * delta[q][s]
                      - delta[p][s] * filled[q][r] - filled[p][s] * delta[q][r])
            found = two['relaxed'].element((p, q), (r, s)) - two['unrelaxed'].element((p, q), (r, s))
            assert abs(found - wanted) <= limit, (p, q, r, s, float(found), float(wanted))
            largest = max(largest, abs(wanted))
    # None in binary32 if the response starts below its threshold, nor for MPFR with three electrons in three
    # functions, where CCSD is full CI, or a spin is frozen as a whole.
    assert largest > 8 * limit or m.scalar['name'] in ('binary32', 'mpfr'), 'no relaxation to compare'


def check_files(m):
    """Everything that the files of one run must fulfil with each other and with the output."""
    r, n, eps = m.out['results'], m.n, Fraction(2)**(1 - m.scalar['precision_bits'])
    record, targets = m.record, m.targets
    assert list(m.cars) == NAMES
    for name in ('unrelaxed_mo', 'relaxed_mo', 'two_particle_unrelaxed', 'two_particle_relaxed'):
        order = 1 if name.endswith('_mo') else 2
        length = sum(t * (t + 1) // 2 for t in (comb(n, j) * comb(n, order - j) for j in range(order + 1)))
        assert m.cars[name]['shape'] == [length] and m.cars[name]['packing'] == {'order': order, 'orbitals': n}
    one = {kind: m.packed(f'{kind}_mo', 1) for kind in ('unrelaxed', 'relaxed')}
    two = {kind: m.packed(f'two_particle_{kind}', 2) for kind in one}
    for kind in one:
        limit = limit_of(record, 'energy_two', kind)
        value = m.energy(one[kind], two[kind])
        assert abs(value - targets[kind]) <= limit, (kind, float(value - targets[kind]), float(limit))
        assert abs(value - exactly(record['density']['order_two'][kind]['energy'])) <= limit
        # The traces are counts of electrons, whatever the block holds.
        for spin, block in ((1, 0), (0, 1)):
            assert abs(one[kind].trace(block) - m.electrons[spin]) <= 256 * n * eps
        # The squares of the occupations are those of the elements.
        lists = record['density']['natural_occupations'][kind]
        spins = [('spin_summed', 0, 2)] if len(lists) == 1 else [('alpha', 0, 1), ('beta', 1, 1)]
        for key, spin, factor in spins:
            square = sum((factor * one[kind].element((p + spin * n,), (q + spin * n,)))**2
                         for p, q in product(range(n), repeat=2))
            values = [exactly(x) for x in lists[key]['values']]
            assert abs(sum(x * x for x in values) - square) <= 256 * n * eps * factor * m.electrons[0], (kind, key)
        whole = 2 * sum(two[kind].trace(block) for block in range(3))
        assert abs(whole - exactly(record['density']['order_two'][kind]['whole_trace'])) <= 256 * n * n * eps * (1 + whole)
    check_relaxation(m, one, two)
    # gamma over functions: the total and, for UHF and ROHF, each spin.
    parts = m.over_functions(one['relaxed'])
    ao = m.cars['relaxed_ao']
    assert list(ao) == ['total'] + ([] if m.out['input']['method']['name'] == 'rhf' else ['alpha', 'beta'])
    for key, desc in ao.items():
        assert desc['file'].startswith(f'run.density_{m.method}_relaxed_{key}.')
        found = m.matrix(desc, 'dimensionless')
        spins = (0, 1) if key == 'total' else (('alpha', 'beta').index(key),)
        for i, j in product(range(m.k), repeat=2):
            value, size = (sum(parts[s][x][i][j] for s in spins) for x in (0, 1))
            assert abs(found[i][j] - value) <= 64 * m.k * eps * size + 16, (key, i, j, m.out['input']['numerics'])
    if len(ao) == 3:  # the total is the sum of the two files, rounded once
        total, alpha, beta = (m.matrix(ao[key], 'dimensionless') for key in ('total', 'alpha', 'beta'))
        assert all(abs(total[i][j] - alpha[i][j] - beta[i][j]) <= eps * abs(total[i][j]) + 1
                   for i, j in product(range(m.k), repeat=2))
    omega = m.matrix(m.cars['energy_weighted_ao'], 'hartree')
    assert omega == [list(row) for row in zip(*omega)]
    for desc in side_files(m.out['results']):
        assert sha256((m.folder / desc['file']).read_bytes()).hexdigest() == desc['sha256']
    return one, two
