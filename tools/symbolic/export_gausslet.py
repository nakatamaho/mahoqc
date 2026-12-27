#!/usr/bin/env python3
"""Independent verification of the exported data and of the rebuild from them (G2, part D).

Contents: docs/design/gausslet-product.md, "Content of the export". Equations: GPB-EQ-001 to
GPB-EQ-007 of the formulation; GPB-EQ-101 to GPB-EQ-103, GPB-EQ-106, GPB-EQ-107, GPB-EQ-111 and
GPB-EQ-114 of docs/derivations/gausslet/product-basis.md; GEO-EQ-004. Criteria:
docs/verification/gausslet-product.md#d-plan. This is high-precision numerics, not symbolic proof.

The probe prints numbers of production only. This program owns

members     the list of all members with their numbers of words, from the design and the request;
values      charges, electrons, repulsion, the numbers of the line, projections, groups, shared
            arrays, bounds of the sum, error fields and norms, and all conventions;
meaning     h, V, their actions and the forms, by an own index loop over the exported arrays;
outcomes    what every damaged member must lead to.

The rebuild runs in another process, which gets the exported data and nothing else: no line, no
request, no plan. Its answers must be those of the original objects in every word.
Common inputs are the amplitudes of the line, the definition of the map and the request.
Assumptions: charges, core sizes, strength, spacing and exponents positive, all real.
"""
import argparse
import itertools
import math
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor
from types import SimpleNamespace

from mpmath import mp, mpf

import integrate_gausslet as one
import interact_gausslet
from integrate_gausslet import check, decode, encode, rounded, within
from product_gausslet import FEW_TERMS, Request, excess, upper

TYPES = {24: ('binary32', 'binary64', 53), 53: ('binary64', 'binary64', 53),
         113: ('binary128', 'binary128', 113), 256: ('mpfr', 'mpfr', 256)}
BYTES = {24: 4, 53: 8, 113: 16}
TERMS = 6  # of the request FEW_TERMS
BATCH = 50  # data sets for one process
WORKERS = 3  # processes at a time where there are many; CTest reserves as many processors
LARGEST = 2**10  # bytes of one allocation, texts only, on the way to the refusal of a length
# Every refusal of a length, and of the ranges that lengths follow from.
LENGTHS = ('One position for each', 'One name of a filter', 'of the line do not belong together',
           'Range of the amplitudes', 'Row of the metric', 'Invalid domain',
           'Sum without a weight', 'Range of the nodes', 'Invalid range of sites',
           'nuclei of an axis do not belong together', 'Centers and cores of a map do',
           'axes in another order', 'number of sets', 'Array of another size',
           'Pair factors of another size', 'Groups and nuclei', 'Norms of another number',
           'Dense matrix of another size')
RECORD, PAIR = 14, 28  # words of a record of one matrix, and of one pair factor
FIELDS = PARTS = ('step', 'nodes', 'halo', 'window', 'halved', 'largest', 'scale', 'alternation',
          'refinement', 'omitted', 'enlargement', 'amplitude', 'position', 'rounding')
PARTS += ('sharp_step', 'inner_alternation', 'outer_alternation', 'inner_refinement',
          'outer_refinement', 'comparison', 'asymmetry', 'before', 'uniform', 'local', 'compared',
          'unresolved', 'row', 'column')  # of a pair factor
COUNTS = ('nodes', 'halo', 'window', 'halved', 'uniform', 'local', 'compared', 'unresolved', 'row',
          'column')

# The conventions as the design states them, word by word.
TEXT = {
    'metric': 'The metric of the functions is the identity. The measured overlaps show the defect.',
    'interaction.rule':
        '(ii|kk) = V_ik = sum_q omega_q P^x P^y P^z / (w_i w_k), with P not divided by the '
        'weights. All other two-electron integrals are zero. The rule is meant for the operator '
        '1/2 sum_ik V_ik a+_is a+_kt a_kt a_is, summed over the spins s and t. Written with the '
        'site charges n it is 1/2 n.V n with the additional one-body term -1/2 sum_i V_ii n_i, '
        'without which it is wrong.',
    'conventions.order':
        'Function i = i_x + n_x (i_y + n_y i_z), all numbers from zero, x fastest. Matrices are '
        'column-major and complete. h = T + V without the nuclear repulsion.',
    'conventions.two_electron': "Chemists' order (ij|kl), with i and j on the first electron.",
    'conventions.energy': 'hartree',
    'conventions.length': 'bohr'}
DENSE = 'Dense matrix does not belong to the arrays'
UNPREPARED = 'The interaction was not prepared.'
STATES = 'present', 'not_prepared', 'refused'

# Nuclei, sites, charge, multiplicity, sets of arrays, number of groups.
CASES = {
    'atom': ([(2, ('0', '0', '0'))], ((-1, 1),)*3, 0, 1, 1, 1),
    'linear': ([(3, ('0', '0', '0')), (1, ('0', '0', '3.015'))], ((-1, 1), (-1, 1), (0, 2)),
               0, 3, 2, 1),
    'two': ([(3, ('0.1', '-0.15', '0.2')), (1, ('0.9', '0.7', '-1.1'))],
            ((-1, 1), (0, 1), (-1, 2)), 1, 2, 3, 2),
    'three': ([(3, ('0', '0.1', '-0.3')), (2, ('0.4', '0', '2.25')), (1, ('0', '-0.3', '-3.5'))],
              ((-1, 1), (0, 1), (11, 14)), -1, 2, 3, 3),
    # On x the projections differ by an eighth of the core of hydrogen, on y they are equal.
    'merged': ([(2, ('0', '0', '0')), (1, ('0.035', '0', '1.5'))], ((-1, 1), (-1, 1), (0, 1)),
               1, 1, 3, 2),
    # Four functions, for one fast test in every type.
    'short': ([(2, ('0', '0', '0')), (1, ('0', '0', '1.5'))], ((0, 0), (0, 1), (0, 1)), 0, 2, 3, 1)}
FULL = tuple(k for k in CASES if k != 'short')

# Requests at the ends of what production accepts: nuclei, sites or None for a margin, and what
# differs from the usual request. Each of them must be exported and read by the other process.
HALF = '0.5'
EXTREMES = {
    # The positions of the three sites are equal or nearly so in binary32.
    'far from the origin': ([(2, ('1048576',)*3)], ((-1, 1),)*3, {}),
    'farther': ([(2, ('2097152',)*3)], ((-1, 1),)*3, {}),
    'far in binary64': ([(2, ('8192',)*3)], ((-1, 1),)*3, {'bits': 30}),
    'far apart': ([(2, ('0', '0', '0')), (1, ('0', '0', '4096'))], ((-1, 1), (0, 0), (0, 2)),
                  {'sums': (HALF, '8192', '1000')}),
    'charges 118 and 1': ([(118, ('0', '0', '0')), (1, ('0', '0.5', '3'))],
                          ((0, 1), (0, 1), (-1, 1)), {'strength': HALF}),
    'one site for each axis': ([(1, ('0', '0', '0'))], ((0, 0),)*3, {}),
    'sites away from the nuclei': ([(3, ('0.1', '-0.7', '0.3'))], ((5, 5), (-7, -6), (30, 31)),
                                   {'sums': (HALF, '1000', '1000')}),
    # A quarter of the core size is 1/16 exactly: the first pair has one center, the other two.
    'tie': ([(1, ('0', '0', '0')), (1, ('0', '0', '0.0625'))], ((0, 1), (0, 0), (-1, 1)),
            {'strength': '0.25'}),
    'above the tie': ([(1, ('0', '0', '0')), (1, ('0', '0', '0.0625001'))],
                      ((0, 1), (0, 0), (-1, 1)), {'strength': '0.25'}),
    'both on sites': ([(3, ('0', '0', '-1')), (1, ('0', '0.02', '2'))], ((0, 1), (0, 1), (-1, 1)),
                      {'alignment': ('both',)*3}),
    'three on a line': ([(1, ('0', '0', '-2')), (8, ('0', '0', '0')), (1, ('0', '0', '2'))],
                        ((0, 1), (0, 1), (-1, 1)), {}),
    'negative zeros': ([(1, ('0', '0', '1')), (2, ('0', '1', '0')), (1, ('1', '0', '0'))],
                       ((0, 1),)*3, {}),
    'small strength': ([(2, ('0', '0', '0'))], ((-1, 1),)*3,
                       {'strength': '0.000244140625', 'core': '4096'}),
    'large strength': ([(2, ('0', '0', '0'))], ((-1, 1),)*3, {'strength': '3', 'core': HALF}),
    'small spacing': ([(1, ('0', '0', '0'))], ((-1, 1),)*3, {'spacing': HALF}),
    'large spacing': ([(1, ('0', '0', '0'))], ((-1, 1),)*3,
                      {'spacing': '2000', 'sums': (HALF, '100', '1000')}),
    'fewest terms': ([(1, ('0', '0', '0'))], ((-1, 1),)*3, {'sums': ('3', '3', '2')}),
    'low accuracy': ([(1, ('0', '0', '0'))], ((-1, 1),)*3, {'bits': 1}),
    'more sites and nodes': ([(1, ('0', '0', '0'))], ((-1, 1),)*3, {'bits': 10, 'more': (3, 5)}),
    'margin': ([(1, ('0', '0', '0'))], None, {'margin': '0.1'})}
# Longest range of the sum, 2^REACH bohr, with the last node 2^(10-REACH). In MPFR the labels of the
# nodes are then beyond the limit of the number of terms, 2^20.
REACH = {24: 30, 53: 450, 113: 4000, 256: 4000000}
LONG = 'long range of the sum'
EXTREMES[LONG] = ([(2, ('0', '0', '0'))], ((0, 0),)*3, {'bits': 8, 'more': (0, 0)})
# The cases of each type, and those of them for which G1 or the weights refuse the interaction.
FAR = {24: ('far in binary64',), 53: ('far from the origin', 'farther')}  # refused by the integrals
WIDE = ('charges 118 and 1', 'one site for each axis', 'tie', 'above the tie', 'negative zeros',
        'fewest terms', 'low accuracy', LONG)
RUN = {p: tuple(k for k in EXTREMES if k not in FAR[p]) if p in FAR else WIDE for p in TYPES}
RUN[256] = 'one site for each axis', 'tie', 'fewest terms', 'low accuracy', LONG
REFUSED = {24: ('small strength', 'low accuracy'),
           53: ('small strength', 'large spacing', 'low accuracy', LONG),
           113: ('charges 118 and 1', 'low accuracy', LONG), 256: ('low accuracy', LONG)}


class Data:
    """The members in their order, each a list of words."""

    def __init__(self, rows):
        self.names = [row[0] for row in rows]
        check(len(set(self.names)) == len(rows), 'a member twice')
        self.words = {}
        for name, count, *words in rows:
            check(int(count) == len(words), f'{name}: number of words')
            self.words[name] = words

    def copy(self):
        other = Data([])
        other.names, other.words = list(self.names), {k: list(v) for k, v in self.words.items()}
        return other

    def text(self):
        lines = [f'{name} {len(self.words[name])} {" ".join(self.words[name])}'
                 for name in self.names]
        return 'data\n'+'\n'.join(lines)+'\n'

    def __getitem__(self, name):
        return self.words[name]

    def numbers(self, name):
        return [decode(w) for w in self.words[name]]

    def ints(self, name):
        return [int(w) for w in self.words[name]]

    def lists(self, name):
        words = iter(self.ints(name))
        result = [[next(words) for _ in range(next(words))] for _ in range(next(words))]
        check(next(words, None) is None, f'{name}: words left')
        return result

    def sentence(self, name):
        return ' '.join(self.words[name])


def record(words):
    """The numbers of a record and its total, with the estimate of an element."""
    r = dict(zip(FIELDS, (int(w) if k in (1, 2, 3, 4) else decode(w)
                          for k, w in enumerate(words[:RECORD])), strict=True))
    r['total'] = max(r['alternation']**2, r['refinement'])+max(r['omitted'], r['enlargement']) + \
        r['amplitude']+r['position']+r['rounding']
    return r


class Arrays:
    """Matrices of one member as the checkers of parts A and B read them."""

    def __init__(self, data, name, size=RECORD):
        self.n, _ = data.ints(f'{name}.shape')
        values, words = data.numbers(f'{name}.values'), data[f'{name}.records']
        square = self.n**2
        self.records = [record(words[k:k+size]) for k in range(0, len(words), size)]
        self.values = [[values[k+j*self.n:k+(j+1)*self.n] for j in range(self.n)]
                       for k in range(0, len(values), square)]

    def error(self, k):
        return self.records[k]['total']*self.records[k]['scale']


class Reader:
    """An outside reader: plan, factors and interaction from the exported data alone."""

    def __init__(self, data):
        self.data, self.charges = data, data.ints('system.charges')
        self.exponents, self.weights = (data.numbers(f'sum.{k}') for k in ('exponents', 'weights'))
        self.terms = len(self.exponents)
        self.sets = [data.ints(f'axis{i}.set')[0] for i in range(3)]
        self.shape = [b-a+1 for a, b in (data.ints(f'axis{i}.sites') for i in range(3))]
        self.functions = math.prod(self.shape)
        self.groups, self.plan = data.lists('one_body.groups'), self
        self.projection = []
        for i in range(3):
            place = {a: k for k, nuclei in enumerate(data.lists(f'axis{i}.nuclei')) for a in nuclei}
            self.projection.append([place[a] for a in range(len(self.charges))])
        self.arrays = [{k: Arrays(data, f'set{s}.{k}') for k in ('overlap', 'kinetic', 'gaussian')}
                       for s in range(max(self.sets)+1)]
        self.present = data['interaction.present'] == ['1']
        if self.present:
            self.pairs = [Arrays(data, f'pair{s}', PAIR) for s in range(max(self.sets)+1)]

    def triple(self, i):
        nx, ny, _ = self.shape
        return i % nx, i//nx % ny, i//(nx*ny)

    # Factors, as product_gausslet.Factors

    def overlap(self, axis):
        return self.arrays[self.sets[axis]]['overlap']

    def kinetic(self, axis):
        return self.arrays[self.sets[axis]]['kinetic']

    def gaussian(self, axis, nucleus, term):
        x, k = self.arrays[self.sets[axis]]['gaussian'], \
            term+self.terms*self.projection[axis][nucleus]
        return x.values[k], x.error(k)

    # Interaction, as interact_gausslet.Interaction

    def axis_weights(self, axis):
        return self.data.numbers(f'set{self.sets[axis]}.weights')

    def weight_error(self, axis):
        r = record(self.data[f'set{self.sets[axis]}.weight_record'])
        return r['total']*r['scale']

    def pair(self, axis, term):
        x = self.pairs[self.sets[axis]]
        return x.values[term], x.error(term)

    def change(self):
        whole = mpf(1)
        for axis in range(3):
            whole /= 1-self.weight_error(axis)/min(self.axis_weights(axis))
        return whole**2-1

    def weight(self, i):
        if not hasattr(self, 'site_weights'):
            self.site_weights = [self.axis_weights(axis) for axis in range(3)]
        return mp.fprod(self.site_weights[axis][k] for axis, k in enumerate(self.triple(i)))


class Line:
    """The transferred numbers of a line file, rounded to p bits."""

    def __init__(self, words, p):
        take = iter(words)

        def dyadics(count=None):
            return [decode(next(take)) for _ in range(int(next(take)) if count is None else count)]
        self.spacing, = dyadics(1)
        self.width = [next(take), next(take)]
        self.stages = [next(take)]
        self.domain = [next(take), next(take)]
        self.budgets = dyadics(6)
        self.weighted = dyadics()
        self.fine_width, _ = [next(take), next(take)], next(take)
        self.cutoff = int(next(take))
        lower, upper_ends = dyadics(), dyadics()
        self.fine = list(zip(lower, upper_ends, strict=True))
        dyadics(2)
        self.first = int(next(take))
        self.taps = [rounded(v, p) for v in dyadics(1-2*self.first)]
        check(next(take, None) is None, 'line file')


class Export(interact_gausslet.Checks):
    """All checks of one precision."""

    def __init__(self, probe, p, line):
        product = interact_gausslet.product.Product
        product.__init__(self, probe, p, line)
        self.array, self.record, self.work = TYPES[p]
        self.parsed = Line(self.words, self.work)
        self.made = {}

    def count(self, label):
        self.made[label] = self.made.get(label, 0)+1

    def finish(self, expected):
        """The numbers of comparisons are those of the plan of the group."""
        check(expected and all(expected.values()) and self.made == expected,
              f'comparisons {self.made}, planned {expected}')
        print('  comparisons:', ', '.join(f'{k} {v}' for k, v in expected.items()))
        self.made = {}

    # Exchange with the two processes -------------------------------------------

    def answers(self, mode, text):
        done = subprocess.run([self.probe, str(self.p), mode], input=text, text=True,
                              stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        check(done.returncode == 0,
              f'probe {mode}, status {done.returncode}: {done.stderr[-2000:]}')
        blocks, rows = [], []
        for line in done.stdout.splitlines():
            row = line.split()
            if row[0] in ('end', 'error', 'kept') or (len(row) == 2 and row[1] == '0' and
                                                      not rows and '.' not in row[0]):
                blocks.append((row, rows))
                rows = []
            else:
                rows.append(row)
        check(not rows, 'output of the probe ends early')
        return blocks

    def make(self, commands):
        blocks = self.answers('make', self.text+'\n'+'\n'.join(
            ' '.join(map(str, c)) for c in commands)+'\n')
        check(len(blocks) == len(commands), f'answers of the probe: {blocks[-1][0]}')
        return blocks

    def good(self, commands):
        blocks = self.make(commands)
        for command, (row, _) in zip(commands, blocks):
            check(row[0] in ('end', 'kept', command[0]), f'{command[0]}: {" ".join(row)[:300]}')
        return blocks

    def read(self, all_data):
        """Answers of a process that sees the data only."""
        blocks = self.answers('read', ''.join(d.text() for d in all_data))
        check(len(blocks) == len(all_data), 'answers of the reading process')
        return blocks

    # Requests -------------------------------------------------------------------

    def request(self, name, real=False):
        nuclei, sites, charge, multiplicity, *_ = CASES[name]
        alignment = ('both',)*3 if name in ('atom', 'linear') else ('first',)*3
        request = Request(self.p, nuclei, sites=sites, alignment=alignment, sums=FEW_TERMS,
                          more=(2 if real else 0, 0))  # sites, for the broad pair factors
        # The first member of the text is the name of the command.
        return request, ['plan', charge, multiplicity, *request.words()[1:]]

    def commands(self, name, state, dense, seed, real=False):
        _, plan = self.request(name, real)
        if real:
            fill = [['prepare']]
        else:
            fill = [['declare', seed, int(state == 'present')]]
        if state == 'refused':
            fill += [['spoil'], ['interact']]
        elif real and state == 'present':
            fill += [['interact']]
        return [plan, *fill, ['sources'], ['export', int(dense)], ['results']]

    # Members and values -----------------------------------------------------------

    def members(self, name, state, dense, given=False):
        """Name and number of words of every member, from the design and the request alone."""
        nuclei, sites, *_, sets, groups = CASES[name]
        a, line, n = len(nuclei), self.parsed, [y-x+1 for x, y in sites]
        present = state == 'present'
        text = {**TEXT, 'interaction.reason': UNPREPARED if state == 'not_prepared' else ''}
        result = [('system.charges', a), ('system.positions', 3*a), ('system.charge', 1),
                  ('system.electrons', 3), ('system.repulsion', 1),
                  ('line.bank', 1), ('line.spacing', 2), ('line.width', 2), ('line.stages', 1),
                  ('line.first', 1), ('line.taps', len(line.taps)),
                  ('line.storage', len(line.taps)), ('line.preparation', 1),
                  ('line.weighted', len(line.weighted)), ('line.fine.width', 2),
                  ('line.fine.values', line.cutoff), ('line.fine.radii', line.cutoff),
                  ('line.fine.tail', 1), ('line.metric.values', None),
                  ('line.metric.radii', None), ('line.metric.bounds', 4), ('line.budgets', 6),
                  ('line.domain', 2)]
        distinct = [len({x[i] for _, x in nuclei}) for i in range(3)]
        centers = [1 if name == 'merged' and i == 0 else k for i, k in enumerate(distinct)]
        for i in range(3):
            result += [(f'axis{i}.centers', centers[i]), (f'axis{i}.cores', centers[i]),
                       (f'axis{i}.has_strength', 1), (f'axis{i}.strength', 1),
                       (f'axis{i}.spacing', 1), (f'axis{i}.offset', 1), (f'axis{i}.sites', 2),
                       (f'axis{i}.projections', distinct[i]),
                       (f'axis{i}.nuclei', 1+distinct[i]+a), (f'axis{i}.set', 1)]
        result.append(('sets', 1))
        first = {1: (0,), 2: (0, 2), 3: (0, 1, 2)}[sets]  # axes that own a set

        def arrays(label, size, count, words):
            return [(f'{label}.shape', 2), (f'{label}.values', count*size**2),
                    (f'{label}.records', count*words)]
        for k, i in enumerate(first):
            result += [(f'set{k}.positions', 2*n[i]), (f'set{k}.weights', n[i]),
                       (f'set{k}.weight_record', RECORD),
                       *arrays(f'set{k}.overlap', n[i], 1, RECORD),
                       *arrays(f'set{k}.kinetic', n[i], 1, RECORD),
                       *arrays(f'set{k}.gaussian', n[i], TERMS*distinct[i], RECORD)]
        result += [('metric', len(TEXT['metric'].split())), ('sum.has_request', 1),
                   ('sum.request', 3), ('sum.exponents', TERMS), ('sum.weights', TERMS),
                   ('sum.step', 1), ('sum.nodes', 2), ('sum.node', 1), ('sum.bounds', 4),
                   ('one_body.charged_axis', 1), ('one_body.groups', 1+groups+a),
                   ('interaction.status', 1),
                   ('interaction.reason', None if state == 'refused' else
                    len(text['interaction.reason'].split())), ('interaction.present', 1)]
        if present:
            result += [('interaction.rule', len(TEXT['interaction.rule'].split())),
                       ('interaction.sets', 1)]
            for k, i in enumerate(first):
                result += arrays(f'pair{k}', n[i], TERMS, PAIR)
        result += [(f'conventions.{k}', len(TEXT[f'conventions.{k}'].split()))
                   for k in ('order', 'two_electron', 'energy', 'length')]
        result += [('conventions.array_type', 1), ('conventions.record_type', 1),
                   ('conventions.precisions', 2), ('errors.kinetic', 1), ('errors.metric', 1),
                   ('errors.attraction', 1), ('errors.has_sum', 1), ('errors.sum', 5),
                   ('errors.has_interaction', 1)]
        if present:
            result += [('errors.weights', 3), ('errors.p', 3*TERMS), ('errors.error', 3*TERMS)]
        square = math.prod(n)**2
        result.append(('dense.has_one_body', 1))
        if dense:
            result.append(('dense.one_body', square))
        result.append(('dense.has_interaction', 1))
        if dense and present:
            result.append(('dense.interaction', square))
        return result

    def compare_members(self, label, name, state, dense, data):
        expected = self.members(name, state, dense)
        check(data.names == [k for k, _ in expected],
              f'{label}: members {sorted(set(data.names) ^ {k for k, _ in expected})}')
        for member, count in expected:
            check(count is None or len(data[member]) == count,
                  f'{label}: {member} has {len(data[member])} words, not {count}')
            self.count('members')
        for flag, wanted in (('interaction.present', state == 'present'), ('sum.has_request', True),
                             ('errors.has_sum', True), ('dense.has_one_body', dense),
                             ('errors.has_interaction', state == 'present'),
                             ('dense.has_interaction', dense and state == 'present')):
            check(data[flag] == [str(int(wanted))], f'{label}: {flag}')

    def compare_sources(self, label, data, sources, state):
        """The arrays and numbers against the original objects, read by their own accessors."""
        rows = {row[0]: row[2:] for row in sources}
        for i in range(3):  # there the projection of each nucleus, here the nuclei of each
            place = list(map(int, rows.pop(f'axis{i}.projection')))
            check(data.lists(f'axis{i}.nuclei') == [
                [a for a, k in enumerate(place) if k == m] for m in range(max(place)+1)],
                  f'{label}: axis{i}.nuclei')
        for name, words in rows.items():
            check(name in data.words, f'{label}: {name} is missing')
            check(data[name] == words, f'{label}: {name} differs from the original')
        wanted = [k for k in data.names if re.match(r'(line\.(?!bank)|axis|set\d|sum\.|pair\d|'
                                                    r'one_body)', k) and not k.endswith('.nuclei')]
        check(set(rows) == set(wanted), f'{label}: members without an original '
              f'{sorted(set(rows) ^ set(wanted))}')
        self.count('originals')

    def compare_values(self, label, name, state, data):
        """What the request, the line file and the design say about the values."""
        nuclei, sites, charge, multiplicity, sets, groups = CASES[name]
        request, _ = self.request(name)
        a, eps, unit = len(nuclei), self.eps, mpf(2)**-self.work

        def same(member, value):
            check(data[member] == value, f'{label}: {member} is {data[member][:9]}, not {value[:9]}')
        same('system.charges', [str(z) for z, _ in nuclei])
        same('system.positions', [encode(v) for _, x in request.nuclei for v in x])
        same('system.charge', [str(charge)])
        electrons = sum(z for z, _ in nuclei)-charge
        same('system.electrons', [str(v) for v in (electrons, (electrons+multiplicity-1)//2,
                                                   (electrons-multiplicity+1)//2)])
        repulsion = mp.fsum(z*y/mp.sqrt(mp.fsum((s-t)**2 for s, t in zip(u, v)))
                            for (z, u), (y, v) in itertools.combinations(request.nuclei, 2))
        found, = data.numbers('system.repulsion')
        check(abs(found-repulsion) <= 8*a*a*eps*repulsion, f'{label}: repulsion')
        line = self.parsed
        same('line.bank', ['W652'])
        same('line.spacing', [encode(line.spacing), '0p0'])
        for member, value in (('width', line.width), ('fine.width', line.fine_width),
                              ('stages', line.stages), ('first', [str(line.first)]),
                              ('taps', list(map(encode, line.taps))), ('domain', line.domain),
                              ('budgets', list(map(encode, line.budgets)))):
            same(f'line.{member}', value)
        for found, value in zip(data.numbers('line.weighted'), line.weighted, strict=True):
            check(value <= found <= value*(1+16*unit), f'{label}: line.weighted')
        for x, r, (low, high) in zip(data.numbers('line.fine.values'),
                                     data.numbers('line.fine.radii'), line.fine, strict=True):
            check(x-r <= low <= high <= x+r and r <= (high-low)+8*unit*high,
                  f'{label}: line.fine.values')
        metric = data.numbers('line.metric.values')
        check(len(metric) == len(data['line.metric.radii']) > 1 and
              abs(metric[0]-1)+mp.fsum(map(abs, metric[1:])) < mpf(2)**-10,
              f'{label}: line.metric.values')
        owner = []
        for i in range(3):
            distinct = list(dict.fromkeys(encode(x[i]) for _, x in request.nuclei))
            same(f'axis{i}.projections', distinct)
            check(data.lists(f'axis{i}.nuclei') == [
                [k for k, (_, x) in enumerate(request.nuclei) if encode(x[i]) == v]
                for v in distinct], f'{label}: axis{i}.nuclei')
            same(f'axis{i}.sites', list(map(str, sites[i])))
            same(f'axis{i}.spacing', [encode(request.spacing)])
            key = [data[f'axis{i}.{k}'] for k in ('centers', 'cores', 'strength', 'offset',
                                                  'sites', 'projections')]
            owner.append(key)
            position = data.numbers(f'set{data.ints(f"axis{i}.set")[0]}.positions')
            mapping = one.Map(self.p, *(data.numbers(f'axis{i}.{k}') for k in ('centers', 'cores')),
                              data.numbers(f'axis{i}.strength')[0],
                              request.spacing, data.numbers(f'axis{i}.offset')[0])
            for k, j in enumerate(range(sites[i][0], sites[i][1]+1)):
                x, radius = position[2*k:2*k+2]
                check(abs(mapping.u(x)-j) <= (radius+4*eps*abs(x))*mapping.density(x, 40),
                      f'{label}: position of site {j} on axis {i}')
        numbers = []
        for i, key in enumerate(owner):
            first = owner.index(key)
            numbers.append(numbers[first] if first < i else max(numbers, default=-1)+1)
        check([data.ints(f'axis{i}.set')[0] for i in range(3)] == numbers and
              data.ints('sets')[0] == sets == max(numbers)+1, f'{label}: sets')
        self.compare_groups(label, data, a, groups)
        same('sum.request', list(map(encode, request.sums)))
        node, = data.numbers('sum.node')
        alias, merged, rounding, _ = data.numbers('sum.bounds')
        first, last = data.ints('sum.nodes')
        step, = data.numbers('sum.step')
        check(abs(node/mp.exp(last*step)-1) <= 64*eps and
              data.numbers('sum.request')[2] <= node and last-first+2 == TERMS,
              f'{label}: nodes of the sum')
        bounds = alias, merged, mp.pi/node**2, data.numbers('sum.weights')[0], rounding
        for k, (value, own) in enumerate(zip(data.numbers('errors.sum'), bounds, strict=True)):
            check(value == own if k != 2 else abs(value/own-1) <= 8*unit, f'{label}: errors.sum')
        for member, text in TEXT.items():
            if member in data.words:
                check(data.sentence(member) == text, f'{label}: {member}')
        same('conventions.array_type', [self.array])
        same('conventions.record_type', [self.record])
        same('conventions.precisions', [str(self.p), str(self.work)])
        same('interaction.status', [str(STATES.index(state))])
        reason = data.sentence('interaction.reason')
        if state == 'refused':
            # The weight of the first site of the last set is zero; the first axis is named.
            axis, first = {1: ('x', sites[0]), 2: ('z', sites[2]), 3: ('z', sites[2])}[sets]
            check(reason.startswith(f'Axis {axis}: Weight of site {first[0]} is not safe to '
                                    f'divide by'), f'{label}: reason "{reason}"')
        else:
            check(reason == (UNPREPARED if state == 'not_prepared' else ''), f'{label}: reason')
        self.count('values')

    def complete(self, label, rows, state, functions, nuclei):
        """The list of the results with the length of each, from the plan of the case."""
        n = functions
        wanted = {'sizes': 9, 'plan': 4*nuclei+7, 'input': n, 'one_body': n, 'kinetic': n,
                  'one_body_rounding': n, 'one_body_errors': 4, 'one_body_matrix': n*n,
                  'attraction_matrix': n*n, 'inverse': n}
        wanted |= {'interaction': n, 'interaction_rounding': n, 'interaction_errors': 2,
                   'interaction_matrix': n*n} if state == 'present' else {'refused': 1}
        check(n > 0 and [(row[0], int(row[1]), len(row)-2) for row in rows] ==
              [(k, v, v) for k, v in wanted.items()], f'{label}: list of the results')
        for name, own in (('input', [encode(mpf((37*i+11) % 64-31)/64) for i in range(n)]),
                          ('refused', ['invalid_input'])):
            check(name not in wanted or next(row[2:] for row in rows if row[0] == name) == own,
                  f'{label}: {name}')
        return len(wanted)

    def functions(self, name):
        return math.prod(b-a+1 for a, b in CASES[name][1])

    def compare_groups(self, label, data, a, groups):
        """Fewest groups; z before y before x."""
        best = None
        for third in (2, 1, 0):
            others = [data.lists(f'axis{i}.nuclei') for i in range(3) if i != third]
            place = [{n: k for k, x in enumerate(o) for n in x} for o in others]
            found = {}
            for n in range(a):
                found.setdefault(tuple(p[n] for p in place), []).append(n)
            if best is None or len(found) < len(best[1]):
                best = third, list(found.values())
        check((data.ints('one_body.charged_axis')[0], data.lists('one_body.groups')) == best and
              len(best[1]) == groups, f'{label}: groups')

    # The outside reader -----------------------------------------------------------

    def compare_meaning(self, label, data, results, state, dense):
        """Operators, fields and norms by own loops over the exported arrays."""
        reader = Reader(data)
        found = {row[0]: row[2:] for row in results}
        numbers = {k: [decode(w) for w in v] for k, v in found.items() if k != 'refused'
                   and k != 'sizes'}
        n, eps = reader.functions, self.eps
        self.compare_sizes(label, reader, list(map(int, found['sizes'])))
        self.fields(label, reader, reader, reader.charges, numbers['one_body_errors'])
        for k, name in enumerate(('kinetic', 'metric', 'attraction')):
            check(data[f'errors.{name}'] == [found['one_body_errors'][k]],
                  f'{label}: errors.{name}')
        for part in ('one_body', 'interaction'):
            if f'dense.{part}' in data.words:
                check(data[f'dense.{part}'] == found[f'{part}_matrix'], f'{label}: dense.{part}')
        # Elements with the errors of the arrays taken as zero: arithmetic only.
        place = [reader.triple(i) for i in range(n)]
        count = (reader.terms*len(reader.charges)+8)*eps
        three = [(z*w, [reader.gaussian(i, a, q)[0] for i in range(3)])
                 for q, w in enumerate(reader.weights) for a, z in enumerate(reader.charges)]
        dense_h, dense_v = numbers['one_body_matrix'], numbers['attraction_matrix']
        for i, j in upper(n):
            a, b = place[i], place[j]
            terms = [-w*m[0][b[0]][a[0]]*m[1][b[1]][a[1]]*m[2][b[2]][a[2]] for w, m in three]
            value, size = mp.fsum(terms), mp.fsum(map(abs, terms))
            for v in (dense_v[i+n*j], dense_v[j+n*i]):
                within('attraction from the arrays', v-value, count/(1-count)*size)
            for k in range(3):
                if all(a[m] == b[m] for m in range(3) if m != k):
                    t = reader.kinetic(k).values[0][b[k]][a[k]]
                    value, size = value+t, size+abs(t)
            for v in (dense_h[i+n*j], dense_h[j+n*i]):
                within('one-body matrix from the arrays', v-value, count/(1-count)*size)
        u = numbers['input']
        high = mpf(2)**(20-mp.prec)
        exact = self.exact(reader, reader, reader.charges, u)
        for v, w, b in zip(numbers['one_body'], exact, numbers['one_body_rounding'], strict=True):
            within('one-body action from the arrays', v-w, b+high*abs(w))
        self.count('one-body')
        if state != 'present':
            check(found['refused'] == ['invalid_input'], f'{label}: interaction without factors')
            return
        # The class below of part B asks for the weights by the axis.
        pairs = SimpleNamespace(plan=reader, pair=reader.pair, weight=reader.weight,
                                change=reader.change)
        exact = self.multiplied(pairs, u)
        for v, w, b in zip(numbers['interaction'], exact, numbers['interaction_rounding'],
                           strict=True):
            within('interaction from the arrays', v-w, b+high*abs(w))
        count = (reader.terms+8)*eps
        three = [(w, [reader.pair(i, q)[0] for i in range(3)])
                 for q, w in enumerate(reader.weights)]
        matrix = numbers['interaction_matrix']
        for i, j in upper(n):
            a, b = place[i], place[j]
            terms = [w*m[0][b[0]][a[0]]*m[1][b[1]][a[1]]*m[2][b[2]][a[2]] for w, m in three]
            scale = reader.weight(i)*reader.weight(j)
            value, size = mp.fsum(terms)/scale, mp.fsum(map(abs, terms))/scale
            for v in (matrix[i+n*j], matrix[j+n*i]):
                within('interaction matrix from the arrays', v-value, count/(1-count)*size)
        other = [mpf((23*i+5) % 64+1)/32 for i in range(n)]
        interact_gausslet.Checks.fields(self, label, pairs, reader, u, other,
                                        numbers['interaction_errors'])
        self.norms_of(label, data, reader)
        self.count('interaction')

    def fields(self, *args):
        """Those of the one-body operator; the ones of part B are called by their class."""
        interact_gausslet.product.Product.fields(self, *args)

    def norms_of(self, label, data, reader):
        """rho, p_q and epsilon_q of GPB-EQ-107 with GPB-EQ-102."""
        unit = mpf(2)**(8-self.work)
        for i, value in enumerate(data.numbers('errors.weights')):
            own = reader.weight_error(i)/min(reader.axis_weights(i))
            check(abs(value/own-1) <= unit, f'{label}: errors.weights')
        p, error = (data.numbers(f'errors.{k}') for k in ('p', 'error'))
        for q, zeta in enumerate(reader.exponents):
            for i, n in enumerate(reader.shape):
                m, e = reader.pair(i, q)
                norm = min(mp.sqrt(mp.pi/zeta)*(1+self.defect(reader.overlap(i))),
                           max(mp.fsum(m[k][k] for k in range(n)), 0)+n*e)+n*e
                check(abs(error[3*q+i]/(n*e)-1) <= unit, f'{label}: errors.error')
                check(abs(p[3*q+i]/norm-1) <= unit, f'{label}: errors.p')

    def compare_sizes(self, label, reader, found):
        nx, ny, nz = reader.shape
        n, terms, nuclei = nx*ny*nz, reader.terms, len(reader.charges)
        number = found[3]//(2*n)
        check(number == BYTES.get(self.p, number) and number*8 >= self.p, f'{label}: bytes')
        owners = {s: i for i, s in reversed(list(enumerate(reader.sets)))}
        square = {s: reader.shape[i]**2 for s, i in owners.items()}
        distinct = {s: max(reader.projection[i])+1 for s, i in owners.items()}
        grouped = sum(len(g) > 1 for g in reader.groups)
        side = reader.shape[reader.data.ints('one_body.charged_axis')[0]]
        check(found == [n, number*sum((terms*distinct[s]+2)*square[s] for s in owners),
                        number*grouped*terms*side**2, number*2*n, number*n*n,
                        (terms*len(reader.groups)+1)*n*(nx+ny+nz),
                        number*terms*sum(square.values()), terms*n*(nx+ny+nz),
                        2*(nx+ny)+(terms*len(reader.groups)+1)*nz+nuclei+2],
              f'{label}: sizes {found}')

    # Groups of tests ----------------------------------------------------------------

    def rebuilt(self, cases, real=False):
        """Data of each case, checked, then read by the other process."""
        everything, originals, labels, planned = [], [], [], 0
        commands = [c for k, (name, state, dense) in enumerate(cases)
                    for c in self.commands(name, state, dense, 7+k, real)]
        blocks = iter(self.good(commands))
        for name, state, dense in cases:
            label = f'{name}, {state}'
            block = next(blocks)
            while block[0][0] != 'end':
                block = next(blocks)
            sources = block[1]
            data, results = Data(next(blocks)[1]), next(blocks)[1]
            self.compare_members(label, name, state, dense, data)
            planned += len(self.members(name, state, dense))
            self.compare_sources(label, data, sources, state)
            self.compare_values(label, name, state, data)
            self.compare_meaning(label, data, results, state, dense)
            everything.append(data)
            originals.append(results)
            labels.append(label)
        for label, (name, state, _), own, data, (end, rows) in zip(
                labels, cases, originals, everything, self.read(everything), strict=True):
            check(end[0] == 'end', f'{label}: not rebuilt: {" ".join(end)[:300]}')
            size = self.functions(name), len(CASES[name][0])
            self.complete(f'{label}, original', own, state, *size)
            self.complete(f'{label}, rebuilt', rows, state, *size)
            x = data['system.positions']
            check(next(row[2:] for row in rows if row[0] == 'plan') == [
                w for a, z in enumerate(data.ints('system.charges'))
                for w in (encode(mpf(z)), *x[3*a:3*a+3])]+data['sum.request']+data['sum.step'] +
                data['sum.node']+data['sum.bounds'][:2], f'{label}: rebuilt plan')
            for a, b in zip(rows, own, strict=True):
                check(a == b, f'{label}: {a[0]} of the rebuilt factors differs')
                self.count('rebuilt')
        present = sum(state == 'present' for _, state, _ in cases)
        self.finish({'members': planned, 'originals': len(cases), 'values': len(cases),
                     'one-body': len(cases), 'interaction': present,
                     'rebuilt': len(cases)*11+3*present})
        print(f'  {len(cases)} data sets rebuilt in a process without a line')
        return everything

    def rebuild(self):
        """Declared arrays, all numbers different."""
        check(len(FULL) == 5 and len(STATES) == 3, 'cases of the plan')
        self.rebuilt([(name, state, (k+m) % 2 == 0) for k, name in enumerate(FULL)
                      for m, state in enumerate(STATES)])

    def short(self):
        """The same for four functions, a default test in every type."""
        self.rebuilt([('short', 'present', True), ('short', 'not_prepared', False)])

    def extremes(self):
        """Integrals of production for requests at the ends of the accepted ones."""
        names = RUN[self.p]
        jobs, sizes = [], {}
        for name in names:
            nuclei, sites, options = EXTREMES[name]
            options = {'more': (2, 0), **options}
            if name == LONG:
                options['sums'] = HALF, f'1p{REACH[self.p]}', f'1p{10-REACH[self.p]}'
            request = Request(self.p, nuclei, sites=sites, **{'sums': FEW_TERMS, **options})
            electrons = sum(z for z, _ in nuclei)
            jobs.append([['signed-plan' if name == 'negative zeros' else 'plan', 0,
                          1+electrons % 2, *request.words()[1:]],
                         ['prepare'], ['interact'], ['export', 1], ['results']])
        with ThreadPoolExecutor(WORKERS) as pool:  # each waits for a process of its own
            blocks = [b for job in pool.map(self.good, jobs) for b in job]
        everything, originals, states = [], [], []
        for k, name in enumerate(names):
            data, results = Data(blocks[5*k+3][1]), blocks[5*k+4][1]
            state = STATES[data.ints('interaction.status')[0]]
            sizes[name] = math.prod(b-a+1 for a, b in (data.ints(f'axis{i}.sites')
                                                       for i in range(3)))
            sites = EXTREMES[name][1]
            check(sizes[name] == (math.prod(b-a+1 for a, b in sites) if sites else 27),
                  f'{name}: {sizes[name]} functions')
            self.complete(name, results, state, sizes[name], len(EXTREMES[name][0]))
            everything.append(data)
            originals.append(results)
            states.append(state)
        for name, own, state, (end, rows) in zip(names, originals, states, self.read(everything),
                                                 strict=True):
            check(end[0] == 'end', f'{name}: not rebuilt: {" ".join(end)[:300]}')
            check(rows == own, f'{name}: another result')
            self.count(state)
        by = dict(zip(names, everything))
        # What makes the cases extreme.
        equal = [len(set(x['set0.positions'][::2])) for x in
                 (by.get('far from the origin'), by.get('farther')) if x]
        check(equal == ([2, 1] if self.p == 24 else []),
              f'distinct positions far away: {equal}')
        check([len(by[k]['axis2.centers']) for k in ('tie', 'above the tie') if k in by] ==
              [1, 2][:2 if self.p < 256 else 1], 'centers at the tie')
        check(self.p == 256 or '-0p0' in by['negative zeros']['axis0.projections'],
              'no negative zero')
        check(len(by['fewest terms']['sum.weights']) == 3, 'not the fewest terms')
        check((by[LONG].ints('sum.nodes')[1] < -2**20) == (self.p == 256), 'labels of the nodes')
        refused = REFUSED[self.p]
        check([n for n, state in zip(names, states) if state != 'present'] == list(refused),
              f'interaction refused: {[n for n, s in zip(names, states) if s != "present"]}')
        self.finish({k: v for k, v in (('present', len(names)-len(refused)),
                                       ('refused', len(refused))) if v})
        print(f'  extremes: {len(names)} requests of production')

    def real(self):
        """Integrals of production, with a refusal by a weight that was set to zero."""
        names = ('atom',) if self.p > 53 else ('atom', 'linear', 'two')
        atom, *_ = self.rebuilt([(name, 'present', True) for name in names] +
                                [('atom', 'not_prepared', False), ('atom', 'refused', False)], True)
        # Terms of production without rule V within the halo: the record has no window then.
        words, damaged = atom['pair0.records'], []
        for k in range(0, len(words), PAIR):
            if words[k+3] == words[k+23] == words[k+24] == '0':
                damaged.append(atom.copy())
                damaged[-1].words['pair0.records'][k+25] = '9'*17
        check(damaged, 'no term without a window')
        for end, _ in self.read(damaged):
            check('Counts of a pair record' in ' '.join(end), f'hidden peaks: {" ".join(end)[:300]}')
            self.count('without a window')
        self.finish({'without a window': len(damaged)})

    def objects(self):
        """Sources gone or overwritten, copies, moves, assignments."""
        commands = []
        for name, interaction in (('linear', 1), ('two', 1), ('atom', 0)):
            commands += [self.request(name)[1], ['declare', 3, interaction], ['kept']]
        for row, _ in self.good(commands)[2::3]:
            check(row == ['kept', '11', *['1']*11], f'data or factors changed: {row}')
            self.count('objects')
        self.finish({'objects': 3})
        print('  objects: data and rebuilt factors own all their numbers')

    # Refusals ------------------------------------------------------------------------

    def exports(self):
        """Requests of an export that are refused; the factors stay usable."""
        plan = self.request('two')[1]
        bad, use = 'invalid_input', ['results']
        cases = [('no-bank', bad, 'One name of a filter'), ('more-banks', bad, 'One name of a'),
                 ('empty-bank', bad, 'Filter without a name'),
                 ('refusal', bad, 'Refusal of an interaction that is there'),
                 ('dense', 'unsupported', 'Dense matrix above'),
                 ('rebuilt', bad, 'have no line'), ('added', bad, 'an interaction already'),
                 ('molecule', bad, 'another molecule'), ('charges', bad, 'another molecule'),
                 ('less', bad, 'another molecule'),
                 ('contradiction', bad, 'data: Record of an integral with another largest')]
        commands = [plan, ['declare', 5, 1], use]
        for kind, *_ in cases:
            commands += [['misuse', kind], use]
        commands += [['declare', 5, 0], ['misuse', 'added'], ['misuse', 'dense']]
        blocks = self.make(commands)
        check(blocks[2][0][0] == 'end', 'results before the requests')
        self.complete('two', blocks[2][1], 'present', self.functions('two'), 2)
        for k, (kind, error, reason) in enumerate(cases):
            row = blocks[3+2*k][0]
            check(row[:3] == ['error', '0', error] and reason in ' '.join(row),
                  f'export, {kind}: {" ".join(row)[:300]}')
            check(('Hamiltonian data:' in ' '.join(row)) == (kind == 'contradiction'),
                  f'export, {kind}: refused by another check')
            check(blocks[4+2*k] == blocks[2], f'factors changed by {kind}')
            self.count('exports')
        for block, reason in zip(blocks[-2:], ('have no line', 'Dense matrix above')):
            check(reason in ' '.join(block[0]), f'export: {" ".join(block[0])[:300]}')
            self.count('exports')
        self.finish({'exports': 13})

    def refusals(self):
        """Every member dropped, not finite, or changed, and pairs of members exchanged."""
        mp.prec = max(mp.prec, 2*self.p+200)
        sets = {'two': ('two', 'present', False), 'dense': ('two', 'present', True),
                'linear': ('linear', 'refused', False), 'atom': ('atom', 'not_prepared', False),
                'merged': ('merged', 'not_prepared', False), 'three': ('three', 'present', False)}
        blocks = [b for b in self.good([c for k, x in enumerate(sets.values())
                                        for c in self.commands(*x, 11+k)]) if b[0][0] == 'end']
        data = {name: Data(blocks[3*k+1][1]) for k, name in enumerate(sets)}
        own = {name: blocks[3*k+2][1] for k, name in enumerate(sets)}
        for name, (case, state, _) in sets.items():
            self.complete(name, own[name], state, self.functions(case), len(CASES[case][0]))
        damages = Damages(data, self.p).all()
        with ThreadPoolExecutor(WORKERS) as pool:  # each waits for a process of its own
            rows = [row for part in pool.map(self.read, [
                [d for _, _, d, _ in damages[k:k+BATCH]] for k in range(0, len(damages), BATCH)])
                for row in part]
        unsized, reasons, touched = 0, set(), {name: set() for name in data}
        for (label, name, damaged, wanted), (end, found) in zip(damages, rows, strict=True):
            line = ' '.join(end)
            touched[name] |= {k for k in data[name].names if damaged.words.get(k) !=
                              data[name].words[k]}
            if wanted in ('same', 'changed'):
                check(end[0] == 'end', f'{label}: refused: {line[:300]}')
                check((found == own[name]) == (wanted == 'same'), f'{label}: results not {wanted}')
            else:
                check(end[0] == 'error', f'{label}: accepted, expected "{wanted}"')
                check(end[2] == 'invalid_input' and 'Hamiltonian data: ' in line and wanted in line,
                      f'{label}: expected "{wanted}": {line[:300]}')
                reasons |= {k for k in LENGTHS if k in line}
                if end[3] != 'uncounted' and any(k in line for k in LENGTHS):
                    check(int(end[3]) <= LARGEST,
                          f'{label}: {end[3]} bytes allocated before the refusal')
                    unsized += 1
            self.count('damages')
        # Every member of the design, each at least once.
        members = {k for k, _ in self.members('two', 'present', True)}
        found = touched['two'] | touched['dense']
        check(found == members, f'members never damaged: {sorted(members-found)}')
        check(reasons == set(LENGTHS), f'lengths never refused: {set(LENGTHS)-reasons}')
        self.finish({'damages': Damages.PLANNED})
        check(unsized in (0, Damages.UNSIZED), f'{unsized} refusals of a length')
        print(f'  refusals: {len(damages)} damaged data sets, all {len(members)} members')


class Damages:
    """Changed data with the outcome that the design demands: a part of the reason, `changed`
    results, or the `same` ones for what only names the functions."""

    PLANNED = 1168  # of the plan
    UNSIZED = 174  # of these refused for a length, where allocations are counted

    def __init__(self, data, p):
        self.data, self.p, self.list, self.work = data, p, [], TYPES[p][2]
        steps = self.data['two']['set0.weight_record']
        self.steps = 8 if p == 24 else 12 if p == 53 else 24  # of the declared records
        self.goal = mpf(2)**{8: -1, 12: -17, 24: -49}[self.steps]
        check(decode(steps[0]) == rounded(mpf(1)/(self.steps*(1+int(steps[4]))), self.work),
              'steps of the declared records')

    def add(self, label, wanted, change, name='two'):
        copy = self.data[name].copy()
        change(copy)
        check(copy.words != self.data[name].words or copy.names != self.data[name].names,
              f'{label}: nothing damaged')
        self.list.append((label, name, copy, wanted))

    def put(self, member, place, word, wanted, name='two', label=None):
        def change(d):
            d.words[member][place] = word(d.words[member][place]) if callable(word) else word
        self.add(label or f'{member}[{place}] {name}', wanted, change, name)

    def all(self):
        self.scalars()
        self.line()
        self.axes()
        self.arrays()
        self.derived()
        self.states()
        self.exchanged()
        self.claims()
        self.records()
        self.related()
        return self.list

    def larger(self, word, part=mpf(2)**-10):
        """A little more, or less, still a number of the type."""
        return encode(rounded(decode(word)*(1+part), self.p)) if '1' in word.split('p')[0] \
            else '1p-3'

    def larger_work(self, word):
        """The same for a number of the records."""
        return encode(rounded(decode(word)*(1+mpf(2)**-10), self.work)) \
            if '1' in word.split('p')[0] else '1p-300'

    def larger_work_number(self, r):
        return r['sharp_step']*(1+mpf(2)**-10)

    def smaller(self, word):
        return self.larger(word, -mpf(2)**-10)

    def next(self, value):
        """The number of the type above a value."""
        sign, man, exponent, bits = rounded(value, self.p)._mpf_
        man <<= self.p-bits
        return encode(mpf((sign, man+1, exponent-(self.p-bits), (man+1).bit_length())))

    # Changes of records that keep everything else in order -------------------------------

    def words(self, d, member, place=0):
        """The record of one matrix as a view of its words."""
        size = PAIR if member.startswith('pair') else RECORD
        return d.words[member], place*size

    def record(self, member, place, wanted, name='two', label='', **fields):
        """Numbers of one record; a value may be a function of the old fields."""
        def change(d):
            words, start = self.words(d, member, place)
            old = {k: (int(words[start+i]) if k in COUNTS else decode(words[start+i]))
                   for i, k in enumerate(PARTS) if start+i < len(words) and
                   (i < RECORD or member.startswith('pair'))}
            for key, value in fields.items():
                value = value(old) if callable(value) else value
                words[start+PARTS.index(key)] = str(int(value)) if key in COUNTS else \
                    value if isinstance(value, str) else encode(rounded(mpf(value), self.work))
        self.add(f'{member} {place} {label or " ".join(fields)} {name}', wanted, change, name)

    def largest(self, d, member, place, first, count):
        """The largest element and the scale of a record follow its values."""
        words, start = self.words(d, member+('.records' if '.weight' not in member else ''), place)
        values = d.words[f'{member}.values'][first:first+count]
        words[start+5] = words[start+6] = encode(max(abs(decode(w)) for w in values))

    @staticmethod
    def double(word):
        return encode(2*decode(word))

    def scalars(self):
        for word, reason in (('0', 'Charge of no element'), ('119', 'Charge of no element'),
                             ('2', 'electron count and mult'), ('3', 'Numbers of electrons'),
                             ('-1', 'Charge of no element')):
            self.put('system.charges', 1, word, reason)
        self.add('system.charges short', 'One position for each charge',
                 lambda d: d.words['system.charges'].pop())
        self.add('no nucleus', 'One position for each charge',
                 lambda d: (d.words['system.charges'].clear(), d.words['system.positions'].clear()))
        self.put('system.positions', 5, 'nan', 'Position is not finite')
        self.put('system.positions', 5, '-1p1', 'Nuclear repulsion')
        self.put('system.charge', 0, '3', 'Numbers of electrons')
        self.put('system.charge', 0, '9', 'exceeds the sum')
        for place, word, reason in ((0, '4', 'Numbers of electrons'), (1, '4', 'electron'),
                                    (2, '-1', 'Invalid numbers'), (1, '0', 'Invalid numbers'),
                                    (1, str(2**62), 'requires at least')):
            self.put('system.electrons', place, word, reason)
        for words, reason in (('3 3 2', 'Numbers of electrons'),
                              (f'3 {2**63-1} 0', 'Invalid numbers')):
            self.add(f'system.electrons {words}', reason, lambda d, w=words:
                     d.words.__setitem__('system.electrons', w.split()))
        for word in (self.larger, 'nan', '0p0'):
            self.put('system.repulsion', 0, word, 'Nuclear repulsion')
        for member in ('metric', 'conventions.order', 'conventions.two_electron',
                       'conventions.energy', 'conventions.length', 'conventions.array_type',
                       'conventions.record_type'):
            self.put(member, 0, 'other', 'Other conventions')
        for place in (0, 1):
            self.put('conventions.precisions', place, '7', 'Other conventions')

    def line(self):
        """Only the names and what the caller chose freely can be another; the rest is refused."""
        together, invalid = 'do not belong together', 'Invalid number of the line'
        fine, metric = 'Fine overlaps do not belong', 'Metric does not belong to the line'
        self.put('line.bank', 0, 'W432', 'same')
        self.put('line.bank', 0, '_', 'Filter without a name')
        self.add('line.bank empty', 'One name of a', lambda d: d.words['line.bank'].clear())
        self.put('line.stages', 0, '2', 'One name of a')
        self.add('no stage', 'One name of a', lambda d: (
            d.words['line.bank'].clear(), d.words['line.stages'].__setitem__(0, '0')))
        self.add('two stages', '', lambda d: (  # another stride, another row
            d.words['line.bank'].append('W652'), d.words['line.stages'].__setitem__(0, '2')))
        taps, row = 'Range of the amplitudes', 'Row of the metric'
        for pair, reason in ((('taps', 'storage'), taps),
                             (('fine.values', 'fine.radii'), together),
                             (('metric.values', 'metric.radii'), row)):
            def fewer(d, pair=pair):
                for k in pair:  # an even number of amplitudes, or no overlap at all
                    d.words[f'line.{k}'] = d.words[f'line.{k}'][:-1] if 'taps' in pair else []
            self.add(f'line.{pair[0]} and line.{pair[1]} short', reason, fewer)
        self.add('metric cut', row, lambda d: [d.words[f'line.metric.{k}'].pop()
                                               for k in ('values', 'radii')])
        self.add('metric cut to one', row, lambda d: [d.words[f'line.metric.{k}'].__delitem__(
            slice(1, None)) for k in ('values', 'radii')])
        self.add('metric longer', row, lambda d: [d.words[f'line.metric.{k}'].append('0p0')
                                                  for k in ('values', 'radii')])

        def shorter(d, rows):  # three sites of one stage are one lag of the metric
            for k in ('values', 'radii'):
                d.words[f'line.fine.{k}'] = d.words[f'line.fine.{k}'][:-3]
                d.words[f'line.metric.{k}'] = d.words[f'line.metric.{k}'][:-1 if rows else None]
        self.add('fine overlaps cut, metric not', row, lambda d: shorter(d, False))
        self.add('fine overlaps cut', fine, lambda d: shorter(d, True))
        self.add('fine overlaps cut, large tail', fine, lambda d: (
            shorter(d, True), d.words['line.fine.tail'].__setitem__(0, '1p-3')))
        self.add('too many fine overlaps', together, lambda d: [d.words[f'line.fine.{k}'].extend(
            ['1p-200']*4097) for k in ('values', 'radii')])
        for member in ('line.width', 'line.fine.width'):
            for place in (0, 1):
                self.put(member, place, '3', 'Two widths')
        self.put('line.width', 1, '0', 'Nonpositive width')
        self.add('another width', fine, lambda d: [d.words[f'line.{k}'].__setitem__(0, '2')
                                                   for k in ('width', 'fine.width')])
        self.put('line.first', 0, lambda w: str(int(w)+1), taps)
        for member, changed, bad in (
                ('line.taps', 'Asymmetric amplitudes', 'Nonfinite gausslet data'),
                ('line.storage', metric, 'Invalid amplitude bound'),
                ('line.fine.values', fine, fine), ('line.fine.radii', fine, fine),
                ('line.metric.values', metric, metric), ('line.metric.radii', metric, metric)):
            self.put(member, 0, '1p-3', changed)
            self.put(member, 0, 'nan', bad)
            self.put(member, -1, '1p-20' if member == 'line.storage' else self.larger_work,
                     metric if member == 'line.fine.radii' else changed)
            self.add(f'{member} short', together, lambda d, m=member: d.words[m].pop())
        self.add('two amplitudes', metric, lambda d: [d.words['line.taps'].__setitem__(
            k, self.larger_work(d.words['line.taps'][k])) for k in (0, -1)])
        self.put('line.fine.values', 0, lambda w: encode(1-mpf(2)**(-self.work)), fine)
        self.put('line.fine.radii', 0, '1p-300', fine)
        self.put('line.fine.radii', 1, '-1p-300', fine)
        self.put('line.fine.radii', 1, '1p-10', fine)
        self.add('line.weighted empty', together, lambda d: d.words['line.weighted'].clear())
        self.put('line.weighted', -1, '1p1', 'same')  # a bound may be larger
        self.put('line.weighted', -1, '0p0', invalid)
        self.put('line.weighted', -1, 'inf', invalid)
        self.add('line.weighted negative', invalid, lambda d: [
            d.words[k].__setitem__(0, '-1p0') for k in ('line.weighted', 'line.preparation')])
        for member in ('line.weighted', 'line.preparation'):
            self.put(member, 0, '1p1' if member == 'line.preparation' else self.larger_work, invalid)
            self.put(member, 0, '-1p0', invalid)
        for word in ('1p1', '1p3', '-1p0'):
            self.put('line.spacing', 0, word, 'without unit spacing')
        for word in ('1p-60', '-1p0'):
            self.put('line.spacing', 1, word, 'without unit spacing')
        self.put('line.fine.tail', 0, 'inf', fine)
        self.put('line.fine.tail', 0, '0p0', fine)
        self.put('line.fine.tail', 0, '-1p0', fine)
        self.put('line.fine.tail', 0, self.larger_work, metric)
        for place in range(4):
            for word in (self.larger_work, '-1p0', 'nan'):
                self.put('line.metric.bounds', place, word, metric)
        for place in range(6):
            self.put('line.budgets', place, '1p1', 'same')
            self.put('line.budgets', place, '-1p0', invalid)
        self.put('line.budgets', 5, '1p-1000', 'Gram budget')
        domain = 'Invalid domain'
        self.put('line.domain', 0, '4095', 'same')
        self.put('line.domain', 1, '100', 'same')
        self.put('line.domain', 0, '0', 'Invalid range of sites')
        self.put('line.domain', 1, '7', 'Halo outside the certificate')
        for place in (0, 1):
            for word in ('-1', '4097'):
                self.put('line.domain', place, word, domain)

    def axes(self):
        """The parameters of the maps against the nuclei, the sites and each other."""
        centers = 'Centers of a map do not belong'
        for i in range(3):
            axis = f'axis{i}'
            for member, reason in (('cores', centers), ('strength', 'different strength'),
                                   ('spacing', 'different outer spacing'),
                                   ('offset', 'not on site zero')):
                self.put(f'{axis}.{member}', 0, '1p1', reason)
                self.put(f'{axis}.{member}', 0, 'nan', 'Invalid')
            self.put(f'{axis}.cores', 1, self.larger, centers)
            self.put(f'{axis}.offset', 0, self.larger, 'not on site zero')
            self.put(f'{axis}.centers', 0, '1p3', centers)
            self.put(f'{axis}.has_strength', 0, '0', 'Strength exactly with',
                     label=f'{axis} without strength')
            self.list[-1][2].names.remove(f'{axis}.strength')
            numbers = 'Centers and cores of a map do'
            for member in ('centers', 'cores'):
                self.add(f'{axis}.{member} short', numbers,
                         lambda d, m=f'{axis}.{member}': d.words[m].pop())
            self.add(f'{axis}, more centers than nuclei', numbers, lambda d, a=axis: [
                d.words[f'{a}.{k}'].extend(['1p9']*10000) for k in ('centers', 'cores')])
            self.add(f'{axis}, one center less', centers, lambda d, a=axis: [
                d.words[f'{a}.{k}'].pop() for k in ('centers', 'cores')])
            self.add(f'{axis} without centers', numbers, lambda d, a=axis: (
                d.words[f'{a}.centers'].clear(), d.words[f'{a}.cores'].clear(),
                d.words[f'{a}.has_strength'].__setitem__(0, '0'),
                d.names.remove(f'{a}.strength')))
            for place, word in ((0, '30'), (0, '-4097'), (1, '4097'), (0, str(-2**63+1)),
                                (1, str(2**63-2))):
                self.put(f'{axis}.sites', place, word, 'Invalid range')
            self.put(f'{axis}.sites', 1, lambda w: str(int(w)+1), 'Array of another size')
            for shift in (1, -1, 5):
                self.add(f'{axis}.sites shifted by {shift}', 'from the first center',
                         lambda d, a=axis, s=shift: d.words.__setitem__(
                             f'{a}.sites', [str(int(w)+s) for w in d.words[f'{a}.sites']]))
            self.put(f'{axis}.projections', 1, self.larger, 'is not its position')
            self.add(f'{axis}.projections short', 'Projections and nuclei of an axis',
                     lambda d, a=axis: d.words[f'{a}.projections'].pop())
            for words, reason in (('2 1 1 1 0', 'is not its position'), ('2 1 0 1 0', 'another order'),
                                  ('2 2 0 1 0', 'is not its position'),
                                  ('2 1 0 0', 'do not belong together'),
                                  ('2 0 2 0 1', 'Projections of an axis in'),
                                  ('2 1 0 1 2', 'Nuclei of a'), ('2 1 -1 1 1', 'Nuclei of a'),
                                  ('1 1 0', 'do not belong together')):
                self.add(f'{axis}.nuclei {words}', reason, lambda d, a=axis, w=words:
                         d.words.__setitem__(f'{a}.nuclei', w.split()))
            self.put(f'{axis}.set', 0, '-1', 'axes in another order')
            self.put(f'{axis}.set', 0, '3', 'axes in another order')
        self.put('axis2.set', 0, '1', 'number of sets')

        def split(d):  # two equal projections as two, with integrals for both
            d.words['axis0.projections'] *= 2
            d.words['axis0.nuclei'] = '2 1 0 1 1'.split()
            for k in ('values', 'records'):
                d.words[f'set0.gaussian.{k}'] *= 2
            d.words['axis1.projections'] *= 2
            d.words['axis1.nuclei'] = '2 1 0 1 1'.split()
        self.add('equal projections', 'Projections of an axis are equal', split, 'linear')
        self.put('axis0.projections', 0, '-0p0', 'is not its position', 'linear')
        self.add('nucleus left out', 'do not belong together', lambda d:
                 d.words.__setitem__('axis0.nuclei', '1 1 0'.split()), 'linear')
        self.add('nucleus twice', 'Nuclei of a projection', lambda d:
                 d.words.__setitem__('axis0.nuclei', '1 2 0 0'.split()), 'linear')
        self.put('axis2.set', 0, '0', 'number of sets', 'linear')
        self.put('sets', 0, '2', 'number of sets', label='last set missing')
        self.drop_set(self.list[-1][2], 2)
        # The same axes with two sets: only the plan knows that they share one.
        self.add('shared set doubled', 'Equal axes without common arrays', self.doubled, 'atom')
        for words, reason in (('1 2 0 1', 'Groups do'), ('2 1 1 1 0', 'Groups do'),
                              ('1 1 0', 'Groups and nuclei'), ('0', 'Groups and nuclei')):
            self.add(f'groups {words}', reason, lambda d, w=words:
                     d.words.__setitem__('one_body.groups', w.split()))
        self.put('one_body.charged_axis', 0, '1', 'Groups')
        self.put('axis0.centers', 0, '-0p0', centers, 'linear')
        # The strengths: equal for one center, lower by a quarter at most for two.
        strength = 'different strength'
        for name, axis, factor in (('linear', 0, 1+mpf(2)**-9), ('linear', 2, 1+mpf(2)**-9),
                                   ('linear', 2, mpf('0.74')), ('two', 0, mpf('0.74'))):
            asked, = self.data['linear'].numbers('axis1.strength')  # of one center
            self.put(f'axis{axis}.strength', 0, encode(rounded(asked*factor, self.p)), strength,
                     name, f'strength of axis {axis} {mp.nstr(factor, 4)}, {name}')
        self.add('strength above the steps', 'varies too fast', lambda d: [
            d.words[f'axis{i}.strength'].__setitem__(0, '11111p0') for i in range(3)], 'atom')
        # Cores below the normal range, and a density that is not finite.
        small = one.NORMAL[self.p]
        for label, wanted, core, strength_ in (
                ('subnormal cores', centers, f'1p{small-1}', None),
                ('cores at the end of the range', 'same' if self.p == 24 else
                 'Density of a map', f'1p{small}', '1p-10')):
            if self.p == 256 and strength_ is None:  # the probe cannot read a smaller number
                core, wanted = '0p0', 'Invalid core size'

            def shrunk(d, core=core, strength_=strength_):
                for i in range(3):
                    d.words[f'axis{i}.cores'][0] = core
                    if strength_:
                        d.words[f'axis{i}.strength'][0] = strength_
            self.add(label, wanted, shrunk, 'atom')
        self.add('projections short, one center', 'Projections and nuclei of an axis',
                 lambda d: d.words['axis0.projections'].pop(), 'merged')
        # A merged nucleus as a center of its own, and one far away without a center.
        self.add('one center more', centers, lambda d: (
            d.words['axis0.centers'].append(d.words['axis0.projections'][1]),
            d.words['axis0.cores'].append(self.double(d.words['axis0.cores'][0]))), 'merged')

    @staticmethod
    def doubled(d):
        d.words['axis2.set'], d.words['sets'] = ['1'], ['2']
        place = d.names.index('metric')
        for k in [n for n in d.names if n.startswith('set0.')]:
            d.words[k.replace('set0', 'set1')] = list(d.words[k])
            d.names.insert(place, k.replace('set0', 'set1'))
            place += 1

    @staticmethod
    def drop_set(d, k):
        d.names = [n for n in d.names if not n.startswith(f'set{k}.')]

    def arrays(self):
        """Values, records and shapes of every array."""
        records = [(f'set{k}.weight_record', RECORD) for k in range(3)]
        largest, size = 'another largest element', 'another size'
        for k in range(3):
            places = [(f'set{k}.{m}', RECORD) for m in ('overlap', 'kinetic', 'gaussian')]
            places.append((f'pair{k}', PAIR))
            for name, words in places:
                values, n = f'{name}.values', int(self.data['two'][f'{name}.shape'][0])
                self.put(values, 1, '1p3', 'not symmetric')
                self.put(values, 0, '1p3', largest)

                def both(d, value, v=values, n=n):  # not the largest element, of the last matrix
                    first = len(d.words[v])-n*n
                    d.words[v][first+1] = d.words[v][first+n] = encode(rounded(value, self.p))
                turned = -mpf(3)/8  # the diagonal is larger than 1/2
                if 'overlap' in name:  # it enters a field only
                    self.add(f'{values} both', 'Error field', lambda d, f=both: f(
                        d, mpf(3)/4*self.goal))
                    self.add(f'{values} not zero', 'not the identity', lambda d, f=both: f(
                        d, mpf('1.25')*self.goal))
                else:
                    self.add(f'{values} both', 'changed', lambda d, f=both: f(d, turned))
                    self.add(f'{values} both, dense', DENSE, lambda d, f=both: f(d, turned),
                             'dense')
                self.add(f'{values}, a zero with a sign', 'not symmetric', lambda d, v=values, n=n:
                         (d.words[v].__setitem__(1, '0p0'), d.words[v].__setitem__(n, '-0p0')))
                self.put(values, 0, 'inf', 'Factor is not finite')
                self.add(f'{values} short', size, lambda d, v=values: d.words[v].pop())
                for place in (0, 1):
                    self.put(f'{name}.shape', place, lambda w: str(int(w)+1), size)
                self.add(f'{name}.records short', size, lambda d, v=name,
                         w=words: d.words[f'{v}.records'].__delitem__(slice(-w, None)))
                records.append((f'{name}.records', words))
            weights = f'set{k}.weights'
            values = self.data['dense'].numbers(weights)
            order = sorted(range(len(values)), key=values.__getitem__)
            self.put(weights, order[-1], self.double, largest)
            # The smallest one enters the field; another one is seen by the dense matrix only.
            self.put(weights, order[0], self.smaller, 'Error field', 'dense')
            for place in order[1:-1]:
                self.put(weights, place, encode(rounded((values[order[0]]+values[order[-1]])/2,
                                                        self.p)), DENSE, 'dense')
            values = self.data['two'].numbers(weights)
            small = min(range(len(values)), key=values.__getitem__)
            for word, reason in (('0p0', 'not safe'), ('-1p-9', 'not safe'), ('1p-60', 'not safe'),
                                 ('nan', 'Factor is not finite')):
                self.put(weights, small, word, reason)
            self.add(f'{weights} short', size, lambda d, w=weights: d.words[w].pop())
            sites, near = f'set{k}.positions', 'from the first center'
            self.put(sites, 1, '-1p-9', 'negative or not finite')
            self.put(sites, 1, '1p-9', 'too uncertain')
            self.put(sites, 1, self.larger, 'same')
            self.put(sites, 0, 'nan', 'Factor is not finite')
            for word in ('1p9', '-1p9'):
                self.put(sites, 0, word, near)
            zero = -int(self.data['two'][f'axis{k}.sites'][0])  # the site of the first center
            self.put(sites, 2*zero, lambda w: self.larger(w) if '1' in w.split('p')[0]
                     else '1p-10', near)
            self.add(f'{sites} short', size,
                     lambda d, s=sites: d.words[s].__delitem__(slice(-2, None)))
        grid, counts, parts = 'another grid', 'Counts of a pair record', 'Parts of a pair record'

        def step(name, field):
            """The first record of all tells the steps, perhaps impossible ones."""
            nodes, halo, _, halved = map(int, self.data['two']['set0.weight_record'][1:5])
            halo, halved = halo+(field == 'halo'), halved ^ (field == 'halved')
            n = int(self.data['two']['set0.overlap.shape'][0])
            steps = (nodes-1+(field == 'nodes'))//(n-1+2*halo)//(1+halved)
            return grid if name != 'set0.weight_record' or steps >= 8 and steps % 2 == 0 \
                else 'Invalid step'
        for name, words in records:
            pair = words == PAIR
            for place, field in enumerate(PARTS[:words]):
                count = field in COUNTS
                if field == 'halved':
                    self.put(name, place, lambda w: str(1-int(w)), step(name, field))
                    continue
                if 6 <= place < RECORD or RECORD < place < 22:
                    self.put(name, place, '-1p-9', 'negative or not finite')
                else:
                    self.put(name, place, '-1' if count else '-1p-9',
                             largest if field == 'largest' else parts if field == 'compared'
                             else counts if place > RECORD or
                             (pair and field == 'window') else 'Halo outside' if
                             'weight' in name and field == 'halo' else 'Invalid step' if
                             name == 'set0.weight_record' and field == 'nodes' else grid)
                if place < 5 and not (pair and field == 'window'):
                    self.put(name, place, (lambda w: str(int(w)+1)) if count else self.larger_work,
                             step(name, field))
            # The estimate of each record enters a field.
            self.put(name, 13, self.double, 'Error field', label=f'{name} rounding doubled')
        for k in range(3):
            member = f'pair{k}.records'
            n = int(self.data['two'][f'pair{k}.shape'][0])
            goal = self.goal
            for wanted, fields in (
                    (counts, {'column': n}), (counts, {'row': 1, 'column': 0}),
                    (counts, {'uniform': -1, 'local': lambda r: r['nodes']+1}),
                    (counts, {'uniform': lambda r: r['nodes']+1, 'local': -1}),
                    (counts, {'uniform': 999999}), (counts, {'local': 3}),
                    (counts, {'compared': lambda r: r['nodes']+1}),
                    (counts, {'window': 0}), (counts, {'window': 2**20+1}),
                    (counts, {'unresolved': 2**40}), (parts, {'omitted': 0}),
                    (parts, {'rounding': 0}),
                    (counts, {'uniform': lambda r: r['nodes'], 'local': 0, 'compared': 0,
                              'comparison': 0, 'refinement': lambda r: max(
                                  r['inner_refinement'], r['outer_refinement'])}),
                    (parts, {'inner_alternation': 1024}), (parts, {'outer_alternation': 1024}),
                    (parts, {'inner_refinement': 1024}), (parts, {'outer_refinement': 1024}),
                    (parts, {'comparison': 1024}), (parts, {'compared': 0}),
                    (parts, {'asymmetry': 2*goal, 'before': 1}),
                    (parts, {'asymmetry': goal*mpf(63)/64}), (parts, {'asymmetry': 0, 'before': 0}),
                    (counts, {'compared': -1, 'comparison': 0, 'refinement': lambda r: max(
                        r['inner_refinement'], r['outer_refinement'])}),
                    ('same', {'before': 1}), ('same', {'asymmetry': 0}),
                    ('same', {'compared': lambda r: r['compared']+1}),
                    ('same', {'unresolved': lambda r: r['unresolved']+1}),
                    (grid, {'sharp_step': self.larger_work_number})):
                self.record(member, 0, wanted, **fields)
            self.windows(k)

    def windows(self, k):
        """Both sides of the limits of the window of a pair factor and of what follows from it,
        also where the record has no window, and the nodes by rule V of neighbors."""
        member, data = f'pair{k}.records', self.data['two']
        counts = 'Counts of a pair record'
        rows = [dict(zip(PARTS, data[member][m:m+PAIR])) for m in range(0, TERMS*PAIR, PAIR)]
        halved = [int(r['halved']) for r in rows]
        level = 1+halved[0]
        first = decode(rows[0]['sharp_step'])*level
        sites = int(data[f'pair{k}.shape'][0])+2*(int(rows[0]['halo'])+4)
        fewest, most = int(mp.ceil(1/first)), self.most(self.steps, sites, first)
        for window, wanted in ((fewest, 'same'), (fewest-1, counts), (most, 'same'),
                               (most+1, counts)):
            self.record(member, 0, wanted, window=window, label=f'window {window}')

        def charged(window, local, level=level):
            return 2*level*window*(8*self.steps*level+local)
        for place in (halved.index(0), halved.index(1)):  # with the first step and with half
            for more, wanted in ((0, 'same'), (1, counts)):
                self.record(member, place, wanted, label=f'most intervals and {more}',
                            unresolved=lambda r, m=more: m+charged(r['window'], r['local'],
                                                                   1+r['halved']))
        self.record(member, TERMS-1, counts, uniform=-1, local=lambda r: r['nodes']+1)
        for unresolved, wanted in ((0, 'same'), (charged(most, 0), 'same'),
                                   (charged(most, 0)+1, counts), (10**17, counts)):
            self.record(member, 0, wanted, label=f'no window, {unresolved} intervals', window=0,
                        uniform=lambda r: r['nodes'], local=0, compared=0, comparison=0,
                        unresolved=unresolved, inner_refinement=lambda r: r['refinement'])
        # The nodes by rule V do not get fewer, unless a halved rule comes before one that is not.
        falls = [m for m in range(1, TERMS) if halved[m-1] > halved[m]]
        others = [m for m in range(1, TERMS) if halved[m-1] <= halved[m]]
        for places, wanted in ((falls, 'same'), (others, counts)):
            local = int(rows[places[0]-1]['local'])-1
            self.record(member, places[0], wanted, label=f'{local} nodes by rule V', local=local,
                        uniform=lambda r, v=local: r['nodes']-v)

    def broad(self, d, factor=1):
        """No record with rule V: the interval counts and the step are all that is left of it."""
        for name in d.names:
            pair, words = name.startswith('pair'), d.words[name]
            if not name.endswith('gaussian.records' if not pair else '.records'):
                continue
            halo = d.words[f'set{name.split(".")[0][-1]}.weight_record'][2]
            n = int(d.words[f'set{name.split(".")[0][-1]}.overlap.shape'][0])
            for k in range(0, len(words), PAIR if pair else RECORD):
                r = {f: k+m for m, f in enumerate(PARTS)}
                words[r['window']] = '0'
                if pair:  # the total stays as it was
                    words[r['inner_refinement']] = words[r['refinement']]
                    words[r['comparison']] = '0p0'
                    words[r['compared']] = words[r['local']] = '0'
                    words[r['uniform']] = words[r['nodes']]
                    words[r['sharp_step']] = encode(factor*decode(words[r['sharp_step']]))
                else:
                    words[r['omitted']] = max(words[r['omitted']], words[r['enlargement']],
                                              key=decode)
                    words[r['enlargement']], words[r['halo']] = '0p0', halo
                    self.uniform(words, k, n, self.steps)

    def most(self, steps, sites, first):
        """Largest window of G1: v^2 <= 600 with 4096 nodes more, below 2^20 terms in all."""
        return min(int(mp.floor(4097+25/first)), (2**20-2-4*sites*steps)//8-4)

    @staticmethod
    def without_dense(d):
        for part in ('one_body', 'interaction'):
            d.words[f'dense.has_{part}'] = ['0']
            d.names = [n for n in d.names if n != f'dense.{part}']

    def derived(self):
        """Numbers that follow from others."""
        term, numbers = 'not positive and finite', 'Numbers of the sum'
        for member in ('sum.exponents', 'sum.weights'):
            for word in ('0p0', '-1p0', 'inf'):
                self.put(member, 2, word, term)
            self.add(f'{member} short', 'weight for each', lambda d, m=member: d.words[m].pop())
        self.add('no term', 'weight for each', lambda d: (
            d.words['sum.exponents'].clear(), d.words['sum.weights'].clear()))
        self.put('sum.exponents', 2, '1p99', 'Exponents do not increase')
        for member in ('sum.exponents', 'sum.weights'):
            for place in (0, 2, TERMS-1):
                self.put(member, place, self.larger, 'does not belong to its step')
        for place in range(3):
            self.put('sum.request', place, '0p0', 'Invalid request')
        self.put('sum.request', 0, '1p-9', numbers)  # tolerance below the bounds
        self.put('sum.request', 0, f'1p{-self.p}', 'Invalid request')
        self.put('sum.request', 1, '1p-1', numbers)
        self.put('sum.request', 1, '1p20', numbers)
        self.put('sum.step', 0, self.larger, numbers)
        self.put('sum.step', 0, '1p4', numbers)
        self.put('sum.request', 2, '1p40', numbers)
        self.put('sum.step', 0, '0p0', numbers)
        self.put('sum.step', 0, 'nan', 'Invalid number of the sum')
        for place in (0, 1):
            self.put('sum.nodes', place, lambda w: str(int(w)-1), 'Range of the nodes')
        # The labels have no limit of their own. Those that twice a label cannot be are refused.
        for shift, reason in ((2**20, numbers), (-2**21, numbers), (2**40, numbers),
                              (-2**40, numbers), (2**61, 'Range of the nodes'),
                              (-2**61, 'Range of the nodes'), (2**63-100, 'Range of the nodes')):
            self.add(f'sum.nodes shifted by {shift}', reason, lambda d, s=shift:
                     d.words.__setitem__('sum.nodes', [str(int(w)+s) for w in d.words['sum.nodes']]))
        for words in ([str(-2**63), str(2**63-1)], [str(-2**63), str(-2**63+TERMS-2)]):
            self.add(f'sum.nodes {words}', 'Range of the nodes', lambda d, w=words:
                     d.words.__setitem__('sum.nodes', list(w)))
        self.add('nodes (0, 4)', numbers, lambda d:
                 d.words.__setitem__('sum.nodes', ['0', '4']), 'atom')

        def one_node(d):  # two terms, all lengths in order
            d.words['sum.nodes'] = ['0', '0']
            for k, words in d.words.items():
                if 'gaussian' in k or 'pair' in k:
                    n = int(self.data['two'][k.split('.')[0]+'.overlap.shape'
                                             if k.startswith('set') else
                                             k.split('.')[0].replace('pair', 'set') +
                                             '.overlap.shape'][0])
                    size = {'values': n*n, 'records': PAIR if 'pair' in k else RECORD}.get(
                        k.split('.')[-1])
                    if size is None:
                        words[1] = '2'
                    else:
                        d.words[k] = [w for m in range(0, len(words), TERMS*size)
                                      for w in words[m:m+2*size]]
                elif k in ('sum.exponents', 'sum.weights'):
                    del words[2:]
                elif k in ('errors.p', 'errors.error'):
                    del words[6:]
        self.add('one node', 'Range of the nodes', one_node)
        self.put('sum.node', 0, '1p-9', numbers)
        self.put('sum.node', 0, self.larger, numbers)
        rounding = 'Rounding of the sum'
        for place in range(4):
            self.put('sum.bounds', place, '-1p-9', 'Invalid number of the sum')
            for word in ('1p10', self.smaller, self.larger):
                self.put('sum.bounds', place, word, numbers if place < 2 else rounding)
        tolerance, = self.data['two'].numbers('sum.request')[:1]
        self.put('sum.bounds', 0, self.next(tolerance), numbers, label='alias above the tolerance')
        field = 'Error field does not belong'
        for member, count in (('errors.kinetic', 1), ('errors.metric', 1), ('errors.attraction', 1),
                              ('errors.sum', 5), ('errors.weights', 3), ('errors.p', 3),
                              ('errors.error', 3)):
            for place in range(count):
                self.put(member, place, self.larger, field)
            for word in ('nan', 'inf', '0p0'):
                self.put(member, 0, word, field)
        for member in ('errors.p', 'errors.error'):
            self.add(f'{member} short', 'Norms of another number', lambda d, m=member:
                     d.words[m].__delitem__(slice(-3, None)))
        for member in ('dense.one_body', 'dense.interaction'):
            for place in (1, 24):  # below and above the diagonal, of 24 functions
                self.put(member, place, self.larger, DENSE, 'dense')
            self.put(member, -1, 'nan', DENSE, 'dense')
            self.add(f'{member} short', 'Dense matrix of another size',
                     lambda d, m=member: d.words[m].pop(), 'dense')

    def states(self):
        """Status, reason, arrays and norms belong together."""
        fit = 'Status of the interaction'
        for word in ('1', '2'):
            self.put('interaction.status', 0, word, fit)
        self.put('interaction.status', 0, '3', 'Unknown status')
        self.put('interaction.rule', 0, 'other', 'Another rule')

        def light(d):  # exact weights whose product leaves the range, each of them in it
            for k in range(3):
                d.words[f'set{k}.weights'] = [f'1p{2*one.NORMAL[self.p]//5}'] * \
                    len(d.words[f'set{k}.weights'])
                d.words[f'set{k}.weight_record'][5:7] = [d.words[f'set{k}.weights'][0]]*2
                d.words[f'set{k}.weight_record'][7:14] = ['0p0']*6+[encode(mpf(2)**-self.p)]
        self.add('light weights', 'Product of the weights', light)
        self.add('interaction.reason with factors', fit,
                 lambda d: d.words['interaction.reason'].append('Refused'))

        def hide(d, *, arrays=False, norms=False):
            if arrays:
                d.words['interaction.present'] = ['0']
                d.names = [n for n in d.names if not re.match(r'pair\d|interaction\.(rule|sets)', n)]
            if norms:
                d.words['errors.has_interaction'] = ['0']
                d.names = [n for n in d.names if n not in ('errors.weights', 'errors.p',
                                                           'errors.error')]
        self.add('no pair factors', fit, lambda d: hide(d, arrays=True))
        self.add('no norms', fit, lambda d: hide(d, norms=True))
        self.add('neither, status present', fit, lambda d: hide(d, arrays=True, norms=True))

        def without(d):
            hide(d, arrays=True, norms=True)
            d.words['interaction.status'] = ['1']
            d.words['interaction.reason'] = UNPREPARED.split()
        self.add('dense interaction without factors', fit, without, 'dense')
        self.add('interaction left out', 'changed', without)
        self.add('dense matrices left out', 'same', self.without_dense, 'dense')

        def fewer(d):
            d.words['interaction.sets'] = ['2']
            d.names = [n for n in d.names if not n.startswith('pair2')]
        self.add('last pair factors missing', 'number of sets', fewer)

        def none(d):
            d.words['interaction.sets'] = ['0']
            d.names = [n for n in d.names if not n.startswith('pair')]
        self.add('no set of pair factors', 'number of sets', none)

        def sums(d, field, request):
            if field:
                d.words['errors.has_sum'] = ['0']
                d.names.remove('errors.sum')
            if request:
                d.words['sum.has_request'] = ['0']
                d.names.remove('sum.request')
        self.add('no field of the sum', 'field', lambda d: sums(d, True, False))
        self.add('no request of the sum', 'field', lambda d: sums(d, False, True))
        self.add('neither', 'changed', lambda d: sums(d, True, True))
        # Without an interaction: a refused weight is kept, a reason is needed.
        self.put('interaction.status', 0, '0', fit, 'linear')
        self.put('interaction.status', 0, '1', fit, 'linear')
        self.add('no reason', fit, lambda d: d.words['interaction.reason'].clear(), 'linear')
        self.add('another reason', 'same', lambda d:
                 d.words.__setitem__('interaction.reason', ['Other']), 'linear')
        self.put('interaction.status', 0, '2', fit, 'atom')
        self.put('interaction.reason', 0, 'Other', fit, 'atom')
        weights = self.data['linear'].numbers('set1.weights')
        self.put('set1.weights', min(range(3), key=weights.__getitem__), '-1p-9', 'same', 'linear')

    def exchanged(self):
        """Two members for each other."""
        largest = 'another largest element'

        def swap(a, b, d):
            d.words[a], d.words[b] = d.words[b], d.words[a]
        for a, b, wanted, name in (
                ('set0.overlap.values', 'set0.kinetic.values', largest, 'two'),
                ('set0.overlap.records', 'set0.kinetic.records', largest, 'two'),
                ('set0.kinetic.values', 'set1.kinetic.values', largest, 'linear'),
                ('set0.weights', 'set1.weights', largest, 'linear'),
                ('set0.weights', 'set1.weights', 'another size', 'two'),
                ('set0.kinetic.values', 'set1.kinetic.values', 'another size', 'two'),
                ('pair0.values', 'pair1.values', 'another size', 'two'),
                ('sum.exponents', 'sum.weights', '', 'two'),
                ('errors.p', 'errors.error', 'field', 'two'),
                ('errors.kinetic', 'errors.metric', 'field', 'two'),
                ('dense.one_body', 'dense.interaction', DENSE, 'dense'),
                ('axis0.projections', 'axis1.projections', 'is not its position', 'two'),
                ('axis0.centers', 'axis1.centers', 'Centers of a map', 'two'),
                ('axis0.sites', 'axis1.sites', 'another size', 'two'),
                ('line.taps', 'line.storage', 'Invalid amplitude bound', 'two')):
            self.add(f'{a} for {b}, {name}', wanted, lambda d, a=a, b=b: swap(a, b, d), name)
        self.add('charges exchanged', 'Centers of a map', lambda d: d.words['system.charges'].reverse())

        def turned(d, member, size):
            words = d.words[member]
            words[:size], words[size:2*size] = words[size:2*size], words[:size]
        for member, size, wanted, *name in (
                ('sum.weights', 1, 'to its step'), ('sum.exponents', 1, 'do not increase'),
                ('set0.gaussian.values', 9, largest), ('set0.gaussian.records', RECORD, largest),
                ('pair0.values', 9, largest), ('pair0.records', PAIR, largest),
                ('set0.positions', 2, 'from the first center'),
                ('errors.p', 3, 'field'), ('system.positions', 3, 'is not its position')):
            self.add(f'{member}, first two', wanted,
                     lambda d, m=member, s=size: turned(d, m, s), *name)

    def claims(self):
        """Large sizes that no array has. Nothing of such a size may be allocated."""
        def sites(last, d):
            for i in range(3):
                d.words[f'axis{i}.sites'] = ['0', str(last)]
        self.add('claim: sites', 'another size', lambda d: sites(2**9, d))
        self.add('claim: too many sites', 'Invalid range', lambda d: sites(2**40, d))
        for name in ('set0.overlap', 'set1.kinetic', 'set2.gaussian', 'pair0'):
            for place in (0, 1):
                self.put(f'{name}.shape', place, str(2**40), 'another size',
                         label=f'claim: {name}.shape {place}')
                self.put(f'{name}.shape', place, str(-3), 'another size')

        def terms(d):  # many terms, all other arrays as before
            n = 10000
            d.words['sum.exponents'] = [encode(mpf(k)) for k in range(1, n+1)]
            d.words['sum.weights'] = ['1p0']*n
            d.words['sum.nodes'] = ['-1', str(n-3)]
        self.add('claim: 10000 terms', 'another size', terms)

        def nuclei(d):
            d.words['system.charges'] = ['1']*10000
            d.words['system.positions'] = ['0p0']*30000
        self.add('claim: 10000 nuclei', 'do not belong together', nuclei)

    # Contradictions of several members ------------------------------------------------------

    def regrid(self, d, steps, halo=None):
        """All records of rule U with another step or, for set 0, another halo."""
        for name in d.names:
            if not re.fullmatch(r'set\d\.(weight_record|\w+\.records)|pair\d\.records', name):
                continue
            words = d.words[name]
            n = int(d.words[f'set{name.split(".")[0][-1]}.overlap.shape'][0])
            for k in range(0, len(words), PAIR if 'pair' in name else RECORD):
                if words[k+2] != '0':
                    if halo is not None and name.split('.')[0][-1] == '0':
                        words[k+2] = str(halo)
                    self.uniform(words, k, n, steps, 'pair' in name)

    def uniform(self, words, k, n, steps, pair=False):
        steps *= 1+int(words[k+4])
        words[k] = encode(rounded(mpf(1)/steps, self.work))
        nodes = steps*(n-1+2*int(words[k+2]))+1
        if pair:
            words[k+22] = str(nodes-int(words[k+23]))
        words[k+1] = str(nodes)

    def records(self):
        """Records that agree with each other but not with the rules of G1."""
        goal, step = self.goal, 'Invalid step'
        for steps in (6, 9, 2**41):
            self.add(f'all steps 1/{steps}', step, lambda d, s=steps: self.regrid(d, s))
        self.add('halo 0', 'Halo outside', lambda d: self.regrid(d, self.steps, 0))
        self.add('halo 10', 'same', lambda d: self.regrid(d, self.steps, 10))
        self.add('halo 4092', 'Halo outside', lambda d: self.regrid(d, self.steps, 4092))

        def sharp(d, factor=1, window=None):
            for name in d.names:
                pair = name.startswith('pair')
                if not name.endswith('gaussian.records' if not pair else '.records'):
                    continue
                words = d.words[name]
                for k in range(0, len(words), PAIR if pair else RECORD):
                    if words[k+3] == '0':
                        continue
                    place = k+RECORD if pair else k
                    words[place] = encode(rounded(factor*decode(words[place]), self.work))
                    if window:
                        words[k+3] = str(window)
                        if not pair:
                            words[k+1] = str((4 if words[k+4] == '1' else 2)*window+1)
        grid, missed = 'another grid', 'misses every goal'
        first = decode(self.data['two']['pair0.records'][RECORD]) * \
            (1+int(self.data['two']['pair0.records'][4]))
        # The step of rule V times that of rule U lies between two numbers for every line; up to
        # 16 bits it is 1/2.
        inside = grid if self.steps == 8 else 'same'
        for factor, wanted in ((-1, grid), (mpf(1)/2, grid), (mpf('0.9'), inside),
                               (mpf('1.1'), inside), (mpf('1.45'), grid), (2**15/first, grid)):
            self.add(f'all steps of rule V times {mp.nstr(factor, 5)}', wanted,
                     lambda d, f=factor: sharp(d, f))
        self.add('no rule V', 'same', self.broad)
        self.add('no rule V, negative step', grid, lambda d: self.broad(d, -1))
        # Other steps of rule U demand the goal of 49 bits, which only the wide types declare.
        def both(d, steps, step, window):
            self.regrid(d, steps)
            sharp(d, step/first, window)
        sites = [int(self.data['two'][f'pair{k}.shape'][0]) +
                 2*(int(self.data['two'][f'pair{k}.records'][2])+4) for k in range(3)]
        most = [self.most(6000, n, mpf(4)/6000) for n in sites]
        check(min(most) == most[2] == (2**20-2-24000*sites[2])//8-4 and 28000*sites[2] > 2**20,
              'the number of terms limits the last set')
        for steps, step, window, wanted in (
                (10, mpf('0.5'), 9, 'same'), (10, mpf('0.535'), 9, grid),
                (6000, mpf(4)/6000, most[2], 'same'),
                (6000, mpf(4)/6000, most[2]+1, 'Counts of a pair record'),
                (7000, mpf(4)/7000, 1750, 'Counts of a pair record')):
            self.add(f'steps 1/{steps} and {mp.nstr(step, 5)}, window {window}',
                     wanted if self.p > 53 else missed,
                     lambda d, x=(steps, step, window): both(d, *x))
        for member in ('set1.weight_record', 'set1.overlap.records', 'set1.kinetic.records',
                       'set1.gaussian.records', 'pair1.records'):
            for fields in ({'alternation': mpf(1)/16 if self.steps == 8 else mp.sqrt(goal)}, {'omitted': goal/4},
                           {'enlargement': goal/4}, {'amplitude': goal}, {'position': goal},
                           {'rounding': goal}, {'refinement': goal}):
                more = {'inner_alternation': fields.get('alternation', None)} if \
                    'alternation' in fields else {'inner_refinement': goal} if \
                    'refinement' in fields else {}
                if 'pair' in member:
                    fields = {**fields, **more, 'before': 2}
                self.record(member, 0, missed, **fields)
            other = 'another scale'
            self.record(member, 0, other, scale=lambda r: r['largest']*mpf(3)/4)
            # A larger scale is the floor, never far above.
            self.record(member, 0, other, scale=lambda r: r['largest']*1024, label='large scale')
            if 'pair' not in member:
                self.record(member, 0, 'without its rounding', rounding=0)
        absent = 'a part that it does not have'
        for member in ('overlap', 'kinetic', 'gaussian'):
            self.record(f'set1.{member}.records', 0, absent, enlargement=mpf(2)**-60)
            if member != 'gaussian':
                self.record(f'set1.{member}.records', 0, absent, position=mpf(2)**-60)

        def tiny(d):  # an array too small for any goal
            n = int(d.words['set1.kinetic.shape'][0])
            d.words['set1.kinetic.values'] = [f'1p{one.NORMAL[self.p]}']*n**2
            self.largest(d, 'set1.kinetic', 0, 0, n*n)
        self.add('tiny kinetic energy', missed, tiny)

        def low(d, name, natural):  # elements below 1/256 of the natural size, which is the scale
            words = d.words[f'{name}.values' if name[-1] != 's' else name]
            record_ = d.words[f'{name}.records' if name[-1] != 's' else 'set1.weight_record']
            n = int(d.words['set1.overlap.shape'][0])
            for k in range(n if name[-1] == 's' else n*n):
                words[k] = encode(rounded(natural/1024, self.p))
            record_[5], record_[6] = words[0], encode(rounded(natural*mpf(255)/65536, self.work))
        width = min(1/mp.sqrt(self.data['two'].numbers('sum.exponents')[0]), 10)
        self.add('small kinetic energy', 'Error field', lambda d: low(d, 'set1.kinetic', mpf(1)))
        self.add('small pair factor', 'Error field', lambda d: low(d, 'pair1', width))
        self.add('small weights', 'same', lambda d: low(d, 'set1.weights', mp.sqrt(10)), 'linear')

        gaussian, together = 'set1.gaussian.records', 'Records of the exponents'
        first = next(k for k in range(TERMS)
                     if self.data['two'][gaussian][k*RECORD+3] != '0')  # of rule V
        check(0 < first < TERMS-1, 'rules of the declared records')
        for label, place, wanted, fields in (
                ('halo of rule V', first, grid, {'halo': 1}),
                ('nodes of rule V', first, grid, {'nodes': lambda r: r['nodes']+2}),
                ('window below zero', first, grid, {
                    'window': -5, 'nodes': lambda r: -5*(4 if r['halved'] else 2)+1}),
                ('step of rule V', first, grid, {'step': lambda r: r['step']*mpf(5)/4})):
            self.record(gaussian, place, wanted, label=label, **fields)
        # v = 1 is reached, and the exponential is not zero before the 4097 last nodes.
        step = decode(self.data['two'][gaussian][first*RECORD]) * \
            (1+int(self.data['two'][gaussian][first*RECORD+4]))
        fewest = int(mp.ceil(1/step))
        most = 4097+int(mp.floor(mp.sqrt(-2*one.NORMAL[self.work]*mp.log(2))/step))
        for window, wanted in ((fewest, 'same'), (fewest-1, grid), (most, 'same'), (most+1, grid)):
            self.record(gaussian, first, wanted, label=f'window {window}', window=window,
                        nodes=lambda r, w=window: w*(4 if r['halved'] else 2)+1)

        def halved(d):
            words, n = d.words[gaussian], int(d.words['set1.gaussian.shape'][0])
            words[RECORD+4] = str(1-int(words[RECORD+4]))
            self.uniform(words, RECORD, n, self.steps)
        self.add('one exponent halved', together, halved)

        def turned(d):  # rule U beyond rule V
            words, n = d.words[gaussian], int(d.words['set1.gaussian.shape'][0])
            k = (TERMS-1)*RECORD
            words[k+2], words[k+3] = d.words['set1.weight_record'][2], '0'
            words[k+FIELDS.index('enlargement')] = '0p0'
            self.uniform(words, k, n, self.steps)
        self.add('rule U for a sharp Gaussian', together, turned)

    def related(self):
        """System, maps, sites and sum against each other."""
        self.put('system.repulsion', 0, '-0p0', 'Nuclear repulsion', 'atom')
        data = self.data['two']
        tolerance, reach, last = data.numbers('sum.request')
        node, = data.numbers('sum.node')
        merged = data.numbers('sum.bounds')[1]

        def number(v):
            return encode(rounded(v, self.p))
        numbers = 'Numbers of the sum'

        def scaled(d, factor):  # the bound of the merged term grows with the fifth power
            d.words['sum.request'][1] = number(reach*factor)
            d.words['sum.bounds'][1] = d.words['errors.sum'][1] = number(merged*factor**5)
        up = mpf(2)**mp.ceil(mp.log(tolerance/merged, 2)/5+mpf(1)/4)
        self.add('first node too large', numbers, lambda d: scaled(d, up))
        self.add('first node too small', numbers, lambda d: scaled(d, up/2**5))
        self.put('sum.request', 2, number(node*(1+mpf(2)**-10)), numbers)
        self.put('sum.request', 2, number(node/64), numbers)

        name = 'three'
        d = self.data[name]
        def finer(d):  # a smaller step than the request needs, and all that follows from it
            h = decode(number(mpf(97)/100*data.numbers('sum.step')[0]))
            first, last = data.ints('sum.nodes')
            root, factor = mp.sqrt(8), 2*h/mp.sqrt(mp.pi)
            alias = root/mp.expm1(mp.pi**2/(2*h))
            b = reach*mp.exp((first-1)*h)
            unit = mpf(2)**-self.p
            stored = 44*mpf(2)**-self.work+3*unit
            rounding = [(stored+k*unit)*(1+alias) for k in (0, TERMS+9)]
            nodes = range(first, last+1)
            for member, values in (
                    ('sum.step', [h]), ('sum.node', [mp.exp(last*h)]),
                    ('sum.bounds', [alias, b**5*h/(mp.sqrt(mp.pi)*-mp.expm1(-5*h)), *rounding]),
                    ('sum.exponents', [mp.exp(2*first*h)*mp.expm1(h)/mp.expm1(3*h),
                                       *(mp.exp(2*q*h) for q in nodes)]),
                    ('sum.weights', [factor*mp.exp(first*h)/mp.expm1(h),
                                     *(factor*mp.exp(q*h) for q in nodes)])):
                d.words[member] = list(map(number, values))
        self.add('step below the request', numbers, finer)

        near = 'too far from each other'
        sites = d.numbers('set2.positions')[::2]
        check(len(sites) == 4 and min(d.ints('axis2.sites')) > 9, 'sites far from the center')
        for label, place, value in (('equal', 1, sites[0]), ('exchanged', 1, sites[2]),
                                    ('far apart', 3, sites[2]+11)):
            self.put('set2.positions', 2*place, number(value), near, name, f'sites {label}')
        self.add('box beyond the range', 'below the diagonal', lambda d: [
            d.words['set2.positions'].__setitem__(2*k, number(mpf(20+5*k))) for k in range(4)], name)
        self.add('sites moved together', 'from the first center', lambda d: [
            d.words['set2.positions'].__setitem__(2*k, number(v+150))
            for k, v in enumerate(sites)], name)

        # What the charges multiply.
        huge = f'1p{one.TOP[self.p]-1}'

        def grouped(d):
            words, n = d.words['set1.gaussian.values'], int(d.words['set1.gaussian.shape'][0])
            words[1] = words[n] = huge
            self.largest(d, 'set1.gaussian', 0, 0, n*n)
        self.add('grouped factors', 'times the charges', grouped, 'linear')

        def weight(d):
            for member, k in (('sum.has_request', 'sum.request'), ('errors.has_sum', 'errors.sum')):
                d.words[member] = ['0']
                d.names.remove(k)
            d.words['sum.weights'][0] = huge
        self.add('weight of the sum', 'times the charges', weight)


GROUPS = 'rebuild', 'short', 'extremes', 'real', 'objects', 'exports', 'refusals'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('probe')
    parser.add_argument('--precision', type=int, required=True, choices=sorted(TYPES))
    parser.add_argument('--line', required=True, help='line data of the checker of G1')
    parser.add_argument('--groups', nargs='+', choices=GROUPS, required=True)
    args = parser.parse_args()
    print(f'precision {args.precision}')
    for group in args.groups:
        mp.prec = 440 if args.precision > 53 else 180
        getattr(Export(args.probe, args.precision, args.line), group)()
    for label, ratio in sorted(one.WORST.items()):
        print(f'  {label}: {mp.nstr(ratio, 5)}')


if __name__ == '__main__':
    main()
