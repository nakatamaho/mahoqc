#!/usr/bin/env python3
"""Energies of He, H2, Be and LiH in the product basis, with records (G3, parts B and E).

Equations: GRH-EQ-002 to GRH-EQ-009 of docs/formulation/gausslet/gausslet-rhf.md; GRH-EQ-106 and
GRH-EQ-107 of docs/derivations/gausslet/gausslet-rhf.md; GCM-EQ-003 and CGS-EQ-001 for what a
request must give. Criteria: docs/verification/gausslet-rhf.md, "Which solution" and "Rows of the
promotion table". This is numerics, not symbolic proof.

This is a part of the checker of part B: starts, limits, rules of the history and stages of the
choice are those of solve_gausslet.py. It adds the energies that part E needs and records.

begin     a new run if the probe or its data have changed: old records are removed;
start     one start of one energy;
choice    the stages of the plan for one energy, from the records of its starts. An energy other
          than that of the point uses the smallest curvature of the point;
piece     arrays of the finer preparation in binary128 for every so many-th term of the sum, each
          number rounded once to binary64. The start of the energy `joint` puts them together;
variant   other positions, orders and starts against the point (part B);
repeat    repeated runs, factors made again from exported data, and four threads (part B);
screen    400 rows of the interaction, GRH-AS-001: reported, without a limit.

energies_rules_gausslet.py tests these functions on made-up records and on a small set. It is a
program of its own.

A record says to which system, strength, start, energy, request, programs and run it belongs, and
has the answers of the probe as printed: what the factors were made with, from the objects that did
the work, and the solution with its history. Every reader forms the numbers again from them by the
function that the writer used. No energy is compared with a reference here.

Common inputs are the amplitudes of the line, the definition of the map and the request.
Assumptions: charges, core sizes, strength, spacing and exponents positive, all real.
"""
import argparse
import base64
import contextlib
import hashlib
import io
import math
import os
import random
import resource
import time
from array import array
from pathlib import Path
from types import SimpleNamespace

from mpmath import mp, mpf

import complete_gausslet as complete
import determinant_gausslet as determinant
import integrate_gausslet as one
import product_gausslet as product
from determinant_gausslet import Setup
from integrate_gausslet import check, decode, encode, rounded, within
from product_gausslet import FULL_SUM, Request, Tokens
from solve_gausslet import (SEED, Results, Solved, System, Tools, Unresolved, choose,
                            numbers_only)

FINER = '1e-12', '150', '1.6e5'  # tolerance, range and largest node of the finer sum
# What each energy of part E has in place of that of the point, by the rows of the plan. `line`: the
# amplitudes of the binary128 line; `pieces`: arrays of the finer preparation.
ENERGIES = {
    'point': {},
    'finer': {'sums': FINER}, 'margin': {'sums': FINER, 'margin': '20'},
    'spacing': {'sums': FINER, 'spacing': '3'},
    'tolerance': {'sums': (FINER[0], *FULL_SUM[1:])},
    'range': {'sums': (FULL_SUM[0], FINER[1], FULL_SUM[2])},
    'node': {'sums': (*FULL_SUM[:2], FINER[2])},
    'halo': {'more': (4, 0)}, 'window': {'more': (0, 4)},
    'transfer': {'line': True}, 'joint': {'pieces': True}}
AT = {'0.28': tuple(ENERGIES), '0.35': ('point', 'finer', 'margin', 'spacing')}
MEMORY, SECONDS = complete.MEMORY, complete.SECONDS


def file_digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def digest_of(content):
    return hashlib.sha256(complete.canonical(content).encode()).hexdigest()


def binary(word):
    """The binary64 number next to a dyadic: a quotient of integers is rounded once."""
    digits, exponent = word.split('p')
    top, exponent = int(digits, 2), int(exponent)
    return float(top << exponent) if exponent >= 0 else top/(1 << -exponent)


def dyadic(v):
    """A binary64 number as the probe reads it."""
    if v == 0:
        return '0p0'
    top, bottom = v.as_integer_ratio()
    return f'{top:b}p{1-bottom.bit_length()}'


def checksum(values):
    """That of the probe: over the 64 bits of each number, zeros without their sign."""
    result = 0xcbf29ce484222325
    for bits in array('Q', array('d', values).tobytes()):
        result = (result ^ (0 if bits == 1 << 63 else bits))*0x100000001b3 & 0xffffffffffffffff
    return result


def packed(values):
    return base64.b64encode(array('d', values).tobytes()).decode()


def unpacked(text):
    result = array('d')
    result.frombytes(base64.b64decode(text, validate=True))
    return result


def line_words(text):
    """The words of a line up to the number of its first amplitude, that number, the amplitudes."""
    words, place = text.split(), 12
    place += 1+int(words[place])+4  # weighted errors, head of the fine table
    for _ in range(2):
        place += 1+int(words[place])
    first = int(words[place+2])
    check(len(words) == place+3+1-2*first, 'data of a line')
    return words[:place+2], first, words[place+3:]


class Quadrature:
    """One record of an array in the answer to `used`."""

    def __init__(self, t, pair=False):
        self.nodes, self.halo, self.window, self.halved = (t.int() for _ in range(4))
        self.step, self.scale, self.total = t.numbers(3)
        if pair:
            self.sharp, self.uniform, self.local = t.number(), t.int(), t.int()
        self.error = self.scale*self.total


def first_step(q, step):
    """The first step that belongs to an accepted one."""
    return 2*step if q.halved else step


class Used:
    """Answer to `used`: what the factors of a run were made with."""
    NAMES = 'weights', 'overlap', 'kinetic', 'gaussian', 'pair'

    def __init__(self, text):
        t = Tokens(text.split())
        self.types = t.int(), t.int()
        self.line = t.int(), t.int()  # first amplitude and checksum
        self.accuracy = [t.int() for _ in range(3)]
        terms = t.int()
        self.exponents, self.weights = t.numbers(terms), t.numbers(terms)
        self.axes = []
        for _ in range(3):
            place, first, last, centers = (t.int() for _ in range(4))
            self.axes.append(SimpleNamespace(
                set=place, sites=(first, last), centers=t.numbers(centers),
                cores=t.numbers(centers), strength=t.number(), spacing=t.number(),
                offset=t.number()))
        self.shape = [a.sites[1]-a.sites[0]+1 for a in self.axes]
        self.sets = []
        for place in range(1+max(a.set for a in self.axes)):
            n = self.shape[[a.set for a in self.axes].index(place)]
            x = SimpleNamespace(n=n, records={}, sums={})
            for name in self.NAMES[:4]:
                count = 1 if name == 'weights' else t.int()
                x.records[name] = [Quadrature(t) for _ in range(count)]
                x.sums[name] = t.int()
            x.overlap = [t.numbers(n) for _ in range(n)]
            x.records['pair'] = [Quadrature(t, True) for _ in range(t.int())]
            x.sums['pair'] = t.int()
            self.sets.append(x)
        t.end()

    def arrays(self):
        """Every record with the place that it has."""
        return {(s, name, k): q for s, x in enumerate(self.sets) for name in Used.NAMES
                for k, q in enumerate(x.records[name])}

    def metric(self):
        """The defect of the metric, from the overlaps and their errors."""
        defects = [max(mp.fsum(abs(v-(i == j)) for j, v in enumerate(row))
                       for i, row in enumerate(x.overlap))+x.n*x.records['overlap'][0].error
                   for x in (self.sets[a.set] for a in self.axes)]
        return mp.fprod(1+d for d in defects)-1

    def kinetic_error(self):
        return mp.fsum(self.sets[a.set].n*self.sets[a.set].records['kinetic'][0].error
                       for a in self.axes)

    def spans(self):
        """The range of the nodes of each array, which has all intervals and one more."""
        for (s, name, k), q in self.arrays().items():
            uniform = q.window == 0 or name == 'pair'
            sites = self.sets[s].n-1+2*q.halo
            check((q.halo > 0) == uniform, f'{name} {k}: halo')
            length = mpf(sites) if uniform else 2*q.window*first_step(q, q.step)
            check(abs((q.nodes-1)*q.step/length-1) < mpf(2)**-40, f'{name} {k}: nodes')


def finer_than(fine, usual, places):
    """The condition of the joint row: every array that both preparations form by the same rule has
    a smaller accepted step in the finer one, and neither its halo nor its window, in the scaled
    distance, is shorter. `places`: the term of the usual sum for each term of the finer one."""
    found = {'step': 0, 'other rule': 0}
    check([x.n for x in fine.sets] == [x.n for x in usual.sets], 'sets of the finer preparation')
    for (s, name, k), a in fine.arrays().items():
        x, count = usual.sets[s].records, len(places)
        k = k if name not in ('gaussian', 'pair') else \
            places[k % count]+k//count*len(usual.exponents)
        b = x[name][k]
        label = f'finer preparation, set {s}, {name} {k}'
        if name != 'pair' and (a.window == 0) != (b.window == 0):
            found['other rule'] += 1
            continue
        steps = [(a.step, b.step)]
        if a.window and b.window:
            sharp = [(q.sharp if name == 'pair' else q.step) for q in (a, b)]
            steps.append(tuple(sharp))
            ends = [q.window*first_step(q, v) for q, v in zip((a, b), sharp)]
            if not ends[0] >= ends[1]:
                raise complete.Unresolved(f'{label}: shorter window')
        if not all(v < w for v, w in steps):
            raise complete.Unresolved(f'{label}: step not smaller')
        if not a.halo >= b.halo:
            raise complete.Unresolved(f'{label}: shorter halo')
        found['step'] += 1
    return found


def same_but(used, point, energy):
    """The rows of halo, window and transfer: all steps, halos and windows are those of the point,
    but for four more sites or four more nodes. A pair factor of which only the added nodes need
    rule V has a window with the larger halo and none at the point."""
    a, b = used.arrays(), point.arrays()
    check(set(a) == set(b), f'{energy}: arrays')
    more = {'halo': (4, 0), 'window': (0, 4), 'transfer': (0, 0)}[energy]
    for key, q in a.items():
        p = b[key]
        window = p.window+(more[1] if p.window else 0)
        if energy == 'halo' and key[1] == 'pair' and p.window == 0 < q.window:
            check(p.local == 0 <= q.local <= q.nodes-p.nodes, f'{energy}: {key}: rule V inside')
            window = q.window
        want = p.halo+(more[0] if p.halo else 0), window, p.halved, p.step
        have = q.halo, q.window, q.halved, q.step
        check(have == want, f'{energy}: {key}: {", ".join(mp.nstr(mpf(v), 6) for v in have)} in '
              f'place of {", ".join(mp.nstr(mpf(v), 6) for v in want)}')
        if 'sharp' in vars(q):
            check(q.sharp == p.sharp, f'{energy}: {key}, step of rule V')


def with_conversion(error, moved):
    """The error of a preparation and that of its conversion, rounded up to 40 bits."""
    return rounded((error+moved)*(1+mpf(2)**-36), 40)


class KeptTools(Tools):
    """`Tools` for one energy of part E, which keeps every further solution with its answers."""

    def __init__(self, system, name, strength, energy, labels, given):
        self.energy, self.further = energy, {}
        super().__init__(system, name, strength, labels, given)

    def beginning(self):
        # Distances and parity need the shape only, so the arrays need not be those of the energy.
        plan = self.system.request(self.name, self.strength, self.energy).words()
        return [plan, ['prepare' if self.given is None else 'one-body']]

    def file(self, label):
        return self.system.file(self.name, self.strength, label, self.energy)

    def kept(self, label, data):
        self.further[label], self.files[label] = data, self.file(label)
        return self.system.solution(data, self.name, self.strength, label, self.energy).record

    def escape(self, anchor):
        head = [['load', anchor, self.files[anchor]],
                self.system.curvature(self.name, anchor, self.occupied),
                ['displace', 'escape', anchor, encode(mpf(1)/4)]]
        return self.kept('escape', self.system.made(
            self.name, self.strength, 'escape', self.energy, head))

    def fourth(self):
        return self.kept('S4', self.system.made(self.name, self.strength, 'S4', self.energy))


class Replay:
    """The answers of a record in the place of the probe."""

    def __init__(self, answers, further, given):
        self.answers, self.further, self.given = answers, further, given

    def answer(self, *question):
        return Tools.value(question[0], self.answers[' '.join(question)].split())

    def curvature(self, a):
        return self.answer('curvature', a) if self.given is None else self.given

    def distance(self, a, b):
        return mpf(0) if a == b else self.answer('distance', *sorted((a, b)))

    def odd(self, a):
        return self.answer('odd', a)

    def escape(self, _):
        return self.further['escape'].record

    def fourth(self):
        return self.further['S4'].record


class Keeping:
    """Records of the groups of one program, by the rules of part C of G2. `kept` has the folder
    with the present run, `read` what was read before."""

    @staticmethod
    def place(group):
        return 'passed-'+group.replace(':', '-').replace(',', '')

    def keep(self, group, question, data, start):
        """The record of a group that has passed within the limits of one test."""
        content = {'seconds': time.monotonic()-start, 'data': data, 'GiB': sum(
            resource.getrusage(who).ru_maxrss for who in (
                resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN))/2**20}
        print(f'  {group}: {content["seconds"]:.0f} s, at most {content["GiB"]:.2f} GiB')
        self.within_limits(content)
        self.kept.write(self.place(group), {'group': group, 'question': question}, content)

    @staticmethod
    def within_limits(content):
        check(set(content) == {'seconds', 'GiB', 'data'}, 'content')
        for name, limit in ('seconds', SECONDS), ('GiB', MEMORY):
            value = content[name]
            check(type(value) in (int, float) and math.isfinite(value) and value >= 0, name)
            if value > limit:
                raise complete.Unresolved(f'{value} {name}')

    def evidence(self, group, question, validate):
        """What `validate` makes of the data of a record, once for each group."""
        if group not in self.read:
            def whole(content):
                self.within_limits(content)
                with contextlib.redirect_stdout(io.StringIO()):
                    return validate(content['data'])
            self.read[group] = self.kept.read(self.place(group), {
                'group': group, 'question': question}, whole)
        return self.read[group]


class Energies(Keeping, System):
    """The four systems with records, at the point and for the further energies of part E."""
    # Processes for the finer preparation of one system, each with every so many-th term.
    PIECES = {'He': 8, 'Be': 8, 'H2': 20, 'LiH': 24}
    FINE = 113, 68  # bits of the type and of the goal

    def __init__(self, arguments):
        super().__init__(arguments.probe, arguments.precision, arguments.line, {},
                         arguments.records)
        self.fine_line = arguments.fine_line
        self.kept = Results(arguments.records, [
            arguments.probe, arguments.line, *([self.fine_line] if self.fine_line else [])])
        self.read, self.texts, self.plans = {}, {}, {}

    def begin(self):
        """A new run for a changed program. Nothing of an earlier one stays."""
        if self.kept.begin():
            for path in Path(self.records).glob('gausslet-rhf-*.bin'):
                path.unlink()

    # Requests --------------------------------------------------------------------------------

    def labels(self, name, energy):
        """The starts that are always run: S3 at the point only."""
        return self.STARTS[name] if energy == 'point' else ('S1', 'S2')

    def file(self, name, strength, label, energy):
        return self.path(name, strength, f'{label}-{energy}', 'bin')

    def request(self, name, strength, energy):
        check(energy in AT.get(strength, ()), f'{name}, {strength}: energy {energy}')
        return self.wanted(self.MOLECULES[name], strength, **{
            k: v for k, v in ENERGIES[energy].items() if k not in ('line', 'pieces')})

    def head(self, name, strength, energy, numbers=True):
        """Commands that give the factors, and the same for the question of a record, where a
        digest takes the place of arrays."""
        first = self.request(name, strength, energy).words()
        if energy != 'joint':
            return [first, ['prepare']], [first, ['prepare']]
        whole = self.assembled(name, strength)
        marks = [first, ['declare', whole.digest], ['sites', whole.digest]]
        return [first, *whole.commands()] if numbers else marks, marks

    def line_of(self, energy):
        """The text of the line, for the transfer with the amplitudes of the binary128 line."""
        transfer = 'line' in ENERGIES[energy]
        if transfer not in self.texts:
            text = Path(self.line).read_text()
            if transfer:
                check(self.fine_line, 'no binary128 line')
                front = line_words(text)[0]
                _, first, amplitudes = line_words(Path(self.fine_line).read_text())
                text = ' '.join([*front, str(first), *amplitudes])
            self.texts[transfer] = text
        return self.texts[transfer]

    @staticmethod
    def line_mark(text, p):
        """First amplitude and checksum of the amplitudes, as `used` prints them."""
        _, first, amplitudes = line_words(text)
        if p > 53:  # rounded twice, as in the probe
            with mp.workprec(600):
                amplitudes = [encode(rounded(decode(w), p)) for w in amplitudes]
        return first, checksum(map(binary, amplitudes))

    def used_content(self, used, name, strength, energy):
        """What a run has used against the request and the plan of part E."""
        request = self.request(name, strength, energy)
        p = self.p
        check(used.types == (p, max(p, 53)), 'types')
        check(used.line == self.line_mark(self.line_of(energy), p), 'line')
        check(used.accuracy == [request.bits, *request.more], 'accuracy')
        self.sum_content(used, request)
        self.maps_content(used, request, p)
        if energy != 'joint':
            used.spans()
            return
        whole = self.assembled(name, strength)
        for x, own in zip(used.sets, whole.sets, strict=True):
            for part in Used.NAMES:
                check(x.sums[part] == own.sums[part], f'joint: values of {part}')
                errors = [q.error for q in x.records[part]]
                check(errors == own.errors[part], f'joint: errors of {part}')

    def sum_content(self, used, request):
        """Exponents and weights by the own formula, as in part C of G2."""
        tolerance, reach, last = request.sums
        with mp.workprec(180):
            step = mp.log(used.exponents[-1]/used.exponents[1])/(2*(len(used.exponents)-2))
            own = complete.own_sum(tolerance, reach, last, step)
            check(len(own.weights) == len(used.weights), 'terms of the sum')
            for found, want in ((used.exponents, own.exponents), (used.weights, own.weights)):
                check(all(abs(a/b-1) <= 8*mpf(2)**-53 for a, b in zip(found, want)), 'sum')

    def maps_content(self, used, request, p):
        """Centers, cores, strength, spacing, offset and sites of the axes."""
        with mp.workprec(max(180, p+80)):
            close = 8*mpf(2)**-p
            cores = [request.core*request.strength/z for z in request.charges]
            for axis, a in enumerate(used.axes):
                made = {}
                for k in sorted(range(len(cores)), key=lambda k: cores[k]):
                    made.setdefault(request.nuclei[k][1][axis], cores[k])
                check(a.centers == list(made) and a.spacing == request.spacing, 'centers')
                check(all(abs(c/d-1) <= close for c, d in zip(a.cores, made.values(),
                                                              strict=True)), 'cores')
                strength = request.strength
                if len(made) == 2:  # GCM-EQ-003
                    far = abs(a.centers[0]-a.centers[1])
                    whole = mp.fsum(mp.asinh(far/c) for c in made.values())
                    strength = whole/(mp.ceil(far/a.spacing+whole/strength)-far/a.spacing)
                check(a.strength == strength if len(made) == 1 else
                      abs(a.strength/strength-1) <= 64*close, 'strength')
                mapping = one.Map(p, a.centers, a.cores, a.strength, a.spacing, a.offset)
                check(all(abs(mapping.u(c)-mp.nint(mapping.u(c))) < mpf(2)**-44
                          for c in a.centers), 'nuclei on sites')
                sites = tuple(request.sites[axis]) if request.sites is not None else (
                    mp.ceil(mapping.u(min(a.centers)-request.margin)),
                    mp.floor(mapping.u(max(a.centers)+request.margin)))
                check(a.sites == sites, 'sites')

    # One start -------------------------------------------------------------------------------

    def settings(self, name, label, energy):
        """Commands of the solver after the factors."""
        limit = {} if energy == 'point' else {'updates': 40}
        return self.commands(name, label, [] if label == 'escape' else None, **limit)

    def made(self, name, strength, label, energy, before=()):
        """One solution by the probe: the answers that a record keeps, with a digest of the file
        that has the orbitals. Nothing of an earlier run stays."""
        path = self.file(name, strength, label, energy)
        path.unlink(missing_ok=True)
        head = self.head(name, strength, energy)[0]
        kept, self.text = self.text, self.line_of(energy)
        try:
            rows = self.good([*head, ['used'], *before, *self.settings(name, label, energy),
                              ['save', label, path]])
        finally:
            self.text = kept
        return {'plan': ' '.join(rows[0]), 'used': ' '.join(rows[len(head)]),
                'solution': ' '.join(rows[-2]),
                'orbitals': file_digest(path) if path.exists() else None}

    def solution(self, data, name, strength, label, energy):
        """The only place where a solution becomes numbers: the test that writes a record and every
        one that reads it come through here. The numbers follow from the printed answer, and the
        history, the counts and the sizes must obey the rules of part B."""
        check(set(data) == {'plan', 'used', 'solution', 'orbitals'}, 'content')
        plan = Setup(data['plan'].split(), [z for z, _ in self.MOLECULES[name]])
        used = Used(data['used'])
        self.used_content(used, name, strength, energy)
        check((plan.shape, plan.sets, plan.exponents, plan.weights) == (
            used.shape, [a.set for a in used.axes], used.exponents, used.weights), 'plan')
        self.settings(name, label, energy)  # what was asked
        x, r = self.report(f'{name}, {strength}, {label}, {energy}', data['solution'].split(),
                           data['plan'].split(), self.MOLECULES[name])
        check((data['orbitals'] is None) == (not x.present), 'orbitals of a solution')
        if x.present:
            check(file_digest(self.file(name, strength, label, energy)) == data['orbitals'],
                  'file of the orbitals')
            count = range(x.occupied)
            levels = mp.fsum(map(abs, mp.eigsy(mp.matrix(
                [[(x.epsilon[a][b]+x.epsilon[b][a])/2 for a in count] for b in count]),
                eigvals_only=True)))
            check(self.computed(x.parts) == x.total, 'energy: not the sum of the parts')
            # Two of the five fields follow from what the run has used, GRH-EQ-107.
            metric = used.metric()
            for part, value, own in (
                    ('kinetic', x.fields[0], 2*x.occupied*(1+metric)*used.kinetic_error()),
                    ('metric', x.fields[2], metric*(x.parts[2]+2*levels)),
                    ('arrays', x.arrays, mp.fsum(x.fields[:5]))):
                check(0 <= value/own-1 <= determinant.NARROW, f'field {part}')
        return SimpleNamespace(record=r, solved=x, used=used, data=data)

    def start_key(self, name, strength, label, energy):
        check(label in self.labels(name, energy), f'{name}: start {label} of {energy}')
        with contextlib.redirect_stdout(io.StringIO()):  # it names the seed each time
            commands = [*self.head(name, strength, energy, False)[1],
                        *self.settings(name, label, energy)]
        return f'start:{name}:{strength}:{label}:{energy}', {
            'system': name, 'strength': strength, 'start': label, 'energy': energy,
            'line': 'amplitudes of binary128' if 'line' in ENERGIES[energy] else 'binary64',
            'commands': [[str(w) for w in c] for c in commands]}

    def start(self, name, strength, label, energy='point'):
        """One start, tested and kept for the choice."""
        begin = time.monotonic()
        group, question = self.start_key(name, strength, label, energy)
        data = self.made(name, strength, label, energy)
        found = self.solution(data, name, strength, label, energy)
        check(label != 'S1' or found.solved.outcome == 'converged',
              f'{name}: {found.solved.outcome}')
        self.keep(group, question, data, begin)

    def begun(self, name, strength, label, energy):
        return self.evidence(*self.start_key(name, strength, label, energy), lambda data: (
            self.solution(data, name, strength, label, energy)))

    # The choice ------------------------------------------------------------------------------

    def choice_key(self, name, strength, energy, starts, point):
        """The question of a choice: exactly these solutions, and the choice at the point whose
        curvature is used."""
        return f'choice:{name}:{strength}:{energy}', {
            'system': name, 'strength': strength, 'energy': energy,
            'point': point and point.digest,
            'starts': {label: digest_of(x.data) for label, x in starts.items()}}

    def evidence_for_choice(self, name, strength, energy):
        starts = {label: self.begun(name, strength, label, energy)
                  for label in self.labels(name, energy)}
        point = None if energy == 'point' else self.chosen(name, strength)
        return starts, point

    def choice(self, name, strength, starts, energy='point'):
        """The stages of the plan for one energy. `starts` are those that have a test; an
        unresolved energy leaves no record."""
        begin = time.monotonic()
        check(tuple(starts.split(',')) == self.labels(name, energy), f'{name}: starts {starts}')
        found, point = self.evidence_for_choice(name, strength, energy)
        records = {label: x.record for label, x in found.items()}
        for label, x in found.items():
            r = x.record
            energy_ = 'no energy' if r.energy is None else (
                f'E = {mp.nstr(r.energy, 13)}, above S1 by '
                f'{mp.nstr(r.energy-records["S1"].energy, 4)} hartree')
            print(f'  {label}: {x.solved.outcome} {x.solved.reason}, {energy_}')
        tools = KeptTools(self, name, strength, energy, {
            label: r for label, r in records.items() if r.outcome == 'converged'},
            point and point.curvature)
        try:
            choose(records, tools)
        except Unresolved as stage:
            raise complete.Unresolved(
                f'{name}, {strength}, {energy}: stage "{stage}"') from None
        data = {'answers': tools.answers, 'further': tools.further}
        x = self.decided(data, name, strength, energy, found, point)
        print(f'  {name}, {strength}, {energy}: {x.label} chosen, lambda_1 = '
              f'{mp.nstr(x.curvature, 6)} hartree, E = {mp.nstr(x.record.energy, 13)}, c = '
              f'{mp.nstr(x.record.allowance(x.curvature), 3)}, u_E = '
              f'{mp.nstr(x.record.arrays, 3)}')
        self.keep(*self.choice_key(name, strength, energy, found, point), data, begin)

    def decided(self, data, name, strength, energy, starts, point):
        """The stages once more on the kept answers, for the writer and for every reader."""
        check(set(data) == {'answers', 'further'}, 'content')
        check(set(data['further']) <= {'S4', 'escape'}, 'further solutions')
        further = {label: self.solution(x, name, strength, label, energy)
                   for label, x in data['further'].items()}
        try:
            label, curvature = choose({k: x.record for k, x in starts.items()}, Replay(
                data['answers'], further, point and point.curvature))
        except Unresolved as stage:
            raise complete.Unresolved(f'stage "{stage}"') from None
        found = {**starts, **further}[label]
        if energy in ('halo', 'window', 'transfer'):
            for x in (*starts.values(), *further.values()):
                same_but(x.used, point.used, energy)
        return SimpleNamespace(label=label, curvature=curvature, digest=digest_of(data),
                               file=self.file(name, strength, label, energy), **vars(found))

    def chosen(self, name, strength, energy='point'):
        """The chosen solution of an energy from the records."""
        starts, point = self.evidence_for_choice(name, strength, energy)
        return self.evidence(*self.choice_key(name, strength, energy, starts, point), lambda data: (
            self.decided(data, name, strength, energy, starts, point)))

    # The finer preparation -------------------------------------------------------------------

    def fine_probe(self):
        check(self.fine_line, 'no binary128 line')
        return product.Product(self.probe, self.FINE[0], self.fine_line)

    def piece_key(self, name, strength, k):
        """Every so many-th term, in the wide type with the finer goal. All numbers of the request
        are the binary64 ones, so the problem is the same; the weights of the sum have no part."""
        k = int(k)
        usual = self.request(name, strength, 'joint')
        if (name, strength) not in self.plans:
            self.plans[name, strength] = Setup(self.good([usual.words()])[0], usual.charges)
        plan = self.plans[name, strength]
        places = list(range(len(plan.exponents)))[k::self.PIECES[name]]
        check(0 <= k < self.PIECES[name] and places, 'number of the piece')
        fine = Request(self.FINE[0], usual.nuclei, strength=usual.strength, core=usual.core,
                       spacing=usual.spacing, margin=usual.margin, sites=usual.sites,
                       alignment=usual.alignment, more=usual.more, bits=self.FINE[1],
                       sums=usual.sums)
        words = [encode(plan.exponents[q]) for q in places]
        commands = [fine.words(), ['sum', len(words), *words, len(words), *['1p0']*len(words)],
                    ['prepare'], ['used'], ['arrays'], ['sites']]
        return f'piece:{name}:{strength}:{k}', {
            'system': name, 'strength': strength, 'piece': k, 'pieces': self.PIECES[name],
            'commands': [[str(w) for w in c] for c in commands]}, fine, plan, places

    def piece(self, name, strength, k):
        """The arrays of all axes for some terms, each number rounded once to binary64."""
        begin = time.monotonic()
        group, question, fine, plan, places = self.piece_key(name, strength, k)
        rows = self.fine_probe().good(question['commands'])
        used, t, sets = Used(' '.join(rows[3])), iter(rows[4]), []
        for x in used.sets:
            kept = {}
            for part in Used.NAMES:
                count = 1 if part == 'weights' else int(next(t))
                size = x.n if part == 'weights' else x.n**2
                if part != 'weights':  # its errors come after the values
                    self.errors_of(t, x.records[part])
                numbers, moved = array('d'), []
                for _ in range(count):
                    words = [next(t) for _ in range(size)]
                    values = list(map(binary, words))
                    with mp.workprec(2*self.FINE[0]+60):
                        moved.append(encode(rounded(max(
                            abs(decode(w)-mpf(v)) for w, v in zip(words, values)), 40)))
                    numbers.extend(values)
                if part == 'weights':
                    self.errors_of(t, x.records[part])
                kept[part] = [packed(numbers), moved]
            sets.append(kept)
        check(next(t, None) is None, 'arrays of the probe')
        t, sites = Tokens(rows[5]), []
        for _ in range(3):
            sites.append(packed([binary(next(t.words)) for _ in range(t.int())]))
        t.end()
        data = {'used': ' '.join(rows[3]), 'sets': sets, 'sites': sites}
        self.piece_content(data, fine, plan, places)
        halved = sum(q.halved for q in used.arrays().values())
        print(f'  {group}: {len(places)} terms, {halved} of {len(used.arrays())} arrays with half '
              'the step')
        self.keep(group, question, data, begin)

    @staticmethod
    def errors_of(t, records):
        """The errors in the answer to `arrays` are those of `used`."""
        for q in records:
            check((decode(next(t)), decode(next(t))) == (q.total, q.scale), 'records of an array')

    def piece_content(self, data, fine, plan, places):
        """A piece as it is written and read: what was used against the request, the sum, the maps
        and sites, and the values against the checksums of the probe."""
        check(set(data) == {'used', 'sets', 'sites'} and len(data['sites']) == 3, 'content')
        used, bits = Used(data['used']), self.FINE[0]
        check(used.types == (bits, bits) and used.accuracy == [
            self.FINE[1], *fine.more], 'preparation')
        if self.fine_line not in self.texts:
            self.texts[self.fine_line] = self.line_mark(Path(self.fine_line).read_text(), bits)
        check(used.line == self.texts[self.fine_line], 'line')
        check(used.exponents == [plan.exponents[q] for q in places], 'terms of the piece')
        self.maps_content(used, fine, bits)
        used.spans()
        check((used.shape, [a.set for a in used.axes]) == (plan.shape, plan.sets), 'axes')
        sets = []
        for x, given in zip(used.sets, data['sets'], strict=True):
            check(set(given) == set(Used.NAMES), 'arrays')
            own = SimpleNamespace(n=x.n, values={}, errors={})
            for part, (text, moved) in given.items():
                values, records = unpacked(text), x.records[part]
                size = x.n if part == 'weights' else x.n**2
                check(len(values) == size*len(records) and len(moved) == len(records), 'length')
                check(checksum(values) == x.sums[part], f'values of {part}')
                own.values[part], own.errors[part] = values, []
                for k, (q, word) in enumerate(zip(records, moved)):
                    most = max(map(abs, values[k*size:(k+1)*size]))
                    # At most half a unit of the largest number, or of the smallest one of the type.
                    check(0 <= decode(word) <= mpf(2)**-53*most+mpf(2)**-1074, 'conversion')
                    own.errors[part].append(with_conversion(q.error, decode(word)))
            sets.append(own)
        sites = [unpacked(text) for text in data['sites']]
        check([len(x) for x in sites] == plan.shape, 'sites')
        return SimpleNamespace(used=used, sets=sets, sites=sites, places=places,
                               digest=digest_of(data))

    def assembled(self, name, strength):
        """The arrays of all pieces in their places, which must be finer than those of the point.
        What does not depend on the terms must be the same in every piece."""
        key = f'arrays:{name}:{strength}'
        if key in self.read:
            return self.read[key]
        point, pieces = self.begun(name, strength, 'S1', 'point').used, []
        for k in range(self.PIECES[name]):
            group, question, fine, plan, places = self.piece_key(name, strength, k)
            pieces.append(self.evidence(group, question, lambda data: (
                self.piece_content(data, fine, plan, places))))
        self.read[key] = joined(point, pieces)
        return self.read[key]

    # Invariances -----------------------------------------------------------------------------

    def variant(self, case):
        """Another position, order or start, against S1 with the strength 0.35."""
        name, nuclei = self.VARIANTS[case]
        strength = '0.35'
        point = self.chosen(name, strength)
        check(point.label == 'S1', f'{name}: {point.label} is chosen')
        if case == 'translation':
            nuclei = [(z, [rounded(mpf(a), self.p)+mpf(b) for a, b in zip(x, self.DYADIC)])
                      for z, x in self.MOLECULES[name]]
        pairs = self.FUNCTIONS[name]
        if case == 'order':
            pairs = [(1-a, z) for a, z in pairs]
        plain = ['start', 'S1', len(pairs)]
        for nucleus, exponent in pairs:
            plain += [nucleus, encode(mpf(exponent)), encode(mpf(1)), *['0p0']*9]
        first = [plain]
        if case == 'rotation':  # a reflection that mixes all three functions
            first.append(['turn', 'S1', 'S1', 3, *map(encode, (mpf(1), mpf(-2), mpf(3)))])
        rows = self.good([*self.full(nuclei, strength), *self.commands(
            name, 'S1', first), ['load', 'old', self.file(name, strength, 'S1', 'point')]] +
            ([['distance', 'S1', 'old']] if case == 'rotation' else []))
        x, r = self.report(f'{name}, {case}', rows[2+len(first)], rows[0], nuclei)
        check(x.outcome == 'converged', f'{case}: {x.outcome}')
        old, curvature = point.record, point.curvature
        limit = mp.fsum(y.arrays+y.energy_rounding+2*y.residual**2/curvature for y in (r, old))
        within(f'energy, {case}', r.energy-old.energy, limit)
        print(f'  {case}: energy differs by {mp.nstr(r.energy-old.energy, 3)} hartree, limit '
              f'{mp.nstr(limit, 3)}')
        if case == 'rotation':
            within('occupied space, rotation of the start', decode(rows[-1][0]),
                   4*(r.residual+old.residual)/curvature)

    def repeat(self):
        """The same bits from a second run and from factors made again from exported data, with
        one thread; the same energy with four threads of the back end."""
        name, found = 'H2', []
        for threads in (1, 4):
            os.environ['OPENBLAS_NUM_THREADS'] = str(threads)
            ask, = self.commands(name, 'S1')
            commands = [*self.full(self.MOLECULES[name], '0.35'), ask]
            kept = ['orbitals', 'S1']
            commands.append(kept)
            if threads == 1:
                commands += [ask, kept, ['rebuild'], ask, kept]
            answers = self.good(commands)
            rows, orbitals = ([row for command, row in zip(commands, answers) if command[0] == word]
                              for word in ('solve', 'orbitals'))
            check(len(rows) == len(orbitals) == (3 if threads == 1 else 1), 'runs')
            for row, c in zip(rows[1:], orbitals[1:]):
                check(numbers_only(row) == numbers_only(rows[0]) and c == orbitals[0],
                      'another run gives other bits')
                Solved(row)  # for its use of memory
            check(len(orbitals[0]) > 1000, 'orbitals')
            found.append(self.report(f'{name}, {threads} threads', rows[0], answers[0],
                                     self.MOLECULES[name])[1])
        one_, four = found
        curvature = self.chosen(name, '0.35').curvature
        within('energy with four threads', one_.energy-four.energy, mp.fsum(
            y.energy_rounding+2*y.residual**2/curvature for y in found))

    # Reported --------------------------------------------------------------------------------

    def screen(self, name):
        """GRH-AS-001 on 400 rows of the interaction at the point: a screen, without a limit."""
        source = random.Random(f'{SEED} screen {name}')
        head = self.head(name, '0.28', 'point')[0]
        functions = math.prod(Setup(self.good(head[:1])[0], [
            z for z, _ in self.MOLECULES[name]]).shape)
        sites = sorted(source.sample(range(functions), 400))
        t = Tokens(self.good([*head, ['signs', 400, *sites]])[-1])
        count, elements, negative = (t.int() for _ in range(3))
        least, most = t.numbers(2)
        t.end()
        check((count, elements) == (400, 400*functions), 'rows')
        print(f'  {name}: {negative} of {elements} elements of 400 rows are negative; smallest '
              f'{mp.nstr(least, 4)}, largest {mp.nstr(most, 4)} hartree. A screen only')


def joined(point, pieces):
    """`Energies.assembled` for what the point has used and all pieces."""
    terms, found = len(point.exponents), {'step': 0, 'other rule': 0}
    check(sorted(q for x in pieces for q in x.places) == list(range(terms)), 'terms of the pieces')
    first = pieces[0]
    for x in pieces:
        check(x.used.axes == first.used.axes and x.sites == first.sites, 'axes of the pieces')
        for a, b in zip(x.sets, first.sets, strict=True):
            for part in Used.NAMES[:3]:
                check(a.values[part] == b.values[part] and a.errors[part] == b.errors[part],
                      f'{part} of the pieces')
        for part, count in finer_than(x.used, point, x.places).items():
            found[part] += count
    sets = []
    for s, x in enumerate(first.sets):
        size = x.n**2
        own = SimpleNamespace(values={k: x.values[k] for k in Used.NAMES[:3]},
                              errors={k: x.errors[k] for k in Used.NAMES[:3]})
        for part in Used.NAMES[3:]:
            count = len(point.sets[s].records[part])
            values, errors = [None]*count, [None]*count
            for piece in pieces:
                y = piece.sets[s]
                for k, error in enumerate(y.errors[part]):
                    center, term = divmod(k, len(piece.places))
                    place = piece.places[term]+center*terms
                    check(values[place] is None, 'a matrix twice')
                    values[place], errors[place] = y.values[part][k*size:(k+1)*size], error
            check(None not in values, 'a matrix is missing')
            own.values[part], own.errors[part] = array('d'), errors
            for some in values:
                own.values[part].extend(some)
        own.sums = {part: checksum(values) for part, values in own.values.items()}
        sets.append(own)

    def commands():
        """The arrays for the public constructor of the factors."""
        words = ['declare']
        for x in sets:
            words += [len(x.values['weights']), *map(dyadic, x.values['weights']),
                      encode(x.errors['weights'][0])]
            for part in Used.NAMES[1:]:
                words += [len(x.values[part]), *map(dyadic, x.values[part]), len(x.errors[part]),
                          *map(encode, x.errors[part])]
        return [words, ['sites', *(w for x in first.sites for w in (len(x), *map(dyadic, x)))]]
    print(f'  finer preparation: {found["step"]} arrays with a smaller step, {found["other rule"]} '
          'by another rule than at the point')
    return SimpleNamespace(sets=sets, commands=commands, counts=found, digest=digest_of(
        [x.digest for x in pieces]))


GROUPS = {'begin': 0, 'start': (3, 4), 'choice': (3, 4), 'piece': 3, 'variant': 1, 'repeat': 0,
          'screen': 1}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('probe')
    parser.add_argument('--line', required=True, help='line data of the checker of G1')
    parser.add_argument('--fine-line', help='the same in binary128, for the finer preparation')
    parser.add_argument('--records', default='.', help='folder of the records')
    parser.add_argument('--group', required=True, metavar='GROUP[:ARGUMENT...]',
                        help=', '.join(GROUPS))
    args = parser.parse_args()
    args.precision = 53
    name, *rest = args.group.split(':')
    counts = GROUPS.get(name, ())
    check(len(rest) in (counts if isinstance(counts, tuple) else (counts,)),
          f'unknown group {args.group}')
    mp.prec, status = 180, 0
    # First of all the old record goes, so that no failure can leave it.
    if name in ('start', 'choice') and len(rest) == 3:
        rest.append('point')
    parts = rest if name != 'choice' else [*rest[:2], rest[3]]
    if name != 'begin':
        old = Energies.place(':'.join([name, *parts]))
        (Path(args.records)/f'{old}.json').unlink(missing_ok=True)
    try:
        job = Energies(args)
        if name != 'begin':
            job.kept.open()
        getattr(job, name)(*rest)
    except complete.Unresolved as reason:  # evidence is missing, which is no fault
        print(f'UNRESOLVED {args.group}: {reason}')
        status = 3
    for label, ratio in sorted(one.WORST.items()):
        print(f'  {label}: {mp.nstr(ratio, 5)}')
    return status


if __name__ == '__main__':
    raise SystemExit(main())
