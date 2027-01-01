#!/usr/bin/env python3
"""Shares of the error of the closed-shell energies: the rows of the promotion table (G3, part E).

Equations: GRH-EQ-011 of docs/formulation/gausslet/gausslet-rhf.md with its table of the shares;
GRH-EQ-106 of docs/derivations/gausslet/gausslet-rhf.md and GPB-EQ-114 for the metric. Criteria:
docs/verification/gausslet-rhf.md, "Rows of the promotion table", whose limits are frozen since
2026-12-24. This is numerics, not symbolic proof.

begin        a new run of this part if the probe has changed: old records are removed;
rules        the rows, their sums, limits and outcomes, and the complete table on made-up numbers;
metric       the two rows of the metric for the orbitals C_d of part D, and the change of the
             energy to them;
table        all rows of He, H2, Be and LiH at both strengths, the outcomes and the smoothness.
             This is the only place where an energy of the gausslet line meets a reference energy.

Every number comes from the records of the program that made it and is read by that program, in a
process of its own, with all tests of that program: the energies by energies_gausslet.py, the error
of the diagonal rule by relax_gausslet.py, which forms its total again from the other records, and
the reference by reference_gausslet.py, which evaluates its acceptance again. Here all numbers are
fractions, so no sum and no comparison with a limit rounds.

A share is `passed` or `failed` against its limit, or `unresolved` if a number for it is missing.
At the strength 0.28 the test passes only if all shares have passed; at 0.35 the outcomes are
reported, and the rest is not formed.
Assumptions: those of the programs that are read.
"""
import argparse
import contextlib
import io
import json
import random
import subprocess
import sys
import tempfile
import time
from datetime import datetime
from fractions import Fraction
from pathlib import Path
from types import SimpleNamespace

from mpmath import mp, mpf

import determinant_gausslet as determinant
import energies_gausslet as energies
import solve_gausslet as solve
from complete_gausslet import Unresolved, exact
from determinant_gausslet import inner
from energies_gausslet import AT, Keeping, Used
from integrate_gausslet import check, decode, encode
from product_gausslet import Tokens

LIMITS = {'basis and box': Fraction(4, 10000), 'diagonal rule': Fraction(4, 10000),
          'rest': Fraction(2, 10000)}  # hartree, frozen
SYSTEMS = 'He', 'H2', 'Be', 'LiH'
STRENGTHS = '0.28', '0.35'
NUMBERS = solve.Record.NUMBERS  # energy, residual, arrays, energy_rounding, residual_rounding
ALONE = 'tolerance', 'range', 'node', 'halo', 'window', 'joint', 'transfer'  # rows of changes
ARRAYS = 'halo', 'window', 'transfer', 'joint'  # whose change the estimate of the arrays covers
FOLDER = Path(__file__).resolve().parent


# The rows ---------------------------------------------------------------------------------------

def missing(name):
    raise Unresolved(f'no {name}')


class Case:
    """The evidence for one system and strength, all numbers fractions or None: `curvature`, the
    smallest one of the point; `energies`, a record with NUMBERS for each energy; `error`,
    `uncertainty`, `relaxation` and `outward` of part D; `reference` and `doubt` of part C;
    `normalization`, `form` and `moved` of the test `metric`."""

    def __init__(self, **parts):
        self.__dict__.update(parts)

    def number(self, name):
        value = getattr(self, name)
        return missing(name) if value is None else value

    def energy(self, name):
        x = self.energies.get(name)
        if x is None or any(getattr(x, part) is None for part in NUMBERS):
            missing(f'energy {name}')
        return x

    def allowance(self, name):
        """c(E): the rounding, and the estimate of the convergence with half of the curvature."""
        x, curvature = self.energy(name), self.number('curvature')
        if curvature <= 0:
            missing('positive curvature')
        return x.energy_rounding+2*(x.residual+x.residual_rounding)**2/(curvature/2)

    def total_doubt(self, name):
        """u(E) = u_E(E) + c(E)."""
        return self.energy(name).arrays+self.allowance(name)

    def change(self, name, base='point'):
        return self.energy(name).energy-self.energy(base).energy

    def basis_error(self):
        """Delta E_b of GRH-EQ-011, signed."""
        return self.energy('finer').energy-self.number('error')-self.number('reference')


def basis(x):
    """GRH-EQ-011: the sum of the absolute proxy, its uncertainty u_b and both reserves."""
    ends = x.total_doubt('finer')+x.total_doubt('point')
    return {
        '|Delta E_b|': abs(x.basis_error()),
        'U': x.number('uncertainty'), 'rho_+': x.number('relaxation'), 'u_ref': x.number('doubt'),
        "u(E_d')": x.total_doubt('finer'), 'finer sum': abs(x.change('finer'))+ends,
        'sigma_B': abs(x.change('margin', 'finer'))+x.total_doubt('margin')+x.total_doubt('finer'),
        'sigma_l': abs(x.change('spacing', 'finer'))+x.total_doubt('spacing') +
        x.total_doubt('finer')}


def metric_rows(metric, defect, occupied, levels, kinetic):
    """GRH-EQ-106 with the defects of the metric and of the orbitals, whose norm is at most their
    number times the largest element, and the identity for the overlaps across an axis in the
    kinetic form. `levels` is the sum of |e_a|. The kinetic energy has the two of each orbital."""
    return 2*(metric+occupied*defect)*levels, metric*kinetic


UNCERTAIN = 'U', 'rho_+', 'u_ref', "u(E_d')", 'finer sum'  # the parts of u_b


def diagonal(x):
    return {'|Delta E_d|': abs(x.number('error')), 'U': x.number('uncertainty'),
            'rho_+': x.number('relaxation')}


def rest(x):
    """Every refinement alone but for the joint row, the metric, and what the energy of the point
    has of its own. The change to C_d is no row of the plan; the plan says that it belongs here."""
    rows = {name: abs(x.change(name))+x.allowance(name)+x.allowance('point') for name in ALONE}
    return {**rows, 'metric, normalization': x.number('normalization'),
            'metric, kinetic form': x.number('form'), 'c(E_d)': x.allowance('point'),
            'change to C_d': abs(x.number('moved'))}


SHARES = {'basis and box': basis, 'diagonal rule': diagonal, 'rest': rest}


def outcome(share, x):
    """The rows of a share, their sum, and `passed`, `failed` or `unresolved` with the reason."""
    try:
        rows = SHARES[share](x)
    except Unresolved as reason:
        return None, None, f'unresolved: {reason}'
    total = sum(rows.values())
    check(all(v >= 0 for v in rows.values()), f'{share}: a negative row')
    return rows, total, 'passed' if total <= LIMITS[share] else 'failed'


def consistent(x, full):
    """What must hold if all estimates are right. A violation is an error to be found and no result
    of the share. `full`: with the changes of the arrays, at 0.28."""
    rows = outcome('basis and box', x)[0]
    if rows is not None:
        # The complete interaction with 1/r is variational.
        check(x.basis_error() >= -sum(rows[name] for name in UNCERTAIN),
              'the energy lies below the reference by more than its uncertainty')
        # The smaller box is contained in the larger one.
        check(x.change('margin', 'finer') <= x.total_doubt('margin')+x.total_doubt('finer'),
              'the energy rises with the box')
    if outcome('diagonal rule', x)[0] is not None:
        # The weights of the farther site must be seen by the gate.
        check(abs(x.number('outward'))-x.number('uncertainty')-x.number('relaxation') >
              LIMITS['diagonal rule'], 'gate with the weights of the farther site')
    if not full:
        return
    for name in ARRAYS:
        try:
            limit = x.total_doubt(name)+x.total_doubt('point')
        except Unresolved:
            continue
        check(abs(x.change(name)) <= limit, f'{name}: the estimate of the arrays is too small')


def shown(value, digits=4):
    """In mEh."""
    if value is None:
        return '-'
    with mp.workdps(40):
        return mp.nstr(1000*mpf(value.numerator)/value.denominator, digits)


# Evidence of the other programs -----------------------------------------------------------------

# Each piece of code runs in a process of its own. Only the last line of the output is read.
BEGIN = '''
import argparse, contextlib, json, sys
sys.path.insert(0, sys.argv[1])
arguments, rest = json.loads(sys.argv[2]), json.loads(sys.argv[3])
from mpmath import mp
mp.prec = 180
'''
CODES = {
    'energies': '''
import complete_gausslet as complete, energies_gausslet as e
job = e.Energies(argparse.Namespace(**arguments))
job.kept.open()
name, strength = rest
found = {}
for energy in e.AT[strength]:
    try:
        with contextlib.redirect_stdout(sys.stderr):
            x = job.chosen(name, strength, energy)
    except complete.Unresolved as reason:
        found[energy] = {'reason': str(reason)}
        continue
    found[energy] = {
        'chosen': x.label, 'curvature': e.encode(x.curvature), 'orbitals': x.data['orbitals'],
        'kinetic': e.encode(x.solved.parts[2]), 'functions': e.math.prod(x.used.shape),
        **{part: e.encode(getattr(x.record, part)) for part in x.record.NUMBERS}}
print(json.dumps({'run': job.kept.run, 'origin': job.kept.origin, 'found': found}))
''',
    'relaxed': '''
import relax_gausslet as r
job = r.Relaxed(argparse.Namespace(**arguments))
job.records.open()
name, strength, only = rest
with contextlib.redirect_stdout(sys.stderr):
    chosen, record, curvature, path, _ = job.chosen_solution(name, strength)
    solution = {'chosen': chosen, 'curvature': r.encode(curvature), 'orbitals': r.file_digest(path),
                **{part: r.encode(getattr(record, part)) for part in record.NUMBERS}}
    if only:
        _, plan = job.planned(name, strength)
        data, digest = job.kept_orbitals(name, strength, plan)[3:]
    else:
        # The total is formed again from the other records, and its own record must agree.
        question, data = job.total(name, strength)
        digest = question['orbitals']
        job.evidence(f'total:{name}:{strength}', question, lambda kept: r.check(
            kept == data, 'the record of the total'))
print(json.dumps({'run': job.records.run, 'origin': job.records.origin, 'digest': digest,
                  'solution': solution, 'data': data}))
''',
    'reference': '''
import reference_gausslet as f
groups = f.Groups(argparse.Namespace(**arguments))
name, = rest
with contextlib.redirect_stdout(sys.stderr):
    energy, doubt = groups.accept(name)
    gaussian = groups.records.load(*groups.records.gaussian(name))
    kinetic = f.one(groups.records.read(1, name, 'base'), 'kinetic')
print(json.dumps([str(v) for v in (energy, doubt, gaussian, kinetic)]))
'''}


class Shares(Keeping):
    """The tests of part E."""

    def __init__(self, arguments):
        self.arguments, self.read = arguments, {}
        self.kept = solve.Results(arguments.records, (arguments.scf, arguments.line))

    def begin(self):
        self.kept.begin()

    # Reading ---------------------------------------------------------------------------------

    def asked(self, program, arguments, *rest):
        done = subprocess.run(
            [sys.executable, '-c', BEGIN+CODES[program], str(FOLDER), json.dumps(arguments),
             json.dumps(rest)], text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        if done.returncode != 0:
            last = (done.stderr.strip().splitlines() or ['no message'])[-1]
            if 'Unresolved' in last:
                raise Unresolved(f'{program} {" ".join(map(str, rest))}: {last}')
            raise AssertionError(f'{program} {" ".join(map(str, rest))}: {last}')
        return json.loads(done.stdout.splitlines()[-1])

    def energies_of(self, name, strength):
        a = self.arguments
        return self.asked('energies', {
            'probe': a.scf, 'precision': 53, 'line': a.line, 'fine_line': a.fine_line,
            'records': a.energies}, name, strength)

    def relaxed_of(self, name, strength, only=False):
        """The total of part D, or only the orbitals C_d."""
        a = self.arguments
        return self.asked('relaxed', {
            'probe': a.complete, 'open': a.open, 'scf': a.scf, 'line': a.line, 'stored': a.stored,
            'records': a.relaxed, 'previous': a.previous, 'wide': 113, 'workers': 1},
            name, strength, only)

    def reference_of(self, name):
        a = self.arguments
        return self.asked('reference', {
            'route1': a.route1, 'route2': a.route2, 'scf': a.program, 'records': a.reference}, name)

    # The metric ------------------------------------------------------------------------------

    def metric_key(self, name, relaxed):
        return f'metric:{name}', {'system': name, 'strength': '0.28', 'orbitals': relaxed['digest'],
                                  'run of the orbitals': relaxed['run']}

    def solver(self):
        with contextlib.redirect_stdout(io.StringIO()):  # it names its seed
            return solve.System(self.arguments.scf, 53, self.arguments.line, {}, '.')

    def metric(self, name):
        """GRH-EQ-106 and the identity in the kinetic form, for C_d with the arrays of the point."""
        begin = time.monotonic()
        relaxed, solver = self.relaxed_of(name, '0.28', True), self.solver()
        c = [[decode(w) for w in x.split()] for x in relaxed['data']]
        words = solver.matrix_words(c)
        plan, _, used, fock, errors = solver.good([
            *solver.full(solver.MOLECULES[name], '0.28'), ['used'], ['fock', *words],
            ['errors', *words]])
        occupied, functions = len(c), len(c[0])
        # The images come between the energies and epsilon; only the latter are kept.
        place = 6+occupied*(functions+1)
        data = {'used': ' '.join(used), 'energies': fock[:6],
                'epsilon': fock[place:place+occupied*(occupied+1)], 'errors': errors,
                'defect': encode(max(abs(inner(x, y)-(a == b)) for a, x in enumerate(c)
                                     for b, y in enumerate(c[:a+1])))}
        found = self.metric_content(data, name, relaxed['solution'])
        print(f'  {name}: defect of the metric {mp.nstr(found.metric, 4)}, of the orbitals '
              f'{mp.nstr(found.defect, 3)}; normalization {shown(found.normalization)}, kinetic '
              f'form {shown(found.form)} mEh; energy of C_d {mp.nstr(found.energy, 14)} hartree')
        self.keep(*self.metric_key(name, relaxed), data, begin)

    def metric_content(self, data, name, solution):
        """The rows from the kept answers, for the writer and the reader. The defect of the metric
        is formed from the overlaps, and the program must have used the arrays of the point. The
        orbitals are orthonormal, and their energy is that of the `solution` of part D."""
        check(set(data) == {'used', 'energies', 'epsilon', 'errors', 'defect'}, 'content')
        used, occupied = Used(data['used']), solve.System.occupied_of(name)
        reader = self.reader()
        reader.used_content(used, name, '0.28', 'point')
        parts = [decode(w) for w in data['energies']]
        check(len(parts) == 6 and reader.computed(parts[:5]) == parts[5], 'energies')
        t = Tokens(data['epsilon'])
        epsilon = [t.numbers() for _ in range(occupied)]
        t.end()
        count = range(occupied)
        levels = mp.fsum(map(abs, mp.eigsy(mp.matrix(
            [[(epsilon[a][b]+epsilon[b][a])/2 for a in count] for b in count]),
            eigvals_only=True)))
        errors, own = Tokens(data['errors']).numbers(8), decode(data['defect'])
        record = solve.Record('converged', *(decode(solution[part]) for part in NUMBERS))
        check(own <= mpf(2)**-50, 'orbitals are not orthonormal')
        check(abs(parts[5]-record.energy) <= record.allowance(decode(solution['curvature'])),
              'energy of the orbitals')
        # The program returns an upper value of the defect of the orbitals.
        check(own <= errors[7] <= own*(1+mpf(2)**-50)+mpf(2)**-60, 'defect of the orbitals')
        metric, kinetic = used.metric(), parts[2]
        for part, value, want in (('metric', errors[2], metric*(kinetic+2*levels)),
                                  ('orthonormality', errors[5], 2*occupied*errors[7]*levels)):
            check(0 <= value/want-1 <= determinant.NARROW, f'field {part}')
        normalization, form = metric_rows(exact(metric), exact(errors[7]), occupied, exact(levels),
                                          exact(kinetic))
        # Both rows together are two fields of the library.
        check(0 <= (exact(errors[2])+exact(errors[5]))/(normalization+form)-1 <=
              Fraction(1, 2**18), 'rows of the metric')
        return SimpleNamespace(metric=metric, defect=errors[7], energy=parts[5],
                               normalization=normalization, form=form)

    def reader(self):
        """The tests of energies_gausslet.py for what a run has used, without its records."""
        a = self.arguments
        with contextlib.redirect_stdout(io.StringIO()):
            return energies.Energies(SimpleNamespace(
                probe=a.scf, precision=53, line=a.line, fine_line=None, records='.'))

    def metric_of(self, name, relaxed):
        return self.evidence(*self.metric_key(name, relaxed), lambda data: (
            self.metric_content(data, name, relaxed['solution'])))

    # The table -------------------------------------------------------------------------------

    def case(self, name, strength, reference, runs):
        """All evidence for one system and strength."""
        found, relaxed = self.energies_of(name, strength), self.relaxed_of(name, strength)
        kept = {}
        for energy in AT[strength]:
            x = found['found'][energy]
            if 'reason' in x:
                print(f'  {name}, {strength}, {energy}: unresolved, {x["reason"]}')
                continue
            kept[energy] = SimpleNamespace(**{part: exact(decode(x[part])) for part in NUMBERS})
        for program, x in ('energies', found), ('relaxed', relaxed):
            check(runs.setdefault(program, (x['run'], x['origin'])) == (x['run'], x['origin']),
                  f'another run of {program}')
        point = found['found']['point']
        if 'reason' not in point:  # the orbitals of part D come from the same solution
            check(all(point[key] == value for key, value in relaxed['solution'].items()),
                  f'{name}, {strength}: another solution in part D')
        data = relaxed['data']
        x = Case(curvature=None if 'reason' in point else exact(decode(point['curvature'])),
                 energies=kept, reference=reference.energy, doubt=reference.doubt,
                 quotation=data['quotation'], normalization=None, form=None, moved=None,
                 **{key: exact(decode(data[word])) for key, word in (
                     ('error', 'difference'), ('uncertainty', 'uncertainty'),
                     ('relaxation', 'relaxation'), ('outward', 'outward'))})
        x.kinetic = None if 'reason' in point else exact(decode(point['kinetic']))
        x.functions = {k: v['functions'] for k, v in found['found'].items() if 'reason' not in v}
        if strength == '0.28':
            metric = self.metric_of(name, relaxed)
            x.normalization, x.form = metric.normalization, metric.form
            if 'point' in kept:
                x.moved = exact(metric.energy)-kept['point'].energy
                check(abs(x.moved) <= x.allowance('point'), f'{name}: energy of C_d')
        return x

    def table(self):
        """Every row of every system. No difference between an energy of the gausslet line and a
        reference energy is formed anywhere else."""
        begin, runs, cases, results = time.monotonic(), {}, {}, {}
        print(f'formed at {datetime.now().astimezone().isoformat(timespec="seconds")}, programs of '
              f'this test {self.kept.origin}')
        for name in SYSTEMS:
            numbers = [Fraction(v) for v in self.reference_of(name)]
            reference = SimpleNamespace(**dict(zip(('energy', 'doubt', 'gaussian', 'kinetic'),
                                                   numbers, strict=True)))
            for strength in STRENGTHS:
                x = cases[name, strength] = self.case(name, strength, reference, runs)
                consistent(x, strength == '0.28')
                results[name, strength] = self.judged(name, strength, x)
                self.reported(name, strength, x, reference)
        for program, (run, origin) in runs.items():
            print(f'records of {program}: run {run}, programs {origin}')
        self.smoothness(cases)
        ends = [(name, share, end) for (name, strength), x in results.items()
                for share, (_, _, end) in x.items()
                if strength == '0.28' or end.startswith('unresolved')]
        check(len(results) == 8 and len([1 for _, s, _ in ends if s == 'rest']) == 4,
              'shares of the table')
        open_ = [x for x in ends if x[2].startswith('unresolved')]
        failed = [x for x in ends if x[2] == 'failed']
        print(f'at 0.28: {len(ends)-len(open_)-len(failed)} of 12 shares passed, {len(failed)} '
              f'failed, {len(open_)} unresolved')
        check(not failed, f'shares above their limits: {failed}')
        if open_:
            raise Unresolved(f'{open_}')
        self.keep('table', {'runs': runs}, {
            f'{name} {strength}': {share: {
                'rows': {k: str(v) for k, v in rows.items()}, 'sum': str(total), 'outcome': end}
                for share, (rows, total, end) in x.items()}
            for (name, strength), x in results.items()}, begin)

    @staticmethod
    def judged(name, strength, x):
        result = {}
        for share, limit in LIMITS.items():
            if share == 'rest' and strength != '0.28':
                continue
            rows, total, end = result[share] = outcome(share, x)
            print(f'{name} {strength}, {share}: {shown(total, 5)} of {shown(limit)} mEh, {end}')
            for row, value in (rows or {}).items():
                print(f'    {row}: {shown(value)}')
        return result

    @staticmethod
    def reported(name, strength, x, reference):
        """Numbers without a limit."""
        with contextlib.suppress(Unresolved):
            print(f'  {name} {strength}, reported in mEh: Delta E_b {shown(x.basis_error(), 6)}; '
                  f'error of the rule {shown(x.error)}, quoted as {x.quotation}; E_d less the '
                  f'reference {shown(x.energy("point").energy-reference.energy, 6)}, less the '
                  f'Gaussian energy {shown(x.energy("point").energy-reference.gaussian, 6)}; '
                  f'kinetic energy less that of the reference '
                  f'{shown(x.kinetic-reference.kinetic, 5)}')
            print('  changes: '+', '.join(
                f'{k} {shown(x.change(k, "finer" if k in ("margin", "spacing") else "point"))}'
                for k in AT[strength][1:] if k in x.energies)+'; functions '+', '.join(
                    f'{k} {v}' for k, v in x.functions.items() if k in (
                        'point', 'margin', 'spacing')))
            print('  u_E and c: '+', '.join(
                f'{k} {shown(x.energy(k).arrays, 3)} {shown(x.allowance(k), 3)}'
                for k in x.energies))

    @staticmethod
    def smoothness(cases):
        """From the strength 0.35 to 0.28, reported."""
        for name in SYSTEMS:
            fine, coarse = (cases[name, strength] for strength in STRENGTHS)
            with contextlib.suppress(Unresolved):
                errors = [x.energy('point').energy-x.reference for x in (fine, coarse)]
                shares = [[outcome(share, x)[1] for x in (fine, coarse)]
                          for share in ('basis and box', 'diagonal rule')]
                print(f'smoothness of {name}, 0.35 to 0.28, in mEh: E_d by '
                      f'{shown(fine.energy("point").energy-coarse.energy("point").energy, 5)}, '
                      f'ratio of the errors {mp.nstr(ratio(errors[1], errors[0]), 4)}; basis and '
                      f'box {shown(shares[0][1])} to {shown(shares[0][0])}; diagonal rule '
                      f'{shown(shares[1][1])} to {shown(shares[1][0])}')


def ratio(a, b):
    return mpf(a.numerator)*b.denominator/(mpf(a.denominator)*b.numerator)


# Made-up numbers ----------------------------------------------------------------------------------

def made_up(seed, strength='0.28'):
    """Evidence in which every number is different from zero and from all others, with both signs
    where they are possible, and all shares pass. All numbers are dyadics."""
    source = random.Random(f'20261229 {seed}')

    def some(size, signed=False):
        return Fraction(2*source.randrange(2**39, 2**40)+1, 2**(40+size)) * (
            source.choice((1, -1)) if signed else 1)
    reference, error = -some(-2), some(16, True)
    kept = {}
    # Below the reference only by less than the uncertainty.
    kept['finer'] = reference+error+(some(13) if source.randrange(3) else -some(18))
    kept['point'] = kept['finer']+some(16, True)
    kept['margin'] = kept['finer']+some(20, True)
    kept['spacing'] = kept['finer']+some(17, True)
    for k, name in enumerate(ALONE):
        kept[name] = kept['point']+some(21+k % 3, True)
    records = {name: SimpleNamespace(
        energy=kept[name], residual=some(14), arrays=some(18+k % 3), residual_rounding=some(15),
        energy_rounding=some(19+k % 2)) for k, name in enumerate(AT[strength])}
    parts = {'normalization': some(18), 'form': some(19), 'moved': some(23, True)}
    if strength != '0.28':
        parts = dict.fromkeys(parts)
    return Case(curvature=some(1), energies=records, error=error, uncertainty=some(16),
                relaxation=some(17), outward=some(6, True), reference=reference, doubt=some(18),
                quotation='value', **parts)


def by_hand(x):
    """The three sums written out, each number with the factor that it has in all rows together."""
    e, curvature = x.energies, x.curvature

    def c(name):
        y = e[name]
        return y.energy_rounding+4*(y.residual+y.residual_rounding)**2/curvature

    def size(a, b):
        return max(a-b, b-a)
    first = x.uncertainty+x.relaxation+x.doubt+size(e['finer'].energy, x.error+x.reference)
    for name, times, other in (('finer', 4, 'point'), ('point', 1, None), ('margin', 1, 'finer'),
                               ('spacing', 1, 'finer')):
        first += times*(e[name].arrays+c(name))
        if other:
            first += size(e[name].energy, e[other].energy)
    second = max(x.error, -x.error)+x.uncertainty+x.relaxation
    if x.form is None:
        return first, second, None
    third = x.normalization+x.form+max(x.moved, -x.moved)+8*c('point')
    for name in 'tolerance', 'range', 'node', 'halo', 'window', 'joint', 'transfer':
        third += size(e[name].energy, e['point'].energy)+c(name)
    return first, second, third


# The shares that need a number: basis and box, diagonal rule, rest.
NEEDED = {'curvature': (1, 0, 1), 'error': (1, 1, 0), 'uncertainty': (1, 1, 0),
          'relaxation': (1, 1, 0), 'reference': (1, 0, 0), 'doubt': (1, 0, 0),
          'normalization': (0, 0, 1), 'form': (0, 0, 1), 'moved': (0, 0, 1),
          'point': (1, 0, 1), 'finer': (1, 0, 0), 'margin': (1, 0, 0), 'spacing': (1, 0, 0),
          **dict.fromkeys(ALONE, (0, 0, 1))}
TINY = Fraction(1, 2**400)


def raised(action):
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            action()
    except Unresolved as reason:
        return f'unresolved: {reason}'
    except AssertionError as fault:
        return str(fault)
    return 'passed'


def rules():
    """Sums, missing numbers, limits and conditions on made-up evidence."""
    shares = list(SHARES)
    for seed in range(40):
        for strength in STRENGTHS:
            x = made_up(seed, strength)
            for share, want in zip(shares, by_hand(x)):
                rows, total, end = outcome(share, x)
                if want is None:
                    check(end.startswith('unresolved'), 'rest without its numbers')
                    continue
                check(total == want == sum(rows.values()) and end == 'passed',
                      f'{share} of made-up numbers {seed}: {end}')
            check(raised(lambda: consistent(x, strength == '0.28')) == 'passed', f'case {seed}')
    check([len(SHARES[share](made_up(0))) for share in shares] == [8, 3, 11], 'number of rows')
    for name, shares_ in NEEDED.items():  # each number lost, and each of an energy
        faults = [(None, None)] if name not in ENERGY_NAMES else \
            [(None, None), *((part, None) for part in NUMBERS)]
        for part, value in faults:
            x = made_up(1)
            if part:
                setattr(x.energies[name], part, value)
            elif name in ENERGY_NAMES:
                del x.energies[name]
            else:
                setattr(x, name, value)
            for share, needed in zip(shares, shares_):
                check(outcome(share, x)[2].startswith('unresolved') == bool(needed),
                      f'{share} without {name} {part or ""}')
    for value in Fraction(0), Fraction(-1, 2):
        x = made_up(2)
        x.curvature = value
        check([outcome(share, x)[2].startswith('unresolved') for share in shares] ==
              [True, False, True], f'curvature {value}')
    # Exactly at the limit and the smallest step beside it, for a sum that one number completes.
    for share, name in zip(shares, ('doubt', 'uncertainty', 'form')):
        for step, want in ((-TINY, 'passed'), (Fraction(0), 'passed'), (TINY, 'failed')):
            x = made_up(3)
            setattr(x, name, getattr(x, name)+LIMITS[share]-outcome(share, x)[1]+step)
            check(outcome(share, x)[2] == want, f'{share} at its limit, {step > 0}')
    check([LIMITS[share] for share in shares] == [Fraction('0.0004'), Fraction('0.0004'),
                                                  Fraction('0.0002')], 'limits')

    def held(change, step, full=True):
        x = made_up(4)
        change(x, step)
        return raised(lambda: consistent(x, full))

    def low(x, step):  # Delta E_b = -u_b
        x.reference += x.basis_error()+x.uncertainty+x.relaxation+x.doubt+2*x.total_doubt(
            'finer')+x.total_doubt('point')+abs(x.change('finer'))+step

    def high(x, step):  # the larger box above the smaller one by both uncertainties
        x.energies['margin'].energy = x.energies['finer'].energy + \
            x.total_doubt('margin')+x.total_doubt('finer')+step

    def far(x, step):
        x.outward = (LIMITS['diagonal rule']+x.uncertainty+x.relaxation+TINY-step)*(
            1 if x.outward > 0 else -1)
    cases = [(low, 'the energy lies below'), (high, 'the energy rises'), (far, 'gate with')]
    for name in 'halo', 'window', 'transfer', 'joint':
        for sign in 1, -1:
            def moved(x, step, name=name, sign=sign):
                x.energies[name].energy = x.energies['point'].energy+sign*(
                    x.total_doubt(name)+x.total_doubt('point')+step)
            cases.append((moved, f'{name}: the estimate'))
            check(held(moved, TINY, False) == 'passed', 'conditions of the rest at 0.35')
    for change, text in cases:
        check(held(change, Fraction(0)) == 'passed', f'{text}: at the limit')
        check(held(change, TINY).startswith(text), f'{text}: above the limit')
    for metric, defect, occupied, levels, kinetic in ((3, 5, 7, 11, 13), (17, 2, 1, 5, 19)):
        want = 2*metric*levels+2*occupied*defect*levels, kinetic*metric
        check(metric_rows(*map(Fraction, (metric, defect, occupied, levels, kinetic))) == want,
              'rows of the metric')
    check(abs(ratio(Fraction(-3), Fraction(4))+mpf(3)/4) < mpf(2)**-100 and
          shown(Fraction(1, 8000)) == '0.125' and shown(None) == '-', 'numbers as text')


ENERGY_NAMES = tuple(AT['0.28'])


class MadeUp(Shares):
    """The complete table on made-up evidence, in the form in which the programs give it."""

    def __init__(self, folder, line, change=None):
        self.kept, self.read = solve.Results(folder, (line,)), {}
        self.kept.begin()
        self.cases = {(name, strength): made_up(f'{name} {strength}', strength)
                      for name in SYSTEMS for strength in STRENGTHS}
        for name in SYSTEMS:  # one reference for both strengths
            a, b = (self.cases[name, strength] for strength in STRENGTHS)
            for x in b.energies.values():
                x.energy += a.reference-b.reference
            b.reference, b.doubt = a.reference, a.doubt
        self.solutions, self.runs, self.reasons = {}, {}, {}
        for key, x in self.cases.items():
            self.solutions[key] = {
                'chosen': 'S1', 'curvature': self.word(x.curvature), 'orbitals': 'x'*8, **{
                    part: self.word(getattr(x.energies['point'], part)) for part in NUMBERS}}
        if change:
            change(self)

    @staticmethod
    def word(v):
        with mp.workprec(400):
            word = encode(mpf(v.numerator)/v.denominator)
            check(exact(decode(word)) == v, 'a made-up number is no dyadic')
        return word

    def energies_of(self, name, strength):
        found = {}
        for energy, x in self.cases[name, strength].energies.items():
            found[energy] = {
                **self.solutions[name, strength], 'kinetic': '1p1', 'functions': 7,
                **{part: self.word(getattr(x, part)) for part in NUMBERS}}
        found.update({energy: {'reason': 'made up'} for energy in self.reasons.get(
            (name, strength), ())})
        return {'run': self.runs.get((name, strength), 'e'), 'origin': 'o', 'found': found}

    def relaxed_of(self, name, strength, only=False):
        x = self.cases[name, strength]
        return {'run': self.runs.get((name, strength, 'D'), 'd'), 'origin': 'p', 'digest': name,
                'solution': dict(self.solutions[name, strength]), 'data': {
                    'quotation': 'value', 'difference': self.word(x.error),
                    'uncertainty': self.word(x.uncertainty),
                    'relaxation': self.word(x.relaxation), 'outward': self.word(x.outward)}}

    def reference_of(self, name):
        x = self.cases[name, '0.28']
        return [str(v) for v in (x.reference, x.doubt, x.reference+1, Fraction(1))]

    def metric_of(self, name, relaxed):
        check(relaxed['digest'] == name, 'orbitals of the metric')
        x = self.cases[name, '0.28']
        point = x.energies['point'].energy
        return SimpleNamespace(normalization=x.normalization, form=x.form,
                               energy=decode(self.word(point+x.moved)))

    def result(self):
        """The end of the table and its record, if there is one."""
        end = raised(self.table)
        path = self.kept.path(self.place('table'))
        return end, json.loads(path.read_text())['content']['data'] if path.exists() else None


def whole_table(line):
    """The rows, sums and outcomes in the record of the table against the sums written out, and
    evidence with one fault."""
    def ends(change=None):
        with tempfile.TemporaryDirectory() as folder:
            job = MadeUp(folder, line, change)
            return job.cases, *job.result()
    cases, end, data = ends()
    check(end == 'passed' and set(data) == {f'{n} {s}' for n, s in cases}, f'table: {end}')
    for (name, strength), x in cases.items():
        kept = data[f'{name} {strength}']
        want = dict(zip(SHARES, by_hand(x)))
        check(set(kept) == {k for k, v in want.items() if v is not None}, 'shares of the table')
        for share, y in kept.items():
            check(Fraction(y['sum']) == want[share] == sum(map(Fraction, y['rows'].values())) and
                  y['outcome'] == 'passed', f'{share} in the record')
        # Rows whose names matter, since a sum does not tell them apart.
        for share, row, value in (('basis and box', 'U', x.uncertainty), (
                'basis and box', 'rho_+', x.relaxation), ('basis and box', 'u_ref', x.doubt), (
                'diagonal rule', 'U', x.uncertainty), ('rest', 'metric, normalization',
                                                       x.normalization),
                ('rest', 'metric, kinetic form', x.form)):
            check(share not in kept or Fraction(kept[share]['rows'][row]) == value,
                  f'{share}: {row}')

    def larger(strength, name='Be'):
        def change(job):
            job.cases[name, strength].uncertainty += Fraction(1, 2**10)
            job.cases[name, strength].outward *= 100
        return change

    def solution(part, value):
        return lambda job: job.solutions['H2', '0.35'].update({part: value}) or setattr(
            job, 'energies_of', lambda name, strength, old=job.energies_of: {
                **old(name, strength), 'found': {k: {**v, **({
                    'chosen': 'S1', 'curvature': job.word(job.cases[name, strength].curvature),
                    'orbitals': 'x'*8} if k == 'point' else {})}
                    for k, v in old(name, strength)['found'].items()}})

    def run(*key):
        return lambda job: job.runs.update({key: 'another'})

    def lost(strength, *names):
        return lambda job: job.reasons.update({('LiH', strength): names})

    def moved(job):
        job.cases['He', '0.28'].moved = Fraction(1, 2**10)

    def wrong(strength, energy):
        def change(job):
            job.cases['H2', strength].energies[energy].energy += Fraction(1, 2**12)
        return change
    cases = [
        (larger('0.35'), 'passed'), (larger('0.28'), 'shares above their limits'),
        (solution('chosen', 'S2'), 'H2, 0.35: another solution'),
        (solution('curvature', '1p-3'), 'H2, 0.35: another solution'),
        (solution('orbitals', 'y'*8), 'H2, 0.35: another solution'),
        (solution('residual', '1p-30'), 'H2, 0.35: another solution'),
        (run('Be', '0.28'), 'another run of energies'),
        (run('LiH', '0.35', 'D'), 'another run of relaxed'),
        (lost('0.28', 'halo'), 'unresolved'), (lost('0.35', 'margin'), 'unresolved'),
        (lost('0.28', 'point'), 'unresolved'), (moved, 'He: energy of C_d'),
        (wrong('0.28', 'joint'), 'joint: the estimate of the arrays'),
        (wrong('0.35', 'margin'), 'the energy rises with the box')]
    for k, (change, want) in enumerate(cases):
        _, end, data = ends(change)
        check(end.startswith(want) and (data is not None) == (want == 'passed'),
              f'evidence {k}: {end[:100]} in place of {want}')
        check(want != 'passed' or data['Be 0.35']['diagonal rule']['outcome'] == 'failed',
              'a share above its limit at 0.35')
    print(f'  rows, limits and conditions; the table on made-up evidence, {len(cases)} faults')


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    for name, text in (
            ('scf', 'probe of the solver'), ('complete', 'probe of the complete integrals of G2'),
            ('open', 'probe of the open function'), ('route1', 'program of route 1'),
            ('route2', 'program of route 2'), ('program', 'mahoqc-scf'),
            ('line', 'line data of the checker of G1'), ('fine-line', 'the same in binary128'),
            ('stored', 'pair_panels.json of G1'), ('energies', 'records of energies_gausslet.py'),
            ('relaxed', 'records of relax_gausslet.py'), ('previous', 'records of part C of G2'),
            ('reference', 'records of reference_gausslet.py'),
            ('records', 'folder of the records of this program')):
        parser.add_argument(f'--{name}', required=True, help=text)
    parser.add_argument('--group', required=True, metavar='GROUP[:SYSTEM]',
                        help='begin, rules, metric:SYSTEM, table')
    arguments = parser.parse_args()
    name, *rest = arguments.group.split(':')
    check(name in ('begin', 'rules', 'table') and not rest or
          name == 'metric' and rest and rest[0] in SYSTEMS and len(rest) == 1,
          f'unknown group {arguments.group}')
    mp.prec = 180
    # First of all the old record goes, so that no failure can leave it.
    if name in ('metric', 'table'):
        old = Shares.place(arguments.group)
        (Path(arguments.records)/f'{old}.json').unlink(missing_ok=True)
    try:
        if name == 'rules':
            rules()
            whole_table(arguments.line)
            return 0
        job = Shares(arguments)
        if name in ('metric', 'table'):
            job.kept.open()
        getattr(job, name)(*rest)
    except Unresolved as reason:  # evidence is missing, which is no fault
        print(f'UNRESOLVED {arguments.group}: {reason}')
        return 3
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
