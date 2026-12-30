#!/usr/bin/env python3
"""The validators of tools/blackbox without NumPy and without the program with which they compare.

1. The judgement of compare-mp2-gradients.py and of compare-mp2-frequencies.py with made-up numbers that meet every
   limit, then with one fault at a time in what the programs gave: each is refused.
2. No validator prints or stores the text of an exception that is not from this repository. Empty stand-ins take the
   place of the modules that are not there; no external program is imported or run.
"""
from contextlib import redirect_stderr, redirect_stdout
from importlib import import_module, metadata
from importlib.machinery import ModuleSpec
import io
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from unittest.mock import MagicMock, patch

BLACKBOX = Path(__file__).resolve().parents[1] / 'tools' / 'blackbox'
sys.path.insert(0, str(BLACKBOX))
import frequency_judgement as second  # noqa: E402
import gradient_judgement as plan  # noqa: E402
from boundary import NotConverged, Refusal, reason  # noqa: E402

sys.excepthook = sys.__excepthook__  # a failure of this test is shown in full
del sys.tracebacklimit
MARKER = 'text of a foreign exception'
FOREIGN = ('numpy', 'pyscf')


# ---- judgement ------------------------------------------------------------------------------------


class Ready:
    """A finished future."""

    def __init__(self, value):
        self.value = value

    def result(self):
        return self.value


def slope(k, i):
    return (-1)**i * (0.001 + 0.01 * i + 0.0001 * k)


def made_up(case):
    """Results of both programs whose energies are linear in every coordinate."""
    base, size = [-55.5, -55.6, -55.59], 3 * len(case.atoms)
    spins = 1 if case.method == 'rhf' else 2

    def energies(i, step):
        return [e + slope(k, i) * step * 0.0025 for k, e in enumerate(base)]

    def external(i=0, step=0, gradient=False):
        return Ready({'energies': energies(i, step), 'again': 0, 'warnings': [], 'gradients': [
            [slope(k + 1, j) for j in range(size)] for k in range(len(case.cores))] if gradient else []})

    def lines(i, steps):
        out = ['positions ' + ' '.join(x for line in case.atoms for x in line.split()[1:])]
        for step in steps:
            e = energies(i, step)
            out.append(f'point {step} E_HF {e[0]!r} E_all {e[1]!r} E_core {e[2]!r} steps 40 residual 1e-116 threshold '
                       '3e-115' + f' spin {case.cores[-1]} 4 occupied 2e-5 frozen 1e-9 active 3e-5' * spins + ' odd 1')
        return Ready({'lines': out + ['end']})
    closed = case.method != 'rohf'
    own = {'energies': list(base), 'gradients': [[slope(k + 1, j) for j in range(size)] for k in range(len(case.cores))]}
    return own, {'center': lines(0, (0,)), 'table': [external(gradient=closed) for _ in range(2 if closed else 1)],
                 'library': external(), 'moved': {(i // 3, i % 3): (lines(i, (0, *plan.POINTS)), {
                     s: external(i, s) for s in plan.POINTS}) for i in range(size)}}


def judged(names, change=lambda own, found: None):
    """Exit status, judge and output of a comparison in which `change` was made."""
    judge = plan.Judge()

    def prepare(name, case):
        for core in case.cores:
            judge.add(name, 'positions, bohr', f'core {core}', 0, plan.POSITIONS)
            for what in ('other frozen orbitals', 'another determinant', 'a residual above its threshold'):
                judge.condition(name, f'core {core}: {what}', True)
        for threshold in plan.AGAIN:
            judge.add(name, 'state of MahoQC, hartree', f'density with {threshold}', 0, plan.STATE)
        own, found = made_up(case)
        change(own, found)
        return own, found
    with redirect_stdout(io.StringIO()) as printed:
        status = plan.compare_all(names, prepare, judge)
    return status, judge, printed.getvalue()


def table(action):
    """A change of every external result at the geometry of the table."""
    return lambda own, found: [action(f.value) for f in found['table']]


def external(action, step=1):
    return lambda own, found: action(found['moved'][0, 1][1][step].value)


def native(action, step=2):
    """A change of the list of points of MahoQC for one coordinate."""
    return lambda own, found: action(found['moved'][0, 1][0].value['lines'])


def word(name, value, occurrence=0, line=3):
    """Another number behind a word of one point."""
    def action(lines):
        words = lines[line].split()
        words[[i for i, w in enumerate(words) if w == name][occurrence] + 1] = value
        lines[line] = ' '.join(words)
    return native(action)


def put(container, key, value):
    container[key] = value


NAN = float('nan')
# Name, case, fault, a part of the refusal.
FAULTS = (
    ('gradient of a core missing', 'ammonia RHF', table(lambda x: x['gradients'].pop()), 'number of gradients'),
    ('gradient of a core missing, one run', 'NH2 UHF', lambda own, found: found['table'][0].value['gradients'].pop(),
     'number of gradients'),
    ('last energy missing', 'ammonia RHF', table(lambda x: x['energies'].pop()), 'not 3 finite numbers'),
    ('one energy more', 'ammonia RHF', table(lambda x: x['energies'].append(0.0)), 'not 3 finite numbers'),
    ('short gradient', 'OH UHF', table(lambda x: x['gradients'][1].pop()), 'core 1: not 6 finite numbers'),
    ('NaN in the external gradient', 'OH UHF', table(lambda x: put(x['gradients'][0], 2, NAN)), 'core 0: not 6 finite'),
    ('NaN in the external energy', 'CH2 ROHF', table(lambda x: put(x['energies'], 1, NAN)), 'not 3 finite numbers'),
    ('no result at the table', 'O2 ROHF', table(lambda x: put(x, 'failed', 'not converged')), 'not converged'),
    ('no result with its own data', 'O2 ROHF', lambda own, found: put(found['library'].value, 'failed', 'KeyError'),
     'its own basis data: external calculation, KeyError'),
    ('gradient of MahoQC for one core missing', 'CH2 ROHF', lambda own, found: own['gradients'].pop(), 'number of gradients'),
    ('gradient of MahoQC short', 'water RHF', lambda own, found: own['gradients'][1].pop(), 'not 9 finite numbers'),
    ('NaN in the gradient of MahoQC', 'OH UHF', lambda own, found: put(own['gradients'][0], 0, NAN), 'not 6 finite'),
    ('energy of MahoQC missing', 'OH UHF', lambda own, found: own['energies'].pop(), 'not 3 finite numbers'),
    ('energy at a point missing', 'O2 ROHF', external(lambda x: x['energies'].pop()), 'atom 0 y at 1: external'),
    ('infinite energy at a point', 'O2 ROHF', external(lambda x: put(x['energies'], 0, float('inf'))), 'not 3 finite'),
    ('point not converged', 'O2 ROHF', external(lambda x: put(x, 'failed', 'not converged'), -4), 'at -4: external'),
    ('point of MahoQC twice', 'CH2 ROHF', native(lambda x: x.insert(3, x[3].replace('E_HF -', 'E_HF -1'))), 'unexpected'),
    ('point of MahoQC twice, equal', 'CH2 ROHF', native(lambda x: x.insert(3, x[3])), 'unexpected'),
    ('unexpected point', 'CH2 ROHF', native(lambda x: x.insert(3, x[3].replace('point -2', 'point 3'))), 'unexpected'),
    ('point of MahoQC missing', 'CH2 ROHF', native(lambda x: x.pop(3)), 'in place of'),
    ('two centers', 'CH2 ROHF', lambda own, found: found['center'].value['lines'].insert(1, found['center'].value['lines'][1]),
     'center: MahoQC, unexpected'),
    ('output without end', 'CH2 ROHF', native(lambda x: x.pop()), 'another output'),
    ('another geometry', 'CH2 ROHF', native(lambda x: put(x, 0, x[0].replace('1.90', '1.91'))), 'another output'),
    ('line cut', 'CH2 ROHF', native(lambda x: put(x, 3, 'point')), 'no point'),
    ('no number', 'CH2 ROHF', word('occupied', 'x'), 'no point'),
    ('spin missing', 'CH2 ROHF', native(lambda x: put(x, 3, ' spin'.join(x[3].split(' spin')[:2]))), 'not 2 finite'),
    ('other core', 'O2 ROHF', word('spin', '1', 1), 'another core'),
    ('NaN bound, first spin', 'CH2 ROHF', word('frozen', 'nan'), 'not 2 finite numbers for frozen'),
    ('NaN bound, second spin', 'CH2 ROHF', word('frozen', 'nan', 1), 'not 2 finite numbers for frozen'),
    ('negative bound, first spin', 'CH2 ROHF', word('occupied', '-0.8'), 'negative'),
    ('negative bound, second spin', 'CH2 ROHF', word('active', '-1e-9', 1), 'negative'),
    ('NaN residual', 'CH2 ROHF', word('residual', 'nan'), 'not 1 finite'),
    ('negative residual', 'CH2 ROHF', word('residual', '-1e-120'), 'negative'),
    ('NaN energy of a point of MahoQC', 'CH2 ROHF', word('E_core', 'nan'), 'not 1 finite numbers for E_core'),
    ('MahoQC failed', 'CH2 ROHF', lambda own, found: put(found['moved'][1, 2][0].value, 'failed', 'incomplete output'),
     'atom 1 z: MahoQC, incomplete output'),
    # Numbers that are complete and miss a limit.
    ('bound just above', 'CH2 ROHF', word('active', '0.00100000001', 1), 'bound of sine^2, active spaces'),
    ('residual just above', 'CH2 ROHF', word('residual', '3.0000000000000000000000001e-115'), 'not converged'),
    ('component off', 'O2 ROHF', lambda own, found: put(own['gradients'][1], 2, own['gradients'][1][2] + 1.1e-8),
     'quotient with 0.0025 bohr'),
    ('component off, external gradient', 'NH2 UHF', table(lambda x: put(x['gradients'][1], 8, x['gradients'][1][8] + 1.1e-8)),
     'gradient, hartree/bohr | core 1, atom 2 z'),
    ('first run off', 'ammonia RHF', lambda own, found: put(found['table'][0].value['gradients'][0], 5, slope(1, 5) + 1.2e-9),
     'tightening, gradient'),
    ('steps apart', 'O2 ROHF', external(lambda x: put(x['energies'], 2, x['energies'][2] + 1.6e-11)), 'steps apart'),
    ('another state', 'O2 ROHF', table(lambda x: put(x['energies'], 0, x['energies'][0] + 1.1e-9)), 'same state'),
    ('another state at a point', 'O2 ROHF', external(lambda x: x.update(energies=[e + 1.1e-9 for e in x['energies']])),
     'same state at displaced points'),
)


def judgement():
    names = list(plan.CASES)
    status, judge, printed = judged(names)
    assert (status, judge.missed) == (0, 0), printed
    # From the plan by hand. Five systems with quotients have 42 coordinates: two steps and two cores each, and the
    # gradients of four systems have 9, 12, 6 and 9 components for two cores: 168 + 72 comparisons of a component.
    # 252 displaced points with five numbers each, 84 pairs of steps; for each of the seven systems 8 + 2 + 1 + 6, and
    # two changes on tightening for four.
    assert len(judge.rows) == 240 + 252 * 5 + 84 + 7 * 17 + 4 * 2 == 1711
    assert sum(r['group'].startswith(('quotient with', 'gradient, ')) for r in judge.rows) == 240
    assert judged(names[:-1])[0] == 2, 'a run without all systems'
    for what, name, change, part in FAULTS:
        status, judge, printed = judged([name], change)
        missed = [f'{r["group"]} | {r["what"]}' for r in judge.rows if not r['passed']]
        assert status == 1 and any(part in m for m in missed), (what, status, missed)

    # Every single number missing, or there twice.
    name = 'NH2 UHF'
    rows = judged([name])[1].rows
    for i in range(len(rows)):
        for changed in (rows[:i] + rows[i + 1:], rows + [rows[i]]):
            judge = plan.Judge()
            judge.rows = changed
            with redirect_stdout(io.StringIO()):
                judge.complete(name, plan.CASES[name])
            assert judge.missed == 1, rows[i]

    # What the judgement does not foresee is a tool error; its text is not shown.
    for error, wanted in ((ValueError(MARKER), 2), (KeyError(MARKER), 2), (Refusal('our words'), 1)):
        def fail(*arguments):
            raise error
        for place in ('prepare', 'judge'):
            judge = plan.Judge()
            with redirect_stdout(io.StringIO()) as printed, patch.object(plan, 'judge_table', fail):
                status = plan.compare_all(['OH UHF'], fail if place == 'prepare' else
                                          lambda name, case: made_up(case), judge)
            text = printed.getvalue() + json.dumps(judge.rows)
            assert MARKER not in text and reason(error) in text, text
            assert status == wanted or place == 'judge' and status == 2, (error, place, status)


def vibrations(case):
    """Results of both programs for a Hessian with rows that differ; the wavenumbers are elements of it."""
    n, count, step = 3 * len(case.atoms), second.modes(case), 2.0**-12
    matrix = [[0.5 / (1 + abs(i - j)) + 0.01 * (i + j) for j in range(n)] for i in range(n)]

    def spectrum(h):
        return [1000 * h[i][i] for i in range(count)]

    def point(i=0, sign=0):
        return {'energies': [-75.0 + 1e-3 * i * sign, -75.1], 'gradients': [[1e-8 * j + sign * step * matrix[i][j] for j in range(n)]]}
    points = {None: point()} | {(i, sign): point(i, sign) for i, sign in second.displaced(case)}
    own = {'final': [-75.0, -75.1], 'energies': [-75.0, -75.1], 'max_force': 2.4e-7, 'step': step,
           'hessian': [list(x) for x in matrix], 'wavenumbers': spectrum(matrix), 'points': points,
           'spaces': {p: [0.999, 0.01] for p in points if p}, 'spectrum': spectrum}
    return own, {k: [Ready(json.loads(json.dumps(x)) | {'again': 0, 'warnings': []}) for _ in range(3)] for k, x in points.items()}


def every(change, points=None):
    """A change of the external results of some points, with each setting."""
    return lambda own, found: [change(f.value) for k, futures in found.items() if points is None or k in points for f in futures]


def add(key, value, i=None):
    def action(x):
        values = x[key] if i is None else x[key][0]
        values[1 if i is None else i] += value
    return action


def both(own, found):
    """Another state at one point in both programs, with every setting."""
    for x in (own['points'][1, 1], *(f.value for f in found[1, 1])):
        x['energies'][0] += 0.15


STATE_OFF = 1.1e-9
VIBRATIONS = (
    ('another state at the reference', every(add('energies', STATE_OFF), {None}), 'same state, hartree | setting 1, second order'),
    ('another state at one point', every(add('energies', -STATE_OFF), {(2, -1)}), 'displaced points, hartree | setting 1, atom 0 z -1'),
    ('another state at one point, last setting', lambda own, found: add('energies', 0.15, None)(found[1, 1][2].value),
     'displaced points, hartree | setting 2, atom 0 y +1'),
    ('another state at one point of both', both, 'second difference of energies, hartree/bohr^2 | MahoQC, atom 0 y'),
    ('another final state of the optimization', lambda own, found: put(own['final'], 0, -74.85), 'optimization against the reference'),
    ('other occupied orbitals at one point', lambda own, found: put(own['spaces'], (3, -1), [0.7, 0.01]), '1 - c, occupied spaces'),
    ('other frozen orbitals at one point', lambda own, found: put(own['spaces'], (3, -1), [0.999, 0.71]), 'mu, frozen spaces'),
    ('a Hessian that is not symmetric', lambda own, found: put(own['hessian'][4], 1, own['hessian'][4][1] + 0.1), 'not symmetric'),
    ('another core', every(add('energies', 1.2e-3)), 'same state, hartree'),
    ('another core in MahoQC', lambda own, found: put(own['energies'], 1, -75.1012), 'one geometry against the reference'),
    ('MahoQC in another state at one point', lambda own, found: put(own['points'][1, 1]['energies'], 0, -74.85),
     'at displaced points, hartree | setting 0, atom 0 y +1'),
    ('a point not converged', lambda own, found: put(found[3, 1][1].value, 'failed', 'not converged'), 'atom 1 x +1, setting 1: external'),
    ('a point not converged, last setting', lambda own, found: put(found[3, 1][2].value, 'failed', 'not converged'), 'not converged'),
    ('no reference', lambda own, found: put(found[None][1].value, 'failed', 'KeyError'), 'reference, setting 1: external calculation, KeyError'),
    ('a point missing', lambda own, found: found.pop((4, -1)), 'points'),
    ('a short gradient', every(lambda x: x['gradients'][0].pop(), {(4, -1)}), 'finite numbers'),
    ('NaN in a gradient', every(lambda x: put(x['gradients'][0], 2, NAN), {(4, -1)}), 'finite numbers'),
    # An element of the diagonal follows its two points, one beside it with half of the change.
    ('one element of the external Hessian', every(add('gradients', 2.2 * 1.1e-7 * 2.0**-12, 3), {(3, 1)}), 'atom 1 x, atom 1 x'),
    ('one element of the Hessian of MahoQC', lambda own, found: [put(own['hessian'][i], 5 - i, own['hessian'][i][5 - i] + 1.1e-7) for i in (1, 4)],
     'atom 0 y, atom 1 y'),
    ('a Hessian of MahoQC cut', lambda own, found: own['hessian'][5].pop(), 'finite numbers'),
    ('a wavenumber', lambda own, found: put(own['wavenumbers'], 0, own['wavenumbers'][0] - 0.011), 'wavenumber, cm^-1 | 0'),
    ('a wavenumber missing', lambda own, found: own['wavenumbers'].pop(), 'finite numbers'),
    ('another step', lambda own, found: put(own, 'step', own['step'] * (1 + 1e-6)), 'element of the Hessian'),
    ('a force at the optimized geometry', every(add('gradients', 2.6e-7, 4), {None}), 'optimized geometry, hartree/bohr | atom 1 y'),
    ('a change from the first setting of the plan', lambda own, found: add('gradients', 3e-8 * 2.0**-12, 0)(found[0, 1][0].value),
     'tightening, plan, setting 0 to 1 | Hessian'),
    ('a change to the setting added', lambda own, found: add('gradients', 3e-8 * 2.0**-12, 0)(found[0, 1][2].value),
     'tightening, additional, setting 1 to 2 | Hessian'),
)


def frequencies():
    def run(names, change=lambda own, found: None):
        judge = second.Judge(second.expected)

        def prepare(name, case):
            judge.add(name, 'positions, bohr', '', 0, second.POSITIONS)
            for what in ('other frozen orbitals', 'a residual above its threshold'):
                judge.condition(name, what, True)
            own, found = vibrations(case)
            change(own, found)
            return own, found
        with redirect_stdout(io.StringIO()) as printed:
            return second.compare_all(names, prepare, judge, second.CASES, second.judge_case), judge, printed.getvalue()
    status, judge, printed = run(list(second.CASES))
    # Water, OH: 45, 21 elements, 3, 1 wavenumbers, 9, 6 components; at 18, 12 points three settings, c and mu; second
    # differences of the 9, 6 coordinates for four sets of energies; for each 3 + 4 + 6 of the reference and 6 changes.
    assert (status, judge.missed) == (0, 0) and len(judge.rows) == 66 + 4 + 15 + 5 * 30 + 4 * 15 + 2 * 19, printed
    assert run(['OH UHF'])[0] == 2, 'a run without all systems'
    for what, change, part in VIBRATIONS:
        for name in second.CASES:
            status, judge, printed = run([name], change)
            missed = [f'{r["group"]} | {r["what"]}' for r in judge.rows if not r['passed']]
            assert status == 1 and any(part in m for m in missed), (what, name, status, missed, printed)
            # After another state no number of a Hessian is quoted.
            assert not ('state' in what or 'orbitals' in what) or 'Hessians apart' not in printed, (what, printed)


# ---- text of foreign exceptions ----------------------------------------------------------------------


class Nothing(MagicMock):
    """A module of which everything can be asked and nothing is true to life."""
    __path__, __version__ = [], '0'


class StandIns:
    """Finds the foreign modules, with `error` instead of a module if it is given."""

    def __init__(self, error=None):
        self.error = error

    def find_spec(self, name, path=None, target=None):
        if name.partition('.')[0] in FOREIGN:
            return ModuleSpec(name, self, is_package=True)
        return None

    def create_module(self, spec):
        if self.error:
            raise self.error
        return Nothing(name=spec.name)

    def exec_module(self, module):
        pass


VALIDATORS = [*sorted(p.stem for p in BLACKBOX.glob('compare-*.py')), 'mp2-total-energies']


def printed_by(tool, arguments):
    """Exit status and output of a validator, run as from the command line."""
    text = io.StringIO()
    with redirect_stdout(text), redirect_stderr(text), patch.object(sys, 'argv', [tool.__name__, *arguments]):
        try:
            tool.finish(tool.__name__, tool.main)
        except SystemExit as end:
            return end.code, text.getvalue()
    raise AssertionError('no exit status')


def boundary():
    sys.meta_path.insert(0, StandIns())
    environment = dict(os.environ)
    assert len(VALIDATORS) == 12, VALIDATORS
    tools = {name: import_module(name) for name in VALIDATORS}
    m2 = tools['compare-integrals']

    def failing(error):
        def fail(*arguments, **more):
            raise error
        return fail
    with TemporaryDirectory() as folder, patch.object(metadata, 'version', lambda name: '0'):
        work = Path(folder) / 'work'
        program = Path(folder) / 'program'
        program.write_text('')
        program.chmod(0o755)
        (Path(folder) / 'external').mkdir()  # the case of mp2-total-energies
        (Path(folder) / 'external/pyscf.json').write_text('{}')
        arguments = {name: [folder] for name in VALIDATORS} | {
            'compare-integrals': ['--mahoqc', str(program)], 'compare-mp2-gradients': [folder, str(program), str(work)],
            'compare-mp2-frequencies': [folder, str(work)]}
        stages = {name: [(tool, 'compare')] for name, tool in tools.items() if name != 'mp2-total-energies'} | {
            'mp2-total-energies': [(tools['mp2-total-energies'], 'energies')],
            'compare-integrals': [(m2, 'run_case')],
            **{name: [(tools[name], 'native')] for name in ('compare-mp2-gradients', 'compare-mp2-frequencies')}}
        for name, tool in tools.items():
            if 'm2.calibrate' in (BLACKBOX / f'{name}.py').read_text(encoding='utf-8'):
                stages[name].append((m2, 'calibrate'))
        for name, tool in tools.items():
            for owner, stage in stages[name]:
                for error in (ValueError(MARKER), RuntimeError(MARKER), OSError(MARKER), KeyError(MARKER)):
                    with patch.object(m2, 'calibrate', lambda *a: {}), patch.object(owner, stage, failing(error)):
                        status, text = printed_by(tool, arguments[name])
                    if (work / 'results.json').exists():
                        text += (work / 'results.json').read_text(encoding='utf-8')
                    assert MARKER not in text and type(error).__name__ in text, (name, stage, text)
                    assert status == (1 if name == 'compare-symmetry' else 2), (name, stage, status, text)
                with patch.object(m2, 'calibrate', lambda *a: {}), patch.object(owner, stage, failing(Refusal('our words'))):
                    status, text = printed_by(tool, arguments[name])
                assert status and 'our words' in text, (name, stage, status, text)

        # The two runs of mp2-total-energies, with numbers of this test: NaN hides in a maximum and in a comparison.
        energies, nan = tools['mp2-total-energies'], float('nan')
        assert energies.settled([(-1.0, -2.0), (-1.0, -2.0 + 5e-11)]) == (-1.0, -2.0 + 5e-11)
        for call, wanted in ((lambda: energies.settled([(nan, -2.0), (-1.0, -2.0)]), 'not finite'),
                             (lambda: energies.settled([(-1.0, nan), (-1.0, -2.0)]), 'not finite'),
                             (lambda: energies.settled([(-1.0, -2.0), (-1.0, float('inf'))]), 'not finite'),
                             (lambda: energies.settled([(-1.0, -2.0), (-1.0, -2.0 + 2e-10)]), 'change on tightening'),
                             (lambda: energies.energies({'tolerances': [[1e-13, 1e-10]]}), 'two pairs')):
            try:
                call()
            except Refusal as error:
                assert wanted in str(error), error
            else:
                raise AssertionError(wanted)

        # A place of its own: the basis library of the other program.
        with patch.object(m2, 'pyscf_molecule', failing(ValueError(MARKER))):
            assert m2.library_check([], 'x', 'spherical', {'charge': 0, 'multiplicity': 1}, {}, 1) == {
                'available': False, 'reason': 'ValueError'}

        # The calculation in a process of its own, whose streams go to a file.
        gradients = tools['compare-mp2-gradients']
        for error, wanted in ((ValueError(MARKER), 'ValueError'), (NotConverged('our words'), 'our words')):
            kept = [os.dup(n) for n in (1, 2)]
            try:
                with patch.object(gradients, 'calculate', failing(error)):
                    result = gradients.evaluate({})
            finally:
                for n, copy in zip((1, 2), kept):
                    os.dup2(copy, n)
                    os.close(copy)
            assert result == {'failed': wanted}, result
        mol = Nothing(cart=False, symmetry=False)
        job = {'atoms': [], 'basis': {}, 'multiplicity': 1, 'method': 'rhf', 'cores': (0, 1), 'seeds': [1, 2, 3],
               'gradient': True, 'settings': ((1, 1, 1), 200)}
        with patch.object(m2, 'pyscf_molecule', lambda *a: mol):
            with patch.object(gradients.m5, 'solve', failing(NotConverged(MARKER))):
                assert gradients.calculate(job) == {'failed': 'not converged'}
            with patch.object(gradients.m5, 'solve', failing(ValueError('rhf: external SCF not converged'))):
                try:
                    gradients.calculate(job)
                except ValueError as error:
                    assert not isinstance(error, Refusal)  # a foreign error is no missing convergence, whatever it says
                else:
                    raise AssertionError('a foreign error was taken for a missing convergence')

    # A failed import, in a process for each validator: type only, a tool error, no traceback.
    script = ('import runpy, sys\nsys.path[:0] = [sys.argv.pop(1)]\n'
              'from test_blackbox_validators import MARKER, StandIns\n'
              'del sys.modules["boundary"]\n'  # imported again by the validator, as in a real run
              'sys.meta_path.insert(0, StandIns(ImportError(MARKER)))\n'
              'sys.argv.pop(0)\nrunpy.run_path(sys.argv[0], run_name="__main__")\n')
    for name in VALIDATORS:
        done = subprocess.run([sys.executable, '-B', '-c', script, str(Path(__file__).resolve().parent),
                               str(BLACKBOX / f'{name}.py'), *arguments[name]], capture_output=True, text=True,
                              env=environment, check=False)
        text = done.stdout + done.stderr
        assert done.returncode == 2 and MARKER not in text and 'ImportError' in text and 'Traceback' not in text, (name, text)


if __name__ == '__main__':
    judgement()
    frequencies()
    boundary()
    print('validators:', len(VALIDATORS), 'faults of the judgements:', len(FAULTS), len(VIBRATIONS))
