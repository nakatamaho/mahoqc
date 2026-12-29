"""The plan of compare-mp2-gradients.py and the judgement of its numbers: systems, limits, readers, quotients.
frequency_judgement.py uses the judge and the readers with a plan of its own.

Without NumPy and without the other program, so that tests/test_blackbox_validators.py can plant faults in every
input. What a result must contain follows from the table CASES and never from the result itself.
"""
from collections import Counter
from decimal import Decimal
from math import isfinite
from typing import NamedTuple

from boundary import Refusal, reason

# The limits of the plan: hartree/bohr for a component and between the two steps, hartree for the same state.
COMPONENT, STEPS, STATE = 1e-8, 3e-9, 1e-9
# Of this tool, for an upper bound of sine^2 of the largest angle between the spaces of a displaced point and of the
# center, in the metric of the center. In part C the bound is at most 1.6e-24 for these molecules at 2^-39 bohr; growth
# with the square gives 5e-5 at 0.01 bohr. A number above the limit need not mean another state.
SPACES = 1e-3
UNIT = Decimal('0.0025')      # bohr; the displaced points in this unit
POINTS = (-4, -2, -1, 1, 2, 4)
WIDTHS = {2: '0.005', 1: '0.0025'}  # bohr
TIGHTENING = 0.1              # M5: largest change on tightening, in limits
POSITIONS = 1e-14             # bohr; the projection on the point group moves the nuclei by rounding alone
# Thresholds of the orbital gradient of the densities from which a calculation that did not converge is made again.
AGAIN = (4e-12, 2e-12)
SPACE_NAMES = ('occupied', 'frozen', 'active')


class Case(NamedTuple):
    method: str
    multiplicity: int
    basis: str
    atoms: tuple
    cores: tuple
    measured: str           # the molecule in MEASURE
    symmetry: dict
    quotient: bool = True   # whether differences of energies are formed
    trial: tuple = ()       # total energies of the preparation: ROHF, all electrons, with the core

    @property
    def names(self):
        """Of the total energies, in the order of every list of them."""
        return ['Hartree-Fock'] + [f'second order, core {c}' for c in self.cores]


ON, OFF = {'enabled': True}, {'enabled': False}
# 2B1; the automatic filling ends in 2A1.
B1 = {'enabled': True, 'occupations': [{'species': 'R1.1', 'alpha': 1, 'beta': 0},
                                       {'species': 'R1.2', 'alpha': 4, 'beta': 4}]}
NH2 = ('N 0.02 0.05 0', 'H 1.55 0 1.20', 'H -1.45 0 1.15')
CASES = {
    'NH2 ROHF': Case('rohf', 2, '6-31g', NH2, (0, 1), 'nh2-rohf', B1,
                     trial=(-55.529512377571, -55.617380322704, -55.616305112235)),
    'CH2 ROHF': Case('rohf', 3, '6-31g*', ('C 0 0.03 0', 'H 1.90 0 0.62', 'H -1.80 0 0.70'), (0, 1),
                     'ch2-rohf:6-31g*', ON, trial=(-38.912094706909, -38.999890390315, -38.997876301834)),
    'O2 ROHF': Case('rohf', 3, '6-31g', ('O 0 0 0', 'O 0.10 0.20 2.25'), (0, 2), 'o2-rohf', ON,
                    trial=(-149.528477027195, -149.795144821877, -149.793144559235)),
    'water RHF': Case('rhf', 1, '6-31g', ('O 0.0625 -0.03125 0.125', 'H 0.25 1.4375 -0.875',
                                          'H -0.125 -1.375 -0.9375'), (0, 1), 'water', ON),
    'ammonia RHF': Case('rhf', 1, 'sto-3g', ('N 0 0 0', 'H 1.77 0 0.72', 'H -0.85 1.60 0.65', 'H -0.95 -1.45 0.80'),
                        (0, 1), 'ammonia', ON, False),
    'OH UHF': Case('uhf', 2, '6-31g', ('O 0 0.125 0', 'H 0.3125 0 1.875'), (0, 1), 'oh-uhf', OFF, False),
    'NH2 UHF': Case('uhf', 2, '6-31g', NH2, (0, 1), 'nh2-uhf', B1),
}


def require(holds, message):
    if not holds:
        raise Refusal(message)


# ---- what a case must have -----------------------------------------------------------------------


def component(i):
    return f'atom {i // 3} {"xyz"[i % 3]}'


def expected(case):
    """Group and name of every number with a limit, from the table alone."""
    parts = range(3 * len(case.atoms))
    keys = []
    for core in case.cores:
        keys += [('positions, bohr', f'core {core}'), ('condition', f'core {core}: other frozen orbitals'),
                 ('condition', f'core {core}: another determinant'),
                 ('condition', f'core {core}: a residual above its threshold')]
    keys += [('state of MahoQC, hartree', f'density with {t}') for t in AGAIN]
    keys.append(('condition', 'center: MahoQC not converged'))
    for name in case.names:
        keys += [('state of MahoQC, hartree', name), ('same state, hartree', name)]
    if case.method != 'rohf':
        keys += [('gradient, hartree/bohr', f'core {core}, {component(i)}') for core in case.cores for i in parts]
        keys += [('tightening, energies', ''), ('tightening, gradient', '')]
    for i in parts if case.quotient else ():
        for step in POINTS:
            at = f'{component(i)} at {step}'
            keys += [('condition', f'{at}: MahoQC not converged'), ('same state at displaced points, hartree', at)]
            keys += [(f'bound of sine^2, {space} spaces', at) for space in SPACE_NAMES]
        for core in case.cores:
            keys.append(('steps apart, hartree/bohr', f'core {core}, {component(i)}'))
            keys += [(f'quotient with {width} bohr, hartree/bohr', f'core {core}, {component(i)}')
                     for width in WIDTHS.values()]
    return keys


class Judge:
    """Every number that has a limit. Nothing stops at a miss, so that all numbers are seen."""

    def __init__(self, wanted=expected):
        self.rows, self.missed, self.expected = [], 0, wanted

    def add(self, case, group, what, value, limit):
        value = float(value)
        passed = isfinite(value) and abs(value) <= limit
        self.rows.append({'case': case, 'group': group, 'what': what, 'limit': limit, 'passed': passed,
                          'value': value if isfinite(value) else str(value)})
        if not passed:
            self.missed += 1
            print('MISSED', case, '|', group, '|', what, value, 'limit', limit)

    def refuse(self, case, what):
        """A fault that is none of the expected numbers."""
        self.add(case, 'refused', what, 1, 0)

    def condition(self, case, what, holds):
        self.add(case, 'condition', what, 0 if holds else 1, 0)

    def complete(self, name, case):
        """Refuse a case that has not every expected number exactly once."""
        found = Counter((r['group'], r['what']) for r in self.rows if r['case'] == name and r['group'] != 'refused')
        wanted = Counter(self.expected(case))
        for what, keys in (('without a number', wanted - found), ('not expected or twice', found - wanted)):
            if keys:
                self.refuse(name, f'{what}: {keys.total()}, the first is {" | ".join(next(iter(keys)))}')

    def summary(self, case):
        groups = dict.fromkeys(r['group'] for r in self.rows if r['case'] == case)
        for group in groups:
            rows = [r for r in self.rows if r['case'] == case and r['group'] == group]
            print(f'  {group}: {sum(r["passed"] for r in rows)} of {len(rows)} hold; largest',
                  max(abs(float(r['value'])) for r in rows), 'limit', max(r['limit'] for r in rows))


# ---- readers -------------------------------------------------------------------------------------


def numbers(values, count, what):
    require(isinstance(values, list) and len(values) == count
            and all(isinstance(x, (int, float)) and not isinstance(x, bool) and isfinite(x) for x in values),
            f'{what}: not {count} finite numbers')
    return values


def results_of(case, result, gradient, what):
    """Total energies of the determinant and for each core, and for each core a gradient or none at all."""
    numbers(result['energies'], 1 + len(case.cores), f'{what}, energies')
    require(isinstance(result['gradients'], list) and len(result['gradients']) == (len(case.cores) if gradient else 0),
            f'{what}: number of gradients')
    for core, values in zip(case.cores, result['gradients']):
        numbers(values, 3 * len(case.atoms), f'{what}, gradient with core {core}')
    return result


def external_of(case, result, gradient=False):
    require('failed' not in result, f'external calculation, {result.get("failed")}')
    return results_of(case, result, gradient, 'external calculation')


def points_of(case, result, steps):
    """The points of measure_mp2_gradient, which must be these steps, each once: energies, whether the SCF converged,
    the bound for each space, the larger one of the spins."""
    require('failed' not in result, f'MahoQC, {result.get("failed")}')
    lines = result['lines']
    require(len(lines) > 2 and lines[-1] == 'end' and lines[0].split()
            == ['positions'] + [x for line in case.atoms for x in line.split()[1:]], 'MahoQC, another output or geometry')
    spins = 1 if case.method == 'rhf' else 2
    out = {}
    for line in lines[1:-1]:
        words = line.split()

        def after(word, count):
            """The numbers behind each occurrence of the word, exactly as printed."""
            found = [Decimal(words[i + 1]) for i, w in enumerate(words[:-1]) if w == word]
            require(len(found) == count and all(x.is_finite() for x in found),
                    f'MahoQC, {words[:2]}: not {count} finite numbers for {word}')
            return found
        try:
            step = int(words[1])
            require(words[0] == 'point' and step in steps and step not in out, f'MahoQC, unexpected {words[:2]}')
            energies = [float(after(k, 1)[0]) for k in ('E_HF', 'E_all', 'E_core')]
            (residual,), (threshold,) = after('residual', 1), after('threshold', 1)
            spaces = {space: after(space, spins) for space in SPACE_NAMES}
            require(after('spin', spins) == [case.cores[-1]] * spins, f'MahoQC, {words[:2]}: another core')
        except (ArithmeticError, IndexError, ValueError) as error:
            raise error if isinstance(error, Refusal) else Refusal(f'MahoQC, a line that is no point: {words[:2]}')
        require(residual >= 0 and threshold > 0 and all(x >= 0 for values in spaces.values() for x in values),
                f'MahoQC, {words[:2]}: a negative residual or bound')
        out[step] = {'energies': energies, 'converged': residual <= threshold,
                     'spaces': {space: max(values) for space, values in spaces.items()},
                     'odd': line.partition(' odd ')[2]}
    require(out.keys() == set(steps), f'MahoQC, points {sorted(out)} in place of {sorted(steps)}')
    return out


# ---- judgement -----------------------------------------------------------------------------------


def minus(a, b):
    return [x - y for x, y in zip(a, b, strict=True)]


def largest(values):
    return max(map(abs, values))


def quotient(energies, width):
    """The fourth-order difference with the step `width` times 0.0025 bohr, for each energy."""
    return [(8 * (a - b) - (c - d)) / (12 * width * float(UNIT))
            for a, b, c, d in zip(*(energies[s] for s in (width, -width, 2 * width, -2 * width)), strict=True)]


def attempt(name, judge, what, read, *arguments):
    """The value of a reader, or None and a refusal."""
    try:
        return read(*arguments)
    except Refusal as error:
        judge.refuse(name, f'{what}: {error}')
        return None


def judge_table(name, case, own, found, judge):
    """The geometry of the table: the last settings count, the ones before show the sensitivity."""
    closed = case.method != 'rohf'
    at_table = [attempt(name, judge, 'geometry of the table', external_of, case, f.result(), closed)
                for f in found['table']]
    if None in at_table:
        return
    for warning in dict.fromkeys(w for x in at_table for w in x['warnings']):
        print('  the external program warns:', warning)
    last = at_table[-1]
    for what, mine, other in zip(case.names, own['energies'], last['energies'], strict=True):
        print(f'  {what}: MahoQC {mine:.12f} external {other:.12f} difference {mine - other:.3e}')
        judge.add(name, 'same state, hartree', what, mine - other, STATE)
    if closed:
        for core, mine, other in zip(case.cores, own['gradients'], last['gradients'], strict=True):
            print(f'  core {core}: external gradient', other)
            for i, d in enumerate(minus(mine, other)):
                judge.add(name, 'gradient, hartree/bohr', f'core {core}, {component(i)}', d, COMPONENT)
    for before, after in zip(at_table, at_table[1:]):
        judge.add(name, 'tightening, energies', '', largest(minus(after['energies'], before['energies'])),
                  TIGHTENING * STATE)
        judge.add(name, 'tightening, gradient', '', max(
            largest(minus(a, b)) for a, b in zip(after['gradients'], before['gradients'], strict=True)),
            TIGHTENING * COMPONENT)
    if case.trial:
        library = attempt(name, judge, 'its own basis data', external_of, case, found['library'].result())
        if library:
            print('  recorded, without a limit: its own basis data by name', library['energies'])
            print('    MahoQC minus trial', minus(own['energies'], case.trial))
            print('    same basis data minus trial', minus(last['energies'], case.trial))
            print('    its own basis data minus trial', minus(library['energies'], case.trial))


def judge_component(name, case, own, i, measured, external, judge):
    """One coordinate: the six displaced points in both programs, then the quotients."""
    what = component(i)
    points = attempt(name, judge, what, points_of, case, measured.result(), (0, *POINTS)) or {}
    energies = {}
    for step in POINTS:
        x = attempt(name, judge, f'{what} at {step}', external_of, case, external[step].result())
        if x:
            energies[step] = x['energies']
            if x['again']:
                print(f'  {what} at {step}: external calculation made again, {x["again"]} times')
        if step in points:
            p = points[step]
            judge.condition(name, f'{what} at {step}: MahoQC not converged', p['converged'])
            for space, value in p['spaces'].items():
                judge.add(name, f'bound of sine^2, {space} spaces', f'{what} at {step}', value, SPACES)
            if x:
                judge.add(name, 'same state at displaced points, hartree', f'{what} at {step}',
                          largest(minus(p['energies'], x['energies'])), STATE)
    if energies.keys() != set(POINTS):
        return  # no quotient without one of the points
    quotients = {width: quotient(energies, width) for width in WIDTHS}
    # The same with energies of MahoQC: an estimate of the error of the formula.
    formula = points and {width: quotient({s: p['energies'] for s, p in points.items()}, width) for width in WIDTHS}
    for k, core in enumerate(case.cores):
        mine = own['gradients'][k][i]
        apart = {width: mine - q[k + 1] for width, q in quotients.items()}
        print(f'  core {core}, {what}: MahoQC {mine:.12f} quotients', *(f'{q[k + 1]:.12f}' for q in quotients.values()),
              'differences', *(f'{d:.3e}' for d in apart.values()), *(['with energies of MahoQC'] if formula else []),
              *(f'{mine - q[k + 1]:.3e}' for q in (formula or {}).values()))
        judge.add(name, 'steps apart, hartree/bohr', f'core {core}, {what}', quotients[2][k + 1] - quotients[1][k + 1],
                  STEPS)
        for width, d in apart.items():
            judge.add(name, f'quotient with {WIDTHS[width]} bohr, hartree/bohr', f'core {core}, {what}', d, COMPONENT)


def judge_case(name, case, own, found, judge):
    """`own`: energies and gradients of MahoQC. `found`: futures of the runs at the center, at the geometry of the
    table, with the other basis data, and for each coordinate (atom, direction) of the displaced points."""
    results_of(case, own, True, 'MahoQC')
    center = attempt(name, judge, 'center', points_of, case, found['center'].result(), (0,))
    if center:
        print('  state of MahoQC, odd orbitals:', center[0]['odd'])
        judge.condition(name, 'center: MahoQC not converged', center[0]['converged'])
        for what, d in zip(case.names, minus(own['energies'], center[0]['energies']), strict=True):
            judge.add(name, 'state of MahoQC, hartree', what, d, STATE)
    judge_table(name, case, own, found, judge)
    if case.quotient:
        for i in range(3 * len(case.atoms)):
            judge_component(name, case, own, i, *found['moved'][i // 3, i % 3], judge)


def compare_all(names, prepare, judge, cases=None, judge_one=None):
    """Judge the cases; `prepare(name, case)` starts one and gives what judge_case takes. The exit status."""
    cases, judge_one = cases or CASES, judge_one or judge_case
    waiting, compared, status = {}, set(), 0

    def guarded(name, action):
        nonlocal status
        try:
            return action()
        except Refusal as error:
            judge.refuse(name, str(error))
        except Exception as error:
            print(name, 'tool error:', reason(error))
            status = 2
        return None
    for name in names:  # everything is under way before the first result is judged
        started = guarded(name, lambda: prepare(name, cases[name]))
        if started:
            waiting[name] = started
    for name, (own, found) in waiting.items():
        print(name)
        guarded(name, lambda: judge_one(name, cases[name], own, found, judge) or compared.add(name))
        judge.complete(name, cases[name])
        judge.summary(name)
    print('systems compared:', len(compared), 'of', len(cases), 'numbers with a limit:', len(judge.rows), 'missed:',
          judge.missed)
    return status or (1 if judge.missed else 0 if compared == set(cases) else 2)
