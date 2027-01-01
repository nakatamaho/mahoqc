#!/usr/bin/env python3
"""Reference energies of He, Be, H2 and LiH for the gausslet line (G3, part C).

Equations: GRH-EQ-110 to GRH-EQ-114 of docs/derivations/gausslet/gausslet-rhf.md, and GPB-EQ-112 of
docs/derivations/gausslet/product-basis.md. Criteria: docs/verification/gausslet-rhf.md,
"References for the physical problem", whose sizes, limits and rules are frozen. This is numerics,
not symbolic proof.

Two programs compute the energies by different routes. They print numbers only; this program gives
all arguments and owns all expected values and limits. Every run that passes its own test leaves a
record: its output as printed, the arguments and the digest of the program.

integrals     1s functions with two exponents at one or two nuclei. The closed forms come from
              Fourier transforms of exp(-ar)/r (`Closed`), not from the coordinates of the programs;
solve         one energy with the sizes of the plan or with one change, kept as a record;
changes       the changes of route 1 by each parameter alone and by all together;
published     route 1 alone against published numbers;
virial        GRH-EQ-110 for one nucleus, route 1 alone;
one-electron  the lowest level of one electron against solve_two_centers.py;
refusals      what must end with an error, in a small basis; for route 2 the first two steps too;
gaussian      one energy of mahoqc-scf in an even-tempered set, against the recorded one. That
              detects changes and is no comparison with the reference;
second        one energy of route 2 with the sizes of the plan, the smaller ones or more nodes;
accept        the gate of the plan for E_ref and u_ref. It reads the records of `solve`, `second`
              and `gaussian` and those of `integrals` with the bits of `solve`, and evaluates every
              check of the plan again from them, those of the integrals, of all changes and of
              the levels of one electron included, then route 1 against route 2, u_ref, the
              published numbers, GRH-EQ-110 and the Gaussian energies, each with the u_ref measured
              here. No earlier verdict is used, and a missing record is a failure. Not repeated:
              `refusals`, `rules`, the integrals of He and Be by route 1 in binary64 and the
              comparison of the Gaussian energy with the recorded one, none of them in the plan;
compare       the same without the Gaussian energy. It accepts nothing;
rules         the closed forms, the arguments and the decisions on made-up numbers; with a system
              the whole way from made-up programs over the records to the acceptance.

Printed numbers, limits and their differences are Fractions, so no comparison with a limit rounds.
Closed forms, roots and the levels of one electron come from mpmath and keep all its digits.

No energy of a gausslet calculation is used and no share is formed here (part E).
Assumptions: point nuclei, no relativity, orbitals symmetric about the center or the axis.
"""
import argparse
import contextlib
import functools
import hashlib
import io
import json
import os
import resource
import subprocess
import sys
import tempfile
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

from mpmath import mp, mpf

import solve_two_centers

DIGITS = 60
mp.dps = DIGITS
EXPONENTS = '1', '2.7'

# Limits of the plan, hartree.
RESIDUAL = '1e-7'
ONE_BODY = Fraction('1e-11')
REPULSION = Fraction('1e-10')
ONE_ELECTRON = Fraction('1e-9')
ROUTES = Fraction('1e-8')
MORE_NODES = Fraction('1e-11')
UNCERTAINTY = Fraction('5e-6')
GAUSSIAN_BELOW = Fraction('1e-8')
GAUSSIAN_ABOVE = Fraction('2e-5')
# Not in the plan: sums of returned numbers, defects, and the energies of `RECORDED` in another
# build. The residual alone allows 2e-14/(lambda_1/2), 3e-13 hartree for LiH; the rest is rounding.
CONSISTENT = Fraction('1e-12')
REPEATED = Fraction('1e-11')
COMMUTATOR = Fraction('1e-10')  # the residual formed in two ways; a thousandth of its limit
LEVELS = Fraction('1e-6')  # occupied levels of both routes; ten times the limit of the residual
TWO_FORMS = Fraction('1e-11')  # the energy of route 2 from its integrals and from its Fock matrix
GAUSSIAN_REPEATED = Fraction('1e-9')  # a Gaussian energy in another build; ten times its threshold
# Not a choice: orthonormal orbitals with the residual norm d have levels, eigenvalues of C^T F C,
# within d of as many different eigenvalues of F. Below, those must be the lowest ones.
OCCUPATION = Fraction(RESIDUAL)

ITERATIONS = {1: 60, 2: 100}  # limits of the extrapolated and of the damped iteration
SYSTEMS = {
    # charges, distance, electrons
    'He': ((2, 0), None, 2),
    'Be': ((4, 0), None, 4),
    'H2': ((1, 1), '1.4', 2),
    'LiH': ((3, 1), '3.015', 4),
}
# functions (radial, angular), decay, order of the panels, nodes in eta, largest l
ROUTE_1 = {
    'He': (32, 1, '1.7', 24, 1, 0),
    'Be': (32, 1, '2', 24, 1, 0),
    'H2': (20, 14, '1.5', 18, 50, 40),
    'LiH': (26, 20, '3', 18, 60, 60),
}
# orbitals, potential (functions in x by eta), distance of the foci; the smaller sizes
ROUTE_2 = {
    'He': ((56, 14), (82, 24), '0.8', (48, 12), (70, 20)),
    'Be': ((54, 22), (80, 36), '2', (44, 20), (64, 32)),
    'H2': ((54, 12), (80, 22), '1.4', (44, 10), (64, 18)),
    'LiH': ((50, 20), (80, 34), '3.015', (40, 18), (64, 32)),
}
ROUTE_2_RUNS = 'base', 'smaller', 'nodes'
# Published energies and the differences allowed beyond u_ref; the plan has the sources.
PUBLISHED = {
    'He': ('-2.86167999561224', '1e-12'),
    'Be': ('-14.57302316831640', '1e-12'),
    'H2': ('-1.1336295715', '1e-9'),
    'LiH': ('-7.9873524', '5e-7'),
}
# Even-tempered shells of each nucleus: l, first exponent, ratio, number. Functions in all.
GAUSSIAN = {
    'He': ([('He', [(0, '0.06', '1.75', 26)])], 26),
    'Be': ([('Be', [(0, '0.025', '1.75', 28)])], 28),
    'H2': ([('H', [(0, '0.04', '2.1', 16), (1, '0.12', '2.2', 6), (2, '0.35', '2.4', 3)])]*2, 98),
    'LiH': ([('Li', [(0, '0.02', '2', 22), (1, '0.04', '2.2', 8), (2, '0.12', '2.4', 4)]),
             ('H', [(0, '0.03', '2', 17), (1, '0.08', '2.2', 6), (2, '0.25', '2.4', 3)])], 116),
}
# E_ref, the energies of route 1 with the sizes of the plan; ten times its largest change; u_ref,
# both rounded up; the Gaussian energies. They were entered after the runs. Comparing a run with
# them detects changes and verifies nothing; the limits of the plan use measured numbers only. The
# first three are not changed without a new review of the reference.
RECORDED = {
    'He': ('-2.8616799956122', '1e-11', '1.6e-11', '-2.861679958030'),
    'Be': ('-14.5730231678030', '1.3e-7', '1.3e-7', '-14.573022140646'),
    'H2': ('-1.1336295714684', '1e-12', '3e-12', '-1.133624816488'),
    'LiH': ('-7.9873522372211', '4.4e-9', '4.4e-9', '-7.987344686657'),
}


def check(good, message):
    if not good:
        raise AssertionError(message)


def exact(x):
    """A number of mpmath as a Fraction, all bits."""
    return (-1 if x < 0 else 1)*Fraction(int(abs(x).man))*Fraction(2)**int(abs(x).exp)


def rounded(x):
    return mpf(x.numerator)/x.denominator


def shown(x, digits):
    return mp.nstr(rounded(x), digits)


def root(x):
    return exact(mp.sqrt(rounded(x)))


def within(value, expected, limit, label):
    """The difference must not exceed the limit. The ratio is printed."""
    error = abs(value-expected)
    print(f'  {label}: {shown(value, 16)}, difference {shown(value-expected, 3)}, limit '
          f'{shown(limit, 3)}')
    check(error <= limit, f'{label}: difference {shown(value-expected, 5)} above '
          f'{shown(limit, 3)}')


def number(text):
    """A printed number, exactly."""
    try:
        value = Decimal(text)
    except ArithmeticError:
        value = Decimal('nan')
    check(value.is_finite(), f'number {text}')
    return Fraction(value)


# Arguments

def fifth(text, sign):
    """A decimal number made larger or smaller by a fifth, exactly."""
    return str(Decimal(text)*Decimal(5+sign)/5)


def route_1(system, change='base'):
    """All arguments of the program of route 1."""
    (z1, z2), distance, electrons = SYSTEMS[system]
    radial, angular, decay, order, nodes, largest = ROUTE_1[system]
    stretch, halved = '1', 0
    name, _, way = change.partition('-')
    check(change in CHANGES[system], f'unknown change {change}')
    sign = {'up': 1, 'down': -1, '': 0}[way]
    # The largest number of everything; the decay constant goes both ways.
    parts = ('radial', 'angular', 'order', 'nodes', 'largest', 'outer') if name == 'together' else (
        name,)
    size = 1 if name == 'together' else sign
    if 'radial' in parts:
        radial += 4*size
    if 'angular' in parts and distance:
        angular += 2*size
    if 'order' in parts:
        order += 4*size
    if 'nodes' in parts and distance:
        nodes += 10*size
    if 'largest' in parts and distance:
        largest += 10*size
    if 'outer' in parts:
        stretch = fifth(stretch, size)
    if name in ('decay', 'together'):
        decay = fifth(decay, sign)
    if name in ('halved', 'together'):
        halved = 1
    # The outer end belongs to the rule 45/decay, so it moves with the decay constant.
    outer = '60' if distance is None else str(Decimal(45)/Decimal(decay))
    return {'precision': 113 if distance is None else 53, 'z1': z1, 'z2': z2,
            'distance': distance or 0, 'electrons': electrons, 'skipped': 0,
            'radial': radial, 'angular': angular,
            'decay': decay, 'order': order, 'nodes': nodes, 'largest': largest, 'outer': outer,
            'stretch': stretch, 'halved': halved, 'residual': RESIDUAL, 'iterations': ITERATIONS[1]}


BOTH = 'radial', 'decay', 'order', 'outer', 'together'
CHANGES = {system: ('base', 'halved', *(f'{name}-{way}' for name in (
    BOTH if data[1] is None else (*BOTH, 'angular', 'nodes', 'largest')) for way in ('up', 'down')))
           for system, data in SYSTEMS.items()}


def route_2(system, run='base'):
    """All arguments of the program of route 2, which has two foci for one nucleus too (z2 = 0).

    Its commands and fields are those of route 1 without the grid. `solve` takes these arguments and
    prints `precision` (bits), `orbital_functions` and `potential_functions` (in x and eta),
    `functions` (of the orbitals), `gauss` (orders in x and eta), `distance` (of the foci),
    `iterations`, `residual`, `energy`, `energy_fock` (the same from the Fock matrix), `nuclear`,
    `kinetic`, `potential` (with the nuclear repulsion), `levels` (the lowest of the final Fock
    matrix, one more than occupied), `occupied` (eigenvalues of its block between the occupied
    orbitals), `one_electron`, `defect`, `metric` and `commutator` (norm of FDS-SDF, D the sum over
    the occupied orbitals, in the metric of `residual`). The sizes and the distance are those of the
    arrays that did the work. `skipped` lowest orbitals stay empty, zero in every run of the plan.
    `path` is `solve` and prints after it the matrices of `first_steps`. `integrals` takes the
    arguments without the electrons, the orbitals and the iteration, with `exponent_a` and
    `exponent_b`, and prints `precision`, `gauss`, `potential_functions`, `overlap`, `kinetic`,
    `attraction1`, `attraction2` (unit charges at the foci) for a, b at the first and a, b at the
    second focus, `repulsion` of a^2, b^2 and a^2-b^2 with b at the second focus, and `orthonormal`,
    X^T S X for the columns X that the program makes from the overlap matrix S."""
    (z1, z2), _, electrons = SYSTEMS[system]
    orbital, potential, distance, *smaller = ROUTE_2[system]
    check(run in ROUTE_2_RUNS, f'unknown run {run}')
    if run == 'smaller':
        orbital, potential = smaller
    return {'precision': 53, 'z1': z1, 'z2': z2, 'distance': distance, 'electrons': electrons,
            'skipped': 0, 'orbital_x': orbital[0], 'orbital_eta': orbital[1], 'potential_x': potential[0],
            'potential_eta': potential[1], 'more_nodes': 8 if run == 'nodes' else 0,
            'residual': RESIDUAL, 'iterations': ITERATIONS[2]}


def arguments(route, system, run):
    return (route_1 if route == 1 else route_2)(system, run)


def without_solution(values):
    """The arguments of `integrals`: the grid, or the functions of the potential, and the
    exponents."""
    left = {k: v for k, v in values.items() if k not in (
        'electrons', 'skipped', 'radial', 'angular', 'decay', 'orbital_x', 'orbital_eta', 'residual',
        'iterations')}
    return {**left, 'exponent_a': EXPONENTS[0], 'exponent_b': EXPONENTS[1]}


def gauss_orders(values):
    """Orders of route 2 for which all integrals of polynomials are exact, text of GRH-EQ-114. The
    1s functions of `integrals` are no polynomials; only the matrix A counts there."""
    result = []
    for name in ('x', 'eta'):
        orbital, potential = values.get(f'orbital_{name}', 0), values[f'potential_{name}']
        exact = -(-(2*orbital+potential+2)//2)
        result.append(max(potential+1, exact)+values['more_nodes'])
    return result


def ends(values):
    """Ends of the panels of route 1 by the rule of the plan."""
    distance, outer = Fraction(values['distance']), Fraction(values['outer'])
    if distance:
        lengths, k = [Fraction(1, 8)], 1
        while lengths[-1] < outer:
            lengths.append(Fraction(8, 5)**k/8)
            k += 1
    else:
        step = Fraction(1, 8*values['z1'])
        lengths = [step*Fraction(3, 2)**k for k in range(60) if step*Fraction(3, 2)**k < outer]
    lengths[-1] *= Fraction(values['stretch'])
    if values['halved']:
        lengths = [x for a, b in zip([Fraction(0), *lengths], lengths) for x in ((a+b)/2, b)]
    return [Fraction(int(distance > 0))+x for x in (0, *lengths)]


# Programs and records

def parse(text):
    """Fields of a complete output: every name once, and the last line `end`."""
    lines = text.splitlines()
    check(lines and lines[-1] == 'end', 'the output is not complete')
    fields = {}
    for line in lines[:-1]:
        name, *numbers = line.split()
        check(name not in fields and numbers, f'field {name}')
        fields[name] = [number(x) for x in numbers]
    return fields


def started(program, command, values):
    return subprocess.run([program, command, *(f'{k}={v}' for k, v in values.items())],
                          capture_output=True, text=True, check=False)


def run(program, command, values):
    """Output of one run; a failure of the program is a failure of the test."""
    done = started(program, command, values)
    check(done.returncode == 0, f'{command} failed: {done.stderr.strip()}')
    parse(done.stdout)
    return done.stdout


SOLUTION = ('energy', 'nuclear', 'kinetic', 'potential', 'residual', 'one_electron', 'defect',
            'iterations', 'functions', 'metric')


def sizes(fields, values):
    """What the program reports of the arrays that did the work: that is what was asked for."""
    check(one(fields, 'precision') == values['precision'], 'bits of the arithmetic')
    for name, parts in (('orbital_functions', ('radial', 'angular')),
                        ('orbital_functions', ('orbital_x', 'orbital_eta')),
                        ('potential_functions', ('potential_x', 'potential_eta'))):
        # Both numbers: another shape can have the same product.
        if parts[0] in values:
            check(fields.get(name) == [values[x] for x in parts],
                  f'{name.replace("_", " ")} in both coordinates')
    if 'order' in values:
        grid(fields, values)
        return
    check(fields.get('gauss') == gauss_orders(values), 'orders of the Gauss rules')


def one(fields, name):
    check(len(fields.get(name, ())) == 1, f'field {name}')
    return fields[name][0]


def accepted_solution(fields, values):
    """What every solution must fulfil before its energy is used."""
    for name in SOLUTION:
        one(fields, name)
    residual = one(fields, 'residual')
    check(0 <= residual <= Fraction(RESIDUAL), f'residual {shown(residual, 4)}')
    steps = one(fields, 'iterations')
    check(1 <= steps <= values['iterations'] and steps == int(steps), 'number of iterations')
    check(0 < one(fields, 'metric') <= 1, 'eigenvalues of the overlap matrix')
    check(0 <= one(fields, 'defect') <= CONSISTENT, 'orbitals are not orthonormal')
    distance = Fraction(values['distance'])
    nuclear = values['z1']*values['z2']/distance if distance else 0
    check(abs(one(fields, 'nuclear')-nuclear) <= CONSISTENT, 'nuclear repulsion')
    check(abs(one(fields, 'kinetic')+one(fields, 'potential')-one(fields, 'energy')) <= CONSISTENT,
          'the energy is not the sum of its parts')
    check(one(fields, 'kinetic') > 0, 'kinetic energy')
    occupied = values['electrons']//2
    levels = fields.get('levels', [])
    check(len(levels) == occupied+1 and levels == sorted(levels), 'order of the levels')
    check(levels[occupied]-levels[occupied-1] > 2*OCCUPATION, 'no gap above the occupied levels')
    filled = fields.get('occupied', [])
    check(len(filled) == occupied and all(
        abs(x-y) <= OCCUPATION for x, y in zip(filled, levels)),
          'the occupied levels are not the lowest')
    functions = (values['radial']*values['angular'] if 'radial' in values else
                 values['orbital_x']*values['orbital_eta'])
    check(one(fields, 'functions') == functions, 'number of functions')
    check(abs(one(fields, 'commutator')-root(Fraction(2))*residual) <= COMMUTATOR,
          'residual and commutator of the Fock and the density matrix')
    sizes(fields, values)
    if 'radial' in values:
        check(abs(one(fields, 'decay')-Fraction(values['decay'])) <= CONSISTENT, 'decay constant')
    else:
        check(abs(one(fields, 'distance')-distance) <= CONSISTENT, 'distance of the foci')
        check(abs(one(fields, 'energy_fock')-one(fields, 'energy')) <= TWO_FORMS,
              'the energies from the integrals and from the Fock matrix')
    return one(fields, 'energy')


def first_steps(fields, functions):
    """Start and damping of route 2, for every element: the first matrix is h+G, G the field of two
    electrons in the lowest orbital of h; twice the second one less the first is the Fock matrix of
    the orbitals of the first. The program forms G and this Fock matrix once more with the same
    code, so this is a test of the path and not of the field."""
    names = 'one_body', 'field', 'first', 'second', 'fock'
    check(all(len(fields.get(x, ())) == functions**2 for x in names), 'matrices of the first steps')
    one_body, field, first, second, fock = (fields[x] for x in names)
    size = max(abs(x) for name in names for x in fields[name])
    # Binary64 with the unit roundoff u = 2^-53: at most 2 size u in either sum and size u for the
    # printed matrices, the second one twice, in all 6 size u.
    limit = 8*size*Fraction(1, 2**53)
    check(all(abs(z-x-y) <= limit for x, y, z in zip(one_body, field, first)),
          'the first matrix is not that of the plan')
    check(all(abs(2*y-x-z) <= limit for x, y, z in zip(first, second, fock)),
          'the iteration is not damped by one half')
    # Without these differences, another path would pass.
    check(max(map(abs, field)) > size/10**6 and
          max(abs(x-y) for x, y in zip(first, fock)) > size/10**6, 'the first steps show nothing')


def grid(fields, values):
    """The panels and points of route 1 are those of the arguments."""
    expected = ends(values)
    found = fields.get('ends', [])
    check(len(found) == len(expected) and all(
        abs(x-y) <= Fraction(1, 2**48)*(1+abs(x))
        for x, y in zip(found, expected)), 'ends of the panels')
    points = (len(expected)-1)*values['order']*values['nodes']
    check(one(fields, 'points') == points and
          fields.get('orders') == [values['order'], values['nodes'], values['largest']],
          'orders of the grid')


class Records:
    """Outputs of one build. Each carries its arguments and the digest of its program; a record of
    another program or of other arguments is refused, never used. What a record must fulfil is
    tested when it is made and again whenever it is read."""

    def __init__(self, directory, programs):
        self.directory, self.programs = Path(directory), programs

    def digest(self, program):
        check(self.programs[program], f'the program {program} is not given')
        return hashlib.sha256(Path(self.programs[program]).read_bytes()).hexdigest()

    def make(self, name, program, values, output, accepted, repeated=lambda result: None):
        """Runs `output` and keeps what it returns, if it passes `accepted`, the test of every
        reader, and `repeated`, one of this run alone. An old record is removed first."""
        path = self.directory/f'{name}.json'
        path.unlink(missing_ok=True)
        digest = self.digest(program)
        printed = output()
        result = accepted(printed)
        repeated(result)
        self.directory.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile('w', dir=self.directory, delete=False) as file:
            json.dump({'program': digest, 'arguments': values, 'output': printed}, file)
        os.replace(file.name, path)
        return result

    def load(self, name, program, values, accepted):
        path = self.directory/f'{name}.json'
        check(path.is_file(), f'no record {path.name}')
        record = json.loads(path.read_text('utf-8'))
        check(record['program'] == self.digest(program) and record['arguments'] == values,
              f'record {path.name} belongs to another program or other arguments')
        return accepted(record['output'])

    def solution(self, route, system, change):
        """Name, program, arguments and test of one solution."""
        values = arguments(route, system, change)

        def accepted(output):
            fields = parse(output)
            accepted_solution(fields, values)
            return fields
        return f'route{route}-{system.lower()}-{change}', route, values, accepted

    def closed(self, route, system, precision=None):
        """The same for the integrals of 1s functions, by default with the bits of `solve`."""
        values = without_solution(arguments(route, system, 'base'))
        values['precision'] = precision or values['precision']
        return (f'integrals{route}-{system.lower()}-{values["precision"]}', route, values,
                lambda output: accepted_integrals(system, parse(output), values, route))

    def gaussian(self, system):
        """The same for the Gaussian energy, with the input document as arguments."""
        return (f'gaussian-{system.lower()}', 'scf', gaussian_input(system),
                lambda output: gaussian_energy(system, json.loads(output, parse_float=str)))

    def run(self, what, command, **tests):
        name, program, values, accepted = what
        return self.make(name, program, values,
                         lambda: run(self.programs[program], command, values), accepted, **tests)

    def solve(self, route, system, change, **tests):
        fields = self.run(self.solution(route, system, change), 'solve', **tests)
        print(f'  route {route}, {system}, {change}: {shown(one(fields, "energy"), 17)} hartree, '
              f'residual {shown(one(fields, "residual"), 3)}, '
              f'{int(one(fields, "iterations"))} iterations')
        return fields

    def read(self, route, system, change):
        return self.load(*self.solution(route, system, change))

    def energies(self, route, system, changes):
        return {x: one(self.read(route, system, x), 'energy') for x in changes}


# Decisions

def moved(fields):
    """No change of a parameter may leave every number of the solution as it was: then it would not
    have reached the program. The largest l is left out, because the density of the basis has no
    part above twice the degree in eta plus two, and all sizes of the plan are above that."""
    numbers = 'energy', 'kinetic', 'one_electron', 'metric', 'residual'
    for change, values in fields.items():
        if change != 'base' and not change.startswith('largest'):
            check(any(values[x] != fields['base'][x] for x in numbers), f'{change} has no effect')


def largest_change(system, energies):
    """Ten times the largest change of route 1. Every change of the plan must be there."""
    check(set(energies) == set(CHANGES[system]), f'changes of {system} are not complete')
    base = energies['base']
    return 10*max(abs(energies[x]-base) for x in CHANGES[system] if x != 'base')


def uncertainty(system, first, second):
    """Acceptance of E_ref: the energy of route 1 and u_ref."""
    own = largest_change(system, first)
    check(set(second) == set(ROUTE_2_RUNS), f'runs of route 2 of {system} are not complete')
    between = abs(first['base']-second['base'])
    check(between <= ROUTES, f'{system}: the routes differ by {shown(between, 4)}')
    nodes = abs(second['nodes']-second['base'])
    check(nodes <= MORE_NODES, f'{system}: more nodes change route 2 by {shown(nodes, 4)}')
    total = between+abs(second['smaller']-second['base'])+own
    check(total <= UNCERTAINTY, f'{system}: u_ref is {shown(total, 4)}')
    return first['base'], total


def same_levels(system, first, second):
    """The occupied levels of both routes. The next one depends on the basis and is not compared."""
    check(len(first) == len(second), f'{system}: number of levels')
    largest = max(abs(x-y) for x, y in zip(first[:-1], second[:-1]))
    print(f'  {system}: occupied levels, largest difference {shown(largest, 3)}, limit '
          f'{shown(LEVELS, 3)}')
    check(largest <= LEVELS, f'{system}: the occupied levels differ by {shown(largest, 4)}')


def as_recorded(system, energy, doubt=0):
    """Detects changes: E_ref and u_ref are the recorded ones."""
    within(energy, Fraction(RECORDED[system][0]), REPEATED,
           f'{system}: against the recorded energy')
    check(doubt <= Fraction(RECORDED[system][2]), f'{system}: u_ref exceeds the recorded one')


def one_electron_level(system, fields):
    """GPB-EQ-112 by solve_two_centers.py."""
    expected, doubt = expected_level(system)
    check(doubt <= ONE_ELECTRON/1000, 'uncertainty of the expected level')
    within(one(fields, 'one_electron'), expected, ONE_ELECTRON, f'{system}: one electron')


@functools.lru_cache
def expected_level(system):
    charges, distance, _ = SYSTEMS[system]
    # The distance has no meaning for one nucleus.
    return [exact(x) for x in solve_two_centers.energy(distance or ROUTE_2[system][2], *charges)]


def published(system, energy, doubt):
    value, allowed = PUBLISHED[system]
    within(energy, Fraction(value), Fraction(allowed)+doubt,
           f'{system}, against the published number')


def virial(system, kinetic, potential, doubt):
    within(2+potential/kinetic, 0, 2*root(doubt/kinetic), f'{system}, 2+V/T')


def gaussian_row(system, energy, reference, doubt):
    """The row of the plan, with the measured reference and its measured uncertainty."""
    difference = energy-reference
    print(f'  {system}: {shown(energy, 13)} hartree, above the reference by '
          f'{shown(1000*difference, 4)} mEh, limits {shown(-1000*(doubt+GAUSSIAN_BELOW), 4)} '
          f'and {shown(1000*GAUSSIAN_ABOVE, 4)}')
    check(difference >= -doubt-GAUSSIAN_BELOW, f'{system}: the Gaussian energy is too low')
    check(difference <= GAUSSIAN_ABOVE, f'{system}: the Gaussian energy is too high')


# Closed forms

class Closed:
    """Integrals of normalized 1s functions at two centers with the distance r >= 0.

    With Y_a = exp(-ar)/r, whose Fourier transform is 4 pi/(k^2+a^2),

      J(a,b) = int Y_a(1) Y_b(2) = 4 pi (exp(-br)-exp(-ar))/(r (a^2-b^2)),  4 pi/(a+b) for r = 0;

    exp(-ar) = -dY_a/da gives the overlap d_a d_b J, the attraction -d_b J by the first center and
    -d_a J by the second, and -1/2 nabla^2 exp(-br) = (b/r - b^2/2) exp(-br) the kinetic energy. A
    product of two functions at one center in the field of the other is the case with b = 0.

    A density z^3/pi exp(-2zr) has the transform P^2/(k^2+P)^2, P = 4z^2. So (rho|rho') is
    P^2 Q^2 d_P d_Q of the transform of 4 pi/(k^2 (k^2+P)(k^2+Q)), in partial fractions."""

    def __init__(self, distance):
        self.r = mpf(distance)

    def slopes(self, a, b):
        """d_a d_b J, d_a J and d_b J."""
        r = self.r
        if r == 0:
            return 8*mp.pi/(a+b)**3, -4*mp.pi/(a+b)**2, -4*mp.pi/(a+b)**2
        with mp.workdps(5*DIGITS):
            if a == b:  # moved apart; the error is of the size of the step
                a, b = a+mpf(10)**(-DIGITS), b-mpf(10)**(-DIGITS)
            d, ea, eb = a*a-b*b, mp.exp(-a*r), mp.exp(-b*r)
            n = eb-ea
            return [4*mp.pi/r*x for x in (
                2*b*r*ea/d**2+2*a*r*eb/d**2-8*a*b*n/d**3, r*ea/d-2*a*n/d**2, -r*eb/d+2*b*n/d**2)]

    def pair(self, a, b, same):
        """Overlap, kinetic energy, attraction by the center of the first function and by the other
        center."""
        overlap, by_a, by_b = (Closed(0) if same else self).slopes(a, b)
        first, second = -by_b, -by_a  # attraction by the centers of the two functions
        kinetic = b*second-b*b/2*overlap
        other = second
        if same:
            other = -self.slopes(a+b, mpf(0))[1] if self.r else mpf(0)
        norm = mp.sqrt((a*b)**3)/mp.pi
        return [norm*x for x in (overlap, kinetic, first, other)]

    def repulsion(self, a, b, same):
        """(a^2|b^2)."""
        p, q = 4*a*a, 4*b*b
        with mp.workdps(10*DIGITS):
            if p == q and not same:  # moved apart, as above
                q += mpf(10)**(-DIGITS)
            if same:
                def form(x, y):  # the limit r = 0
                    return 1/(mp.sqrt(x*y)*(mp.sqrt(x)+mp.sqrt(y)))
            else:
                def form(x, y):
                    r = self.r
                    return (1/(x*y)-mp.exp(-mp.sqrt(x)*r)/(x*(y-x))
                            - mp.exp(-mp.sqrt(y)*r)/(y*(x-y)))/r
            return (p*q)**2*mp.diff(form, (p, q), (1, 1), h=mpf(10)**(-DIGITS-20))


MATRICES = 'overlap', 'kinetic', 'attraction1', 'attraction2'


@functools.lru_cache
def closed_integrals(distance):
    """Expected fields of `integrals`: matrices with the functions in the order a, b at the first
    and a, b at the second center, and the repulsion of a^2, b^2, a^2-b^2 with b at the second one."""
    closed, two = Closed(distance), mpf(distance) > 0
    a, b = map(mpf, EXPONENTS)
    functions = [(x, k) for k in range(2 if two else 1) for x in (a, b)]
    result = {name: [] for name in MATRICES[:4 if two else 3]}
    for x, k in functions:
        for y, m in functions:
            overlap, kinetic, first, other = closed.pair(x, y, k == m)
            for name, value in zip(result, (overlap, kinetic, *((first, other) if k == 0 else
                                                                (other, first)))):
                result[name].append(value)
    first, second = closed.repulsion(a, a, True), closed.repulsion(b, b, True)
    result['repulsion'] = [first, second, first+second-2*closed.repulsion(a, b, not two)]
    return {name: [exact(x) for x in values] for name, values in result.items()}


def accepted_integrals(system, fields, values, route):
    sizes(fields, values)
    expected = closed_integrals(values['distance'])
    worst = Fraction(0)
    for name in MATRICES:
        found = fields.get(name, [])
        check(len(found) == len(expected.get(name, [])), f'{system}: field {name}')
        for i, (x, y) in enumerate(zip(found, expected.get(name, []))):
            check(abs(x-y) <= ONE_BODY, f'{system}: {name}, element {i}: {shown(x, 15)} in place '
                  f'of {shown(y, 15)}')
            worst = max(worst, abs(x-y))
    print(f'  {system}: overlap, kinetic energy and attraction, largest difference '
          f'{shown(worst, 3)}, limit {shown(ONE_BODY, 3)}')
    # Route 1 forms every repulsion in the two ways that its Fock matrix uses.
    for name in ('repulsion', 'repulsion_potential')[:2 if route == 1 else 1]:
        found = fields.get(name, [])
        check(len(found) == 3, f'field {name}')
        for x, y, label in zip(found, expected['repulsion'], ('a^2', 'b^2', 'a^2-b^2')):
            within(x, y, REPULSION, f'{system}: {name} of {label}')
    if route == 2:  # its orthonormalization, in a metric that is not diagonal
        found, n = fields.get('orthonormal', []), 4
        check(len(found) == n*n and all(abs(x-(i % (n+1) == 0)) <= CONSISTENT
                                        for i, x in enumerate(found)), 'orthonormal columns')


# Groups

class Groups:
    def __init__(self, args):
        self.args = args
        self.records = Records(args.records, {
            1: args.route1, 2: args.route2, 'scf': args.scf})

    def integrals(self, system, route, precision=None):
        self.records.run(self.records.closed(int(route), system, precision and int(precision)),
                         'integrals')

    def refusals(self, system, route='1'):
        """In a small basis, in every build: a solution, and an iteration, a rule or an argument
        that must end with an error and not with a result."""
        route = int(route)
        program, good = self.records.programs[route], arguments(route, system, 'base')
        if route == 1:
            good.update(radial=8, angular=6, order=12, nodes=24, largest=16)
            own = (({'z2': 0}, 'nuclei'), ({'outer': '0.1'}, 'outer end'), ({'radial': 'x'}, ''),
                   ({'decay': '1.5.1'}, ''), ({'decay': None}, 'missing'))
        else:
            good.update(orbital_x=12, orbital_eta=6, potential_x=18, potential_eta=10)
            own = (({'z1': 0}, 'z1'), ({'distance': 0}, 'foci'), ({'orbital_x': 'x'}, ''),
                   ({'orbital_x': 1, 'orbital_eta': 1}, 'too few functions'),
                   ({'distance': '1.4.1'}, ''), ({'potential_eta': None}, 'missing'),
                   ({'residual': 0}, 'residual'))
        solved = parse(run(program, 'solve', good))
        accepted_solution(solved, good)
        if route == 2:
            fields = parse(run(program, 'path', good))
            check(all(fields.get(x) == solved[x] for x in solved), 'another path than of solve')
            first_steps(fields, good['orbital_x']*good['orbital_eta'])
        # The iteration converges with the lowest orbital empty; the residual does not show it.
        excited = {**good, 'skipped': 1}
        fields = parse(run(program, 'solve', excited))
        refused(lambda: accepted_solution(fields, excited), 'an excited state', 'not the lowest')
        for change, message in (
                ({'iterations': 3}, 'after 3 iterations'), ({'electrons': 3}, 'electrons'),
                ({'more': 1}, 'unknown argument'), ({'precision': 24}, 'precision'), *own):
            values = {k: v for k, v in {**good, **change}.items() if v is not None}
            done = started(program, 'solve', values)
            check(done.returncode == 1 and message in done.stderr and
                  'end' not in done.stdout.splitlines(), f'{change} was accepted')

    def solve(self, system, change='base'):
        tests = {'repeated': lambda fields: as_recorded(system, one(fields, 'energy'))}
        self.records.solve(1, system, change, **(tests if change == 'base' else {}))

    def own(self, system):
        return largest_change(system, self.records.energies(1, system, CHANGES[system]))

    def changes(self, system):
        fields = {x: self.records.read(1, system, x) for x in CHANGES[system]}
        energies = {x: one(y, 'energy') for x, y in fields.items()}
        moved(fields)
        for change, energy in energies.items():
            print(f'  {system}, {change}: {shown(energy, 17)}, change '
                  f'{shown(energy-energies["base"], 3)}')
        total = largest_change(system, energies)
        print(f'  {system}: ten times the largest change {shown(total, 4)}')
        check(total <= UNCERTAINTY, f'{system}: the changes alone exceed the limit of u_ref')
        check(total <= Fraction(RECORDED[system][1]),
              f'{system}: the changes exceed the recorded ones')

    def published(self, system):
        # Without route 2 its part of u_ref is missing, which makes the limit narrower.
        published(system, one(self.records.read(1, system, 'base'), 'energy'), self.own(system))

    def virial(self, system):
        check(SYSTEMS[system][1] is None, 'the relation without forces is for one nucleus')
        fields = self.records.read(1, system, 'base')
        virial(system, one(fields, 'kinetic'), one(fields, 'potential'), self.own(system))

    def one_electron(self, system, route='1'):
        one_electron_level(system, self.records.read(int(route), system, 'base'))

    def gaussian(self, system):
        name, program, values, accepted = self.records.gaussian(system)
        self.records.make(
            name, program, values, lambda: gaussian(self.args.scf, values), accepted,
            lambda energy: within(
                energy, Fraction(RECORDED[system][3]), GAUSSIAN_REPEATED,
                f'{system}: Gaussian energy against the recorded one, no row of the plan'))

    def second(self, system, name='base'):
        self.records.solve(2, system, name)

    def checked(self, system):
        """Every check of the plan but the Gaussian row, from the records alone. E_ref, u_ref."""
        for route in (1, 2):
            self.records.load(*self.records.closed(route, system))
            self.one_electron(system, route)
        self.changes(system)
        first = self.records.energies(1, system, CHANGES[system])
        second = self.records.energies(2, system, ROUTE_2_RUNS)
        moved({x: self.records.read(2, system, x) for x in ROUTE_2_RUNS})
        print(f'  {system}: route 2 less route 1 {shown(second["base"]-first["base"], 3)}, its '
              f'change from the smaller sizes {shown(second["base"]-second["smaller"], 3)}, with '
              f'more nodes {shown(second["nodes"]-second["base"], 3)}')
        energy, doubt = uncertainty(system, first, second)
        print(f'  {system}: E_ref {shown(energy, 17)}, u_ref {shown(doubt, 4)} hartree')
        published(system, energy, doubt)
        fields = [self.records.read(route, system, 'base') for route in (1, 2)]
        same_levels(system, *(x['levels'] for x in fields))
        kinetic = [one(x, 'kinetic') for x in fields]
        # No limit: the kinetic energy has a first-order error, unlike the total energy.
        print(f'  {system}: kinetic energy {shown(kinetic[0], 13)}, by route 2 '
              f'{shown(kinetic[1], 13)}, difference {shown(kinetic[1]-kinetic[0], 3)}, '
              'reported')
        if SYSTEMS[system][1] is None:
            for x, t in zip(fields, kinetic):
                virial(system, t, one(x, 'potential'), doubt)
        as_recorded(system, energy, doubt)
        return energy, doubt

    def compare(self, system):
        self.checked(system)
        print(f'  {system}: compared without the Gaussian energy. Nothing is accepted')

    def accept(self, system):
        """The gate of the plan for E_ref and u_ref."""
        value = self.records.load(*self.records.gaussian(system))
        energy, doubt = self.checked(system)
        gaussian_row(system, value, energy, doubt)
        print(f'  {system}: all checks of the plan are met')
        return energy, doubt

    def rules(self, system=None):
        with contextlib.redirect_stdout(io.StringIO()):  # numbers that look like results
            if system:
                with tempfile.TemporaryDirectory() as place:
                    made_up_routes(Path(place), system)
            else:
                rules()
        print('  the whole way on made-up records' if system else
              '  closed forms, arguments, sizes, sums, limits and outputs on made-up numbers')


def gaussian_input(system):
    """An input document of mahoqc-scf with uncontracted shells. No symmetry is imposed on the
    orbitals."""
    atoms, functions = GAUSSIAN[system]
    distance = SYSTEMS[system][1]
    shells = []
    for i, (_, sets) in enumerate(atoms):
        for l, first, ratio, count in sets:
            for k in range(count):
                shells.append({'atom': i, 'angular_momentum': l, 'coefficients': ['1'],
                               'exponents': [str(Decimal(first)*Decimal(ratio)**k)]})
    check(sum(2*x['angular_momentum']+1 for x in shells) == functions, 'number of functions')
    positions = ['0', '0', '0'], ['0', '0', distance]
    return {'schema': {'name': 'mahoqc-input', 'version': 2},
            'system': {'geometry': {'unit': 'bohr', 'atoms': [
                {'element': name, 'position': x} for (name, _), x in zip(atoms, positions)]},
                       'charge': 0, 'multiplicity': 1},
            'basis': {'functions': 'spherical', 'shells': shells},
            'method': {'name': 'rhf'}, 'symmetry': {'enabled': False},
            'numerics': {'scalar_type': 'binary64', 'thresholds': {
                'energy_change': '1e-10', 'orbital_gradient': '1e-7'}}}


def gaussian(program, document):
    """Output of mahoqc-scf."""
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory)/'input.json'
        path.write_text(json.dumps(document), 'utf-8')
        done = subprocess.run([program, path], capture_output=True, text=True, check=False)
    check(done.returncode == 0, f'mahoqc-scf failed: {done.stdout[:400]} {done.stderr[:400]}')
    return done.stdout


def gaussian_energy(system, output):
    """The total energy, if the calculation is the one that was asked for."""
    check(output['status'] == 'success', 'mahoqc-scf did not succeed')
    results = output['results']
    metric = results['orthogonalization']
    check(metric['ao_count'] == metric['retained_count'] == GAUSSIAN[system][1],
          'functions of the Gaussian basis were left out')
    check(results['basis']['function_kinds'] == ['spherical'], 'spherical functions')
    (z1, z2), distance, _ = SYSTEMS[system]
    repulsion = z1*z2/Fraction(distance) if distance else 0
    check(abs(number(results['energy']['nuclear_repulsion']['value'])-repulsion) <= CONSISTENT,
          'nuclear repulsion')
    check(results['energy']['total']['unit'] == 'hartree', 'unit')
    return number(results['energy']['total']['value'])


def refused(action, label, reason=''):
    """The action must fail, and for the reason that is meant."""
    try:
        action()
    except AssertionError as error:
        check(reason in str(error), f'{label} was refused for another reason: {error}')
        return
    raise AssertionError(f'{label} was accepted')


# Tests of the decisions. What follows is written down from the plan and does not come from the
# functions above: arguments and sizes of every run, orders, ends of the panels, sums, limits.

def written(text):
    """NAME=VALUE pairs, as a program receives them."""
    return dict(x.split('=') for x in text.split())


PLAN_1 = {
    'He': 'precision=113 z1=2 z2=0 distance=0 electrons=2 skipped=0 radial=32 angular=1 decay=1.7 '
          'order=24 nodes=1 largest=0 outer=60 stretch=1 halved=0 residual=1e-7 iterations=60',
    'Be': 'precision=113 z1=4 z2=0 distance=0 electrons=4 skipped=0 radial=32 angular=1 decay=2 '
          'order=24 nodes=1 largest=0 outer=60 stretch=1 halved=0 residual=1e-7 iterations=60',
    'H2': 'precision=53 z1=1 z2=1 distance=1.4 electrons=2 skipped=0 radial=20 angular=14 '
          'decay=1.5 order=18 nodes=50 largest=40 outer=3E+1 stretch=1 halved=0 residual=1e-7 '
          'iterations=60',
    'LiH': 'precision=53 z1=3 z2=1 distance=3.015 electrons=4 skipped=0 radial=26 angular=20 '
           'decay=3 order=18 nodes=60 largest=60 outer=15 stretch=1 halved=0 residual=1e-7 '
           'iterations=60',
}
ATOM_CHANGES = {
    'base': '', 'halved': 'halved=1', 'radial-up': 'radial=36', 'radial-down': 'radial=28',
    'order-up': 'order=28', 'order-down': 'order=20', 'outer-up': 'stretch=1.2',
    'outer-down': 'stretch=0.8'}
PLAN_CHANGES = {
    'He': {**ATOM_CHANGES, 'decay-up': 'decay=2.04', 'decay-down': 'decay=1.36',
           'together-up': 'radial=36 decay=2.04 order=28 stretch=1.2 halved=1',
           'together-down': 'radial=36 decay=1.36 order=28 stretch=1.2 halved=1'},
    'Be': {**ATOM_CHANGES, 'decay-up': 'decay=2.4', 'decay-down': 'decay=1.6',
           'together-up': 'radial=36 decay=2.4 order=28 stretch=1.2 halved=1',
           'together-down': 'radial=36 decay=1.6 order=28 stretch=1.2 halved=1'},
    'H2': {'base': '', 'halved': 'halved=1', 'radial-up': 'radial=24', 'radial-down': 'radial=16',
           'angular-up': 'angular=16', 'angular-down': 'angular=12',
           'decay-up': 'decay=1.8 outer=25', 'decay-down': 'decay=1.2 outer=37.5',
           'order-up': 'order=22', 'order-down': 'order=14', 'nodes-up': 'nodes=60',
           'nodes-down': 'nodes=40', 'largest-up': 'largest=50', 'largest-down': 'largest=30',
           'outer-up': 'stretch=1.2', 'outer-down': 'stretch=0.8',
           'together-up': 'radial=24 angular=16 decay=1.8 outer=25 order=22 nodes=60 largest=50 '
                          'stretch=1.2 halved=1',
           'together-down': 'radial=24 angular=16 decay=1.2 outer=37.5 order=22 nodes=60 '
                            'largest=50 stretch=1.2 halved=1'},
    'LiH': {'base': '', 'halved': 'halved=1', 'radial-up': 'radial=30', 'radial-down': 'radial=22',
            'angular-up': 'angular=22', 'angular-down': 'angular=18',
            'decay-up': 'decay=3.6 outer=12.5', 'decay-down': 'decay=2.4 outer=18.75',
            'order-up': 'order=22', 'order-down': 'order=14', 'nodes-up': 'nodes=70',
            'nodes-down': 'nodes=50', 'largest-up': 'largest=70', 'largest-down': 'largest=50',
            'outer-up': 'stretch=1.2', 'outer-down': 'stretch=0.8',
            'together-up': 'radial=30 angular=22 decay=3.6 outer=12.5 order=22 nodes=70 '
                           'largest=70 stretch=1.2 halved=1',
            'together-down': 'radial=30 angular=22 decay=2.4 outer=18.75 order=22 nodes=70 '
                             'largest=70 stretch=1.2 halved=1'},
}
# Start of the first panel, its length, the growth, and the exponent of the last length; the
# exponents that belong to another decay constant.
PLAN_PANELS = {
    'He': (0, Fraction(1, 16), Fraction(3, 2), 16, {}),
    'Be': (0, Fraction(1, 32), Fraction(3, 2), 18, {}),
    'H2': (1, Fraction(1, 8), Fraction(8, 5), 12, {'decay-down': 13, 'together-down': 13}),
    'LiH': (1, Fraction(1, 8), Fraction(8, 5), 11, {'decay-up': 10, 'together-up': 10}),
}
# Route 2: sizes of the plan, smaller sizes, more nodes; for each the orders of the Gauss rules,
# from the degrees in the text of GRH-EQ-114. Last the orders for the integrals of 1s functions.
PLAN_2 = {
    'He': ('precision=53 z1=2 z2=0 distance=0.8 electrons=2 skipped=0 orbital_x=56 orbital_eta=14 '
           'potential_x=82 potential_eta=24 more_nodes=0 residual=1e-7 iterations=100', {
               'base': ('', [98, 27]), 'nodes': ('more_nodes=8', [106, 35]), 'smaller': (
                   'orbital_x=48 orbital_eta=12 potential_x=70 potential_eta=20', [84, 23])},
           [83, 25]),
    'Be': ('precision=53 z1=4 z2=0 distance=2 electrons=4 skipped=0 orbital_x=54 orbital_eta=22 '
           'potential_x=80 potential_eta=36 more_nodes=0 residual=1e-7 iterations=100', {
               'base': ('', [95, 41]), 'nodes': ('more_nodes=8', [103, 49]), 'smaller': (
                   'orbital_x=44 orbital_eta=20 potential_x=64 potential_eta=32', [77, 37])},
           [81, 37]),
    'H2': ('precision=53 z1=1 z2=1 distance=1.4 electrons=2 skipped=0 orbital_x=54 orbital_eta=12 '
           'potential_x=80 potential_eta=22 more_nodes=0 residual=1e-7 iterations=100', {
               'base': ('', [95, 24]), 'nodes': ('more_nodes=8', [103, 32]), 'smaller': (
                   'orbital_x=44 orbital_eta=10 potential_x=64 potential_eta=18', [77, 20])},
           [81, 23]),
    'LiH': ('precision=53 z1=3 z2=1 distance=3.015 electrons=4 skipped=0 orbital_x=50 '
            'orbital_eta=20 potential_x=80 potential_eta=34 more_nodes=0 residual=1e-7 '
            'iterations=100', {
                'base': ('', [91, 38]), 'nodes': ('more_nodes=8', [99, 46]), 'smaller': (
                    'orbital_x=40 orbital_eta=18 potential_x=64 potential_eta=32', [73, 35])},
            [81, 35]),
}
# Shells of the Gaussian sets: nucleus, l, first and second exponent, number.
PLAN_GAUSSIAN = {
    'He': [(0, 0, '0.06', '0.105', 26)],
    'Be': [(0, 0, '0.025', '0.04375', 28)],
    'H2': [(k, *x) for k in (0, 1) for x in (
        (0, '0.04', '0.084', 16), (1, '0.12', '0.264', 6), (2, '0.35', '0.84', 3))],
    'LiH': [(0, 0, '0.02', '0.04', 22), (0, 1, '0.04', '0.088', 8), (0, 2, '0.12', '0.288', 4),
            (1, 0, '0.03', '0.06', 17), (1, 1, '0.08', '0.176', 6), (1, 2, '0.25', '0.6', 3)],
}
NUCLEAR = {'He': '0', 'Be': '0', 'H2': '0.7142857142857142857142857142857142857142857142857142857',
           'LiH': '0.9950248756218905472636815920398009950248756218905472637'}  # 1/1.4, 3/3.015


def plan(route, system, run_):
    """The written arguments of one run, all as text."""
    if route == 1:
        return {**written(PLAN_1[system]), **written(PLAN_CHANGES[system][run_])}
    base, runs, _ = PLAN_2[system]
    return {**written(base), **written(runs[run_][0])}


def plan_integrals(route, system):
    """The same for `integrals`: no electrons, orbitals, iteration."""
    kept = {1: 'precision z1 z2 distance order nodes largest outer stretch halved',
            2: 'precision z1 z2 distance potential_x potential_eta more_nodes'}[route].split()
    values = plan(route, system, 'base')
    return {**{k: values[k] for k in kept}, 'exponent_a': '1', 'exponent_b': '2.7'}


def panels(system, change):
    """Ends of the panels from the written exponents."""
    start, first, growth, last, other = PLAN_PANELS[system]
    lengths = [first*growth**k for k in range(other.get(change, last)+1)]
    values = plan(1, system, change)
    lengths[-1] *= Fraction(values['stretch'])
    if values['halved'] == '1':
        lengths = [lengths[0]/2, lengths[0]] + [
            x for a, b in zip(lengths, lengths[1:]) for x in ((a+b)/2, b)]
    return [start+x for x in (0, *lengths)]


def texts(values):
    return {k: str(v) for k, v in values.items()}


def rules():
    """The closed forms against textbook ones, and every decision on made-up numbers."""
    r, z = mpf('1.4'), mpf('1.3')
    x, tiny = z*r, mpf(10)**(-DIGITS+10)
    closed = Closed(r)
    decay = mp.exp(-x)
    overlap, kinetic, first, second = closed.pair(z, z, False)
    for value, expected in (
            (overlap, decay*(1+x+x*x/3)), (kinetic, z*z*decay*(1+x-x*x/3)/2),
            (first, z*decay*(1+x)), (second, z*decay*(1+x)),
            (closed.pair(z, z, True)[3], (1-decay**2*(1+x))/r),
            (closed.repulsion(z, z, True), 5*z/8),
            (closed.repulsion(z, z, False),
             z*(1/x-decay**2*(1/x+mpf(11)/8+3*x/4+x*x/6)))):
        check(abs(value-expected) < tiny, f'closed form {mp.nstr(value-expected, 5)}')
    whole, part = closed.pair(z, 2*z, False), closed.pair(2*z, z, False)
    check(all(abs(x-y) < tiny for x, y in zip(whole, (part[0], part[1], part[3], part[2]))),
          'closed forms with the functions exchanged')
    made_up_sizes()
    made_up_limits()
    made_up_outputs()


def made_up_sizes():
    """All arguments, orders, panels and Gaussian shells are the written ones."""
    # The rounding up in the orders, which the even sizes of the plan do not show.
    check(gauss_orders({'orbital_x': 5, 'potential_x': 3, 'orbital_eta': 4, 'potential_eta': 5,
                        'more_nodes': 0}) == [8, 8], 'orders for odd numbers of functions')
    for system in SYSTEMS:
        check(set(CHANGES[system]) == set(PLAN_CHANGES[system]) and
              len(CHANGES[system]) == (12 if system in ('He', 'Be') else 18), 'changes')
        check(set(ROUTE_2_RUNS) == set(PLAN_2[system][1]), 'runs of route 2')
        for change in PLAN_CHANGES[system]:
            values = route_1(system, change)
            check(texts(values) == plan(1, system, change), f'{system}, {change}: arguments')
            check(ends(values) == panels(system, change), f'{system}, {change}: ends')
        for run_, (_, orders) in PLAN_2[system][1].items():
            values = route_2(system, run_)
            check(texts(values) == plan(2, system, run_), f'{system}, {run_}: arguments')
            check(gauss_orders(values) == orders, f'{system}, {run_}: orders')
        for route in (1, 2):
            values = without_solution(arguments(route, system, 'base'))
            check(texts(values) == plan_integrals(route, system), f'{system}: integrals')
        check(gauss_orders(values) == PLAN_2[system][2], f'{system}: orders of the integrals')
        document = gaussian_input(system)
        shells = document['basis']['shells']
        for atom, l, one_, two, count in PLAN_GAUSSIAN[system]:
            part, shells = shells[:count], shells[count:]
            exponents = [Fraction(x['exponents'][0]) for x in part]
            check(len(part) == count and all(
                x['atom'] == atom and x['angular_momentum'] == l and x['coefficients'] == ['1'] and
                len(x['exponents']) == 1 for x in part) and
                  exponents[:2] == [Fraction(one_), Fraction(two)] and all(
                      abs(y/x-Fraction(two)/Fraction(one_)) < Fraction(1, 10**20)
                      for x, y in zip(exponents, exponents[1:])), f'{system}: Gaussian shells')
        check(not shells, f'{system}: more Gaussian shells')
        atoms = [(x['element'], x['position']) for x in document['system']['geometry']['atoms']]
        check(atoms == {'He': [('He', ['0', '0', '0'])], 'Be': [('Be', ['0', '0', '0'])],
                        'H2': [('H', ['0', '0', '0']), ('H', ['0', '0', '1.4'])],
                        'LiH': [('Li', ['0', '0', '0']), ('H', ['0', '0', '3.015'])]}[system],
              f'{system}: nuclei of the Gaussian calculation')
        rest = json.dumps([document['system']['geometry']['unit'], document['system']['charge'],
                           document['system']['multiplicity'], document['basis']['functions'],
                           document['method'], document['symmetry'], document['numerics']])
        check(rest == '["bohr", 0, 1, "spherical", {"name": "rhf"}, {"enabled": false}, '
              '{"scalar_type": "binary64", "thresholds": {"energy_change": "1e-10", '
              '"orbital_gradient": "1e-7"}}]', f'{system}: settings of the Gaussian calculation')


LAST = Fraction('1e-15')  # one unit of the last digit of an energy printed from binary64
# Energies as route 2 printed them, no round numbers: a difference of two that is formed in
# binary can lie beyond the limit that the decimal numbers meet.
PRINTED = {'He': '-2.861679995611943', 'Be': '-14.573023168316281', 'H2': '-1.133629571468406',
           'LiH': '-7.987352237233004'}


def at_limit(limit, good, label, reason):
    """`good(x)` must hold for the written limit and fail one last digit outside, both signs."""
    for sign in (1, -1):
        good(sign*Fraction(limit))
        refused(lambda s=sign: good(s*(Fraction(limit)+LAST)), f'{label} beyond {limit}', reason)


def made_up_limits():
    """Sums and limits of the decisions."""
    allowed = {'He': '1e-12', 'Be': '1e-12', 'H2': '1e-9', 'LiH': '5e-7'}
    # The last digits of the printed numbers themselves, without any arithmetic here.
    h2 = {x: number('-1.133629571468406') for x in PLAN_CHANGES['H2']}
    for nodes, good in (('-1.133629571458406', True), ('-1.133629571478406', True),
                        ('-1.133629571458405', False), ('-1.133629571478407', False)):
        def printed(nodes=nodes):
            return uncertainty('H2', h2, {
                'base': number('-1.133629571468406'), 'nodes': number(nodes),
                'smaller': number('-1.133629571468406')})
        if good:
            check(printed() == (number('-1.133629571468406'), 0), 'more nodes, at the limit')
        else:
            refused(printed, 'more nodes, one last digit outside', 'more nodes')
    for system in SYSTEMS:
        base = number(PRINTED[system])
        first = {x: base for x in PLAN_CHANGES[system]}
        second = {x: base for x in ('base', 'smaller', 'nodes')}
        check(uncertainty(system, first, second) == (base, 0), 'no change')
        # All terms at once: 7e-9 + 4e-8 + 10 * 3e-9; the nodes and smaller changes do not count.
        for change in PLAN_CHANGES[system]:
            if change == 'base':
                continue
            for a in (1, -1):
                for b in (1, -1):
                    one_ = {**{x: base+Fraction('2e-9') for x in first}, 'base': base,
                            change: base+a*Fraction('3e-9')}
                    other = base+b*Fraction('7e-9')
                    two = {'base': other, 'smaller': other+a*Fraction('4e-8'),
                           'nodes': other-a*Fraction('6e-12')}
                    check(uncertainty(system, one_, two) == (base, Fraction('7.7e-8')),
                          f'u_ref, {change}')
            at_limit('5e-7', lambda x, c=change: uncertainty(
                system, {**first, c: base+x}, second), f'change {change}', 'u_ref')
            refused(lambda c=change: uncertainty(
                system, {k: v for k, v in first.items() if k != c}, second), f'no {change}',
                    'not complete')
        for name in second:
            refused(lambda n=name: uncertainty(
                system, first, {k: v for k, v in second.items() if k != n}), f'no run {name}',
                    'not complete')
        at_limit('1e-8', lambda x: uncertainty(system, first, {n: base+x for n in second}),
                 'difference of the routes', 'the routes differ')
        at_limit('1e-11', lambda x: uncertainty(system, first, {**second, 'nodes': base+x}),
                 'more nodes', 'more nodes')
        at_limit('5e-6', lambda x: uncertainty(system, first, {**second, 'smaller': base+x}),
                 'smaller sizes', 'u_ref')
        # Each part is below the limit, their sum is not: 1e-9 + 4.5e-6 + 4.99e-7 = 5e-6.
        for by, good in ((0, True), (LAST, False)):
            def together(by=by):
                return uncertainty(system, {**first, 'halved': base+Fraction('4.99e-8')}, {
                    'base': base+Fraction('1e-9'), 'smaller': base+Fraction('4.501e-6')+by,
                    'nodes': base+Fraction('1e-9')})
            if good:
                check(together()[1] == Fraction('5e-6'), 'sum of the parts')
            else:
                refused(together, 'sum of the parts', 'u_ref')
        value = number({'He': '-2.86167999561224', 'Be': '-14.57302316831640',
                        'H2': '-1.1336295715', 'LiH': '-7.9873524'}[system])
        for doubt in ('0', '1.225000512e-7'):
            at_limit(Fraction(allowed[system])+Fraction(doubt), lambda x, d=doubt: published(
                system, value+x, Fraction(d)), 'published number', 'published')
        # Kinetic energy 4, doubt 1e-6: at most 2 sqrt(1e-6/4) = 1e-3 for 2+V/T, with a root of
        # 60 digits.
        for sign in (1, -1):
            virial(system, Fraction(4), -8+sign*(Fraction('4e-3')-LAST), Fraction('1e-6'))
            refused(lambda s=sign: virial(system, Fraction(4), -8+s*(Fraction('4e-3')+LAST),
                                          Fraction('1e-6')), 'virial relation', '2+V/T')
        # At most 1e-8 and the doubt below, at most 2e-5 above.
        for doubt, below in (('0', '1e-8'), ('3e-9', '1.3e-8')):
            def row(by, doubt=doubt):
                gaussian_row(system, base+by, base, Fraction(doubt))
            row(-Fraction(below))
            row(Fraction('2e-5'))
            refused(lambda b=below, r=row: r(-Fraction(b)-LAST), 'Gaussian energy', 'too low')
            refused(lambda r=row: r(Fraction('2e-5')+LAST), 'Gaussian energy', 'too high')
        for k in range(2):
            at_limit('1e-6', lambda x, j=k: same_levels(
                system, [base, base, 1], [base+x*(i == j) for i in range(2)]+[2]), 'levels',
                     'levels differ')
        energy, _, cap, _ = map(number, RECORDED[system])
        at_limit('1e-11', lambda x: as_recorded(system, energy+x), 'recorded E_ref',
                 'recorded energy')
        as_recorded(system, energy, cap)
        refused(lambda: as_recorded(system, energy, cap+Fraction(1, 10**30)), 'recorded u_ref',
                'u_ref')
        level = {'He': '-2', 'Be': '-8'}.get(system)
        if level:
            for by in ('0.999999e-9', '-0.999999e-9'):
                one_electron_level(system, {'one_electron': [Fraction(level)+Fraction(by)]})
    made_up_steps()


def made_up_steps():
    """Start and damping of route 2 on 2 by 2 matrices, every element."""
    names = 'one_body', 'field', 'first', 'second', 'fock'
    good = dict(zip(names, ([number(x) for x in row.split()] for row in (
        '-8 0.5 0.5 -1', '1.3 0.1 0.1 0.7', '-6.7 0.6 0.6 -0.3', '-6.6 0.65 0.65 -0.4',
        '-6.5 0.7 0.7 -0.5'))))
    first_steps(good, 2)
    for name in names:
        refused(lambda n=name: first_steps({k: v for k, v in good.items() if k != n}, 2),
                f'no {name}', 'matrices')
        refused(lambda n=name: first_steps({**good, n: good[n][:-1]}, 2), f'{name}, size',
                'matrices')
        for i in range(4):
            for sign in (1, -1):  # 8 units 2^-53 of the largest element 8 are 7.1e-15
                first_steps(changed(good, name, sign*Fraction('3.5e-15'), i), 2)
                refused(lambda n=name, k=i, x=sign*Fraction('7.2e-15'): first_steps(
                    changed(good, n, x, k), 2), f'{name}, element {i}',
                        'first matrix' if name in names[:3] else 'damped')
    zero = [Fraction(0)]*4
    refused(lambda: first_steps({**good, 'first': good['one_body']}, 2), 'the bare start',
            'first matrix')
    refused(lambda: first_steps({**good, 'second': good['fock']}, 2), 'no damping', 'damped')
    refused(lambda: first_steps({**good, 'field': zero, 'first': good['one_body'], 'second': [
        (x+y)/2 for x, y in zip(good['one_body'], good['fock'])]}, 2), 'no field', 'show nothing')
    refused(lambda: first_steps({**good, 'second': good['first'], 'fock': good['first']}, 2),
            'no step', 'show nothing')


def as_exact(numbers):
    return [x if isinstance(x, Fraction) else number(x) for x in numbers]


def made_up(route, system, run_, energy=Fraction('-3.133629571468406'), kinetic=Fraction('3.1')):
    """A good output for the written arguments of one run, in the declared interface."""
    values = plan(route, system, run_)
    occupied = int(values['electrons'])//2
    size = {k: int(v) for k, v in values.items() if v.isdecimal()}
    fields = {'precision': [size['precision']], 'iterations': [9], 'residual': ['9e-8'],
              'energy': [energy], 'nuclear': [NUCLEAR[system]], 'kinetic': [kinetic],
              'potential': [energy-kinetic], 'levels': [-2, 0] if occupied == 1 else [-2, -1, 0],
              'occupied': [-2] if occupied == 1 else [-2, -1], 'one_electron': [-2],
              'defect': ['1e-15'], 'metric': ['0.5'],
              'commutator': ['1.2727922061357855e-7']}  # sqrt(2) times the residual
    if route == 1:
        limits = panels(system, run_)
        fields |= {'functions': [size['radial']*size['angular']],
                   'orbital_functions': [size['radial'], size['angular']], 'ends': limits,
                   'points': [(len(limits)-1)*size['order']*size['nodes']],
                   'orders': [size['order'], size['nodes'], size['largest']],
                   'decay': [values['decay']]}
    else:
        fields |= {'functions': [size['orbital_x']*size['orbital_eta']],
                   'orbital_functions': [size['orbital_x'], size['orbital_eta']],
                   'potential_functions': [size['potential_x'], size['potential_eta']],
                   'gauss': PLAN_2[system][1][run_][1], 'energy_fock': [energy],
                   'distance': [values['distance']]}
    return {name: as_exact(numbers) for name, numbers in fields.items()}


def made_up_integrals(route, system):
    """The closed forms, which `rules` tests before, with the sizes of the plan."""
    values = plan_integrals(route, system)
    fields = {**closed_integrals({'0': 0}.get(values['distance'], values['distance'])),
              'precision': [Fraction(values['precision'])]}
    if route == 1:
        base = made_up(1, system, 'base')
        fields |= {'repulsion_potential': fields['repulsion'],
                   **{x: base[x] for x in ('ends', 'points', 'orders')}}
    else:
        fields |= {'gauss': [Fraction(x) for x in PLAN_2[system][2]],
                   'potential_functions': as_exact(
                       [values['potential_x'], values['potential_eta']]),
                   'orthonormal': [Fraction(i % 5 == 0) for i in range(16)]}
    return fields


def changed(fields, name, by, i=0):
    """One number of a field larger by a value."""
    return {**fields, name: [x+(by if i == j else 0) for j, x in enumerate(fields[name])]}


def made_up_outputs():
    """Every field that is missing or wrong makes an output unusable, and every limit counts."""
    for system in SYSTEMS:
        for route, runs in ((1, ('base', 'together-up')), (2, ('base', 'smaller', 'nodes'))):
            for run_ in runs:
                values, good = arguments(route, system, run_), made_up(route, system, run_)

                def tried(fields, values=values):
                    return accepted_solution(fields, values)
                check(tried(good) == Fraction('-3.133629571468406'), 'made-up output')
                for name in good:
                    refused(lambda n=name: tried({k: v for k, v in good.items() if k != n}),
                            f'no field {name}')
                    refused(lambda n=name: tried({**good, n: [*good[n], Fraction(1)]}),
                            f'one more number in {name}')
                    if len(good[name]) > 1:
                        refused(lambda n=name: tried({**good, n: good[n][:-1]}),
                                f'one number less in {name}')
                whole = 'precision', 'functions', 'orbital_functions', *(
                    ('points', 'orders') if route == 1 else ('potential_functions', 'gauss'))
                for name in whole:
                    for i in range(len(good[name])):
                        for by in (1, -1):
                            refused(lambda n=name, k=i, b=by: tried(changed(good, n, b, k)),
                                    f'{name}, another size')
                    # The same product and sum, then the same product alone, which a number of
                    # functions or points does not show.
                    if len(good[name]) > 1:
                        refused(lambda n=name: tried({**good, n: good[n][::-1]}),
                                f'{name}, exchanged', 'coordinates' if 'functions' in name else
                                'orders')
                        x, y, *more = good[name]
                        refused(lambda n=name, z=(x/2, 2*y, *more): tried({**good, n: [*z]}),
                                f'{name}, another shape', 'coordinates' if 'functions' in name else
                                'orders')
                for name, wrong, reason in (
                        ('residual', '1.000001e-7', 'residual'), ('residual', '-1e-9', 'residual'),
                        ('iterations', '101', 'iterations'), ('iterations', '0', 'iterations'),
                        ('iterations', '2.5', 'iterations'), ('metric', '0', 'eigenvalues'),
                        ('metric', '-1', 'eigenvalues'), ('metric', '1.000001', 'eigenvalues'),
                        ('kinetic', '-1', ''), ('defect', '-1e-13', 'orthonormal'),
                        ('defect', '1.000001e-12', 'orthonormal')):
                    refused(lambda n=name, w=wrong: tried({**good, n: [Fraction(w)]}),
                            f'{name} {wrong}', reason)
                tried({**good, 'defect': [Fraction('1e-12')], 'metric': [Fraction(1)],
                       'iterations': [Fraction(60 if route == 1 else 100)]})
                refused(lambda: tried({**good, 'kinetic': [0], 'potential': good['energy']}),
                        'no kinetic energy', 'kinetic')
                tried({**good, 'residual': [Fraction('1e-7')],
                       'commutator': [Fraction('1.41421356237e-7')]})
                for name, limit, reason in (
                        ('nuclear', '1e-12', 'nuclear'), ('commutator', '1e-10', 'commutator')):
                    for sign in (1, -1):  # neither expected value is a decimal number
                        tried(changed(good, name, sign*Fraction(limit)*Fraction('0.9999')))
                        refused(lambda n=name, x=sign*Fraction(limit)*Fraction('1.0001'): tried(
                            changed(good, n, x)), f'{name} beyond {limit}', reason)
                for name, limit, reason in (
                        ('potential', '1e-12', 'sum of its parts'),
                        *((('decay', '1e-12', 'decay'),) if route == 1 else
                          (('distance', '1e-12', 'foci'),
                           ('energy_fock', '1e-11', 'Fock matrix')))):
                    at_limit(limit, lambda x, n=name: tried(changed(good, n, x)), name, reason)
                # Levels: the occupied ones are the lowest within 1e-7, with a gap above them.
                levels, n = good['levels'], len(good['occupied'])
                for i in range(n):
                    at_limit('1e-7', lambda x, k=i: tried(changed(good, 'occupied', x, k)),
                             'occupied level', 'not the lowest')
                refused(lambda: tried({**good, 'occupied': levels[1:]}),
                        'higher orbitals occupied', 'not the lowest')
                refused(lambda: tried({**good, 'levels': levels[::-1]}), 'levels', 'order')
                near = [*levels[:-1], levels[-2]+Fraction('2e-7')]
                refused(lambda: tried({**good, 'levels': near}), 'no gap', 'no gap')
                tried({**good, 'levels': [*levels[:-1], levels[-2]+Fraction('2e-7')+LAST]})
                if n == 2:
                    refused(lambda: tried({**good, 'occupied': [Fraction(-1), Fraction(-2)]}),
                            'occupied levels exchanged', 'not the lowest')
                    refused(lambda: tried({**good, 'occupied': [Fraction(-2), Fraction(0)]}),
                            'one orbital too high', 'not the lowest')
                if route == 1:
                    refused(lambda: tried({**good, 'ends': good['ends'][:-1]}), 'a panel less',
                            'ends')
                    refused(lambda: tried(changed(good, 'ends', Fraction('1e-9'), 3)),
                            'another end', 'ends')
        # Every integral at its limit, and every field that is missing.
        for route in (1, 2):
            values = without_solution(arguments(route, system, 'base'))
            good = made_up_integrals(route, system)

            def tried(fields, values=values, route=route):
                return accepted_integrals(system, fields, values, route)
            tried(good)
            for name, numbers in good.items():
                refused(lambda n=name: tried({k: v for k, v in good.items() if k != n}),
                        f'no {name}')
                limit = {'repulsion': '1e-10', 'repulsion_potential': '1e-10',
                         'orthonormal': '1e-12'}.get(name, '1e-11')
                for i in range(len(numbers)):
                    if name not in (*MATRICES, 'repulsion', 'repulsion_potential', 'orthonormal'):
                        refused(lambda n=name, k=i: tried(changed(good, n, 1, k)), f'{name}, size')
                        continue
                    for sign in (1, -1):
                        tried(changed(good, name, sign*Fraction(limit)*Fraction('0.9999'), i))
                        outside = sign*Fraction(limit)*Fraction('1.0001')
                        refused(lambda n=name, k=i, x=outside: tried(changed(good, n, x, k)),
                                f'{name}, element {i}')
    check(parse('a 1 2\nend\n') == {'a': [1, 2]}, 'output')
    for text_ in ('', 'a 1\n', 'a 1\na 2\nend\n', 'a\nend\n', 'a nan\nend\n', 'a inf\nend\n'):
        refused(lambda t=text_: parse(t), f'output {text_!r}')
    base = {'energy': [-1], 'kinetic': [1], 'one_electron': [-2], 'metric': [1], 'residual': [0]}
    moved({'base': base, 'largest-up': base, 'halved': {**base, 'residual': [1]}})
    refused(lambda: moved({'base': base, 'halved': dict(base)}), 'a change without effect',
            'no effect')
    for system in SYSTEMS:
        output = json.loads(made_up_gaussian(system, Fraction(-1)), parse_float=str)
        check(gaussian_energy(system, output) == -1, 'output of mahoqc-scf')
        for path, wrong in ((('status',), 'error'),
                            (('results', 'orthogonalization', 'retained_count'), 5),
                            (('results', 'orthogonalization', 'ao_count'), 5),
                            (('results', 'basis', 'function_kinds'), ['cartesian']),
                            (('results', 'energy', 'total', 'unit'), 'eV'),
                            (('results', 'energy', 'nuclear_repulsion', 'value'), '0.7'),
                            (('results', 'energy', 'total', 'value'), 'nan')):
            bad = json.loads(json.dumps(output, default=str))
            place = bad
            for key in path[:-1]:
                place = place[key]
            place[path[-1]] = wrong
            refused(lambda b=bad: gaussian_energy(system, b), f'{path[-1]} {wrong}')


def made_up_gaussian(system, energy):
    """What is read of the output of mahoqc-scf."""
    count = {'He': 26, 'Be': 28, 'H2': 98, 'LiH': 116}[system]
    return json.dumps({'status': 'success', 'results': {
        'orthogonalization': {'ao_count': count, 'retained_count': count},
        'basis': {'function_kinds': ['spherical']},
        'energy': {'total': {'value': shown(energy, 40), 'unit': 'hartree'},
                   'nuclear_repulsion': {'value': NUCLEAR[system]}}}})


PROGRAM = """#!{python}
import json, sys
values = dict(x.split('=') for x in sys.argv[2:])
known = json.load(open({table!r}))
for command, expected, output in known:
    if command == sys.argv[1] and expected == values:
        print(output)
        sys.exit({status})
    if command == 'mahoqc-scf':
        print(output)
        sys.exit({status})
sys.exit('unknown arguments')
"""


def program(path, outputs, status=0):
    """A program that knows the outputs for some commands and arguments and fails otherwise."""
    table = path.with_suffix('.json')
    table.write_text(json.dumps(outputs), 'utf-8')
    path.write_text(PROGRAM.format(python=sys.executable, table=str(table), status=status),
                    'utf-8')
    path.chmod(0o755)
    return str(path)


def text(fields):
    return '\n'.join([*(f'{name} {" ".join(shown(x, 40) for x in values)}'
                        for name, values in fields.items()), 'end'])


# For the whole way: route 2 less route 1, smaller sizes less base of route 2, largest change of
# route 1 and what u_ref must become, all terms different from zero.
MADE_UP = {'He': ('3e-12', '-4e-12', '5e-13', '1.2e-11'),
           'Be': ('-3e-9', '4e-9', '1e-8', '1.07e-7'),
           'H2': ('7e-13', '-8e-13', '-6e-14', '2.1e-12'),
           'LiH': ('4e-10', '5e-10', '-3e-10', '3.9e-9')}


def made_up_routes(place, system):
    """The whole way, from programs with made-up outputs over the records to the acceptance; then
    every single fault in the records, which `accept` must refuse for its own reason."""
    charges, distance, _ = SYSTEMS[system]
    between, less, change, total = map(Fraction, MADE_UP[system])
    energy = Fraction({'He': '-2.8616799956122', 'Be': '-14.5730231678030',
                       'H2': '-1.1336295714684', 'LiH': '-7.9873522372211'}[system])
    level = exact(solve_two_centers.energy(distance or 1, *charges)[0])
    changes = PLAN_CHANGES[system]

    def output(route, run_):
        x = energy
        if route == 1 and run_ != 'base':
            x += change if run_ == 'together-down' else -change/3
        if route == 2:
            x += between+{'base': 0, 'smaller': less, 'nodes': Fraction('9e-12')}[run_]
        t = -energy  # 2+V/T is nearly 0
        return text({**made_up(route, system, run_, x, t), 'one_electron': [level]})

    outputs = {k: [('solve', plan(k, system, x), output(k, x)) for x in runs]+[
        ('integrals', plan_integrals(k, system), text(made_up_integrals(k, system)))]
               for k, runs in ((1, changes), (2, ('base', 'smaller', 'nodes')))}
    recorded = Fraction({'He': '-2.861679958030', 'Be': '-14.573022140646', 'H2': '-1.133624816488',
                    'LiH': '-7.987344686657'}[system])

    def groups(name, status=0, scf=recorded, replaced=None):
        table = replaced or outputs
        return Groups(argparse.Namespace(
            route1=program(place/f'{system}-{name}-1', table[1]),
            route2=program(place/f'{system}-{name}-2', table[2], status),
            scf=program(place/f'{system}-{name}-scf', [
                ('mahoqc-scf', {}, made_up_gaussian(system, scf))]),
            records=str(place/f'records-{system}')))

    good = groups('good')
    refused(lambda: good.accept(system), 'no records', 'no record')
    for route in (1, 2):
        good.integrals(system, route)
    for name in changes:
        good.solve(system, name)
    for name in ('base', 'smaller', 'nodes'):
        good.second(system, name)
    good.gaussian(system)
    found = good.accept(system)
    check(found == (energy, total), f'{system}: E_ref and u_ref of made-up records')
    good.compare(system)
    good.changes(system)
    if system != 'Be':  # there the published number needs the full u_ref
        good.published(system)
    for route in (1, 2):
        good.one_electron(system, route)
    if distance:
        refused(lambda: good.virial(system), 'the relation of one nucleus for two', 'one nucleus')
    else:
        good.virial(system)
    # Changes of a recorded number, each at its limit.
    # A producer whose own test fails leaves no record, so that nothing can be accepted.
    def no_record(name):
        check(not Path(good.args.records, f'{name}.json').exists(), f'{name}: a record stayed')
        refused(lambda: good.accept(system), f'no {name}', f'no record {name}')

    for by, wrong in ((Fraction('1e-9'), False), (Fraction('1e-9')+LAST, True)):
        for sign in (1, -1):
            other = groups('gaussian', scf=recorded+sign*by)
            if wrong:
                refused(lambda o=other: o.gaussian(system), 'another Gaussian energy', 'recorded')
                no_record(f'gaussian-{system.lower()}')
            else:
                other.gaussian(system)
    good.gaussian(system)
    for sign in (1, -1):
        for by, wrong in ((Fraction('1e-11'), False), (Fraction('1e-11')+LAST, True)):
            shifted = groups('shifted', replaced={**outputs, 1: [('solve', plan(
                1, system, 'base'), text(made_up(1, system, 'base', energy+sign*by)))]})
            if wrong:
                refused(lambda o=shifted: o.solve(system), 'another energy', 'recorded')
                no_record(f'route1-{system.lower()}-base')
            else:
                shifted.solve(system)
    good.solve(system)
    wrong_integral = groups('integral', replaced={k: [('integrals', plan_integrals(k, system), text(
        changed(made_up_integrals(k, system), 'kinetic', Fraction('1.001e-11'))))] for k in (1, 2)})
    for route in (1, 2):
        refused(lambda r=route: wrong_integral.integrals(system, r), 'a wrong integral', 'kinetic')
        no_record(f'integrals{route}-{system.lower()}-{113 if route == 1 and not distance else 53}')
        good.integrals(system, route)
    good.accept(system)
    refused(lambda: groups('other').accept(system), 'records of other programs', 'another program')
    made_up_faults(place, system, good, energy, total)
    # A run that fails leaves no record behind, not even an old one.
    path = Path(good.args.records)/f'route2-{system.lower()}-base.json'
    check(path.exists(), 'record')
    refused(lambda: groups('failing', 1).second(system), 'a program that fails', 'failed')
    check(not path.exists(), 'an old record stayed')


def made_up_faults(place, system, good, energy, total):
    """One fault at a time in good records. The names of the records are written here again."""
    small, bits = system.lower(), 113 if system in ('He', 'Be') else 53
    runs = {1: [f'route1-{small}-{x}' for x in PLAN_CHANGES[system]],
            2: [f'route2-{small}-{x}' for x in ('base', 'smaller', 'nodes')]}
    closed = {1: f'integrals1-{small}-{bits}', 2: f'integrals2-{small}-53'}
    gaussian_ = f'gaussian-{small}'
    names = [*runs[1], *runs[2], *closed.values(), gaussian_]
    records = Path(good.args.records)
    check(sorted(x.stem for x in records.iterdir()) == sorted(names), 'names of the records')
    original = {x: json.loads((records/f'{x}.json').read_text('utf-8')) for x in names}

    def accept(replaced):
        with tempfile.TemporaryDirectory(dir=place) as other:
            for name in names:
                record = replaced.get(name, original[name])
                if record is not None:
                    Path(other, f'{name}.json').write_text(json.dumps(record), 'utf-8')
            return Groups(argparse.Namespace(**{**vars(good.args), 'records': other})).accept(system)

    def edited(which, change):
        return {x: {**original[x], 'output': text(change(parse(original[x]['output'])))}
                for x in which}

    def fault(label, reason, replaced):
        refused(lambda: accept(replaced), f'{system}: {label}', reason)

    def shifted(by, kinetic=0):
        def change(x):
            x = changed(changed(changed(x, 'energy', by), 'kinetic', kinetic), 'potential',
                        by-kinetic)
            return changed(x, 'energy_fock', by) if 'energy_fock' in x else x
        return change

    accept({})
    for name in names:
        fault(f'no {name}', f'no record {name}', {name: None})
        fault(f'{name} of another program', 'another program', {
            name: {**original[name], 'program': 'x'}})
        fault(f'{name} of other arguments', 'other arguments', {
            name: {**original[name], 'arguments': {}}})
    for route in (1, 2):
        base = runs[route][0]
        for sign in (1, -1):
            accept(edited([base], lambda x: changed(x, 'one_electron', sign*Fraction('0.999e-9'))))
            fault('level of one electron', 'one electron', edited([base], lambda x: changed(
                x, 'one_electron', sign*Fraction('1.001e-9'))))
            accept(edited([closed[route]], lambda x: changed(
                x, 'kinetic', sign*Fraction('0.999e-11'))))
            fault('integral', 'kinetic, element 0', edited([closed[route]], lambda x: changed(
                x, 'kinetic', sign*Fraction('1.001e-11'))))
            fault('repulsion', 'repulsion of a^2-b^2', edited([closed[route]], lambda x: changed(
                x, 'repulsion', sign*Fraction('1.001e-10'), 2)))
        fault('higher orbitals occupied', 'not the lowest', edited([base], lambda x: {
            **x, 'occupied': x['levels'][1:]}))
        if system in ('He', 'Be'):
            fault('virial relation', '2+V/T', edited([base], shifted(0, Fraction('0.1'))))
    fault('other sizes of the potential', 'potential functions', edited(
        runs[2][:1], lambda x: changed(x, 'potential_functions', -1, 1)))
    for name in (f'route1-{small}-radial-up', *runs[2]):  # the number of functions stays
        fault('orbitals of another shape', 'orbital functions', edited([name], lambda x: {
            **x, 'orbital_functions': [x['orbital_functions'][0]/2, 2*x['orbital_functions'][1]]}))
    for name in runs[2]:
        fault('other foci', 'distance of the foci', edited(
            [name], lambda x: changed(x, 'distance', Fraction('0.2'))))
    fault('a change without effect', 'no effect', edited(
        [f'route1-{small}-order-up'], lambda x: {**x, **{k: parse(original[runs[1][0]]['output'])[k]
         for k in ('energy', 'kinetic', 'potential')}}))
    fault('a run of route 2 without effect', 'no effect', edited(
        runs[2][2:], lambda x: {**x, **{k: parse(original[runs[2][0]]['output'])[k]
         for k in ('energy', 'energy_fock', 'kinetic', 'potential')}}))
    for sign in (1, -1):
        for route in (1, 2):
            fault(f'route {route} alone moved', 'the routes differ', edited(
                runs[route], shifted(sign*Fraction('1.4e-8'))))
        fault('more nodes', 'more nodes', edited(runs[2][2:], shifted(sign*Fraction('2.1e-11'))))
        fault('smaller sizes', 'u_ref', edited(runs[2][1:2], shifted(sign*Fraction('6e-6'))))
        fault('change of route 1', 'the changes', edited(
            runs[1][1:2], shifted(sign*Fraction('2e-8'))))
        fault('both routes moved', 'published', edited(
            [*runs[1], *runs[2]], shifted(sign*Fraction('1e-5'))))
    fault('recorded energy', 'published' if system == 'He' else 'recorded energy', edited(
        [*runs[1], *runs[2]], shifted(Fraction('5e-11'))))
    for by, wrong in ((Fraction('0.999999e-6'), False), (Fraction('1.000001e-6'), True)):
        replaced = edited(runs[2][:1], lambda x, b=by: changed(changed(
            x, 'levels', b), 'occupied', b))
        if wrong:
            fault('levels of the routes', 'levels differ', replaced)
        else:
            accept(replaced)
    # The Gaussian row with the measured u_ref, just inside and outside on both sides.
    for by, reason in ((-(total+Fraction('1e-8')), 'too low'), (Fraction('2e-5'), 'too high')):
        for factor, wrong in (('0.999999', False), ('1.000001', True)):
            replaced = {gaussian_: {**original[gaussian_], 'output': made_up_gaussian(
                system, energy+by*Fraction(factor))}}
            if wrong:
                fault('Gaussian energy', reason, replaced)
            else:
                accept(replaced)


def main():
    names = {'integrals': 'integrals', 'solve': 'solve', 'changes': 'changes',
             'published': 'published', 'virial': 'virial', 'one-electron': 'one_electron',
             'gaussian': 'gaussian', 'refusals': 'refusals', 'second': 'second',
             'accept': 'accept', 'compare': 'compare', 'rules': 'rules'}
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('--route1', help='program of route 1')
    parser.add_argument('--route2', help='program of route 2')
    parser.add_argument('--scf', help='mahoqc-scf')
    parser.add_argument('--records', default='.', help='directory for the solutions')
    parser.add_argument('group', metavar='GROUP[:SYSTEM[:ARGUMENT...]]', help=', '.join(names))
    args = parser.parse_args()
    name, *rest = args.group.split(':')
    check(name in names and (not rest or rest[0] in SYSTEMS), f'unknown group {args.group}')
    getattr(Groups(args), names[name])(*rest)
    used = resource.getrusage(resource.RUSAGE_CHILDREN)
    print(f'{args.group} passed; programs {used.ru_utime+used.ru_stime:.1f} s, '
          f'{used.ru_maxrss/2**20:.2f} GiB')
    return 0


if __name__ == '__main__':
    sys.exit(main())
