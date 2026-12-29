#!/usr/bin/env python3
"""mahoqc-gausslet-scf as a process (docs/verification/gausslet-executable.md, "Tests").

  direct CASE...  results and files equal those of direct calls of the modules in every bit; for
                  the small sets the independent reader tools/symbolic/read_gausslet.py verifies the
                  energy, the Fock matrix, the residual and dense matrices from the files alone
  keys            defaults in the echo, limits, unknown, missing and wrong keys
  ranges          the limits that depend on the scalar type, from both sides
  errors          every row of the table of errors, and the warnings
  early           refusals by size come before any large allocation and at once
  distances       nuclei beyond the sites of the box: distance and warning
  replay          the echoed input gives the same document and files; units of the geometry
  failures        a run that fails leaves no new file and no changed one
  harness         the checks of the regression harness accept outputs and refuse changed ones
  texts           made-up results, in the program test_gausslet_scf_output

Refusals are fast. An input that must be accepted gets an output directory that does not exist, which
is refused after all keys and sizes and before any integral.
"""
import argparse
import copy
import json
import math
import os
import resource
import signal
import subprocess
import sys
import tempfile
import time
from decimal import Decimal, getcontext
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT/'tools/symbolic'))
sys.path.insert(0, str(ROOT/'tools'))
import read_gausslet  # noqa: E402
from mahoqc_regression import exact, gausslet_checks, jsontext  # noqa: E402
from mahoqc_regression.documents import DocumentError, first_difference  # noqa: E402
from mahoqc_regression.tree import Case, expected_echo, run_case  # noqa: E402

TYPES = {24: 'binary32', 53: 'binary64', 113: 'binary128', 256: 'mpfr'}
FINE = {'tolerance': '1e-3', 'range': 40, 'last_node': 200}
FEW = {'tolerance': 0.5, 'range': 12, 'last_node': 100}
FIVE = {'sites': [[-2, 2]]*3}
getcontext().prec = 120  # more than any type needs


def check(good, message):
    if not good:
        raise SystemExit(f'test_gausslet_scf: {message}')


def document(bits, nuclei, start, box, sum_of, charge=0, **more):
    """An input. `more` has further members of `gausslet`."""
    return {
        'schema': {'name': 'mahoqc-input', 'version': 2},
        'system': {'geometry': {'unit': 'bohr', 'atoms': [
            {'element': e, 'position': [0, 0, z]} for e, z in nuclei]},
            'charge': charge, 'multiplicity': 1},
        'method': {'name': 'rhf'},
        'gausslet': {'line': 'w652-1', 'strength': '0.6', 'core_factor': 1, 'spacing': 10, 'box': box,
                     'on_sites': 'both', 'integral_bits': 12 if bits == 24 else 20,
                     'coulomb_sum': sum_of,
                     'start': [{'atom': a, 'exponent': x} for a, x in start]} | more,
        'numerics': {'scalar_type': TYPES[bits]}}


def case(bits, name):
    """The requests of test_output.cpp, as inputs."""
    helium = [('He', 0)], [(0, 2), (0, 1)]
    if name == 'S1':
        return document(bits, *helium, {'margin': 4}, FINE)
    if name == 'S2':
        return document(bits, [('H', 0), ('H', '1.4')], [(0, 1.2), (1, 1.2), (0, 0.8), (1, 0.8)],
                        {'margin': 4}, FINE)
    if name == 'S3':
        return document(bits, *helium, FIVE, FEW, more_sites=6, export={'dense': True})
    if name == 'S4':
        return document(bits, [('Be', 0)], [(0, 3.7), (0, 2), (0, 1), (0, 0.6)], {'margin': 4}, FINE)
    if name == 'S8':
        value = document(bits, [('Li', 0), ('H', '1.3')], [(0, 2.7), (1, 0.7), (0, 1.4)],
                         {'sites': [[-1, 1], [-2, 2], [-1, 3]]}, FEW, charge=-2, more_sites=8,
                         more_nodes=2, core_factor='0.9', on_sites='first', least_shift=0.25)
        # The energy is 342 hartree. In binary32 some kernels do not reach the default threshold,
        # 0.0025 hartree; all have 0.013 after the sixth update.
        return changed(value, 'numerics.thresholds', {'gausslet_residual': 0.1}) if bits == 24 else value
    check(name == 'S9', f'no case {name}')
    return document(bits, *helium, {'sites': [[-1, 1]]*3}, FEW, more_sites=4, integral_bits=10)


def changed(value, path, new=None, drop=False):
    """A copy with another member at a path like 'gausslet.start.0.atom'."""
    value = copy.deepcopy(value)
    *parents, last = path.split('.')
    at = value
    for key in parents:
        at = at[int(key)] if isinstance(at, list) else at.setdefault(key, {})
    if drop:
        del at[last]
    else:
        at[int(last) if isinstance(at, list) else last] = new
    return value


class Program:
    def __init__(self, path):
        self.path = str(Path(path).resolve())

    def run(self, value, directory, name='input.json', **options):
        """The output document of an input file in the directory, and the exit status."""
        path = Path(directory)/name
        path.write_text(value if isinstance(value, str) else json.dumps(value))
        done = subprocess.run([self.path, str(path)], capture_output=True, text=True, **options)
        self.text = done.stdout
        output = json.loads(done.stdout, parse_float=str)
        check(done.stderr == '' and done.returncode == (output['status'] == 'error'),
              f'exit status {done.returncode}, {done.stderr}')
        return output

    def good(self, value, directory, **options):
        output = self.run(value, directory, **options)
        check(output['status'] == 'success', output.get('error'))
        return output

    def refused(self, value, kind, location, part='', what=None):
        """In a new directory, which must stay empty. Returns the document."""
        with tempfile.TemporaryDirectory() as directory:
            output = self.run(value, directory)
            found = output.get('error')
            check(found and (found['kind'], found['location']) == (kind, location) and
                  part in found['message'], f'{what or location}: {found}')
            check('results' not in output and os.listdir(directory) == ['input.json'],
                  f'files after a refusal: {os.listdir(directory)}')
        return output

    def accepted(self, value, what=None):
        return self.refused(changed(value, 'output.directory', 'missing'), 'io_failure',
                            'output.directory', '', what)


def direct(program, args):
    for name in args.cases:
        with tempfile.TemporaryDirectory() as directory:
            value = case(args.bits, name)
            output = program.good(value, directory)
            own = Path(directory)/'direct'
            own.mkdir()
            path = Path(directory)/'output.json'
            path.write_text(program.text)
            done = subprocess.run([args.probe, str(args.bits), name, str(path), str(own)],
                                  capture_output=True, text=True)
            check(done.returncode == 0, f'{name}: {done.stderr}')
            print(done.stdout, end='')
            results = output['results']
            files = {p.name for p in Path(directory).glob('input.*')}-{'input.json'}
            described = {x['file'] for x in descriptions(results)}
            check(files == described and len(files) > 6, f'files {files} for {described}')
            warnings = [w.split()[0] for w in output['warnings']]
            check(warnings == ['Nucleus']*(name == 'S8')+['binary32:']*(args.bits == 24)+['Stability'],
                  f'warnings {output["warnings"]}')
            memory = results['memory']
            check(0 < memory['planned_bytes'] <= memory['limit_bytes'] == 2**30, 'memory')
            if name in ('S3', 'S8', 'S9'):
                independent(directory, results, name != 'S8')


def descriptions(value):
    """The descriptions of files in a document."""
    if isinstance(value, dict) and 'sha256' in value:
        yield value
    elif isinstance(value, (dict, list)):
        for x in value.values() if isinstance(value, dict) else value:
            yield from descriptions(x)


def independent(directory, results, dense):
    """The files alone give the numbers of the document."""
    energy = results['energy']
    keys = ('total', 'nuclear_repulsion', 'one_electron', 'kinetic', 'coulomb', 'exchange')
    block = results['orbitals']['spatial']
    form = {'hamiltonian': results['hamiltonian'], 'orbitals': block['coefficients'],
            'energy': {key: energy[key]['value'] for key in keys},
            'fock': block['fock'], 'residual': results['solver']['residual']['value'],
            'rounding': results['error_estimates']['rounding']['energy']['value']}
    path = Path(directory)/'form.json'
    path.write_text(json.dumps(form))
    _, exact, report = read_gausslet.verify(path, dense)
    for record in results['error_estimates']['arrays'].values():
        check(Decimal(record['value']) >= 0, 'an error field')
    print(f'exact energy {float(exact["total"])!r}; {report.show()}')


def keys(program, args):
    base = case(53, 'S9')
    # The echo of the shortest input.
    short = changed(base, 'gausslet.more_sites', drop=True)
    echo = program.accepted(short)['input']
    expected = {
        'line': 'w652-1', 'strength': '0.6', 'core_factor': 1, 'spacing': 10,
        'box': {'sites': [[-1, 1]]*3}, 'on_sites': 'both', 'integral_bits': 10, 'more_sites': 0,
        'more_nodes': 0, 'coulomb_sum': {'tolerance': '0.5', 'range': 12, 'last_node': 100},
        'start': [{'atom': 0, 'exponent': 2}, {'atom': 0, 'exponent': 1}], 'least_shift': '1.25e-01',
        'max_vectors': 24, 'memory_mib': 1024,
        'export': {'hamiltonian': True, 'dense': False, 'dense_mib': 64}}
    check(echo['gausslet'] == expected and list(echo['gausslet']) == list(expected),
          f'echo {echo["gausslet"]}')
    check(echo['method'] == {'name': 'rhf', 'max_iterations': 40}, 'echo of the method')
    check(list(echo) == ['schema', 'system', 'method', 'gausslet', 'numerics', 'output'],
          'order of the echo')
    many = document(53, [('Ne', 0)], [(0, x) for x in range(1, 6)], {'margin': 4}, FINE)
    check(program.accepted(many)['input']['gausslet']['max_vectors'] == 30, 'six for each orbital')
    # A complete input comes back as it was, spelling of the numbers included.
    whole = base | {
        'method': {'name': 'rhf', 'max_iterations': 7},
        'gausslet': expected | {'strength': 0.60, 'more_sites': 3, 'more_nodes': 5, 'least_shift': '2',
                                'max_vectors': 9, 'export': {'hamiltonian': False, 'dense': False,
                                                             'dense_mib': 5}},
        'numerics': {'scalar_type': 'binary64', 'threads': 1,
                     'thresholds': {'gausslet_residual': '1.0e-7'}},
        'output': {'directory': 'missing', 'prefix': 'p', 'inline_limit': 0}}
    check(program.accepted(whole)['input'] == json.loads(json.dumps(whole), parse_float=str),
          'complete echo')

    bad = 'invalid_input'
    for path, location in (('gausslet', 'gausslet'), ('method', 'method'), ('method.name', None),
                           ('numerics.scalar_type', None)):
        program.refused(changed(base, path, drop=True), bad, location or path, 'Missing')
    optional = {'more_sites', 'more_nodes', 'least_shift', 'max_vectors', 'memory_mib', 'export'}
    for key in expected:
        if key not in optional:
            program.refused(changed(base, f'gausslet.{key}', drop=True), bad, f'gausslet.{key}',
                            'Missing')
    for path in ('coulomb_sum.tolerance', 'coulomb_sum.range', 'coulomb_sum.last_node'):
        program.refused(changed(base, f'gausslet.{path}', drop=True), bad, f'gausslet.{path}')
    for place, location in (('gausslet.start.0.atom', 'gausslet.start[0].atom'),
                            ('gausslet.start.1.exponent', 'gausslet.start[1].exponent')):
        program.refused(changed(base, place, drop=True), bad, location, 'Missing')
    for place, location in (('x', 'x'), ('method.x', None), ('gausslet.x', None),
                            ('gausslet.box.x', None), ('gausslet.coulomb_sum.x', None),
                            ('gausslet.start.0.x', 'gausslet.start[0].x'), ('gausslet.export.x', None),
                            ('numerics.thresholds.x', None),
                            ('numerics.thresholds.orbital_gradient', None)):
        program.refused(changed(base, place, 1), bad, location or place, 'nknown key')

    # Kinds of values.
    for path, value in (('gausslet', []), ('gausslet.line', 1), ('gausslet.box', 4),
                        ('gausslet.box.sites', 1), ('gausslet.box.sites', [[-1, 1]]*2),
                        ('gausslet.on_sites', 'all'), ('gausslet.on_sites', True),
                        ('gausslet.integral_bits', 20.5), ('gausslet.coulomb_sum', 1),
                        ('gausslet.start', {}), ('gausslet.export', True),
                        ('gausslet.export.hamiltonian', 1), ('gausslet.export.dense', 'no'),
                        ('method.name', 'uhf'), ('method.name', 'RHF')):
        program.refused(changed(base, path, value), bad, path)
    program.refused(changed(base, 'gausslet.box.sites.1', [1]), bad, 'gausslet.box.sites[1]')
    program.refused(changed(base, 'gausslet.box.sites.2', [1, 0.5]), bad, 'gausslet.box.sites[2][1]')
    program.refused(changed(base, 'gausslet.start.1', 3), bad, 'gausslet.start[1]')
    program.accepted(changed(base, 'gausslet.box.sites.2', [1, 1]))
    program.refused(changed(base, 'gausslet.box.sites.2', [1, 0]), bad, 'gausslet.box.sites[2]')

    # Limits from both sides.
    for path, inside, outside in (
            ('gausslet.strength', ['0.1'], [0, '-0.6', '1e400']),
            ('gausslet.core_factor', ['0.1', 2], [0, -1]), ('gausslet.spacing', ['0.5'], [0, -10]),
            ('gausslet.more_sites', [0, 4096], [-1, 4097]),
            ('gausslet.more_nodes', [0, 4096], [-1, 4097]),
            ('gausslet.least_shift', ['1e-9', 100], [0, -1]),
            ('gausslet.max_vectors', [3, 65536], [2, 0, 65537]),
            ('gausslet.memory_mib', [8, 2**43-1], [0, -1, 2**43]),
            ('gausslet.export.dense_mib', [1, 2**43-1], [0, 2**43]),
            ('gausslet.coulomb_sum.range', [], [0, -1]), ('gausslet.coulomb_sum.last_node', [], [0]),
            ('gausslet.coulomb_sum.tolerance', [], [0, -1]),
            ('gausslet.start.0.atom', [0], [-1, 1]), ('gausslet.start.0.exponent', ['0.01'], [0, -2]),
            ('method.max_iterations', [1, 1000], [0, -1]),
            ('numerics.thresholds.gausslet_residual', ['1e-2'], [0, '-1e-6'])):
        location = path.replace('.0.', '[0].')
        for value in inside:
            wide = changed(base, 'numerics.thresholds.gausslet_residual', 1) if value == 65536 else base
            program.accepted(changed(wide, path, value), f'{path} {value}')
        for value in outside:
            program.refused(changed(base, path, value), bad, location, what=f'{path} {value}')
    margin = changed(base, 'gausslet.box', {'margin': 4})
    program.refused(changed(margin, 'gausslet.box.margin', 0), bad, 'gausslet.box.margin')


def ranges(program, args):
    p, base = args.bits, case(args.bits, 'S9')
    epsilon = Decimal(2)**(1-p)
    if p == 256:  # beyond the numbers of the format, which has no smallest one here
        program.refused(changed(base, 'numerics.precision_bits', 300), 'unsupported',
                        'numerics.precision_bits', '300 bits')
    program.accepted(changed(base, 'gausslet.integral_bits', p-1))
    program.refused(changed(base, 'gausslet.integral_bits', p), 'invalid_input',
                    'gausslet.integral_bits')
    # Four unit roundoffs.
    path = 'gausslet.coulomb_sum.tolerance'
    program.accepted(changed(base, path, str(epsilon*Decimal('2.000001'))))
    program.refused(changed(base, path, str(epsilon*Decimal('1.999999'))),
                    'invalid_input', path, 'below the roundoff')
    # The threshold: its default e^(3/8), and the smallest one, 16 m e^(3/4) for m vectors.
    output = program.accepted(base)
    given = Decimal(output['thresholds']['gausslet_residual'])
    default = epsilon**Decimal('0.375')
    check(abs(given/default-1) < 8*epsilon, f'default {given} for {default}')
    check(output['input']['numerics']['thresholds']['gausslet_residual'] ==
          output['thresholds']['gausslet_residual'], 'the echo has the threshold in effect')
    check(abs(Decimal(output['thresholds']['small_problem_gradient'])*48/default-1) < 16*epsilon,
          'threshold of the small problem')
    # A given one in the precision of the type. The default is a power of two in binary128.
    given = program.accepted(changed(base, 'numerics.thresholds.gausslet_residual', '1.1e-2'))
    check(abs(Decimal(given['thresholds']['gausslet_residual'])/Decimal('1.1e-2')-1) < epsilon,
          'a given threshold')
    path, least = 'numerics.thresholds.gausslet_residual', epsilon**Decimal('0.75')
    for vectors in (24, 5):
        value = changed(base, 'gausslet.max_vectors', vectors)
        for factor, good in (('1.00001', True), ('0.99999', False)):
            text = str(least*16*vectors*Decimal(factor))
            if good:
                program.accepted(changed(value, path, text))
            else:
                program.refused(changed(value, path, text), 'invalid_input', path,
                                f'up to {vectors} trial vectors')
    if p == 24:  # the default is not admitted with more vectors
        found = program.refused(changed(base, 'gausslet.max_vectors', 25), 'invalid_input', path,
                                'change gausslet.max_vectors or the threshold')
        print(found['error']['message'])


def errors(program, args):
    base, bad = case(53, 'S9'), 'invalid_input'
    two = [('H', 0), ('H', '1.4')]

    def small(nuclei, start, **more):
        return document(53, nuclei, start, FIVE, FEW, **({'more_sites': 6} | more))
    hydrogen = small([('H', 0)], [(0, 1)])
    water = small([('O', 0), ('H', 1), ('H', '-1.1')], [(0, x) for x in range(1, 6)])
    start = [{'atom': 0, 'exponent': x} for x in range(1, 5)]
    for what, value, kind, location, part in (
            ('basis', changed(base, 'basis', {'name': 'sto-3g'}), bad, 'basis', 'does not use'),
            ('symmetry', changed(base, 'symmetry', {}), bad, 'symmetry', 'does not use'),
            ('no box', changed(base, 'gausslet.box', {}), bad, 'gausslet.box', 'exactly one'),
            ('two boxes', changed(base, 'gausslet.box.margin', 4), bad, 'gausslet.box', 'exactly one'),
            ('neutral H', changed(hydrogen, 'system.multiplicity', 2), bad, 'system.multiplicity',
             'Not a closed shell (electrons: 1, multiplicity: 2)'),
            ('parity', hydrogen, bad, 'system.multiplicity', ''),
            ('triplet', changed(base, 'system.multiplicity', 3), bad, 'system.multiplicity',
             'closed shells only'),
            ('no electrons', changed(base, 'system.charge', 2), bad, 'system.charge', 'No electrons'),
            ('three centers', water, bad, 'gausslet.on_sites', 'More than two centers'),
            ('alignment', small([('H', 0), ('H', '0.5')], [(0, 1)], strength=1), 'numerical_failure',
             'gausslet.on_sites', 'below three quarters'),
            ('range', changed(base, 'gausslet.coulomb_sum.range', '0.5'), bad,
             'gausslet.coulomb_sum.range', 'below the diagonal'),
            ('sum', changed(base, 'gausslet.coulomb_sum.last_node', '1e200'), 'numerical_failure',
             'gausslet.coulomb_sum', 'outside the range'),
            ('one node', changed(base, 'gausslet.coulomb_sum',
                                 {'tolerance': 0.5, 'range': 40, 'last_node': '0.001'}), bad,
             'gausslet.coulomb_sum', 'without two regular nodes'),
            ('core', changed(base, 'gausslet.core_factor', '1e-308'), bad, 'gausslet.core_factor',
             'Core size'),
            ('start', changed(changed(base, 'gausslet.start', start), 'gausslet.max_vectors', 3), bad,
             'gausslet.start', 'More starting functions than trial vectors, 3'),
            ('few starts', small([('Be', 0)], [(0, 1)]), bad, 'gausslet.start', 'Fewer starting'),
            ('equal starts', small([('Be', 0)], [(0, 1), (0, 1)]), bad, 'gausslet.start',
             'independent'),
            ('orbitals', changed(small([('Ne', 0)], [(0, x) for x in range(1, 6)]), 'gausslet.box',
                                 {'sites': [[0, 0], [0, 0], [0, 1]]}), bad, 'gausslet.box',
             'More occupied orbitals than functions'),
            ('far sites', changed(base, 'gausslet.box.sites.1', [-4097, 1]), 'unsupported',
             'gausslet.box', 'Sites -4097 to 1 of axis y leave'),
            ('farther sites', changed(base, 'gausslet.box.sites.0', [2**61, 2**61+2]), 'unsupported',
             'gausslet.box', 'of axis x leave'),
            ('far nuclei', changed(changed(changed(small([('H', 0), ('H', 1000)], [(0, 1)],
                                                         on_sites='first'), 'gausslet.box', {'margin': 1}),
                                           'gausslet.spacing', '0.2'), 'gausslet.coulomb_sum.range', 2000),
             'unsupported', 'gausslet.box', 'of axis z leave'),
            ('huge margin', changed(base, 'gausslet.box', {'margin': '1e5'}), 'unsupported',
             'gausslet.box', 'not representable'),
            ('endless margin', changed(base, 'gausslet.box', {'margin': '1e25'}), 'unsupported',
             'gausslet.box', 'Site range'),
            ('memory', changed(base, 'gausslet.memory_mib', 1), bad, 'gausslet.memory_mib',
             ' bytes by its plan, above the limit of 1048576 bytes'),
            ('dense', changed(changed(changed(base, 'gausslet.export.dense', True),
                                      'gausslet.export.dense_mib', 1),
                              'gausslet.box', {'sites': [[-4, 4]]*3}), bad,
             'gausslet.export.dense_mib', f'{8*729**2} bytes, above the limit of 1048576 bytes'),
            ('dense alone', changed(base, 'gausslet.export', {'dense': True, 'hamiltonian': False}),
             bad, 'gausslet.export.dense', ''),
            ('updates', changed(base, 'method.max_iterations', 2**62), bad, 'gausslet.memory_mib',
             'more than 2^63'),
            ('line', changed(base, 'gausslet.line', 'w652-2'), bad, 'gausslet.line', 'w652-1'),
            ('goal', changed(case(53, 'S1'), 'gausslet.integral_bits', 44), 'numerical_failure', None,
             'Axis x: '),
            ('directory', changed(base, 'output.directory', 'missing'), 'io_failure',
             'output.directory', '')):
        found = program.refused(value, kind, location, part, what)
        print(f'{what}: {found["error"]["message"]}')
    # On standard input a prefix is needed, before any integral.
    done = subprocess.run([program.path, '-'], input=json.dumps(base), capture_output=True, text=True)
    error = json.loads(done.stdout)['error']
    check(done.returncode == 1 and error['location'] == 'output.prefix', error)
    check(subprocess.run([program.path], capture_output=True).returncode == 1, 'no argument')

    # Warnings. The electrons of one carbon atom and two H far from sites.
    with tempfile.TemporaryDirectory() as directory:
        off = small(two, [(0, 1), (1, 1)], on_sites='first')
        warnings = program.good(off, directory)['warnings']
        check(len(warnings) == 2 and warnings[0].startswith('Nucleus 1 is ') and
              ' sites from the nearest site of axis z; ' in warnings[0], warnings)
        carbon = small([('C', 0)], [(0, 5), (0, 2), (0, 1)])
        warnings = program.good(carbon, directory)['warnings']
        check(warnings[0] == 'Element C: the settings were measured for charges up to 4 only' and
              len(warnings) == 2, warnings)


def early(program, args):
    """Sizes of gigabytes are refused at once with little memory."""
    large = changed(case(53, 'S1'), 'gausslet.strength', '0.1')
    for value, location in (
            (large, 'gausslet.memory_mib'),
            (changed(large, 'gausslet.export.dense', True), 'gausslet.export.dense_mib'),
            (changed(changed(large, 'gausslet.export', {'dense': True, 'dense_mib': 2**30}),
                     'gausslet.memory_mib', 2**20), 'gausslet.memory_mib')):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/'input.json'
            path.write_text(json.dumps(changed(value, 'gausslet.max_vectors', 60)))
            start = time.monotonic()
            with open(Path(directory)/'output', 'w') as output:
                child = subprocess.Popen([program.path, str(path)], stdout=output)
                _, status, usage = os.wait4(child.pid, 0)
                child.returncode = os.waitstatus_to_exitcode(status)
            seconds = time.monotonic()-start
            found = json.loads((Path(directory)/'output').read_text())['error']
        check(found['location'] == location, found)
        needed = int(next(w for w in found['message'].split() if w.isdigit()))
        print(f'{found["message"]}: {seconds:.2f} s, {usage.ru_maxrss} KiB')
        check(needed > 2**30, 'a size above one GiB')
        # A program that forms one factor of the basis takes minutes; one that allocates the plan
        # has a GiB. With sanitizers the program itself needs more.
        check(seconds < 5 and usage.ru_maxrss < 2**18, 'refused late')


def distances(program, args):
    """Nuclei beyond the sites that the box keeps."""
    def result(value):
        with tempfile.TemporaryDirectory() as directory:
            output = program.good(value, directory)
        found = [[Decimal(x) for x in axis['nearest_site']] for axis in output['results']['basis']['axes']]
        words = [w.split() for w in output['warnings'] if w.startswith('Nucleus')]
        return found, [(int(w[1]), w[11][0], Decimal(w[3])) for w in words]

    def box(value, *sites):
        return changed(value, 'gausslet.box', {'sites': sites})
    # He on site 0 of every axis.
    value = box(case(args.bits, 'S9'), [1, 3], [-1, 1], [-3, -2])
    value['gausslet'] |= {'start': [{'atom': 0, 'exponent': 1}], 'more_sites': 8, 'more_nodes': 1}
    found = result(value)
    check(found == ([[1], [0], [2]], [(0, 'x', 1), (0, 'z', 2)]), f'He outside: {found}')
    if args.bits != 53:
        return
    # `both` puts centers of the map on sites. H shares the one of He on x and is off the sites there.
    value = document(53, [('H', 0), ('He', 0)], [(1, 1)],
                     {'sites': [[-1, 1], [-1, 5], [-1, 6]]}, FEW, charge=1, more_sites=8)
    value['system']['geometry']['atoms'][0]['position'] = ['0.04', '0.78', '1.02']
    axes, warnings = result(value)
    check([w[:2] for w in warnings] == [(0, 'x')] and axes[0][0] > 0.2 and max(axes[1]+axes[2]) < 1e-12,
          f'merged centers: {axes}, {warnings}')
    # LiH with H between sites and beyond the last one: u(1.3)-u(0) of GCM-EQ-001 for two centers.
    value = box(case(53, 'S8'), [-1, 1], [-1, 1], [-1, 1])
    (x, y, z), warnings = result(value)
    x_h, cores = 1.3, (0.6*0.9/3, 0.6*0.9)
    label = x_h/10+sum(math.asinh(x_h/c) for c in cores)/0.6
    check(label > 1.5 and abs(float(z[1])-(label-1)) < 1e-13 and x == y == [0, 0] and z[0] < 1e-15 and
          [w[:2] for w in warnings] == [(1, 'z')], f'H beyond the last site: {z} for {label-1}, {warnings}')


def without_run(output):
    return {key: value for key, value in output.items() if key != 'run'}


def contents(directory):
    return {p.name: p.read_bytes() for p in Path(directory).iterdir() if p.is_file() and
            p.name != 'input.json'}


def replay(program, args):
    with tempfile.TemporaryDirectory() as top:
        first, second, third = (Path(top)/name for name in ('first', 'second', 'third'))
        for path in (first, second, third):
            (path/'files').mkdir(parents=True)
        value = document(53, [], [(0, '1.20'), (1, 1.2)], {'sites': [[-2, 2], [-2, 2], [-1, 3]]}, FEW,
                         more_sites=6, max_vectors=9)
        value['system']['geometry'] = {'file': 'h2.xyz'}
        value['output'] = {'directory': 'files', 'prefix': 'h2'}
        (first/'h2.xyz').write_text('2\nH2\nH 0 0 0\nH 0.0 0.0 +0.74\n')
        output = program.good(value, first)
        again = program.good(json.loads(json.dumps(output['input'])), second)
        check(without_run(again) == without_run(output), 'the echo gives another document')
        files = contents(first/'files')
        check(len(files) == 13 and files == contents(second/'files'), 'the echo gives other files')
        # The lengths of `gausslet` are in bohr for a geometry in angstrom, and the nuclei are not.
        axis = output['results']['basis']['axes'][2]
        check([float(x) for x in axis['cores']['values']] == [0.6, 0.6] and
              float(axis['spacing']['value']) == 10, 'lengths of the basis')
        distance = float(axis['centers']['values'][1])
        check(abs(distance-0.74/0.529177210544) < 1e-15*4, f'distance {distance}')
        start = [float(x['exponent']) for x in output['input']['gausslet']['start']]
        check(start == [1.2, 1.2], 'exponents')
        # An existing file is replaced, and without the export only the orbitals are written.
        value = changed(output['input'], 'gausslet.export.hamiltonian', False)
        alone = program.good(value, third)
        name = 'h2.gausslet_orbitals.bin'
        check(alone['results']['hamiltonian'] is None and
              contents(third/'files') == {name: files[name]}, 'orbitals alone')


def failures(program, args):
    value = case(53, 'S9')
    # Its solver ends at a higher state with six kernels of OpenBLAS alike.
    stall = document(53, [('C', 0)], [(0, x) for x in (2.36, 5.37, 7.13, 1.74, 3.97)], FIVE, FEW,
                     charge=-4, strength='0.3', more_sites=8, integral_bits=10)
    with tempfile.TemporaryDirectory() as directory:
        program.good(value, directory)
        before = contents(directory)
        check(len(before) == 7, sorted(before))

        def fails(what, broken, kind, location, part, **options):
            output = program.run(broken, directory, **options)
            error = output.get('error')
            check(error and (error['kind'], error['location']) == (kind, location) and
                  part in error['message'], f'{what}: {error}')
            check(contents(directory) == before, f'{what} changed the files')
            print(f'{what}: {error["message"]}')
            return output
        few = changed(value, 'method.max_iterations', 2)
        output = fails('limit', few, 'not_converged', None, 'limit_reached')
        check('updates: 2;' in output['error']['message'] and output['thresholds'] and
              output['provenance']['data_files'][0]['file'] == 'w652-1-p53.json', 'record of a failure')
        fails('stalled', stall, 'not_converged', None, 'stalled, energy_rise')

        # Every file of the new run fits but the largest ones: nothing may get its name.
        def limited():
            signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
            size = max(len(x) for x in before.values())
            resource.setrlimit(resource.RLIMIT_FSIZE, (size-1, size-1))
        other = changed(value, 'gausslet.strength', '0.7')
        fails('full disk', other, 'io_failure', 'output.directory', 'Cannot write', preexec_fn=limited)
        if os.geteuid() != 0:
            path = Path(directory)/'input.json'
            path.write_text(json.dumps(other))
            os.chmod(directory, 0o555)
            done = subprocess.run([program.path, str(path)], capture_output=True, text=True)
            os.chmod(directory, 0o755)
            error = json.loads(done.stdout)['error']
            check((error['kind'], error['location']) == ('io_failure', 'output.directory') and
                  contents(directory) == before, error)
        # The orbitals of Be are the largest file and the last one that is written.
        beryllium = Path(directory)/'beryllium'
        beryllium.mkdir()
        program.good(case(53, 'S4'), beryllium)
        files = contents(beryllium)
        sizes = {name: len(x) for name, x in files.items()}
        size = sizes.pop('input.gausslet_orbitals.bin')
        check(max(sizes.values()) < size, 'the orbitals are the largest file')

        def without_orbitals():
            signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
            resource.setrlimit(resource.RLIMIT_FSIZE, (size-1, size-1))
        slightly = changed(case(53, 'S4'), 'gausslet.core_factor', '1.01')
        error = program.run(slightly, beryllium, preexec_fn=without_orbitals).get('error')
        check(error and 'gausslet_orbitals' in error['message'] and contents(beryllium) == files,
              f'files before the last one was complete: {error}')
        # A final name that cannot be taken: an error, and no temporary file stays.
        name = Path(directory)/'input.gausslet_orbitals.bin'
        name.unlink()
        name.mkdir()
        (name/'x').write_text('')
        error = program.run(other, directory)['error']
        check((error['kind'], error['location']) == ('io_failure', 'output.directory') and
              not [p for p in os.listdir(directory) if 'partial' in p], error)


class Specification:
    program, scalar_tags = 'mahoqc-gausslet-scf', []


def harness(program, args):
    """tools/mahoqc_regression/gausslet_checks.py."""
    scalar = exact.parse_scalar_tag('mpfr-256' if args.bits == 256 else TYPES[args.bits])
    number = jsontext.JsonNumber
    with tempfile.TemporaryDirectory() as directory:
        value = changed(case(args.bits, 'S9'), 'gausslet.export.dense', True)
        program.good(value, directory)
        path = Path(directory)/'output.json'
        path.write_text(program.text)
        output = jsontext.load_file(path)
        a_case = Case('gausslet-he-test', Path(directory), jsontext.load_file(Path(directory)/'input.json'),
                      Specification, None, 'G4')

        def verdict(change=None):
            found = copy.deepcopy(output)
            if change:
                change(found)
            try:
                return first_difference(found['input'], expected_echo(a_case, scalar, output=found))
            except DocumentError as error:
                return str(error)
        check(verdict() is None, f'a good output is refused: {verdict()}')

        def put(path, new):
            def change(document):
                *parents, last = path.split('.')
                for key in parents:
                    document = document[int(key) if isinstance(document, list) else key]
                document[int(last) if isinstance(document, list) else last] = new
            return change
        energy = output['results']['energy']
        for path, new, part in (
                ('input.gausslet.more_nodes', number('1'), 'gausslet.more_nodes'),
                ('input.gausslet.max_vectors', number('25'), 'gausslet.max_vectors'),
                ('input.gausslet.least_shift', 'x', 'gausslet.least_shift'),
                ('input.gausslet.export.dense_mib', number('65'), 'gausslet.export.dense_mib'),
                ('input.method.max_iterations', number('41'), 'method.max_iterations'),
                ('input.numerics.thresholds.gausslet_residual', number('1'), 'thresholds'),
                ('thresholds.gausslet_residual', number('1e-9'), 'another default threshold'),
                ('results.energy.two_electron', energy['coulomb'], 'two_electron is not the sum'),
                ('results.energy.nuclear_repulsion', energy['coulomb'], 'total is not the sum'),
                ('results.energy.kinetic.unit', 'bohr', 'energy.kinetic is not a quantity'),
                ('results.solver.outcome', 'stalled', 'outcome'),
                ('results.solver.residual', energy['coulomb'], 'last update'),
                ('results.basis.functions', number('28'), 'number of functions'),
                ('results.electron_counts.n_beta', number('2'), 'shape of the orbitals'),
                ('results.memory.planned_bytes', number('0'), 'memory'),
                ('results.hamiltonian', None, 'export'),
                ('results.hamiltonian.dense.one_body', None, 'no file for dense_one_body'),
                ('results.hamiltonian.dense.interaction', None, 'no file for dense_interaction'),
                ('results.hamiltonian.interaction.operator.pairs.0.factors.file', None, 'no file for pair_0'),
                ('results.hamiltonian.sets.0.records.numbers', None, 'no file for one_body_records_0'),
                ('provenance.data_files', [], 'line data')):
            found = verdict(put(path, new))
            check(found is not None and part in found, f'{path}: {found}')

        # The files of a run, not only their descriptions.
        def files():
            try:
                return gausslet_checks.check_files(output, Path(directory), scalar)
            except DocumentError as error:
                return str(error)
        check(files() is None, f'good files are refused: {files()}')
        hamiltonian = output['results']['hamiltonian']
        for node in (hamiltonian['interaction']['operator']['pairs'][0]['factors'],
                     hamiltonian['dense']['interaction']['values']):
            name = Path(directory)/node['file']
            data = name.read_bytes()
            for new, part in ((None, 'missing'), (data[:-1] + bytes([data[-1] ^ 1]), 'SHA-256')):
                name.unlink() if new is None else name.write_bytes(new)
                found = files()
                check(found is not None and part in found, f'{name.name}: {found}')
            name.write_bytes(data)
        if args.bits > 53:
            return
        # The same through the harness, also with a program that loses a file after a good run.
        prefix = Path(directory)/'loses-a-file'
        prefix.write_text(f"""#!/bin/sh
'{program.path}' "$@"
rm input.gausslet_pair_0.*
""")
        prefix.chmod(0o755)
        for path, part in ((Path(program.path), None), (prefix, 'missing')):
            problems = run_case(type('Tree', (), {'root': Path(directory)}), a_case, scalar, path,
                                Path(directory)/'work', 600).problems
            check(bool(problems) == bool(part) and (part or '') in str(problems), problems)


def texts(program, args):
    check(subprocess.run([args.probe, 'texts']).returncode == 0, 'texts')


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    modes = {f.__name__: f for f in (direct, keys, ranges, errors, early, distances, replay, failures,
                                      harness, texts)}
    parser.add_argument('mode', choices=modes)
    parser.add_argument('program')
    parser.add_argument('probe', help='test_gausslet_scf_output')
    parser.add_argument('bits', type=int, choices=TYPES)
    parser.add_argument('cases', nargs='*', help='for `direct`')
    args = parser.parse_args()
    modes[args.mode](Program(args.program), args)


if __name__ == '__main__':
    main()
