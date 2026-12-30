#!/usr/bin/env python3
"""mahoqc-gausslet-mp2 as a process (docs/verification/gausslet-mp2.md, "Part C").

  direct SET...  every number and file equals that of the module in every bit: the probe
                 test_gausslet_mp2 of parts A and B makes the same calculation from the same reference
  whole          the step is left out for all empty orbitals of the basis and for this number only
  keys           defaults in the echo, limits, unknown, missing and wrong keys, refused sections
  reference      a reference that is damaged, exchanged, of another run, molecule or type
  errors         refusals that depend on the orbitals, the output or the size; the warning
  replay         the echoed input gives the same document and files; the seed
  failures       a run that fails leaves no new file and no changed one
  harness        the checks of the regression harness accept outputs and refuse changed ones

The sets and their references are those of tools/symbolic/mp2_gausslet.py.
"""
import argparse
import copy
import hashlib
import json
import os
import resource
import shutil
import signal
import subprocess
import sys
import tempfile
import time
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
for place in ('tools/symbolic', 'tools', 'apps/gausslet_scf/tests'):
    sys.path.insert(0, str(ROOT/place))
import mp2_gausslet as g5  # noqa: E402
import test_gausslet_scf as g4  # noqa: E402
from mahoqc_regression import exact, jsontext  # noqa: E402
from mahoqc_regression.documents import DocumentError, first_difference  # noqa: E402
from mahoqc_regression.quantities import read_quantity  # noqa: E402
from mahoqc_regression.tree import Case, expected_echo  # noqa: E402

changed, contents, without_run = g4.changed, g4.contents, g4.without_run
KEY = 'gausslet_mp2.reference'
# He on 27 sites, the smallest reference.
g5.SETS['S9'] = ([('He', 0)], [(0, 2), (0, 1)],
                 {'sites': [[-1, 1]]*3, 'more_sites': 4, 'integral_bits': 10},
                 [(0, 0, ['0.5', '3']), (0, 1, ['0.7'])], (4, 1))


def check(good, message):
    if not good:
        raise SystemExit(f'test_gausslet_mp2: {message}')


def document(bits, name, reference, **more):
    """The input for a set with its functions; `more` has further members of `gausslet_mp2`."""
    nuclei, _, changes, shells, _ = g5.SETS[name]
    return {
        'schema': {'name': 'mahoqc-input', 'version': 2},
        'system': {'geometry': {'unit': 'bohr', 'atoms': [
            {'element': e, 'position': [0, 0, z]} for e, z in nuclei]},
            'charge': changes.get('charge', 0), 'multiplicity': 1},
        'gausslet_mp2': {'reference': str(reference), 'functions': [
            {'atom': a, 'angular_momentum': l, 'exponents': x} for a, l, x in shells]} | more,
        'numerics': {'scalar_type': g5.TYPES[bits]}}


# Bits against the module ---------------------------------------------------------------------------

class Words:
    """The answer of the probe, exact dyadics as fractions."""

    def __init__(self, answer):
        self.words, self.at = answer.words, answer.at

    def count(self):
        self.at += 1
        return int(self.words[self.at-1])

    def number(self):
        self.at += 1
        m, e = self.words[self.at-1].split('p')
        return Fraction(int(m, 2))*Fraction(2)**int(e)

    def numbers(self, n):
        return [self.number() for _ in range(n)]

    def columns(self, n):
        return [x for _ in range(n) for x in self.numbers(self.count())]

    def space(self):
        """What `put_space` writes without images: levels, pairs, energies, vectors."""
        n = self.count()
        gap, _ = self.numbers(2)
        levels = self.numbers(n)
        pairs = [(self.count(), self.count(), *self.numbers(2)) for _ in range(self.count())]
        energies = self.numbers(3)
        vectors = self.columns(n)
        check(self.count() == 0, 'images')
        return gap, levels, pairs, energies, vectors

    def sample(self, pairs):
        for _ in range(pairs):
            self.at += 2
            self.numbers(4)
        self.numbers(2)


class Compare:
    """Members of an output document against numbers."""

    def __init__(self, path, bits):
        self.document = jsontext.load_file(path)
        self.scalar = exact.parse_scalar_tag('mpfr-256' if bits == 256 else g5.TYPES[bits])
        self.directory, self.done = Path(path).parent, 0

    def at(self, path):
        value = self.document
        for key in path.split('.'):
            value = value[int(key)] if isinstance(value, list) else value[key]
        return value

    def plain(self, node):
        value = exact.real_of_json(node)
        if self.scalar.is_binary:
            return exact.round_to_binary(value, self.scalar.name)
        return exact.round_significand(value, self.scalar.precision_bits)

    def equal(self, path, expected, unit='hartree', shape=None):
        node = self.at(path)
        if isinstance(expected, int) and not isinstance(node, dict):
            found, expected = int(node.text), int(expected)
        elif isinstance(node, dict) and 'value' in node:
            check(node['unit'] == unit, f'unit of {path}')
            found = self.plain(node['value'])
        elif isinstance(node, dict):
            quantity = read_quantity(node, path, self.directory, self.scalar)
            check((quantity.unit, tuple(quantity.shape)) == (unit, tuple(shape)),
                  f'{path}: {quantity.unit}, {quantity.shape}')
            found = [v if self.scalar.is_binary else exact.round_significand(v, 256) if v else v
                     for v in quantity.values]
        elif isinstance(node, list):
            found = [self.plain(v) for v in node]
        else:
            found = self.plain(node)
        check(found == expected, f'{path}: other bits')
        self.done += len(found) if isinstance(found, list) else 1


def direct(program, args):
    for name in args.sets:
        with tempfile.TemporaryDirectory() as directory:
            reference = g5.export(args, name, directory)
            frozen = int(name == 'S4')
            first, second = g5.SETS[name][4]
            vectors, more, seed = (16, 4, 7) if args.bits > 53 or name in ('S2', 'S4') else (24, 5, 7)
            value = document(args.bits, name, reference, frozen_core=frozen, space=first,
                             random_vectors=vectors, second_step_vectors=more, seed=seed,
                             active={'orbitals': second, 'integrals': True})
            program.good(value, directory)
            path = Path(directory)/'output.json'
            path.write_text(program.text)
            compare_with_probe(args, name, reference, path, frozen, (first, second), (seed, vectors, more))


def compare_with_probe(args, name, reference, path, frozen, cuts, step):
    x = Compare(path, args.bits)
    probe = g5.Probe(args.probe, args.bits)
    functions, n_o = map(int, probe.good(f'read {reference}').words[1:])
    answer = Words(probe.good(f'reference {frozen} 1p10'))
    answer.number()
    occupied, rotation = answer.numbers(n_o), answer.columns(n_o)
    x.equal('results.active_space.rotation', rotation, 'dimensionless', (n_o, n_o))
    shells = g5.SETS[name][3]

    def text(v):  # as production reads the decimal number
        v = x.plain(v)
        return f'{v.numerator:b}p{1-v.denominator.bit_length()}'
    given = Words(probe.good('functions '+f'{len(shells)} '+' '.join(
        f'{a} {l} {len(e)} '+' '.join(map(text, e)) for a, l, e in shells))).count()
    answer = Words(probe.good('space 0'))
    left_out = [answer.count(), answer.count()]
    independent = len(answer.space()[1])
    for key, count in (('given', given), ('occupied', left_out[0]), ('dependent', left_out[1]),
                       ('independent', independent)):
        x.equal(f'results.space.{key}', count)
    check(cuts[0] < independent, 'no first cut')
    answer = Words(probe.good(f'cut 0 count {cuts[0]}'))
    x.equal('results.space.occupations', answer.numbers(answer.count()))
    gap, levels, pairs, energies, _ = answer.space()
    x.equal('results.space.kept', len(levels))
    x.equal('thresholds.level_gap', gap)
    x.equal('results.energy.space', energies[2])

    answer = Words(probe.good('step {} {} {}'.format(*step)))
    opposite, same, correlation, theta, inside, limit = answer.numbers(6)
    for path_of, number in (('opposite_spin', opposite), ('same_spin', same),
                            ('energy.correlation', correlation), ('step.length', theta),
                            ('step.residual_in_space.largest', inside),
                            ('step.residual_in_space.limit', limit)):
        x.equal(f'results.{path_of}', number)
    for p, (i, j, singlet, triplet) in enumerate(pairs):
        x.equal(f'results.pairs.{p}.i', i)
        x.equal(f'results.pairs.{p}.j', j)
        for spin, number, change in zip(('singlet', 'triplet'), (singlet, triplet), answer.numbers(2)):
            x.equal(f'results.pairs.{p}.{spin}.space', number)
            x.equal(f'results.pairs.{p}.{spin}.step', change)
    for _ in range(answer.count()):
        answer.sample(len(pairs))
    check(answer.count() == 2, 'two means')
    for place, count in (('step', step[1]), ('step.left', step[2])):
        _, mean, deviation = answer.numbers(3)
        x.equal(f'results.{place}.lowering', mean)
        x.equal(f'results.{place}.standard_deviation', deviation)
        x.equal(f'results.{place}.random_vectors', count)
        check(answer.count() == count, 'number of vectors')
        for _ in range(count):
            answer.sample(len(pairs))
    x.equal('results.step.left.magnitude', answer.number())
    check(answer.at == len(answer.words), 'more words')

    answer = Words(probe.good(f'cut 0 count {cuts[1]}'))
    x.equal('results.active_space.occupations', answer.numbers(answer.count()))
    _, levels, _, energies, vectors = answer.space()
    x.equal('results.active_space.correlation', energies[2])
    x.equal('results.active_space.levels', occupied+levels, 'hartree', (n_o+len(levels),))
    x.equal('results.active_space.orbitals', vectors, 'dimensionless', (functions, len(levels)))
    answer = Words(probe.good('active'))
    m = answer.count()
    check(m == n_o+len(levels), 'orbitals of the active space')
    x.equal('results.active_space.one_body', answer.columns(m), 'hartree', (m, m))
    integrals = answer.numbers(answer.count())
    x.equal('results.active_space.two_body', integrals, 'hartree', (len(integrals),))
    probe.close()
    # The total contains the energy of the reference.
    record = json.loads(Path(reference).read_text(), parse_float=str)['results']['energy']['total']
    x.equal('results.energy.hartree_fock', x.plain(record['value']))
    total = x.plain(record['value'])+correlation
    found = x.plain(x.at('results.energy.total')['value'])
    check(abs(found-total) <= abs(total)*Fraction(1, 2**(args.bits-1)), 'total energy')
    print(f'{name}: {x.done} numbers equal; {float(1000*correlation):.6f} mEh')


# The other tests: S9 and S3 ------------------------------------------------------------------------

def reference_of(args, name, directory):
    return g5.export(args, name, directory)


def whole(program, args):
    with tempfile.TemporaryDirectory() as directory:
        value = document(args.bits, 'S9', reference_of(args, 'S9', directory), random_vectors=16)
        many = [{'atom': 0, 'angular_momentum': l, 'exponents': x} for l, x in (
            (0, ['0.3', 2, 9, 40]), (1, ['0.3', 2]), (2, ['0.3', 2, 9]), (3, ['0.3', 2]),
            (4, ['0.3', 2]), (5, ['0.3']), (6, ['0.3']))]
        value['gausslet_mp2']['functions'] = many
        results = program.good(value, directory)['results']
        space, energy = results['space'], results['energy']
        check(space['independent'] == space['kept'] == 26 and space['dependent'] > 0, space)
        check(energy['kind'] == 'space' and 'all empty orbitals' in energy['reason'] and
              energy['step'] is None and results['step'] is None and
              energy['correlation'] == energy['space'] and
              results['pairs'][0]['singlet']['step'] is None and
              'virtual_space' not in results['not_estimated'] and
              'no random number' in results['statement'], results)
        # One function fewer, however small its occupation.
        near = program.good(changed(value, 'gausslet_mp2.space', 25), directory)['results']
        check(near['space']['kept'] < 26 and near['energy']['kind'] == 'one_step' and
              near['step'] is not None, near)
        # The number of the given functions is no cut.
        same = program.good(changed(value, 'gausslet_mp2.space', space['given']), directory)['results']
        check(same == results, 'space with the number of all functions')
        print(energy['correlation'], near['energy']['correlation'], near['step']['length'])


def keys(program, args):
    with tempfile.TemporaryDirectory() as top:
        path = reference_of(args, 'S9', top)
        base = document(53, 'S9', path)
        echo = program.accepted(base)['input']
        expected = {'reference': str(path), 'frozen_core': 0,
                    'functions': [{'atom': 0, 'angular_momentum': 0, 'exponents': ['0.5', '3']},
                                  {'atom': 0, 'angular_momentum': 1, 'exponents': ['0.7']}],
                    'space': 5, 'random_vectors': 128, 'seed': 1, 'second_step_vectors': 8,
                    'memory_mib': 2048}
        check(echo['gausslet_mp2'] == expected and list(echo['gausslet_mp2']) == list(expected),
              f'echo {echo["gausslet_mp2"]}')
        check(list(echo) == ['schema', 'system', 'gausslet_mp2', 'numerics', 'output'], 'order')
        # A complete input comes back as it was.
        complete = changed(base, 'gausslet_mp2', expected | {
            'space': 3, 'random_vectors': 17, 'seed': 0, 'second_step_vectors': 4, 'memory_mib': 9})
        complete['gausslet_mp2']['active'] = {'orbitals': 2, 'integrals': True}
        complete['gausslet_mp2']['memory_mib'] = complete['gausslet_mp2'].pop('memory_mib')
        complete['numerics'] |= {'threads': 1, 'thresholds': {}}
        complete['output'] = {'directory': 'missing', 'prefix': 'p', 'inline_limit': 0}
        check(program.accepted(complete)['input'] == json.loads(json.dumps(complete), parse_float=str),
              'complete echo')
        none = program.accepted(changed(base, 'gausslet_mp2.random_vectors', 0))
        check(none['input']['gausslet_mp2']['second_step_vectors'] == 0, 'no step, no second one')
        active = program.accepted(changed(base, 'gausslet_mp2.active', {'occupation': '1e-3'}))
        check(active['input']['gausslet_mp2']['active'] == {'occupation': '1e-3', 'integrals': False},
              'echo of the active space')

        bad = 'invalid_input'
        for path_of in ('gausslet_mp2', KEY, 'gausslet_mp2.functions', 'numerics.scalar_type',
                        'gausslet_mp2.functions.0.atom', 'gausslet_mp2.functions.0.angular_momentum',
                        'gausslet_mp2.functions.0.exponents'):
            program.refused(changed(base, path_of, drop=True), bad, path_of.replace('.0.', '[0].'),
                            'Missing')
        for section in ('method', 'basis', 'symmetry'):
            program.refused(changed(base, section, {}), bad, section, 'does not use')
        for path_of in ('gausslet', 'x', 'gausslet_mp2.x', 'gausslet_mp2.functions.0.x',
                        'gausslet_mp2.active.x', 'numerics.thresholds.gausslet_residual'):
            value = base if path_of != 'gausslet_mp2.active.x' else \
                changed(base, 'gausslet_mp2.active', {'orbitals': 1})
            program.refused(changed(value, path_of, 1), bad, path_of.replace('.0.', '[0].'), 'nknown key')
        for path_of, value in (('gausslet_mp2', []), (KEY, 1), (KEY, ''), ('gausslet_mp2.functions', {}),
                               ('gausslet_mp2.functions', []), ('gausslet_mp2.functions.0', 3),
                               ('gausslet_mp2.functions.0.exponents', 3),
                               ('gausslet_mp2.functions.0.exponents', []),
                               ('gausslet_mp2.space', '3'), ('gausslet_mp2.seed', 0.5),
                               ('gausslet_mp2.active', True)):
            location = path_of.replace('.0.', '[0].')
            location = location[:-2]+'[0]' if location.endswith('.0') else location
            program.refused(changed(base, path_of, value), bad, location)
        program.refused(changed(base, 'gausslet_mp2.functions.0.exponents', [1, 0]), bad,
                        'gausslet_mp2.functions[0].exponents[1]', 'positive')
        for value in ({}, {'integrals': True}, {'orbitals': 1, 'occupation': 1}):
            program.refused(changed(base, 'gausslet_mp2.active', value), bad, 'gausslet_mp2.active',
                            'exactly one')
        program.refused(changed(base, 'gausslet_mp2.functions.0.angular_momentum', 7), 'unsupported',
                        'gausslet_mp2.functions[0].angular_momentum', 'above 6')
        program.refused(changed(changed(base, 'gausslet_mp2.random_vectors', 0),
                                'gausslet_mp2.second_step_vectors', 4), bad,
                        'gausslet_mp2.second_step_vectors', 'without random_vectors')
        # Limits from both sides. Many vectors need more memory than the default admits.
        wide = changed(base, 'gausslet_mp2.memory_mib', 2**43-1)
        orbital = changed(base, 'gausslet_mp2.active', {'orbitals': 1})
        share = changed(base, 'gausslet_mp2.active', {'occupation': 1})
        for value, path_of, inside, outside in (
                (base, 'gausslet_mp2.frozen_core', [0], [-1, 1]),
                (base, 'gausslet_mp2.space', [1, 99], [0, -1]),
                (wide, 'gausslet_mp2.random_vectors', [16, 2**24], [1, 15, -1, 2**24+1]),
                (wide, 'gausslet_mp2.second_step_vectors', [0, 4, 2**24], [1, 3, -1, 2**24+1]),
                (base, 'gausslet_mp2.seed', [0, 2**63-1], [-1, 2**63]),
                (base, 'gausslet_mp2.memory_mib', [2, 2**43-1], [0, 2**43]),
                (base, 'gausslet_mp2.functions.0.atom', [0], [-1, 1]),
                (base, 'gausslet_mp2.functions.0.angular_momentum', [0, 6], [-1]),
                (orbital, 'gausslet_mp2.active.orbitals', [1, 99], [0]),
                (share, 'gausslet_mp2.active.occupation', ['1e-9'], [0, -1])):
            for x in inside:
                program.accepted(changed(value, path_of, x), f'{path_of} {x}')
            for x in outside:
                program.refused(changed(value, path_of, x), bad, path_of.replace('.0.', '[0].'),
                                what=f'{path_of} {x}')


def damaged(source, directory, change=None, files=None):
    """A copy of a reference with a changed document; `files` changes the bytes of files, with the
    digests in the document adapted. Returns the path of the document."""
    directory.mkdir()
    for path in source.parent.glob(source.stem+'.in.gausslet_*'):
        shutil.copy(path, directory)
    value = json.loads(source.read_text(), parse_float=jsonfloat)
    if files:
        for description in g4.descriptions(value['results']):
            for part, bytes_of in files.items():
                if part in description['file']:
                    (directory/description['file']).write_bytes(bytes_of)
                    description['sha256'] = hashlib.sha256(bytes_of).hexdigest()
    if change:
        change(value)
    path = directory/source.name
    path.write_text(json.dumps(value))
    return path


class jsonfloat(float):
    """A number that keeps its text."""

    def __new__(cls, text):
        self = super().__new__(cls, text)
        self.text = text
        return self

    def __repr__(self):
        return self.text


def put(path, new):
    def change(value):
        *parents, last = path.split('.')
        for key in parents:
            value = value[int(key)] if isinstance(value, list) else value[key]
        value[int(last) if isinstance(value, list) else last] = new
    return change


def reference(program, args):
    bad, io, numerical = 'invalid_input', 'io_failure', 'numerical_failure'
    with tempfile.TemporaryDirectory() as top:
        top = Path(top)
        source = reference_of(args, 'S3', top)
        good = document(53, 'S3', source, random_vectors=16)
        # The document, then its files in the order in which they are read. A refusal keeps those before it.
        names = [r['name'] for r in program.good(good, top)['provenance']['data_files']]
        first_pair = names.index('gausslet_pair_0')
        check(names[:2] == ['mahoqc-gausslet-scf', 'gausslet_overlap_0'] and names[-1] == 'gausslet_orbitals', names)

        def recorded(found, count, what):
            check([r['name'] for r in found['provenance']['data_files']] == names[:count],
                  f'{what}: data files {found["provenance"]["data_files"]}')
        # Of the refusals below, those that come neither before the first file nor after the last one.
        counts = {'format': 1, 'no interaction': first_pair} | dict.fromkeys(
            ('counts', 'electrons', 'occupations', 'charge', 'triplet', 'other file', 'missing file', 'digest'),
            len(names)-1) | dict.fromkeys(('shape', 'levels'), len(names))
        name = source.stem+'.in'
        orbitals = (top/f'{name}.gausslet_orbitals.bin').read_bytes()
        value = json.loads(source.read_text())
        # Another state of the same basis: orbitals that solve another problem.
        changes = copy.deepcopy(g5.SETS['S3'])
        g5.SETS['other'] = changes[:2]+(changes[2] | {'core_factor': '1.1'},)+changes[3:]
        reference_of(args, 'other', top)
        others = (top/'other.in.gausslet_orbitals.bin').read_bytes()
        check(len(others) == len(orbitals) and others != orbitals, 'another run')

        def not_prepared(x):
            h = x['results']['hamiltonian']
            h['interaction'] = {'status': 'not_prepared', 'reason': 'The interaction was not prepared.',
                                'operator': None}
            h['errors']['interaction'] = None
        energy = value['results']['energy']['total']['value']
        fock = value['results']['orbitals']['spatial']['fock']['values'][0]
        spatial = 'results.orbitals.spatial'
        for number, (what, change, files, kind, part) in enumerate((
                ('schema', put('schema.name', 'mahoqc-input'), None, bad, 'schema.name: Not an output'),
                ('version', put('schema.version', 2), None, bad, 'schema.version: Another version'),
                ('program', put('provenance.program', 'mahoqc-scf'), None, bad, 'mahoqc-gausslet-scf'),
                ('status', put('status', 'error'), None, bad, 'not successful'),
                ('method', put('input.method.name', 'uhf'), None, bad, 'input.method.name'),
                ('constants', put('provenance.constants_set', 'CODATA2018'), None, bad, 'constants'),
                ('type', put('provenance.scalar_type.name', 'binary32'), None, bad, 'binary32'),
                ('bits', put('provenance.scalar_type.precision_bits', 24), None, bad, '24 bits'),
                ('outcome', put('results.solver.outcome', 'stalled'), None, bad, 'not converged'),
                ('residual', put('results.solver.residual.value', 0.5), None, bad, 'above the threshold'),
                ('no export', put('results.hamiltonian', None), None, bad, 'exported no Hamiltonian'),
                ('format', put('results.hamiltonian.format.version', 2), None, bad, 'format.version'),
                ('no interaction', not_prepared, None, bad, 'no interaction'),
                ('counts', put('results.electron_counts.n_beta', 0), None, bad, 'Not a closed shell'),
                ('electrons', lambda x: x['results'].update(electron_counts={'n_alpha': 2, 'n_beta': 2}),
                 None, bad, 'Not the electrons'),
                ('occupations', put(spatial+'.occupations', [1]), None, bad, 'occupations'),
                ('charge', put('input.system.charge', 1), None, bad, 'Not the charge'),
                ('triplet', put('input.system.multiplicity', 3), None, bad, 'Not a closed shell'),
                ('shape', put(spatial+'.coefficients.shape', [25, 5]), None, bad, 'not 125 times 1'),
                ('levels', put(spatial+'.fock.shape', [1]), None, bad, 'not 1 times 1'),
                ('other file', put(spatial+'.coefficients.file', f'{name}.gausslet_overlap_0.bin'), None,
                 bad, 'Not the file of the orbitals'),
                ('missing file', put(spatial+'.coefficients.file', 'x.gausslet_orbitals.bin'), None, io,
                 'x.gausslet_orbitals.bin'),
                ('digest', put(spatial+'.coefficients.sha256', '0'*64), None, bad, 'SHA-256'),
                ('orbitals of another run', None, {'gausslet_orbitals': others}, numerical,
                 'do not belong together'),
                ('one element', None, {'gausslet_orbitals': others[:8]+orbitals[8:]}, numerical,
                 'the orbitals are not orthonormal'),
                ('Fock matrix', put(spatial+'.fock.values', [fock+1e-6]), None, numerical,
                 'another Fock matrix'),
                ('energy', put('results.energy.total.value', energy+1e-9), None, numerical,
                 'another energy'))):
            path = damaged(source, top/f'd{number}', change, files)
            found = program.refused(changed(good, KEY, str(path)), kind, KEY, part, what)
            recorded(found, len(names) if kind == numerical else counts.get(what, 0), what)
            print(f'{what}: {found["error"]["message"]}')
        # A longer orbital with the right Fock matrix and energy is not possible; one bit in a file is.
        path = damaged(source, top/'bit')
        for quantity in ('orbitals', 'pair_0', 'gaussian_0', 'pair_records_0'):
            file = path.parent/f'{name}.gausslet_{quantity}.bin'
            data = file.read_bytes()
            for new, part in ((data[:20]+bytes([data[20] ^ 1])+data[21:], 'SHA-256'), (data[:-8], 'bytes')):
                file.write_bytes(new)
                recorded(program.refused(changed(good, KEY, str(path)), bad, KEY, part, quantity),
                         names.index(f'gausslet_{quantity}'), quantity)
            file.unlink()
            program.refused(changed(good, KEY, str(path)), io, KEY, quantity, quantity)
            file.write_bytes(data)
        check(program.accepted(changed(good, KEY, str(path))), 'the restored copy')
        # Documents that are none.
        text = source.read_text()
        for what, new, kind, part in (('cut', text[:900], bad, 'line '), ('empty', '', bad, 'line 1'),
                                      ('list', '[]', bad, 'Not an output document')):
            path = top/f'{what}.json'
            path.write_text(new)
            program.refused(changed(good, KEY, str(path)), kind, KEY, part, what)
        for path in (top/'nothing.json', top):
            program.refused(changed(good, KEY, str(path)), io, KEY, 'Not a readable regular file')
        # Another molecule.
        for what, new, location in (
                ('place', changed(good, 'system.geometry.atoms.0.position', [0, 0, '1e-300']),
                 'system.geometry'),
                ('element', changed(changed(good, 'system.geometry.atoms.0.element', 'Li'),
                                    'system.charge', 1), 'system.geometry'),
                ('nuclei', changed(changed(good, 'system.geometry.atoms', [
                    {'element': 'H', 'position': [0, 0, 0]}, {'element': 'H', 'position': [0, 0, 1]}]),
                    'system.charge', 0), 'system.geometry')):
            recorded(program.refused(new, bad, location, 'reference', what), len(names), what)
        beryllium = {'S': ([('Be', 0)], [(0, 3.7), (0, 2), (0, 1)], g5.SETS['S3'][2], [], ())}
        g5.SETS['Be'] = beryllium['S']
        path = reference_of(args, 'Be', top)
        value = document(53, 'Be', path, functions=[{'atom': 0, 'angular_momentum': 0, 'exponents': [1]}])
        program.refused(changed(value, 'system.charge', 2), bad, 'system.charge', 'not that of the reference, 0')
        # Another scalar type, by the real program.
        program.refused(changed(good, 'numerics.scalar_type', 'binary32'), bad, KEY,
                        'Computed in binary64; the scalar type of this run is binary32')


def errors(program, args):
    bad, numerical = 'invalid_input', 'numerical_failure'
    with tempfile.TemporaryDirectory() as top:
        path = reference_of(args, 'S9', top)
        base = document(53, 'S9', path, random_vectors=16)
        s8 = document(53, 'S8', reference_of(args, 'S8', top), random_vectors=16)
        p = {'atom': 0, 'angular_momentum': 1, 'exponents': ['0.4']}
        hydrogen = changed(base, 'system', {'geometry': {'atoms': [{'element': 'H', 'position': [0, 0, 0]}]},
                                            'charge': 0, 'multiplicity': 2})
        long = {'atom': 0, 'angular_momentum': 6, 'exponents': [1]*2000}
        huge = {'atom': 0, 'angular_momentum': 6, 'exponents': [1]*200}
        for what, value, kind, location, part in (
                ('open shell', hydrogen, bad, 'system.multiplicity', 'Not a closed shell'),
                ('zero at the sites', changed(base, 'gausslet_mp2.functions',
                                              [{'atom': 0, 'angular_momentum': 1, 'exponents': ['1e6']}]),
                 bad, 'gausslet_mp2.functions', 'No independent virtual function'),
                ('set of three', changed(changed(base, 'gausslet_mp2.functions', [p]),
                                         'gausslet_mp2.space', 2), bad, 'gausslet_mp2.space',
                 'first set of equal occupations'),
                ('active set of three', changed(changed(base, 'gausslet_mp2.functions', [p]),
                                                'gausslet_mp2.active', {'orbitals': 2}), bad,
                 'gausslet_mp2.active.orbitals', 'first set of equal occupations'),
                ('occupation', changed(base, 'gausslet_mp2.active', {'occupation': 3}), bad,
                 'gausslet_mp2.active.occupation', 'No virtual orbital is kept'),
                ('level below', changed(s8, 'gausslet_mp2.functions', [p]), numerical, None,
                 'Lowest virtual level'),
                ('level below, seen by the step', s8, numerical, None, 'below the occupied ones'),
                ('memory', changed(changed(base, 'gausslet_mp2.functions', [long]),
                                   'gausslet_mp2.memory_mib', 1), bad, 'gausslet_mp2.memory_mib',
                 'above the limit of 1048576 bytes'),
                ('integrals', changed(changed(base, 'gausslet_mp2.functions', [huge]),
                                      'gausslet_mp2.active', {'orbitals': 400, 'integrals': True}), bad,
                 'gausslet_mp2.memory_mib', 'above the limit'),
                ('integrals of an occupation', changed(changed(base, 'gausslet_mp2.functions', [huge]),
                                                       'gausslet_mp2.active',
                                                       {'occupation': 1, 'integrals': True}), bad,
                 'gausslet_mp2.memory_mib', 'above the limit'),
                ('vectors', changed(base, 'gausslet_mp2.random_vectors', 2**24), bad, 'gausslet_mp2.memory_mib',
                 'above the limit'),
                ('directory', changed(base, 'output.directory', 'missing'), 'io_failure',
                 'output.directory', '')):
            begin = time.monotonic()
            found = program.refused(value, kind, location, part, what)
            check(time.monotonic()-begin < 5, f'{what} is refused late')
            print(f'{what}: {found["error"]["message"]}')
        check('reference_residual' in program.refused(changed(s8, 'gausslet_mp2.functions', [p]),
                                                      numerical, None)['thresholds'], 'thresholds')
        # The number of functions that binary32 admits, judged after the memory and before the determinant.
        (Path(top)/'binary32').mkdir()
        single = argparse.Namespace(**vars(args) | {'bits': 24})
        many = document(24, 'S9', reference_of(single, 'S9', Path(top)/'binary32'), random_vectors=0)
        shell = 'gausslet_mp2.functions.0.exponents'
        many['gausslet_mp2']['functions'] = [{'atom': 0, 'angular_momentum': 0, 'exponents': [1]*2**14}]
        program.refused(many, bad, 'gausslet_mp2.memory_mib', 'above the limit')
        many['gausslet_mp2']['memory_mib'] = 2**43-1
        found = program.refused(many, 'unsupported', 'gausslet_mp2.functions', 'Too many virtual functions')
        check('reference_residual' not in found['thresholds'], 'the number of functions is refused late')
        program.accepted(changed(many, shell, [1]*(2**14-1)))
        # Steep functions are zero at all sites but one, and counted.
        with tempfile.TemporaryDirectory() as directory:
            many = changed(base, 'gausslet_mp2.functions.0.exponents', ['0.5', 3, 3, '1e6'])
            many['gausslet_mp2']['functions'].append({'atom': 0, 'angular_momentum': 1, 'exponents': ['1e6']})
            output = program.good(many, directory)
            space = output['results']['space']
            check(space['given'] == 10 and space['occupied'] == 3 and space['dependent'] >= 1 and
                  space['independent'] == 7-space['dependent'], space)
            check(output['warnings'] and output['warnings'][0].startswith('One step leaves about '),
                  output['warnings'])
            magnitude = float(output['results']['step']['left']['magnitude']['value'])
            check(magnitude > 5e-5, magnitude)
            # Without a second step nothing judges the space, and without a step there is none.
            for change, kind in (({'second_step_vectors': 0}, 'one_step'), ({'random_vectors': 0}, 'space')):
                output = program.good(changed(base, 'gausslet_mp2', base['gausslet_mp2'] | change), directory)
                results = output['results']
                check(output['warnings'] == [] and results['energy']['kind'] == kind and
                      results['not_estimated'][-1] == 'virtual_space', results['not_estimated'])
                check((results['step'] is None) == (kind == 'space'), 'step')
                check(kind == 'space' or results['step']['left'] is None, 'left')
            check('random_vectors is 0' in results['energy']['reason'], results['energy'])
        # On standard input a prefix is needed for files only.
        for more, status in (({}, 0), ({'active': {'orbitals': 1}}, 1)):
            value = changed(base, 'gausslet_mp2', base['gausslet_mp2'] | more)
            done = subprocess.run([program.path, '-'], input=json.dumps(value), capture_output=True, text=True)
            check(done.returncode == status, done.stdout)
            if status:
                check(json.loads(done.stdout)['error']['location'] == 'output.prefix', done.stdout)


def replay(program, args):
    with tempfile.TemporaryDirectory() as top:
        first, second = (Path(top)/name for name in ('first', 'second'))
        for path in (first, second):
            (path/'files').mkdir(parents=True)
        # A relative path beside the input, and a geometry in angstrom from a file.
        g5.SETS['zero'] = ([('He', 0)],)+g5.SETS['S3'][1:]
        source = reference_of(args, 'zero', first)
        for path in first.glob('zero*'):
            shutil.copy(path, second)
        value = document(53, 'zero', source.name, random_vectors=20, space=8,
                         active={'occupation': '1e-4', 'integrals': True})
        value['system']['geometry'] = {'file': 'he.xyz'}
        value['output'] = {'directory': 'files', 'prefix': 'he'}
        (first/'he.xyz').write_text('1\nHe\nHe 0 0 0.0\n')
        output = program.good(value, first)
        again = program.good(json.loads(json.dumps(output['input'])), second)
        check(without_run(again) == without_run(output), 'the echo gives another document')
        files = contents(first/'files')
        check(sorted(files) == ['he.gausslet_active_one_body.bin', 'he.gausslet_active_orbitals.bin',
                                'he.gausslet_active_rotation.bin', 'he.gausslet_active_two_body.bin'] and
              files == contents(second/'files'), 'the echo gives other files')
        occupations = [float(x) for x in output['results']['active_space']['occupations']]
        kept = output['results']['active_space']['active']
        check(0 < kept < len(occupations) and occupations[kept-1] >= 1e-4 > occupations[kept],
              'cut by the occupation')
        # Digests of the document and of its files.
        records = output['provenance']['data_files']
        check(len(records) == 8 and {r['kind'] for r in records[1:]} == {'gausslet_reference_file'} and
              records[0]['kind'] == 'gausslet_reference', records)
        for record in records:
            data = (first/record['file']).read_bytes()
            check(hashlib.sha256(data).hexdigest() == record['sha256'], record)
        check(records[1]['name'] == 'gausslet_overlap_0' and records[-1]['name'] == 'gausslet_orbitals', records)
        # Another seed: another random number, the same space.
        other = program.good(changed(value, 'gausslet_mp2.seed', 2), first)['results']
        results = output['results']
        check(other['space'] == results['space'] and other['energy']['space'] == results['energy']['space']
              and other['step']['lowering'] != results['step']['lowering'], 'seed')


def failures(program, args):
    with tempfile.TemporaryDirectory() as top, tempfile.TemporaryDirectory() as directory:
        value = document(53, 'S3', reference_of(args, 'S3', top), random_vectors=16,
                         active={'orbitals': 4, 'integrals': True})
        program.good(value, directory)
        before = contents(directory)
        check(len(before) == 4, sorted(before))
        other = changed(value, 'gausslet_mp2.functions.0.exponents', ['0.6', 3])

        def limited():
            signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
            size = max(len(x) for x in before.values())
            resource.setrlimit(resource.RLIMIT_FSIZE, (size-1, size-1))
        error = program.run(other, directory, preexec_fn=limited).get('error')
        check(error and (error['kind'], error['location']) == ('io_failure', 'output.directory') and
              contents(directory) == before, f'full disk: {error}')
        # A final name that cannot be taken: an error, and no temporary file stays.
        name = Path(directory)/'input.gausslet_active_two_body.bin'
        name.unlink()
        name.mkdir()
        (name/'x').write_text('')
        error = program.run(other, directory)['error']
        check((error['kind'], error['location']) == ('io_failure', 'output.directory') and
              not [p for p in os.listdir(directory) if 'partial' in p], error)


class Specification:
    program, scalar_tags = 'mahoqc-gausslet-mp2', []


def harness(program, args):
    """tools/mahoqc_regression/gausslet_mp2_checks.py."""
    scalar = exact.parse_scalar_tag('mpfr-256' if args.bits == 256 else g5.TYPES[args.bits])
    number = jsontext.JsonNumber
    with tempfile.TemporaryDirectory() as directory:
        value = document(args.bits, 'S9', reference_of(args, 'S9', directory), random_vectors=16, space=4,
                         active={'orbitals': 1, 'integrals': True})
        program.good(value, directory)
        path = Path(directory)/'output.json'
        path.write_text(program.text)
        output = jsontext.load_file(path)
        a_case = Case('gausslet-mp2-test', Path(directory),
                      jsontext.load_file(Path(directory)/'input.json'), Specification, None, 'G5')

        def verdict(change=None):
            found = copy.deepcopy(output)
            if change:
                change(found)
            try:
                return first_difference(found['input'], expected_echo(a_case, scalar, output=found))
            except DocumentError as error:
                return str(error)
        check(verdict() is None, f'a good output is refused: {verdict()}')
        results = output['results']
        space = results['energy']['space']
        for path, new, part in (
                ('input.gausslet_mp2.seed', number('2'), 'seed'),
                ('input.gausslet_mp2.second_step_vectors', number('9'), 'second_step_vectors'),
                ('input.gausslet_mp2.active.integrals', False, 'integrals'),
                ('input.gausslet_mp2.memory_mib', number('1'), 'memory_mib'),
                ('results.energy.correlation', space, 'correlation is not the sum'),
                ('results.energy.total', space, 'total is not the sum'),
                ('results.energy.kind', 'space', 'kind'),
                ('results.same_spin', space, 'spin'),
                ('results.pairs.0.singlet.space', results['step']['lowering'], 'pairs'),
                ('results.pairs.0.singlet.step', space, 'pairs'),
                ('results.step.lowering', space, 'lowering'),
                ('results.step.seed', number('2'), 'seed'),
                ('results.step.left.magnitude', results['step']['lowering'], 'magnitude'),
                ('results.space.kept', number('9'), 'functions'),
                ('results.active_space.two_body', None, 'two_body'),
                ('results.active_space.orbitals.shape', [number('27'), number('2')], 'shape'),
                ('results.memory.planned_bytes', number('0'), 'memory'),
                ('provenance.data_files', [], 'reference')):
            found = verdict(put(path, new))
            check(found is not None and part in found, f'{path}: {found}')


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    modes = {f.__name__: f for f in (direct, whole, keys, reference, errors, replay, failures, harness)}
    parser.add_argument('mode', choices=modes)
    parser.add_argument('mp2', help='mahoqc-gausslet-mp2')
    parser.add_argument('program', help='mahoqc-gausslet-scf')
    parser.add_argument('probe', help='test_gausslet_mp2')
    parser.add_argument('bits', type=int, choices=g5.TYPES)
    parser.add_argument('sets', nargs='*', help='for `direct`')
    args = parser.parse_args()
    modes[args.mode](g4.Program(args.mp2), args)


if __name__ == '__main__':
    main()
