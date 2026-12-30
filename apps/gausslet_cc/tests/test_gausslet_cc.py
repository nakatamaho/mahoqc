#!/usr/bin/env python3
"""mahoqc-gausslet-cc as a process (docs/verification/gausslet-cc.md, "Part B").

  direct SET...  every energy, the ratio and all other numbers equal those of the module in every bit: the
                 probe test_gausslet_cc of part A makes the same calculation from the same reference
  cases          the four cases of what the run of the active space knows of the whole basis
  keys           defaults in the echo, limits, unknown, missing and wrong keys, refused sections
  space          a document of the active space or its reference that is damaged, exchanged or foreign
  rotation       occupied orbitals turned within a degenerate space, and within others
  errors         refusals and failures that depend on the space, the solver or the size; both warnings
  replay         the echoed input gives the same document; paths; the seed
  harness        the checks of the regression harness accept outputs and refuse changed ones

The sets and their references are those of tools/symbolic/mp2_gausslet.py.
"""
import argparse
import copy
import hashlib
import json
import shutil
import sys
import tempfile
import time
from array import array
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
for place in ('tools/symbolic', 'tools', 'apps/gausslet_scf/tests', 'apps/gausslet_mp2/tests'):
    sys.path.insert(0, str(ROOT/place))
import mp2_gausslet as g5  # noqa: E402
import test_gausslet_mp2 as mp2  # noqa: E402
import test_gausslet_scf as g4  # noqa: E402
from mahoqc_regression import exact, jsontext  # noqa: E402
from mahoqc_regression.documents import DocumentError, first_difference  # noqa: E402
from mahoqc_regression.tree import Case, expected_echo  # noqa: E402

changed, without_run, put = g4.changed, g4.without_run, mp2.put
KEY = 'gausslet_cc.space'
# Functions that span all 26 empty orbitals of S9.
ALL_OF_S9 = [{'atom': 0, 'angular_momentum': l, 'exponents': x} for l, x in (
    (0, ['0.3', 2, 9, 40]), (1, ['0.3', 2]), (2, ['0.3', 2, 9]), (3, ['0.3', 2]),
    (4, ['0.3', 2]), (5, ['0.3']), (6, ['0.3']))]


def check(good, message):
    if not good:
        raise SystemExit(f'test_gausslet_cc: {message}')


def space_of(args, name, directory, orbitals, output='space.json', reference=None, **more):
    """A run of mahoqc-gausslet-mp2 with an active space; the path of its document."""
    reference = reference or g5.export(args, name, directory)
    value = mp2.document(args.bits, name, reference, **(
        {'random_vectors': 32, 'active': {'orbitals': orbitals, 'integrals': True}} | more))
    value['output'] = {'prefix': Path(output).stem}
    program = g4.Program(args.mp2)
    program.good(value, directory, name=f'{Path(output).stem}-input.json')
    path = Path(directory)/output
    path.write_text(program.text)
    return path


def document(bits, name, space, **more):
    value = mp2.document(bits, name, 'x')
    del value['gausslet_mp2']
    return {k: v for k, v in value.items() if k != 'numerics'} | {
        'gausslet_cc': {'space': str(space)} | more, 'numerics': value['numerics']}


# Bits against the module ---------------------------------------------------------------------------

def compare(program, args, name, value, directory, space):
    """Runs the program and the probe. Returns the results."""
    found = program.good(value, directory)
    path = Path(directory)/'output.json'
    path.write_text(program.text)
    x = mp2.Compare(path, args.bits)
    given = jsontext.load_file(space)
    before = mp2.Compare(space, args.bits)
    results, asked = given['results'], given['input']['gausslet_mp2']
    probe = g5.Probe(args.probe, args.bits)
    reference = Path(asked['reference'])

    def text(v):  # exact dyadic
        v = before.plain(v)
        return f'{v.numerator:b}p{1-v.denominator.bit_length()}' if v >= 0 else \
            f'-{-v.numerator:b}p{1-v.denominator.bit_length()}'
    n_o = int(probe.good(f'read {reference}').words[2])
    answer = probe.good('reference 0 1p10')  # its residual, levels and rotation, columns with their length
    answer.numbers(1+n_o)
    rotation = [answer.word() for _ in range(n_o) for _ in range(answer.count())]
    shells = asked['functions']
    probe.good('functions '+f'{len(shells)} '+' '.join(
        f'{s["atom"].text} {s["angular_momentum"].text} {len(s["exponents"])} '+' '.join(map(text, s['exponents']))
        for s in shells))
    probe.good('space 0')
    kept = int(results['space']['kept'].text)
    if kept < int(results['space']['independent'].text):
        probe.good(f'cut 0 count {asked["space"].text}')
    probe.good(f'cut 0 count {asked["active"]["orbitals"].text}')
    # The canonical orbitals by the rotation of the run before, and, by twice the other sign, the space
    # again from its vectors alone, as the program does both.
    probe.good(f'rotated 0 1p10 {" ".join(rotation)}')
    probe.good('cc-change sign 0 0')
    probe.good('cc-change sign 0 0')
    model = found['input']['gausslet_cc']['model']
    answer = mp2.Words(probe.good(f'cc-solve {int(model == "ccsd(t)")}'))
    singles, same, opposite, active, diagnostic, triples, residual, threshold = answer.numbers(8)
    for path_of, number in (('active_space.singles', singles), ('active_space.same_spin', same),
                            ('active_space.opposite_spin', opposite), ('energy.active_space', active),
                            ('t1_diagnostic', diagnostic), ('solver.residual', residual)):
        x.equal(f'results.{path_of}', number)
    x.equal('thresholds.cc_residual', threshold)
    x.equal('results.solver.iterations', answer.count())
    if answer.count():
        x.equal('results.triples.correction', triples)

    step, whole = results['step'], '0'
    if step is not None:
        whole = f'1 {text(results["energy"]["correlation"]["value"])} {text(step["standard_deviation"]["value"])}'
    elif 'all empty orbitals' in results['energy']['reason']:
        whole = f'1 {text(results["energy"]["correlation"]["value"])} 0p0'
    seed, vectors = (found['input']['gausslet_cc'][k] for k in ('seed', 'random_vectors'))
    answer = mp2.Words(probe.good(f'cc-energy {whole} {seed} {vectors}'))
    outside, resolved = answer.count(), answer.count()
    active, remainder, doubles, singles, correlation, deviation, left = answer.numbers(7)
    kind = ('whole_basis', 'whole_active', 'active_space')[outside]
    energy = found['results']['energy']
    check(energy['kind'] == kind, energy)
    x.equal('results.energy.active_space', active)
    x.equal('results.energy.correlation', correlation)
    if kind == 'active_space':
        check(energy['outside'] is energy['singles_outside'] is energy['outside_resolved'] is None, energy)
    else:
        x.equal('results.energy.outside', doubles)
        x.equal('results.energy.singles_outside', singles)
    if kind != 'whole_basis':
        check(all(found['results'][k] is None for k in ('ratio', 'standard_deviation', 'left', 'singles')) and
              answer.at == len(answer.words), kind)
    else:
        check(energy['outside_resolved'] == bool(resolved), 'resolved')
        x.equal('results.standard_deviation', deviation)
        x.equal('results.left', left)
        x.equal('results.singles.error_estimate', answer.numbers(2)[1])
        for i in range(n_o):
            x.equal(f'results.singles.orbitals.{i}.iterations', answer.count())
            for key, number in zip(('residual', 'residual_limit'), answer.numbers(2)):
                x.equal(f'results.singles.orbitals.{i}.{key}', number)
        for path_of, number in zip(('length', 'length_second_order', 'value', 'standard_deviation', 'lowering',
                                    'lowering_second_order', 'residual_in_space.largest',
                                    'residual_in_space.limit'), answer.numbers(8)):
            x.equal(f'results.ratio.{path_of}', number)
        for count in (8, int(vectors)):
            check(answer.count() == count, 'number of vectors')
            for _ in range(2*count):
                answer.sample(n_o*(n_o+1)//2)
        check(answer.at == len(answer.words), 'more words')
    probe.close()
    # The total contains the energy of the reference.
    record = json.loads(reference.read_text(), parse_float=str)['results']['energy']['total']['value']
    x.equal('results.energy.reference', x.plain(record))
    total = x.plain(record)+correlation
    check(abs(x.plain(x.at('results.energy.total')['value'])-total) <= abs(total)*Fraction(1, 2**(args.bits-1)),
          'total energy')
    # That of the space again, against the one of the run before: rounding.
    recorded, again = (y.plain(y.at(p)['value']) for y, p in (
        (before, 'results.active_space.correlation'), (x, 'results.second_order.active_space')))
    print(f'{name}: {x.done} numbers equal, {kind}; {float(1000*correlation):.6f} mEh; second-order energy '
          f'again within {float(abs(again-recorded)*2**(args.bits-1)):.2g} eps')
    return found['results']


def direct(program, args):
    for name in args.sets:
        with tempfile.TemporaryDirectory() as directory:
            active = {'S1': 9, 'S2': 8, 'S3': 6, 'S4': 4, 'S8n': 4, 'S9': 4}[name]
            space = space_of(args, name, directory, active, seed=5)
            triples = name in ('S4', 'S8n')
            value = document(args.bits, name, space, seed=3, random_vectors=64 if name in ('S1', 'S2') else 12,
                             model='ccsd(t)' if triples else 'ccsd')
            results = compare(program, args, name, value, directory, space)
            check(results['energy']['kind'] == 'whole_basis', results['energy'])
            check(('triples_outside' in results['not_estimated']) == triples and
                  (not triples or float(results['triples']['correction']['value']) != 0), results['triples'])


def cases(program, args):
    """The table of the design: with a step or the whole space first, a smaller or the whole active space."""
    with tempfile.TemporaryDirectory() as directory:
        reference = g5.export(args, 'S9', directory)
        whole = {'reference': reference, 'functions': ALL_OF_S9}
        for what, active, more, kind, names in (
                ('with a step', 4, {'reference': reference}, 'whole_basis', []),
                ('a step without a second one', 4, {'reference': reference, 'second_step_vectors': 0},
                 'whole_basis', ['second_order_step']),
                ('whole space, smaller active one', 9, whole, 'whole_basis', []),
                ('whole active space', 26, whole, 'whole_active', []),
                ('no step', 4, {'reference': reference, 'random_vectors': 0}, 'active_space',
                 ['virtual_space'])):
            space = space_of(args, 'S9', directory, active, **more)
            value = document(args.bits, 'S9', space, random_vectors=64, model='ccsd(t)')
            results = compare(program, args, what, value, directory, space)
            energy, second = results['energy'], results['second_order']
            check(energy['kind'] == kind and results['not_estimated'][4:] == names, results['not_estimated'])
            # Two electrons have no triples, so none are missing.
            check(float(results['triples']['correction']['value']) == 0, results['triples'])
            if what.startswith('whole'):
                check(float(second['standard_deviation']['value']) == float(second['left']['value']) == 0, second)
            if kind == 'whole_active':
                check('nothing is outside' in energy['reason'] and energy['correlation'] == energy['active_space'] and
                      float(energy['outside']['value']) == float(energy['singles_outside']['value']) == 0, energy)
            if kind == 'active_space':
                check('made no step' in energy['reason'] and second['whole_basis'] is None, energy)
        # No vectors for the ratio: the active space alone, whatever the run before had.
        space = space_of(args, 'S9', directory, 4, reference=reference)
        value = document(args.bits, 'S9', space, random_vectors=0)
        energy = compare(program, args, 'no vectors', value, directory, space)['energy']
        check(energy['kind'] == 'active_space' and 'random_vectors is 0' in energy['reason'], energy)


# The other tests: S9 -------------------------------------------------------------------------------

def keys(program, args):
    with tempfile.TemporaryDirectory() as top:
        base = document(53, 'S9', space_of(args, 'S9', top, 4))
        echo = program.accepted(base)['input']
        expected = {'space': base['gausslet_cc']['space'], 'model': 'ccsd', 'random_vectors': 16, 'seed': 1,
                    'max_iterations': 100, 'diis_size': 8, 'memory_mib': 16384}
        check(echo['gausslet_cc'] == expected and list(echo['gausslet_cc']) == list(expected),
              f'echo {echo["gausslet_cc"]}')
        check(list(echo) == ['schema', 'system', 'gausslet_cc', 'numerics', 'output'], 'order')
        complete = changed(base, 'gausslet_cc', expected | {
            'model': 'ccsd(t)', 'random_vectors': 9, 'seed': 0, 'max_iterations': 40, 'diis_size': 3,
            'memory_mib': 99})
        complete['numerics'] |= {'threads': 1, 'thresholds': {}}
        complete['output'] = {'directory': 'missing', 'prefix': 'p', 'inline_limit': 0}
        check(program.accepted(complete)['input'] == json.loads(json.dumps(complete), parse_float=str),
              'complete echo')

        bad = 'invalid_input'
        for path_of in ('gausslet_cc', KEY, 'numerics.scalar_type'):
            program.refused(changed(base, path_of, drop=True), bad, path_of, 'Missing')
        for section in ('method', 'basis', 'symmetry'):
            program.refused(changed(base, section, {}), bad, section, 'does not use')
        for path_of in ('gausslet', 'gausslet_mp2', 'cc', 'gausslet_cc.x', 'gausslet_cc.frozen_core',
                        'numerics.thresholds.cc_residual'):
            program.refused(changed(base, path_of, 1), bad, path_of, 'nknown key')
        for path_of, value in (('gausslet_cc', []), (KEY, 1), (KEY, ''), (KEY, 'a\0b'), ('gausslet_cc.model', 1),
                               ('gausslet_cc.model', 'CCSD'), ('gausslet_cc.model', 'ccsdt'),
                               ('gausslet_cc.seed', 0.5), ('gausslet_cc.random_vectors', '16')):
            program.refused(changed(base, path_of, value), bad, path_of)
        wide = changed(base, 'gausslet_cc.memory_mib', 2**43-1)
        for key, inside, outside in (
                ('model', ['ccsd', 'ccsd(t)'], []),
                ('random_vectors', [0, 8, 2**24], [1, 7, -1, 2**24+1]), ('seed', [0, 2**63-1], [-1, 2**63]),
                ('max_iterations', [2, 2**63-1], [1, -1]), ('diis_size', [0, 8], [-1, 9]),
                ('memory_mib', [1, 2**43-1], [0, 2**43])):
            for x in inside:
                program.accepted(changed(wide, f'gausslet_cc.{key}', x), f'{key} {x}')
            for x in outside:
                program.refused(changed(wide, f'gausslet_cc.{key}', x), bad, f'gausslet_cc.{key}', what=f'{key} {x}')


class Copies:
    """Copies of a run of the active space and of its reference with changes in either."""

    def __init__(self, top, space, to=None):
        self.top, self.space, self.to, self.count = Path(top), space, Path(to or top), 0

    def make(self, change=None, files=None, export=None):
        """`change` edits the document of the space, `files` its files with adapted digests; `export` gets the
        path of the copied reference."""
        self.count += 1
        directory = self.to/f'copy{self.count}'
        directory.mkdir(parents=True)
        for path in self.top.glob('*.gausslet_*'):
            shutil.copy(path, directory)
        value = json.loads(self.space.read_text(), parse_float=mp2.jsonfloat)
        reference = self.top/value['input']['gausslet_mp2']['reference']
        shutil.copy(reference, directory)
        value['input']['gausslet_mp2']['reference'] = reference.name
        for key, new in (files or {}).items():
            node = value['results']['active_space'][key]
            path = directory/node['file']
            data = new(path.read_bytes())
            path.write_bytes(data)
            node['sha256'] = hashlib.sha256(data).hexdigest()
        if change:
            change(value)
        if export:
            export(directory/reference.name)
        (directory/'space.json').write_text(json.dumps(value))
        return directory/'space.json'


def doubles(edit):
    """An edit of the numbers of a file in binary64."""
    def new(data):
        x = array('d', data)
        edit(x)
        return x.tobytes()
    return new


def negated(first, last, step=1):
    def edit(x):
        for k in range(first, last, step):
            x[k] = -x[k]
    return doubles(edit)


def scaled(place=None):
    """One number, the largest without a place."""
    def edit(x):
        x[max(range(len(x)), key=lambda k: abs(x[k])) if place is None else place] *= 1.001
    return doubles(edit)


def space(program, args):
    bad, io, numerical = 'invalid_input', 'io_failure', 'numerical_failure'
    with tempfile.TemporaryDirectory() as top:
        top = Path(top)
        source = space_of(args, 'S9', top, 4)
        copies = Copies(top, source)
        good = document(53, 'S9', source)
        names = [r['name'] for r in program.good(good, top)['provenance']['data_files']]
        own = ['mahoqc-gausslet-mp2']+[f'gausslet_active_{x}' for x in ('orbitals', 'rotation', 'one_body', 'two_body')]
        check(names[:7] == own+['mahoqc-gausslet-scf', 'gausslet_overlap_0'] and names[-1] == 'gausslet_orbitals',
              names)
        program.good(changed(good, KEY, str(copies.make())), top)

        def refused(what, path, kind, part, count, location=KEY, value=good):
            found = program.refused(changed(value, KEY, str(path)), kind, location, part, what)
            check([r['name'] for r in found['provenance']['data_files']] == names[:count],
                  f'{what}: data files {found["provenance"]["data_files"]}')
            print(f'{what}: {found["error"]["message"]}')
        active = 'results.active_space'
        for what, change, part, count in (
                ('schema', put('schema.name', 'x'), 'schema.name: Not an output document', 0),
                ('version', put('schema.version', 2), 'Another version', 0),
                ('program', put('provenance.program', 'mahoqc-cc'), 'Not an output document of mahoqc-gausslet-mp2', 0),
                ('status', put('status', 'error'), 'not successful', 0),
                ('type', put('provenance.scalar_type.name', 'binary32'), 'Computed in binary32', 0),
                ('bits', put('provenance.scalar_type.precision_bits', 24), '24 bits', 0),
                ('constants', put('provenance.constants_set', 'CODATA2018'), 'constants', 0),
                ('no active space', put(active, None), 'wrote no active space', 0),
                ('no integrals', put(active+'.two_body', None), 'wrote no integrals', 0),
                ('frozen core', put(active+'.frozen', 1), 'frozen core', 0),
                ('electrons', put(active+'.occupied', 2), 'Not the electrons', 0),
                ('number of orbitals', put(active+'.active', 3), 'Not the shape of the active orbitals', 0),
                ('order of the integrals', put(active+'.order', None), 'active_space.order', 0),
                ('another order', put(active+'.order', 'pq|rs'), 'Another order of the integrals', 0),
                ('no record', put('provenance.data_files', []), 'No record of the reference', 0),
                ('length', put(active+'.orbitals.shape', [26, 4]), 'orbitals', 1),
                ('rotation', put(active+'.rotation.shape', [1]), 'not 1 times 1', 3),
                ('one-body', put(active+'.one_body.shape', [25]), 'not 5 times 5', 4),
                ('number of integrals', put(active+'.two_body.shape', [60, 2]), 'two', 5),
                ('another quantity', put(active+'.one_body.file', 'space.gausslet_active_rotation.bin'),
                 'Not the file of this quantity', 3),
                ('digest', put(active+'.orbitals.sha256', '0'*64), 'SHA-256', 1),
                ('digest of the reference', put('provenance.data_files.0.sha256', '0'*64),
                 'Not the reference of the run', 5)):
            refused(what, copies.make(change), bad, part, count)
        # Fewer integrals than the orbitals need, with the right digest.
        def shorter(value):
            value['results']['active_space']['two_body']['shape'] = [119]
        refused('fewer integrals', copies.make(shorter, {'two_body': lambda x: x[:-8]}), bad,
                'Number of the packed integrals', 5)

        # One bit, a missing end and a missing file, of both documents.
        for quantity, count in [(f'gausslet_{x}', names.index(f'gausslet_{x}')) for x in (
                'active_orbitals', 'active_rotation', 'active_one_body', 'active_two_body', 'orbitals', 'pair_0')]:
            path = copies.make()
            file = next(path.parent.glob(f'*.{quantity}.bin'))
            data = file.read_bytes()
            for new, part in ((data[:3]+bytes([data[3] ^ 1])+data[4:], 'SHA-256'), (data[:-8], 'bytes')):
                file.write_bytes(new)
                refused(quantity, path, bad, part, count)
            file.unlink()
            refused(quantity, path, io, quantity, count)
        # Another run of the reference, which is good by itself, and none.
        other = Path(g5.export(args, 'S3', top))
        refused('another reference', copies.make(export=lambda p: shutil.copy(other, p)), bad,
                'Not the reference of the run', 5)
        refused('a byte more', copies.make(export=lambda p: p.write_text(p.read_text()+' ')), bad,
                'Not the reference of the run', 5)
        refused('no reference', copies.make(export=Path.unlink), io, 'Not a readable regular file', 5)
        for what, text, part in (('cut', source.read_text()[:900], 'line '), ('list', '[]', 'Not an output document')):
            (top/f'{what}.json').write_text(text)
            refused(what, top/f'{what}.json', bad, part, 0)
        refused('nothing', top/'nothing.json', io, 'Not a readable regular file', 0)
        refused('the reference itself', other, bad, 'Not an output document of mahoqc-gausslet-mp2', 0)
        # By real runs: a frozen core, no integrals, no active space, another type.
        for what, name, more, part in (
                ('frozen', 'S8n', {'frozen_core': 1}, 'frozen core'),
                ('without integrals', 'S9', {'active': {'orbitals': 2}, 'reference': top/'S9.json'},
                 'wrote no integrals')):
            path = space_of(args, name, top, 1, output=f'{what.split()[0]}.json', random_vectors=0, **more)
            refused(what, path, bad, part, 0, value=document(53, name, path))
        refused('another type', source, bad, 'Computed in binary64; the scalar type of this run is binary32', 0,
                value=changed(good, 'numerics.scalar_type', 'binary32'))
        # Another molecule than that of the files.
        everything = len(names)
        refused('place', source, bad, 'reference', everything, 'system.geometry',
                changed(good, 'system.geometry.atoms.0.position', [0, 0, '1e-300']))
        refused('charge', source, bad, 'reference', everything, 'system.geometry',
                changed(changed(good, 'system.geometry.atoms.0.element', 'Li'), 'system.charge', 1))

        # Files with adapted digests that do not belong together, seen by numbers only.
        sites, m = 27, 5
        for what, files, change, part in (
                ('sign of an orbital', {'orbitals': negated(0, sites)}, None, 'Integrals do not belong'),
                ('not orthonormal', {'orbitals': scaled()}, None, 'orthonormal'),
                ('sign of the rotation', {'rotation': negated(0, 1)}, None, 'Integrals do not belong'),
                ('no rotation', {'rotation': scaled()}, None, 'Rotation of the occupied orbitals is not orthogonal'),
                ('one-body', {'one_body': scaled(m*m-1)}, None, 'Integrals do not belong'),
                ('first integral', {'two_body': scaled(0)}, None, 'Integrals do not belong'),
                ('last integral', {'two_body': scaled(119)}, None, 'Integrals do not belong'),
                ('second-order energy', None, lambda x: put(active+'.correlation.value', float(
                    x['results']['active_space']['correlation']['value'])+1e-9)(x),
                 'second-order energy of the active space is not the recorded one')):
            refused(what, copies.make(change, files), numerical, part, everything)


def rotation(program, args):
    """Occupied orbitals that another diagonalization could have given: those of two far atoms, turned within
    their degenerate space together with the integrals. The energies stay; for levels that differ it is refused."""
    g5.SETS['far'] = ([('He', 0), ('He', 100)], [(0, 2), (1, 2), (0, 1), (1, 1)],
                      {'core_factor': 3, 'spacing': 50, 'box': {'margin': 2},
                       'coulomb_sum': {'tolerance': '1e-3', 'range': 200, 'last_node': 200}},
                      [(a, l, x) for a in (0, 1) for l, x in ((0, ['0.4', '1.5']), (1, ['0.8']))], None)
    with tempfile.TemporaryDirectory() as top:
        def turned(source, name, u):
            """A copy of a run with other occupied orbitals: the columns of the rotation times u."""
            directory = Path(top)/name
            copies = Copies(source.parent, source, directory)
            node = json.loads(source.read_text())['results']['active_space']
            n, m = node['occupied'], node['occupied']+node['active']
            # The old functions, with their factors, of which each new one consists.
            parts = [[(p, u[p][q]) for p in range(n)] if q < n else [(q, 1)] for q in range(m)]

            def pair(p, q):
                return max(p, q)*(max(p, q)+1)//2+min(p, q)

            @doubles
            def right(x):  # columns
                x[:] = array('d', [sum(x[a+n*p]*f for p, f in parts[q]) for q in range(n) for a in range(n)])

            @doubles
            def one_body(x):
                x[:] = array('d', [sum(x[p+m*q]*f*g for p, f in parts[a] for q, g in parts[b])
                                   for b in range(m) for a in range(m)])

            @doubles
            def two_body(x):
                pairs = [(i, j) for j in range(m) for i in range(j+1)]
                x[:] = array('d', [sum(x[pair(pair(p, q), pair(r, s))]*(f*g*h*k)
                                       for p, f in parts[i] for q, g in parts[j] for r, h in parts[c] for s, k in parts[d])
                                   for b, (c, d) in enumerate(pairs) for i, j in pairs[:b+1]])
            return copies.make(files={'rotation': right, 'one_body': one_body, 'two_body': two_body})
        for name in ('far', 'near'):
            (Path(top)/name).mkdir()
        turn = [[0.6, -0.8], [0.8, 0.6]]
        space = space_of(args, 'far', Path(top)/'far', 8, random_vectors=0)
        value = document(53, 'far', space, model='ccsd(t)')
        given = program.good(value, top)['results']
        for name, u in (('turned', turn), ('exchanged', [[-0.8, 0.6], [0.6, 0.8]])):
            path = turned(space, name, u)
            found = program.good(changed(value, KEY, str(path)), top)['results']
            for key in ('energy', 'triples'):
                x, y = (float(r[key]['correlation' if key == 'energy' else 'correction']['value'])
                        for r in (given, found))
                print(f'{name}: {key} {x} and {y}')
                check(abs(x-y) < 1e-9*abs(float(given['energy']['correlation']['value'])), f'{name}: {key}')
        space = space_of(args, 'S8n', Path(top)/'near', 4, random_vectors=0)
        value = document(53, 'S8n', space)
        for name, u, part in (('mixed', turn, 'not diagonal'), ('order', [[0, 1], [1, 0]], 'order of their')):
            program.refused(changed(value, KEY, str(turned(space, name, u))), 'numerical_failure', KEY, part, name)


def errors(program, args):
    bad, numerical = 'invalid_input', 'numerical_failure'
    with tempfile.TemporaryDirectory() as top:
        reference = g5.export(args, 'S9', top)
        path = space_of(args, 'S9', top, 4, reference=reference)
        base = document(53, 'S9', path)
        hydrogen = {'geometry': {'atoms': [{'element': 'H', 'position': [0, 0, 0]}]}, 'charge': 0,
                    'multiplicity': 2}
        needed = int(program.good(base, top)['results']['memory']['planned_bytes'])
        for what, value, kind, location, part in (
                ('open shell', changed(base, 'system', hydrogen), bad, 'system.multiplicity', 'Not a closed shell'),
                ('no electrons', changed(base, 'system', hydrogen | {'charge': 1, 'multiplicity': 1}), bad,
                 'system.charge', 'No electrons'),
                ('vectors', changed(changed(base, 'gausslet_cc.random_vectors', 2**24), 'gausslet_cc.memory_mib', 1000),
                 bad, 'gausslet_cc.memory_mib', 'above the limit of 1048576000 bytes'),
                ('not converged', changed(base, 'gausslet_cc.max_iterations', 2), 'not_converged', None, ''),
                ('directory', changed(base, 'output.directory', 'missing'), 'io_failure', 'output.directory', '')):
            begin = time.monotonic()
            found = program.refused(value, kind, location, part, what)
            check(time.monotonic()-begin < 5, f'{what} is refused late')
            print(f'{what}: {found["error"]["message"]}')
            check(('reference_residual' in found['thresholds']) == (what == 'not converged')
                  if found['thresholds'] else what != 'not converged', f'{what}: thresholds')
        # The plan: the integrals of more orbitals decide, and the limit counts from both sides.
        large = space_of(args, 'S9', top, 26, output='large.json', reference=reference, functions=ALL_OF_S9)
        value = document(53, 'S9', large, model='ccsd(t)')
        planned = int(program.good(value, top)['results']['memory']['planned_bytes'])
        check(27**4*8 < planned and needed < planned, f'{planned} bytes')
        mib = planned//2**20
        program.refused(changed(value, 'gausslet_cc.memory_mib', mib), bad, 'gausslet_cc.memory_mib',
                        f'needs {planned} bytes')
        program.good(changed(value, 'gausslet_cc.memory_mib', mib+1), top)
        # Without extrapolation the plan is smaller, and `cc` keeps to it.
        for model in ('ccsd', 'ccsd(t)'):
            plain = program.good(changed(changed(value, 'gausslet_cc.diis_size', 0), 'gausslet_cc.model', model), top)
            check(int(plain['results']['memory']['planned_bytes']) < planned, 'plan without extrapolation')
        # Both warnings. One function outside: a remainder with a deviation as large as itself.
        poor = space_of(args, 'S8n', top, 1, output='poor.json')
        output = program.good(document(53, 'S8n', poor), top)
        check(len(output['warnings']) == 1 and output['warnings'][0].startswith(
            'The correction for the functions outside leaves about ') and
            float(output['results']['left']['value']) > 2e-4, output['warnings'])
        for seed in range(1, 40):
            path = space_of(args, 'S9', top, 25, output='near.json', reference=reference, functions=ALL_OF_S9,
                            space=25, random_vectors=16, second_step_vectors=0, seed=seed)
            second = json.loads(path.read_text())['results']
            if second['step']['lowering']['value'] < 2.9*second['step']['standard_deviation']['value']:
                break
        value = document(53, 'S9', path, random_vectors=400)
        output = program.good(value, top)
        check(output['results']['energy']['outside_resolved'] is False and len(output['warnings']) == 1 and
              'not resolved' in output['warnings'][0], (seed, output['warnings']))
        print(f'seed {seed}: {output["warnings"][0]}')
        # And too few vectors for a quotient there.
        for seed in range(1, 40):
            found = program.run(changed(changed(value, 'gausslet_cc.random_vectors', 8), 'gausslet_cc.seed', seed), top)
            if found['status'] == 'error':
                break
        check(found['status'] == 'error' and found['error']['kind'] == numerical and
              'lost in its scatter' in found['error']['message'], found.get('error'))


def replay(program, args):
    with tempfile.TemporaryDirectory() as top:
        top = Path(top)
        (top/'reference').mkdir()
        (top/'space').mkdir()
        reference = Path(g5.export(args, 'S9', top/'reference'))
        # Two relative paths, each from the directory of its own document.
        space_of(args, 'S9', top/'space', 4, reference=Path('../reference')/reference.name)
        value = document(53, 'S9', 'space/space.json', random_vectors=20, model='ccsd(t)')
        value['system']['geometry'] = {'file': 'he.xyz'}
        (top/'he.xyz').write_text('1\nHe\nHe 0 0 0.0\n')
        output = program.good(value, top)
        again = program.good(json.loads(json.dumps(output['input'])), top)
        check(without_run(again) == without_run(output), 'the echo gives another document')
        check(sorted(p.name for p in top.iterdir()) == ['he.xyz', 'input.json', 'reference', 'space'], 'new files')
        places = [top/'space']*5+[top/'reference']*20
        for record, place in zip(output['provenance']['data_files'], places):
            check(hashlib.sha256((place/record['file']).read_bytes()).hexdigest() == record['sha256'], record)
        other = program.good(changed(value, 'gausslet_cc.seed', 2), top)['results']
        results = output['results']
        check(all(other[k] == results[k] for k in ('second_order', 'active_space', 'singles', 'solver')) and
              other['triples']['correction'] == results['triples']['correction'] and
              other['energy']['active_space'] == results['energy']['active_space'] and
              other['ratio']['value'] != results['ratio']['value'], 'seed')
        # The document of the space alone in another place does not find its reference.
        (top/'moved'/'space').mkdir(parents=True)
        shutil.copytree(top/'space', top/'moved'/'space', dirs_exist_ok=True)
        program.refused(changed(value, KEY, str(top/'moved'/'space'/'space.json')) | {
            'system': output['input']['system']}, 'io_failure', KEY, f'{reference.name}: Not a readable')


class Specification:
    program, scalar_tags = 'mahoqc-gausslet-cc', []


def harness(program, args):
    """tools/mahoqc_regression/gausslet_cc_checks.py."""
    scalar = exact.parse_scalar_tag('mpfr-256' if args.bits == 256 else g5.TYPES[args.bits])
    number = jsontext.JsonNumber
    with tempfile.TemporaryDirectory() as directory:
        value = document(args.bits, 'S8n', space_of(args, 'S8n', directory, 4), model='ccsd(t)')
        program.good(value, directory)
        path = Path(directory)/'output.json'
        path.write_text(program.text)
        output = jsontext.load_file(path)
        a_case = Case('gausslet-cc-test', Path(directory),
                      jsontext.load_file(Path(directory)/'input.json'), Specification, None, 'G6')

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
        active = results['energy']['active_space']
        for path, new, part in (
                ('input.gausslet_cc.seed', number('2'), 'seed'),
                ('input.gausslet_cc.max_iterations', number('99'), 'max_iterations'),
                ('input.gausslet_cc.memory_mib', number('1'), 'memory_mib'),
                ('results.energy.correlation', active, 'correlation'),
                ('results.energy.total', active, 'total'),
                ('results.energy.kind', 'active_space', 'kind'),
                ('results.energy.outside', active, 'correlation'),
                ('results.energy.outside_resolved', not results['energy']['outside_resolved'], 'outside_resolved'),
                ('results.second_order.active_space', active, 'outside'),
                ('results.ratio.value', number('1'), 'outside'),
                ('results.ratio.seed', number('2'), 'seed'),
                ('results.ratio.lowering', results['ratio']['lowering_second_order'], 'ratio'),
                ('results.standard_deviation', active | {'value': number('1')}, 'standard_deviation'),
                ('results.left', active, 'left'),
                ('results.active_space.active', number('99'), 'numbers'),
                ('results.active_space.opposite_spin', results['left'], 'active_space'),
                ('results.triples', None, 'triples'),
                ('results.triples.total', active, 'triples'),
                ('results.triples.connected', active, 'triples'),
                ('results.solver.iterations', number('1'), 'history'),
                ('results.not_estimated', [], 'names'),
                ('results.memory.planned_bytes', number('0'), 'memory'),
                ('provenance.data_files', [], 'documents')):
            found = verdict(put(path, new))
            check(found is not None and part in found, f'{path}: {found}')

        def lost(value):  # the singles outside, in every sum
            energy, triples = value['results']['energy'], value['results']['triples']
            outside, singles = (Decimal(getattr(energy[key]['value'], 'text', energy[key]['value']))
                                for key in ('outside', 'singles_outside'))

            def write(node, new):  # a number or, in the wide types, a string
                old = node['value']
                node['value'] = type(old)(str(new(Decimal(getattr(old, 'text', old)))))
            for node in (energy['singles_outside'], energy['correlation'], energy['total'], triples['total']):
                write(node, lambda x: x-singles)
            write(value['results']['left'], lambda _: abs(outside)*3/50)
        with localcontext() as context:
            context.prec = 100
            found = verdict(lost)
        check(found is not None and 'sign of the singles outside' in found, f'lost singles: {found}')


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    modes = {f.__name__: f for f in (direct, cases, keys, space, rotation, errors, replay, harness)}
    parser.add_argument('mode', choices=modes)
    parser.add_argument('cc', help='mahoqc-gausslet-cc')
    parser.add_argument('mp2', help='mahoqc-gausslet-mp2')
    parser.add_argument('program', help='mahoqc-gausslet-scf')
    parser.add_argument('probe', help='test_gausslet_cc')
    parser.add_argument('bits', type=int, choices=g5.TYPES)
    parser.add_argument('sets', nargs='*', help='for `direct`')
    args = parser.parse_args()
    modes[args.mode](g4.Program(args.cc), args)


if __name__ == '__main__':
    main()
