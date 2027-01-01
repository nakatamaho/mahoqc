#!/usr/bin/env python3
"""Line data and export of the gausslet Hamiltonian (docs/verification/gausslet-executable.md).

  line      the program has the numbers of the file, and names the file and its digest
  moves     test (b) of the reader for the sites of many maps
  cases     small systems are written, read and compared by the probe, and verified by the
            independent reader tools/symbolic/read_gausslet.py
  faults    every damaged export is refused, at its place and for its reason
  stored    an export that was made on another host is accepted and verified

The probe is test_gausslet_data. It works in a new directory, which is removed.
"""
import argparse
import hashlib
import json
import re
import shutil
import subprocess
import sys
import tempfile
from decimal import Context, Decimal
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT/'tools/symbolic'))
import read_gausslet  # noqa: E402

DATA = ROOT/'modules/gausslet/data'
CONVERT = ROOT/'tools/convert-gausslet-line.py'
STORED = Path(__file__).resolve().parent/'data/gausslet-export'
OPEN = Context(prec=120)


def check(good, message):
    if not good:
        raise SystemExit(f'test_gausslet_data: {message}')


def run(command, text=None):
    done = subprocess.run([str(c) for c in command], input=text, text=True, capture_output=True)
    check(done.returncode == 0, f'{command[2:4]}: {done.stdout}{done.stderr}')
    return done.stdout


def text(x):
    """A fraction as decimal text with more digits than any type needs."""
    return str(OPEN.divide(Decimal(x.numerator), Decimal(x.denominator)))


def line_bits(bits):
    return max(bits, 53)  # binary32 is prepared in binary64


def printed_line(bits):
    return run([sys.executable, CONVERT, 'print', '--precision', line_bits(bits)])


def line(args):
    output = run([args.probe, args.bits, 'line'], printed_line(args.bits))
    file = DATA/f'w652-1-p{line_bits(args.bits)}.json'
    check(output.split() == [file.name, hashlib.sha256(file.read_bytes()).hexdigest()],
          'name or digest of the line data')
    if args.bits == 256:
        check(run([args.probe, 300, 'precision']).startswith(
            'unsupported | numerics.precision_bits | '), 'refusal of 300 bits')
    print(output, end='')


def moves(args):
    output = run([args.probe, args.bits, 'moves'])
    check(re.fullmatch(r'[1-9]\d* accepted, [1-9]\d* refused, \d+ to the next number\n', output), output)
    print(output, end='')


def cases(args):
    with tempfile.TemporaryDirectory() as directory:
        print(run([args.probe, args.bits, 'make', directory, *args.cases]), end='')
        for name in args.cases:
            path = Path(directory)/f'{name}-dense.json'
            if path.exists():  # all elements; the other document has the same numbers
                verified(path, True)
                small = Path(directory)/f'{name}.json'
                both = [json.loads(p.read_bytes())['hamiltonian'] for p in (path, small)]
                check(both[0].pop('dense')['one_body'] and
                      both[1].pop('dense') == {'one_body': None, 'interaction': None},
                      'dense matrices only where they were requested')
            elif name not in ('one-body', 'far', 'S4'):  # S6 is S4 with few functions
                verified(Path(directory)/f'{name}.json', False)


def verified(path, dense):
    x, exact, report = read_gausslet.verify(path, dense)
    print(f'{path.name}: exact energy {float(exact["total"])!r} hartree; {report.show()}')


# Faults -----------------------------------------------------------------------------------------

class Copy:
    """A copy of an export that a fault changes."""

    def __init__(self, source, name, target, bits):
        shutil.copytree(source, target)
        self.path, self.bits = target/f'{name}.json', bits
        self.document = json.loads(self.path.read_bytes())
        self.h = self.document['hamiltonian']
        self.set = self.h['sets'][0]
        operator = self.h['interaction']['operator']
        self.pair = operator and operator['pairs'][0]

    def save(self):
        self.path.write_text(json.dumps(self.document))
        return self.path

    def elements(self, array):
        """The elements of a file as pieces of its bytes."""
        data = (self.path.parent/array['file']).read_bytes()
        if self.bits == 256:
            return data.splitlines(keepends=True)
        size = {24: 4, 53: 8, 113: 16}[self.bits]
        return [data[k:k+size] for k in range(0, len(data), size)]

    def replace(self, array, elements, checksum=True):
        data = b''.join(elements)
        (self.path.parent/array['file']).write_bytes(data)
        if checksum:
            array['sha256'] = hashlib.sha256(data).hexdigest()

    def number(self, x):
        return read_gausslet.nearest(str(x), self.bits)


def assign(container, key, value):
    def fault(x):
        container(x)[key] = value(container(x)[key]) if callable(value) else value
    return fault


def remove(container, key):
    return lambda x: container(x).pop(key)


def another_order(x):
    """The terms of the sum in the opposite order, in the file only."""
    array = x.set['gaussian']
    n, terms = array['shape'][0], array['shape'][2]
    parts = x.elements(array)
    x.replace(array, [v for q in reversed(range(terms)) for v in parts[q*n*n:(q+1)*n*n]])


def another_sign(x):
    array = x.set['kinetic']
    parts = x.elements(array)
    if x.bits == 256:
        parts[1] = parts[1][1:] if parts[1].startswith(b'-') else b'-'+parts[1]
    else:
        parts[1] = parts[1][:-1]+bytes([parts[1][-1] ^ 0x80])
    x.replace(array, parts)


def one_bit(x):
    array = x.pair['factors']
    parts = x.elements(array)
    parts[7] = parts[7][:3]+bytes([parts[7][3] ^ 1])+parts[7][4:]
    x.replace(array, parts, checksum=False)


def short_file(x):
    array = x.pair['factors']
    x.replace(array, x.elements(array)[:-1])


def exchanged_names(x):
    first, second = (s['kinetic'] for s in x.h['sets'])
    for key in ('file', 'sha256'):
        first[key], second[key] = second[key], first[key]


def exchanged_contents(x):
    first, second = (s['kinetic'] for s in x.h['sets'])
    parts = x.elements(first), x.elements(second)
    x.replace(first, parts[1])
    x.replace(second, parts[0])


def moved(x, site):
    positions, radii = x.set['positions']['values'], x.set['radii']['values']
    before = x.number(positions[site])
    after = x.number(text(before+10*x.number(radii[site])))
    check(after != before, 'a site moved by ten radii is another number')
    positions[site] = text(after)


def moved_site(x):
    moved(x, 1)


def moved_far_site(x):
    """The site at the nucleus; in binary32 ten of its radii are lost there, so the next one."""
    moved(x, 1 if x.bits == 24 else 0)


def small_weights(x):
    """All weights and their record a quarter of the true ones: nothing else changes."""
    weights, record = x.set['weights'], x.set['weight_record']
    weights['values'] = [text(x.number(v)/4) for v in weights['values']]
    for key in ('largest', 'scale'):
        field = record[key]
        field['value'] = text(read_gausslet.nearest(str(field['value']), line_bits(x.bits))/4)


def next_number(x):
    """An error field, larger by its last bit."""
    field = x.h['errors']['one_body']['kinetic']
    p = line_bits(x.bits)
    value = read_gausslet.nearest(str(field['value']), p)
    exponent = 0
    while value*Fraction(2)**exponent < 2**(p-1):
        exponent += 1
    field['value'] = text(value+Fraction(1, 2**exponent))


H = 'hamiltonian'
# Name, case, change, kind, location, part of the message.
FAULTS = [
    ('nothing', 'S3', lambda x: None, None, None, None),
    ('nothing in two sets', 'S5', lambda x: None, None, None, None),
    ('nothing far away', 'far', lambda x: None, None, None, None),
    ('version', 'S3', assign(lambda x: x.h['format'], 'version', 2),
     'invalid_input', f'{H}.format.version', 'Another version'),
    ('name', 'S3', assign(lambda x: x.h['format'], 'name', 'mahoqc-gausslet-line'),
     'invalid_input', f'{H}.format.name', 'Not an exported Hamiltonian'),
    ('type', 'S3', assign(lambda x: x.h['conventions'], 'array_type', 'decimal64'),
     'invalid_input', f'{H}.conventions.array_type', 'another scalar type'),
    ('precision', 'S3', assign(lambda x: x.h['conventions'], 'record_precision', 64),
     'invalid_input', f'{H}.conventions.record_precision', 'another precision'),
    ('type of a file', 'S3', assign(lambda x: x.pair['factors'], 'element_type', 'decimal64'),
     'invalid_input', f'{H}.interaction.operator.pairs[0].factors.element_type', 'holds decimal64'),
    ('missing member', 'S3', remove(lambda x: x.h['sum'], 'evaluation'),
     'invalid_input', f'{H}.sum.evaluation', 'Missing'),
    ('unknown member', 'S3', lambda x: x.h['axes'][1].update(note=1),
     'invalid_input', f'{H}.axes[1].note', 'nknown'),
    ('shape', 'S3', assign(lambda x: x.pair['factors'], 'shape', lambda s: [s[0], s[1]*s[2], 1]),
     'invalid_input', f'{H}.interaction.operator.pairs[0].factors', 'not square'),
    ('unit', 'S3', assign(lambda x: x.set['kinetic'], 'unit', 'bohr'),
     'invalid_input', f'{H}.sets[0].kinetic.unit', 'unit'),
    ('order in a file', 'S3', another_order, 'invalid_input', None, 'Hamiltonian data: '),
    ('stated order', 'S3', assign(lambda x: x.h['conventions'], 'order', 'z fastest'),
     'invalid_input', None, 'onvention'),
    ('sign', 'S3', another_sign, 'invalid_input', None, 'ymmetr'),
    ('one bit', 'S3', one_bit,
     'invalid_input', f'{H}.interaction.operator.pairs[0].factors.file', 'SHA-256'),
    ('short file', 'S3', short_file, 'invalid_input', f'{H}.interaction.operator.pairs[0].factors.file',
     ''),
    ('missing file', 'S3', lambda x: (x.path.parent/x.set['overlap']['file']).unlink(),
     'io_failure', f'{H}.sets[0].overlap.file', ''),
    ('exchanged names of two sets', 'S5', exchanged_names,
     'invalid_input', f'{H}.sets[0].kinetic.file', 'ends with'),
    ('exchanged contents of two sets', 'S5', exchanged_contents,
     'invalid_input', None, 'Hamiltonian data: '),
    ('exchanged axes', 'S5', assign(lambda x: x.h, 'axes', lambda a: [a[2], a[1], a[0]]),
     'invalid_input', None, 'Hamiltonian data: '),
    ('fields of a record', 'S3',
     assign(lambda x: x.pair['records'], 'fields', lambda f: [f[1], f[0], *f[2:]]),
     'invalid_input', f'{H}.interaction.operator.pairs[0].records.fields', 'fields'),
    ('counts of a record', 'S3', assign(lambda x: x.set['records'], 'nodes', lambda n: n[1:]),
     'invalid_input', f'{H}.sets[0].records.nodes', 'One number for each matrix'),
    ('absent interaction', 'S3', assign(lambda x: x.h['interaction'], 'operator', None),
     'invalid_input', None, 'tatus of the interaction'),
    ('last bit of an error', 'S3', next_number, 'invalid_input', None, 'Hamiltonian data: '),
    ('bank', 'S3', assign(lambda x: x.h['line'], 'bank', ['W432']),
     'invalid_input', f'{H}.line.bank', 'no data of this line'),
    ('budget of the line', 'S3', assign(lambda x: x.h['line']['budgets'], 'area', '0.25'),
     'invalid_input', f'{H}.line.budgets', 'not those of w652-1'),
    ('line of another precision', 'foreign', lambda x: None,
     'invalid_input', f'{H}.line.first', 'not those of w652-1'),
    ('moved site', 'S3', moved_site, 'invalid_input', f'{H}.axes[0]', 'Site -1 is not where'),
    ('moved site far away', 'far', moved_far_site,
     'invalid_input', f'{H}.axes[0]', 'is not where'),
    ('unit in a record', 'S3', assign(lambda x: x.set['weight_record']['scale'], 'unit', 'bohr'),
     'invalid_input', f'{H}.sets[0].weight_record.scale.unit', 'unit'),
    ('small weights', 'S3', small_weights, 'invalid_input', f'{H}.axes[0]', 'not safe to divide'),
]


def foreign_line(bits):
    """The amplitudes for another precision with the fine overlaps of this one."""
    own = json.loads((DATA/f'w652-1-p{line_bits(bits)}.json').read_bytes())
    other = json.loads((DATA/f'w652-1-p{113 if bits < 113 else 53}.json').read_bytes())
    for key in ('weighted', 'first', 'amplitudes'):
        own[key] = other[key]
    with tempfile.TemporaryDirectory() as directory:
        (Path(directory)/f'w652-1-p{line_bits(bits)}.json').write_text(json.dumps(own))
        return run([sys.executable, CONVERT, 'print', '--precision', line_bits(bits),
                    '--data', directory])


def faults(args):
    with tempfile.TemporaryDirectory() as directory:
        source, paths = Path(directory)/'source', []
        source.mkdir()
        run([args.probe, args.bits, 'make', source, 'S3', 'S5', 'far'])
        run([args.probe, args.bits, 'foreign', source], foreign_line(args.bits))
        for k, (_, case, change, *_) in enumerate(FAULTS):
            copy = Copy(source, case, Path(directory)/str(k), args.bits)
            change(copy)
            paths.append(copy.save())
        answers = run([args.probe, args.bits, 'read'], ''.join(f'{p}\n' for p in paths))
    answers = answers.splitlines()
    check(len(answers) == len(FAULTS), 'one answer for each document')
    bad = []
    for (name, _, _, kind, location, part), answer in zip(FAULTS, answers):
        found = answer.split(' | ', 2)
        good = found == ['ok'] if kind is None else (
            len(found) == 3 and found[0] == kind and part in found[2] and
            (location is None or found[1] == location))
        print(f'{"  " if good else "! "}{name}: {answer[:200]}')
        if not good:
            bad.append(name)
    check(not bad, f'other answers for {bad}')


def stored(args):
    documents = sorted(STORED.glob('*.json'))
    check(len(documents) == 1, 'one stored export')
    check(run([args.probe, args.bits, 'read'], f'{documents[0]}\n') == 'ok\n',
          'the stored export is refused')
    verified(documents[0], True)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    modes = {f.__name__: f for f in (line, moves, cases, faults, stored)}
    parser.add_argument('mode', choices=modes)
    parser.add_argument('probe')
    parser.add_argument('bits', type=int, choices=(24, 53, 113, 256))
    parser.add_argument('cases', nargs='*', help='of the probe, for `cases`')
    args = parser.parse_args()
    modes[args.mode](args)


if __name__ == '__main__':
    main()
