#!/usr/bin/env python3
"""Check the stored line data of the gausslets against their record, offline.

For every data file of modules/gausslet/data/: the digest of the record; the members and their
form; numbers in the canonical form; lengths that belong together; bounds that are not negative;
symmetric amplitudes; and that every precision of a line has the same filter and width. Whether
the numbers are right is shown by the preparation that makes them again (CTest,
gausslet-line-again-*). See docs/design/gausslet-executable.md, "Line data".
"""
import hashlib
import json
import re
import sys
from fractions import Fraction
from pathlib import Path

DATA = Path(__file__).resolve().parents[1]/'modules/gausslet/data'
KEYS = ['format', 'name', 'precision_bits', 'bank', 'spacing', 'width', 'stages', 'domain',
        'budgets', 'weighted', 'fine', 'first', 'amplitudes']
RECORD = ['format', 'line', 'origin', 'filter', 'command', 'conversion', 'source_revision', 'date',
          'software', 'files']
CANONICAL = re.compile(r'0p0|-?(?!0)[0-9a-f]*[13579bdf]p-?(0|[1-9][0-9]*)')


def unique(items):
    result = dict(items)
    if len(result) != len(items):
        raise ValueError('duplicate JSON key')
    return result


def check(good, message):
    if not good:
        raise ValueError(message)


def value(text):
    check(isinstance(text, str) and CANONICAL.fullmatch(text), f'number {text!r}')
    digits, exponent = text.split('p')
    return int(digits, 16)*Fraction(2)**int(exponent)


def check_file(path, record):
    raw = path.read_bytes()
    entry = record['files'][path.name]
    check(hashlib.sha256(raw).hexdigest() == entry['sha256'], 'SHA-256 is not that of the record')
    data = json.loads(raw, object_pairs_hook=unique)
    check(list(data) == KEYS and data['format'] == {'name': 'mahoqc-gausslet-line', 'version': 1},
          'members or format')
    bits = data['precision_bits']
    check(entry['precision_bits'] == bits and data['name'] == record['line'] and
          path.name == f'{data["name"]}-p{bits}.json', 'name or precision')
    check(data['name'] == f'{data["bank"][0].lower()}-{data["stages"]}' and
          len(data['bank']) == data['stages'] and set(data['bank']) == {record['filter']['name']},
          'filter of each stage')
    check(value(data['spacing']) == 1, 'spacing')
    check(list(data['domain']) == ['sites', 'extent'] and
          all(0 <= n <= 4096 for n in data['domain'].values()), 'domain')
    b = data['budgets']
    check(list(b) == ['point', 'area', 'moment', 'metric'] and len(b['point']) == 3 and
          min(map(value, [*b['point'], b['area'], b['moment'], b['metric']])) > 0, 'budgets')
    weighted = list(map(value, data['weighted']))
    check(len(weighted) > 0 and weighted[0] >= 0 and weighted == sorted(weighted),
          'bounds of the preparation')
    fine = data['fine']
    check(list(fine) == ['width', 'precision_bits', 'lower', 'upper', 'omitted', 'tail'] and
          fine['width'] == data['width'] and fine['precision_bits'] == bits and
          len(fine['lower']) == len(fine['upper']), 'fine overlaps')
    lower, upper = (list(map(value, fine[k])) for k in ('lower', 'upper'))
    check(lower[0] == upper[0] == 1 and all(0 < a <= b for a, b in zip(lower, upper)) and
          lower == sorted(lower, reverse=True), 'fine overlaps do not decrease')
    check(0 < 2*value(fine['omitted']) <= value(fine['tail']), 'tail of the fine overlaps')
    taps = list(map(value, data['amplitudes']))
    check(len(taps) == 1-2*data['first'] and taps == taps[::-1], 'amplitudes are not symmetric')
    return data['bank'], data['width'], data['stages']


def main(directory):
    records = sorted(directory.glob('*.provenance.json'))
    check(records, 'no record')
    known = {'README.md', *(r.name for r in records)}
    count = 0
    for path in records:
        record = json.loads(path.read_bytes(), object_pairs_hook=unique)
        check(list(record) == RECORD, f'{path.name}: members')
        kinds = []
        for name in record['files']:
            try:
                kinds.append(check_file(directory/name, record))
            except (ValueError, OSError) as error:
                raise ValueError(f'{name}: {error}') from error
        check(all(k == kinds[0] for k in kinds), f'{path.name}: different lines')
        known.update(record['files'])
        count += len(kinds)
    others = {p.name for p in directory.iterdir()}-known
    check(not others, f'files without a record: {sorted(others)}')
    print(f'{count} files of line data agree with their records')


if __name__ == '__main__':
    try:
        main(Path(sys.argv[1]) if len(sys.argv) > 1 else DATA)
    except ValueError as error:
        sys.exit(f'check-gausslet-line: {error}')
