#!/usr/bin/env python3
"""Validate the M5 neutral-isotope selection and its page map, offline."""
import hashlib
import json
import re
import sys
from decimal import Decimal
from pathlib import Path

SYSTEM = Path(__file__).resolve().parents[1] / 'modules/system'


def unique(items):
    result = dict(items)
    if len(result) != len(items):
        raise ValueError('duplicate JSON key')
    return result


def check(directory):
    raw = (directory / 'most-abundant-isotopes.json').read_bytes()
    data = json.loads(raw, object_pairs_hook=unique)
    record = json.loads((directory / 'most-abundant-isotopes.provenance.json').read_bytes(), object_pairs_hook=unique)
    digest = hashlib.sha256(raw).hexdigest()
    if digest != record['sha256'] or digest not in (SYSTEM / 'include/mahoqc/system/isotopes.hpp').read_text():
        raise ValueError('isotope SHA-256 mismatch')
    if (set(data) != {'format', 'mass_unit', 'elements', 'attribution'} or
            data['format'] != {'name': 'mahoqc-isotope-masses', 'version': 1} or
            data['mass_unit'] != 'micro_unified_atomic_mass_unit' or record['mass_unit'] != data['mass_unit'] or
            data['attribution'] != record['attribution'] or len(data['elements']) != 84):
        raise ValueError('incorrect isotope data envelope')
    symbols = re.findall(r'"([A-Z][a-z]?)"', (SYSTEM / 'src/elements.cpp').read_text())
    last = 0
    for row, page in zip(data['elements'], record['elements'], strict=True):
        z, a = row['atomic_number'], row['mass_number']
        if (set(row) != {'atomic_number', 'symbol', 'mass_number', 'atomic_mass'} or
                type(z) is not int or type(a) is not int or not last < z <= 118 or
                row['symbol'] != symbols[z-1] or a < z or not re.fullmatch(r'[1-9][0-9]*(?:\.[0-9]+)?', row['atomic_mass']) or
                round(Decimal(row['atomic_mass']).scaleb(-6)) != a or
                any(row[k] != page[k] for k in ('atomic_number', 'symbol', 'mass_number')) or
                page['ame_table'] not in ('I', 'A') or not re.fullmatch(r'030003-[0-9]+', page['ame_page']) or
                not isinstance(page['meija_table_1_page'], int)):
            raise ValueError(f'inconsistent isotope or page record at Z={z}')
        last = z
    print('84 isotope masses verified:', digest)


if __name__ == '__main__':
    check(Path(sys.argv[1]) if len(sys.argv) > 1 else SYSTEM / 'data/isotopes')
