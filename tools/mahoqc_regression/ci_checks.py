"""M7 invariants supplement the harness's typed energy and spin comparisons."""

import json
import math
from pathlib import Path
import shutil
import struct
import subprocess
from tempfile import TemporaryDirectory

from .density_checks import check_density
from .documents import DocumentError, first_difference, integer_value
from .exact import NumberError, parse_scalar_tag, real_of_json
from .jsontext import load_file
from .quantities import QuantityError


def require(ok, message):
    if not ok:
        raise DocumentError([message])


def discrete(ci):
    # No individual orbital vectors, signed amplitudes or solver iteration counts.
    return {
        'method': ci['method'], 'space': ci['space'], 'blocks': ci['blocks'],
        'multiplicity': ci['multiplicity'], 'twice_ms': ci['twice_ms'],
        'parent': ci['blocking']['parent'], 'group': ci['blocking']['group'],
        'inactive_count': len(ci['orbitals']['inactive']),
        'classes': sorted(o['class'] for o in ci['orbitals']['active']),
        'solvers': [(s['label'], s['kind']) for s in ci['solver']],
        'roots': [[r['label'], r['full_group_label'],
                   None if r['angular_momentum'] is None else
                   [r['angular_momentum']['operator'], r['angular_momentum']['quantum_number']]]
                  for r in ci['roots']],
    }


def scalar_tag(document):
    scalar = document['provenance']['scalar_type']
    return scalar['name'] if scalar['name'] != 'mpfr' else f"mpfr-{scalar['precision_bits'].text}"


def spin_matches(target, q, x, limit):
    """SPN-EQ-004: compare on the physical branch in squared-spin units."""
    expected = target * (target + 1)
    assigned = x * (x + 1)
    return (1 + 4*q >= 0 and 2*x >= -1 and abs(q - expected) <= limit
            and abs(assigned - expected) <= limit and abs(assigned - q) <= limit)


def check_h2(results, directory):
    # CI-EQ-106: independent two-by-two spectrum including the nuclear constant.
    def array(key, count):
        desc = results['ci_integrals'][key]
        order = {'little': '<', 'big': '>'}[desc['byte_order']]
        return struct.unpack(f'{order}{count}d', (directory / desc['file']).read_bytes())

    h, eri = array('one_body', 4), array('two_body', 16)
    ci = results['ci']
    a, b = 2*h[0] + eri[0], 2*h[3] + eri[15]
    center = float(real_of_json(ci['core_energy']['value'])) + (a+b)/2
    radius = math.hypot((a-b)/2, eri[6])
    for root, target in zip(ci['roots'], (center-radius, center+radius), strict=True):
        require(abs(float(real_of_json(root['energy']['value'])) - target) <= 64*math.ulp(1.0),
                'CI-EQ-106: H2 spectrum differs by more than 64 unit spacings')


def check_export(case, program):
    # Hold the decimal and binary inputs fixed: re-solving HF can change the
    # signs of integral records and last bits even for an identical spectrum.
    files = case.self_reference_files('binary64')
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        shutil.copyfile(case.self_reference_path('binary64'), work / 'source.json')
        for key in ('one_body', 'two_body'):
            name = f'input.ci_{key}.bin'
            shutil.copyfile(files / name, work / name)
        proc = subprocess.run([Path(program).resolve().with_name('mahoqc-fcidump'), '-'], cwd=work,
                              input=b'{"source":"source.json","file":"FCIDUMP"}', capture_output=True)
        require(not proc.returncode and json.loads(proc.stdout)['status'] == 'success', 'FCIDUMP export failed')
        require((work / 'FCIDUMP').read_bytes() == (files / 'FCIDUMP').read_bytes(), 'FCIDUMP bytes differ')


def check_ci(case, result, reference, program):
    try:
        results = result.document['results']
        ci, saved = results['ci'], reference['results']['ci']
        difference = first_difference(discrete(ci), discrete(saved))
        require(difference is None, f'CI discrete results differ: {difference}')
        multiplicity = integer_value(saved['multiplicity'])
        require(multiplicity is not None and multiplicity > 0 and integer_value(saved['twice_ms']) is not None,
                'Invalid CI spin target')
        target = (real_of_json(saved['multiplicity']) - 1) / 2
        spin_limit = real_of_json(reference['thresholds']['ci_spin_squared'])
        require(spin_limit is not None and spin_limit > 0, 'Invalid archived CI spin threshold')
        for i, root in enumerate(ci['roots']):
            squared = root['spin_squared']
            q, x = real_of_json(squared['value']), real_of_json(root['spin'])
            require(squared['unit'] == 'dimensionless' and q is not None and x is not None
                    and spin_matches(target, q, x, spin_limit), f'CI root {i}: inconsistent spin or expectation')
            angular = root['angular_momentum']
            if angular is not None:
                old = saved['roots'][i]['angular_momentum']['value']
                limit = real_of_json(reference['thresholds']['ci_angular'])
                require(abs(real_of_json(angular['value']) - real_of_json(old)) <= limit,
                        f'CI root {i}: angular expectation differs')
        requested = any('density' in d['input']['ci'] for d in (result.document, reference))
        for document in (result.document, reference):
            require(('density' in document['results']['ci']) == requested,
                    'The density record is missing or was not requested in one document')
        if requested:
            tag = scalar_tag(reference)
            check_density(result.document, result.side_car_directory, reference, case.self_reference_files(tag),
                          parse_scalar_tag(tag))
        if case.name == 'ci-fci-h2':
            check_h2(results, result.side_car_directory)
        elif case.name == 'ci-davidson':
            dense = load_file(case.directory.parent / 'ci-fci-water' / 'self-reference.binary64.json')
            target = dense['results']['ci']['roots'][0]['energy']['value']
            require(abs(real_of_json(ci['roots'][0]['energy']['value']) - real_of_json(target)) <=
                    real_of_json(reference['thresholds']['ci_energy_change']), 'Davidson differs from dense water')
        elif case.name == 'ci-fcidump':
            check_export(case, program)
    except (OSError, KeyError, IndexError, TypeError, ValueError, NumberError, QuantityError,
            struct.error) as exc:
        raise DocumentError([f'Invalid CI regression data: {exc}']) from None
