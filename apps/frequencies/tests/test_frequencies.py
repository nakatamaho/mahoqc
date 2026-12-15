"""Frequency contract, mass scaling and stationary-point invariants (M5 D)."""
import hashlib
import json
import math
import os
from copy import deepcopy
import shutil
import struct
import subprocess
import sys
import tempfile
from decimal import Decimal, getcontext
from pathlib import Path

EXE = Path(sys.argv[1]).resolve()
KIND = sys.argv[2]
REG = Path(__file__).resolve().parents[3] / 'regressions'
getcontext().prec = 110
sys.path.insert(0, str(REG.parent / 'tools'))
from mahoqc_regression import jsontext

STEP = 'finite_difference_step'
BITS = {'binary32': 24, 'binary64': 53, 'binary128': 113, 'mpfr': 256}[KIND]
EPS = Decimal(2)**(1-BITS)


def run(document, directory=None, error=None, source=None):
    document = deepcopy(document)
    with tempfile.TemporaryDirectory() as root:
        out = Path(root) / 'bin'
        out.mkdir()
        env = os.environ.copy()
        env.pop('MAHOQC_ISOTOPE_DATA_DIR', None)
        env.pop('MAHOQC_BASIS_DATA_DIR', None)
        if directory is not None:
            env['MAHOQC_ISOTOPE_DATA_DIR'] = str(directory)
        document['output'] = {'prefix': 'test', 'directory': 'bin'}
        if 'file' in document['system']['geometry']:
            name = (source or REG / 'molecules') / document['system']['geometry']['file']
            shutil.copy(name, root)
            document['system']['geometry']['file'] = name.name
        proc = subprocess.run([EXE, '-'], input=json.dumps(document), text=True, cwd=root, env=env, capture_output=True)
        assert not proc.stderr, proc.stderr
        data = json.loads(proc.stdout, parse_float=Decimal)
        if error:
            assert proc.returncode == 1 and not list(out.iterdir()) and 'results' not in data, data
            assert (data['error']['kind'], data['error']['location']) == error, data['error']
            return data['error']
        assert proc.returncode == 0, data.get('error')
        raw = jsontext.loads(proc.stdout)
        supplied = jsontext.loads(json.dumps(document))['numerics'].get('thresholds', {})
        assert raw['input']['numerics']['thresholds'][STEP] == supplied.get(STEP, raw['thresholds'][STEP])
        r = data['results']
        n = len(r['masses']) * 3
        vib = n - r['external_modes']['count']
        assert r['displacements']['count'] == 2*n
        for key in ['max_slope_ratio', 'max_curvature_ratio']:
            assert 0 <= Decimal(r['displacements'][key]['value']) <= 1
        for key, cols in [('hessian', n), ('normal_modes', vib)]:
            item = r[key]
            assert item['shape'] == [n, cols] and item['element_type'] == KIND
            raw = (out / item['file']).read_bytes()
            assert hashlib.sha256(raw).hexdigest() == item['sha256']
            if KIND == 'binary64':
                item['entries'] = struct.unpack(f'<{n*cols}d', raw)
        assert r['wavenumbers']['shape'] == [vib] and r['harmonic_energies']['shape'] == [vib]
        assert r['wavenumbers']['unit'] == 'reciprocal_centimeter'
        assert r['imaginary_count'] == sum(Decimal(w) < 0 for w in r['wavenumbers']['values'])
        return data


def mass(i, value):
    return {'atom': i, 'mass': {'unit': 'unified_atomic_mass_unit', 'value': value}}


def contract():
    x = {'schema': {'name': 'mahoqc-input', 'version': 2}, 'basis': {'name': 'sto-3g'},
         'method': {'name': 'rhf'}, 'numerics': {'scalar_type': KIND},
         'system': {'charge': 0, 'multiplicity': 1, 'geometry': {'file': 'h2.xyz'}}}
    d = run(x)
    assert any('non-stationary' in w for w in d['warnings'])
    assert d['provenance']['data_files'][-1]['kind'] == 'isotope_masses'
    assert d['results']['external_modes']['count'] == 5
    # AME Table A H-1, micro-u. Decimal oracle uses the defining CODATA
    # mass string, not the production reciprocal. Allow 4 roundings plus
    # round-trip output for the two unit conversions.
    constants = REG.parent / 'modules/core/include/mahoqc/core/constants.hpp'
    electron = Decimal(next(line.split('"')[1] for line in constants.read_text().splitlines()
                            if '.electron_mass_in_u =' in line))
    hydrogen = Decimal('1007825.031898') / 10**6
    for row in d['results']['masses']:
        assert (row['source'], row['mass_number']) == ('table', 1)
        for key, expected in [('mass_input', hydrogen), ('mass', hydrogen/electron)]:
            assert abs(Decimal(row[key]['value'])/expected-1) < 8*EPS, key
    # A one-site stencil isolates the inclusive endpoints from stiff modes.
    atom = deepcopy(x)
    atom['system']['geometry'] = {'unit': 'bohr', 'atoms': [{'element': 'He', 'position': [0, 0, 0]}]}
    for step in [str(16*EPS.sqrt()), '0.1']:
        atom['numerics']['thresholds'] = {STEP: step}
        run(atom)
    x['frequencies'] = {'masses': [mass(0, 1), mass(1, 1)]}
    with tempfile.TemporaryDirectory() as missing:
        first = run(x, missing)
        assert all(row['kind'] != 'isotope_masses' for row in first['provenance']['data_files'])
        x['frequencies']['masses'] = [mass(1, 2), mass(0, 2)]
        second = run(x, missing)
        a, b = first['results'], second['results']
        assert a['hessian']['sha256'] == b['hessian']['sha256']
        ratio = Decimal(a['wavenumbers']['values'][0])/Decimal(b['wavenumbers']['values'][0])
        # Rounding from the two six-dimensional projector eigenproblems.
        assert abs(ratio - Decimal(2).sqrt()) < 512 * EPS, ratio
        if KIND != 'binary64':
            return
        x['frequencies']['masses'] = [mass(0, 1)]
        run(x, missing, ('io_failure', 'frequencies.masses'))
        (Path(missing) / 'most-abundant-isotopes.json').write_text('{}')
        run(x, missing, ('invalid_input', 'frequencies.masses'))
    for rows, path in [([mass(0, 1), mass(0, 1)], '[1].atom'), ([mass(2, 1)], '[0].atom'), ([mass(1, 0)], '[0].mass')]:
        run(dict(x, frequencies={'masses': rows}), error=('invalid_input', 'frequencies.masses'+path))
    for step in ['1e-12', '0.11']:
        run(dict(x, numerics={'scalar_type': KIND, 'thresholds': {'finite_difference_step': step}}),
            error=('invalid_input', 'numerics.thresholds.finite_difference_step'))
    x.pop('frequencies')
    x['system']['geometry'] = {'unit': 'bohr', 'atoms': [
        {'element': 'H', 'position': [0, 0, z]} for z in (-2, 2)]}
    stretched = run(x)
    assert stretched['results']['imaginary_count'] == 1
    assert 'Imaginary modes: 1' in stretched['warnings']
    x['system']['geometry'] = {'unit': 'bohr', 'atoms': [{'element': 'He', 'position': [0, 0, 0]}]}
    atom = run(x)['results']
    assert atom['external_modes']['count'] == 3 and not atom['wavenumbers']['values']
    # The one normalized function has overlap 1. Stay below it but inside
    # the 64-spacing gap gate even with normalization roundoff.
    cutoff = 1 - 32 * sys.float_info.epsilon
    near = run(dict(x, numerics={'scalar_type': KIND, 'thresholds': {'overlap_eigenvalue': cutoff}}))
    assert any('cutoff gap gate' in warning for warning in near['warnings'])
    x['system']['geometry']['atoms'][0]['element'] = 'Tc'
    x['system']['charge'] = 1
    x['basis'] = {'shells': [{'atom': 0, 'angular_momentum': 0, 'exponents': [1], 'coefficients': [1]}]}
    # The deliberately insufficient basis cannot support the SCF; mass validation must precede it.
    error = run(x, error=('invalid_input', 'frequencies.masses'))
    assert 'Tc' in error['message'] and 'atom 0' in error['message']


def regression(name):
    source = REG.parent / 'samples/M000005' / name
    x = json.loads((source / 'input.json').read_text())
    d = run(x, source=source)
    r = d['results']
    n = len(r['masses'])*3
    count = {'freq-rhf-water-sto3g': 3, 'freq-uhf-oh-sto3g': 1}[name]
    assert r['wavenumbers']['shape'] == [count] and not r['imaginary_count']
    assert not any('non-stationary' in w for w in d['warnings'])
    # Allow 32 times the larger of difference (h^2) and force scales at
    # these optimized geometries. The external block has an extra 1/M.
    tolerance = 32 * max(float(d['thresholds']['finite_difference_step'])**2, 16*math.sqrt(sys.float_info.epsilon))
    assert r['symmetry_defect']['value'] < tolerance
    for key in ['residual_coupling', 'residual_curvature']:
        assert r['external_modes'][key]['value'] < tolerance / min(float(m['mass']['value']) for m in r['masses'])
    h = r['hessian']['entries']
    modes = r['normal_modes']['entries']
    for i in range(n):
        for j in range(n):
            assert h[i+n*j] == h[j+n*i]
        for j in range(3):
            assert abs(sum(h[i+n*k] for k in range(j,n,3))) < tolerance
    for i in range(count):
        for j in range(count):
            assert abs(sum(modes[i*n+k]*modes[j*n+k] for k in range(n))-(i==j)) < 128*sys.float_info.epsilon
    if count == 3 and 'refine' not in sys.argv:
        return
    x['numerics']['thresholds'] = {STEP: '0.01'}
    coarse = run(x, source=source)['results']
    # Second-order truncation on the scale of these stiff modes, allowing
    # a factor ten for higher derivatives and eigenvalue conditioning.
    for u, v in zip(r['wavenumbers']['values'],coarse['wavenumbers']['values']):
        assert math.isclose(float(u),float(v),rel_tol=10*0.01**2)


if len(sys.argv) > 3:
    regression(sys.argv[3])
else:
    contract()
