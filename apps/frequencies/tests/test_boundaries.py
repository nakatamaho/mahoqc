"""M5 H2 boundaries: input fidelity, displaced failures and publication."""
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / 'tools'))
from mahoqc_regression import jsontext

BIN = Path(sys.argv[1]).resolve().parent
STEP = 'finite_difference_step'
ENV = os.environ.copy()
for key in ('MAHOQC_ISOTOPE_DATA_DIR', 'MAHOQC_BASIS_DATA_DIR'):
    ENV.pop(key, None)


def molecule(distance=1.4, shift=0, axis=2, kind='binary64', **limits):
    atoms = [{'element': 'H', 'position': [shift+z if i == axis else 0 for i in range(3)]}
             for z in (0, distance)]
    return {'schema': {'name': 'mahoqc-input', 'version': 2},
            'system': {'geometry': {'atoms': atoms, 'unit': 'bohr'}, 'charge': 0, 'multiplicity': 1},
            'basis': {'name': 'sto-3g'}, 'method': {'name': 'rhf'}, 'symmetry': {'enabled': False},
            'numerics': {'scalar_type': kind, 'thresholds': limits}, 'output': {'prefix': 'test'}}


def invoke(root, doc, program='frequencies', error=None):
    before = set(root.iterdir())
    text = doc if isinstance(doc, str) else json.dumps(doc)
    p = subprocess.run([BIN / ('mahoqc-'+program), '-'], input=text, cwd=root, env=ENV,
                       capture_output=True, text=True)
    assert not p.stderr, p.stderr
    data = json.loads(p.stdout)
    if error:
        assert p.returncode == 1 and 'results' not in data, data.get('status')
        e = data['error']
        assert (e['kind'], e['location']) == error, e
        if error[0] != 'io_failure':
            assert set(root.iterdir()) == before, 'premature publication'
        return e['message']
    assert p.returncode == 0, data.get('error')
    return data, jsontext.loads(p.stdout)


def replay(root):
    for token in ('0.0100000000000000001234', '1.0000000000000000123400E-02'):
        for raw in (token, json.dumps(token)):
            text = json.dumps(molecule(finite_difference_step='TOKEN')).replace('"TOKEN"', raw)
            first, output = invoke(root, text)
            echo = output['input']
            assert echo['numerics']['thresholds'][STEP] == jsontext.loads(raw), 'step token or kind'
            assert first['thresholds'][STEP] == 0.01
            _, again = invoke(root, jsontext.dumps(echo))
            assert again['input'] == echo and again['results'] == output['results'], 'replay'


def publication(root):
    x = molecule()
    invoke(root, x)
    hessian = root / 'test.hessian.bin'
    modes = root / 'test.normal_modes.bin'
    control = hessian.read_bytes()
    assert len(control) == 36*8
    hessian.unlink()
    modes.unlink()
    modes.mkdir()
    marker = modes / 'marker'
    marker.write_bytes(b'keep')
    for prior in (False, True):
        if prior:
            hessian.write_bytes(b'previous')
        invoke(root, x, error=('io_failure', 'output.directory'))
        assert marker.read_bytes() == b'keep' and list(modes.iterdir()) == [marker]
        assert not list(root.rglob('*.partial-*')), 'temporary cleanup'
        assert hessian.read_bytes() == control, 'complete published Hessian'
    # A successful restart read must not archive coefficients before J1 passes.
    start = molecule(1)
    start['output']['prefix'] = 'start'
    scf, _ = invoke(root, start, 'scf')
    (root / 'start.json').write_text(json.dumps(scf))
    hessian.write_bytes(b'previous')
    x = molecule(1, finite_difference_step='0.01')
    x['method']['guess'] = {'kind': 'restart', 'file': 'start.json'}
    assert 'curvature' in invoke(root, x, error=('numerical_failure', None))
    assert hessian.read_bytes() == b'previous'


def gradient_range_and_rigid_rank(root):
    short = molecule(1e-14, kind='binary32')
    short['basis'] = {'functions': 'spherical', 'shells': [
        {'atom': 0, 'angular_momentum': 0, 'exponents': [1], 'coefficients': [1]}]}
    # The energy fits; the nuclear gradient intermediate does not.
    with tempfile.TemporaryDirectory() as tmp:
        invoke(Path(tmp), short, 'scf')
    for client, context in [('scf-gradient', ''), ('optimize', 'Evaluation 1 (initial point): '),
                            ('frequencies', 'Evaluation 1 (reference): ')]:
        message = invoke(root, short, client, ('invalid_input', 'system.geometry'))
        assert message == ('Detected group: Dinfh; ' + context +
                           'The nuclear repulsion gradient exceeds the range of binary32'), message

    atom = molecule()
    atom['system']['geometry']['atoms'] = [{'element': 'He', 'position': [0, 0, 0]}]
    with tempfile.TemporaryDirectory() as tmp:
        ordinary, _ = invoke(Path(tmp), atom)
        assert ordinary['results']['external_modes']['count'] == 3
    atom['frequencies'] = {'masses': [
        {'atom': 0, 'mass': {'unit': 'unified_atomic_mass_unit', 'value': '1e-20'}}]}
    message = invoke(root, atom, error=('numerical_failure', None))
    assert message == 'Detected group: O(3); Unresolved rigid-motion rank', message


def failures(root):
    numerical = ('numerical_failure', None)
    for client, distance, cutoff, number in [('optimize', 1, 1.79, 2), ('frequencies', 1.4, 1.6593, 7)]:
        invoke(root, molecule(distance, overlap_eigenvalue=2), client, ('invalid_input', 'basis'))
        message = invoke(root, molecule(distance, overlap_eigenvalue=cutoff), client, numerical)
        assert f'Evaluation {number}' in message and 'rank changed from 1' in message and 'to 0' in message, message
    for step in ('0.005', '0.01', '0.02'):
        message = invoke(root, molecule(1, finite_difference_step=step), error=numerical)
        assert 'Coordinate 2 (+h, -h): failed consistency check: curvature' in message, message
    # Real fixed excited occupation, verified separately from the displaced solve.
    x = molecule()
    occupied = {'species': 'sigma_u+', 'alpha': 1, 'beta': 1}
    x['symmetry'] = {'enabled': True, 'occupations': [{'species': 'sigma_g+', 'alpha': 0, 'beta': 0}, occupied]}
    with tempfile.TemporaryDirectory() as tmp:
        scf, _ = invoke(Path(tmp), x, 'scf')
        assert scf['results']['symmetry']['occupations'] == [occupied]
    message = invoke(root, x, error=numerical)
    assert 'Evaluation 2 (coordinate 0 +h)' in message and 'overlap' in message, message
    for distance, shift, limits in [(1.3515625, 32770, {}), (1.34375, 16386, {STEP: '0.006'})]:
        message = invoke(root, molecule(distance, shift, kind='binary32', **limits), error=numerical)
        assert 'coordinate 2 +h' in message and 'recenter' in message and 'higher precision' in message, message
        with tempfile.TemporaryDirectory() as tmp:
            invoke(Path(tmp), molecule(distance, kind='binary32', **limits))
    assert not list(root.iterdir())


def frame(root):
    for distance in (1, 1.4):
        def stretch(shift, axis):
            data, _ = invoke(root, molecule(distance, shift, axis))
            return data['results']['wavenumbers']['values'][0], data['thresholds'][STEP]
        reference, h = stretch(0, 2)
        rotated, _ = stretch(2, 0)
        # Same axial stencil up to permutation. Allow 128 unit-scale
        # roundings amplified by subtraction, not an arbitrary rotation bound.
        assert math.isclose(reference, rotated, rel_tol=128*sys.float_info.epsilon/h)


for test in (gradient_range_and_rigid_rank, failures, publication, replay, frame):
    with tempfile.TemporaryDirectory() as directory:
        test(Path(directory))
