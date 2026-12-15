"""Real core-start runs and disposable stored-reference corruption tests."""
from copy import deepcopy
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / 'tools'))
from mahoqc_regression import exact, jsontext
from mahoqc_regression.compare import compare_with_self_reference
from mahoqc_regression.documents import DocumentError, revision_problem
from mahoqc_regression.tree import Tree, expected_echo, run_case

PROGRAM = Path(sys.argv[1]).resolve()
NAME = 'freq-h2-harness'
TAG = 'binary64'
SCALAR = exact.parse_scalar_tag(TAG)
NUMBER = jsontext.JsonNumber
STEP = 'finite_difference_step'


def check(root):
    reg = root / 'regressions'
    directory = reg / 'M000005' / NAME
    directory.mkdir(parents=True)
    (reg / 'molecules').mkdir()
    shutil.copy(ROOT / 'regressions/molecules/h2.xyz', reg / 'molecules')
    spec = {'schema': {'name': 'mahoqc-comparison', 'version': 1}, 'program': 'mahoqc-frequencies',
            'speed': 'fast', 'quantities': [
                {'path': 'results.hessian', 'justification': 'Repeat of the identical binary64 file; allow one spacing at unit scale.',
                 'tolerance': {'kind': 'floating_point', 'unit': 'hartree_per_bohr_squared',
                               'absolute': {TAG: '2.23e-16'}}},
                {'path': 'results.external_modes.count', 'integer': {TAG: 'exact'},
                 'justification': 'Rigid rank is discrete.'}]}
    (directory / 'comparison.json').write_text(json.dumps(spec))
    tree = Tree(reg, ROOT)
    os.environ.update(MAHOQC_BASIS_DATA_DIR=str(root / 'absent'), MAHOQC_ISOTOPE_DATA_DIR=str(root / 'absent'))
    for explicit in (False, True):
        doc = jsontext.load_file(ROOT / 'samples/M000005/freq-rhf-water-sto3g/input.json')
        doc['system']['geometry']['file'] = '../../molecules/h2.xyz'
        if explicit:
            doc['method'].update(max_iterations=NUMBER('90'), guess={'kind': 'core'})
            doc['basis']['functions'] = 'cartesian'
            doc['symmetry'] = {'enabled': False}
            doc['numerics']['thresholds'] = {STEP: NUMBER('1.000000000000000012340E-02'),
                'energy_change': '1.00e-10', 'orbital_gradient': NUMBER('1.000e-9'),
                'overlap_eigenvalue': '1.0e-7', 'symmetry_distance': '1.000000000000000001e-8'}
            doc['frequencies'] = {'masses': [{'atom': NUMBER(i), 'mass': {
                'unit': 'unified_atomic_mass_unit', 'value': value}}
                for i, value in [('1', '2.000'), ('0', NUMBER('1.000e0'))]]}
        (directory / 'input.json').write_bytes(jsontext.dump_bytes(doc))
        case = tree.load_case(NAME)
        if not explicit:
            other = run_case(tree, case, exact.parse_scalar_tag('binary32'), PROGRAM, root / 'runs')
            assert not other.problems, other.problems
        run = run_case(tree, case, SCALAR, PROGRAM, root / 'runs')
        assert not run.problems, run.problems
        out = run.document
        assert expected_echo(case, SCALAR, output=out) == out['input']
        dirty = revision_problem(out, 'test') is not None
        path, files = case.self_reference_path(TAG), case.self_reference_files(TAG)
        command = [sys.executable, ROOT / 'tools/update-reference.py', '--case', NAME, '--scalar-type', TAG,
                   '--regression-dir', reg, '--from-output', run.output_path, '--output-files', run.side_car_directory]
        update = subprocess.run(command, capture_output=True, text=True)
        stored = deepcopy(out)
        del stored['run']
        if dirty:
            assert update.returncode == 1 and 'does not identify a commit' in update.stdout, update
            assert not path.exists()
            # Preserve the real dirty marker for negative stored-file tests.
            path.write_bytes(jsontext.dump_bytes(stored))
            files.mkdir()
            for item in run.side_car_directory.glob('*.bin'):
                shutil.copy(item, files)
        else:
            assert update.returncode == 0, update
        baseline = tree.check_one(NAME)
        assert len(baseline) == int(dirty) and all('does not identify a commit' in p for p in baseline), baseline

        def compare():
            return compare_with_self_reference(out, run.side_car_directory, jsontext.load_file(path), files, case.comparison)

        assert compare().passed
        regression = subprocess.run([sys.executable, ROOT / 'tools/run-regression.py', '--case', NAME,
                                     '--scalar-type', TAG, '--regression-dir', reg, '--program', PROGRAM,
                                     '--work-dir', root / 'compare'], text=True, capture_output=True)
        assert regression.returncode == int(dirty), regression
        if dirty:
            assert 'does not identify a commit' in regression.stdout, regression

        def corrupt(change, reason):
            bad = deepcopy(stored)
            change(bad)
            path.write_bytes(jsontext.dump_bytes(bad))
            errors = tree.check_one(NAME)
            assert any(reason in e for e in errors), (reason, errors)
            print('Rejected:', reason)

        for key in out['thresholds']:
            corrupt(lambda d: d['thresholds'].pop(key), 'threshold keys')
            corrupt(lambda d: d['thresholds'].update({key: NUMBER('0')}), key)
        corrupt(lambda d: d['thresholds'].update(max_force=NUMBER('1')), 'threshold keys')
        corrupt(lambda d: d['thresholds'].update(gradient_symmetry='1'), 'gradient_symmetry')
        corrupt(lambda d: d['results'].update(symmetry=d['results']['reference'].pop('symmetry')), 'reference.symmetry')
        corrupt(lambda d: d['results']['reference']['symmetry'].update(selection='historical_off'), 'reference.symmetry')
        corrupt(lambda d: d['input']['method'].update(max_iterations=NUMBER('201')), 'input.method')
        corrupt(lambda d: d['input']['numerics']['thresholds'].update({STEP: '0.010'}), 'input.numerics')
        if explicit:
            for key in doc['numerics']['thresholds']:
                corrupt(lambda d: d['thresholds'].update({key: NUMBER('0.02')}), 'override')
            corrupt(lambda d: d['input']['numerics']['thresholds'].update(
                {STEP: NUMBER('1.00000000000000001234e-2')}), 'input.numerics')
            corrupt(lambda d: d['input']['numerics']['thresholds'].update(
                {STEP: '1.000000000000000012340E-02'}), 'input.numerics')
            corrupt(lambda d: d['input']['frequencies']['masses'].reverse(), 'input.frequencies')
            corrupt(lambda d: d['input']['frequencies']['masses'][0]['mass'].update(value='2'), 'input.frequencies')
            unavailable = deepcopy(out)
            unavailable['results']['reference']['symmetry']['detected_group'] = 'undetermined'
            unavailable['thresholds'].update(symmetry_distance=None, symmetry_arithmetic=None)
            assert expected_echo(case, SCALAR, output=unavailable) == out['input']
            unavailable['thresholds']['symmetry_distance'] = NUMBER('1')
            try:
                expected_echo(case, SCALAR, output=unavailable)
                raise AssertionError('mixed null geometry limits')
            except DocumentError as error:
                assert 'Expected null' in error.problems[0]
        else:
            corrupt(lambda d: d['thresholds'].update({STEP: NUMBER('0.02')}), 'input.numerics')
        path.write_bytes(jsontext.dump_bytes(stored))
        (files / out['results']['hessian']['file']).write_bytes(b'truncated')
        assert not compare().passed and len(tree.check_one(NAME)) > len(baseline)
        path.unlink()
        shutil.rmtree(files)

    (reg / 'molecules/atom.xyz').write_text('1\nSingle atom\nHe 0 0 0\n')
    atom = jsontext.load_file(ROOT / 'samples/M000005/freq-rhf-water-sto3g/input.json')
    atom['system']['geometry']['file'] = '../../molecules/atom.xyz'
    (directory / 'input.json').write_bytes(jsontext.dump_bytes(atom))
    case = tree.load_case(NAME)
    single = run_case(tree, case, SCALAR, PROGRAM, root / 'runs')
    assert not single.problems, single.problems
    assert all(single.document['thresholds'][k] is None for k in ('symmetry_distance', 'symmetry_arithmetic'))


with tempfile.TemporaryDirectory() as tmp:
    check(Path(tmp))
