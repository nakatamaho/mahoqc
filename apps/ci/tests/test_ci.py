"""M7 part F: CLI boundary, restart archive, label evidence and independent FCIDUMP readback."""
from pathlib import Path
from tempfile import TemporaryDirectory
from fractions import Fraction as Q
from hashlib import sha256
import json
import re
import math
import subprocess
import sys

from roundtrip import read, rounded

CI, DUMP = map(Path, sys.argv[1:3])
SCF = CI.with_name('mahoqc-scf')
TYPES = ['binary32', 'binary64'] + [t for t, flag in zip(['binary128', 'mpfr'], sys.argv[4:]) if flag == 'ON']


def molecule(**ci):
    return {'schema': {'name': 'mahoqc-input', 'version': 2},
            'system': {'geometry': {'unit': 'bohr', 'atoms': [
                {'element': 'H', 'position': [0, 0, z]} for z in [0, 1.4]]}, 'charge': 0, 'multiplicity': 1},
            'method': {'name': 'rhf'}, 'basis': {'name': 'sto-3g'}, 'numerics': {'scalar_type': 'binary64'},
            'output': {'prefix': 'run'}, 'ci': {'method': 'fci', **ci}}


def invoke(doc, program=CI, failure=None, cwd=Path('.')):
    p = subprocess.run([program, '-'], cwd=cwd, input=json.dumps(doc), capture_output=True, text=True)
    assert not p.stderr, p.stderr
    out = json.loads(p.stdout)
    assert out['schema'] == {'name': 'mahoqc-output', 'version': 3} and out['provenance']['program'] == program.name
    if failure:
        assert p.returncode == 1 and out['status'] == 'error' and 'results' not in out, (failure, out.get('error'))
        assert (out['error']['kind'], out['error']['location']) == failure, (failure, out['error'])
    else:
        assert p.returncode == 0 and out['status'] == 'success', out.get('error')
    return out


def contract():
    for key, bad in [('method', 1), ('method', 'mp2'), ('roots', True), ('roots', 0), ('multiplicity', 2),
                     ('twice_ms', -1), ('species', 'missing'), ('solver', 'iterative'), ('memory_mib', 0),
                     ('memory_mib', 2**43), ('leading_determinants', -1), ('max_iterations', 0),
                     ('write_integrals', 1), ('frozen_core', 2), ('write_vectors', True),
                     ('active_orbitals', 2), ('active_electrons', 2)]:
        invoke(molecule(**{key: bad}), failure=('invalid_input', 'ci.' + key))
    for opts, key in [({}, 'active_electrons'), ({'active_electrons': 2}, 'active_orbitals'),
                      ({'active_electrons': 1}, 'active_electrons'), ({'frozen_core': 0}, 'frozen_core')]:
        invoke(molecule(method='casci', **opts), failure=('invalid_input', 'ci.' + key))
    invoke(molecule() | {'ci': {}}, failure=('invalid_input', 'ci.method'))
    invoke(molecule() | {'ci': None}, failure=('invalid_input', 'ci'))
    invoke(molecule() | {'method': {'name': 'uhf'}}, failure=('unsupported', 'method.name'))
    complex_names = {'complex', 'complex64', 'complex128', 'complex_binary32',
                     'complex_binary64', 'complex_binary128', 'complex_mpfr'}
    for kind in sorted(complex_names | ({'binary128', 'mpfr'} - set(TYPES))):
        invoke(molecule() | {'numerics': {'scalar_type': kind}}, failure=('unsupported', 'numerics.scalar_type'))
    for kind in ['complex_garbage', 'complex_', 'unknown']:
        invoke(molecule() | {'numerics': {'scalar_type': kind}}, failure=('invalid_input', 'numerics.scalar_type'))
    for key in ['ci_residual', 'ci_energy_change', 'ci_cluster']:
        d = molecule()
        d['numerics']['thresholds'] = {key: '1e-22'}
        invoke(d, failure=('invalid_input', 'numerics.thresholds.' + key))
    invoke(molecule(roots=3), failure=('invalid_input', 'ci.roots'))
    invoke(molecule(method='cis', frozen_core=1), failure=('invalid_input', 'ci.roots'))
    invoke(molecule(), SCF, ('invalid_input', 'ci'))
    invoke(molecule(solver='davidson', max_iterations=1), failure=('not_converged', None))
    assert not list(Path('.').glob('run.*'))
    # 126 covered strings, each with 25 singles and 210 pairs. Two MiB
    # covers either the shared table or the solver, not their live sum
    # with 10^4 doubles. Three permits entry into the one-step solve.
    d = molecule(method='cisd', roots=3, solver='davidson', max_iterations=1, memory_mib=2)
    d['symmetry'] = {'enabled': False}
    d['system']['geometry']['atoms'] = [{'element': 'H', 'position': [0, 0, 4*i+z]}
                                       for i in range(5) for z in (0, 1.4)]
    invoke(d, failure=('invalid_input', 'ci.memory_mib'))
    d['ci']['memory_mib'] = 3
    invoke(d, failure=('not_converged', None))
    # 441 determinants, 196 singlets. The dense image and returned root
    # arrays put the simultaneous payload above 2 MiB before diagonalization.
    d = molecule(solver='dense', roots=135, leading_determinants=0, memory_mib=2)
    d['symmetry'] = {'enabled': False}
    d['system']['geometry']['atoms'] = [{'element': 'Be', 'position': [0]*3}]
    d['basis'] = {'shells': [{'atom': 0, 'angular_momentum': 0, 'exponents': [x], 'coefficients': [1]}
                             for x in (64, 16, 4, 1, 0.25, 0.0625, 0.015625)]}
    invoke(d, failure=('invalid_input', 'ci.memory_mib'))
    out = invoke(molecule())
    assert out['input']['ci'] == dict(method='fci', multiplicity=1, twice_ms=0, solver='auto', roots=1,
                                     species='R1.8', max_iterations=100, memory_mib=1024, frozen_core=0,
                                     leading_determinants=5, write_integrals=False)
    assert 'ci_integrals' not in out['results']
    full = out['results']['ci']
    assert full['roots'][0]['energy']['value'] < out['results']['energy']['total']['value']
    hf = out['results']['energy']['total']['value']
    assert hf == full['reference_energy']['value']
    low, high = invoke(molecule(roots=2))['results']['ci']['roots']
    # In this two-dimensional block the RHF diagonal is the spectral
    # average with weights equal to squared '20' amplitudes. Positive pair
    # coupling gives opposite signs in the lower state. Allow 64 unit-scale
    # epsilons for the small eigensolve, subtraction and normalization.
    tol = 64*sys.float_info.epsilon
    for root in (full['roots'][0], low, high):
        assert abs(root['relative_energy']['value'] - (root['energy']['value'] - hf)) <= tol
        first, second = root['leading']
        assert [first['occupation'], second['occupation']] == (['02', '20'] if root is high else ['20', '02'])
        a, b = first['coefficient'], second['coefficient']
        assert a > abs(b) and (b > 0 if root is high else b < 0)
        assert abs(a*a + b*b - 1) <= tol
        assert abs(b*b - (hf-low['energy']['value'])/(high['energy']['value']-low['energy']['value'])) <= tol
    assert full['orbitals']['inactive'] == [] and full['blocks'][0]['spin_states'] == 2
    frozen = invoke(molecule(frozen_core=1))['results']['ci']
    assert frozen['orbitals']['inactive'] == [0] and frozen['orbitals']['active_electrons'] == 0
    assert frozen['blocks'][0]['spin_states'] == 1
    # CI-EQ-002: freezing the only occupied orbital leaves just the HF constant.
    assert abs(frozen['core_energy']['value'] - full['reference_energy']['value']) < 32*sys.float_info.epsilon
    cas = invoke(molecule(method='casci', active_orbitals=1, active_electrons=2))['results']['ci']
    assert cas['orbitals']['secondary'] == 1 and cas['space']['levels'] is None
    assert cas['roots'][0]['leading'][0]['occupation'] == '2'


def lost_products():
    """A nonzero product of the transformation that underflows counts as zero, not as a failure."""
    # HeH+ at 20 bohr: true couplings below the range of binary32, on every processor. LiH at
    # 3.0 bohr: rounding errors of coefficients that vanish by symmetry, so only with it.
    for atoms, charge, controls in ((('He', 'H', 20), 1, (True, False)), (('Li', 'H', 3), 0, (True,))):
        for enabled in controls:
            found = []
            for scalar in ('binary32', 'binary64'):
                d = molecule(roots=2)
                d['numerics']['scalar_type'] = scalar
                d['symmetry'] = {'enabled': enabled}
                d['system']['charge'] = charge
                d['system']['geometry']['atoms'] = [{'element': atoms[0], 'position': [0]*3},
                                                    {'element': atoms[1], 'position': [0, 0, atoms[2]]}]
                results = invoke(d)['results']
                found.append([root['energy']['value'] for root in results['ci']['roots']])
                if charge and scalar == 'binary32':
                    assert abs(found[-1][0] - results['energy']['total']['value']) <= 1e-6
            assert len(found[0]) == 2 and all(abs(x - y) <= 2e-5 for x, y in zip(*found)), (atoms, found)


def replay():
    for scalar in TYPES:
        directory = Path(scalar)
        directory.mkdir()
        (directory / 'copies').mkdir()
        d = molecule(method='cisd', solver='davidson', roots=2, write_integrals=True, leading_determinants=1)
        d['numerics']['scalar_type'] = scalar
        if scalar == 'mpfr':
            d['numerics']['precision_bits'] = 320
        start = {k: v for k, v in d.items() if k != 'ci'}
        saved = invoke(start, SCF, cwd=directory)
        (directory / 'start.json').write_text(json.dumps(saved))
        d['method']['guess'] = {'kind': 'restart', 'file': 'start.json'}
        d['output']['directory'] = 'copies'
        d['numerics']['thresholds'] = {'ci_residual': '0.00017', 'ci_energy_change': '0.00019'}
        out = invoke(d, cwd=directory)
        echo = out['input']
        assert echo['method']['guess']['kind'] == 'restart' and 'record' in echo['method']['guess']
        for key, value in d['numerics']['thresholds'].items():
            assert echo['numerics']['thresholds'][key] == value
        for key, value in d['ci'].items():
            assert echo['ci'][key] == value
        assert {k for k in out['thresholds'] if k.startswith('ci_')} == {
            'ci_' + key for key in 'residual energy_change spin_squared angular cluster generator resolution gap metric'.split()}
        assert out['results']['ci']['solver'][0]['kind'] == 'davidson'
        assert all(len(root['leading']) == 1 for root in out['results']['ci']['roots'])
        for path in directory.iterdir():
            if path.is_file():
                path.unlink()
        again = invoke(echo, cwd=directory)
        for key in ('input', 'results', 'thresholds', 'warnings'):
            assert again[key] == out[key], (scalar, key)
        (directory / 'start.json').write_text(json.dumps(out))
        invoke(d, failure=('invalid_input', 'method.guess.file'), cwd=directory)


def labels():
    for spin, ms in [(1, 0), (3, -2)]:
        out = invoke(molecule(method='cis', multiplicity=spin, twice_ms=ms, roots=50))
        ci = out['results']['ci']
        assert out['input']['ci']['species'] == 'all' and len(ci['blocks']) == 8
        assert ci['space']['levels'] == ([1] if spin == 1 else [0, 1])
        assert ci['space']['equals_determinant_truncation'] and ci['space']['reference_multiplet_excluded']
        assert sum(b['roots'] for b in ci['blocks']) == len(ci['roots']) == 1
        root = ci['roots'][0]
        assert root['angular_momentum'] == {'operator': 'lambda_squared', 'value': 0, 'quantum_number': 0}
        assert root['full_group_label'] == 'sigma_u+'
        assert abs(root['spin_squared']['value'] - (spin-1)) < out['thresholds']['ci_spin_squared']
    d = molecule(method='fci', species='all', frozen_core=2, multiplicity=2, twice_ms=-1, roots=5)
    d['method']['name'] = 'rohf'
    d['system']['multiplicity'] = 4
    d['system']['geometry']['atoms'] = [{'element': 'N', 'position': [0]*3}]
    out = invoke(d)
    ci = out['results']['ci']
    assert ci['angular_route']['operator'] == 'l_squared' and ci['angular_route']['axes'] == list('xyz')
    assert sorted(r['full_group_label'] for r in ci['roots']) == ['D_u']*5 + ['P_u']*3
    for root in ci['roots']:
        assert abs(root['spin_squared']['value'] - 0.75) < out['thresholds']['ci_spin_squared']
        assert abs(root['spin'] - 0.5) < out['thresholds']['ci_spin_squared']
        number = 2 if root['full_group_label'] == 'D_u' else 1
        assert root['angular_momentum']['quantum_number'] == number
        assert abs(root['angular_momentum']['value'] - number*(number+1)) <= out['thresholds']['ci_angular']
    for model in ['cis', 'cisd']:
        d['ci']['method'] = model
        info = invoke(d)['results']['ci']['space']
        assert info['levels'] == ([0, 1] if model == 'cis' else [0, 1, 2])
        assert info['equals_determinant_truncation'] is False
        assert info['note'] == ('The class-sector space contains the determinant ROHF ' + model.upper() +
                                ' space and further determinants; see the manual.')
    # Cut nonsingleton angular cluster: values survive, labels do not.
    d = molecule(roots=2, species='R1.1')
    d['system']['geometry']['atoms'] = [{'element': 'Be', 'position': [0]*3}]
    for root in invoke(d)['results']['ci']['roots']:
        assert root['full_group_label'] is None and root['angular_momentum']['quantum_number'] is None
        assert root['angular_momentum']['value'] >= 0
    # Equilateral H3+: two empty codes. Dense first-omitted evidence
    # covers the lowest cluster, but the capped Davidson bound cannot.
    d = molecule(species='all')
    d['system']['charge'] = 1
    d['system']['geometry']['atoms'] = [{'element': 'H', 'position': xyz}
                                       for xyz in [[-1, 0, 0], [1, 0, 0], [0, math.sqrt(3), 0]]]
    for solver, expected in [('dense', 'R1.4'), ('davidson', None)]:
        d['ci']['solver'] = solver
        ci = invoke(d)['results']['ci']
        assert ci['blocking']['parent'] == 'D3h' and ci['angular_route'] is None
        assert [r['full_group_label'] for r in ci['roots']] == [None, expected]
        assert all(r['angular_momentum'] is None for r in ci['roots'])
        assert sum(not b['spin_states'] for b in ci['blocks']) == 2


def publication(request, source, archive):
    archive.write_text(json.dumps(source | {'status': 'error'}))
    invoke(request | {'file': 'refused'}, DUMP, ('invalid_input', 'source'))
    assert not Path('refused').exists()
    archive.write_text(json.dumps(source))
    Path('dangling').symlink_to('absent')
    invoke(request | {'file': 'dangling'}, DUMP, ('invalid_input', 'file'))
    assert Path('dangling').is_symlink() and not Path('absent').exists()
    invoke(request | {'file': 'x'*300}, DUMP, ('io_failure', None))
    assert not list(Path('.').glob('*.partial-*'))
    if Path('/dev/full').exists():
        with open('/dev/full', 'wb') as sink:
            p = subprocess.run([DUMP, '-'], input=json.dumps(request | {'file': 'complete'}),
                               text=True, stdout=sink, stderr=subprocess.PIPE)
        assert p.returncode == 1 and p.stderr == 'mahoqc-fcidump: cannot write the output document\n'
        assert Path('complete').read_bytes() == Path(request['file']).read_bytes()


def roundtrip():
    # Exact midpoint controls on either side of a binade and at zero.
    assert rounded(1-Q(1, 2**54), 53, 'binary64') == rounded(1+Q(1, 2**53), 53, 'binary64') == 1
    assert rounded(-Q(1, 2**150), 24, 'binary32') == 0
    assert rounded(Q(3, 2**150), 24, 'binary32') == Q(1, 2**148)
    assert rounded(1+Q(1, 2**100), 113, 'binary128') == 1+Q(1, 2**100)
    for scalar in TYPES:
        for case in ['singlet', 'triplet', 'empty'] + (['frozen'] if scalar == 'binary64' else []):
            d = molecule(write_integrals=True)
            if case == 'empty':
                d['ci'].update(method='casci', active_orbitals=0, active_electrons=0)
            if case == 'frozen':
                d['ci']['frozen_core'] = 1
                d['system']['geometry']['atoms'] = [{'element': 'Li', 'position': [0]*3},
                                                    {'element': 'H', 'position': [0, 0, 3]}]
            if case == 'triplet':
                d['ci'].update(multiplicity=3, twice_ms=-2)
                # The only triplet has one electron in each orbital, not the RHF label.
                d['ci']['species'] = 'all'
            d['numerics']['scalar_type'] = scalar
            d['output']['directory'] = 'arrays'
            directory = Path(scalar + case)
            directory.mkdir()
            (directory / 'arrays').mkdir()
            source = invoke(d, cwd=directory)
            archive = directory / 'run.json'
            archive.write_text(json.dumps(source))
            request = {'source': str(archive), 'file': directory.name + '.dat'}
            out = invoke(request, DUMP)['results']['fcidump']
            text = Path(request['file']).read_text()
            read(text, source, out, directory / 'arrays')
            if case == 'empty':
                assert 'NORB=0, NELEC=0,' in text and not out['one_body_records'] and not out['two_body_records']
                continue
            if case == 'frozen':
                assert 'NORB=5, NELEC=2,' in text and source['results']['ci']['orbitals']['inactive'] == [0]
            invoke(request, DUMP, ('invalid_input', 'file'))
            assert Path(request['file']).read_text() == text
            if scalar == 'binary64' and case == 'singlet':
                publication(request, source, archive)
                token = text.split('/')[1].split()[0]
                adjacent = repr(math.nextafter(float(token), 0))
                for bad in [text.replace('2 1 2 1', '2 2 1 1'), text.replace('/\n', '/\n-'),
                            text.replace(token, adjacent, 1), re.sub(r'ORBSYM=[\d,]+', 'ORBSYM=', text),
                            text + text.splitlines()[-1] + '\n']:
                    try:
                        read(bad, source, out | {'sha256': sha256(bad.encode()).hexdigest()}, directory / 'arrays')
                    except AssertionError:
                        continue
                    raise AssertionError('reader accepted malformed file: ' + bad)
            for key in ['one_body', 'two_body']:
                desc = source['results']['ci_integrals'][key]
                path = directory / 'arrays' / desc['file']
                raw = path.read_bytes()
                path.write_bytes(bytes([raw[0] ^ 1]) + raw[1:])
                invoke(request | {'file': 'bad'}, DUMP, ('invalid_input', 'source.file'))
                assert not Path('bad').exists()
                path.write_bytes(raw)
    source = invoke(molecule(write_integrals=True, species='all'))
    Path('all.json').write_text(json.dumps(source))
    request = {'source': 'all.json', 'file': 'all.dat'}
    invoke(request, DUMP, ('invalid_input', 'species'))
    invoke(request | {'species': 'missing'}, DUMP, ('invalid_input', 'species'))
    selected = source['results']['ci']['roots'][0]['label']
    out = invoke(request | {'species': selected}, DUMP)['results']['fcidump']
    read(Path('all.dat').read_text(), source, out | {'species': selected}, Path('.'))
    source['provenance']['program'] = 'mahoqc-scf'
    Path('all.json').write_text(json.dumps(source))
    invoke(request, DUMP, ('invalid_input', 'source'))


if __name__ == '__main__':
    import os
    with TemporaryDirectory() as tmp:
        os.chdir(tmp)
        {'contract': lambda: (contract(), lost_products()), 'labels': labels, 'replay': replay, 'roundtrip': roundtrip}[sys.argv[3]]()
