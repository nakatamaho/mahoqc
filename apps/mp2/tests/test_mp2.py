"""M6 D: check publication, replay and failure order, not the energy algorithm."""
import hashlib
import json
import locale
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from types import SimpleNamespace

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / 'tools'))
from mahoqc_regression import exact, jsontext, tree

MP2 = Path(sys.argv[1])
SCF = MP2.with_name('mahoqc-scf')
MODE = sys.argv[2]
WIDE = {name: flag.upper() in ('ON', 'TRUE', '1')
        for name, flag in zip(('binary128', 'mpfr'), sys.argv[3:])}
DEFAULT = {'frozen_core': 0, 'memory_mib': 512}


def molecule(elements=('H', 'H'), spin=1, method='rhf', scalar='binary64'):
    atoms = [{'element': element, 'position': [0, 0, i * 1.4]} for i, element in enumerate(elements)]
    return {'schema': {'name': 'mahoqc-input', 'version': 2},
            'system': {'geometry': {'atoms': atoms, 'unit': 'bohr'}, 'charge': 0, 'multiplicity': spin},
            'basis': {'name': 'sto-3g'}, 'method': {'name': method}, 'numerics': {'scalar_type': scalar},
            'output': {'prefix': 'run'}}


def invoke(folder, doc, program=MP2, *, failure=None, clean=False):
    folder.mkdir(exist_ok=True)
    before = set(folder.iterdir())
    env = os.environ.copy()
    if clean:
        for key in list(env):
            if key.startswith(('MPFRXX_', 'MPCXX_', 'GMPXX_', 'MAHOQC_TEST_HOSTILE_LOCALE', 'LC_ALL')):
                del env[key]
    text = doc if isinstance(doc, str) else json.dumps(doc)
    process = subprocess.run([program, '-'], cwd=folder, input=text, text=True, capture_output=True, env=env)
    out = json.loads(process.stdout)
    assert out['schema'] == {'name': 'mahoqc-output', 'version': 3}
    assert out['provenance']['program'] == program.name
    assert not process.stderr, process.stderr
    if failure:
        assert process.returncode == 1 and out['status'] == 'error', (program, doc, out)
        error = out['error']
        assert (error['kind'], error['location']) == failure, (failure, error)
        assert 'results' not in out and set(folder.iterdir()) == before, out
        return error['message']
    assert process.returncode == 0 and out['status'] == 'success', (doc, out.get('error'))
    assert 'error' not in out
    return process.stdout


def echo_check(folder, text, output):
    # Compare decimal tokens too, using the same fresh/stored echo path as the harness.
    case = tree.Case('contract', folder, jsontext.loads(text), SimpleNamespace(program=MP2.name), None, 'M6')
    out = jsontext.loads(output)
    tag = case.input['numerics']['scalar_type']
    if tag == 'mpfr':
        tag += '-256'
    expected = tree.expected_echo(case, exact.parse_scalar_tag(tag), output=out)
    assert out['input'] == expected, tree.first_difference(out['input'], expected)


def success(folder, doc):
    output = invoke(folder, doc)
    echo_check(folder, json.dumps(doc), output)
    out = json.loads(output)
    assert out['input']['mp2'] == DEFAULT | doc.get('mp2', {})
    m = out['results']['mp2']
    assert set(m) == {'alpha_alpha', 'beta_beta', 'same_spin', 'opposite_spin', 'correlation',
                      'total', 'canonical_defect', 'alpha', 'beta', 'blocks'}
    for spin in ('alpha', 'beta'):
        assert set(m[spin]) == {'frozen', 'active_occupied', 'active_virtual', 'gap', 'freeze_gap'}
    assert set(m['blocks']) == {'candidates', 'forbidden', 'transformed', 'batch_width', 'peak_payload_bytes'}
    return out


def blocks(out, counts):
    b = out['results']['mp2']['blocks']
    assert all(type(v) is int for v in b.values())
    assert (b['candidates'], b['forbidden'], b['transformed']) == counts, b
    for key in ('batch_width', 'peak_payload_bytes'):
        assert b[key] > 0 if counts[2] else b[key] == 0
    t = out['thresholds']
    assert t['mp2_denominator'] == (2 * t['mp2_gap'] if counts[2] else None)


def contract(root):
    h2 = molecule()
    out = success(root / 'plain', h2)
    hf = json.loads(invoke(root / 'hf', h2, SCF))
    assert out['warnings'] == hf['warnings']
    assert {k: v for k, v in out['results'].items() if k != 'mp2'} == hf['results']
    assert {k: v for k, v in out['thresholds'].items() if not k.startswith('mp2_')} == hf['thresholds']
    assert out['input']['mp2'] == DEFAULT
    assert out['thresholds']['mp2_character_factor'] is None
    # M4 arithmetic allowance for the two STO-3G AOs, not the SCF overlap cutoff.
    ke = 2 * sys.float_info.epsilon
    assert out['thresholds']['mp2_metric'] == 32 * ke / (1 - ke)
    overrides = {'energy_change': '0.1', 'orbital_gradient': '0.1'}
    relaxed = success(root / 'loose', h2 | {'numerics': dict(h2['numerics'], thresholds=overrides)})
    for key, value in overrides.items():
        assert relaxed['input']['numerics']['thresholds'][key] == value
        assert relaxed['thresholds'][key] == float(value)
        assert relaxed['thresholds']['mp2_' + key] == out['thresholds'][key] < float(value), key
    blocks(out, (1, 0, 1))
    # One hole and particle in each spin: 8 + 4 + 2 + 1 binary64 slots.
    assert out['results']['mp2']['blocks']['peak_payload_bytes'] == 120
    assert out['results']['mp2']['blocks']['batch_width'] == 1
    for sym in ({'enabled': False}, {'subgroup': 'C1'}):
        run = success(root / 'working', h2 | {'symmetry': sym, 'mp2': {}})
        blocks(run, (1, 0, 1))
        for name in ('mp2_frame', 'mp2_leakage', 'mp2_character_factor'):
            assert (run['thresholds'][name] is not None) == ('subgroup' in sym)
    empty = success(root / 'empty', molecule(['H'], 2, 'uhf'))
    blocks(empty, (0, 0, 0))
    for spin, counts in [('alpha', (1, 0)), ('beta', (0, 1))]:
        selection = empty['results']['mp2'][spin]
        assert (selection['active_occupied'], selection['active_virtual']) == counts, spin
        assert selection['gap'] is None and selection['freeze_gap'] is None and selection['frozen'] == []
    assert empty['results']['mp2']['correlation']['value'] == 0

    # MP2-EQ-005: H4+ has an alpha pair but only one beta hole.
    h4 = molecule(['H'] * 4, 2, 'uhf')
    h4['system']['charge'] = 1
    m = success(root / 'h4', h4)['results']['mp2']
    for spin, counts in [('alpha', (2, 2)), ('beta', (1, 3))]:
        selection = m[spin]
        assert (selection['active_occupied'], selection['active_virtual']) == counts, spin
        assert selection['freeze_gap'] is None and selection['frozen'] == []
        assert selection['gap']['unit'] == 'hartree' and selection['gap']['value'] > 0
    assert m['alpha_alpha']['value'] < 0
    assert m['beta_beta']['value'] == 0
    assert m['same_spin'] == m['alpha_alpha']

    # Linear triplet H3+: two outer s functions and two tight central s
    # functions. The holes are g,u; both particles are g. Both SS orders
    # coincide in species and inversion forbids the sole candidate.
    odd = molecule(['H'] * 3, 3, 'uhf')
    odd['system']['charge'] = 1
    odd['basis'] = {'shells': [{'atom': i, 'angular_momentum': 0, 'exponents': [x], 'coefficients': [1]}
                               for i, x in [(0, 1), (1, 8), (1, 32), (2, 1)]]}
    forbidden = success(root / 'odd', odd)
    blocks(forbidden, (1, 1, 0))
    assert forbidden['results']['mp2']['correlation']['value'] == 0

    water = json.loads((ROOT / 'regressions/M000004/sym-rhf-water/input.json').read_text())
    water['system']['geometry']['file'] = str(ROOT / 'regressions/molecules/water.xyz')
    water['output'] = {'prefix': 'water'}
    full = success(root / 'full', water)
    blocks(full, (36, 26, 10))
    frozen = success(root / 'frozen', water | {'mp2': {'frozen_core': 1, 'memory_mib': 1}})
    assert frozen['results']['energy'] == full['results']['energy']
    for run in (full, frozen):
        r, t = run['results'], run['thresholds']
        m = r['mp2']
        for name in ('alpha_alpha', 'beta_beta', 'same_spin', 'opposite_spin', 'correlation', 'total',
                     'canonical_defect'):
            assert m[name]['unit'] == 'hartree', name
        assert m['alpha_alpha'] == m['beta_beta'] and m['alpha_alpha']['value'] < 0
        assert m['same_spin']['value'] == 2 * m['alpha_alpha']['value']
        assert m['correlation']['value'] == m['same_spin']['value'] + m['opposite_spin']['value']
        assert m['total']['value'] == r['energy']['total']['value'] + m['correlation']['value']
        assert t['mp2_energy_change'] == t['energy_change'] and t['mp2_orbital_gradient'] == t['orbital_gradient']
        assert t['mp2_gap'] == max(t['mp2_resolution'], 4 * m['canonical_defect']['value'])
        assert m['alpha'] == m['beta']
        spin = m['alpha']
        assert spin['active_virtual'] == 2 and spin['gap']['unit'] == 'hartree'
        if run is full:
            assert spin['frozen'] == [] and spin['active_occupied'] == 5 and spin['freeze_gap'] is None
        else:
            assert spin['frozen'] == [0] and spin['active_occupied'] == 4 and spin['freeze_gap']['unit'] == 'hartree'

    def refuse(doc, location, kind='invalid_input', program=MP2):
        return invoke(root / 'failure', doc, program, failure=(kind, location))

    for app in ('system', 'integrals', 'symmetry', 'scf', 'scf-gradient', 'optimize', 'frequencies'):
        doc = h2 | {'mp2': {}}
        if app == 'symmetry':
            del doc['method']
        refuse(doc, 'mp2', program=MP2.with_name('mahoqc-' + app))
    refuse(h2 | {'method': {'name': 'rohf', 'bad': 1}}, 'method.name', 'unsupported')
    refuse(h2 | {'method': {'name': 'mp2'}}, 'method.name')
    refuse(h2 | {'mp2': []}, 'mp2')
    for key in ('scale', 'same_spin_scale', 'opposite_spin_scale', 'frozen_virtual'):
        refuse(h2 | {'mp2': {key: 1}}, 'mp2.' + key)
    for key, values in [('memory_mib', [0, -1, 1.5, '1', 2**43, 2**63]), ('frozen_core', [-1, True, 2])]:
        for value in values:
            refuse(h2 | {'mp2': {key: value}}, 'mp2.' + key)
    refuse(h2 | {'numerics': dict(h2['numerics'], thresholds={'mp2_gap': 1})}, 'numerics.thresholds.mp2_gap')
    for scalar, built in WIDE.items():
        if not built:
            refuse(molecule(scalar=scalar), 'numerics.scalar_type', 'unsupported')
    refuse(water | {'method': {'name': 'rhf', 'max_iterations': 2}}, None, 'not_converged')
    loose = dict(water['numerics'], thresholds=overrides)
    assert 'achieved' in refuse(water | {'numerics': loose}, None, 'numerical_failure')
    refuse(h2 | {'output': {'directory': 'missing', 'prefix': 'run'}}, 'output.directory', 'io_failure')
    neon = molecule(['Ne'])
    cut = {'frozen_core': 3}
    assert 'alpha frozen boundary 3 splits' in refuse(neon | {'mp2': cut}, 'mp2.frozen_core')
    restart = {'name': 'rhf', 'guess': {'kind': 'restart', 'file': 'missing.json'}}
    refuse(neon | {'method': restart, 'mp2': {'frozen_core': 6}}, 'mp2.frozen_core')
    refuse(neon | {'method': restart, 'mp2': cut}, 'method.guess.file', 'io_failure')
    refuse(neon | {'method': {'name': 'rhf', 'guess': {}}, 'mp2': {'frozen_core': 6}}, 'method.guess.kind')

    source = root / 'neon'
    first = invoke(source, neon, SCF)
    (source / 'start.json').write_text(first)
    neon['method']['guess'] = {'kind': 'restart', 'file': '../neon/start.json'}
    message = invoke(root / 'split', neon | {'mp2': cut}, failure=('invalid_input', 'mp2.frozen_core'))
    assert 'alpha frozen boundary 3 splits' in message


def replay(root, scalar, method):
    doc = molecule(method=method, scalar=scalar)
    source, archive = root / 'source', root / 'archive'
    first = invoke(source, doc, SCF)
    (source / 'start.json').write_text(first)
    guess = {'kind': 'restart', 'file': '../source/start.json'}
    doc['method']['guess'] = guess
    bad = doc | {'method': {'name': 'rhf' if method == 'uhf' else 'uhf', 'guess': guess}}
    invoke(archive, bad, failure=('invalid_input', 'method.guess.file'))
    output = invoke(archive, doc)
    out = jsontext.loads(output)
    record = out['input']['method']['guess']
    assert set(record) == {'kind', 'record'} and record['kind'] == 'restart'
    r = out['results']
    assert ('spin_squared' in r) == (method == 'uhf')
    assert len(r['iterations']) >= 2 and r['iterations'][0]['energy_change'] is None
    assert out['input']['mp2'] == jsontext.loads(json.dumps(DEFAULT))
    assert r['mp2']['opposite_spin'] == r['mp2']['correlation']
    assert float(json.loads(output)['results']['mp2']['correlation']['value']) < 0
    assert r['mp2']['total'] != r['energy']['total']
    files = []
    for name, block in record['record']['orbitals'].items():
        start = jsontext.loads(first)['results']['orbitals'][name]['coefficients']
        copy = block['coefficients']
        assert copy['file'].startswith('run.guess_coefficients_' + name + '.')
        assert (archive / copy['file']).read_bytes() == (source / start['file']).read_bytes()
        files.extend([copy, r['orbitals'][name]['coefficients']])
    files.extend(r['densities'].values())
    assert len(files) == (7 if method == 'uhf' else 3)
    assert {p.name for p in archive.iterdir()} == {f['file'] for f in files}
    for f in files:
        assert hashlib.sha256((archive / f['file']).read_bytes()).hexdigest() == f['sha256']
    shutil.rmtree(source)
    text = jsontext.dumps(out['input'])
    again = invoke(archive, text)
    echo_check(archive, text, again)
    del out['run']
    for result in [again] + ([invoke(archive, text, clean=True)] if MODE == 'hostile' else []):
        other = jsontext.loads(result)
        del other['run']
        assert out == other, tree.first_difference(out, other)
    (archive / 'mp2.json').write_text(output)
    guess['file'] = '../archive/mp2.json'
    for program in (SCF, MP2):
        invoke(source, doc, program, failure=('invalid_input', 'method.guess.file'))
    (archive / copy['file']).write_bytes(b'corrupt')
    invoke(archive, text, failure=('invalid_input', 'method.guess.record'))


if MODE == 'hostile':
    try:
        locale.setlocale(locale.LC_ALL, '')
    except locale.Error:
        sys.exit(77)
    assert locale.localeconv()['decimal_point'] == ','
if MODE == 'contract':
    with tempfile.TemporaryDirectory() as tmp:
        contract(Path(tmp))
else:
    for kind in ['binary64', 'binary32'] + [key for key, enabled in WIDE.items() if enabled]:
        with tempfile.TemporaryDirectory() as tmp:
            replay(Path(tmp), kind, 'uhf' if kind in ('binary64', 'mpfr') else 'rhf')
