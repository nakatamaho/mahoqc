"""M6 D and M10 A0: check publication, replay and failure order, not the energy algorithm."""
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
CC = MP2.with_name('mahoqc-cc')
MODE = sys.argv[2]
WIDE = {name: flag.upper() in ('ON', 'TRUE', '1')
        for name, flag in zip(('binary128', 'mpfr'), sys.argv[3:])}
DEFAULT = {'frozen_core': 0, 'memory_mib': 512}
MEMBERS = ['alpha_alpha', 'beta_beta', 'same_spin', 'opposite_spin', 'correlation', 'total', 'alpha', 'beta',
           'canonical_defect', 'blocks']
ROHF_MEMBERS = MEMBERS[:4] + ['singles', 'alpha_singles', 'beta_singles'] + MEMBERS[4:9] + [
    'reference_checks', 'semicanonical', 'blocks']
ROHF_WARNINGS = ['spin_squared is that of the reference determinant; the first-order wave function is in general '
                 'not a spin eigenfunction', 'stability of the ROHF solution was not tested']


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
    rohf = doc['method']['name'] == 'rohf'
    assert list(m) == (ROHF_MEMBERS if rohf else MEMBERS)
    assert [w for w in out['warnings'] if w in ROHF_WARNINGS] == (ROHF_WARNINGS if rohf else [])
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
    refuse(h2 | {'method': {'name': 'rohf', 'bad': 1}}, 'method.bad')
    refuse(molecule(['H'] * 3, 2), 'system.multiplicity')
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


def value(node):
    assert node['unit'] == 'hartree'
    return float(node['value'])


def budgets(run):
    """B_S + B_c and B_c of docs/verification/mp2.md, "Budgets", in binary64."""
    r, t = run['results'], run['thresholds']
    e, m = sys.float_info.epsilon, r['mp2']
    w = sum(sum(x * x for x in m['semicanonical'][s]['occupied_energies']['values'])**0.5 for s in ('alpha', 'beta'))
    scf = 2 * w * t['mp2_metric'] + 256 * e * abs(value(r['energy']['total'])) + 2 * t['energy_change']
    part = 16 * t['orbital_gradient'] + 8 * t['mp2_metric'] * abs(value(m['correlation']))
    return scf + part, part


def rohf(root):
    """The ROHF output: members, sums, warnings, and the reference that mahoqc-cc prints."""
    nh2 = molecule(['N', 'H', 'H'], 2, 'rohf')
    for atom, position in zip(nh2['system']['geometry']['atoms'], [[0, 0, 0], [1.508, 0, 1.2], [-1.508, 0, 1.2]]):
        atom['position'] = position
    for core in (0, 1):
        out = success(root / 'nh2', nh2 | {'mp2': {'frozen_core': core}})
        m, t = out['results']['mp2'], out['thresholds']
        e = {k: value(m[k]) for k in ROHF_MEMBERS[:9]}
        assert all(x < 0 for x in e.values())
        assert e['singles'] == e['alpha_singles'] + e['beta_singles']
        assert e['same_spin'] == e['alpha_alpha'] + e['beta_beta']
        assert e['correlation'] == e['same_spin'] + e['opposite_spin'] + e['singles']
        assert e['total'] == value(out['results']['energy']['total']) + e['correlation']
        assert t['mp2_denominator'] == 2 * t['mp2_gap'] and t['mp2_gap'] == t['mp2_resolution']
        for spin, occupied in (('alpha', 5), ('beta', 4)):
            assert m[spin]['frozen'] == list(range(core)) and m[spin]['active_occupied'] == occupied - core
            assert m[spin]['active_virtual'] == 7 - occupied and (m[spin]['freeze_gap'] is None) == (core == 0)
        # The reference of mahoqc-cc: the same text for every number.
        other = json.loads(invoke(root / 'cc', nh2 | {'cc': {'frozen_core': core}}, CC))
        for key in ('reference_checks', 'semicanonical', 'alpha', 'beta'):
            assert list(m[key]) == list(other['results']['cc'][key]) and m[key] == other['results']['cc'][key], key
        assert t['mp2_metric'] == other['thresholds']['cc_metric']
        assert m['reference_checks']['spectrum']['gate']['value'] == t['mp2_gap']
        # The SCF results are those of mahoqc-scf; its warnings stay beside the two new ones.
        scf = json.loads(invoke(root / 'scf', nh2, SCF))
        assert {k: v for k, v in out['results'].items() if k != 'mp2'} == scf['results']
        assert sorted(out['warnings']) == sorted(ROHF_WARNINGS + scf['warnings']) and scf['warnings']
        # Symmetry off and C1, at the projected geometry.
        geometry = out['results']['symmetry']['symmetrized_geometry']
        same = nh2 | {'system': nh2['system'] | {'geometry': geometry}, 'mp2': {'frozen_core': core}}
        total, part = budgets(out)
        for controls in ({'enabled': False}, {'subgroup': 'C1'}):
            run = success(root / 'low', same | {'symmetry': controls})
            blocks(run, (1, 0, 1))
            low = run['results']['mp2']
            assert abs(value(low['total']) - e['total']) <= total, (controls, value(low['total']) - e['total'])
            assert all(abs(value(low[k]) - e[k]) <= part for k in ROHF_MEMBERS[:8]), controls
            for name in ('mp2_frame', 'mp2_leakage'):
                assert (run['thresholds'][name] is None) == ('enabled' in controls)

    # One electron in a minimal basis: nothing is left. With more functions the singles are of
    # the size of the squared residual, although there are no doubles.
    atom = molecule(['H'], 2, 'rohf')
    out = success(root / 'h', atom)
    blocks(out, (0, 0, 0))
    m = out['results']['mp2']
    assert all(value(m[k]) == 0 for k in ROHF_MEMBERS[:8]) and value(m['total']) == value(out['results']['energy']['total'])
    assert m['alpha']['gap'] is m['beta']['gap'] is m['alpha']['freeze_gap'] is None
    assert m['semicanonical']['beta']['occupied_energies']['shape'] == [0]
    out = success(root / 'h-large', atom | {'basis': {'name': '6-31g'}})
    blocks(out, (0, 0, 0))
    m = out['results']['mp2']
    residual = value(m['reference_checks']['stationarity']['blocks']['alpha_open_virtual'])
    assert m['same_spin']['value'] == m['opposite_spin']['value'] == m['beta_singles']['value'] == 0
    assert 0 <= -value(m['singles']) <= 1.001 * residual**2 / value(m['alpha']['gap'])
    # Two electrons, one shell, given as ROHF: the doubles of RHF, singles within MP2-EQ-120.
    h2 = molecule(['H', 'H'], 1, 'rohf')
    h2['basis'] = {'name': '6-31g'}
    out = success(root / 'h2', h2)
    m, closed = out['results']['mp2'], success(root / 'rhf', h2 | {'method': {'name': 'rhf'}})['results']['mp2']
    total, part = budgets(out)
    assert all(abs(value(m[k]) - value(closed[k])) <= part for k in MEMBERS[:4])
    assert abs(value(m['total']) - value(closed['total'])) <= total
    for spin in ('alpha', 'beta'):
        norm = value(m['reference_checks']['fock_coupling'][spin])
        assert 0 <= -value(m[spin + '_singles']) <= (1 + 256 * sys.float_info.epsilon) * norm**2 / value(m[spin]['gap'])

    def refuse(doc, location, kind='invalid_input', program=MP2):
        return invoke(root / 'failure', doc, program, failure=(kind, location))

    refuse(nh2 | {'mp2': {'frozen_core': 5}}, 'mp2.frozen_core')
    refuse(nh2 | {'mp2': {}}, 'mp2', program=CC)
    # Three equal levels in both spins.
    message = refuse(molecule(['Ne'], 1, 'rohf') | {'mp2': {'frozen_core': 3}}, 'mp2.frozen_core')
    assert 'alpha frozen boundary 3 splits' in message
    loose = dict(nh2['numerics'], thresholds={'energy_change': '0.1', 'orbital_gradient': '0.1'})
    assert 'MP2 achieved' in refuse(nh2 | {'numerics': loose}, None, 'numerical_failure')
    refuse(nh2 | {'method': {'name': 'rohf', 'max_iterations': 2}}, None, 'not_converged')

    for scalar in ['binary32'] + [key for key, enabled in WIDE.items() if enabled]:
        for enabled in (False, True):
            doc = molecule(['Be', 'H'], 2, 'rohf', scalar) | {'symmetry': {'enabled': enabled}}
            m = success(root / scalar, doc)['results']['mp2']
            number = str if scalar in WIDE else float
            assert type(m['singles']['value']) is number and float(m['singles']['value']) < 0
            assert type(m['semicanonical']['beta']['virtual_energies']['values'][0]) is number


def lost_products(root):
    """A nonzero product that underflows counts as zero (docs/design/mp2.md, "Products lost to underflow")."""
    # HeH+ far apart: the true coupling, not a rounding error, is so small that in binary32 its
    # square (16 bohr) and products of the transformation (20 bohr) are lost, on every processor.
    for distance in (16, 20):
        for enabled in (True, False):
            far = molecule(['He', 'H']) | {'symmetry': {'enabled': enabled}}
            far['system']['charge'] = 1
            far['system']['geometry']['atoms'][1]['position'][2] = distance
            wide = success(root / 'far', far)['results']['mp2']
            assert -1e-46 < value(wide['correlation']) < 0
            out = success(root / 'far', far | {'numerics': {'scalar_type': 'binary32'}})
            m = out['results']['mp2']
            assert all(value(m[k]) == 0 for k in MEMBERS[:5]), (distance, enabled, m)
            assert value(m['total']) == value(out['results']['energy']['total'])
    # Coefficients that vanish by symmetry are rounding errors of any size. Allowances and no error
    # bounds, both set after the differences were seen: for the components about four times the
    # largest one with eleven BLAS kernels, for the total the SCF threshold and K e |E|.
    for elements, spin in ((['Li'], 2), (['N'], 4), (['O', 'H'], 2)):
        for method in ('uhf', 'rohf'):
            doc = molecule(elements, spin, method) | {'basis': {'name': '6-31g'}}
            if len(elements) == 2:
                doc['system']['geometry']['atoms'][1]['position'][2] = 1.8
            wide = success(root / 'wide', doc)['results']['mp2']
            out = success(root / 'narrow', doc | {'numerics': {'scalar_type': 'binary32'}})
            m, count = out['results']['mp2'], out['results']['orthogonalization']['ao_count']
            for key in MEMBERS[:5]:
                assert abs(value(m[key]) - value(wide[key])) <= 3e-6, (elements, method, key)
            limit = out['thresholds']['energy_change'] + count * 2.0**-23 * abs(value(wide['total']))
            assert abs(value(m['total']) - value(wide['total'])) <= limit, (elements, method)


def replay(root, scalar, method):
    doc = molecule(method=method, scalar=scalar)
    source, archive = root / 'source', root / 'archive'
    first = invoke(source, doc, SCF)
    (source / 'start.json').write_text(first)
    guess = {'kind': 'restart', 'file': '../source/start.json'}
    doc['method']['guess'] = guess
    bad = doc | {'method': {'name': 'uhf' if method == 'rhf' else 'rhf', 'guess': guess}}
    invoke(archive, bad, failure=('invalid_input', 'method.guess.file'))
    output = invoke(archive, doc)
    out = jsontext.loads(output)
    record = out['input']['method']['guess']
    assert set(record) == {'kind', 'record'} and record['kind'] == 'restart'
    r = out['results']
    assert ('spin_squared' in r) == (method != 'rhf')
    assert len(r['iterations']) >= 2 and r['iterations'][0]['energy_change'] is None
    assert out['input']['mp2'] == jsontext.loads(json.dumps(DEFAULT))
    assert method == 'rohf' or r['mp2']['opposite_spin'] == r['mp2']['correlation']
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
    assert len(files) == {'rhf': 3, 'uhf': 7, 'rohf': 5}[method]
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
        lost_products(Path(tmp))
elif MODE == 'rohf':
    with tempfile.TemporaryDirectory() as tmp:
        rohf(Path(tmp))
else:
    for kind in ['binary64', 'binary32'] + [key for key, enabled in WIDE.items() if enabled]:
        for method in ('uhf' if kind in ('binary64', 'mpfr') else 'rhf', 'rohf'):
            with tempfile.TemporaryDirectory() as tmp:
                replay(Path(tmp), kind, method)
