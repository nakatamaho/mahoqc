"""M9 part F: mahoqc-cc as a program. See docs/verification/cc.md, "Part F".

Usage: test_cc.py PROGRAM COMPARE DATA MODE BINARY128 MPFR

COMPARE is test_cc_output, which calculates a result again with the library. The memory
plan is computed here from the tables of docs/design/cc.md, "Memory".
"""
import copy
import hashlib
import json
import locale
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / 'tools'))
from mahoqc_regression import jsontext, tree  # noqa: E402

CC, COMPARE, DATA, MODE = Path(sys.argv[1]).resolve(), sys.argv[2], sys.argv[3], sys.argv[4]
SCF = CC.with_name('mahoqc-scf')
WIDE = {name: flag.upper() in ('ON', 'TRUE', '1')
        for name, flag in zip(('binary128', 'mpfr'), sys.argv[5:])}
TYPES = ['binary32', 'binary64'] + [name for name, built in WIDE.items() if built]
MIB = 2**20


def shells(*rows):
    """Cartesian shells (atom, angular momentum, exponents, coefficients)."""
    result = []
    for atom, momentum, exponents, *coefficients in rows:
        exponents = exponents if isinstance(exponents, list) else [exponents]
        result.append({'atom': atom, 'angular_momentum': momentum, 'exponents': exponents,
                       'coefficients': coefficients[0] if coefficients else ['1'] * len(exponents)})
    return {'shells': result, 'functions': 'cartesian'}


def document(atoms, basis, method='rhf', *, scalar='binary64', charge=0, multiplicity=1, **sections):
    return {'schema': {'name': 'mahoqc-input', 'version': 2},
            'system': {'geometry': {'unit': 'bohr',
                                    'atoms': [{'element': e, 'position': list(x)} for e, *x in atoms]},
                       'charge': charge, 'multiplicity': multiplicity},
            'basis': basis, 'method': {'name': method}, 'numerics': {'scalar_type': scalar},
            'output': {'prefix': 'run'}} | sections


# No basis below is published, except where a source is named.
def h2(basis='sto-3g', **options):
    return document([('H', '0', '0', '0'), ('H', '0', '0', '1.4')], {'name': basis}, **options)


def h4(**options):
    """Without symmetry; two electrons of each spin, so that there is a triple."""
    return document([('H', '0', '0', '0'), ('H', '0', '0.2', '1.5'), ('H', '0.3', '0', '3.6'),
                     ('H', '0', '-0.4', '5.2')],
                    shells((0, 0, '0.45'), (0, 0, '2.5'), (1, 0, '0.4'), (2, 0, '0.5'), (3, 0, '0.42'),
                           (3, 0, '2.2')), **options)


def beh(method, **options):
    """Five electrons; the cores of the two spins are different orbitals."""
    return document([('Be', '0', '0', '0'), ('H', '0', '0', '2.5')],
                    shells((0, 0, '12'), (0, 0, '2.2'), (0, 0, '0.35'), (0, 0, '0.09'), (1, 0, '0.9'),
                           (1, 0, '0.2')), method, multiplicity=2, **options)


def lih(**options):
    return document([('Li', '0', '0', '0'), ('H', '0', '0', '3')],
                    shells((0, 0, '7'), (0, 0, '1.3'), (0, 0, '0.3'), (0, 1, '0.3'), (1, 0, '0.9'),
                           (1, 0, '0.2')), **options)


def oh(method, **options):
    """A partly filled pi level: the group descends from Cinfv to C2v."""
    return document([('O', '0', '0', '0'), ('H', '0', '0', '1.83')],
                    shells((0, 0, ['130', '24', '5.5'], ['0.15', '0.53', '0.45']), (0, 0, '0.9'),
                           (0, 0, '0.28'), (0, 1, '3.5'), (0, 1, '0.5'), (1, 0, '0.8'), (1, 0, '0.18')),
                    method, multiplicity=2, **options)


def atom(symbol, *exponents, **options):
    return document([(symbol, '0', '0', '0')], shells(*[(0, 0, x) for x in exponents]), **options)


def with_cc(doc, **controls):
    return doc | {'cc': controls}


def clean_environment():
    return {key: value for key, value in os.environ.items()
            if not key.startswith(('MPFRXX_', 'MPCXX_', 'GMPXX_', 'MAHOQC_TEST_HOSTILE_LOCALE', 'LC_ALL'))}


def invoke(folder, doc, program=CC, *, failure=None, echo=None, clean=False, whole=False):
    """The output text of a success, or the message of the stated failure (kind, location),
    whose document echoes `cc` as in `echo` if that is given; with `whole` that document."""
    folder.mkdir(parents=True, exist_ok=True)
    before = {p: p.read_bytes() for p in folder.iterdir() if p.is_file()}
    text = doc if isinstance(doc, str) else json.dumps(doc)
    process = subprocess.run([program, '-'], cwd=folder, input=text, text=True, capture_output=True,
                             env=clean_environment() if clean else None)
    out = json.loads(process.stdout)
    assert out['schema'] == {'name': 'mahoqc-output', 'version': 3}
    assert out['provenance']['program'] == program.name
    assert not process.stderr, process.stderr
    if failure:
        assert process.returncode == 1 and out['status'] == 'error', (doc, 'succeeded')
        error = out['error']
        assert (error['kind'], error['location']) == failure, (failure, error)
        assert 'results' not in out, 'partial results'
        assert echo is None or json.dumps(out['input']['cc']) == json.dumps(echo), out['input']['cc']
        assert {p: p.read_bytes() for p in folder.iterdir() if p.is_file()} == before, 'files after an error'
        return out if whole else error['message']
    assert process.returncode == 0 and out['status'] == 'success', (doc, out.get('error'))
    assert 'error' not in out
    return process.stdout


def value(quantity):
    assert quantity['unit'] == 'hartree'
    return float(quantity['value'])


def plan(n, alpha, beta, pairs, element=8):
    """Bytes of CCSD and of the triples in spin blocks, or for one set of orbitals if beta
    is None. alpha and beta are (occupied, virtual) and n the number of AO functions."""
    o, v = alpha
    if beta is None:
        x = o * v
        if x == 0:
            return 0, 0
        batch = min(32, o * (o + 1) // 2)
        arrays = 2 * x + 2 * x**2 + 2 * x**2 + x**2 + x**2 + 2 * x**2 + o**3 * v + o**4 + 10 * n**2
        history = 2 * pairs * (x + x * (x + 1) // 2) if pairs >= 2 else 0
        triples = 0
        if o >= 2 and v >= 2:
            triples = x + x**2 + x**2 + o**3 * v + 6 * v**3 + 2 * n**3 + 10 * n**2
        return tuple(element * k for k in (arrays + history + max(2 * n**3, 2 * batch * n**2, 3 * x**2), triples))
    spins = (alpha, beta)
    o, v = [s[0] for s in spins], [s[1] for s in spins]
    x = [a * b for a, b in spins]
    if x == [0, 0]:
        return 0, 0
    s2 = x[0]**2 + x[1]**2 + x[0] * x[1]
    q = max(x[0], x[1], o[0] * v[1], o[1] * v[0])
    ooov = sum(o[s]**2 * x[u] for s in (0, 1) for u in (0, 1))
    arrays = (2 * sum(x) + 2 * s2 + 2 * s2 + sum(x)**2
              + sum(o[s]**2 * v[u]**2 for s in (0, 1) for u in (0, 1))
              + sum(x[s]**2 + x[s] * x[1 - s] + o[s]**2 * v[1 - s]**2 for s in (0, 1))
              + ooov + o[0]**4 + o[1]**4 + o[0]**2 * o[1]**2 + 20 * n**2)
    history = 0
    if pairs >= 2:
        history = 2 * pairs * (sum(x) + x[0] * x[1] + sum(math.comb(o[s], 2) * math.comb(v[s], 2) for s in (0, 1)))
    batch = min(32, max(math.comb(o[0], 2), math.comb(o[1], 2), o[0] * o[1]))
    phase = max(2 * n**3, 2 * batch * n**2, 3 * q**2)
    slices = [0]
    for s in (0, 1):
        vs, vu = v[s], v[1 - s]
        if o[s] >= 3 and vs >= 3:
            slices.append(6 * vs**3)
        if o[s] >= 2 and vs >= 2 and x[1 - s] > 0:
            slices.append(2 * vs**3 + 2 * vs * vu**2 + 3 * vs**2 * vu + max(vs**3, vs * vu**2, vs**2 * vu))
    triples = sum(x) + 2 * s2 + ooov + max(slices) + 2 * n**3 + 20 * n**2 if max(slices) else 0
    return element * (arrays + history + phase), element * triples


# The iteration limit is that of the type, docs/design/cc.md, "Solver".
def defaults(scalar):
    return {'model': 'ccsd', 'formulation': 'auto', 'frozen_core': 0,
            'max_iterations': 300 if scalar == 'mpfr' else 100, 'diis_size': 8, 'memory_mib': 512}


def spacing(scalar, precision=256):
    return 2.0**-{'binary32': 23, 'binary64': 52, 'binary128': 112, 'mpfr': precision - 1}[scalar]


def default_residual(scalar, orbitals, precision=256):
    """docs/design/cc.md, "Default of cc_residual"; `orbitals` are the retained ones."""
    e = spacing(scalar, precision)
    return max(8 * e**0.75, 32 * e * orbitals)


def check_thresholds(out, given):
    """The two thresholds and their echo against the formulas, or against given tokens."""
    kind = out['provenance']['scalar_type']
    scalar, precision = kind['name'], kind['precision_bits']
    n = out['results']['orthogonalization']['retained_count']
    e = spacing(scalar, precision)
    wanted = {'cc_residual': default_residual(scalar, n, precision), 'cc_energy_change': 16 * e**0.8}
    used, echo = out['thresholds'], out['input']['numerics']['thresholds']
    for key, number in wanted.items():
        number = float(given.get(key, number))
        assert abs(float(used[key]) / number - 1) < max(8 * e, 1e-12), (key, used[key], number)
        assert json.dumps(echo[key]) == json.dumps(given.get(key, used[key])), (key, echo[key])


def success(folder, doc, *, compare=True):
    """Runs the input; checks the echo, all members against the library, the sums that a
    reader can check, and the memory plan. Returns the output as Python numbers."""
    text = invoke(folder, doc)
    out = json.loads(text)
    scalar, method = doc['numerics']['scalar_type'], doc['method']['name']
    r = out['results']
    m = r['cc']
    assert list(m) == ['model', 'formulation', 'reference_energy', 'ccsd', 'triples', 'solver', 'amplitudes',
                       'alpha', 'beta', 'reference_checks', 'semicanonical', 'symmetry', 'memory']
    expected = defaults(scalar) | doc.get('cc', {})
    if expected['formulation'] == 'auto':
        expected['formulation'] = 'closed_shell' if method == 'rhf' else 'spin_orbital'
    assert out['input']['cc'] == expected, (out['input']['cc'], expected)
    assert (m['model'], m['formulation']) == (expected['model'], expected['formulation'])
    assert '"auto"' not in text
    if compare:
        path = folder / 'compare.json'
        path.write_text(text)
        done = subprocess.run([COMPARE, path, DATA], text=True, capture_output=True, env=clean_environment())
        path.unlink()
        assert done.returncode == 0, (doc, done.stderr)

    ccsd, triples, spins = m['ccsd'], m['triples'], (m['alpha'], m['beta'])
    e = {'binary32': 2.0**-23}.get(scalar, 2.0**-52)

    def same(x, y):
        assert abs(x - y) <= 8 * e * max(1, abs(x)), (x, y)
    same(value(ccsd['correlation']), sum(value(ccsd[k]) for k in ('singles', 'same_spin', 'opposite_spin')))
    same(value(ccsd['total']), value(m['reference_energy']) + value(ccsd['correlation']))
    assert m['reference_energy'] == r['energy']['total']
    assert (triples is not None) == (expected['model'] == 'ccsd(t)') == (m['memory']['planned_bytes']['triples'] is not None)
    if triples:
        same(value(triples['correction']), sum(value(triples[k]) for k in ('connected', 'singles', 'fock')))
        same(value(triples['total']), value(ccsd['total']) + value(triples['correction']))
    n, rank = r['orthogonalization']['ao_count'], r['orthogonalization']['retained_count']
    counts = [(s['active_occupied'], s['active_virtual']) for s in spins]
    core = expected['frozen_core']
    electrons = r['electron_counts']
    for spin, (o, v), whole in zip(spins, counts, (electrons['n_alpha'], electrons['n_beta'])):
        assert o == whole - core and v == rank - whole and len(spin['frozen']) == core
        assert (spin['gap'] is None) == (whole == 0 or v == 0)
        assert (spin['freeze_gap'] is None) == (core in (0, whole))
    if scalar in ('binary32', 'binary64'):
        wanted = plan(n, counts[0], None if m['formulation'] == 'closed_shell' else counts[1],
                      expected['diis_size'], 4 if scalar == 'binary32' else 8)
        planned = m['memory']['planned_bytes']
        assert planned['ccsd'] == wanted[0], (planned, wanted)
        assert not triples or planned['triples'] == wanted[1], (planned, wanted)
    assert m['memory']['limit_bytes'] == expected['memory_mib'] * MIB
    check_thresholds(out, doc['numerics'].get('thresholds', {}))
    s = m['solver']
    assert s['iterations'] == len(s['history'])
    limits = {k: float(out['thresholds'][k]) for k in ('cc_residual', 'cc_energy_change')}
    if s['history']:
        assert value(s['residual']) < limits['cc_residual']
        assert abs(value(s['energy_change'])) < limits['cc_energy_change']
        for row in s['history'][1:-1]:  # it stops at the first row that meets both
            assert (value(row['residual']) >= limits['cc_residual']
                    or abs(value(row['energy_change'])) >= limits['cc_energy_change']), row
        assert s['history'][-1]['residual'] == s['residual'] and s['history'][0]['energy_change'] is None
    else:
        assert s['residual'] is None and s['energy_change'] is None and value(ccsd['correlation']) == 0
    notes = [w for w in out['warnings'] if 'spin eigenfunction' in w]
    assert len(notes) == (method != 'rhf')
    return out


def schema(root):
    """Keys, defaults and the echo; the failures of the input alone."""
    plain = h2()
    out = success(root / 'plain', plain)
    hf = json.loads(invoke(root / 'hf', plain, SCF))
    assert {k: v for k, v in out['results'].items() if k != 'cc'} == hf['results']
    assert {k: v for k, v in out['thresholds'].items() if not k.startswith('cc_')} == hf['thresholds']
    assert out['warnings'] == hf['warnings']
    echo = copy.deepcopy(out['input'])
    del echo['cc']
    limits = echo['numerics']['thresholds']
    # 8 e^(3/4) and 16 e^(4/5) with e = 2^-52.
    assert abs(limits.pop('cc_residual') / 2.0**-36 - 1) < 1e-12
    assert abs(limits.pop('cc_energy_change') / 2.0**-37.6 - 1) < 1e-12
    assert echo == hf['input']

    def results(output):
        output = copy.deepcopy(output)
        del output['run']
        return output
    for controls in ({}, {'model': 'ccsd', 'formulation': 'auto', 'frozen_core': 0, 'max_iterations': 100,
                          'diis_size': 8, 'memory_mib': 512}):
        assert results(json.loads(invoke(root / 'plain', plain | {'cc': controls}))) == results(out)
    # What an option does must be seen: the smallest and the largest values.
    single = success(root / 'none', with_cc(h4(), diis_size=0))['results']['cc']['solver']['history']
    assert success(root / 'none', with_cc(h4(), diis_size=1))['results']['cc']['solver']['history'] == single
    assert all(row['diis_pairs'] == 0 for row in single)
    for pairs in (2, 8):
        rows = success(root / 'pairs', with_cc(h4(), diis_size=pairs))['results']['cc']['solver']['history']
        assert max(row['diis_pairs'] for row in rows) == pairs, pairs
    top = 2**43 - 1  # MiB, the most whose bytes are representable
    assert success(root / 'plain', with_cc(plain, memory_mib=top))['results']['cc']['memory']['limit_bytes'] == top * MIB
    # Every representable limit of the iterations is accepted; exponents are not integers.
    most = 2**63 - 1
    run = success(root / 'plain', with_cc(plain, max_iterations=most))
    assert json.dumps(run['input']['cc']['max_iterations']) == '9223372036854775807'
    for token in ('9223372036854775808', '1e2'):
        text = json.dumps(with_cc(plain, max_iterations='token')).replace('"token"', token)
        assert '"max_iterations": ' + token in text
        invoke(root / 'failure', text, failure=('invalid_input', 'cc.max_iterations'))
    loose = h4(numerics={'scalar_type': 'binary64', 'thresholds': {'cc_residual': '1e-3', 'cc_energy_change': 0.01}},
               cc={'max_iterations': 100})
    rough = success(root / 'loose', loose, compare=False)
    given = rough['input']['numerics']['thresholds']
    assert given['cc_residual'] == '1e-3' and given['cc_energy_change'] == 0.01
    assert rough['thresholds']['cc_residual'] == 1e-3 and rough['thresholds']['cc_energy_change'] == 0.01
    assert rough['results']['cc']['solver']['iterations'] < len(single)
    # The number of evaluations of the converged run is enough, one less is not.
    count = rough['results']['cc']['solver']['iterations']
    loose['cc']['max_iterations'] = count
    success(root / 'loose', loose, compare=False)
    loose['cc']['max_iterations'] = count - 1
    invoke(root / 'loose', loose, failure=('not_converged', None))

    def refuse(doc, location, kind='invalid_input', program=CC):
        return invoke(root / 'failure', doc, program, failure=(kind, location))
    for name in ('system', 'integrals', 'symmetry', 'scf', 'scf-gradient', 'optimize', 'frequencies', 'mp2', 'ci'):
        doc = plain | {'cc': {}}
        if name == 'symmetry':
            del doc['method']
        refuse(doc, 'cc', program=CC.with_name('mahoqc-' + name))
    refuse({'source': 'a.json', 'file': 'b', 'cc': {}}, 'cc', program=CC.with_name('mahoqc-fcidump'))
    for section in ([], 'ccsd', 1, None):
        refuse(plain | {'cc': section}, 'cc')
    for section in ('mp2', 'ci', 'optimization', 'frequencies'):
        refuse(plain | {section: {}}, section)
    for key in ('frozen_virtual', 'method', 'threshold', 'residual', 'triples', 'restart'):
        refuse(with_cc(plain, **{key: 1}), 'cc.' + key)
    wrong = {'model': [1, None, ['ccsd'], '', 'CCSD', 'ccsd[t]', 'ccsd(t) ', 'auto'],
             'formulation': [1, True, '', 'closed-shell', 'spin_blocks', 'AUTO'],
             'frozen_core': ['1', 1.0, True, None, [0], -1, 2, 2**62],
             'max_iterations': ['2', 2.5, False, None, -1, 0, 1],
             'diis_size': ['8', 8.0, True, None, -1, 9],
             'memory_mib': ['1', 1.5, True, None, -1, 0, top + 1, 2**63]}
    for key, values in wrong.items():
        for bad in values:
            refuse(with_cc(plain, **{key: bad}), 'cc.' + key)
    for key in ('cc_residual', 'cc_energy_change'):
        for bad in (0, -1e-9, '-1', 'small', True, None, '1e999', '1e-999'):
            refuse(plain | {'numerics': {'scalar_type': 'binary64', 'thresholds': {key: bad}}},
                   'numerics.thresholds.' + key)
    for key in ('cc_metric', 'cc_forbidden', 'cc_gap', 'mp2_gap', 'ci_residual'):
        refuse(plain | {'numerics': {'scalar_type': 'binary64', 'thresholds': {key: 1}}}, 'numerics.thresholds.' + key)
    for name in ('complex', 'complex64', 'complex128', 'complex_binary32', 'complex_binary64', 'complex_binary128',
                 'complex_mpfr'):
        refuse(h2(scalar=name), 'numerics.scalar_type', 'unsupported')
    refuse(h2(scalar='real'), 'numerics.scalar_type')
    for name, built in WIDE.items():
        if not built:
            refuse(h2(scalar=name), 'numerics.scalar_type', 'unsupported')
    for method in ('ccsd', 'hf', 'RHF'):
        refuse(h2(method=method), 'method.name')
    for method in ('uhf', 'rohf'):
        refuse(with_cc(beh(method), formulation='closed_shell'), 'cc.formulation')
    # The range of the frozen core is that of the smaller spin population, inclusive.
    success(root / 'core', with_cc(beh('uhf'), frozen_core=2))
    for method in ('uhf', 'rohf'):
        refuse(with_cc(beh(method), frozen_core=3), 'cc.frozen_core')
    # After an error `cc` is echoed as given, without defaults.
    invoke(root / 'failure', with_cc(plain, frozen_core=2), failure=('invalid_input', 'cc.frozen_core'),
           echo={'frozen_core': 2})
    # No partial output for a directory that does not exist or a program without arguments.
    refuse(plain | {'output': {'directory': 'missing', 'prefix': 'run'}}, 'output.directory', 'io_failure')
    for arguments in ([], ['-', '-'], ['--help']):
        done = subprocess.run([CC, *arguments], stdin=subprocess.DEVNULL, capture_output=True, text=True)
        assert done.returncode == 1 and json.loads(done.stdout)['status'] == 'error', arguments
    with open('/dev/full', 'w') as full:
        done = subprocess.run([CC, '-'], input=json.dumps(plain), stdout=full, stderr=subprocess.PIPE, text=True,
                              cwd=root / 'plain')
    assert done.returncode == 1 and 'cannot write the output document' in done.stderr


def results(root, case):
    """Every member against the library for every reference, and both values of every
    member that may be null. For MPFR in groups, for the time."""
    scalar, _, group = case.partition('-')
    small = scalar in ('binary128', 'mpfr')
    t = {'model': 'ccsd(t)'}
    cases = {
        'closed': with_cc(h4(scalar=scalar), **t),
        'blocks': with_cc(h4(scalar=scalar), formulation='spin_orbital', **t),
        'uhf': with_cc(beh('uhf', scalar=scalar), frozen_core=1, **t),
        'rohf': with_cc(beh('rohf', scalar=scalar), frozen_core=1, **t),
        'rohf-ccsd': with_cc(beh('rohf', scalar=scalar), frozen_core=1),
        # No symmetry, no beta electron, no virtual orbital, no correlated electron.
        'off': with_cc(h2(scalar=scalar, symmetry={'enabled': False}), **t),
        'h-rohf': with_cc(atom('H', '0.3', '1.1', method='rohf', multiplicity=2, scalar=scalar), **t),
        'h-full': with_cc(atom('H', '0.3', method='uhf', multiplicity=2, scalar=scalar), **t),
        'he-full': with_cc(atom('He', '0.8', scalar=scalar)),
        'h2-core': with_cc(h2(scalar=scalar), frozen_core=1, **t),
        # One double each, of two alpha and of two beta electrons.
        'h2-triplet': with_cc(h2(basis='6-31g', method='uhf', multiplicity=3, scalar=scalar), **t),
        'c-triplet': with_cc(atom('C', '30', '5', '0.9', '0.2', method='uhf', multiplicity=3, scalar=scalar), **t)}
    if group:  # the references of uhf and blocks are those of the others
        large = {'closed', 'rohf', 'rohf-ccsd'}
        chosen = {group} if group in large else cases.keys() - large - {'uhf', 'blocks'}
        cases = {name: doc for name, doc in cases.items() if name in chosen}
    if not small:
        cases |= {'lih': with_cc(lih(scalar=scalar), frozen_core=1),
                  'lih-blocks': with_cc(lih(scalar=scalar), frozen_core=1, formulation='spin_orbital', **t),
                  'oh': with_cc(oh('rohf', scalar=scalar), frozen_core=1, **t)}
    out = {name: success(root / name, doc) for name, doc in cases.items()}
    cc = {name: o['results']['cc'] for name, o in out.items()}

    if group in ('', 'small'):
        electrons_and_nulls(out, cc)
        for name, spin in (('h2-triplet', 'alpha'), ('c-triplet', 'beta')):
            found = cc[name]['amplitudes']
            assert len(found['largest_doubles']) == 1, found
            double = dict(found['largest_doubles'][0])
            size, norm = abs(float(double.pop('value'))), float(found['doubles_norm'])
            assert double == {'spins': [spin, spin], 'occupied': [0, 1], 'virtual': [2, 3]}, double
            # The sign depends on the orbitals.
            unit = 2.0**-23 if scalar == 'binary32' else 2.0**-52
            assert size > 1e-4 and abs(size - norm) <= 8 * unit * norm, (size, norm)
            assert value(cc[name]['triples']['correction']) == 0
    if 'rohf' in cc:
        # The two cores are different orbitals: their energies differ.
        m = cc['rohf']
        lowest = [float(m['semicanonical'][s]['occupied_energies']['values'][0]) for s in ('alpha', 'beta')]
        assert abs(lowest[0] - lowest[1]) > 1e-3, lowest
        assert abs(value(m['triples']['fock'])) > 1e-7
        # One list of numbers for the whole spin, from zero, frozen ones included.
        assert m['alpha']['frozen'] == m['beta']['frozen'] == [0]
        for x in m['amplitudes']['largest_singles']:
            first = {'alpha': 3, 'beta': 2}[x['spin']]
            assert 1 <= x['occupied'] < first <= x['virtual'] < 6, x
        assert m['semicanonical'] and m['alpha']['freeze_gap']
        assert m['amplitudes']['t1_diagnostic'] is None
    if 'rohf-ccsd' in cc:
        assert cc['rohf-ccsd']['triples'] is None
    if 'closed' in cc:
        m = cc['closed']
        assert float(m['amplitudes']['t1_diagnostic']) > 1e-3 and m['solver']['energy_change']
        assert m['semicanonical'] is None and m['reference_checks']['metric_defect']['semicanonical'] is None
        most = out['closed']['input']['cc']['max_iterations']
        assert most == (300 if scalar == 'mpfr' else 100) >= m['solver']['iterations']
    if not small:  # two calculations of one state
        same, unit = (cc['closed'], cc['blocks']), {'binary32': 2.0**-23, 'binary64': 2.0**-52}[scalar]
        for path in (('ccsd', 'total'), ('ccsd', 'singles'), ('ccsd', 'same_spin'), ('triples', 'correction')):
            x, y = (value(m[path[0]][path[1]]) for m in same)
            assert abs(x - y) < 256 * unit, (path, x, y)
        for key in ('singles_norm', 'doubles_norm', 't1_diagnostic'):
            x, y = (m['amplitudes'][key] for m in same)
            assert abs(x - y) < 256 * unit, (key, x, y)
    if group == 'small':  # the type decides, not the precision; a given number stands
        wide = h2(numerics={'scalar_type': 'mpfr', 'precision_bits': 320})
        success(root / 'wide', wide, compare=False)
        success(root / 'wide', with_cc(wide, max_iterations=100), compare=False)


def electrons_and_nulls(out, cc):
    """No symmetry, no beta electron, no virtual orbital, no correlated electron."""
    def null(name, *path):
        x = cc[name]
        for key in path:
            x = x[key]
        return x is None
    assert null('h-full', 'solver', 'residual') and not null('h-rohf', 'solver', 'residual')
    assert null('h2-core', 'solver', 'energy_change') and not null('off', 'solver', 'energy_change')
    assert null('h-rohf', 'amplitudes', 't1_diagnostic') and null('h2-core', 'amplitudes', 't1_diagnostic')
    assert float(cc['he-full']['amplitudes']['t1_diagnostic']) == 0
    assert null('h-rohf', 'beta', 'gap') and null('h-full', 'alpha', 'gap') and not null('h-rohf', 'alpha', 'gap')
    assert null('h2-core', 'alpha', 'freeze_gap') and null('off', 'alpha', 'freeze_gap')
    assert null('off', 'semicanonical') and not null('h-rohf', 'semicanonical')
    assert not null('h-rohf', 'reference_checks', 'metric_defect', 'semicanonical')
    assert null('off', 'symmetry') and not null('h2-core', 'symmetry')
    assert null('he-full', 'triples') and not null('h-full', 'triples')
    assert out['off']['thresholds']['cc_forbidden'] is None
    assert out['h2-core']['thresholds']['cc_forbidden'] is not None
    for name in ('h-full', 'he-full', 'h2-core'):
        m = cc[name]
        assert m['solver']['iterations'] == 0 and m['memory']['planned_bytes']['ccsd'] == 0
        assert m['amplitudes']['largest_singles'] == m['amplitudes']['largest_doubles'] == []
        assert value(m['ccsd']['total']) == value(m['reference_energy'])
    beta = cc['h-rohf']['semicanonical']['beta']
    assert beta['occupied_energies'] == {'unit': 'hartree', 'shape': [0], 'values': []}
    assert beta['virtual_energies']['shape'] == [2]


def symmetry(root):
    """The group on and off, with frozen core, both models, and a descent of the group."""
    pairs = {'lih': (lih(), 'Cinfv'), 'beh': (beh('rohf'), 'Cinfv'), 'oh-rohf': (oh('rohf'), 'C2v'),
             'oh-uhf': (oh('uhf'), 'C2v')}
    for name, (doc, group) in pairs.items():
        for model in ('ccsd', 'ccsd(t)'):
            on = success(root / name, with_cc(doc, model=model, frozen_core=1))
            off = success(root / name, with_cc(doc | {'symmetry': {'enabled': False}}, model=model, frozen_core=1))
            assert on['results']['symmetry']['working_group'] == group
            descent = on['results']['symmetry'].get('descent')
            assert (descent is not None) == name.startswith('oh')
            a, b = on['results']['cc'], off['results']['cc']
            assert b['symmetry'] is None
            for key in ('forbidden_singles', 'forbidden_doubles'):
                assert 0 <= a['symmetry'][key] <= on['thresholds']['cc_forbidden']
            level = 'triples' if model == 'ccsd(t)' else 'ccsd'
            # First order in the residuals of two runs; 1e-10 is far below the terms.
            for key in a[level]:
                assert abs(value(a[level][key]) - value(b[level][key])) < 1e-10, (name, model, key)
            assert abs(a['amplitudes']['singles_norm'] - b['amplitudes']['singles_norm']) < 1e-9
            for spin in ('alpha', 'beta'):
                assert a[spin]['frozen'] == b[spin]['frozen'] == [0]
        # A subgroup on request, given to the reference and to the check alike.
        sub = success(root / name, with_cc(doc | {'symmetry': {'subgroup': 'C1'}}, model='ccsd(t)', frozen_core=1),
                      compare=False)
        assert sub['results']['cc']['symmetry'] == {'forbidden_singles': 0, 'forbidden_doubles': 0}


def even_tempered(s_count, p_count, first=0.03, ratio=2.3):
    exponents = [repr(first * ratio**k) for k in range(max(s_count, p_count))]
    return shells(*[(0, 0, x) for x in exponents[:s_count]], *[(0, 1, x) for x in exponents[:p_count]])


def beryllium(s_count, p_count, **controls):
    return with_cc(document([('Be', '0', '0', '0')], even_tempered(s_count, p_count)), **controls)


def memory(root, case):
    """The limit in MiB, and a refusal before CCSD that only the triples cause."""
    def refuse(doc):
        return invoke(root / 'failure', doc, failure=('invalid_input', 'cc.memory_mib'))
    blocks = {'formulation': 'spin_orbital', 'diis_size': 0, 'memory_mib': 1}
    if case == 'above':  # 33 functions, 760 bytes above one MiB
        above = blocks | {'frozen_core': 1, 'diis_size': 6}
        message = refuse(beryllium(12, 7, max_iterations=2, **above))
        assert message.endswith('CCSD needs 1049336 bytes and the limit is 1048576'), message
        run = success(root / 'above', beryllium(12, 7, **(above | {'memory_mib': 2})), compare=False)
        assert run['results']['cc']['memory']['planned_bytes']['ccsd'] == 1049336
        return
    # 28 functions, 768 bytes below one MiB, and above 10^6.
    run = success(root / 'below', beryllium(10, 6, **blocks), compare=False)
    assert run['results']['orthogonalization']['retained_count'] == 28
    assert run['results']['cc']['memory'] == {'planned_bytes': {'ccsd': 1047808, 'triples': None}, 'limit_bytes': MIB}
    # Two iterations would not converge: the refusal comes before the first one.
    message = refuse(beryllium(10, 6, model='ccsd(t)', max_iterations=2, **blocks))
    assert message.endswith('CCSD needs 1047808 bytes, the triples need 1738816 and the limit is 1048576'), message
    whole = success(root / 'triples', beryllium(10, 6, model='ccsd(t)', **(blocks | {'memory_mib': 2})), compare=False)
    assert whole['results']['cc']['memory']['planned_bytes'] == {'ccsd': 1047808, 'triples': 1738816}
    assert whole['results']['cc']['solver'] == run['results']['cc']['solver']
    # The closed shell, by the same limit in the other form.
    message = refuse(beryllium(10, 6, model='ccsd(t)', max_iterations=2, diis_size=0, memory_mib=1))
    ccsd, triples = plan(28, (2, 26), None, 0)
    assert ccsd < MIB < triples and f'CCSD needs {ccsd} bytes, the triples need {triples} and' in message, message


def iteration(root, first, unit):
    """The iteration uses the threshold: with 29 functions it stops at a residual between
    8 e^(3/4) and 32 e n. Without extrapolation each is about half of the one before."""
    basis = shells(*[(0, 0, repr(0.06 * 3**k)) for k in range(6)], (0, 1, '0.06'), (0, 1, '0.18'), (0, 2, '0.1'),
                   (0, 2, '0.4'), (0, 3, '0.2')) | {'functions': 'spherical'}
    slow = document([('Be', '0', '0', '0')], basis, scalar='binary32', cc={'diis_size': 0})
    slow['numerics']['thresholds'] = {'cc_energy_change': 1}
    out = success(root / 'slow', slow, compare=False)
    assert abs(out['thresholds']['cc_residual'] / (29 * unit) - 1) < 1e-6
    assert first < value(out['results']['cc']['solver']['residual']) < 29 * unit, out['results']['cc']['solver']
    # So does a given one, and the threshold of the energy change has no term in n.
    slow['numerics']['thresholds']['cc_residual'] = '1e-3'
    out = success(root / 'slow', slow, compare=False)
    assert 29 * unit < value(out['results']['cc']['solver']['residual']) < 1e-3
    slow['numerics']['thresholds'] = {'cc_residual': 1}
    out = success(root / 'slow', slow, compare=False)
    changes = [abs(value(row['energy_change'])) for row in out['results']['cc']['solver']['history'][1:]]
    limit = 16 * 2.0**-18.4
    assert changes[-1] < limit < changes[-2] < 29 * unit, changes
    slow['numerics']['thresholds'] = {'cc_energy_change': '1e-6'}  # beside the default of the residual
    success(root / 'slow', slow, compare=False)
    # A given threshold below the default is used too, and so is the default in spin blocks.
    slow['numerics']['thresholds'] = {'cc_energy_change': 1, 'cc_residual': '7e-5'}
    out = success(root / 'slow', slow, compare=False)
    assert value(out['results']['cc']['solver']['residual']) < 7e-5 < 29 * unit, out['results']['cc']['solver']
    slow['numerics']['thresholds'] = {'cc_energy_change': 1}
    slow['cc']['formulation'] = 'spin_orbital'
    out = success(root / 'slow', slow, compare=False)
    assert first < value(out['results']['cc']['solver']['residual']) < 29 * unit, out['results']['cc']['solver']


def threshold(root, case):
    """The default of cc_residual, which depends on the number of retained orbitals, and
    what an output has of it before that number is known; and its use."""
    def run(name, doc):
        return success(root / name, doc)['thresholds']['cc_residual']
    first, unit = default_residual('binary32', 0), 2.0**-18  # 32 e

    def same(found, number):  # printed with the digits of binary32
        return abs(found / number - 1) < 1e-6

    def be(s_count, p_count, **sections):  # well separated exponents, for binary32
        return document([('Be', '0', '0', '0')], even_tempered(s_count, p_count, 0.05, 2.6), scalar='binary32',
                        **sections)
    if case == 'iteration':
        iteration(root, first, unit)
        return
    # Both sides of the crossover, 13 and 14 functions, and more.
    assert 13 * unit < first < 14 * unit
    large = be(8, 2)
    assert same(run('13', be(7, 2)), first)
    assert same(run('14', large), 14 * unit)
    # Frozen orbitals count: 13 are correlated.
    assert same(run('core', large | {'cc': {'frozen_core': 1, 'model': 'ccsd(t)'}}), 14 * unit)
    assert same(run('blocks', large | {'cc': {'formulation': 'spin_orbital'}}), 14 * unit)
    assert same(run('17', be(8, 3)), 17 * unit)
    # Functions that the reduction of the overlap drops do not count.
    for doc, retained in ((be(6, 3), 14), (be(8, 2), 13)):
        doc['numerics']['thresholds'] = {'overlap_eigenvalue': '1e-2'}
        out = success(root / 'reduced', doc, compare=False)
        sizes = out['results']['orthogonalization']
        assert (sizes['ao_count'], sizes['retained_count']) == (retained + 1, retained), sizes
        assert same(out['thresholds']['cc_residual'], 14 * unit if retained == 14 else first)
    # The other types keep the first term at 14 functions.
    for scalar in TYPES[1:]:
        doc = document([('H', '0', '0', '0')], even_tempered(8, 2), 'rohf', multiplicity=2, scalar=scalar)
        found = float(success(root / 'type', doc, compare=False)['thresholds']['cc_residual'])
        assert abs(found / (8 * spacing(scalar)**0.75) - 1) < 1e-12, (scalar, found)
    # A given threshold replaces the default whether it is larger or smaller, as it is written.
    for given in ('6.0e-5', 1e-4, 4e-5):
        doc = copy.deepcopy(large)
        doc['numerics']['thresholds'] = {'cc_residual': given}
        out = success(root / 'given', doc, compare=False)
        assert out['input']['numerics']['thresholds']['cc_residual'] == given
        assert same(out['thresholds']['cc_residual'], float(given))

    def failed(doc, kind, location):
        out = invoke(root / 'failure', doc, failure=(kind, location), whole=True)
        return out['thresholds'], out['input']['numerics']['thresholds'], out['input']
    # An error before the end of the SCF: no default, but a given number; cc_energy_change always.
    capped = copy.deepcopy(large)
    capped['method']['max_iterations'] = 2
    for given in ({}, {'cc_residual': '6.0e-5'}):
        capped['numerics']['thresholds'] = given
        used, echo, _ = failed(capped, 'not_converged', None)
        assert ('cc_residual' in used) == ('cc_residual' in echo) == bool(given)
        assert echo.get('cc_residual') == given.get('cc_residual')
        assert 'cc_energy_change' in used and 'cc_energy_change' in echo
    # Later errors have it, and the echo of an error gives the same run.
    used, echo, again = failed(large | {'cc': {'max_iterations': 2}}, 'not_converged', None)
    assert used['cc_residual'] == echo['cc_residual'] and same(used['cc_residual'], 14 * unit)
    assert failed(again, 'not_converged', None)[:2] == (used, echo)
    used, echo, _ = failed(large | {'cc': {'frozen_core': 3}}, 'invalid_input', 'cc.frozen_core')
    assert 'cc_residual' not in used and 'cc_residual' not in echo
    # That error comes before the echo is complete: given thresholds are in `thresholds` only.
    given = {'cc_residual': '6.0e-5', 'cc_energy_change': '1e-5'}
    early = large | {'cc': {'frozen_core': 3}, 'numerics': large['numerics'] | {'thresholds': given}}
    used, echo, _ = failed(early, 'invalid_input', 'cc.frozen_core')
    assert all(same(used[key], float(number)) and key not in echo for key, number in given.items()), (used, echo)


def order(root):
    """Two faults in one input: the first of the documented order is reported."""
    def refuse(doc, kind, location, text=''):
        message = invoke(root / 'failure', doc, failure=(kind, location))
        assert text in message, (text, message)
    invalid = 'invalid_input'
    open_shell = beh('uhf')
    # The document before the object, its values before the combinations.
    refuse(with_cc(open_shell, model='x') | {'other': 1}, invalid, 'other')
    refuse(with_cc(open_shell, model='x') | {'numerics': {'scalar_type': 'binary64', 'thresholds': {'x': 1}}},
           invalid, 'numerics.thresholds.x')
    refuse(with_cc(open_shell, model='x') | {'numerics': {'scalar_type': 'complex'}}, 'unsupported', 'numerics.scalar_type')
    refuse(with_cc(open_shell, model='x') | {'method': {'name': 'x'}}, invalid, 'method.name')
    refuse(with_cc(open_shell, other=1, model='x'), invalid, 'cc.other')
    refuse(with_cc(open_shell, formulation='closed_shell', diis_size=9), invalid, 'cc.diis_size')
    small = {'scalar_type': 'binary64', 'thresholds': {'cc_residual': 0}}
    refuse(with_cc(open_shell, memory_mib=0) | {'numerics': small}, invalid, 'cc.memory_mib')
    refuse(with_cc(open_shell, formulation='closed_shell') | {'numerics': small}, invalid,
           'numerics.thresholds.cc_residual')
    refuse(with_cc(open_shell, formulation='closed_shell', frozen_core=3), invalid, 'cc.formulation')
    # The kinds of the sections come after the scalar type and before `system` and `method`.
    refuse(h2(scalar='complex') | {'cc': None}, 'unsupported', 'numerics.scalar_type')
    refuse(h2() | {'cc': None, 'method': 1}, invalid, 'method')
    # Occupations are read when the SCF starts, after `cc`.
    unknown = {'symmetry': {'occupations': [{'species': 'none', 'alpha': 1, 'beta': 1}]}}
    refuse(with_cc(h2(), model='x') | unknown, invalid, 'cc.model')
    refuse(h2() | unknown, invalid, 'symmetry.occupations[0].species')
    # Then the SCF.
    capped = {'method': {'name': 'uhf', 'max_iterations': 2}}
    refuse(with_cc(open_shell, frozen_core=3) | capped, invalid, 'cc.frozen_core')
    refuse(with_cc(open_shell, formulation='closed_shell') | capped, invalid, 'cc.formulation')
    guess = {'method': {'name': 'uhf', 'guess': {'kind': 'restart', 'file': 'missing.json'}}}
    refuse(with_cc(open_shell, frozen_core=3) | guess, invalid, 'cc.frozen_core')
    # Four pairs in 1s and 2p, below which 2s stays empty: the gap is negative, and a core
    # of two orbitals splits 2p.
    atom8 = document([('O', '0', '0', '0')],
                     shells((0, 0, ['130', '24', '5.5'], ['0.15', '0.53', '0.45']), (0, 0, '1.1'), (0, 0, '0.3'),
                            (0, 1, '3.5'), (0, 1, '0.6')))
    split = with_cc(atom8, frozen_core=2, memory_mib=1)
    loose = {'scalar_type': 'binary64', 'thresholds': {'energy_change': '1', 'orbital_gradient': '1'}}

    def filled(s_count):
        return {'symmetry': {'occupations': [{'species': 'l0', 'alpha': s_count, 'beta': s_count},
                                             {'species': 'l1', 'alpha': 3, 'beta': 3}]}}
    inverted = filled(1)
    refuse(split | inverted | {'method': {'name': 'rhf', 'max_iterations': 2}}, 'not_converged', None, 'SCF')
    refuse(split | inverted | {'numerics': loose}, 'numerical_failure', None, 'CCSD reference: SCF energy change')
    refuse(split | inverted, 'numerical_failure', None, 'CCSD reference: alpha gap -')
    # The cut before the memory, a split level before a small separation, the memory before
    # the iteration.
    neon = document([('Ne', '0', '0', '0')], even_tempered(10, 6, 0.1, 3))
    neon |= filled(2)  # the whole group; automatic filling would leave it on the way
    large = {'model': 'ccsd(t)', 'memory_mib': 1, 'max_iterations': 2}
    text = 'CCSD reference: alpha frozen core of 3'
    refuse(with_cc(neon, frozen_core=3, **large), invalid, 'cc.frozen_core', text + ' splits a symmetry copy')
    refuse(with_cc(neon, frozen_core=3, **large) | {'symmetry': {'enabled': False}}, invalid, 'cc.frozen_core',
           text + ': gap')
    refuse(with_cc(neon, frozen_core=1, **large), invalid, 'cc.memory_mib', 'CCSD needs')
    refuse(with_cc(neon, frozen_core=1, max_iterations=2), 'not_converged', None, 'CCSD did not converge')


def exhausted(root):
    """The message of CCSD that does not converge has the numbers of the last row."""
    for scalar in TYPES:
        rows = jsontext.loads(invoke(root / 'rows', h4(scalar=scalar)))['results']['cc']['solver']['history']
        for most in (2, 5):
            message = invoke(root / 'failure', with_cc(h4(scalar=scalar), model='ccsd(t)', max_iterations=most),
                             failure=('not_converged', None))
            row = rows[most - 1]
            change, residual = (getattr(x, 'text', x) for x in (row['energy_change']['value'], row['residual']['value']))
            wanted = (f'CCSD did not converge after {most} evaluations: energy change {change} hartree, '
                      f'residual {residual} hartree')
            assert message.endswith(wanted), (message, wanted)


def replay(root, scalar, hostile=False):
    """A restart, the echo of its output run again, and what is no restart file."""
    if hostile and scalar == 'mpfr':  # for the time
        doc = atom('H', '0.3', '1.1', method='rohf', multiplicity=2, scalar=scalar)
    else:
        doc = beh('rohf' if scalar in ('binary64', 'mpfr') else 'uhf', scalar=scalar)
    source, archive = root / 'source', root / 'archive'
    first = invoke(source, doc, SCF)
    (source / 'start.json').write_text(first)
    doc['method']['guess'] = {'kind': 'restart', 'file': '../source/start.json'}
    doc['cc'] = {'model': 'ccsd(t)', 'frozen_core': 0 if hostile and scalar == 'mpfr' else 1}
    doc['numerics']['thresholds'] = {'cc_residual': '1.0e-5' if scalar != 'binary32' else '1.0e-4'}
    output = invoke(archive, doc)
    out = jsontext.loads(output)
    assert out['input']['numerics']['thresholds']['cc_residual'] == doc['numerics']['thresholds']['cc_residual']
    archived = out['input']['method']['guess']
    assert set(archived) == {'kind', 'record'} and archived['kind'] == 'restart'
    r = out['results']
    files = []
    for name, block in archived['record']['orbitals'].items():
        start = jsontext.loads(first)['results']['orbitals'][name]['coefficients']
        assert block['coefficients']['file'].startswith('run.guess_coefficients_' + name + '.')
        assert (archive / block['coefficients']['file']).read_bytes() == (source / start['file']).read_bytes()
        files += [block['coefficients'], r['orbitals'][name]['coefficients']]
    files += r['densities'].values()
    # The files of the SCF and no others.
    assert {p.name for p in archive.iterdir()} == {f['file'] for f in files}
    for f in files:
        assert hashlib.sha256((archive / f['file']).read_bytes()).hexdigest() == f['sha256']
    shutil.rmtree(source)
    text = jsontext.dumps(out['input'])
    del out['run']
    for clean in (False, True) if hostile else (False,):
        again = jsontext.loads(invoke(archive, text, clean=clean))
        del again['run']
        assert again == out, tree.first_difference(again, out)
    source.mkdir()
    (archive / 'cc.json').write_text(output)
    doc['method']['guess']['file'] = '../archive/cc.json'
    for program in (SCF, CC):
        request = {k: v for k, v in doc.items() if k != 'cc' or program == CC}
        request['numerics'] = {'scalar_type': scalar}
        invoke(source, request, program, failure=('invalid_input', 'method.guess.file'))


def hostile(root):
    try:
        locale.setlocale(locale.LC_ALL, '')
    except locale.Error:
        sys.exit(77)
    assert locale.localeconv()['decimal_point'] == ','
    for scalar in TYPES:
        replay(root / scalar, scalar, hostile=True)


# Half a unit of the last printed digit, docs/verification/cc.md, "Published values".
HALF = 0.501e-6


def ch2(root, case):
    """CH2, carbon 1s frozen: basis and geometry of Bauschlicher and Taylor (1986), CCSD
    and CCSD(T) of Watts, Gauss and Bartlett (1993); docs/references/bibliography.md."""
    method, _, formulation = case.partition('-')
    singlet = method == 'rhf'
    x, z, d = ('1.644403', '1.32213', '0.51') if singlet else ('1.871093', '0.82525', '0.74')
    carbon = [(0, 0, ['4232.61', '634.882', '146.097', '42.4974', '14.1892', '1.9666'],
               ['0.002029', '0.015535', '0.075411', '0.257121', '0.596555', '0.242517']),
              (0, 0, '5.1477'), (0, 0, '0.4962'), (0, 0, '0.1533'),
              (0, 1, ['18.1557', '3.9864', '1.1429', '0.3594'], ['0.018534', '0.115442', '0.386206', '0.640089']),
              (0, 1, '0.1146'), (0, 2, d)]
    hydrogen = [(h, *shell) for h in (1, 2)
                for shell in ((0, ['19.2406', '2.8992', '0.6534'], ['0.032828', '0.231208', '0.817238']),
                              (0, '0.1776'), (1, '1.0'))]
    doc = document([('C', '0', '0', '0'), ('H', x, '0', z), ('H', '-' + x, '0', z)],
                   shells(*carbon, *hydrogen), method, multiplicity=1 if singlet else 3)
    scf, ccsd, corrected = {'uhf': (None, -39.044170, -39.045900), 'rohf': (-38.927947, -39.044087, -39.045856),
                            'rhf': (-38.886297, -39.023639, -39.026310)}[method]
    published(root, doc, scf, ccsd, corrected, formulation or 'auto', frozen_core=1)


def water(root, case):
    """Water, cc-pVDZ, all electrons: CCSD of Molecular Electronic-Structure Theory, p. 673.
    CCSD(T) is compared with full CI in sign only."""
    distance, formulation, *model = case.split('-')
    x, y, ccsd, full = {'R': ('1.5152608290494988718', '1.0499011965171891144', -76.238116, -76.241860),
                        '2R': ('3.0305216580989977437', '2.0998023930343782289', -75.929633, -75.951665)}[distance]
    doc = document([('O', '0', '0', '0'), ('H', x, y, '0'), ('H', '-' + x, y, '0')], {'name': 'cc-pvdz'})
    total = published(root, doc, None, ccsd, None, formulation,
                      *({'triples': 'ccsd(t)'}.get(m, m) for m in model))
    assert total is None or (total < full) == (distance == '2R'), total


def published(root, doc, scf, ccsd, corrected, formulation, *models, **controls):
    """The stated models, or both with equal CCSD; the total energy of CCSD(T)."""
    found = {}
    for model in models or ('ccsd', 'ccsd(t)'):
        run = with_cc(doc, model=model, formulation=formulation, **controls)
        r = success(root / 'run', run, compare=False)['results']
        assert scf is None or abs(value(r['energy']['total']) - scf) <= HALF
        found[model] = m = r['cc']
        assert abs(value(m['ccsd']['total']) - ccsd) <= HALF, m['ccsd']
    if len(found) == 2:
        for key, member in found['ccsd'].items():
            assert key in ('model', 'triples', 'memory') or member == found['ccsd(t)'][key], key
    if 'ccsd(t)' not in found:
        return None
    total = value(found['ccsd(t)']['triples']['total'])
    assert corrected is None or abs(total - corrected) <= HALF, total
    return total


MODES = {'threshold': threshold, 'schema': schema, 'results': results, 'symmetry': symmetry, 'memory': memory, 'order': order,
         'exhausted': exhausted, 'replay': replay, 'hostile': hostile, 'ch2': ch2, 'water': water}


def main():
    with tempfile.TemporaryDirectory() as folder:
        name, _, argument = MODE.partition(':')
        MODES[name](Path(folder), *([argument] if argument else []))


if __name__ == '__main__':
    main()
