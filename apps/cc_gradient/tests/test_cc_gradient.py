"""M11 part E: mahoqc-cc-gradient as a program: input, output, files, publication, replay, errors.

Arguments: the program, its test version with planted faults (test_faults.cpp), a mode, and the options
MAHOQC_ENABLE_BINARY128 and MAHOQC_ENABLE_MPFR. What each mode covers and the limits of its comparisons:
docs/verification/cc-gradients.md, "Part E".
"""
from fractions import Fraction
from itertools import product
from math import comb
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import json
import locale
import os
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / 'apps/common/tests'), str(ROOT / 'tools')]
from density_program import NAMES, Matrices, check_files, exactly, number, quantities, side_files  # noqa: E402
from mahoqc_regression import exact, jsontext, tree  # noqa: E402
from mahoqc_regression.documents import DocumentError  # noqa: E402

PROGRAM, FAULTY = (Path(p).resolve() for p in sys.argv[1:3])
MODE, PART, METHOD = (sys.argv[3] + '::').split(':')[:3]  # for example types:mpfr:rhf
WIDE = {name: flag.upper() in ('ON', 'TRUE', '1') for name, flag in zip(('binary128', 'mpfr'), sys.argv[4:])}
SELECTED = [PART] if PART in WIDE else ['binary32', 'binary64']
SCF = ['symmetry', 'energy', 'orbitals', 'densities', 'spin_squared', 'electron_counts', 'iterations',
       'orthogonalization', 'basis']
ADDED = ['cc', 'geometry', 'gradient', 'gradient_terms', 'gradient_diagnostics', 'cc_gradient']
OWN_THRESHOLDS = ['gradient_symmetry', 'cc_multipliers', 'cc_multipliers_forbidden', 'cc_response',
                  'cc_response_resolution', 'cc_density']
SOLUTION = ('The coupled-cluster solution was reached from zero amplitudes; no check identifies it among several '
            'solutions.')
SPIN = ('spin_squared is that of the reference determinant; the coupled-cluster wave function is in general not a '
        'spin eigenfunction')
CURVATURE = ('Negative curvature was observed in the response equation: the Hartree-Fock solution appears not to be '
             'a minimum.')
SINGULAR = ('The response appears nearly singular. Relaxed density matrices and natural occupations may be nonunique '
            'or inaccurate. A small residual does not establish the accuracy of the forces.')
PHASES = ['amplitudes', 'triples', 'multipliers', 'residual_check', 'densities', 'response', 'contraction', 'order_two']
H2 = [('H', [0, 0, 0]), ('H', [0, 0, 1.4])]
H3 = [('H', [0, 0, 0]), ('H', [0, 0.3, 1.7]), ('H', [0.2, 0, 3.6])]
H4 = [('H', [0, 0, 0]), ('H', [0, 0.2, 1.5]), ('H', [0.3, 0, 3.6]), ('H', [0, -0.4, 5.2])]
HEH = [('He', [0, 0, 0]), ('H', [0, 0, 1.5])]
BEH = [('Be', [0, 0, 0]), ('H', [0, 0, 2.5])]
NH2 = [('N', [0, 0, 0]), ('H', [1.508, 0, 1.2]), ('H', [-1.508, 0, 1.2])]
WATER = [('O', [0, 0, 0]), ('H', [0, 1.43, 1.11]), ('H', [0, -1.43, 1.11])]


def molecule(atoms, method='rhf', multiplicity=1, scalar='binary64', charge=0, basis='sto-3g', model='ccsd(t)', core=None,
             order=None, write=None, **more):
    density = ({'max_order': order} if order else {}) | ({'write': write} if write is not None else {})
    doc = {'schema': {'name': 'mahoqc-input', 'version': 2},
           'system': {'geometry': {'unit': 'bohr', 'atoms': [{'element': e, 'position': p} for e, p in atoms]},
                      'charge': charge, 'multiplicity': multiplicity},
           'basis': {'name': basis} if isinstance(basis, str) else basis, 'method': {'name': method},
           'numerics': {'scalar_type': scalar}, 'output': {'prefix': 'run'},
           'cc': {'model': model} | ({} if core is None else {'frozen_core': core})}
    if density:
        doc['cc_gradient'] = {'density': density}
    return doc | more


def merged(doc, **sections):
    """The document with members of its sections added."""
    return doc | {key: doc.get(key, {}) | value for key, value in sections.items()}


def thresholds(doc, **values):
    return merged(doc, numerics={'thresholds': doc['numerics'].get('thresholds', {}) | values})


def many_functions(**more):
    """He2 with 20 s functions: order two needs a little more than 1 MiB in binary64."""
    shells = [{'atom': atom, 'angular_momentum': 0, 'exponents': [0.08 * 2.4**i], 'coefficients': [1]}
              for atom in (0, 1) for i in range(10)]
    return molecule([('He', [0, 0, 0]), ('He', [0, 0, 3.0])], basis={'shells': shells}, **more)


def call(doc, folder, program=PROGRAM, env=None):
    folder = Path(folder)
    folder.mkdir(exist_ok=True)
    text = doc if isinstance(doc, str) else json.dumps(doc)
    # The test program does not lie beside the data.
    data = {'MAHOQC_BASIS_DATA_DIR': str(PROGRAM.parent.parent / 'share/mahoqc/basis/bse')} if program == FAULTY else {}
    return subprocess.run([program, '-'], cwd=folder, input=text, text=True, capture_output=True,
                          env=os.environ | data | (env or {}))


def run(doc, folder, program=PROGRAM, env=None):
    process = call(doc, folder, program, env)
    out = json.loads(process.stdout)
    assert process.returncode == 0 and out['status'] == 'success' and not process.stderr, (doc, out.get('error'))
    assert list(out) == ['schema', 'status', 'provenance', 'input', 'thresholds', 'results', 'warnings', 'run']
    if program in (PROGRAM, FAULTY):
        check(doc, process.stdout, folder)
    return out


def harness_case(given, folder):
    return tree.Case('contract', Path(folder), given, SimpleNamespace(program='mahoqc-cc-gradient'), None, 'M11')


def check(doc, text, folder='.'):
    """Echo, thresholds and records by the reader of the regression harness."""
    given, out = jsontext.loads(doc if isinstance(doc, str) else json.dumps(doc)), jsontext.loads(text)
    if 'guess' in given['method']:
        return
    scalar = given['numerics']['scalar_type']
    expected = tree.expected_echo(harness_case(given, folder), exact.parse_scalar_tag(scalar + ('-256' if scalar == 'mpfr' else '')),
                                  output=out)
    assert out['input'] == expected, tree.first_difference(out['input'], expected)


def sibling(name):
    return PROGRAM.with_name('mahoqc-' + name)


def contents(folder):
    return {p.name: p.read_bytes() for p in Path(folder).iterdir()}


def refuse(doc, kind, location, text='', program=PROGRAM, env=None, folder='refused'):
    """An error of this kind and place, status 1, no results and no file."""
    folder = Path(folder)
    folder.mkdir(exist_ok=True)
    before = contents(folder)
    process = call(doc, folder, program, env)
    out = json.loads(process.stdout)
    assert process.returncode == 1 and out['status'] == 'error' and 'results' not in out, (doc, 'succeeded')
    error = out['error']
    assert (error['kind'], error['location']) == (kind, location) and text in error['message'], (kind, location, error)
    assert contents(folder) == before, 'a refused run changed a file'
    return error['message']


def epsilon(out):
    return Fraction(2)**(1 - out['provenance']['scalar_type']['precision_bits'])


# ---- input ---------------------------------------------------------------------------------------


def keys():
    """Defaults, echo, every kind of a wrong value at its key, and the other programs."""
    h2 = molecule(H2)
    plain = run({k: v for k, v in h2.items() if k != 'cc'}, 'plain')
    assert plain['input']['cc'] == {'model': 'ccsd', 'formulation': 'closed_shell', 'frozen_core': 0, 'max_iterations': 100,
                                    'diis_size': 8, 'memory_mib': 512}
    assert plain['input']['cc_gradient'] == {'max_iterations': 200, 'density': {'max_order': 1, 'write': []}}
    names = ['overlap_eigenvalue', 'energy_change', 'orbital_gradient', 'cc_residual', 'cc_energy_change', 'cc_multipliers',
             'cc_response']
    echoed = plain['input']['numerics']['thresholds']
    assert list(echoed) == names and all(echoed[k] == plain['thresholds'][k] for k in names)
    residual = 8 * sys.float_info.epsilon**0.75  # the first term of the default decides for two orbitals
    for name in ('cc_residual', 'cc_multipliers', 'cc_response'):
        assert abs(echoed[name] / residual - 1) < 1e-14
    for section in ({'cc_gradient': {}}, {'cc_gradient': {'density': {}}}, {'cc': {}, 'cc_gradient': {'max_iterations': 200}},
                    {'cc_gradient': {'density': {'max_order': 1, 'write': []}}}):
        out = run({k: v for k, v in h2.items() if k != 'cc'} | section, 'plain')
        assert out['results'] == plain['results'] and out['thresholds'] == plain['thresholds']

    def bad(value, *path, text=''):
        """The value at the place of `cc_gradient`, which is the location of the error."""
        node = value
        for key in reversed(path):
            node = {key: node}
        refuse(h2 | {'cc_gradient': node}, 'invalid_input', '.'.join(('cc_gradient', *path)), text)
    for value in (None, [], 1, 'x', True):
        bad(value)
        bad(value, 'density')
    for value in (0, -1, 1.5, '200', None, 2**63):
        bad(value, 'max_iterations')
    for value in (0, 3, 1.5, '2', None):
        bad(value, 'density', 'max_order')
    for value in (None, {}, 'relaxed_mo'):
        bad(value, 'density', 'write')
    bad(1, 'threshold')
    bad(1, 'density', 'files')

    def written(names, at, text, order=2):
        refuse(h2 | {'cc_gradient': {'density': {'max_order': order, 'write': names}}}, 'invalid_input',
               f'cc_gradient.density.write[{at}]', text)
    written(['relaxed'], 0, 'Unknown name')
    written(['relaxed_mo', 1], 1, '')
    written(['relaxed_mo', 'relaxed_ao', 'relaxed_mo'], 2, 'Repeated name')
    for name in NAMES[4:]:
        written(['relaxed_mo', name], 1, 'needs max_order 2', order=1)
    for key, values in (('model', ('ccsd(T)', 'mp2', 1)), ('frozen_core', (-1, 2)), ('memory_mib', (0, 2**63)),
                        ('max_iterations', (1,)), ('diis_size', (9,)), ('formulation', ('closed',)), ('density', ({},))):
        for value in values:
            refuse(h2 | {'cc': {key: value}}, 'invalid_input', 'cc.' + key)
    refuse(molecule(H3, 'uhf', 2, cc={'formulation': 'closed_shell'}), 'invalid_input', 'cc.formulation')
    for name in ('cc_residual', 'cc_energy_change', 'cc_multipliers', 'cc_response'):
        for value in (0, -1, 'nan', '1e400', None):
            refuse(thresholds(h2, **{name: value}), 'invalid_input', 'numerics.thresholds.' + name)
    for name in ('cc_density', 'mp2_response', 'gradient_symmetry'):
        refuse(thresholds(h2, **{name: 1}), 'invalid_input', 'numerics.thresholds.' + name)
    refuse(h2 | {'method': {'name': 'rhf', 'correlation': 'ccsd'}}, 'invalid_input', 'method.correlation')
    refuse(h2 | {'method': {'name': 'ccsd'}}, 'invalid_input', 'method.name')
    for section in ('mp2', 'mp2_gradient', 'ci', 'optimization', 'frequencies'):
        refuse(h2 | {section: {}}, 'invalid_input', section)
    refuse(molecule(H2, scalar='complex_binary64'), 'unsupported', 'numerics.scalar_type', 'requires real orbitals')
    for scalar, built in WIDE.items():
        if not built:
            refuse(molecule(H2, scalar=scalar), 'unsupported', 'numerics.scalar_type')
    # Every other program: an unknown key.
    for other in ('system', 'integrals', 'scf', 'scf-gradient', 'optimize', 'frequencies', 'mp2', 'mp2-gradient', 'cc'):
        doc = {k: v for k, v in h2.items() if k != 'cc'} | {'cc_gradient': {}}
        refuse(doc, 'invalid_input', 'cc_gradient', program=sibling(other))
        if other not in ('system', 'integrals'):
            refuse(thresholds({k: v for k, v in h2.items() if k != 'cc'}, cc_response=1), 'invalid_input',
                   'numerics.thresholds.cc_response', program=sibling(other))


def limits():
    """A larger threshold than the default does not loosen a run, a smaller one tightens it."""
    doc = molecule(WATER, core=1)
    names = ('cc_residual', 'cc_energy_change', 'cc_multipliers', 'cc_response')
    default = run(doc, 'run')
    for loose in ({name: '1e-3' for name in names}, {'cc_multipliers': '1e-3'}, {'cc_response': '1e-3'}):
        out = run(thresholds(doc, **loose), 'run')
        assert out['results'] == default['results'] and out['thresholds'] == default['thresholds'], loose
        echo = out['input']['numerics']['thresholds']
        assert list(echo) == list(default['input']['numerics']['thresholds'])
        assert all(echo[k] == loose.get(k, default['thresholds'][k]) for k in names)
    tight = {'cc_residual': '1e-13', 'cc_energy_change': '1e-13', 'cc_multipliers': '2e-13', 'cc_response': '3e-13'}
    out = run(thresholds(doc, **tight), 'run')
    assert all(out['thresholds'][k] == float(tight[k]) for k in names)
    r, before = out['results']['cc_gradient'], default['results']['cc_gradient']
    assert number(r['amplitude_residual']) < 1e-13 and number(r['multipliers']['residual']) < 2e-13
    assert number(r['response']['residual']) <= 3e-13 and r['multipliers']['iterations'] > before['multipliers']['iterations']
    # The multipliers and the response alone change nothing before them.
    for name in ('cc_multipliers', 'cc_response'):
        out = run(thresholds(doc, **{name: tight[name]}), 'run')
        assert out['results']['cc'] == default['results']['cc']
    # In binary32 the defaults of the amplitudes and the multipliers grow with the orbitals, the others do not: here one
    # value lies between them, one is larger than all and one smaller.
    mixed = {'cc_residual': '6e-5', 'cc_energy_change': '2e-5', 'cc_multipliers': '1e-3', 'cc_response': '6e-5'}
    wide = molecule(H4, scalar='binary32', basis='cc-pvdz', model='ccsd')
    out = run(thresholds(wide, **mixed), 'run')
    n, eps = out['results']['cc_gradient']['density']['frame']['orbitals'], 2.0**-23
    assert n == 20 and 8 * eps**0.75 < 6e-5 < 32 * eps * n < 1e-3
    for name, value in zip(names, (6e-5, 2e-5, 32 * eps * n, 8 * eps**0.75)):
        assert abs(out['thresholds'][name] / value - 1) < 4 * eps, name
        assert out['input']['numerics']['thresholds'][name] == mixed[name]
    # The number of evaluations is that of each iteration.
    steps = default['results']['cc']['solver']['iterations'], before['multipliers']['iterations']
    enough = run(merged(doc, cc={'max_iterations': max(steps)}), 'run')
    assert enough['results'] == default['results']
    refuse(merged(doc, cc={'max_iterations': steps[0] - 1}), 'not_converged', None, 'CCSD did not converge')
    refuse(merged(thresholds(doc, cc_multipliers='1e-18'), cc={'max_iterations': 40}), 'not_converged', None,
           'CC multipliers did not converge after 40 evaluations')
    refuse(merged(doc, cc_gradient={'max_iterations': 1}), 'not_converged', None, 'did not converge')


# ---- output --------------------------------------------------------------------------------------


def same_parts(doc, folder):
    """Runs the document. `results.cc` against mahoqc-cc with the thresholds in effect: equal bits, but for
    ccsd(t) the energies that contain the triples, each within its own limit of the two passes, and the bytes of the
    triples, which is a phase of another kind here. The Hartree-Fock part against mahoqc-scf-gradient."""
    folder = Path(folder)
    out = run(doc, folder, FAULTY, {'MAHOQC_TEST_LIMITS': 'limits.txt'})
    r = out['results']
    allowed = [Fraction(x) for x in (folder / 'limits.txt').read_text().split()] if (folder / 'limits.txt').exists() else []
    in_effect = {k: out['thresholds'][k] for k in ('cc_residual', 'cc_energy_change')}
    own = {k: v for k, v in doc.items() if k != 'cc_gradient'}
    given = {k: v for k, v in own['numerics'].get('thresholds', {}).items() if k not in ('cc_multipliers', 'cc_response')}
    own['numerics'] = own['numerics'] | {'thresholds': given | in_effect}
    if own.get('cc', {}).get('memory_mib') is not None:
        own['cc'] = own['cc'] | {'memory_mib': 4096}
    cc = run(own, folder, sibling('cc'))
    assert list(r) == [k for k in SCF if k in cc['results']] + ADDED
    found, wanted = (json.loads(json.dumps(x['results'])) for x in (out, cc))
    for x in (found, wanted):
        del x['cc']['memory']['planned_bytes']['triples'], x['cc']['memory']['limit_bytes']
    if wanted['cc']['triples']:
        parts = [x['cc'].pop('triples') for x in (found, wanted)]
        assert list(parts[0]) == list(parts[1]) == ['correction', 'connected', 'singles', 'fock', 'total']
        assert abs(allowed[0] - exactly(r['cc_gradient']['triples']['limit'])) <= epsilon(out) * allowed[0]
        for name, limit in zip(parts[0], allowed + [allowed[0] + 2 * epsilon(out) * abs(exactly(parts[1]['total']))]):
            assert abs(exactly(parts[0][name]) - exactly(parts[1][name])) <= limit, (name, float(limit), parts)
    assert {k: found[k] for k in found if k not in ADDED[1:]} == wanted
    first = list(cc['thresholds'])
    assert list(out['thresholds']) == first + OWN_THRESHOLDS
    assert cc['thresholds'] == {k: out['thresholds'][k] for k in first}
    plain = {k: v for k, v in own.items() if k != 'cc'}
    plain['numerics'] = plain['numerics'] | {'thresholds': {k: v for k, v in given.items() if not k.startswith('cc_')}}
    gradient = run(plain, folder, sibling('scf-gradient'))
    terms = r['gradient_terms']['hartree_fock']
    assert {k: v for k, v in terms.items() if k != 'total'} == gradient['results']['gradient_terms']
    assert terms['total'] == gradient['results']['gradient'] and r['geometry'] == gradient['results']['geometry']
    warnings = out['warnings']
    assert len(set(warnings)) == len(warnings) and set(cc['warnings']) <= set(warnings)
    method = doc['method']['name']
    assert warnings[-1] == SOLUTION and warnings.count(f'stability of the {method.upper()} solution was not tested') == 1
    assert (SPIN in warnings) == (method != 'rhf')
    return out


def shape_of_records(out):
    """Members, their order, nulls and the relations that the output itself must show."""
    r, m = out['results'], out['results']['cc_gradient']
    triples = r['cc']['model'] == 'ccsd(t)'
    assert list(m) == ['energy_correction', 'corrected_energy', 'amplitude_residual', 'multipliers', 'triples',
                       'condition_residual', 'response', 'density', 'memory']
    assert list(m['energy_correction']) == ['amplitudes', 'orbitals', 'total']
    assert list(m['multipliers']) == ['iterations', 'residual', 'history', 'singles_norm', 'doubles_norm',
                                      'forbidden_singles', 'forbidden_doubles']
    assert (m['triples'] is None) == (not triples)
    if triples:
        assert list(m['triples']) == ['second_pass_difference', 'limit', 'smallest_denominator']
        assert number(m['triples']['second_pass_difference']) <= number(m['triples']['limit'])
    history = m['multipliers']['history']
    assert [row['iteration'] for row in history] == list(range(1, m['multipliers']['iterations'] + 1))
    if history:
        assert history[-1]['residual'] == m['multipliers']['residual']
        assert number(m['multipliers']['residual']) < float(out['thresholds']['cc_multipliers'])
        assert number(m['amplitude_residual']) < float(out['thresholds']['cc_residual'])
    symmetry = r['symmetry']['enabled']
    for record in (m['multipliers']['forbidden_singles'], out['thresholds']['cc_multipliers_forbidden'],
                   m['density']['species_defect'], r['cc']['symmetry']):
        assert (record is None) == (not symmetry)
    raw = exactly((r['cc']['triples'] if triples else r['cc']['ccsd'])['total'])
    parts = [exactly(m['energy_correction'][k]) for k in ('amplitudes', 'orbitals', 'total')]
    eps = epsilon(out)
    assert abs(parts[0] + parts[1] - parts[2]) <= eps * (abs(parts[0]) + abs(parts[1]))
    assert abs(raw + parts[2] - exactly(m['corrected_energy'])) <= 2 * eps * abs(raw)
    assert list(m['response']) == ['unknowns', 'iterations', 'residual_checks', 'residual', 'max_multiplier',
                                   'negative_curvature_observed', 'near_singular_observed', 'stability']
    assert m['response']['stability'] == 'not_tested'
    density = m['density']
    assert list(density) == ['max_order', 'frame', 'natural_occupations', 'species_defect', 'order_two', 'checks',
                             'side_cars']
    spins = ['spin_summed'] if out['input']['method']['name'] == 'rhf' else ['alpha', 'beta']
    order = density['max_order']
    assert (density['order_two'] is None) == (order == 1)
    expected = [('trace', 'unrelaxed')] * len(spins) + [('energy_one', 'unrelaxed')] + [('trace', 'relaxed')] * len(spins)
    expected += [('energy_one', 'relaxed')]
    expected += [('occupations', k) for k in ('unrelaxed', 'relaxed') for _ in range(1 if len(spins) == 1 else 3)]
    if order == 2:
        for kind in ('unrelaxed', 'relaxed'):
            expected += [('partial_trace', kind)] * (2 * len(spins)) + [('energy_two', kind)]
    assert [(c['check'], c['matrix']) for c in density['checks']] == expected
    assert [c['limit'] for c in density['checks']] == [c['limit'] for c in out['thresholds']['cc_density']]
    for c in density['checks']:
        assert list(c) == ['check', 'matrix', 'spin', 'removed_spin', 'part', 'value', 'limit']
        assert c['value']['unit'] == ('hartree' if c['check'].startswith('energy') else 'dimensionless')
        assert number(c['value']) <= number(c['limit'])
    memory = m['memory']
    assert list(memory) == ['phases', 'peak_bytes', 'limit_bytes'] and list(memory['phases']) == PHASES
    assert memory['peak_bytes'] == max(memory['phases'].values()) <= memory['limit_bytes']
    assert memory['phases']['amplitudes'] == r['cc']['memory']['planned_bytes']['ccsd']
    assert (memory['phases']['order_two'] > 0) == (order == 2)
    # The ten terms and the total.
    terms = r['gradient_terms']
    assert list(terms) == ['hartree_fock', 'correlation']
    rows = [t['values'] for part in terms.values() for name, t in part.items() if name != 'total']
    for i, x in enumerate(r['gradient']['values']):
        values = [exactly(row[i]) for row in rows]
        assert abs(sum(values) - exactly(x)) <= 32 * eps * sum(map(abs, values)) + Fraction(1, 2**1000)


def output():
    """Both models with a frozen core, with and without symmetry, orders one and two."""
    doc = {'rhf': molecule(WATER, core=1), 'uhf': molecule(NH2, 'uhf', 2, core=1), 'rohf': molecule(NH2, 'rohf', 2, core=1)}[PART]
    for enabled, model in ((True, 'ccsd'), (True, 'ccsd(t)'), (False, 'ccsd(t)')):
        case = merged(doc, cc={'model': model}, symmetry={'enabled': enabled})
        one = same_parts(case, PART)
        shape_of_records(one)
        two = run(merged(case, cc_gradient={'density': {'max_order': 2}}), PART)
        shape_of_records(two)
        # Order two adds records and a phase; full weights give the same gradient within rounding.
        m, n = one['results'].pop('cc_gradient'), two['results'].pop('cc_gradient')
        assert n['density']['checks'][:len(m['density']['checks'])] == m['density']['checks'] or model == 'ccsd(t)'
        if model == 'ccsd':
            assert one['results'] == two['results'] and m['corrected_energy'] == n['corrected_energy']
        else:
            pairs = zip(one['results']['gradient']['values'], two['results']['gradient']['values'])
            assert all(abs(x - y) < 1e-12 for x, y in pairs)
        # CCG-EQ-070: the whole trace is N (N - 1), for the triples plus twice the particles of D(T).
        electrons = 10 if PART == 'rhf' else 9
        for kind in ('unrelaxed', 'relaxed'):
            excess = number(n['density']['order_two'][kind]['whole_trace']) - electrons * (electrons - 1)
            assert (abs(excess) < 1e-10) == (model == 'ccsd') and excess > -1e-10


def m9():
    """The regression inputs of mahoqc-cc that have results, in groups."""
    cases = sorted(p.parent for p in (ROOT / 'regressions/M000009').glob('cc-*/input.json'))
    small = 'cc-h2 cc-li cc-lih cc-n-rohf cc-nh2 cc-ch2 cc-n2 cc-o2 cc-acetylene cc-water-2r cc-water-r'.split()
    seen = 0
    for case in cases:
        name = max((s for s in small if case.name.startswith(s)), key=len, default=None)
        text = json.loads((case / 'comparison.json').read_text())
        if 'expected_errors' in text or name != PART or (METHOD and not case.name.endswith(METHOD)):
            continue
        doc = json.loads((case / 'input.json').read_text())
        folder = Path(case.name)
        folder.mkdir()
        geometry = (case / doc['system']['geometry']['file']).resolve()
        shutil.copy(geometry, folder)
        doc['system']['geometry']['file'] = geometry.name
        doc['output'] = {'prefix': 'run'}
        types = {p.name.split('.')[1].split('-')[0] for p in case.glob('self-reference.*.json')} or {'binary64'}
        for scalar in types:
            if WIDE.get(scalar, True):
                doc['numerics']['scalar_type'] = scalar
                shape_of_records(same_parts(doc, folder))
                seen += 1
    assert seen or PART == 'cc-li', 'no input'


def special():
    """No excitation, no triple, everything frozen, an atom, a spin without electrons, a dropped mode."""
    def zero(node):
        return all(float(x) == 0 for x in node['values'])
    for model, order in product(('ccsd', 'ccsd(t)'), (1, 2)):
        out = same_parts(molecule([('He', [0, 0, 0])], model=model, order=order), 'he')
        shape_of_records(out)
        m = out['results']['cc_gradient']
        assert m['multipliers']['iterations'] == 0 and m['multipliers']['residual'] is None
        assert number(m['amplitude_residual']) == number(m['energy_correction']['total']) == 0
        assert m['corrected_energy'] == out['results']['energy']['total'] and m['response']['unknowns'] == 0
        assert all(zero(t) for t in out['results']['gradient_terms']['correlation'].values())
        assert [bool(x) for x in m['memory']['phases'].values()] == [False] * 7 + [order == 2]
        # All electrons frozen: no correlation, but an unknown.
        out = same_parts(molecule(HEH, charge=1, model=model, core=1, order=order), 'frozen')
        shape_of_records(out)
        assert out['results']['cc_gradient']['response']['unknowns'] == 1
        assert out['results']['gradient'] == out['results']['gradient_terms']['hartree_fock']['total']
        # Two electrons have no triple: ccsd(t) is ccsd.
        out = same_parts(molecule(H2, model=model, basis='6-31g', order=order), 'h2')
        shape_of_records(out)
        assert out['results']['cc_gradient']['memory']['phases']['triples'] == 0
        if model == 'ccsd(t)':
            assert out['results']['cc_gradient']['triples'] == {
                'second_pass_difference': {'value': 0.0, 'unit': 'hartree'}, 'limit': {'value': 0.0, 'unit': 'hartree'},
                'smallest_denominator': None}
            assert out['results']['gradient'] == ccsd['results']['gradient']
        else:
            ccsd = out
    for method in ('uhf', 'rohf'):
        shape_of_records(same_parts(molecule([('H', [0, 0, 0])], method, 2, basis='6-31g', order=2), 'atom'))
        shape_of_records(same_parts(molecule(BEH, method, 2, core=1, order=2), 'beh'))
    shells = [{'atom': i, 'angular_momentum': 0, 'exponents': [x], 'coefficients': [1]}
              for i, x in ((0, 1.3), (0, 0.4), (0, 0.4001), (1, 0.9), (1, 0.3))]
    doc = thresholds(molecule(HEH, charge=1, basis={'shells': shells}, order=2, symmetry={'enabled': False}),
                     overlap_eigenvalue='1e-6')
    out = same_parts(doc, 'dropped')
    shape_of_records(out)
    assert out['results']['orthogonalization']['dropped_count'] == 1
    assert out['results']['cc_gradient']['density']['frame']['orbitals'] == 4
    assert not zero(out['results']['gradient_terms']['correlation']['truncation'])


def types():
    """Every scalar type; any accepted memory limit gives the same numbers and files, for MPFR in the mode
    types-limits, for the time with sanitizers."""
    for scalar in SELECTED:
        for method in [METHOD] if METHOD else ['rhf', 'uhf', 'rohf']:
            basis = 'sto-3g' if scalar == 'mpfr' or method == 'rhf' else '6-31g'
            doc = molecule(H4 if method == 'rhf' else H3, method, 1 if method == 'rhf' else 2, scalar, basis=basis, order=2,
                           write=NAMES)
            folder = Path(f'{scalar}-{method}')
            out = run(doc, folder)
            if MODE == 'types':
                shape_of_records(out)
                same_parts(doc, f'other-{scalar}-{method}')
            kind = str if scalar in WIDE else float
            for node in (out['results']['cc_gradient']['corrected_energy']['value'], out['thresholds']['cc_response'],
                         out['thresholds']['cc_multipliers'], out['results']['cc_gradient']['multipliers']['singles_norm']):
                assert type(node) is kind
            before = contents(folder)
            for mib in (1, 4096) if MODE == 'types-limits' or scalar != 'mpfr' else ():
                other = run(merged(doc, cc={'memory_mib': mib}), folder)
                assert contents(folder) == before and other['thresholds'] == out['thresholds']
                results = [json.loads(json.dumps(x['results'])) for x in (out, other)]
                for r in results:
                    assert r['cc']['memory'].pop('limit_bytes') == r['cc_gradient']['memory'].pop('limit_bytes')
                assert results[0] == results[1]


# ---- files ---------------------------------------------------------------------------------------


def files():
    """Energies, traces and densities from the files alone, in every type."""
    for scalar in SELECTED:
        for method in ('rhf', 'uhf', 'rohf'):
            atoms, spin = (BEH, 2) if method != 'rhf' else ([('Li', [0, 0, 0]), ('H', [0, 0, 3.0])], 1)
            doc = molecule(atoms, method, spin, scalar, core=None if method == 'rhf' else 1, order=2, write=NAMES)
            if scalar == 'mpfr':  # s functions alone, for the time with sanitizers
                doc = molecule(H4 if method == 'rhf' else H3, method, 1 if method == 'rhf' else 2, scalar, order=2, write=NAMES)
            folder = f'files-{scalar}-{method}'
            out = run(doc, folder)
            r = out['results']
            targets = {'unrelaxed': exactly(r['cc']['triples']['total'])
                       + exactly(r['cc_gradient']['energy_correction']['amplitudes']),
                       'relaxed': exactly(r['cc_gradient']['corrected_energy'])}
            m = Matrices(out, folder, lambda inputs: run(inputs, folder, sibling('integrals')), 'cc', targets)
            check_files(m)


def names():
    """Each name alone gives its file, equal to that of a run with all; nothing else is written. A run without the
    matrix of order two holds averaged weights, so that for ccsd(t) the last digits of some files differ."""
    doc = molecule(H3, 'rohf', 2, basis='6-31g', model='ccsd')
    whole = run(doc | {'cc_gradient': {'density': {'max_order': 2, 'write': NAMES[::-1]}}}, 'all')
    every, cars = contents('all'), whole['results']['cc_gradient']['density']['side_cars']
    assert list(cars) == NAMES and sorted(d['file'] for d in side_files(whole['results'])) == sorted(every)
    run(doc, 'none')
    base = contents('none')
    assert not any('cc_' in name for name in base)
    for name in NAMES:
        order = 2 if name in NAMES[4:] else 1
        one = run(doc | {'cc_gradient': {'density': {'max_order': order, 'write': [name]}}}, name)
        assert one['results']['cc_gradient']['density']['side_cars'] == {name: cars[name]}
        assert contents(name) == base | {d['file']: every[d['file']] for d in side_files(cars[name])}
        found = [d['file'] for d in side_files(cars[name])]
        assert found == ([f'run.{quantities("cc")[name]}.bin'] if name != 'relaxed_ao' else
                         [f'run.density_cc_relaxed_{k}.bin' for k in ('total', 'alpha', 'beta')])


def publication():
    """Failures at every file and every rename: before the first final name nothing changes."""
    source = run({k: v for k, v in molecule(H3, 'rohf', 2, basis='6-31g').items() if k != 'cc'}, 'source', sibling('scf'))
    Path('source/start.json').write_text(json.dumps(source))
    doc = molecule(H3, 'rohf', 2, basis='6-31g', order=2, write=NAMES)
    doc['method']['guess'] = {'kind': 'restart', 'file': '../source/start.json'}
    clean = run(doc, 'clean', FAULTY)
    good = contents('clean')
    cars = clean['results']['cc_gradient']['density']['side_cars']
    order = [d['file'] for name in NAMES for d in side_files(cars[name])]
    staged = [d['file'] for name in NAMES[4:] + NAMES[:4] for d in side_files(cars[name])]
    assert len(order) == 8 and set(order) < set(good)

    def failing(folder, env, kind='io_failure', location='output.directory'):
        """A run over files of an earlier one. Returns the message and the names that changed."""
        folder = Path(folder)
        folder.mkdir()
        for name in good:
            (folder / name).write_bytes(b'earlier')
        process = call(doc, folder, FAULTY, env)
        out = json.loads(process.stdout)
        assert process.returncode == 1 and 'results' not in out, env
        assert (out['error']['kind'], out['error']['location']) == (kind, location), out['error']
        left = contents(folder)
        assert left.keys() == good.keys(), left.keys() ^ good.keys()
        changed = {name for name in left if left[name] != b'earlier'}
        assert all(left[name] == good[name] for name in changed), 'a file is neither the old nor the new one'
        return out['error']['message'], changed
    for kind in ('write', 'close', 'rename'):
        for at in range(1, 10):  # the eight density files, then the first of the driver
            message, changed = failing(f'{kind}{at}', {'MAHOQC_TEST_FAULT': f'{kind}:{at}'})
            if at == 9:
                assert changed == set(order)
            else:
                assert changed == (set(order[:at - 1]) if kind == 'rename' else set())
                assert (order if kind == 'rename' else staged)[at - 1] in message, message
    for i, (defect, text) in enumerate((('trace:unrelaxed', 'trace, unrelaxed'), ('energy_two:unrelaxed', 'energy_two, unrelaxed'),
                                        ('partial_trace:relaxed', 'partial_trace, relaxed'))):
        message, changed = failing(f'defect{i}', {'MAHOQC_TEST_DEFECT': defect}, 'numerical_failure', None)
        assert 'CC density check ' + text in message and not changed, message


def replay():
    """The echoed input with its archived guess gives the same results and files."""
    for scalar in SELECTED:
        for method, atoms, spin in (('rhf', H4, 1), ('uhf', H3, 2), ('rohf', H3, 2)):
            if METHOD and method != METHOD:
                continue
            source, archive = Path(f'source-{scalar}-{method}'), Path(f'archive-{scalar}-{method}')
            basis = 'sto-3g' if scalar == 'mpfr' else '6-31g'
            doc = molecule(atoms, method, spin, scalar, basis=basis)
            plain = {k: v for k, v in doc.items() if k != 'cc'}
            start = run(plain, source, sibling('scf-gradient' if method == 'uhf' else 'scf'))
            (source / 'start.json').write_text(json.dumps(start))
            restart = {'name': method, 'guess': {'kind': 'restart', 'file': f'../{source}/start.json'}}
            doc['method'] = restart
            if method != 'rhf':  # with rhf every default is left out
                doc['cc_gradient'] = {'density': {'max_order': 2, 'write': NAMES}}
                doc = thresholds(doc, cc_residual='1e-2', cc_multipliers='1e-2',
                                 cc_response='0.90e-6' if scalar == 'binary32' else '1.250e-12')
            hostile = {'MAHOQC_TEST_HOSTILE_LOCALE': '1'} if MODE == 'hostile' else {}
            program = FAULTY if hostile else PROGRAM
            out = run(doc, archive, program, hostile)
            echo = out['input']
            for name in ('cc_residual', 'cc_multipliers', 'cc_response'):
                given = doc['numerics'].get('thresholds', {}).get(name)
                assert echo['numerics']['thresholds'][name] == (given or out['thresholds'][name])
            before = contents(archive)
            for file in source.iterdir():
                file.unlink()
            text = json.dumps(echo)
            clean = {k: v for k, v in os.environ.items() if not k.startswith(('MPFRXX_', 'MPCXX_', 'GMPXX_', 'LC_ALL'))}
            again = [run(text, archive, program, hostile)]
            if hostile:
                process = subprocess.run([PROGRAM, '-'], cwd=archive, input=text, text=True, capture_output=True, env=clean)
                again.append(json.loads(process.stdout))
            for other in again:
                for key in ('input', 'thresholds', 'results', 'warnings'):
                    assert other[key] == out[key], key
                assert contents(archive) == before
            # No restart source for any program that takes one.
            (archive / 'own.json').write_text(json.dumps(out))
            for name in ('cc-gradient', 'scf', 'scf-gradient', 'cc'):
                own = (molecule(atoms, method, spin, scalar, basis=basis) if name.startswith('cc') else plain) | {
                    'method': {'name': method, 'guess': {'kind': 'restart', 'file': f'../{archive}/own.json'}}}
                refuse(own, 'invalid_input', 'method.guess.file', 'Restart source', sibling(name))


# ---- errors and warnings -------------------------------------------------------------------------


def errors():
    """Two faults at once, of neighbouring steps of the design: the first one is reported."""
    water = molecule(WATER)
    refuse(water | {'cc_gradient': 1, 'cc': {'frozen_core': 6}}, 'invalid_input', 'cc_gradient')
    refuse(water | {'basis': {'name': 'sto-4g'}, 'cc': {'frozen_core': 6}}, 'invalid_input', 'basis.name')
    refuse(thresholds(water | {'cc': {'frozen_core': 6}}, cc_residual=0), 'invalid_input', 'numerics.thresholds.cc_residual')
    refuse(water | {'cc': {'frozen_core': 6}, 'cc_gradient': {'max_iterations': 0}}, 'invalid_input', 'cc.frozen_core')
    refuse(water | {'cc_gradient': {'max_iterations': 0, 'steps': 1}}, 'invalid_input', 'cc_gradient.steps')
    refuse(water | {'cc_gradient': {'max_iterations': 0, 'density': 1}}, 'invalid_input', 'cc_gradient.max_iterations')
    refuse(thresholds(water | {'cc_gradient': {'density': {'write': ['x']}}}, cc_multipliers=0), 'invalid_input',
           'cc_gradient.density.write[0]')
    refuse(thresholds(water, cc_multipliers=0, cc_response=0), 'invalid_input', 'numerics.thresholds.cc_multipliers')
    missing = {'method': {'name': 'rhf', 'guess': {'kind': 'restart', 'file': 'missing.json'}}}
    refuse(thresholds(water | missing, cc_response=0), 'invalid_input', 'numerics.thresholds.cc_response')
    refuse(water | {'method': {'name': 'rhf', 'max_iterations': 2}, 'cc': {'memory_mib': 1}}, 'not_converged', None)
    # The reference before the plan, the plan before the amplitudes.
    split = molecule([('Ne', [0, 0, 0])], core=3, basis='6-31g', order=2)
    refuse(merged(split, cc={'max_iterations': 2}), 'invalid_input', 'cc.frozen_core')
    large = many_functions(order=2)
    refuse(merged(large, cc={'memory_mib': 1, 'max_iterations': 2}), 'invalid_input', 'cc.memory_mib',
           'CC order-two phase needs')
    refuse(merged(large, cc={'max_iterations': 2}, cc_gradient={'max_iterations': 1}), 'not_converged', None, 'CCSD')

    def planted(doc, defect, kind, text, location=None, **more):
        refuse(doc, kind, location, text, FAULTY, {'MAHOQC_TEST_DEFECT': defect} | more)
    nh2 = molecule(NH2, 'rohf', 2, core=1, order=2, write=NAMES)
    short = merged(nh2, cc_gradient={'max_iterations': 1})
    planted(thresholds(merged(nh2, cc={'max_iterations': 60}), cc_multipliers='1e-18'), 'trace:unrelaxed', 'not_converged',
            'CC multipliers did not converge')
    for name in ('trace', 'energy_one'):
        planted(short, name + ':unrelaxed', 'numerical_failure', f'CC density check {name}, unrelaxed')
    planted(short, 'trace:relaxed', 'not_converged', 'did not converge')
    planted(nh2, 'trace:relaxed', 'numerical_failure', 'CC density check trace, relaxed, spin alpha: value=')
    planted(nh2, 'occupations:unrelaxed', 'numerical_failure', 'CC density check occupations', MAHOQC_TEST_RANGE='contraction')
    planted(nh2, 'partial_trace:unrelaxed', 'numerical_failure', 'The CCSD(T) overlap term of the gradient is not finite',
            MAHOQC_TEST_RANGE='contraction')
    planted(nh2, 'energy_two:relaxed', 'io_failure', 'cc_rdm2_unrelaxed', 'output.directory', MAHOQC_TEST_FAULT='write:1')
    planted(nh2, 'energy_two:relaxed', 'numerical_failure', 'energy_two, relaxed', MAHOQC_TEST_FAULT='write:3')
    # Standard input without a prefix: at the first file that is written, after the checks before it.
    nameless = nh2 | {'output': {}}
    planted(nameless, 'energy_two:unrelaxed', 'numerical_failure', 'energy_two, unrelaxed')
    refuse(nameless, 'invalid_input', 'output.prefix')
    refuse(merged(nh2, output={'directory': 'missing'}), 'io_failure', 'output.directory')


def response():
    """The warnings in their order, and observations that change no number."""
    for method, atoms, spin in (('rhf', WATER, 1), ('uhf', H3, 2), ('rohf', H3, 2)):
        doc = molecule(atoms, method, spin)
        plain = run(doc, 'plain')
        stability = f'stability of the {method.upper()} solution was not tested'
        for observed, texts in (('', []), ('negative', [CURVATURE]), ('negative,singular', [CURVATURE, SINGULAR])):
            out = run(doc, 'observed', FAULTY, {'MAHOQC_TEST_OBSERVED': observed})
            r = out['results']['cc_gradient']['response']
            assert r['negative_curvature_observed'] is (CURVATURE in texts)
            assert r['near_singular_observed'] is (SINGULAR in texts) and r['stability'] == 'not_tested'
            tail = ([SPIN] if method != 'rhf' else []) + [stability] + texts + [SOLUTION]
            assert out['warnings'][-len(tail):] == tail, out['warnings']
            kept = [json.loads(json.dumps(x['results'])) for x in (plain, out)]
            for x in kept:
                del x['cc_gradient']['response']
            assert kept[0] == kept[1]


def memory():
    """The least whole number of MiB is accepted and the one below refused, with the phase and its bytes."""
    doc = many_functions(order=2)
    whole = run(doc, 'memory')
    phases = whole['results']['cc_gradient']['memory']['phases']
    # The row "order two" of the design for the closed shell with full weights: the packed matrix and the larger one of
    # filling and checks.
    n, o, v = 20, 2, 18
    x = o * v
    packed = sum(t * (t + 1) // 2 for t in (comb(n, 2), n**2, comb(n, 2)))
    held = 2 * (x + x**2) + 2 * x**2 + o**4 + x**2 + (v**2 * x + o**2 * x + x**2)
    assert phases['order_two'] == 8 * (packed + max(10 * n**2 + held + n**3 + o**2 * v, 2 * n**3))
    assert 2**20 < phases['order_two'] == max(phases.values()) <= 2**21
    # In spin blocks the multipliers need most.
    ammonia = [('N', [0, 0, 0.2]), ('H', [1.8, 0, -0.5]), ('H', [-0.9, 1.5588, -0.5]), ('H', [-0.9, -1.5588, -0.5])]
    blocks = molecule(ammonia, basis='6-31g', cc={'model': 'ccsd(t)', 'formulation': 'spin_orbital'})
    message = refuse(merged(blocks, cc={'memory_mib': 1}), 'invalid_input', 'cc.memory_mib', 'CC multipliers phase needs')
    assert 2**20 < int(message.split('needs ')[1].split()[0]) <= 2**21
    # One MiB more is enough for all phases: the run comes as far as the iteration.
    refuse(merged(blocks, cc={'memory_mib': 2, 'max_iterations': 2}), 'not_converged', None, 'CCSD did not converge')
    refuse(merged(doc, cc={'memory_mib': 1}), 'invalid_input', 'cc.memory_mib',
           f'CC order-two phase needs {phases["order_two"]} bytes and the limit is {2**20}')
    tight = run(merged(doc, cc={'memory_mib': 2}), 'memory')
    x, y = (json.loads(json.dumps(r['results'])) for r in (whole, tight))
    for r in (x, y):
        assert r['cc']['memory'].pop('limit_bytes') == r['cc_gradient']['memory'].pop('limit_bytes')
    assert x == y
    # mahoqc-cc accepts what this program refuses.
    run(merged({k: v for k, v in doc.items() if k != 'cc_gradient'}, cc={'memory_mib': 1}), 'memory', sibling('cc'))


# ---- the reader of the regression harness --------------------------------------------------------


def leaves(node, path=()):
    """Every place of a part of a document that is no object: numbers, texts, null and lists as a whole."""
    if isinstance(node, dict) and node:
        for key, child in node.items():
            yield from leaves(child, (*path, key))
    elif isinstance(node, list) and node and isinstance(node[0], dict):
        for i, child in enumerate(node):
            yield from leaves(child, (*path, i))
    else:
        yield path, node


def harness():
    """The harness refuses an output with a missing, an additional or a wrong member in `cc_gradient`, and wrong limits."""
    doc = molecule(NH2, 'rohf', 2, core=1, order=2, write=['relaxed_mo'])
    text = call(doc, 'harness').stdout
    check(doc, text)
    out, case, scalar = json.loads(text), harness_case(jsontext.loads(json.dumps(doc)), '.'), exact.parse_scalar_tag('binary64')

    def at(document, path):
        for key in path:
            document = document[key]
        return document

    def accepted(change):
        other = jsontext.loads(text)
        change(other)
        try:
            return other['input'] == tree.expected_echo(case, scalar, output=other)
        except DocumentError:
            return False

    def put(path, value):
        def change(document):
            at(document, path[:-1])[path[-1]] = value
        return change
    big, negative = jsontext.JsonNumber('7e+05'), jsontext.JsonNumber('-3')
    missed, tried, place = set(), 0, ('results', 'cc_gradient')
    for path, node in leaves(at(out, place)):
        whole = (*place, *path)
        wrong = [not node, None] if isinstance(node, bool) else [big, negative, None] if isinstance(node, (int, float)) \
            else ['x', None] if isinstance(node, str) else [{}] if node is None else [None, []]
        changes = [(str(getattr(x, 'text', x)), put(whole, x)) for x in wrong]
        changes.append(('less', lambda d, w=whole: at(d, w[:-1]).pop(w[-1])))
        if isinstance(whole[-1], str):
            changes.append(('more', lambda d, w=whole: at(d, w[:-1]).update(another=big)))
        tried += len(changes)
        missed |= {('/'.join(map(str, path)), name) for name, change in changes if accepted(change)}
    # What one output cannot tell: how large numbers without a limit are.
    unknown = {(k + '/value', '7e+05') for k in ('condition_residual', 'response/max_multiplier', 'triples/smallest_denominator', 'triples/limit',
                                                 'density/species_defect/unrelaxed', 'density/species_defect/relaxed',
                                                 'density/species_defect/energy_weighted')}
    rows = out['results']['cc_gradient']['multipliers']['history']
    unknown |= {(f'multipliers/history/{i}/residual/value', '7e+05') for i in range(len(rows) - 1)}
    assert missed <= unknown, sorted(missed - unknown)
    for path, value in ((('thresholds', 'cc_multipliers'), jsontext.JsonNumber('1e-12')), (('thresholds', 'cc_residual'), big),
                        (('thresholds', 'cc_response_resolution'), big), (('thresholds', 'cc_multipliers_forbidden'), None),
                        (('thresholds', 'cc_density'), []), (('thresholds', 'gradient_symmetry'), big),
                        (('input', 'cc_gradient', 'density', 'max_order'), jsontext.JsonNumber('1')),
                        (('input', 'cc', 'model'), 'ccsd'), (('warnings',), out['warnings'][:-1]),
                        (('warnings',), out['warnings'] + [SOLUTION])):
        tried += 1
        assert not accepted(put(path, value)), (path, value)
    print(f'{tried} changed outputs, accepted: {sorted(missed)}')


MODES = {'keys': keys, 'limits': limits, 'output': output, 'm9': m9, 'special': special, 'types': types, 'types-limits': types, 'files': files,
         'names': names, 'publication': publication, 'replay': replay, 'hostile': replay, 'errors': errors,
         'response': response, 'memory': memory, 'harness': harness}
if __name__ == '__main__':
    if MODE == 'hostile':
        try:
            locale.setlocale(locale.LC_ALL, '')
        except locale.Error:
            sys.exit(77)
        assert locale.localeconv()['decimal_point'] == ','
    with TemporaryDirectory() as scratch:
        os.chdir(scratch)
        MODES[MODE]()
        os.chdir('/')
