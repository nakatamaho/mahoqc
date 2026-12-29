"""M10 part D: mahoqc-mp2-gradient as a program: input, output, files, publication, replay, errors.

Arguments: the program, its test version with planted faults (test_faults.cpp), a mode, and the
options MAHOQC_ENABLE_BINARY128 and MAHOQC_ENABLE_MPFR. What each mode covers and the limits of
its comparisons: docs/verification/mp2-gradients.md, "Tests of the program" and "Part D, step 2".
"""
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import comb
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import json
import locale
import os
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / 'tools'), str(ROOT / 'apps/ci/tests')]
from density_reader import Density, full_array  # noqa: E402
from mahoqc_regression import exact, jsontext, tree  # noqa: E402
from mahoqc_regression.documents import DocumentError  # noqa: E402

PROGRAM, FAULTY = (Path(p).resolve() for p in sys.argv[1:3])
MODE, PART, METHOD = (sys.argv[3] + '::').split(':')[:3]  # for example types:mpfr:rhf
WIDE = {name: flag.upper() in ('ON', 'TRUE', '1') for name, flag in zip(('binary128', 'mpfr'), sys.argv[4:])}
# A part `binary128` or `mpfr` runs that type, no part the two others.
SELECTED = [PART] if PART in WIDE else ['binary32', 'binary64']
NAMES = ['unrelaxed_mo', 'relaxed_mo', 'relaxed_ao', 'energy_weighted_ao', 'two_particle_unrelaxed',
         'two_particle_relaxed']
QUANTITIES = {'unrelaxed_mo': 'mp2_rdm1_unrelaxed', 'relaxed_mo': 'mp2_rdm1_relaxed',
              'energy_weighted_ao': 'density_mp2_energy_weighted', 'two_particle_unrelaxed': 'mp2_rdm2_unrelaxed',
              'two_particle_relaxed': 'mp2_rdm2_relaxed'}
SCF = ['symmetry', 'energy', 'orbitals', 'densities', 'spin_squared', 'electron_counts', 'iterations',
       'orthogonalization', 'basis']
ADDED = ['mp2', 'geometry', 'gradient', 'gradient_terms', 'gradient_diagnostics', 'mp2_gradient']
MP2_THRESHOLDS = ['mp2_' + k for k in ('energy_change', 'orbital_gradient', 'resolution', 'gap', 'denominator',
                                       'metric', 'frame', 'leakage', 'character_factor')]
CURVATURE = ('Negative curvature was observed in the response equation: the Hartree-Fock solution appears not to be '
             'a minimum.')
SINGULAR = ('The response appears nearly singular. Relaxed density matrices and natural occupations may be nonunique '
            'or inaccurate. A small residual does not establish the accuracy of the forces.')
H = [('H', [0, 0, 0])]
H2 = H + [('H', [0, 0, 1.4])]
H3 = [('H', [0, 0, 0]), ('H', [0, 0.3, 1.7]), ('H', [0.2, 0, 3.6])]
HEH = [('He', [0, 0, 0]), ('H', [0, 0, 1.5])]
BEH = [('Be', [0, 0, 0]), ('H', [0, 0, 2.5])]
NH2 = [('N', [0, 0, 0]), ('H', [1.508, 0, 1.2]), ('H', [-1.508, 0, 1.2])]
WATER = [('O', [0, 0, 0]), ('H', [0, 1.43, 1.11]), ('H', [0, -1.43, 1.11])]


def molecule(atoms, method='rhf', multiplicity=1, scalar='binary64', charge=0, basis='sto-3g', core=None, order=None,
             write=None, **more):
    density = ({'max_order': order} if order else {}) | ({'write': write} if write is not None else {})
    doc = {'schema': {'name': 'mahoqc-input', 'version': 2},
           'system': {'geometry': {'unit': 'bohr', 'atoms': [{'element': e, 'position': p} for e, p in atoms]},
                      'charge': charge, 'multiplicity': multiplicity},
           'basis': {'name': basis} if isinstance(basis, str) else basis, 'method': {'name': method},
           'numerics': {'scalar_type': scalar}, 'output': {'prefix': 'run'}}
    if core is not None:
        doc['mp2'] = {'frozen_core': core}
    if density:
        doc['mp2_gradient'] = {'density': density}
    return doc | more


def many_functions(distance, method, multiplicity, **more):
    """He2, or HeH as a doublet, with 20 s functions, the least number for which order two needs
    more than 1 MiB in binary64."""
    shells = [{'atom': atom, 'angular_momentum': 0, 'exponents': [0.08 * 2.4**i], 'coefficients': [1]}
              for atom in (0, 1) for i in range(10)]
    return molecule([('He', [0, 0, 0]), ('He' if multiplicity == 1 else 'H', [0, 0, distance])], method, multiplicity,
                    basis={'shells': shells}, **more)


def merged(doc, **sections):
    """The document with members of its sections added."""
    return doc | {key: doc.get(key, {}) | value for key, value in sections.items()}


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
        check(doc, process.stdout)
    return out


def refuse(doc, kind, location, text='', program=PROGRAM, env=None, folder='refused'):
    """An error of this kind and place, status 1, no results and no file."""
    folder = Path(folder)
    folder.mkdir(exist_ok=True)
    before = contents(folder)
    process = call(doc, folder, program, env)
    out = json.loads(process.stdout)
    assert process.returncode == 1 and out['status'] == 'error' and 'results' not in out, (doc, out)
    error = out['error']
    assert (error['kind'], error['location']) == (kind, location) and text in error['message'], (kind, location, error)
    assert contents(folder) == before, 'a refused run changed a file'
    return error['message']


def contents(folder):
    return {p.name: p.read_bytes() for p in Path(folder).iterdir()}


def check(doc, text):
    """Echo, thresholds and records by the reader of the regression harness."""
    given, out = jsontext.loads(doc if isinstance(doc, str) else json.dumps(doc)), jsontext.loads(text)
    if out['provenance']['program'] != 'mahoqc-mp2-gradient' or 'guess' in given['method']:
        return
    case = tree.Case('contract', Path(), given, SimpleNamespace(program='mahoqc-mp2-gradient'), None, 'M10')
    scalar = given['numerics']['scalar_type']
    tag = exact.parse_scalar_tag(scalar + ('-256' if scalar == 'mpfr' else ''))
    expected = tree.expected_echo(case, tag, output=out)
    assert out['input'] == expected, tree.first_difference(out['input'], expected)


def number(node):
    return float(node['value'] if isinstance(node, dict) else node)


def exactly(node):
    return exact.real_of_json(jsontext.loads(json.dumps(node['value'] if isinstance(node, dict) else node)))


def side_files(node):
    """The descriptions of all files in a part of an output."""
    if isinstance(node, dict) and 'sha256' in node and 'file' in node:
        return [node]
    children = node.values() if isinstance(node, dict) else node if isinstance(node, list) else []
    return [d for child in children for d in side_files(child)]


# ---- input ---------------------------------------------------------------------------------------


def keys():
    h2 = molecule(H2)
    if PART == 'others':
        return foreign_keys(h2)
    plain = run(h2, 'plain')
    assert plain['input']['mp2'] == {'frozen_core': 0, 'memory_mib': 512}
    assert plain['input']['mp2_gradient'] == {'max_iterations': 200, 'density': {'max_order': 1, 'write': []}}
    default = plain['thresholds']['mp2_response']
    assert abs(default / (8 * sys.float_info.epsilon**0.75) - 1) < 1e-14
    assert plain['input']['numerics']['thresholds']['mp2_response'] == default
    results = {k: v for k, v in plain['results'].items()}
    for section in ({'mp2_gradient': {}}, {'mp2_gradient': {'density': {}}}, {'mp2_gradient': {'max_iterations': 200}},
                    {'mp2_gradient': {'max_iterations': 2**63 - 1}}, {'mp2': {}, 'mp2_gradient': {'density': {'max_order': 1}}},
                    {'mp2_gradient': {'density': {'write': []}}}):
        out = run(h2 | section, 'plain')
        assert out['results'] == results and out['thresholds'] == plain['thresholds']

    def bad(value, *path, text=''):
        """The value at the place of `mp2_gradient`, which is the location of the error."""
        where = 'mp2_gradient' + ''.join(f'.{p}' for p in path)
        node = value
        for key in reversed(path):
            node = {key: node}
        return refuse(h2 | {'mp2_gradient': node}, 'invalid_input', where, text)
    for value in (None, [], 1, 'x', True):
        bad(value)
        bad(value, 'density')
    for value in (0, -1, 1.5, '200', None, True, 2**63):
        bad(value, 'max_iterations')
    for value in (0, 3, -1, 1.5, '2', None, True):
        bad(value, 'density', 'max_order')
    for value in (None, {}, 'relaxed_mo', 1):
        bad(value, 'density', 'write')
    bad(1, 'threshold')
    bad(1, 'density', 'files')

    def written(names, at, text, order=2):
        refuse(h2 | {'mp2_gradient': {'density': {'max_order': order, 'write': names}}}, 'invalid_input',
               f'mp2_gradient.density.write[{at}]', text)
    written(['relaxed'], 0, 'Unknown name')
    written(['relaxed_mo', 'Relaxed_mo'], 1, 'Unknown name')
    written(['relaxed_mo', 1], 1, '')
    written(['relaxed_mo', None], 1, '')
    written(['relaxed_mo', 'relaxed_ao', 'relaxed_mo', 'nothing'], 2, 'Repeated name')
    written(['two_particle_relaxed', 'two_particle_relaxed'], 1, 'Repeated name')
    for name in NAMES[4:]:
        written(['relaxed_mo', name], 1, 'needs max_order 2', order=1)
        refuse(h2 | {'mp2_gradient': {'density': {'write': [name]}}}, 'invalid_input',
               'mp2_gradient.density.write[0]', 'needs max_order 2')
    for key, values in (('frozen_core', (-1, 2, True, '0', 0.5)), ('memory_mib', (0, -1, 1.5, '1', 2**43, 2**63))):
        for value in values:
            refuse(h2 | {'mp2': {key: value}}, 'invalid_input', 'mp2.' + key)
    refuse(h2 | {'mp2': {'density': {}}}, 'invalid_input', 'mp2.density')
    for value in (0, -1, '0', '-1e-5', 'nan', '1e-400', '1e400', None, [], True):
        refuse(merged(h2, numerics={'thresholds': {'mp2_response': value}}), 'invalid_input',
               'numerics.thresholds.mp2_response')
    for name in ('mp2_gap', 'mp2_density', 'mp2_response_resolution', 'gradient_symmetry', 'cc_residual'):
        refuse(merged(h2, numerics={'thresholds': {name: 1}}), 'invalid_input', 'numerics.thresholds.' + name)
    for name in ('hf', 'mp2', 'RHF', None):
        refuse(h2 | {'method': {'name': name}}, 'invalid_input', 'method.name')
    refuse(h2 | {'method': {'name': 'rhf', 'correlation': 'mp2'}}, 'invalid_input', 'method.correlation')
    refuse(merged(h2, basis={'functions': 'both'}), 'invalid_input', 'basis.functions')
    refuse(molecule(H3, multiplicity=2), 'invalid_input', 'system.multiplicity')
    for section in ('ci', 'cc', 'optimization', 'frequencies'):
        refuse(h2 | {section: {}}, 'invalid_input', section)
    for scalar in ('binary16', 'complex_binary64'):
        refuse(molecule(H2, scalar=scalar), 'invalid_input', 'numerics.scalar_type')
    for scalar, built in WIDE.items():
        if not built:
            refuse(molecule(H2, scalar=scalar), 'unsupported', 'numerics.scalar_type')


def foreign_keys(h2):
    """Every other program: unknown keys, with the message for any other unknown key."""
    for other in ('system', 'integrals', 'symmetry', 'scf', 'scf-gradient', 'optimize', 'frequencies', 'mp2', 'ci',
                  'cc', 'fcidump'):
        program = PROGRAM.with_name('mahoqc-' + other)
        doc = {k: v for k, v in h2.items() if other != 'symmetry' or k != 'method'}
        if other == 'ci':
            doc['ci'] = {'method': 'fci'}
        if other != 'fcidump':
            foreign = refuse(doc | {'mp2_gradients': {}}, 'invalid_input', 'mp2_gradients', program=program)
            own = refuse(doc | {'mp2_gradient': {}}, 'invalid_input', 'mp2_gradient', program=program)
            assert own == foreign.replace('mp2_gradients', 'mp2_gradient')
            doc = merged(doc, numerics={'thresholds': {'mp2_responses': 1}})
            messages = []
            for name in ('mp2_responses', 'mp2_response'):
                doc['numerics']['thresholds'] = {name: 1}
                location = 'numerics.thresholds' + ('' if other in ('system', 'integrals') else '.' + name)
                error = json.loads(call(doc, 'refused', program).stdout)['error']
                assert error['kind'] == 'invalid_input' and error['location'] in (location, 'numerics.thresholds.' + name)
                messages.append(error['message'].replace(name, '*'))
            assert messages[0] == messages[1]


# ---- output --------------------------------------------------------------------------------------


def same_parts(doc, out, folder):
    """The members that mahoqc-mp2 and mahoqc-scf-gradient print, and their thresholds."""
    own = {k: v for k, v in doc.items() if k != 'mp2_gradient'}
    own['numerics'] = dict(own['numerics'])
    own['numerics']['thresholds'] = {k: v for k, v in own['numerics'].get('thresholds', {}).items() if k != 'mp2_response'}
    mp2 = run(own, folder, PROGRAM.with_name('mahoqc-mp2'))
    r = out['results']
    assert list(r) == [k for k in SCF if k in mp2['results']] + ADDED
    assert mp2['results'] == {k: r[k] for k in r if k not in ADDED[1:]}
    plain = {k: v for k, v in own.items() if k != 'mp2'}
    gradient = run(plain, folder, PROGRAM.with_name('mahoqc-scf-gradient'))
    for key in SCF:
        assert gradient['results'].get(key) == r.get(key), key
    terms = r['gradient_terms']['hartree_fock']
    assert {k: v for k, v in terms.items() if k != 'total'} == gradient['results']['gradient_terms']
    assert terms['total'] == gradient['results']['gradient'] and r['geometry'] == gradient['results']['geometry']
    names = list(out['thresholds'])
    first = [k for k in mp2['thresholds']]
    assert names == first + ['gradient_symmetry', 'mp2_response', 'mp2_response_resolution', 'mp2_density']
    assert first[-9:] == MP2_THRESHOLDS
    assert mp2['thresholds'] == {k: out['thresholds'][k] for k in first}
    # Every warning of the two programs, each once and none twice; then the stability of each run.
    warnings = out['warnings']
    assert len(set(warnings)) == len(warnings)
    assert set(mp2['warnings']) <= set(warnings)
    assert [w for w in warnings if w.startswith('stability')] == [
        f"stability of the {doc['method']['name'].upper()} solution was not tested"]


def shape_of_records(out):
    """Orders and nulls that the harness does not fix."""
    m = out['results']['mp2_gradient']
    assert list(m) == ['energy_correction', 'corrected_energy', 'condition_residual', 'response', 'density', 'memory']
    assert list(m['response']) == ['unknowns', 'iterations', 'residual_checks', 'residual', 'max_multiplier',
                                   'negative_curvature_observed', 'near_singular_observed', 'stability']
    assert list(m['density']) == ['max_order', 'frame', 'natural_occupations', 'species_defect', 'order_two', 'checks',
                                  'side_cars']
    assert list(m['density']['frame']) == ['alpha', 'beta', 'orbitals']
    for lists in m['density']['natural_occupations'].values():
        assert list(lists) == ['spin_summed'] + ([] if out['input']['method']['name'] == 'rhf' else ['alpha', 'beta'])
    for record in m['density']['checks']:
        assert list(record) == ['check', 'matrix', 'spin', 'removed_spin', 'part', 'value', 'limit']
    terms = out['results']['gradient_terms']
    assert list(terms) == ['hartree_fock', 'correlation']
    assert list(terms['hartree_fock']) == ['nuclear_repulsion', 'one_electron', 'two_electron', 'overlap', 'truncation',
                                           'total']
    assert list(terms['correlation']) == ['one_electron', 'two_electron_separable', 'two_electron_nonseparable',
                                          'overlap', 'truncation']


def least_elements(k, shells, spins, padded):
    """The least sizes of the four phases without symmetry and with no mode dropped, from the formulas of
    docs/design/mp2.md and mp2-gradients.md. `spins`: occupied, active and virtual orbitals of each set."""
    x = [o * v for _, o, v in spins]
    pairs = [(s, t) for s in range(len(spins)) for t in range(s, len(spins))]
    same = [s == t and len(spins) == 2 for s, t in pairs]
    # One first hole, then every second one with all particles.
    energy = max(k * k * (k + o) + o * u * (k + v) for (s, t), equal in zip(pairs, same)
                 for u, (_, o, v) in [(spins[s][2], spins[t])] if not equal or min(o, v) > 1)
    kept = [occupied * v if padded else o * v for occupied, o, v in spins]
    t = sum(kept[s] * kept[u] for s, u in pairs)
    densities = t + max(max(k**3 + v * k * k, v * k * k + max(v * (w * k + p * k + p * w) for _, p, w in spins))
                        for _, _, v in spins)
    contraction, first = 0, 0
    for m, size in enumerate(shells):
        first += size
        one = size * max(max(p, w) * y for _, p, w in spins for y in x)
        contraction = max(contraction, size * first * sum(x) + max(one, size * max(shells[:m + 1]) * first**2))
    triangles = [comb(k, 2), k * k, comb(k, 2)]
    packed = sum(n * (n + 1) // 2 for n in triangles)
    return [energy, densities, t + contraction, packed + max(t, 2 * k**3)]


def output():
    """Members, records and the parts of the other two programs, for three references."""
    cases = {'rhf': molecule(WATER, core=1), 'uhf': molecule(NH2, 'uhf', 2, core=1), 'rohf': molecule(NH2, 'rohf', 2, core=1)}
    name, doc = PART, cases[PART]
    for enabled in (True, False):
        doc['symmetry'] = {'enabled': enabled}
        first = None
        for order in (1, 2):
            out = run(doc | {'mp2_gradient': {'density': {'max_order': order}}}, name)
            same_parts(doc | {'mp2_gradient': {}}, out, name)
            shape_of_records(out)
            m = out['results']['mp2_gradient']
            if not enabled:  # with symmetry the energy needs less, block by block
                counts = {'rhf': [(5, 4, 2)], 'uhf': [(5, 4, 2), (4, 3, 3)], 'rohf': [(5, 4, 2), (4, 3, 3)]}[name]
                least = least_elements(7, [1, 1, 3, 1, 1], counts, padded=name == 'rohf' and order == 2)
                assert [p['minimum_bytes'] for p in m['memory']['phases'].values()] == [
                    8 * n for n in least[:3 + (order == 2)] + [0] * (order == 1)]
            assert m['response']['iterations'] > 1 and m['response']['unknowns'] == {'rhf': 10, 'uhf': 22, 'rohf': 14}[name]
            assert [p['minimum_bytes'] > 0 for p in m['memory']['phases'].values()] == [True] * 3 + [order == 2]
            if first:  # order two adds records and a phase, and changes nothing else
                both = [json.loads(json.dumps(x['results'])) for x in (first, out)]
                assert both[1]['mp2_gradient']['density']['checks'][:len(first_checks)] == first_checks
                for x in both:
                    del x['mp2_gradient']['memory']
                    for key in ('max_order', 'order_two', 'checks'):
                        del x['mp2_gradient']['density'][key]
                assert both[0] == both[1]
            first, first_checks = out, m['density']['checks']


def special():
    """No unknowns, everything frozen, one nucleus, one electron, a dropped mode, a point group with pairs."""
    def zero(node):
        return all(float(x) == 0 for x in (node['values'] if 'values' in node else [node['value']]))
    for order in (1, 2):
        # One function: no virtual orbital, and nothing is calculated after the SCF.
        out = run(molecule([('He', [0, 0, 0])], order=order), 'he')
        m = out['results']['mp2_gradient']
        assert m['response'] == {'unknowns': 0, 'iterations': 0, 'residual_checks': 0, 'residual': m['response']['residual'],
                                 'max_multiplier': m['response']['max_multiplier'], 'negative_curvature_observed': False,
                                 'near_singular_observed': False, 'stability': 'not_tested'}
        assert number(m['response']['residual']) == number(m['response']['max_multiplier']) == 0
        assert m['corrected_energy'] == out['results']['mp2']['total'] == out['results']['energy']['total']
        assert all(zero(t) for t in out['results']['gradient_terms']['correlation'].values())
        phases = m['memory']['phases']
        assert all(number(phases[p]['minimum_bytes']) == 0 for p in ('energy', 'densities', 'contraction'))
        assert (phases['order_two']['minimum_bytes'] > 0) == (order == 2)
        occupations = m['density']['natural_occupations']['relaxed']['spin_summed']['values']
        assert len(occupations) == 1 and abs(occupations[0] - 2) < 1e-14
        # All electrons frozen: no correlation, but unknowns.
        out = run(molecule(HEH, charge=1, core=1, order=order), 'frozen')
        m = out['results']['mp2_gradient']
        assert m['response']['unknowns'] == 1 and number(out['results']['mp2']['correlation']) == 0
        assert out['results']['gradient'] == out['results']['gradient_terms']['hartree_fock']['total']
        occupations = m['density']['natural_occupations']['relaxed']['spin_summed']['values']
        assert len(occupations) == 2 and abs(occupations[0] - 2) + abs(occupations[1]) < 1e-14
    # An atom has no force; one electron with UHF and ROHF has a spin without orbitals.
    out = run(molecule([('Be', [0, 0, 0])], basis='6-31g', order=2), 'atom')
    assert out['results']['geometry']['atoms'][0]['element'] == 'Be' and out['results']['gradient']['shape'] == [3, 1]
    assert number(out['results']['mp2']['correlation']) < 0
    for method in ('uhf', 'rohf'):
        out = run(molecule(H, method, 2, basis='6-31g', order=2), 'atom')
        assert out['results']['mp2_gradient']['response']['unknowns'] == 1
        blocks = {(c['spin'], c['removed_spin']) for c in out['results']['mp2_gradient']['density']['checks']
                  if c['check'] == 'partial_trace'}
        assert blocks == set(product(('alpha', 'beta'), repeat=2))
    # A dropped mode: the truncation term, and the warnings of the total.
    shells = [{'atom': i, 'angular_momentum': 0, 'exponents': [x], 'coefficients': [1]}
              for i, x in ((0, 1.3), (0, 0.4), (0, 0.4001), (1, 0.9), (1, 0.3))]
    doc = merged(molecule(HEH, charge=1, basis={'shells': shells}, order=2),
                 numerics={'thresholds': {'overlap_eigenvalue': '1e-6'}}, symmetry={'enabled': False})
    out = run(doc, 'dropped')
    same_parts(doc | {'mp2_gradient': {}}, out, 'dropped')
    frame = out['results']['mp2_gradient']['density']['frame']
    assert out['results']['orthogonalization']['dropped_count'] == 1 and frame['orbitals'] == 4
    assert not zero(out['results']['gradient_terms']['correlation']['truncation'])
    assert sum('retained-space complement' in w for w in out['warnings']) == 1
    # Pairs of equal species in an axial group, a group with a triplet, and a requested subgroup.
    for atoms, controls in ((BEH, {}), (BEH, {'subgroup': 'C2v'}), ([('Ne', [0, 0, 0])], {})):
        doc = molecule(atoms, 'uhf' if atoms is BEH else 'rhf', 2 if atoms is BEH else 1, order=2, symmetry=controls)
        out = run(doc, 'group')
        same_parts(doc | {'mp2_gradient': {}}, out, 'group')
        assert out['results']['symmetry']['enabled'] is True


def types():
    """The four scalar types, any accepted memory limit; `loose`: more than one thread, and a loose input."""
    if PART == 'loose':
        return loose_input()
    for scalar in SELECTED:
        for method in [METHOD] if METHOD else ['rhf', 'uhf', 'rohf']:
            basis = 'sto-3g' if scalar == 'mpfr' and method != 'rhf' else '6-31g'  # for the time with sanitizers
            doc = molecule(HEH if method == 'rhf' else H3, method, 1 if method == 'rhf' else 2, scalar,
                           charge=int(method == 'rhf'), basis=basis, order=2, write=NAMES)
            folder = Path(f'{scalar}-{method}')
            out = run(doc, folder)
            same_parts(doc | {'mp2_gradient': {}}, out, f'other-{scalar}-{method}')
            shape_of_records(out)
            kind = str if scalar in WIDE else float
            for node in (out['results']['mp2_gradient']['corrected_energy']['value'], out['results']['gradient']['values'][2],
                         out['thresholds']['mp2_density'][0]['limit']['value'], out['thresholds']['mp2_response']):
                assert type(node) is kind
            before = contents(folder)
            for change in ({'mp2': {'memory_mib': 1}}, {'mp2': {'memory_mib': 4096}}):
                other = run(doc | change, folder)
                assert contents(folder) == before
                results = [json.loads(json.dumps(x['results'])) for x in (out, other)]
                for r in results:
                    del r['mp2_gradient']['memory'], r['mp2']['blocks']['batch_width'], r['mp2']['blocks']['peak_payload_bytes']
                assert results[0] == results[1] and other['thresholds'] == out['thresholds']


def loose_input():
    doc = molecule(WATER)
    assert run(merged(doc, numerics={'threads': 2}), 'threads')['provenance']['threads'] == {'linear_algebra': 2}
    # A request above a default does not loosen a test.
    default = run(doc, 'loose')
    loose = {'mp2_response': '1e-2'}
    out = run(merged(doc, numerics={'thresholds': loose}), 'loose')
    assert out['results'] == default['results'] and out['thresholds'] == default['thresholds']
    assert out['input']['numerics']['thresholds']['mp2_response'] == '1e-2'
    tight = run(merged(doc, numerics={'thresholds': {'mp2_response': '1e-13'}}), 'loose')
    assert tight['thresholds']['mp2_response'] == 1e-13
    steps = [x['results']['mp2_gradient']['response'] for x in (default, tight)]
    assert steps[1]['iterations'] >= steps[0]['iterations'] > 1 and number(steps[1]['residual']) <= 1e-13
    scf = {'energy_change': '0.1', 'orbital_gradient': '0.1'}
    refuse(merged(doc, numerics={'thresholds': scf}), 'numerical_failure', None, 'achieved')
    # The iteration of H2 ends at its symmetry, far below any request.
    out = run(merged(molecule(H2), numerics={'thresholds': scf}), 'loose')
    assert out['thresholds']['mp2_orbital_gradient'] < 1e-10 and out['thresholds']['orbital_gradient'] == 0.1


# ---- files ---------------------------------------------------------------------------------------


def fixed(values, bits):
    """Integers in units of 2^-bits."""
    return [round(x * 2**bits) for x in values]


class Matrices:
    """Files of one run with the integrals of mahoqc-integrals. Numbers are integers in units of
    2^-bits, far finer than the scalar type; a product is brought back to the unit at once."""

    def __init__(self, doc, folder, program=PROGRAM):
        self.folder = Path(folder)
        self.out = run(doc, folder, program)
        r = self.out['results']
        self.scalar = self.out['provenance']['scalar_type']
        self.bits = self.scalar['precision_bits'] + 80
        self.k, self.n = (r['orthogonalization'][key] for key in ('ao_count', 'retained_count'))
        self.electrons = [r['electron_counts'][s] for s in ('n_alpha', 'n_beta')]
        density = r['mp2_gradient']['density']
        self.cars = density['side_cars']
        orbitals = r['orbitals']
        self.c = []
        for spin in ('alpha', 'beta'):
            name = density['frame'][spin]
            desc = orbitals[name.removeprefix('coefficients_')]['coefficients']
            assert desc['file'].startswith(f'run.{name}.')
            self.c.append(self.matrix(desc, 'dimensionless', self.n))
        numerics = {'scalar_type': self.scalar['name']}
        inputs = {'schema': doc['schema'], 'numerics': numerics, 'output': {'prefix': 'ints', 'inline_limit': 0},
                  'system': doc['system'] | {'geometry': r['geometry']},
                  'basis': self.out['input']['basis']}
        ints = run(inputs, self.folder, PROGRAM.with_name('mahoqc-integrals'))
        self.sets = ints['results'][self.out['input']['basis']['functions']]

    def matrix(self, desc, unit, columns=None):
        columns = columns or self.k
        at = full_array(desc, self.folder, [self.k, columns], self.scalar, unit)
        return [fixed((at(m, p) for p in range(columns)), self.bits) for m in range(self.k)]

    def packed(self, name, order):
        desc = self.cars[name]
        assert desc['file'].startswith(f'run.{QUANTITIES[name]}.')
        return Density(desc, self.folder, self.n, order, self.scalar)

    def times(self, a, b):
        columns = list(zip(*b))
        return [[sum(x * y for x, y in zip(row, column)) >> self.bits for column in columns] for row in a]

    def over_functions(self, density):
        """C gamma C^T for each spin and its scale |C| |gamma| |C|^T."""
        result = []
        for s in (0, 1):
            gamma = [fixed((density.element((p + s * self.n,), (q + s * self.n,)) for q in range(self.n)), self.bits)
                     for p in range(self.n)]
            size = [[abs(x) for x in row] for row in gamma]
            c, a = self.c[s], [[abs(x) for x in row] for row in self.c[s]]
            result.append((self.times(self.times(c, gamma), list(zip(*c))), self.times(self.times(a, size), list(zip(*a)))))
        return result

    def orbital_integrals(self, first, second):
        """h of the first orbitals, and (pr|qs) with p, r of the first and q, s of the second set."""
        k, n, bits = self.k, self.n, self.bits
        kinetic, attraction = (self.matrix(self.sets[key], 'hartree') for key in ('kinetic_energy', 'nuclear_attraction'))
        h = [[x + y for x, y in zip(*rows)] for rows in zip(kinetic, attraction)]
        h = self.times(self.times(list(zip(*first)), h), first)
        at = full_array(self.sets['electron_repulsion'], self.folder, [k] * 4, self.scalar, 'hartree')
        pairs = [(m, v) for m in range(k) for v in range(k)]
        table = [fixed((at(m, v, x, y) for x, y in pairs), bits) for m, v in pairs]
        for c in (second, first):  # both indices of the ket, then the bra
            weights = [[c[x][p] * c[y][r] >> bits for p in range(n) for r in range(n)] for x, y in pairs]
            table = [list(column) for column in zip(*self.times(table, weights))]
        # Now rows (p r) of the first and columns (q s) of the second set.
        return h, table

    def energy(self, one, two):
        """MPG-EQ-014 from the elements of the files."""
        n, total = self.n, 0
        for s in (0, 1):
            h, _ = self.integrals(s, s)
            total += sum(h[p][q] * self.whole(one.element((p + s * n,), (q + s * n,))) for p in range(n) for q in range(n))
        for s, t in product((0, 1), repeat=2):
            _, g = self.integrals(s, t)
            for p, q, r, x in product(range(n), repeat=4):
                value = two.element((p + s * n, q + t * n), (r + s * n, x + t * n))
                if value:
                    total += g[p * n + r][q * n + x] * self.whole(value) // 2
        nuclear = exactly(self.out['results']['energy']['nuclear_repulsion'])
        return nuclear + Fraction(total, 2**(2 * self.bits))

    def whole(self, x):
        return round(x * 2**self.bits)

    def integrals(self, s, t):
        if not hasattr(self, 'cache'):
            self.cache = {}
        key = (s, t) if self.c[0] != self.c[1] else (0, 0)
        if key not in self.cache:
            self.cache[key] = self.orbital_integrals(self.c[s], self.c[t])
        return self.cache[key]


def limit_of(out, check, matrix):
    found = [c for c in out['results']['mp2_gradient']['density']['checks'] if (c['check'], c['matrix']) == (check, matrix)]
    assert len(found) == 1
    return exactly(found[0]['limit'])


def check_files(m):
    """Everything that the files of one run must fulfil with each other and with the output."""
    r, n, eps = m.out['results'], m.n, Fraction(2)**(1 - m.scalar['precision_bits'])
    record = r['mp2_gradient']
    assert list(m.cars) == NAMES
    for name in ('unrelaxed_mo', 'relaxed_mo', 'two_particle_unrelaxed', 'two_particle_relaxed'):
        order = 1 if name.endswith('_mo') else 2
        length = sum(t * (t + 1) // 2 for t in (comb(n, j) * comb(n, order - j) for j in range(order + 1)))
        assert m.cars[name]['shape'] == [length] and m.cars[name]['packing'] == {'order': order, 'orbitals': n}
    one = {kind: m.packed(f'{kind}_mo', 1) for kind in ('unrelaxed', 'relaxed')}
    two = {kind: m.packed(f'two_particle_{kind}', 2) for kind in one}
    targets = {'unrelaxed': exactly(r['mp2']['total']), 'relaxed': exactly(record['corrected_energy'])}
    for kind in one:
        limit = limit_of(m.out, 'energy_two', kind)
        value = m.energy(one[kind], two[kind])
        assert abs(value - targets[kind]) <= limit, (kind, float(value - targets[kind]), float(limit))
        assert abs(value - exactly(record['density']['order_two'][kind]['energy'])) <= limit
        # The traces are counts of electrons, whatever the block holds.
        for spin, block in ((1, 0), (0, 1)):
            assert abs(one[kind].trace(block) - m.electrons[spin]) <= 256 * n * eps
        # The squares of the occupations are those of the elements.
        lists = record['density']['natural_occupations'][kind]
        spins = [('spin_summed', 0, 2)] if len(lists) == 1 else [('alpha', 0, 1), ('beta', 1, 1)]
        for key, spin, factor in spins:
            square = sum((factor * one[kind].element((p + spin * n,), (q + spin * n,)))**2
                         for p, q in product(range(n), repeat=2))
            values = [exactly(x) for x in lists[key]['values']]
            assert abs(sum(x * x for x in values) - square) <= 256 * n * eps * factor * m.electrons[0], (kind, key)
        whole = 2 * sum(two[kind].trace(block) for block in range(3))
        assert abs(whole - exactly(record['density']['order_two'][kind]['whole_trace'])) <= 256 * n * n * eps * (1 + whole)
    # gamma over functions: the total and, for UHF and ROHF, each spin.
    parts = m.over_functions(one['relaxed'])
    ao = m.cars['relaxed_ao']
    assert list(ao) == ['total'] + ([] if m.out['input']['method']['name'] == 'rhf' else ['alpha', 'beta'])
    for key, desc in ao.items():
        assert desc['file'].startswith(f'run.density_mp2_relaxed_{key}.')
        found = m.matrix(desc, 'dimensionless')
        spins = (0, 1) if key == 'total' else (('alpha', 'beta').index(key),)
        for i, j in product(range(m.k), repeat=2):
            value, size = (sum(parts[s][x][i][j] for s in spins) for x in (0, 1))
            assert abs(found[i][j] - value) <= 64 * m.k * eps * size + 16, (key, i, j, m.out['input']['numerics'])
    if len(ao) == 3:  # the total is the sum of the two files, rounded once
        total, alpha, beta = (m.matrix(ao[key], 'dimensionless') for key in ('total', 'alpha', 'beta'))
        assert all(abs(total[i][j] - alpha[i][j] - beta[i][j]) <= eps * abs(total[i][j]) + 1
                   for i, j in product(range(m.k), repeat=2))
    omega = m.matrix(m.cars['energy_weighted_ao'], 'hartree')
    assert omega == [list(row) for row in zip(*omega)]
    for desc in side_files(m.out['results']):
        assert sha256((m.folder / desc['file']).read_bytes()).hexdigest() == desc['sha256']
    return one, two, targets


def files():
    """Energies, traces and densities from the files alone, in every type."""
    for scalar in SELECTED:
        for method in ('rhf', 'uhf', 'rohf'):
            atoms, spin = (BEH, 2) if method != 'rhf' else ([('Li', [0, 0, 0]), ('H', [0, 0, 3.0])], 1)
            doc = molecule(atoms, method, spin, scalar, core=1, order=2, write=NAMES)
            if scalar == 'mpfr':  # s functions alone, for the time with sanitizers
                doc = (molecule(HEH, scalar=scalar, charge=1, basis='6-31g', order=2, write=NAMES) if method == 'rhf' else
                       molecule(H3, method, 2, scalar, core=1, order=2, write=NAMES))
            m = Matrices(doc, f'files-{scalar}-{method}')
            one, two, targets = check_files(m)
            if scalar != 'binary64':
                continue
            if method == 'rohf':
                # The frozen orbital of a spin is a mixture of the common ones: no column has the one that a
                # frozen orbital has in the unrelaxed matrix.
                assert m.out['results']['mp2']['alpha']['frozen'] == [0]
                assert all(abs(one['unrelaxed'].element((p,), (p,)) - 1) > 1e-9 for p in range(m.electrons[0]))
            # The reader sees a wrong frame: two columns of C exchanged.
            for coefficients in m.c:
                for row in coefficients:
                    row[1], row[-1] = row[-1], row[1]
            del m.cache
            assert abs(m.energy(one['relaxed'], two['relaxed']) - targets['relaxed']) > 1e-3


def names():
    """Each name alone gives its file, equal to that of a run with all; nothing else is written."""
    for method, atoms, spin in (('rhf', HEH, 1), ('rohf', H3, 2)):
        doc = molecule(atoms, method, spin, charge=2 - spin, basis='6-31g', order=2)
        whole = run(doc | {'mp2_gradient': {'density': {'max_order': 2, 'write': NAMES[::-1]}}}, f'all-{method}')
        every = contents(f'all-{method}')
        cars = whole['results']['mp2_gradient']['density']['side_cars']
        assert list(cars) == NAMES
        listed = [d['file'] for d in side_files(whole['results'])]
        assert sorted(listed) == sorted(every) and len(set(listed)) == len(listed)
        plain = run(doc, f'none-{method}')
        assert plain['results']['mp2_gradient']['density']['side_cars'] == {}
        base = contents(f'none-{method}')
        assert not any('mp2' in name for name in base)
        for name in NAMES:
            order = 2 if name in NAMES[4:] else 1
            one = run(doc | {'mp2_gradient': {'density': {'max_order': order, 'write': [name]}}}, f'{name}-{method}')
            assert one['results']['mp2_gradient']['density']['side_cars'] == {name: cars[name]}
            found = contents(f'{name}-{method}')
            assert found == base | {d['file']: every[d['file']] for d in side_files(cars[name])}
            quantity = [d['file'] for d in side_files(cars[name])]
            assert quantity == ([f'run.{QUANTITIES[name]}.bin'] if name in QUANTITIES else
                                [f'run.density_mp2_relaxed_{k}.bin' for k in cars[name]])
        # The whole energy-weighted matrix is that of the library, bit for bit.
        run(doc | {'mp2_gradient': {'density': {'write': ['energy_weighted_ao']}}}, f'omega-{method}', FAULTY,
            {'MAHOQC_TEST_OMEGA': 'omega'})
        assert Path(f'omega-{method}/omega').read_bytes() == every[cars['energy_weighted_ao']['file']]
    # Inline limits do not apply to these files.
    doc['output'] = {'prefix': 'run', 'inline_limit': 10**6}
    out = run(doc | {'mp2_gradient': {'density': {'write': ['relaxed_mo']}}}, 'inline')
    assert 'file' in out['results']['mp2_gradient']['density']['side_cars']['relaxed_mo']


# ---- publication ---------------------------------------------------------------------------------


def publication():
    """Failures at every file and every rename; docs/design/rdm.md, "Publication"."""
    source = run(molecule(H3, 'rohf', 2, basis='6-31g'), 'source', PROGRAM.with_name('mahoqc-scf'))
    Path('source/start.json').write_text(json.dumps(source))
    doc = molecule(H3, 'rohf', 2, basis='6-31g', order=2, write=NAMES)
    doc['method']['guess'] = {'kind': 'restart', 'file': '../source/start.json'}
    clean = run(doc, 'clean', FAULTY)
    good = contents('clean')
    cars = clean['results']['mp2_gradient']['density']['side_cars']
    order = [d['file'] for name in NAMES for d in side_files(cars[name])]
    staged = [d['file'] for name in NAMES[4:] + NAMES[:4] for d in side_files(cars[name])]
    assert len(order) == 8 and set(order) < set(good) and any('guess' in name for name in good)

    def failing(folder, env, kind='io_failure', location='output.directory'):
        """A run over files of an earlier one. Returns the message and the names that changed."""
        folder = Path(folder)
        folder.mkdir()
        for name in good:
            (folder / name).write_bytes(b'earlier')
        process = call(doc, folder, FAULTY, env)
        out = json.loads(process.stdout)
        assert process.returncode == 1 and 'results' not in out, (env, out.get('error'))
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
    # A check that fails: before any file, after the first one of order two, and between the two of
    # them the failure of that file comes first.
    for i, (defect, text) in enumerate((('trace:unrelaxed', 'trace, unrelaxed'), ('occupations:relaxed', 'occupations, relaxed'),
                                        ('energy_two:unrelaxed', 'energy_two, unrelaxed'),
                                        ('partial_trace:relaxed', 'partial_trace, relaxed'))):
        message, changed = failing(f'defect{i}', {'MAHOQC_TEST_DEFECT': defect}, 'numerical_failure', None)
        assert 'MP2 density check ' + text in message and not changed, message
    both = {'MAHOQC_TEST_DEFECT': 'partial_trace:relaxed', 'MAHOQC_TEST_FAULT': 'write:1'}
    message, changed = failing('first', both)
    assert staged[0] in message and not changed
    message, changed = failing('second', both | {'MAHOQC_TEST_FAULT': 'write:2'}, 'numerical_failure', None)
    assert not changed
    # The installed program: a final name that is a directory, and a directory without permission.
    place = Path('taken')
    place.mkdir()
    (place / order[6]).mkdir()
    process = call(doc, place)
    error = json.loads(process.stdout)['error']
    assert process.returncode == 1 and (error['kind'], error['location']) == ('io_failure', 'output.directory')
    assert {p.name for p in place.iterdir()} == set(order[:7])
    if os.geteuid():
        place = Path('closed')
        place.mkdir()
        (place / order[0]).write_bytes(b'earlier')
        place.chmod(0o555)
        try:
            refuse(doc, 'io_failure', 'output.directory', folder=place)
        finally:
            place.chmod(0o755)


# ---- echo and replay -----------------------------------------------------------------------------


def replay():
    """The echoed input with its archived guess gives the same results and files."""
    for scalar in SELECTED:
        for method, atoms, spin in (('rhf', HEH, 1), ('uhf', H3, 2), ('rohf', H3, 2)):
            if (scalar == 'mpfr' and method == 'uhf' and not METHOD) or (METHOD and method != METHOD):
                continue
            source, archive = Path(f'source-{scalar}-{method}'), Path(f'archive-{scalar}-{method}')
            basis = 'sto-3g' if scalar == 'mpfr' else '6-31g'  # for the time with sanitizers
            doc = molecule(atoms, method, spin, scalar, charge=2 - spin, basis=basis)
            start = run(doc, source, PROGRAM.with_name('mahoqc-scf-gradient' if method == 'uhf' else 'mahoqc-scf'))
            (source / 'start.json').write_text(json.dumps(start))
            doc['method']['guess'] = {'kind': 'restart', 'file': f'../{source}/start.json'}
            if method != 'rhf':  # with rhf every default is left out
                doc |= {'mp2': {'frozen_core': 1}, 'mp2_gradient': {'density': {'max_order': 2, 'write': NAMES}}}
                doc['numerics']['thresholds'] = {'mp2_response': '0.90e-6' if scalar == 'binary32' else '1.250e-12'}
            out = run(doc, archive)
            echo = out['input']
            assert echo['numerics']['thresholds']['mp2_response'] == (
                doc['numerics']['thresholds']['mp2_response'] if method != 'rhf' else out['thresholds']['mp2_response'])
            assert set(echo['method']['guess']) == {'kind', 'record'}
            before = contents(archive)
            for file in source.iterdir():
                file.unlink()
            text = json.dumps(echo)
            clean = {k: v for k, v in os.environ.items() if not k.startswith(('MPFRXX_', 'MPCXX_', 'GMPXX_', 'LC_ALL'))}
            again = [run(text, archive)]
            if MODE == 'hostile':
                process = subprocess.run([PROGRAM, '-'], cwd=archive, input=text, text=True, capture_output=True, env=clean)
                again.append(json.loads(process.stdout))
            for other in again:
                for key in ('input', 'thresholds', 'results', 'warnings'):
                    assert other[key] == out[key], key
                assert contents(archive) == before
            # No restart source for any program that takes one.
            (archive / 'own.json').write_text(json.dumps(out))
            doc = molecule(atoms, method, spin, scalar, charge=2 - spin, basis=basis)
            doc['method']['guess'] = {'kind': 'restart', 'file': f'../{archive}/own.json'}
            for program in ('mahoqc-mp2-gradient', 'mahoqc-scf', 'mahoqc-scf-gradient', 'mahoqc-mp2'):
                refuse(doc, 'invalid_input', 'method.guess.file', 'Restart source', PROGRAM.with_name(program))
    if PART:
        return
    mp2 = run(molecule(H2), 'mp2', PROGRAM.with_name('mahoqc-mp2'))
    Path('mp2/own.json').write_text(json.dumps(mp2))
    doc = molecule(H2)
    doc['method']['guess'] = {'kind': 'restart', 'file': '../mp2/own.json'}
    refuse(doc, 'invalid_input', 'method.guess.file', 'mahoqc-scf or mahoqc-scf-gradient')


# ---- order of errors -----------------------------------------------------------------------------


def errors():
    """Two faults at once, of neighbouring steps of the table: the first one is reported."""
    if PART:
        return {'planted': planted_errors, 'range': out_of_range_errors}[PART]()
    water = molecule(WATER)
    bad_basis = {'basis': {'name': 'sto-4g'}}
    core, gradient = {'mp2': {'frozen_core': 6}}, {'mp2_gradient': {'max_iterations': 0}}
    threshold = {'thresholds': {'mp2_response': -1}}
    # Steps 1 to 5: before the SCF.
    refuse(water | {'mp2_gradient': 1} | core, 'invalid_input', 'mp2_gradient')
    refuse(water | {'mp2': 1} | gradient, 'invalid_input', 'mp2')
    refuse(water | bad_basis | core, 'invalid_input', 'basis.name')
    refuse(merged(water | {'mp2': {'core': 1}}, numerics={'thresholds': {'energy_change': 0}}), 'invalid_input',
           'numerics.thresholds.energy_change')
    refuse(water | {'mp2': {'frozen_core': 6, 'memory_mib': 0}}, 'invalid_input', 'mp2.frozen_core')
    refuse(water | {'mp2': {'frozen_core': 6, 'memory': 0}}, 'invalid_input', 'mp2.memory')
    refuse(water | {'mp2': {'memory_mib': 0}} | gradient, 'invalid_input', 'mp2.memory_mib')
    refuse(water | {'mp2_gradient': {'max_iterations': 0, 'steps': 1}}, 'invalid_input', 'mp2_gradient.steps')
    refuse(water | {'mp2_gradient': {'max_iterations': 0, 'density': 1}}, 'invalid_input', 'mp2_gradient.max_iterations')
    inner = {'max_order': 3, 'write': ['x'], 'files': 1}
    refuse(water | {'mp2_gradient': {'density': inner}}, 'invalid_input', 'mp2_gradient.density.files')
    del inner['files']
    refuse(water | {'mp2_gradient': {'density': inner}}, 'invalid_input', 'mp2_gradient.density.max_order')
    refuse(merged(water | {'mp2_gradient': {'density': {'write': ['x']}}}, numerics=threshold), 'invalid_input',
           'mp2_gradient.density.write[0]')
    missing = {'method': {'name': 'rhf', 'guess': {'kind': 'restart', 'file': 'missing.json'}}}
    refuse(merged(water | missing, numerics=threshold), 'invalid_input', 'numerics.thresholds.mp2_response')
    refuse(water | {'method': {'name': 'rhf', 'guess': {'kind': 'other'}}} | core, 'invalid_input', 'method.guess.kind')
    # 5 before 6, 6 before 7: a cut between equal levels of two atoms, where order two needs more than 1 MiB.
    far = many_functions(30.0, 'rhf', 1, core=1, order=2)
    far['mp2']['memory_mib'] = 1
    refuse(far | missing, 'io_failure', 'method.guess.file')
    refuse(far | {'method': {'name': 'rhf', 'max_iterations': 2}}, 'not_converged', None)
    refuse(far, 'invalid_input', 'mp2.frozen_core', 'frozen boundary 1')


def planted(doc, defect, kind, text, location=None, **more):
    return refuse(doc, kind, location, text, FAULTY, {'MAHOQC_TEST_DEFECT': defect} | more)


def out_of_range_errors():
    """Steps 8 and 12, with numbers that are not finite: 7 before 8, the energy before the densities, 8 before 9;
    11 before 12 and 12 before 13."""
    large = many_functions(3.0, 'rhf', 1, core=1, order=2)
    large['mp2']['memory_mib'] = 1
    nh2 = molecule(NH2, 'rohf', 2, core=1, order=2, write=NAMES)

    def out_of_range(doc, steps, text, defect='', location=None, kind='numerical_failure'):
        planted(doc, defect, kind, text, location, MAHOQC_TEST_RANGE=steps)
    out_of_range(large, 'energy', 'MP2 order-two phase needs at least', location='mp2.memory_mib', kind='invalid_input')
    out_of_range(nh2, 'energy,densities', 'MP2 contraction range failure')
    out_of_range(nh2, 'densities', 'MP2 densities: nonfinite', 'species:unrelaxed')
    planted(nh2, 'species:unrelaxed', 'numerical_failure', 'MP2 density check species, unrelaxed')
    out_of_range(nh2, 'contraction', 'MP2 density check occupations, relaxed', 'occupations:relaxed')
    out_of_range(nh2, 'contraction', 'The MP2 overlap term of the gradient is not finite', 'partial_trace:unrelaxed')


def planted_errors():
    """7 before 9 and 9 before 10, 10 before 11, then 13 and 14, with planted defects."""
    large = many_functions(3.0, 'rhf', 1, core=1, order=2)
    large['mp2']['memory_mib'] = 1
    planted(large, 'species:unrelaxed', 'invalid_input', 'MP2 order-two phase needs at least', 'mp2.memory_mib')
    nh2 = molecule(NH2, 'rohf', 2, core=1, order=2, write=NAMES)
    short = merged(nh2, mp2_gradient={'max_iterations': 1})
    refuse(short, 'not_converged', None, 'did not converge')
    for name in ('species', 'trace', 'energy_one'):
        planted(short, name + ':unrelaxed', 'numerical_failure', f'MP2 density check {name}, unrelaxed')
    planted(short, 'theta_trace:theta', 'numerical_failure', 'MP2 density check theta_trace, theta, occupied: value=')
    for defect in ('trace:relaxed', 'occupations:unrelaxed'):
        planted(short, defect, 'not_converged', '')
    planted(nh2, 'trace:relaxed', 'numerical_failure', 'trace, relaxed, spin alpha: value=')
    planted(nh2, 'partial_trace:unrelaxed', 'numerical_failure', 'partial_trace, unrelaxed, spin alpha, removed spin alpha')
    planted(nh2, 'energy_two:relaxed', 'io_failure', 'mp2_rdm2_unrelaxed', 'output.directory', MAHOQC_TEST_FAULT='write:1')
    planted(nh2, 'energy_two:relaxed', 'numerical_failure', 'energy_two, relaxed', MAHOQC_TEST_FAULT='write:3')
    # Standard input without a prefix: at the first file that is written, after the checks before it.
    nameless = nh2 | {'output': {}}
    planted(nameless, 'energy_two:unrelaxed', 'numerical_failure', 'energy_two, unrelaxed')
    planted(nameless, 'partial_trace:relaxed', 'invalid_input', '', 'output.prefix')
    only = merged(nameless, mp2_gradient={'density': {'max_order': 2, 'write': ['relaxed_ao']}})
    planted(only, 'partial_trace:relaxed', 'numerical_failure', 'partial_trace, relaxed')
    refuse(only, 'invalid_input', 'output.prefix')
    refuse(merged(nh2, output={'directory': 'missing'}), 'io_failure', 'output.directory')


# ---- covariance ----------------------------------------------------------------------------------


def covariance():
    """NO2 with symmetry: the residual of the response has a part without the symmetry, which the gate allows for.
    All four geometries were refused without this term, with each of five kernels and by a factor of two or more.
    6-31G takes minutes with sanitizers and is left to optimized builds; elsewhere a smaller basis stands for it."""
    if PART == '6-31g':
        method, basis = METHOD, '6-31g'
        x, z = {'uhf': (2.2454808164, 0.4978111121), 'rohf': (2.3142982196, 0.4080732175)}[method]
    else:
        method = PART
        exponents = [((12.5, 0.45), (1.0, 0.22))] + 2 * [((16.5, 0.6), (1.4, 0.3))]
        basis = {'shells': [{'atom': atom, 'angular_momentum': k, 'exponents': [e], 'coefficients': [1]}
                            for atom, shells in enumerate(exponents) for k in (0, 1) for e in shells[k]]}
        x, z = {'uhf': (2.6848140196, 0.5952089383), 'rohf': (2.5841547072, 0.9405553941)}[method]
    out = run(molecule([('N', [0, 0, 0]), ('O', [x, 0, z]), ('O', [-x, 0, z])], method, 2, basis=basis), 'no2')
    diagnostics = out['results']['gradient_diagnostics']
    rounding = 256 * sys.float_info.epsilon * max(1.0, number(diagnostics['term_scale']))
    residual = number(out['results']['mp2_gradient']['response']['residual'])
    gate, defect = out['thresholds']['gradient_symmetry'], number(diagnostics['symmetry_defect'])
    assert abs(gate - (rounding + 5 * residual)) <= 1e-14 * gate
    assert rounding < defect <= gate, (rounding, defect, gate)


# ---- response ------------------------------------------------------------------------------------


def response():
    """Observations with their warnings, the limit of the steps, and no unknowns."""
    doc = molecule(WATER, order=2)
    plain = run(doc, 'plain')
    for observed, texts in ((None, []), ('negative', [CURVATURE]), ('singular', [SINGULAR]),
                            ('negative,singular', [CURVATURE, SINGULAR])):
        for method in ('rhf', 'uhf', 'rohf'):
            one = molecule(WATER, method, order=2) if method == 'rhf' else molecule(H3, method, 2, order=2)
            out = run(one, 'observed', FAULTY, {'MAHOQC_TEST_OBSERVED': observed} if observed else None)
            r = out['results']['mp2_gradient']['response']
            assert r['negative_curvature_observed'] is (CURVATURE in texts)
            assert r['near_singular_observed'] is (SINGULAR in texts) and r['stability'] == 'not_tested'
            stability = f'stability of the {method.upper()} solution was not tested'
            assert out['warnings'].count(stability) == 1
            assert out['warnings'][len(out['warnings']) - len(texts):] == texts
            assert sum(w in (CURVATURE, SINGULAR) for w in out['warnings']) == len(texts)
            if method == 'rhf':  # a warning changes no number
                kept = [json.loads(json.dumps(x['results'])) for x in (plain, out)]
                for x in kept:
                    del x['mp2_gradient']['response']
                assert kept[0] == kept[1]
    # Numbers that no other member repeats stand in their places, and the warning is that of the total.
    out = json.loads(call(doc, 'observed', FAULTY, {'MAHOQC_TEST_OBSERVED': 'values'}).stdout)
    assert out['results']['gradient_diagnostics']['net_torque']['values'] == [11.0, 13.0, 17.0]
    assert out['thresholds']['gradient_symmetry'] == 19.0
    m = out['results']['mp2_gradient']
    assert m['condition_residual'] == {'value': 7.0, 'unit': 'hartree'}
    assert m['response'] == {
        'unknowns': 10, 'iterations': 41, 'residual_checks': 23, 'residual': {'value': 29.0, 'unit': 'hartree'},
        'max_multiplier': {'value': 31.0, 'unit': 'dimensionless'}, 'negative_curvature_observed': False,
        'near_singular_observed': False, 'stability': 'not_tested'}
    assert (out['thresholds']['mp2_response'], out['thresholds']['mp2_response_resolution']) == (43.0, 37.0)
    # The correction is not the difference of the two printed energies.
    assert m['energy_correction'] == {'value': 2.0**-100, 'unit': 'hartree'}
    assert m['corrected_energy'] == out['results']['mp2']['total']
    # Each term in its own place.
    terms = out['results']['gradient_terms']['correlation']
    assert [set(terms[key]['values']) for key in ('one_electron', 'two_electron_separable', 'two_electron_nonseparable',
                                                  'overlap', 'truncation')] == [{101.0}, {103.0}, {105.0}, {107.0}, {109.0}]
    assert set(out['results']['gradient']['values']) == {111.0}
    assert out['results']['gradient_diagnostics']['term_scale'] == {'value': 113.0, 'unit': 'hartree_per_bohr'}
    assert m['density']['species_defect']['relaxed'] == {'value': 3.0, 'unit': 'dimensionless'}
    assert m['density']['species_defect']['energy_weighted'] == {'value': 5.0, 'unit': 'hartree'}
    assert out['warnings'].count('a warning of the total') == 1
    steps = plain['results']['mp2_gradient']['response']['iterations']
    assert steps > 1
    for limit in range(1, steps + 1):
        limited = merged(doc, mp2_gradient={'max_iterations': limit})
        if limit < steps:
            refuse(limited, 'not_converged', None, 'did not converge')
        else:
            assert run(limited, 'plain')['results'] == plain['results']
    # No unknown, and one unknown: one step is enough.
    for atoms, method, spin, unknowns in (([('He', [0, 0, 0])], 'rhf', 1, 0), (H2, 'rhf', 3, 1)):
        one = molecule(atoms, 'rhf', mp2_gradient={'max_iterations': 1})
        assert run(one, 'one')['results']['mp2_gradient']['response']['unknowns'] == unknowns


def memory():
    """The least whole number of MiB of a run is accepted and the one below refused, before the energy."""
    if PART == 'one':  # order one needs less than the MiB that is too little for order two
        doc = many_functions(3.0, 'rhf', 1, core=1)
        doc['mp2']['memory_mib'] = 1
        phases = run(doc, 'memory')['results']['mp2_gradient']['memory']['phases']
        assert phases['order_two'] == {'minimum_bytes': 0, 'planned_bytes': 0}
        return
    if PART in ('energy', 'densities', 'contraction'):
        # Each of the other phases as the largest one: eight neon atoms with many holes and one particle, helium with
        # many p functions, helium with two wide shells.
        def shell(atom, angular_momentum, exponent):
            return {'atom': atom, 'angular_momentum': angular_momentum, 'exponents': [exponent], 'coefficients': [1]}
        atoms, holes, shells = {
            'energy': ('Ne', 5, [shell(a, k, x) for a in range(8) for k, x in ((0, 70.0), (0, 2.2), (1, 2.2))]
                       + [shell(7, 0, 900.0)]),
            'densities': ('He', 1, [shell(0, 0, 0.8), shell(0, 0, 3.0)] + [shell(0, 1, 0.02 * 2.2**i) for i in range(13)]),
            'contraction': ('He', 1, [shell(0, 0, 1.2), shell(0, 4, 0.9), shell(0, 4, 0.4)])}[PART]
        n = shells[-1]['atom'] + 1
        doc = molecule([(atoms, [0, 0, 6.0 * a]) for a in range(n)], basis={'shells': shells, 'functions': 'cartesian'},
                       symmetry={'enabled': False}, mp2={'memory_mib': 1})
        sizes = [(k + 1) * (k + 2) // 2 for k in (s['angular_momentum'] for s in shells)]
        phases = least_elements(sum(sizes), sizes, [(n * holes, n * holes, sum(sizes) - n * holes)], False)[:3]
        least = 8 * phases[('energy', 'densities', 'contraction').index(PART)]
        assert 2**20 < least <= 2**21 and least == 8 * max(phases)
        refuse(doc, 'invalid_input', 'mp2.memory_mib', f'MP2 {PART} phase needs at least {least} bytes')
        # One MiB more is enough for all phases: the run comes as far as a planted fault of the energy.
        doc['mp2']['memory_mib'] = 2
        refuse(doc, 'numerical_failure', None, 'MP2 contraction range failure', FAULTY, {'MAHOQC_TEST_RANGE': 'energy'})
        return
    method, spin = PART, 1 if PART == 'rhf' else 2
    doc = many_functions(3.0, method, spin, core=1, order=2)
    doc['mp2']['memory_mib'] = 1
    message = refuse(doc, 'invalid_input', 'mp2.memory_mib', 'MP2 order-two phase needs at least')
    least = int(message.split()[-2])
    assert 2**20 < least <= 2**21
    # mahoqc-mp2 accepts what this program refuses.
    run({k: v for k, v in doc.items() if k != 'mp2_gradient'}, 'memory', PROGRAM.with_name('mahoqc-mp2'))
    doc['mp2']['memory_mib'] = 2
    tight = run(doc, 'memory')['results']['mp2_gradient']['memory']
    assert tight['phases']['order_two'] == {'minimum_bytes': least, 'planned_bytes': least}
    assert all(p['planned_bytes'] <= 2**21 for p in tight['phases'].values())
    assert least == max(p['minimum_bytes'] for p in tight['phases'].values())


# ---- the reader of the regression harness --------------------------------------------------------


def harness():
    """tools/mahoqc_regression refuses an output in which one number, name or record is changed."""
    def changed(document, change):
        other = jsontext.loads(jsontext.dumps(document))
        change(other)
        return other
    one, tiny = jsontext.JsonNumber('1'), jsontext.JsonNumber('1e-30')

    def put(*path):
        """Sets the member at the path of `results.mp2_gradient` to the last argument."""
        *keys, last, value = path

        def change(out):
            node = out['results']['mp2_gradient']
            for key in keys:
                node = node[key]
            node[last] = value
        return change

    def at(section, *path):
        return lambda out: put(*path)({'results': {'mp2_gradient': out[section]}})

    def drop(*path):
        *keys, last = path

        def change(out):
            node = out['results']['mp2_gradient']
            for key in keys:
                node = node[key]
            del node[last]
        return change

    def exchange(out):
        checks = out['results']['mp2_gradient']['density']['checks']
        checks[0], checks[-1] = checks[-1], checks[0]

    def twice(out):
        out['warnings'].append([w for w in out['warnings'] if w.startswith('stability')][0])
    def scaled(factor, *paths):
        """The numbers at the paths times the factor."""
        def change(out):
            for path in paths:
                node = out
                for key in path[:-1]:
                    node = node[key]
                node[path[-1]] = jsontext.JsonNumber(repr(factor * float(node[path[-1]].text)))
        return change

    def limits(out):
        """The limits of `occupations` halved, in both places."""
        for i, record in enumerate(out['results']['mp2_gradient']['density']['checks']):
            if record['check'] == 'occupations':
                scaled(0.5, ('results', 'mp2_gradient', 'density', 'checks', i, 'limit', 'value'),
                       ('thresholds', 'mp2_density', i, 'limit', 'value'))(out)
    count = 0
    for method, atoms, spin, order in (('rhf', WATER, 1, 2), ('uhf', NH2, 2, 1), ('rohf', NH2, 2, 2)):
        doc = molecule(atoms, method, spin, core=1, order=order, write=['relaxed_mo', 'relaxed_ao'] + NAMES[4:5] * (order - 1))
        text = call(doc, 'harness').stdout
        check(doc, text)
        out = jsontext.loads(text)
        given = jsontext.loads(json.dumps(doc))
        case = tree.Case('contract', Path(), given, SimpleNamespace(program='mahoqc-mp2-gradient'), None, 'M10')
        scalar = exact.parse_scalar_tag('binary64')
        kind = 'spin_summed' if method == 'rhf' else 'beta'
        faults = [
            put('corrected_energy', 'value', one), put('energy_correction', 'value', one),
            put('energy_correction', 'unit', 'bohr'), put('condition_residual', 'value', jsontext.JsonNumber('-1')),
            put('response', 'unknowns', jsontext.JsonNumber('0')), put('response', 'iterations', jsontext.JsonNumber('201')),
            put('response', 'residual', 'value', one), put('response', 'max_multiplier', 'value', jsontext.JsonNumber('-1')),
            put('response', 'stability', 'tested'), put('response', 'negative_curvature_observed', True),
            put('response', 'near_singular_observed', True), put('response', 'more', one), drop('response', 'stability'),
            put('density', 'max_order', jsontext.JsonNumber(str(3 - order))), put('density', 'frame', 'orbitals', one),
            put('density', 'frame', 'alpha', 'coefficients_beta'), put('density', 'species_defect', None),
            put('density', 'species_defect', 'relaxed', 'unit', 'hartree'),
            put('density', 'natural_occupations', 'relaxed', kind, 'values', 0, jsontext.JsonNumber('3e+00')),
            put('density', 'natural_occupations', 'relaxed', kind, 'values', 0, tiny),
            put('density', 'natural_occupations', 'unrelaxed', kind, 'shape', [one]),
            put('density', 'checks', 2, 'value', 'value', one), put('density', 'checks', 0, 'limit', 'value', tiny),
            put('density', 'checks', 1, 'spin', 'beta' if method == 'rhf' else 'summed'), exchange, twice,
            lambda out: out['results']['mp2_gradient']['density']['checks'].pop(),
            put('density', 'side_cars', {}), put('memory', 'peak_payload_bytes', one),
            put('memory', 'phases', 'densities', 'planned_bytes', one), drop('memory', 'phases', 'order_two'),
            at('results', 'gradient', 'values', 2, one), at('results', 'gradient', 'unit', 'hartree'),
            at('results', 'gradient_terms', 'hartree_fock', 'overlap', 'values', 2, one),
            at('results', 'gradient_terms', 'correlation', 'overlap', 'values', 2, one),
            put('memory', 'phases', 'energy', 'planned_bytes', jsontext.JsonNumber(str(2**40))),
            put('density', 'species_defect', 'unrelaxed', 'value', one),
            at('results', 'gradient_diagnostics', 'term_scale', 'value', one), at('thresholds', 'gradient_symmetry', one),
            at('results', 'gradient_diagnostics', 'more', one), at('results', 'mp2', 'more', one),
            at('thresholds', 'mp2_response', one), at('thresholds', 'mp2_response', tiny),
            at('thresholds', 'mp2_density', 0, 'limit', 'value', one), at('thresholds', 'mp2_density', []),
            at('thresholds', 'mp2_density', None), at('thresholds', 'gradient_symmetry', None)]
        # A gate that contains the residual of the response as often as another constant says. The residual of the
        # run can be lost in the rounding part and is replaced by one near the threshold.
        scale = float(out['results']['gradient_diagnostics']['term_scale']['value'].text)

        def gate_with(times):
            def change(other):
                put('response', 'residual', 'value', jsontext.JsonNumber('1e-11'))(other)
                gate = 256 * sys.float_info.epsilon * max(1.0, scale) + times * 1e-11
                other['thresholds']['gradient_symmetry'] = jsontext.JsonNumber(repr(gate))
            return change
        tree.expected_echo(case, scalar, output=changed(out, gate_with(5)))
        faults += [gate_with(times) for times in (0, 4, 6)]
        negative, short = jsontext.JsonNumber('-1'), jsontext.JsonNumber('0')
        # Counts, both sides of an interval, members, units, shapes and descriptions of files.
        faults += [
            put('response', 'residual_checks', 'fake'), put('response', 'residual_checks', negative),
            put('response', 'residual_checks', short), put('response', 'residual_checks', jsontext.JsonNumber('200')),
            put('response', 'residual', 'value', negative), put('response', 'residual', 'value', '0'),
            put('response', 'max_multiplier', 'unit', 'hartree'), put('response', 'iterations', 'fake'),
            put('density', 'frame', 'more', one), drop('density', 'frame', 'beta'),
            at('thresholds', 'mp2_response_resolution', one), scaled(3.0, ('thresholds', 'mp2_response_resolution')), limits]
        diagnostics = ('results', 'gradient_diagnostics')
        faults.append(lambda out: out['results'].pop('gradient_diagnostics'))
        faults += [at(*diagnostics, *path) for path in (
            ('net_force', 'unit', 'bohr'), ('net_force', 'values', 2, one), ('net_force', 'shape', [one]),
            ('net_torque', 'shape', []), ('net_torque', 'values', 1, one), ('net_torque', 'unit', 'hartree_per_bohr'),
            ('symmetry_defect', 'value', negative), ('symmetry_defect', 'value', one), ('symmetry_defect', None),
            ('dropped_overlap_modes', one), ('dropped_overlap_modes', None), ('overlap_gap', one),
            ('overlap_gap_gate', 'value', short), ('overlap_gap_gate', 'unit', 'hartree'), ('term_scale', 'unit', 'hartree'))]
        for name in ('relaxed_mo', 'relaxed_ao'):
            place = ('density', 'side_cars', name) + (('total',) if name == 'relaxed_ao' else ())
            faults += [put(*place, *path) for path in (
                ('unit', 'hartree'), ('shape', [one]), ('element_type', 'binary32'), ('complex', True), ('byte_order', 'big'),
                ('symmetry', 'symmetric'), ('sha256', 'f' * 63), ('sha256', 'F' * 64), ('file', 'run.density_total.bin'),
                ('more', one), ('packing', {'order': jsontext.JsonNumber('2'), 'orbitals': one}))]
            faults.append(drop(*place, 'sha256'))
        faults += [put('density', 'side_cars', 'relaxed_ao', 'more', {}), drop('density', 'side_cars', 'relaxed_ao', 'total'),
                   put('memory', 'phases', 'order_two', {'minimum_bytes': one, 'planned_bytes': one} if order == 1 else
                       {'minimum_bytes': short, 'planned_bytes': short})]
        if order == 2:
            faults += [put('density', 'order_two', None), put('density', 'order_two', 'relaxed', 'target', 'value', one),
                       put('density', 'order_two', 'unrelaxed', 'energy', 'unit', 'dimensionless'),
                       put('density', 'order_two', 'relaxed', 'energy', 'value', jsontext.JsonNumber('999')),
                       put('density', 'order_two', 'relaxed', 'more', one),
                       put('density', 'side_cars', 'two_particle_unrelaxed', 'packing', 'order', one)]
            for kind in ('unrelaxed', 'relaxed'):
                place = ('results', 'mp2_gradient', 'density', 'order_two', kind)
                faults += [scaled(1 + 1e-12, (*place, 'energy', 'value')), scaled(0.5, (*place, 'whole_trace', 'value')),
                           scaled(1.5, (*place, 'whole_trace', 'value')),
                           put('density', 'order_two', kind, 'whole_trace', 'unit', 'hartree')]
        for i, fault in enumerate(faults):
            other = changed(out, fault)
            try:
                tree.expected_echo(case, scalar, output=other)
            except DocumentError:
                count += 1
                continue
            raise AssertionError(f'{method}: the changed output {i} is accepted')
        echo = changed(out, at('input', 'mp2_gradient', 'max_iterations', one))
        assert tree.first_difference(echo['input'], tree.expected_echo(case, scalar, output=out)) is not None
        for controls in ({'steps': one}, {'density': one}, {'density': {'files': []}}, []):
            case.input['mp2_gradient'] = controls
            try:
                tree.expected_echo(case, scalar, output=out)
            except DocumentError:
                continue
            raise AssertionError(f'the controls {controls} are accepted')
    assert count > 300
    # The part of the gate for rounding ends at 4 e^(1/2). Only binary32 reaches that: at a term of 45 hartree/bohr, here
    # the repulsion of two protons, 39 below and 64 above. The gate without the cap, with the cap where it does not
    # hold, and with another constant are refused. One s function of exponent 8 on each proton: with STO-3G the two are
    # nearly dependent at these distances, and `theta_trace` refuses the run or not, depending on the kernel.
    scalar, e = exact.parse_scalar_tag('binary32'), 2.0**-23
    narrow = {'shells': [{'atom': i, 'angular_momentum': 0, 'exponents': [8], 'coefficients': [1]} for i in (0, 1)]}
    cap = 4 * e**0.5
    for distance, capped in ((0.16, False), (0.125, True)):
        doc = molecule([('H', [0, 0, 0]), ('H', [0, 0, distance])], scalar='binary32', basis=narrow)
        text = call(doc, 'harness').stdout
        assert 'error' not in json.loads(text), json.loads(text)['error']
        check(doc, text)
        out, given = jsontext.loads(text), jsontext.loads(json.dumps(doc))
        case = tree.Case('contract', Path(), given, SimpleNamespace(program='mahoqc-mp2-gradient'), None, 'M10')
        scaled_part = 256 * e * float(out['results']['gradient_diagnostics']['term_scale']['value'].text)
        residual = float(out['results']['mp2_gradient']['response']['residual']['value'].text)
        gate = float(out['thresholds']['gradient_symmetry'].text)
        assert (scaled_part > cap) == capped and abs(gate - min(scaled_part, cap) - 5 * residual) < 1e-5 * gate
        rounding = min(scaled_part, cap)

        def gate_of(value):  # with a residual that is not lost in the rounding part
            def change(other):
                put('response', 'residual', 'value', jsontext.JsonNumber('1e-5'))(other)
                other['thresholds']['gradient_symmetry'] = jsontext.JsonNumber(f'{value:.8e}')
            return changed(out, change)
        tree.expected_echo(case, scalar, output=gate_of(rounding + 5e-5))
        for wrong in (max(scaled_part, cap) + 5e-5, rounding + 4e-5, rounding + 6e-5):
            try:
                tree.expected_echo(case, scalar, output=gate_of(wrong))
            except DocumentError as error:
                assert 'gradient_symmetry' in str(error), error
                continue
            raise AssertionError(f'the gate {wrong} is accepted at {distance} bohr')


MODES = {'keys': keys, 'output': output, 'special': special, 'types': types, 'files': files, 'names': names, 'publication': publication,
         'replay': replay, 'hostile': replay, 'errors': errors, 'covariance': covariance, 'response': response, 'memory': memory,
         'harness': harness}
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
