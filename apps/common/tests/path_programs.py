"""What test_path_programs.py and test_cc_path_programs.py share: molecules, runs of the programs with their checks, and the point of
an output in one form for both of them."""
from fractions import Fraction
from pathlib import Path
from types import SimpleNamespace
import json
import os
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / 'tools'))
from mahoqc_regression import exact, jsontext, tree  # noqa: E402

NAME = sys.argv[1]  # optimize or frequencies
PROGRAM, FAULTY = (Path(p).resolve() for p in sys.argv[2:4])
OPTIMIZE = NAME == 'optimize'
ROLE = 'Evaluation 1 (initial point): ' if OPTIMIZE else 'Evaluation 1 (reference): '
LATER = 'Evaluation 2 (trial point from evaluation 1): ' if OPTIMIZE else 'Evaluation 2 (coordinate 0 +h): '
STEP = 'finite_difference_step'
# The thresholds with which the first point of an optimization is the last one.
AT_ONCE = {'max_force': 1, 'rms_force': 1, 'max_displacement': 1, 'rms_displacement': 1}
SPINS = ('alpha', 'beta')
# Written out, so that a changed word is found.
CURVATURE = ('Negative curvature was observed in the response equation at one or more evaluations. Inspect the flags of '
             'the final or reference point separately; optimization lists the flags by row and frequencies counts the '
             'observations at displaced points. Stability was not tested.')
SINGULAR = ('The response appears nearly singular at one or more evaluations. Relaxed density matrices and natural '
            'occupations may be nonunique or inaccurate there. A small residual does not establish the accuracy of the '
            'forces.')
ROHF = ['spin_squared is that of the reference determinant; the first-order wave function is in general not a spin '
        'eigenfunction', 'stability of the ROHF solution was not tested']

H2 = [('H', [0, 0, 0]), ('H', [0, 0, 1.4])]
H3 = [('H', [0, 0, 0]), ('H', [0, 0.3, 1.7]), ('H', [0.2, 0, 3.6])]
HEH = [('He', [0, 0, 0]), ('H', [0, 0, 1.5])]
LIH = [('Li', [0, 0, 0]), ('H', [0, 0, 2.9])]
LIH_CATION = [('Li', [0, 0, 0]), ('H', [0, 0, 2.6])]
OH = [('O', [0.125, 0.25, 0]), ('H', [1.25, 1.3125, 0.375])]
NH2 = [('N', [0, 0, 0]), ('H', [1.508, 0, 1.2]), ('H', [-1.508, 0, 1.2])]
WATER = [('O', [0, 0, 0]), ('H', [0, 1.43, 1.11]), ('H', [0, -1.43, 1.11])]


# One primitive for each shell, for the time with sanitizers: angular momentum and exponent.
SMALL = {'H': [(0, 0.35)], 'He': [(0, 1.5), (0, 0.4)], 'Li': [(0, 4.5), (0, 0.6), (1, 0.3)],
         'N': [(0, 9.0), (0, 0.7), (1, 0.7)], 'O': [(0, 12.0), (0, 0.9), (1, 0.9)]}


def small(atoms):
    return {'shells': [{'atom': i, 'angular_momentum': k, 'exponents': [x], 'coefficients': [1]}
                       for i, (element, _) in enumerate(atoms) for k, x in SMALL[element]]}


def molecule(atoms, method='rhf', multiplicity=1, scalar='binary64', charge=0, basis=None, core=None,
             correlation='mp2', limits=None, **more):
    basis = basis or small(atoms)
    doc = {'schema': {'name': 'mahoqc-input', 'version': 2},
           'system': {'geometry': {'unit': 'bohr', 'atoms': [{'element': e, 'position': p} for e, p in atoms]},
                      'charge': charge, 'multiplicity': multiplicity},
           'basis': {'name': basis} if isinstance(basis, str) else basis, 'method': {'name': method},
           'numerics': {'scalar_type': scalar}, 'output': {'prefix': 'run'}}
    if correlation is not None:
        doc['method']['correlation'] = correlation
    if core is not None:
        doc['mp2' if correlation == 'mp2' else 'cc'] = {'frozen_core': core}
    if limits:
        doc['numerics']['thresholds'] = limits
    return doc | more


def merged(doc, **sections):
    """The document with members of its sections added."""
    return doc | {key: doc.get(key, {}) | value for key, value in sections.items()}


def call(doc, folder, program=PROGRAM, env=None):
    folder = Path(folder)
    folder.mkdir(exist_ok=True)
    text = doc if isinstance(doc, str) else json.dumps(doc)
    share = PROGRAM.parent.parent / 'share/mahoqc'  # the test program does not lie beside the data
    data = {'MAHOQC_BASIS_DATA_DIR': str(share / 'basis/bse'), 'MAHOQC_ISOTOPE_DATA_DIR': str(share / 'isotopes')}
    return subprocess.run([program, '-'], cwd=folder, input=text, text=True, capture_output=True,
                          env=os.environ | (data if program == FAULTY else {}) | (env or {}))


def run(doc, folder, program=PROGRAM, env=None, harness=True):
    """A success, for a program along a path with the checks of the regression harness."""
    process = call(doc, folder, program, env)
    out = json.loads(process.stdout)
    assert process.returncode == 0 and out['status'] == 'success' and not process.stderr, (
        doc, out.get('error'), process.stderr)
    if program in (PROGRAM, FAULTY) and harness:
        check(doc, process.stdout)
    return out


def check(doc, text):
    """Echo, thresholds and records by the reader of the regression harness."""
    given, out = jsontext.loads(doc if isinstance(doc, str) else json.dumps(doc)), jsontext.loads(text)
    if 'guess' in given['method']:
        return
    scalar = given['numerics']['scalar_type']
    tag = exact.parse_scalar_tag(scalar + ('-256' if scalar == 'mpfr' else ''))
    expected = tree.expected_echo(harness_case(given), tag, output=out)
    assert out['input'] == expected, tree.first_difference(out['input'], expected)


def harness_case(given):
    return tree.Case('contract', Path(), given, SimpleNamespace(program=f'mahoqc-{NAME}'), None, 'M10')


def contents(folder):
    return {p.name: p.read_bytes() for p in Path(folder).iterdir()}


def same(one, other):
    """Equal bits, the sign of a zero included, which == does not see. The order of members is not compared."""
    return json.dumps(one, sort_keys=True) == json.dumps(other, sort_keys=True)


def error_of(doc, program=PROGRAM, env=None, folder='refused'):
    """Kind, location and message of an error: status 1, no results and no file."""
    folder = Path(folder)
    folder.mkdir(exist_ok=True)
    before = contents(folder)
    process = call(doc, folder, program, env)
    out = json.loads(process.stdout)
    assert process.returncode == 1 and out['status'] == 'error' and 'results' not in out, (doc, env, out.get('status'))
    assert contents(folder) == before, 'a refused run changed a file'
    return tuple(out['error'][k] for k in ('kind', 'location', 'message'))


def refuse(doc, kind, location, text='', program=PROGRAM, env=None, folder='refused'):
    """An error of this kind and place. Returns the message."""
    error = error_of(doc, program, env, folder)
    assert error[:2] == (kind, location) and text in error[2], (kind, location, text, error)
    return error[2]


def sibling(name):
    return PROGRAM.with_name(f'mahoqc-{name}')


def number(node):
    return float(node['value'] if isinstance(node, dict) else node)


def exactly(node):
    return exact.real_of_json(jsontext.loads(json.dumps(node['value'] if isinstance(node, dict) else node)))


def values(node):
    return [exactly(x) for x in node['values']]


def positions(geometry):
    return [exactly(x) for atom in geometry['atoms'] for x in atom['position']]


def spacing(out):
    return Fraction(2)**(1 - out['provenance']['scalar_type']['precision_bits'])


def point(out, method='mp2'):
    """The final point of an optimization or the reference of the frequencies, with the records of `method`, mp2 or cc."""
    r = out['results']
    if OPTIMIZE:
        return SimpleNamespace(energy=r['final_energy'], gradient=r['final_gradient'], symmetry=r['symmetry'],
                               record=r[f'final_{method}_gradient'], geometry=r['final_geometry'],
                               **{method: r[f'final_{method}']})
    r = r['reference']
    return SimpleNamespace(energy=r['energy'], gradient=r['gradient'], record=r[f'{method}_gradient'], geometry=r['geometry'],
                           symmetry=r['symmetry'], **{method: r[method]})


def one_geometry(doc, keep=('mp2', 'mp2_gradient')):
    """The input of a program for one geometry: without the path and what other programs do not know."""
    own = {k: v for k, v in doc.items() if k in ('schema', 'system', 'basis', 'numerics', 'output', 'symmetry', *keep)}
    own['method'] = {k: v for k, v in doc['method'].items() if k != 'correlation'}
    known = ['overlap_eigenvalue', 'energy_change', 'orbital_gradient', 'symmetry_distance'] + (
        ['mp2_response'] if 'mp2_gradient' in keep else [])
    limits = {k: v for k, v in doc['numerics'].get('thresholds', {}).items() if k in known}
    own['numerics'] = doc['numerics'] | {'thresholds': limits}
    return own


def logged(doc, folder, plants='', harness=True, **env):
    """A run of the test program with the lines of its own log. Numbers of the log are fractions."""
    log = Path(folder).resolve().with_suffix('.log')
    log.unlink(missing_ok=True)
    out = run(doc, folder, FAULTY, {'MAHOQC_TEST_LOG': str(log), 'MAHOQC_TEST_PLANTS': plants} | env, harness)
    return out, read_log(log)


def read_log(log):
    def value(x):
        return exactly(x) if isinstance(x, str) else [value(y) for y in x] if isinstance(x, list) else x
    return [SimpleNamespace(**{k: value(v) for k, v in json.loads(line).items()}) for line in log.read_text().splitlines()]
