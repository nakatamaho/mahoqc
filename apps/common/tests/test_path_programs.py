"""M10 part E: mahoqc-optimize and mahoqc-frequencies with MP2 as programs: input, echo, output, errors, warnings.

Arguments: optimize or frequencies, the program, its test version with planted faults and a log of its own
(path_program_faults.hpp), a mode, and the options MAHOQC_ENABLE_BINARY128 and MAHOQC_ENABLE_MPFR. What each mode covers:
docs/verification/mp2-gradients.md, "Part E, step 2".
"""
from array import array
from copy import deepcopy
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import locale
import math
import os
import subprocess
import sys

from path_programs import (AT_ONCE, CURVATURE, FAULTY, H2, H3, HEH, LATER, LIH, LIH_CATION, NAME, NH2, OH, OPTIMIZE, PROGRAM, ROHF,
                           ROLE, SINGULAR, SPINS, STEP, WATER, call, check, contents, error_of, exactly, harness_case,
                           jsontext, logged, merged, molecule, number, one_geometry, point, positions, refuse, run, same,
                           sibling, spacing, tree, values)
from mahoqc_regression import exact
from mahoqc_regression.documents import DocumentError

MODE, PART, MORE = (sys.argv[4] + '::').split(':')[:3]  # for example log:rohf
WIDE = {name: flag.upper() in ('ON', 'TRUE', '1') for name, flag in zip(('binary128', 'mpfr'), sys.argv[5:])}
CASES = {'rhf': (WATER, 'rhf', 1), 'uhf': (NH2, 'uhf', 2), 'rohf': (NH2, 'rohf', 2)}
SCF_KEYS = ['overlap_eigenvalue', 'energy_change', 'orbital_gradient', 'symmetry_distance', 'symmetry_arithmetic']
OWN_KEYS = list(AT_ONCE) if OPTIMIZE else [STEP]
FROZEN = 'mp2.frozen_core'
# With this start one trial at least is refused for the molecules of CASES and those of `observed`.
LONG_STEP = {'optimization': {'initial_hessian_scale': {'value': 0.05, 'unit': 'hartree_per_bohr_squared'},
                              'initial_trust_radius': {'value': 0.5, 'unit': 'bohr'}}}


def stability(method):
    return f'stability of the {method.upper()} solution was not tested'


# ---- input ---------------------------------------------------------------------------------------


def keys():
    if PART in ('values', 'refused', 'foreign'):
        return {'values': key_values, 'refused': refused_values, 'foreign': foreign_keys}[PART]()
    # Without "mp2" the additional keys are unknown ones, whatever their values: the text is that of any unknown key.
    absent = object()
    for correlation in {'': (absent, 'none'), 'texts': ('mp3', 'MP2', ''), 'types': (1, True, None, ['mp2'], {'name': 'mp2'})}[PART]:
        given = molecule(H2, correlation=None)
        if correlation is not absent:
            given['method']['correlation'] = correlation
        for key in ('mp2', 'mp2_gradient'):
            for value in ({}, 1) if PART else ({}, {'frozen_core': 0}, 1, None, []):
                assert error_of(given | {key: value}) == (
                    'invalid_input', key, error_of(given | {'other': value})[2].replace('other', key))
        for value in (1e-9, 'x') if PART else (1e-9, -1, 'x', {}):
            own, other = (error_of(merged(given, numerics={'thresholds': {key: value}})) for key in ('mp2_response', 'other'))
            assert own[:2] == ('invalid_input', 'numerics.thresholds.mp2_response') and own[2] == other[2].replace(
                'other', 'mp2_response')
        if correlation not in (absent, 'none'):
            text = 'Expected none, mp2, ccsd or ccsd(t)' if isinstance(correlation, str) else 'Expected a string'
            message = refuse(given, 'invalid_input', 'method.correlation', text)
            assert 'Evaluation' not in message
            # Before the rest of `method`, after its name and its keys.
            refuse(merged(given, method={'max_iterations': 0}), 'invalid_input', 'method.correlation')
            refuse(merged(given, method={'name': 'mp2'}), 'invalid_input', 'method.name')
            refuse(merged(given, method={'correlations': 1}), 'invalid_input', 'method.correlations')


def other_programs():
    """Once, with the tests of the optimization: none of these runs calls one of the two programs of this file."""
    h2 = molecule(H2)
    # Two programs hand `method` through unread, one has no such section, and those that read it refuse the key as unknown.
    for other in ('system', 'integrals'):
        out = run(h2, 'through', sibling(other))
        assert out['input']['method'] == h2['method'] == {'name': 'rhf', 'correlation': 'mp2'}, other
    own = error_of({k: v for k, v in h2.items() if k != 'basis'}, sibling('symmetry'))
    assert own == ('invalid_input', 'method', 'Unknown key "method"'), own
    for other in ('scf', 'scf-gradient', 'mp2', 'mp2-gradient', 'ci', 'cc'):
        doc = molecule(H2, correlation=None) | ({'ci': {'method': 'fci'}} if other == 'ci' else {})
        own, unknown = (error_of(merged(doc, method={key: 'mp2'}), sibling(other)) for key in ('correlation', 'other'))
        assert own == ('invalid_input', 'method.correlation', unknown[2].replace('other', 'correlation')), (other, own)


def foreign_keys():
    h2 = molecule(H2)
    # A method that is no object.
    for value in (1, 'mp2', ['correlation'], None):
        refuse(h2 | {'method': value}, 'invalid_input', 'method')
    if OPTIMIZE:
        other_programs()
    foreign = 'frequencies' if OPTIMIZE else 'optimization'
    refuse(h2 | {foreign: {}}, 'invalid_input', foreign, 'Unknown key')


def key_values():
    """With "mp2" the defaults, in the echo and in effect."""
    h2 = molecule(H2, limits=AT_ONCE if OPTIMIZE else None)
    plain = run(h2, 'plain')
    echo = plain['input']
    assert echo['mp2'] == {'frozen_core': 0, 'memory_mib': 512} and echo['mp2_gradient'] == {'max_iterations': 200}
    assert list(echo['method']) == ['name', 'correlation', 'max_iterations', 'guess'] and echo['method']['correlation'] == 'mp2'
    default = plain['thresholds']['mp2_response']
    assert abs(default / (8 * sys.float_info.epsilon**0.75) - 1) < 1e-14
    assert echo['numerics']['thresholds']['mp2_response'] == default
    for sections in ({'mp2': {}}, {'mp2_gradient': {}}, {'mp2': {'frozen_core': 0}, 'mp2_gradient': {'max_iterations': 200}},
                     {'mp2_gradient': {'max_iterations': 2**63 - 1}}):
        out = run(h2 | sections, 'plain')
        assert out['results'] == plain['results'] and out['thresholds'] == plain['thresholds']
    # A request above the default does not loosen anything; one below it is applied.
    for value, effective in (('1e-2', default), ('1e-13', 1e-13)):
        out = run(merged(h2, numerics={'thresholds': h2['numerics'].get('thresholds', {}) | {'mp2_response': value}}), 'plain')
        assert out['input']['numerics']['thresholds']['mp2_response'] == value
        assert out['thresholds']['mp2_response'] == effective
        assert abs(out['thresholds']['gradient_noise'] / (16 * sys.float_info.epsilon**0.75 + 5 * effective) - 1) < 1e-14


def refused_values():
    """The errors of mahoqc-mp2-gradient for the same values, before any calculation."""
    h2 = molecule(H2)
    sections = [{'mp2': x} for x in (1, [], None, 'x', {'core': 1})]
    sections += [{'mp2': {'frozen_core': x}} for x in (-1, 2, True, '0', 0.5, None)]
    sections += [{'mp2': {'memory_mib': x}} for x in (0, -1, 1.5, '1', 2**43, 2**63)]
    sections += [{'mp2_gradient': x} for x in (1, [], None, 'x', {'steps': 1})]
    sections += [{'mp2_gradient': {'max_iterations': x}} for x in (0, -1, 1.5, '200', None, True, 2**63)]
    sections += [{'numerics': h2['numerics'] | {'thresholds': {'mp2_response': x}}}
                 for x in (0, -1, '0', 'nan', '1e-400', '1e400', None, [], True)]
    sections += [{'numerics': h2['numerics'] | {'thresholds': {x: 1}}} for x in ('mp2_gap', 'mp2_density', 'gradient_noise')]
    for section in sections[int(MORE)::2]:  # one half in each test, for the time with sanitizers
        own = error_of(molecule(H2) | section)
        assert own == error_of(one_geometry(molecule(H2)) | section, sibling('mp2-gradient')), (section, own)
        assert 'Evaluation' not in own[2]
    # Matrices belong to one geometry: refused also as an empty object, after the other keys of the section.
    for value in ({}, {'max_order': 1}, {'write': []}, 1, None):
        refuse(h2 | {'mp2_gradient': {'density': value}}, 'invalid_input', 'mp2_gradient.density',
               'mahoqc-mp2-gradient gives them')


def order_of_input():
    """Two faults of the input at once, for each pair of neighbouring rows of the table of errors."""
    water = molecule(WATER)
    own = 'optimization' if OPTIMIZE else 'frequencies'
    limits = lambda **x: {'numerics': {'scalar_type': 'binary64', 'thresholds': x}}  # noqa: E731
    bad_core, bad_steps = {'mp2': {'frozen_core': 6}}, {'mp2_gradient': {'max_iterations': 0}}
    bad_section = {own: {'other': 1}}
    missing = {'method': {'name': 'rhf', 'correlation': 'mp2', 'guess': {'kind': 'restart', 'file': 'missing.json'}}}
    late = (limits(max_force=1e-30), 'numerics.thresholds.max_force') if OPTIMIZE else (bad_section, own + '.other')
    first_own = (bad_section, own + '.other') if OPTIMIZE else (limits(**{STEP: 1}), 'numerics.thresholds.' + STEP)
    for doc, location in (
            (water | {'mp2': 1, 'mp2_gradient': 1, own: 1}, 'mp2'),
            (water | {'mp2_gradient': 1, own: 1}, 'mp2_gradient'),
            (water | {own: 1} | bad_core, own),
            (water | {'basis': {'name': 'sto-4g'}} | bad_core, 'basis.name'),
            (water | {'mp2': {'frozen_core': 6, 'memory_mib': 0}}, FROZEN),
            (water | {'mp2': {'frozen_core': 6, 'core': 0}}, 'mp2.core'),
            (water | {'mp2': {'memory_mib': 0}} | bad_steps, 'mp2.memory_mib'),
            (water | {'mp2_gradient': {'max_iterations': 0, 'density': {}}}, 'mp2_gradient.max_iterations'),
            (water | {'mp2_gradient': {'density': {}, 'other': 1}}, 'mp2_gradient.other'),
            (water | {'mp2_gradient': {'density': {}}} | limits(mp2_response=-1), 'mp2_gradient.density'),
            (water | limits(mp2_response=-1, **({'max_force': 1e-30} if OPTIMIZE else {STEP: 1})),
             'numerics.thresholds.mp2_response'),
            (water | first_own[0] | bad_core, FROZEN), (water | first_own[0], first_own[1]),
            (water | late[0] | (bad_section if OPTIMIZE else limits(**{STEP: 1})), first_own[1]),
            (water | late[0] | missing, late[1])):
        message = refuse(doc, 'invalid_input', location)
        assert 'Evaluation' not in message, message
    message = refuse(water | missing, 'io_failure', 'method.guess.file')
    assert 'Evaluation' not in message, message


def none():
    """"none" is the calculation without the key, bit for bit; the echo keeps the key."""
    for name, (atoms, method, spin) in CASES.items():
        limits = AT_ONCE if OPTIMIZE and name != 'rhf' else None
        texts, files = [], []
        for correlation in (None, 'none'):
            out = run(molecule(atoms, method, spin, correlation=correlation, limits=limits), name)
            files.append(contents(name))
            assert ('correlation' in out['input']['method']) == (correlation is not None)
            assert list(out['input']['method']) == ['name'] + ['correlation'] * (correlation is not None) + [
                'max_iterations', 'guess']
            assert 'mp2' not in json.dumps(out) and 'gradient_noise' not in out['thresholds']
            out['input']['method'].pop('correlation', None)
            del out['run'], out['provenance']
            texts.append(json.dumps(out))
        assert texts[0] == texts[1] and files[0] == files[1]
        # The floor of the forces is that of the SCF: this value lies between it and the noise of MP2.
        if OPTIMIZE and name == 'rhf':
            low = molecule(H2, correlation='none', limits={'max_force': '5e-11', 'rms_force': '5e-11'})
            run(low, 'low')
            refuse(merged(low, method={'correlation': 'mp2'}), 'invalid_input', 'numerics.thresholds.max_force')


# ---- the first point against the programs for one geometry ---------------------------------------


def first_against_others(doc, out, folder):
    """The first point, which must be the only one of an optimization, bit for bit with the programs for one geometry."""
    single = run(one_geometry(doc), folder + '-gradient', sibling('mp2-gradient'))
    energy = run(one_geometry(doc, ('mp2',)), folder + '-mp2', sibling('mp2'))
    p, r = point(out), single['results']
    assert same(p.mp2, r['mp2']) and same(p.mp2, energy['results']['mp2'])
    assert same(p.geometry, r['geometry']) and same(p.gradient, r['gradient'])
    assert same(p.energy, r['energy'] | {'mp2_total': energy['results']['mp2']['total'],
                                      'mp2_corrected': r['mp2_gradient']['corrected_energy']})
    assert list(p.energy) == ['total', 'one_electron', 'two_electron', 'nuclear_repulsion', 'mp2_total', 'mp2_corrected']
    record = deepcopy(p.record)
    assert list(record) == list(r['mp2_gradient']) + ['gradient_terms']
    assert same(record.pop('gradient_terms'), r['gradient_terms'])
    frame = record['density']['frame']
    assert frame == (r['mp2_gradient']['density']['frame'] if OPTIMIZE else None)
    record['density']['frame'] = r['mp2_gradient']['density']['frame']
    assert json.dumps(record) == json.dumps(r['mp2_gradient']), 'another record than that of mahoqc-mp2-gradient'
    # Names in order, then the numbers.
    limits = out['thresholds']
    assert list(limits) == SCF_KEYS + OWN_KEYS + list(single['thresholds'])[5:] + ['gradient_noise', 'energy_resolution']
    assert same({k: limits[k] for k in single['thresholds']}, single['thresholds'])
    # Its warnings, once and in the same order; those of the SCF stand at the end of an optimization, as without MP2.
    of_scf = [w for w in single['warnings'] if w.startswith(('Constrained', 'Partial', 'Alternative', 'Dropped'))]
    wanted = [w for w in single['warnings'] if w not in of_scf]
    wanted = wanted + of_scf if OPTIMIZE else of_scf + wanted
    assert [w for w in out['warnings'] if w in single['warnings']] == wanted, out['warnings']
    results = list(out['results'])
    if OPTIMIZE:
        assert results == ['iterations', 'final_geometry', 'final_energy', 'final_gradient', 'symmetry', 'final_mp2',
                           'final_mp2_gradient', 'final_scf', 'trajectory']
        row, = out['results']['iterations']
        response = r['mp2_gradient']['response']
        assert row['energy'] == r['mp2_gradient']['corrected_energy'] and list(row)[-1] == 'mp2'
        assert json.dumps(row['mp2']) == json.dumps({
            'scf_total': r['energy']['total'], 'total': r['mp2']['total'],
            'energy_correction': r['mp2_gradient']['energy_correction'], 'response_iterations': response['iterations'],
            'response_residual': response['residual'],
            'negative_curvature_observed': response['negative_curvature_observed'],
            'near_singular_observed': response['near_singular_observed'],
            'frozen_active_mixing': {'alpha': None, 'beta': None}})
        # The frame names files of this output.
        assert frame['alpha'] == 'coefficients_' + ('alpha' if doc['method']['name'] == 'uhf' else 'spatial')
        assert out['results']['final_scf']['orbitals'].keys() >= {frame['alpha'].removeprefix('coefficients_')}
    else:
        assert results[:2] == ['reference', 'masses']
        assert list(out['results']['reference']) == ['geometry', 'energy', 'gradient', 'mp2', 'mp2_gradient', 'symmetry']


def first():
    atoms, method, spin = CASES[PART]
    core = int(MORE or 0)
    for controls in ({}, {'enabled': False}, {'subgroup': 'Cs'}):
        doc = molecule(atoms, method, spin, core=core, symmetry=controls, limits=AT_ONCE if OPTIMIZE else None)
        out = run(doc, 'first')
        first_against_others(doc, out, 'first')
        assert out['input']['mp2']['frozen_core'] == core


# ---- every number against a log ------------------------------------------------------------------


def close(node, wanted, width):
    return abs(exactly(node) - wanted) <= width


def check_mixing(node, line, spin, e):
    """The program takes the root of an eigenvalue, the log another matrix; the squares are compared."""
    own = line.mixing[spin]
    assert (node is None) == (own is None)
    if own is not None:
        assert node['unit'] == 'dimensionless' and abs(exactly(node)**2 - own**2) <= 2**14 * e


def check_point(out, line, e):
    p, limits = point(out), out['thresholds']
    record, response = p.record, p.record['response']
    for node, wanted in ((p.energy['total'], line.scf_total), (p.energy['mp2_total'], line.total),
                         (p.energy['mp2_corrected'], line.corrected), (p.mp2['total'], line.total),
                         (record['corrected_energy'], line.corrected), (record['energy_correction'], line.energy_correction),
                         (record['condition_residual'], line.condition_residual), (response['residual'], line.response_residual),
                         (response['max_multiplier'], line.max_multiplier)):
        assert exactly(node) == wanted
    assert response['iterations'] == line.response_iterations
    assert (response['negative_curvature_observed'], response['near_singular_observed']) == (line.negative, line.singular)
    assert values(p.gradient) == line.gradient and positions(p.geometry) == line.position
    assert exactly(limits['gradient_symmetry']) == line.covariance_gate
    # 16 e max(1, S), S from the energies and the magnitudes of the terms of the correction.
    scale = max(1, line.other_magnitudes + line.correction_magnitude)
    assert close(limits['energy_resolution'], 16 * e * scale, 64 * e * e * scale)


def check_optimization(out, lines):
    r, e = out['results'], spacing(out)
    rows = r['iterations']
    assert [row['iteration'] for row in rows] == [line.number for line in lines] == list(range(1, len(rows) + 1))
    double = out['input']['numerics']['scalar_type'] == 'binary64'
    accepted, path = None, []
    for row, line in zip(rows, lines):
        m = row['mp2']
        assert line.start == accepted, 'another start than the last accepted point'
        for node, wanted in ((row['energy'], line.corrected), (m['scf_total'], line.scf_total), (m['total'], line.total),
                             (m['energy_correction'], line.energy_correction),
                             (m['response_residual'], line.response_residual)):
            assert exactly(node) == wanted and node['unit'] == 'hartree'
        assert (row['scf_iterations'], m['response_iterations']) == (line.scf_iterations, line.response_iterations)
        assert (m['negative_curvature_observed'], m['near_singular_observed']) == (line.negative, line.singular)
        assert (row['symmetry_defect'] is None) == (line.symmetry_defect is None)
        assert line.symmetry_defect is None or exactly(row['symmetry_defect']) == line.symmetry_defect
        for s, spin in enumerate(SPINS):
            check_mixing(m['frozen_active_mixing'][spin], line, s, e)
        # The gradient that the optimizer got: it has no part along rigid motions, so that nothing is projected away. That
        # of a refused trial is projected at another geometry, which changes nothing with symmetry.
        largest = max(map(abs, line.gradient))
        square = sum(x * x for x in line.gradient) / len(line.gradient)
        assert close(row['max_force'], largest, 2**14 * e) and abs(exactly(row['rms_force'])**2 - square) <= 2**14 * e
        if accepted is not None:
            # The decimals of the log are not the numbers themselves: those of binary64 are subtracted again.
            before = lines[accepted - 1].corrected
            assert close(row['energy_change'], line.corrected - before, 2 * e * abs(before))
            if double:
                assert number(row['energy_change']) == float(line.corrected) - float(before)
        if row['accepted']:
            accepted = line.number
            path += map(float, line.position)
    check_point(out, lines[accepted - 1], e)
    if double:
        assert list(array('d', Path('log', r['trajectory']['file']).read_bytes())) == path
    return accepted


def check_frequencies(out, lines):
    r, e = out['results'], spacing(out)
    atoms = len(r['masses'])
    assert len(lines) == 6 * atoms + 1 and all(line.start == (None if line.number == 1 else 1) for line in lines)
    check_point(out, lines[0], e)
    d, later = r['displacements'], lines[1:]
    m = d['mp2']
    assert list(m) == ['total_response_iterations', 'max_response_residual', 'max_multiplier', 'max_energy_correction',
                       'max_condition_residual', 'max_frozen_active_mixing', 'negative_curvature_points',
                       'near_singular_points']
    assert d['total_scf_iterations'] == sum(line.scf_iterations for line in later)
    assert m['total_response_iterations'] == sum(line.response_iterations for line in later)
    for key, unit, wanted in (('max_response_residual', 'hartree', [x.response_residual for x in later]),
                              ('max_multiplier', 'dimensionless', [x.max_multiplier for x in later]),
                              ('max_energy_correction', 'hartree', [abs(x.energy_correction) for x in later]),
                              ('max_condition_residual', 'hartree', [x.condition_residual for x in later])):
        assert exactly(m[key]) == max(wanted) and m[key]['unit'] == unit, key
    own = [x for line in later for x in line.mixing if x is not None]
    assert (m['max_frozen_active_mixing'] is None) == (not own)
    if own:
        assert abs(exactly(m['max_frozen_active_mixing'])**2 - max(own)**2) <= 2**14 * e
    assert (m['negative_curvature_points'], m['near_singular_points']) == (
        sum(line.negative for line in later), sum(line.singular for line in later))
    if out['input']['numerics']['scalar_type'] != 'binary64':
        return
    # The Hessian and both largest ratios from the energies and gradients of the log, in the arithmetic of the type.
    h, noise, resolution = (out['thresholds'][k] for k in (STEP, 'gradient_noise', 'energy_resolution'))
    g = [[float(x) for x in line.gradient] for line in lines]
    energies = [float(line.corrected) for line in lines]
    n = 3 * atoms
    raw = [[(g[1 + 2 * k][j] - g[2 + 2 * k][j]) / (2 * h) for k in range(n)] for j in range(n)]
    file = array('d', Path('log', r['hessian']['file']).read_bytes())
    assert all(file[i + n * j] == raw[i][j] / 2 + raw[j][i] / 2 or i == j for i in range(n) for j in range(n))
    assert all(file[i * (n + 1)] == raw[i][i] for i in range(n))
    slope = curvature = 0
    for k in range(n):
        up, down = energies[1 + 2 * k] - energies[0], energies[2 + 2 * k] - energies[0]
        bend = abs((g[1 + 2 * k][k] - g[0][k]) + (g[2 + 2 * k][k] - g[0][k]))
        slope = max(slope, abs(up - down - 2 * h * g[0][k]) / (h * bend / 2 + 4 * (resolution + h * noise)))
        curvature = max(curvature, abs(up + down - h * h * raw[k][k]) / (16 * resolution + 4 * h * noise + h**4))
    assert math.isclose(slope, number(d['max_slope_ratio']), rel_tol=1e-9)
    assert math.isclose(curvature, number(d['max_curvature_ratio']), rel_tol=1e-9)


def log():
    """Every number of an output that belongs to the path against a second calculation of the test program."""
    atoms, method, spin = CASES[PART]
    doc = molecule(atoms, method, spin, core=int(MORE or 0))
    if OPTIMIZE:
        doc |= LONG_STEP
    out, lines = logged(doc, 'log')
    if not OPTIMIZE:
        check_frequencies(out, lines)
    else:
        check_optimization(out, lines)
        assert not all(row['accepted'] for row in out['results']['iterations']), 'no trial was refused'
    warnings = out['warnings']
    static = ROHF if method == 'rohf' else [stability(method)]
    assert [w for w in warnings if w in static] == static and len(set(warnings)) == len(warnings)
    assert CURVATURE not in warnings and SINGULAR not in warnings


def special():
    """No unknowns, all electrons frozen, a spin without electrons, a dropped mode: members, nulls and all numbers."""
    at_once = AT_ONCE if OPTIMIZE else {}
    shells = [{'atom': i, 'angular_momentum': 0, 'exponents': [x], 'coefficients': [1]}
              for i, x in ((0, 1.3), (0, 0.4), (0, 0.4001), (1, 0.9), (1, 0.3))]
    pair = {'shells': [{'atom': i, 'angular_momentum': 0, 'exponents': [x], 'coefficients': [1]}
                       for i in (0, 1) for x in (1.1, 0.25)]}
    atom = [('He', [0, 0, 0])]
    cases = {
        'atom': molecule(atom, basis='sto-3g', limits=at_once),
        'frozen': molecule(HEH, charge=1, core=1, limits=at_once),
        'one-uhf': molecule(H2, 'uhf', 2, charge=1, basis=pair, limits=at_once),
        'one-rohf': molecule(H2, 'rohf', 2, charge=1, basis=pair, limits=at_once),
        'dropped': molecule(HEH, charge=1, basis={'shells': shells}, symmetry={'enabled': False},
                            limits=at_once | {'overlap_eigenvalue': '1e-6'})}
    for name, doc in cases.items():
        out, lines = logged(doc, 'log')
        (check_optimization if OPTIMIZE else check_frequencies)(out, lines)
        first_against_others(doc, run(doc, name), name)
        p = point(out)
        response = p.record['response']
        assert (response['unknowns'], response['iterations']) == (0, 0) if name == 'atom' else response['unknowns'] > 0
        mixings = [m for row in out['results']['iterations'] for m in row['mp2']['frozen_active_mixing'].values()] \
            if OPTIMIZE else [out['results']['displacements']['mp2']['max_frozen_active_mixing']]
        assert set(map(type, mixings)) == {type(None)}, 'a mixing without a cut'
        if name in ('atom', 'frozen', 'dropped'):
            assert (number(p.mp2['correlation']) == 0) == (name != 'dropped')
        assert ('Dropped 1 overlap modes' in out['warnings']) == (name == 'dropped')
        if name == 'dropped':
            assert any(x != 0 for x in p.record['gradient_terms']['correlation']['truncation']['values'])


def final():
    """The final point of an optimization against mahoqc-mp2-gradient at the geometry that it prints."""
    for atoms, method, spin, core in ((WATER, 'rhf', 1, 1), (OH, 'uhf', 2, 1), (NH2, 'uhf', 2, 0), (NH2, 'rohf', 2, 1)):
        doc = molecule(atoms, method, spin, core=core, symmetry={'enabled': False})
        out = run(doc, 'final')
        place = {'unit': 'bohr', 'atoms': out['results']['final_geometry']['atoms']}
        single = run(one_geometry(doc) | {'system': doc['system'] | {'geometry': place}}, 'single',
                     sibling('mp2-gradient'))
        p, r = point(out), single['results']
        # The same branch: rank, frozen orbitals, energy of the determinant.
        width = 16 * out['thresholds']['energy_change']
        assert out['results']['final_scf']['orthogonalization']['retained_count'] == r['orthogonalization']['retained_count']
        assert all(p.mp2[s]['frozen'] == r['mp2'][s]['frozen'] for s in SPINS)
        for key, other in (('total', r['energy']['total']), ('mp2_total', r['mp2']['total']),
                           ('mp2_corrected', r['mp2_gradient']['corrected_energy'])):
            assert abs(number(p.energy[key]) - number(other)) <= width, (key, method)
        off = max(abs(x - y) for x, y in zip(p.gradient['values'], r['gradient']['values'], strict=True))
        assert off <= 2e-8, (method, off)
        largest = max(map(abs, r['gradient']['values']))
        assert largest <= out['thresholds']['max_force'] + 1e-8
        print(f'{method}, core {core}: components apart by {off:.1e}, largest one {largest:.1e} hartree/bohr')


# ---- echo and replay -----------------------------------------------------------------------------


def replay():
    """The echo with its archived guess gives the same bits; an output is no restart source."""
    scalar = PART or 'binary64'
    small = {'scalar': scalar, 'limits': dict(AT_ONCE) if OPTIMIZE else {}}
    for method, atoms, spin in (('rhf', HEH, 1), ('uhf', H3, 2), ('rohf', H3, 2)):
        if MORE and MORE != method:
            continue
        source, archive = Path(f'source-{method}'), Path(f'archive-{method}')
        doc = molecule(atoms, method, spin, charge=2 - spin, **deepcopy(small))
        start = run(one_geometry(doc, ()), source, sibling('scf-gradient' if method == 'uhf' else 'scf'))
        (source / 'start.json').write_text(json.dumps(start))
        doc['method']['guess'] = {'kind': 'restart', 'file': f'../{source}/start.json'}
        if method != 'rhf':  # with rhf every default is left out
            doc |= {'mp2': {'frozen_core': 1}, 'mp2_gradient': {'max_iterations': 77}}
            doc['numerics'].setdefault('thresholds', {})['mp2_response'] = '0.90e-6' if scalar == 'binary32' else '1.250e-12'
        out = run(doc, archive)
        echo = out['input']
        assert echo['mp2'] == {'frozen_core': int(method != 'rhf'), 'memory_mib': 512}
        assert echo['mp2_gradient'] == {'max_iterations': 200 if method == 'rhf' else 77}
        if method != 'rhf':
            assert echo['numerics']['thresholds']['mp2_response'] == doc['numerics']['thresholds']['mp2_response']
        assert set(echo['method']['guess']) == {'kind', 'record'} and echo['method']['correlation'] == 'mp2'
        before = contents(archive)
        for file in source.iterdir():
            file.unlink()
        text = json.dumps(echo)
        again = [run(text, archive)]
        if MODE == 'hostile':
            clean = {k: v for k, v in os.environ.items() if not k.startswith(('MPFRXX_', 'MPCXX_', 'GMPXX_', 'LC_ALL'))}
            process = subprocess.run([PROGRAM, '-'], cwd=archive, input=text, text=True, capture_output=True, env=clean)
            again.append(json.loads(process.stdout))
        for other in again:
            for key in ('input', 'thresholds', 'results', 'warnings'):
                assert same(other[key], out[key]), key
            assert contents(archive) == before
        (archive / 'own.json').write_text(json.dumps(out))
        doc = molecule(atoms, method, spin, charge=2 - spin, **deepcopy(small))
        doc['method']['guess'] = {'kind': 'restart', 'file': f'../{archive}/own.json'}
        refuse(doc, 'invalid_input', 'method.guess.file', 'Restart source')
        for program in ('optimize', 'frequencies', 'mp2-gradient', 'scf'):
            refuse(one_geometry(doc, ()), 'invalid_input', 'method.guess.file', 'Restart source', sibling(program))


# ---- errors --------------------------------------------------------------------------------------

FAULTS = [('reference', 'numerical_failure', None, 'achieved'),
          ('memory', 'invalid_input', 'mp2.memory_mib', 'phase needs at least'),
          ('energy', 'numerical_failure', None, 'MP2 contraction range failure'),
          ('densities', 'numerical_failure', None, 'MP2 densities: nonfinite'),
          ('check', 'numerical_failure', None, 'MP2 density check'),
          ('response', 'not_converged', None, 'Orbital response'),
          ('contraction', 'numerical_failure', None, 'The MP2 overlap term of the gradient is not finite'),
          ('scale', 'numerical_failure', None, 'MP2 path: nonfinite scale of the energy')]


def failing(doc, plants, kind, location, text, prefix, group=''):
    """An error with exactly one prefix, that of its evaluation, directly after the group."""
    message = refuse(doc, kind, location, text, FAULTY, {'MAHOQC_TEST_PLANTS': plants})
    start = f'Detected group: {group}; ' + prefix
    assert message.startswith(start) and message.count('Evaluation') == 1, message
    return message[len(start):]


def errors():
    if PART:
        return {'input': order_of_input, 'later': later_errors, 'ends': ends}[PART]()
    nh2 = molecule(NH2, 'rohf', 2, core=1)
    for name, kind, location, text in FAULTS:
        failing(nh2, f'1:{name}', kind, location, text, ROLE, 'C2v')
    # Neighbours: the first one of the order is reported.
    for one, two in zip(FAULTS, FAULTS[1:]):
        failing(nh2, f'1:{one[0]} {two[0]}', *one[1:], ROLE, 'C2v')
    # Without planted faults: the SCF, by the hook of the driver, and a core that cannot be separated.
    message = refuse(merged(nh2, method={'max_iterations': 2}), 'not_converged', None, 'SCF did not converge')
    assert message.startswith('Detected group: C2v; ' + ROLE + 'SCF') and message.count('Evaluation') == 1
    far = molecule([('He', [0, 0, 0]), ('He', [0, 0, 30])], core=1)
    message = refuse(far, 'invalid_input', FROZEN, 'frozen boundary 1')
    assert message.startswith('Detected group: Dinfh; ' + ROLE) and message.count('Evaluation') == 1
    # Loose thresholds of the SCF, which the reference does not accept.
    loose = molecule(WATER, limits={'energy_change': '0.1', 'orbital_gradient': '0.1'})
    message = refuse(loose, 'numerical_failure', None, 'achieved')
    assert message.startswith('Detected group: C2v; ' + ROLE)
    message = refuse(molecule(WATER, mp2_gradient={'max_iterations': 1}), 'not_converged', None, 'Orbital response')
    assert message.startswith('Detected group: C2v; ' + ROLE)


def later_errors():
    """The same at the second evaluation, with the SCF before and the exchange between plan and energy."""
    nh2 = molecule(NH2, 'rohf', 2, core=1)
    faults = [('scf', 'not_converged', None, 'SCF did not converge')] + FAULTS
    for name, kind, location, text in faults:
        failing(nh2, f'2:{name}', kind, location, text, LATER, 'C2v')
    for one, two in zip(faults, faults[1:]):
        failing(nh2, f'2:{one[0]} {two[0]}', *one[1:], LATER, 'C2v')
    for spin in SPINS:
        text = f'Frozen and active orbitals of spin {spin} were exchanged (overlap '
        swapped = f'1:swap-{spin};2:'
        message = failing(nh2, swapped, 'numerical_failure', None, text, LATER, 'C2v')
        value = message.removeprefix(text).removesuffix(' above 1/sqrt(2))')
        assert 0.99 < float(value) <= 1.0000001, message
        failing(nh2, swapped + 'memory', *FAULTS[1][1:], LATER, 'C2v')
        failing(nh2, swapped + 'energy', 'numerical_failure', None, text, LATER, 'C2v')
        # A lost branch at the same evaluation is found after it.
        failing(nh2, swapped + 'overlap', 'numerical_failure', None, text, LATER, 'C2v')
    message = failing(nh2, '1:swap-alpha swap-beta', 'numerical_failure', None, 'of spin alpha were', LATER, 'C2v')
    # The loss alone: a warning of the optimizer, an error of the Hessian.
    water = molecule(WATER, core=1)
    if OPTIMIZE:
        out = run(water, 'lost', FAULTY, {'MAHOQC_TEST_PLANTS': '3:overlap'})
        assert sum(w.startswith('Branch overlap') and 'at evaluation 3' in w for w in out['warnings']) == 1
        assert number(out['results']['iterations'][2]['branch_overlap']) == 0.5
    else:
        message = refuse(water, 'numerical_failure', None, 'Failed consistency check: branch overlap', FAULTY,
                         {'MAHOQC_TEST_PLANTS': '3:overlap'})
        assert 'Evaluation 3 (coordinate 0 -h): ' in message
    # Without a cut there is nothing to exchange.
    run(molecule(H2, core=0, limits=AT_ONCE if OPTIMIZE else None), 'nocut')
    # The error of the evaluator for another rank, with its prefix once; then a dropped mode that stays one.
    distance, cutoff, at = (1, 1.79, 2) if OPTIMIZE else (1.4, 1.6593, 7)
    message = refuse(molecule([('H', [0, 0, 0]), ('H', [0, 0, distance])], basis='sto-3g', symmetry={'enabled': False},
                              limits={'overlap_eigenvalue': cutoff}), 'numerical_failure', None, 'rank changed from 1')
    assert f'Evaluation {at} (' in message and message.count('Evaluation') == 1
    shells = [{'atom': i, 'angular_momentum': 0, 'exponents': [x], 'coefficients': [1]}
              for i, x in ((0, 1.3), (0, 0.4), (0, 0.4001), (1, 0.9), (1, 0.3))]
    doc = molecule(HEH, charge=1, basis={'shells': shells}, symmetry={'enabled': False},
                   limits={'overlap_eigenvalue': '1e-6'})
    out = run(doc, 'kept')
    assert sum(w == 'Dropped 1 overlap modes' for w in out['warnings']) == 1
    assert out['thresholds']['mp2_density'] and point(out).mp2['alpha']['active_virtual'] == 3


def ends():
    """Runs that end without a result although every evaluation has succeeded: no file, status 1."""
    if OPTIMIZE:
        for limit in (1, 2, 5):
            doc = molecule(WATER, core=1, optimization={'max_iterations': limit})
            message = refuse(doc, 'not_converged', None, f'did not converge in {limit} evaluation')
            assert 'Evaluation' not in message and 'max_force=' in message
        # Energies that no gradient explains: every trial is refused.
        plants = ';'.join(f'{n}:raised' for n in range(2, 60))
        message = refuse(molecule(H2), 'numerical_failure', None, 'Trust radius collapsed to', FAULTY,
                         {'MAHOQC_TEST_PLANTS': plants})
        assert 'while the force tests fail' in message
        return
    # Of the frequencies: a gate, and the analysis.
    message = refuse(molecule(H2), 'numerical_failure', None, 'failed consistency check: slope', FAULTY,
                     {'MAHOQC_TEST_PLANTS': '2:raised'})
    assert 'Coordinate 0 (+h, -h)' in message and 'Evaluation' not in message
    atom = molecule([('He', [0, 0, 0])], frequencies={'masses': [
        {'atom': 0, 'mass': {'unit': 'unified_atomic_mass_unit', 'value': '1e-20'}}]})
    refuse(atom, 'numerical_failure', None, 'Unresolved rigid-motion rank')


# ---- warnings ------------------------------------------------------------------------------------


def observed():
    """Observations planted at chosen evaluations: texts, flags and counts, each as planted."""
    for method in [PART]:
        if OPTIMIZE:
            atoms = [('He', [0, 0, 0]), ('H' if method == 'rhf' else 'He', [0, 0, 2])]
            doc = molecule(atoms, method, 1 if method == 'rhf' else 2, charge=1) | LONG_STEP
        else:
            doc = molecule(H2) if method == 'rhf' else molecule(H3, method, 2)
        plain = run(doc, 'plain')
        if OPTIMIZE:
            rows = plain['results']['iterations']
            last, refused = rows[-1]['iteration'], next((r['iteration'] for r in rows if not r['accepted']), None)
            assert refused, 'no trial was refused'
        else:
            last, refused = 1, 5
        static = ROHF if method == 'rohf' else [stability(method)]
        for plants in ({}, {last: 'negative'}, {last: 'singular'}, {refused: 'negative'}, {refused: 'negative singular'},
                       {refused: 'singular', last: 'negative'}, {last: 'negative singular', refused: 'negative singular'},
                       {1: 'singular'}, {1: 'negative', refused: 'singular'}):
            # The negative curvature of a determinant may be a real one: an empty text plants its absence.
            everything = {n: plants.get(n, '') for n in range(1, 40)}
            out = run(doc, 'planted', FAULTY, {'MAHOQC_TEST_PLANTS': ';'.join(f'{n}:{x}' for n, x in everything.items())})
            r = out['results']
            found = [w for w in out['warnings'] if 'response' in w.lower() or 'stability of' in w or w in static]
            kinds = [k for n in sorted(plants) for k in plants[n].split()]
            # In the order of their first appearance, evaluation by evaluation.
            texts = [{'negative': CURVATURE, 'singular': SINGULAR}[k] for k in dict.fromkeys(kinds)]
            assert found == static + texts, (plants, found)
            response = point(out).record['response']
            flags = (response['negative_curvature_observed'], response['near_singular_observed'])
            assert flags == tuple(k in plants.get(last, '') for k in ('negative', 'singular')), (plants, flags)
            if OPTIMIZE:
                for row in r['iterations']:
                    of_row = (row['mp2']['negative_curvature_observed'], row['mp2']['near_singular_observed'])
                    assert of_row == tuple(k in plants.get(row['iteration'], '') for k in ('negative', 'singular'))
            else:
                m = r['displacements']['mp2']
                later = [x for n, x in plants.items() if n > 1]
                assert (m['negative_curvature_points'], m['near_singular_points']) == tuple(
                    sum(k in x for x in later) for k in ('negative', 'singular'))
            # An observation changes no number.
            assert same(point(out).energy, point(plain).energy) and same(point(out).gradient, point(plain).gradient)
        # A warning of the total at one evaluation alone; at the first one it stands where mahoqc-mp2-gradient has it.
        for at in (refused, 1):
            out = run(doc, 'planted', FAULTY, {'MAHOQC_TEST_PLANTS': f'{at}:warned'})
            text = 'a warning of the total'
            found = [w for w in out['warnings'] if w in (text, *static)]
            assert found == ([text, *static] if at == 1 and method != 'rohf' else [*static, text]), found


# ---- noise and memory ----------------------------------------------------------------------------


def noise():
    """The scale of the noise where a program uses it."""
    natural = 56 * sys.float_info.epsilon**0.75  # 2 tau_S + 5 tau_R with both 8 e^(3/4)
    if not OPTIMIZE:
        out = run(molecule(H2), 'noise')
        assert abs(out['thresholds']['gradient_noise'] / natural - 1) < 1e-14
        # What the gates get: with a wide noise both largest ratios fall.
        wide = run(molecule(H2), 'noise', FAULTY, {'MAHOQC_TEST_NOISE': '1e-3'}, harness=False)
        assert wide['thresholds']['gradient_noise'] == 1e-3
        for key in ('max_slope_ratio', 'max_curvature_ratio'):
            assert number(wide['results']['displacements'][key]) < 1e-2 * number(out['results']['displacements'][key])
        return
    # A requested threshold: refused below the noise, which lies above that of the SCF, and accepted at it.
    text = repr(run(molecule(H2, limits=AT_ONCE), 'noise')['thresholds']['gradient_noise'])
    assert abs(float(text) / natural - 1) < 1e-14
    for key in ('max_force', 'rms_force'):
        for value in ('5e-11', repr(math.nextafter(float(text), 0))):
            message = refuse(molecule(H2, limits={key: value}), 'invalid_input', f'numerics.thresholds.{key}')
            assert message == f'Detected group: Dinfh; The force threshold is below the gradient noise {text}', message
        out = run(molecule(H2, limits={key: text}), 'noise')
        assert out['thresholds'][key] == float(text) and out['input']['numerics']['thresholds'][key] == text
    # The noise follows both thresholds, each as it is applied.
    for limits, wanted in (({'orbital_gradient': '1e-12'}, 2e-12 + natural * 5 / 7), ({'mp2_response': '1e-12'}, 5e-12 + natural * 2 / 7),
                           ({'mp2_response': '1e-3'}, natural)):
        out = run(molecule(H2, limits=AT_ONCE | limits), 'noise')
        assert abs(out['thresholds']['gradient_noise'] / wanted - 1) < 1e-14, limits
    # A default below the noise is raised to it, which needs another constant in every type of this program.
    for value, raised in (('1e-6', ('max_force', 'rms_force')), ('2e-7', ('rms_force',))):
        env = {'MAHOQC_TEST_NOISE': value}
        out = run(molecule(LIH), 'raised', FAULTY, env, harness=False)
        limits, echo = out['thresholds'], out['input']['numerics']['thresholds']
        assert limits['gradient_noise'] == float(value)
        for key, default in (('max_force', 16 * 2**-26), ('rms_force', 8 * 2**-26)):
            assert limits[key] == echo[key] and (limits[key] == float(value) if key in raised
                                                 else abs(limits[key] / default - 1) < 1e-13), (key, limits[key])
        # The same program accepts its echo.
        again = run(json.dumps(out['input']), 'raised', FAULTY, env, harness=False)
        assert all(same(again[k], out[k]) for k in ('results', 'input', 'thresholds'))


def memory():
    """The displaced points run without symmetry and can need more: refused at the reference, before any amplitude."""
    doc = molecule(WATER, core=1)
    phases = [point(run(doc | {'symmetry': {'enabled': on}}, 'memory')).record['memory']['phases'] for on in (True, False)]
    own, displaced = (max(p['minimum_bytes'] for p in x.values()) for x in phases)
    assert own < displaced == phases[1]['energy']['minimum_bytes']
    whom = ' for the displaced points, which run without symmetry'
    for size in (own - 1, own, displaced - 1, displaced):
        given = {'program': FAULTY, 'env': {'MAHOQC_TEST_BYTES': str(size)}}
        if size >= (own if OPTIMIZE else displaced):  # every point of an optimization keeps the symmetry
            run(doc, 'limited', FAULTY, given['env'])
            continue
        # The fault of the energy is not reached.
        given['env']['MAHOQC_TEST_PLANTS'] = '1:energy'
        message = refuse(doc, 'invalid_input', 'mp2.memory_mib', **given)
        phase = 'densities' if size < own else 'energy'
        need, tail = (own, '') if size < own else (displaced, whom)
        assert message == f'Detected group: C2v; {ROLE}MP2 {phase} phase needs at least {need} bytes{tail}', message
    # What every evaluation gets: the controls of the input, and the symmetry for all points of an optimization.
    given = doc | {'mp2': {'frozen_core': 1, 'memory_mib': 77}, 'mp2_gradient': {'max_iterations': 99}}
    _, lines = logged(given, 'log')
    assert len(lines) > 3
    for line in lines:
        assert (line.memory_mib, line.steps, line.later_without_symmetry) == (77, 99, not OPTIMIZE)
        assert line.symmetric == (OPTIMIZE or line.number == 1)
    # In whole MiB, without a planted limit: the fields of the record that depend on it, and nothing else.
    results = [run(doc | {'mp2': {'frozen_core': 1, 'memory_mib': n}}, 'whole')['results'] for n in (1, 4096)]
    for r in results:
        p = r if OPTIMIZE else r['reference']
        mp2, record = (p['final_mp2'], p['final_mp2_gradient']) if OPTIMIZE else (p['mp2'], p['mp2_gradient'])
        del record['memory'], mp2['blocks']['batch_width'], mp2['blocks']['peak_payload_bytes']
    assert same(*results)


# ---- types and whole runs ------------------------------------------------------------------------


def wide_echo(doc):
    """A radius beside the default, which the harness must refuse since the program would refuse it as an input."""
    doc = doc | {'optimization': {'initial_trust_radius': {'value': 1, 'unit': 'bohr'}}}
    tag = exact.parse_scalar_tag(PART + ('-256' if PART == 'mpfr' else ''))
    digits = 34 if PART == 'binary128' else 77
    plain = {key: value for key, value in doc.items() if key != 'mp2'}
    for given in (doc, merged(plain, method={'correlation': 'none'})):
        text = json.dumps(run(given, 'wide'))
        for value in ('0.' + '9' * digits, '1e99999999999999999999'):
            out = jsontext.loads(text)
            out['input']['optimization']['max_trust_radius']['value'] = value
            try:
                tree.expected_echo(harness_case(jsontext.loads(json.dumps(given))), tag, output=out)
            except DocumentError as error:
                assert 'input.optimization.max_trust_radius' in str(error), error
                continue
            raise AssertionError(f'the default radius {value} is accepted')


def types():
    """The scalar types: the first point against the other programs, and all numbers against the log."""
    scalar, method = PART, MORE
    if method == 'rhf':
        doc = molecule(HEH, scalar=scalar, charge=1, basis=None if scalar == 'mpfr' else '6-31g', core=0)
    elif OPTIMIZE:
        doc = molecule(LIH_CATION, method, 2, scalar, charge=1, core=1)
    else:
        doc = molecule(H3, method, 2, scalar, core=1)
    if OPTIMIZE:
        at_once = merged(doc, numerics={'thresholds': AT_ONCE})
        first_against_others(at_once, run(at_once, 'first'), 'first')
        if scalar in WIDE and method == 'rhf':
            wide_echo(at_once)
        if scalar == 'mpfr' and method != 'rhf':
            return  # a whole optimization takes too long with sanitizers
    out, lines = logged(doc, 'log')
    (check_optimization if OPTIMIZE else check_frequencies)(out, lines)
    kind = str if scalar in WIDE else float
    for node in (point(out).energy['mp2_total']['value'], out['thresholds']['gradient_noise'],
                 out['thresholds']['mp2_density'][0]['limit']['value']):
        assert type(node) is kind
    if not OPTIMIZE:
        first_against_others(doc, out, 'first')
    if method != 'rhf':  # a cut in alpha alone
        node = (out['results']['iterations'][1]['mp2']['frozen_active_mixing'] if OPTIMIZE else None)
        assert node is None or (node['alpha'] is not None and node['beta'] is None)


def runs():
    """Optimizations and the frequencies at their final geometries, with symmetry, without, and in a subgroup."""
    atoms, method, spin = (OH, 'uhf', 2) if PART == 'oh' else CASES[PART]
    core = int(MORE or 0)
    controls = ({}, {'enabled': False}, {'subgroup': 'Cs'})
    limits, waves = [], []
    for symmetry in controls:
        doc = molecule(atoms, method, spin, core=core, basis='sto-3g', symmetry=symmetry)
        out = run_with('optimize', doc)
        r = out['results']
        assert r['iterations'][-1]['accepted'] and len(r['iterations']) > 3
        limits.append(number(r['final_energy']['mp2_corrected']))
        place = {'unit': 'bohr', 'atoms': r['final_geometry']['atoms']}
        at_end = run_with('frequencies', doc | {'system': doc['system'] | {'geometry': place}})
        f = at_end['results']
        assert not any('non-stationary' in w for w in at_end['warnings'])
        step = at_end['thresholds'][STEP]
        lightest = min(number(m['mass']) for m in f['masses'])
        # Truncation and forces of the size of the thresholds, as in the test without MP2.
        width = 32 * max(step**2, 16 * math.sqrt(sys.float_info.epsilon))
        assert all(number(f['external_modes'][k]) < width / lightest for k in ('residual_coupling', 'residual_curvature'))
        assert number(f['hessian_asymmetry']) < width
        assert (f['symmetry_defect'] is None) == (symmetry == {'enabled': False})
        assert f['symmetry_defect'] is None or number(f['symmetry_defect']) < width
        assert f['external_modes']['count'] == (5 if len(atoms) == 2 else 6) and f['imaginary_count'] == 0
        waves.append(f['wavenumbers']['values'])
    assert max(limits) - min(limits) < 1e-11
    # Energies and gradients at the start: the same with and without symmetry; not stationary.
    spread = max(max(x) - min(x) for x in zip(*waves))
    assert spread < 0.05, waves  # of the geometries, which agree within the thresholds
    start = run_with('frequencies', molecule(atoms, method, spin, core=core, basis='sto-3g'))
    assert sum('non-stationary' in w for w in start['warnings']) == 1
    print(PART, core, limits[0], waves[0], f'apart by {spread:.1e} 1/cm')


def run_with(name, doc):
    process = call(doc, 'run-' + name, sibling(name))
    out = json.loads(process.stdout)
    assert process.returncode == 0, out.get('error')
    return out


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
    """The harness refuses an output with a missing, an additional or a wrong member in every place that MP2 adds."""
    atoms, method, spin = CASES[PART]
    doc = molecule(atoms, method, spin, core=1)
    text = call(doc, 'harness').stdout
    check(doc, text)
    out, given = jsontext.loads(text), jsontext.loads(json.dumps(doc))
    case, scalar = harness_case(given), exact.parse_scalar_tag('binary64')
    results = ('results',) if OPTIMIZE else ('results', 'reference')
    if OPTIMIZE:
        last = len(out['results']['iterations']) - 1
        places = [('results', 'iterations', i, 'mp2') for i in (0, 1, last)] + [('results', 'final_mp2_gradient'),
                                                                                  ('results', 'final_energy')]
    else:
        places = [('results', 'displacements', 'mp2'), (*results, 'mp2_gradient'), (*results, 'energy')]
    mp2 = (*results, 'final_mp2' if OPTIMIZE else 'mp2')
    places.append(mp2)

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
    assert accepted(lambda document: None)
    big, negative = jsontext.JsonNumber('7e+05'), jsontext.JsonNumber('-3')
    missed, count = [], 0
    for place in places:
        for path, node in leaves(at(out, place)):
            whole = (*place, *path)
            if path[:1] == ('blocks',):  # mp2_checks.py knows of them only that they are there
                continue
            if isinstance(node, jsontext.JsonNumber):
                wrong = [big, negative, None]
            elif isinstance(node, bool):
                wrong = [not node, None, jsontext.JsonNumber('1')]
            elif node is None:
                wrong = [jsontext.JsonNumber('1'), {}]
            elif isinstance(node, str):
                wrong = ['x', None]
            else:
                wrong = [None, [*node, jsontext.JsonNumber('1')]]
            for value in wrong:
                count += 1
                if accepted(put(whole, value)):
                    missed.append(('/'.join(map(str, path)), str(getattr(value, 'text', value))))
            if path:
                def drop(document, whole=whole):
                    del at(document, whole[:-1])[whole[-1]]

                def add(document, whole=whole):
                    parent = at(document, whole[:-1])
                    if isinstance(parent, dict):
                        parent['another'] = big
                    else:
                        parent.append(big)
                count += 2
                if accepted(drop) or accepted(add):
                    missed.append(('/'.join(map(str, path)), 'a member less or more'))
    # What one output cannot tell: how large the numbers without a limit are, among them the energy of the determinant
    # in a row that is not the final one.
    unknown = {(k + '/value', '7e+05') for k in (
        'condition_residual', 'response/max_multiplier', 'density/species_defect/relaxed',
        'density/species_defect/energy_weighted', 'alpha/freeze_gap', 'beta/freeze_gap',
        'reference_checks/fock_coupling/alpha', 'reference_checks/fock_coupling/beta')}
    if method != 'rohf':  # no levels are printed
        unknown |= {(k + '/value', '7e+05') for k in ('alpha/gap', 'beta/gap', 'canonical_defect')}
    unknown |= {('scf_total/value', x) for x in ('7e+05', '-3')} if OPTIMIZE else {
        (k + '/value', '7e+05') for k in ('max_multiplier', 'max_energy_correction', 'max_condition_residual')}
    assert set(missed) <= unknown, sorted(set(missed) - unknown)
    for path, value in (
            (('thresholds', 'gradient_noise'), big), (('thresholds', 'gradient_noise'), jsontext.JsonNumber('1e-10')),
            (('thresholds', 'gradient_noise'), None), (('thresholds', 'energy_resolution'), jsontext.JsonNumber('1e-16')),
            (('thresholds', 'energy_resolution'), jsontext.JsonNumber('1e-8')), (('thresholds', 'mp2_response'), big),
            (('thresholds', 'mp2_density'), []), (('thresholds', 'mp2_density'), None), (('thresholds', 'more'), big),
            (('input', 'mp2_gradient', 'density'), {}), (('input', 'mp2_gradient', 'max_iterations'), big),
            (('input', 'mp2', 'frozen_core'), big), (('input', 'method', 'correlation'), 'none'),
            (('warnings',), []), (('warnings',), out['warnings'] + [CURVATURE]), (('warnings',), out['warnings'] + [SINGULAR]),
            (('warnings',), out['warnings'] + [w for w in out['warnings'] if 'stability of the' in w])) + (
            ((('thresholds', 'max_force'), jsontext.JsonNumber('1e-11')), (('thresholds', 'rms_force'), big),
             (('results', 'iterations', 1, 'energy_change', 'value'), jsontext.JsonNumber('0')),
             (('results', 'iterations', last, 'energy', 'value'), jsontext.JsonNumber('-7.5e+01'))) if OPTIMIZE else ()):
        count += 1
        assert not accepted(put(path, value)), (path, value)
    # Faults that a single check sees: consistent changes in two places, orders, and numbers in their range.
    def number_at(value, *paths):
        def change(document):
            for path in paths:
                at(document, path[:-1])[path[-1]] = jsontext.JsonNumber(value)
        return change

    def last_first(*path):
        def change(document):
            node = at(document, path)
            key = list(node)[-1]
            rest = {k: node.pop(k) for k in list(node) if k != key}
            node.update(rest)
        return change
    def shifted(*places):
        """Both parts of the energy lower by the same number: the sum of their magnitudes stays."""
        def change(document):
            for place in places:
                for key in ('one_electron', 'two_electron'):
                    node = at(document, (*place, key))
                    node['value'] = jsontext.JsonNumber(repr(float(node['value'].text) - 2**-20))
        return change
    record = (*results, 'final_mp2_gradient' if OPTIMIZE else 'mp2_gradient')
    # Parts of the same spin with one sum, one of them positive.
    parts = float(at(out, (*mp2, 'same_spin', 'value')).text)
    single = [last_first(*record), lambda document: (number_at('1e-03', (*mp2, 'alpha_alpha', 'value'))(document),
                                                     number_at(repr(parts - 1e-3), (*mp2, 'beta_beta', 'value'))(document))]
    if OPTIMIZE:
        energies = [('results', 'final_energy'), ('results', 'final_scf', 'energy')]
        single += [number_at('-7.4e+01', (*energies[1], 'total', 'value')),
                   shifted(*energies),
                   last_first('results', 'iterations', 1),
                   number_at('2.5e-07', ('thresholds', 'max_force'), ('input', 'numerics', 'thresholds', 'max_force')),
                   put(('results', 'iterations', 0, 'energy_change'), out['results']['iterations'][1]['energy_change'])]
        # A request below the noise that a program has accepted.
        low = jsontext.loads(json.dumps(merged(doc, numerics={'thresholds': {'max_force': 5e-11}})))
        other = jsontext.loads(text)
        number_at('5e-11', ('thresholds', 'max_force'), ('input', 'numerics', 'thresholds', 'max_force'))(other)
        try:
            tree.expected_echo(harness_case(low), scalar, output=other)
            raise AssertionError('a threshold below the noise is accepted')
        except DocumentError as error:
            assert 'below the noise' in str(error)
    else:
        dropped = [f'Dropped {n} overlap modes' for n in (0, 1)]
        single += [put(('warnings',), out['warnings'] + dropped), last_first('results', 'displacements'),
                   shifted((*results, 'energy')),
                   number_at('700000', ('results', 'displacements', 'mp2', 'total_response_iterations')),
                   *(number_at(str(6 * len(atoms) + k), ('results', 'displacements', 'count')) for k in (-1, 1)),
                   lambda document: (number_at(str(6 * len(atoms) + 1), (
                       'results', 'displacements', 'mp2', 'negative_curvature_points'))(document),
                       document['warnings'].append(CURVATURE))]
    if method == 'rhf':
        single.append(number_at('-1e-03', (*mp2, 'correlation', 'value')))
        single.append(number_at('5e-01', ('results', 'iterations', 1, 'mp2', 'frozen_active_mixing', 'beta', 'value'))
                      if OPTIMIZE else number_at('9', (*mp2, 'alpha', 'active_virtual')))
    for i, change in enumerate(single):
        count += 1
        assert not accepted(change), f'consistent change {i}'
    for name in SCF_KEYS + OWN_KEYS + ['gradient_noise', 'energy_resolution', 'mp2_response_resolution', 'mp2_gap']:
        assert not accepted(lambda document, name=name: document['thresholds'].pop(name)), name
    # The input decides which form is expected.
    for change in (lambda d: d['method'].pop('correlation'), lambda d: d.update(mp2_gradient={'density': {}}),
                   lambda d: d.update(mp2={'other': big})):
        other = jsontext.loads(json.dumps(doc))
        change(other)
        try:
            echo = tree.expected_echo(harness_case(other), scalar, output=out)
        except DocumentError:
            continue
        assert echo != out['input']
    print(f'{count} changed outputs, accepted: {sorted(set(missed))}')
    assert count > 600


MODES = {'keys': keys, 'none': none, 'first': first, 'log': log, 'special': special, 'final': final, 'replay': replay, 'hostile': replay,
         'errors': errors, 'observed': observed, 'noise': noise, 'memory': memory, 'types': types, 'runs': runs,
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
