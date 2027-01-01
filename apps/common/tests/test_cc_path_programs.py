"""M11 part F: mahoqc-optimize and mahoqc-frequencies with CCSD and CCSD(T) as programs: input, echo, output, errors,
warnings.

Arguments: optimize or frequencies, the program, its test version with planted faults and a log of its own
(path_program_faults.hpp), a mode, and the options MAHOQC_ENABLE_BINARY128 and MAHOQC_ENABLE_MPFR. What each mode covers:
docs/verification/cc-gradients.md, "Part F". What does not depend on the method is tested with MP2 (test_path_programs.py).
"""
from array import array
from copy import deepcopy
from fractions import Fraction
from tempfile import TemporaryDirectory
import json
import os
import sys

from path_programs import (AT_ONCE, CURVATURE, FAULTY, H2, HEH, LATER, LIH_CATION, NH2, OPTIMIZE, PROGRAM, ROLE, SINGULAR, SPINS,
                           STEP, WATER, call, check, contents, error_of, exactly, harness_case, jsontext, logged, merged, molecule,
                           number, one_geometry, point, positions, refuse, run, same, sibling, spacing, tree, values)
from mahoqc_regression import exact
from mahoqc_regression.documents import DocumentError

MODE, PART, MORE = (sys.argv[4] + '::').split(':')[:3]  # for example first:rohf
WIDE = {name: flag.upper() in ('ON', 'TRUE', '1') for name, flag in zip(('binary128', 'mpfr'), sys.argv[5:])}
CASES = {'rhf': (WATER, 'rhf', 1), 'uhf': (NH2, 'uhf', 2), 'rohf': (NH2, 'rohf', 2)}
SCF_KEYS = ['overlap_eigenvalue', 'energy_change', 'orbital_gradient', 'symmetry_distance', 'symmetry_arithmetic']
OWN_KEYS = list(AT_ONCE) if OPTIMIZE else [STEP]
THRESHOLDS = ('cc_residual', 'cc_energy_change', 'cc_multipliers', 'cc_response')
LIMITS = AT_ONCE if OPTIMIZE else {}
SOLUTION = ('The coupled-cluster solution was reached from zero amplitudes at every evaluation; no check identifies it '
            'among several solutions or shows that all evaluations follow the same one.')
SPIN = ('spin_squared is that of the reference determinant; the coupled-cluster wave function is in general not a '
        'spin eigenfunction')
# With this start one trial at least is refused for the molecules of CASES.
LONG_STEP = {'optimization': {'initial_hessian_scale': {'value': 0.05, 'unit': 'hartree_per_bohr_squared'},
                              'initial_trust_radius': {'value': 0.5, 'unit': 'bohr'}}}


def with_cc(atoms, *arguments, model='ccsd(t)', **more):
    return molecule(atoms, *arguments, correlation=model, **more)


def one_cc_geometry(doc):
    """The input of mahoqc-cc-gradient for the first geometry."""
    own = one_geometry(doc, ('cc_gradient',))
    given = {k: v for k, v in doc['numerics'].get('thresholds', {}).items() if k in SCF_KEYS or k in THRESHOLDS}
    own['numerics'] = doc['numerics'] | {'thresholds': given}
    own['cc'] = {'model': doc['method']['correlation']} | doc.get('cc', {})
    return own


# ---- input ---------------------------------------------------------------------------------------


def keys():
    """Which keys belong to which value of method.correlation, defaults, echo, and the errors of mahoqc-cc-gradient."""
    h2 = with_cc(H2, limits=LIMITS)
    for correlation in (None, 'none', 'mp2'):
        given = molecule(H2, correlation=correlation)
        for key in ('cc', 'cc_gradient'):
            assert error_of(given | {key: {}}) == (
                'invalid_input', key, error_of(given | {'other': {}})[2].replace('other', key))
        for key in THRESHOLDS:
            assert refuse(merged(given, numerics={'thresholds': {key: 1e-9}}), 'invalid_input', f'numerics.thresholds.{key}')
    for key in ('mp2', 'mp2_gradient'):
        assert error_of(h2 | {key: {}}) == ('invalid_input', key, error_of(h2 | {'other': {}})[2].replace('other', key))
    refuse(merged(h2, numerics={'thresholds': {'mp2_response': 1e-9}}), 'invalid_input', 'numerics.thresholds.mp2_response')
    for name in ('CCSD', 'ccsd(T)', 'ccsdt'):
        refuse(with_cc(H2, model=name), 'invalid_input', 'method.correlation', 'Expected none, mp2, ccsd or ccsd(t)')
    # The model has one name, and matrices belong to one geometry.
    for model in ('ccsd', 'ccsd(t)', 'mp2', 1):
        refuse(merged(h2, cc={'model': model}), 'invalid_input', 'cc.model', 'method.correlation names the model')
    for value in ({}, {'max_order': 1}, 1, None):
        refuse(h2 | {'cc_gradient': {'density': value}}, 'invalid_input', 'cc_gradient.density', 'mahoqc-cc-gradient gives them')
    # The errors of the program for one geometry, one for each key.
    sections = [{'cc': x} for x in (1, {'core': 1}, {'formulation': 'closed'}, {'frozen_core': 2}, {'max_iterations': 1},
                                    {'diis_size': 9}, {'memory_mib': 0})]
    sections += [{'cc_gradient': x} for x in (1, {'steps': 1}, {'max_iterations': 0})]
    sections += [{'numerics': h2['numerics'] | {'thresholds': {key: 0}}} for key in THRESHOLDS]
    for section in sections:
        own = error_of(h2 | section)
        assert own == error_of(one_cc_geometry(h2 | section) if section.get('cc') != 1
                               else one_cc_geometry(h2) | section, sibling('cc-gradient')), (section, own)
        assert 'Evaluation' not in own[2]
    # The order: cc, cc_gradient, thresholds, then the sections of the path.
    own = 'optimization' if OPTIMIZE else 'frequencies'
    for doc, location in ((h2 | {'cc': {'model': 'ccsd', 'frozen_core': 9}, 'cc_gradient': {'max_iterations': 0}}, 'cc.model'),
                          (h2 | {'cc': {'frozen_core': 9}, 'cc_gradient': {'max_iterations': 0}}, 'cc.frozen_core'),
                          (h2 | {'cc_gradient': {'density': {}}, 'numerics': h2['numerics'] | {'thresholds': {'cc_response': 0}}},
                           'cc_gradient.density'),
                          (h2 | {own: {'other': 1}, 'numerics': h2['numerics'] | {'thresholds': {'cc_response': 0}}},
                           'numerics.thresholds.cc_response')):
        refuse(doc, 'invalid_input', location)
    # Defaults, in the echo and in effect; a larger request does not loosen a run.
    plain = run(h2, 'plain')
    echo = plain['input']
    assert echo['cc'] == {'formulation': 'closed_shell', 'frozen_core': 0, 'max_iterations': 100, 'diis_size': 8, 'memory_mib': 512}
    assert echo['cc_gradient'] == {'max_iterations': 200} and echo['method']['correlation'] == 'ccsd(t)'
    limits = echo['numerics']['thresholds']
    assert [k for k in limits if k.startswith('cc_')] == list(THRESHOLDS)
    assert all(limits[k] == plain['thresholds'][k] for k in THRESHOLDS)
    natural = 9 * 8 * sys.float_info.epsilon**0.75
    assert abs(plain['thresholds']['gradient_noise'] / natural - 1) < 1e-14
    loose = run(merged(h2, numerics={'thresholds': LIMITS | dict.fromkeys(THRESHOLDS, '1e-3')}), 'plain')
    assert loose['results'] == plain['results'] and loose['thresholds'] == plain['thresholds']
    assert all(loose['input']['numerics']['thresholds'][k] == '1e-3' for k in THRESHOLDS)
    # Each smaller one is in effect, in the noise too.
    default = plain['thresholds']['cc_residual']
    for key, factor in (('cc_residual', 1), ('cc_multipliers', 1), ('cc_response', 5), ('cc_energy_change', 0)):
        out = run(merged(h2, numerics={'thresholds': LIMITS | {key: '1e-12'}}), 'plain')
        assert out['thresholds'][key] == 1e-12
        assert abs(out['thresholds']['gradient_noise'] - natural - factor * (1e-12 - default)) < 1e-14 * natural


# ---- the first point against the programs for one geometry ---------------------------------------


def first_against_others(doc, out, folder):
    """The first point, which must be the only one of an optimization, bit for bit with mahoqc-cc-gradient."""
    single = run(one_cc_geometry(doc), folder + '-gradient', sibling('cc-gradient'))
    p, r = point(out, 'cc'), single['results']
    assert same(p.cc, r['cc']) and same(p.geometry, r['geometry']) and same(p.gradient, r['gradient'])
    whole = r['cc_gradient']
    raw = (r['cc']['triples'] or r['cc']['ccsd'])['total']
    assert json.dumps(p.energy) == json.dumps(r['energy'] | {'cc_total': raw, 'cc_corrected': whole['corrected_energy']})
    record = deepcopy(p.record)
    assert list(record) == list(whole) + ['gradient_terms'] and same(record.pop('gradient_terms'), r['gradient_terms'])
    assert record['density']['frame'] == (whole['density']['frame'] if OPTIMIZE else None)
    record['density']['frame'] = whole['density']['frame']
    assert json.dumps(record) == json.dumps(whole), 'another record than that of mahoqc-cc-gradient'
    limits, others = out['thresholds'], list(single['thresholds'])
    assert others[5:7] == ['cc_residual', 'cc_energy_change']
    assert list(limits) == others[:7] + OWN_KEYS + others[7:] + ['gradient_noise', 'energy_resolution']
    assert same({k: limits[k] for k in others}, single['thresholds'])
    # Its warnings once, in the same order but for those of the SCF, with the text on the solution for a path at its place.
    own = [SOLUTION if w.startswith('The coupled-cluster solution') else w for w in single['warnings']]
    of_scf = [w for w in own if w.startswith(('Constrained', 'Partial', 'Alternative', 'Dropped'))]
    wanted = [w for w in own if w not in of_scf]
    assert [w for w in out['warnings'] if w in own] == (wanted + of_scf if OPTIMIZE else of_scf + wanted), out['warnings']
    assert wanted[-1] == SOLUTION and out['warnings'].count(SOLUTION) == 1
    assert (SPIN in wanted) == (doc['method']['name'] != 'rhf')
    results = list(out['results'])
    if OPTIMIZE:
        assert results == ['iterations', 'final_geometry', 'final_energy', 'final_gradient', 'symmetry', 'final_cc',
                           'final_cc_gradient', 'final_scf', 'trajectory']
        row, = out['results']['iterations']
        response, steps = whole['response'], whole['multipliers']
        assert row['energy'] == whole['corrected_energy'] and list(row)[-1] == 'cc'
        assert json.dumps(row['cc']) == json.dumps({
            'scf_total': r['energy']['total'], 'total': raw, 'energy_correction': whole['energy_correction']['total'],
            'ccsd_total': r['cc']['ccsd']['total'], 'amplitude_iterations': r['cc']['solver']['iterations'],
            'amplitude_residual': whole['amplitude_residual'], 'multiplier_iterations': steps['iterations'],
            'multiplier_residual': steps['residual'],
            'norms': {'amplitude_singles': r['cc']['amplitudes']['singles_norm'],
                      'amplitude_doubles': r['cc']['amplitudes']['doubles_norm'],
                      'multiplier_singles': steps['singles_norm'], 'multiplier_doubles': steps['doubles_norm']},
            'response_iterations': response['iterations'], 'response_residual': response['residual'],
            'negative_curvature_observed': response['negative_curvature_observed'],
            'near_singular_observed': response['near_singular_observed'],
            'frozen_active_mixing': {'alpha': None, 'beta': None}})
    else:
        assert results[:2] == ['reference', 'masses']
        assert list(out['results']['reference']) == ['geometry', 'energy', 'gradient', 'cc', 'cc_gradient', 'symmetry']


def first():
    atoms, method, spin = CASES[PART]
    for model, core, symmetry in (('ccsd', 0, {}), ('ccsd(t)', 1, {}), ('ccsd(t)', 1, {'enabled': False})):
        doc = with_cc(atoms, method, spin, model=model, core=core, symmetry=symmetry, limits=LIMITS)
        first_against_others(doc, run(doc, 'first'), 'first')


# ---- every number against a log ------------------------------------------------------------------


def of_solution(line):
    return [(line.ccsd_total, 'ccsd_total'), (line.amplitude_residual, 'amplitude_residual'),
            (line.multiplier_residual, 'multiplier_residual')]


def check_point(out, line, e):
    p, limits = point(out, 'cc'), out['thresholds']
    record = p.record
    for node, wanted in ((p.energy['total'], line.scf_total), (p.energy['cc_total'], line.total),
                         (p.energy['cc_corrected'], line.corrected), (record['corrected_energy'], line.corrected),
                         (record['energy_correction']['total'], line.energy_correction),
                         (record['amplitude_residual'], line.amplitude_residual),
                         (record['condition_residual'], line.condition_residual),
                         (record['response']['residual'], line.response_residual),
                         (record['response']['max_multiplier'], line.max_multiplier)):
        assert exactly(node) == wanted
    assert values(p.gradient) == line.gradient and positions(p.geometry) == line.position
    # 16 e max(1, S), S from the energies, <lambda, Omega> and the magnitudes of the terms of the correction.
    scale = max(1, line.other_magnitudes + line.correction_magnitude)
    assert abs(exactly(limits['energy_resolution']) - 16 * e * scale) <= 64 * e * e * scale
    # The thresholds that every evaluation got are those of the output.
    for key in THRESHOLDS:
        assert exactly(limits[key]) == getattr(line, key), key


def check_mixing(node, own, e):
    assert (node is None) == (own is None)
    assert own is None or abs(exactly(node)**2 - own**2) <= 2**14 * e


def check_optimization(out, lines):
    e, accepted, path = spacing(out), None, []
    rows = out['results']['iterations']
    assert [row['iteration'] for row in rows] == [line.number for line in lines] == list(range(1, len(rows) + 1))
    for row, line in zip(rows, lines):
        m = row['cc']
        assert line.start == accepted, 'another start than the last accepted point'
        for wanted, node in [(line.corrected, row['energy']), (line.scf_total, m['scf_total']), (line.total, m['total']),
                             (line.energy_correction, m['energy_correction']),
                             (line.response_residual, m['response_residual'])] + [(x, m[k]) for x, k in of_solution(line)]:
            assert (node is None) == (wanted is None)
            assert node is None or exactly(node) == wanted and node['unit'] == 'hartree'
        assert [m[f'{k}_iterations'] for k in ('amplitude', 'multiplier', 'response')] == [
            line.amplitude_iterations, line.multiplier_iterations, line.response_iterations]
        assert [exactly(x) for x in m['norms'].values()] == line.amplitude_norms + line.multiplier_norms
        assert (m['negative_curvature_observed'], m['near_singular_observed']) == (line.negative, line.singular)
        for s, spin in enumerate(SPINS):
            check_mixing(m['frozen_active_mixing'][spin], line.mixing[s], e)
        if row['accepted']:
            accepted = line.number
            path += map(float, line.position)
    check_point(out, lines[accepted - 1], e)
    if out['input']['numerics']['scalar_type'] == 'binary64':
        with open('log/' + out['results']['trajectory']['file'], 'rb') as file:
            assert list(array('d', file.read())) == path


def check_frequencies(out, lines):
    r, e = out['results'], spacing(out)
    assert len(lines) == 6 * len(r['masses']) + 1 and all(x.start == (None if x.number == 1 else 1) for x in lines)
    check_point(out, lines[0], e)
    m, start, later = r['displacements']['cc'], lines[0], lines[1:]
    assert list(m) == ['total_amplitude_iterations', 'max_amplitude_residual', 'total_multiplier_iterations',
                       'max_multiplier_residual', 'max_norm_changes', 'total_response_iterations', 'max_response_residual',
                       'max_multiplier', 'max_energy_correction', 'max_condition_residual', 'max_frozen_active_mixing',
                       'negative_curvature_points', 'near_singular_points']
    for key in ('amplitude_iterations', 'multiplier_iterations', 'response_iterations'):
        assert m[f'total_{key}'] == sum(getattr(x, key) for x in later), key
    for key, wanted in (('amplitude_residual', [x.amplitude_residual for x in later]),
                        ('multiplier_residual', [x.multiplier_residual or 0 for x in later]),
                        ('response_residual', [x.response_residual for x in later]),
                        ('multiplier', [x.max_multiplier for x in later]),
                        ('energy_correction', [abs(x.energy_correction) for x in later]),
                        ('condition_residual', [x.condition_residual for x in later])):
        assert exactly(m[f'max_{key}']) == max(wanted), key
    norms = [x.amplitude_norms + x.multiplier_norms for x in (start, *later)]
    for node, first_norm, *others in zip(m['max_norm_changes'].values(), *norms, strict=True):
        assert abs(exactly(node) - max(abs(x - first_norm) for x in others)) <= 2 * e * max(first_norm, *others)
    own = [x for line in later for x in line.mixing if x is not None]
    check_mixing(m['max_frozen_active_mixing'], max(own, default=None), e)


def check_log(out, lines):
    (check_optimization if OPTIMIZE else check_frequencies)(out, lines)


def log():
    """Every number of an output that belongs to the path against a second calculation of the test program."""
    atoms, method, spin = CASES[PART]
    doc = with_cc(atoms, method, spin, core=1)
    if OPTIMIZE:
        doc |= LONG_STEP
    out, lines = logged(doc, 'log')
    check_log(out, lines)
    if OPTIMIZE:
        assert not all(row['accepted'] for row in out['results']['iterations']), 'no trial was refused'
    # One plan for all points, though the displaced ones run without symmetry; one model; one text on the solution.
    assert all(line.symmetric == (OPTIMIZE or line.number == 1) for line in lines)
    peak = point(out, 'cc').record['memory']['peak_bytes']
    assert {(line.triples, line.peak_bytes) for line in lines} == {(True, peak)}
    assert out['warnings'].count(SOLUTION) == 1 and len(set(out['warnings'])) == len(out['warnings'])


def special():
    """No excitation, all electrons frozen, no triple: members and nulls."""
    for name, doc in (('atom', with_cc([('He', [0, 0, 0])], basis='sto-3g', limits=LIMITS)),
                      ('frozen', with_cc(HEH, charge=1, core=1, limits=LIMITS)), ('pair', with_cc(HEH, charge=1, limits=LIMITS))):
        out, lines = logged(doc, 'log')
        check_log(out, lines)
        first_against_others(doc, run(doc, name), name)
        record = point(out, 'cc').record
        assert (record['multipliers']['residual'] is None) == (name != 'pair')
        assert record['triples']['smallest_denominator'] is None


# ---- echo and replay -----------------------------------------------------------------------------


def replay():
    """The echo is an input of the same program and gives the same bits; an output is no restart source."""
    doc = with_cc(LIH_CATION, 'rohf', 2, charge=1, core=1, limits=LIMITS | {'cc_multipliers': '0.90e-11'},
                  cc_gradient={'max_iterations': 77})
    doc['cc'] |= {'max_iterations': 99, 'diis_size': 6}
    out = run(doc, 'one')
    again = run(json.dumps(out['input']), 'two')
    assert all(same(again[k], out[k]) for k in ('input', 'thresholds', 'results', 'warnings'))
    assert contents('one') == contents('two')
    with open('one/own.json', 'w') as file:
        json.dump(out, file)
    doc['method']['guess'] = {'kind': 'restart', 'file': '../one/own.json'}
    refuse(doc, 'invalid_input', 'method.guess.file', 'Restart source')


# ---- errors and warnings -------------------------------------------------------------------------

FAULTS = [('reference', 'numerical_failure', None, 'SCF orbital gradient'),
          ('memory', 'invalid_input', 'cc.memory_mib', 'and the limit is 1'),
          ('amplitudes', 'not_converged', None, 'CCSD did not converge after 2 evaluations'),
          ('triples', 'numerical_failure', None, 'planted: two energies of the triples'),
          ('multipliers', 'not_converged', None, 'CC multipliers did not converge after 1 evaluation'),
          ('check', 'numerical_failure', None, 'CC density check'),
          ('response', 'not_converged', None, 'Orbital response'),
          ('contraction', 'numerical_failure', None, 'overlap term of the gradient is not finite'),
          ('scale', 'numerical_failure', None, 'CC path: nonfinite scale of the energy')]


def failing(doc, plants, kind, location, text, prefix):
    """An error with exactly one prefix, that of its evaluation, directly after the group."""
    message = refuse(doc, kind, location, text, FAULTY, {'MAHOQC_TEST_PLANTS': plants})
    assert message.startswith('Detected group: C2v; ' + prefix) and message.count('Evaluation') == 1, message
    return message


def errors():
    """The errors of the common run at the first and at the second evaluation, of two the first one of the order; an
    exchange of frozen and active orbitals between the plan and the amplitudes."""
    nh2 = with_cc(NH2, 'rohf', 2, core=1)
    number, prefix = (1, ROLE) if PART == 'first' else (2, LATER)
    for one, two in zip(FAULTS, FAULTS[1:] + FAULTS[-1:]):
        failing(nh2, f'{number}:{one[0]} {two[0]}', *one[1:], prefix)
    if PART == 'first':
        message = refuse(merged(nh2, method={'max_iterations': 2}), 'not_converged', None, 'SCF did not converge')
        assert message.startswith('Detected group: C2v; ' + ROLE + 'SCF')
        return
    text = 'Frozen and active orbitals of spin beta were exchanged (overlap '
    failing(nh2, '1:swap-beta;2:', 'numerical_failure', None, text, LATER)
    failing(nh2, '1:swap-beta;2:memory', *FAULTS[1][1:], LATER)
    failing(nh2, '1:swap-beta;2:amplitudes', 'numerical_failure', None, text, LATER)


def observed():
    """The texts of all evaluations once, in the order of their first appearance, after those that every point has."""
    doc = with_cc(NH2, 'uhf', 2, core=1)
    static = [SPIN, 'stability of the UHF solution was not tested']
    for plants, wanted in (({}, [SOLUTION]), ({1: 'singular', 3: 'negative'}, [SINGULAR, SOLUTION, CURVATURE]),
                           ({2: 'negative singular'}, [SOLUTION, CURVATURE, SINGULAR])):
        everything = ';'.join(f'{n}:{plants.get(n, "")}' for n in range(1, 40))
        out = run(doc, 'planted', FAULTY, {'MAHOQC_TEST_PLANTS': everything})
        assert [w for w in out['warnings'] if w in (*static, SOLUTION, CURVATURE, SINGULAR)] == static + wanted
        if OPTIMIZE:
            flags = [[row['cc'][k] for k in ('negative_curvature_observed', 'near_singular_observed')]
                     for row in out['results']['iterations']]
            assert flags == [[k in plants.get(n, '') for k in ('negative', 'singular')] for n in range(1, len(flags) + 1)]
        else:
            m = out['results']['displacements']['cc']
            assert [m['negative_curvature_points'], m['near_singular_points']] == [
                sum(k in x for n, x in plants.items() if n > 1) for k in ('negative', 'singular')]


# ---- noise and memory ----------------------------------------------------------------------------


def floors():
    """The forces against the noise before and after the first SCF. In binary32 with 16 orbitals the defaults of
    cc_residual and cc_multipliers are above their first terms."""
    e = 2.0**-23
    least, by_rank = 8 * e**0.75, 32 * e * 16
    assert least < by_rank
    before, after = 9 * least, 7 * least + 2 * by_rank
    shells = [{'atom': i, 'angular_momentum': k, 'exponents': [x], 'coefficients': [1]}
              for i in (0, 1) for k in (0, 1) for x in (1.2, 0.3)]
    doc = with_cc(H2, scalar='binary32', basis={'shells': shells}, model='ccsd')

    def limited(**more):
        return merged(doc, numerics={'thresholds': more})
    if not OPTIMIZE:  # no floor, and the noise of the rank for the gates
        out = run(limited(cc_multipliers='1e-5'), 'noise')
        assert abs(out['thresholds']['gradient_noise'] / (7 * least + by_rank + 1e-5) - 1) < 1e-6
        return
    text = 'The force threshold is below the gradient noise '
    message = refuse(limited(max_force=0.99 * before, max_displacement='x'), 'invalid_input', 'numerics.thresholds.max_force')
    assert abs(float(message.split(text)[1]) / before - 1) < 1e-6 and 'Evaluation' not in message
    between = (before + after) / 2
    # Reached after the SCF, which a planted fault of the first evaluation does not change.
    for env in (None, {'MAHOQC_TEST_PLANTS': '1:reference'}):
        for key in ('max_force', 'rms_force'):
            message = refuse(limited(**{key: between}), 'invalid_input', f'numerics.thresholds.{key}',
                             program=FAULTY if env else PROGRAM, env=env)
            assert abs(float(message.split(text)[1]) / after - 1) < 1e-6 and 'Evaluation' not in message, message
    # The SCF comes between both: with one step it ends the run of the second kind and not of the first.
    short = {'method': doc['method'] | {'max_iterations': 2}}
    refuse(limited(max_force=0.99 * before) | short, 'invalid_input', 'numerics.thresholds.max_force')
    refuse(limited(max_force=between) | short, 'not_converged', None, 'SCF did not converge')
    # A request between them is accepted if both residuals are requested below their first terms.
    low = {'max_force': 1, 'rms_force': 1, 'max_displacement': 1, 'rms_displacement': 1, 'cc_residual': '4e-5',
           'cc_multipliers': '4e-5'}
    out = run(limited(**low), 'low')
    assert abs(out['thresholds']['gradient_noise'] / (7 * least + 8e-5) - 1) < 1e-6
    run(limited(**(low | {'max_force': 7 * least + 8.001e-5})), 'low')
    # Defaults: that of the largest force is above the noise before the SCF and below it afterwards, for a noise that is
    # planted 11.8 times as large; thresholds and echo have the raised value, and the program accepts its echo.
    env = {'MAHOQC_TEST_NOISE_FACTOR': '11.8'}
    default = 16 * e**0.5
    assert 11.8 * before < default < 11.8 * after
    more = {'max_displacement': 1, 'rms_displacement': 1}
    near = merged(doc, numerics={'thresholds': more}, optimization={'max_iterations': 40})
    out = run(near, 'raised', FAULTY, env, harness=False)
    limits, echo = out['thresholds'], out['input']['numerics']['thresholds']
    for key in ('max_force', 'rms_force'):
        assert limits[key] == echo[key] == limits['gradient_noise'] and abs(limits[key] / (11.8 * after) - 1) < 1e-6, key
    again = run(json.dumps(out['input']), 'raised', FAULTY, env, harness=False)
    assert all(same(again[k], out[k]) for k in ('results', 'input', 'thresholds'))


def memory():
    """The plan of evaluation 1 is that of all points, with symmetry and without; one byte less is refused there."""
    doc = with_cc(WATER, core=1)
    plans = [point(run(doc | {'symmetry': {'enabled': on}}, 'memory'), 'cc').record['memory'] for on in (True, False)]
    assert plans[0] == plans[1]
    peak = plans[0]['peak_bytes']
    run(doc, 'limited', FAULTY, {'MAHOQC_TEST_BYTES': str(peak)}, harness=False)
    message = refuse(doc, 'invalid_input', 'cc.memory_mib', program=FAULTY, env={
        'MAHOQC_TEST_BYTES': str(peak - 1), 'MAHOQC_TEST_PLANTS': '1:amplitudes'})
    phase = next(k for k, v in plans[0]['phases'].items() if v == peak)
    wanted = f'Detected group: C2v; {ROLE}CC {phase} phase needs {peak} bytes and the limit is {peak - 1}'
    assert message == wanted, message


# ---- types ---------------------------------------------------------------------------------------


def types():
    """The scalar types: the first point against the program for one geometry, and all numbers against the log."""
    if MORE == 'rhf':
        doc = with_cc(H2, scalar=PART, model='ccsd')
    else:
        doc = with_cc(LIH_CATION, MORE, 2, scalar=PART, charge=1, core=1)
    at_once = merged(doc, numerics={'thresholds': LIMITS})
    if OPTIMIZE:
        first_against_others(at_once, run(at_once, 'first'), 'first')
        if PART == 'mpfr' and MORE != 'rhf':
            return  # a whole optimization takes too long with sanitizers
    out, lines = logged(doc, 'log')
    check_log(out, lines)
    if not OPTIMIZE:
        first_against_others(doc, out, 'first')
    assert type(out['thresholds']['gradient_noise']) is (str if PART in WIDE else float)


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
    """The harness refuses an output with a missing, an additional or a wrong member in every place that belongs to the
    path. The records of one geometry are changed in the test of mahoqc-cc-gradient."""
    doc = with_cc(WATER, core=1)
    text = call(doc, 'harness').stdout
    out = json.loads(text)
    case, scalar = harness_case(jsontext.loads(json.dumps(doc))), exact.parse_scalar_tag('binary64')
    check(doc, text)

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
    last = len(out['results']['iterations']) - 1 if OPTIMIZE else 0
    places = [('results', 'iterations', i, 'cc') for i in (1, last)] + [('results', 'final_energy')] if OPTIMIZE else [
        ('results', 'displacements', 'cc'), ('results', 'reference', 'energy')]
    missed, tried = set(), 0
    for place in places:
        for path, node in leaves(at(out, place)):
            wrong = [not node, None] if isinstance(node, bool) else [big, negative, None] if isinstance(node, (int, float)) \
                else ['x', None]
            changes = [(str(getattr(x, 'text', x)), put((*place, *path), x)) for x in wrong]
            changes += [('less', lambda d, w=(*place, *path): at(d, w[:-1]).pop(w[-1])),
                        ('more', lambda d, w=(*place, *path): at(d, w[:-1]).update(another=big))]
            tried += len(changes)
            missed |= {('/'.join(map(str, path)), name) for name, change in changes if accepted(change)}
    # What one output cannot tell: how large numbers without a limit are.
    norms = [f'{kind}/{a}_{b}' for kind in ('norms', 'max_norm_changes') for a in ('amplitude', 'multiplier')
             for b in ('singles', 'doubles')]
    unknown = {(k, '7e+05') for k in norms} | {(f'{k}/value', x) for k in ('scf_total', 'ccsd_total') for x in ('7e+05', '-3')} | {
        (f'{k}/value', '7e+05') for k in ('max_multiplier', 'max_energy_correction', 'max_condition_residual')}
    assert missed <= unknown, sorted(missed - unknown)
    for path, value in ((('thresholds', 'gradient_noise'), big), (('thresholds', 'energy_resolution'), jsontext.JsonNumber('1e-16')),
                        (('thresholds', 'cc_multipliers'), jsontext.JsonNumber('1e-12')), (('thresholds', 'cc_density'), []),
                        (('input', 'cc', 'model'), 'ccsd(t)'), (('input', 'cc_gradient', 'density'), {}),
                        (('input', 'method', 'correlation'), 'ccsd'),
                        (('warnings',), [w for w in out['warnings'] if w != SOLUTION]),
                        (('warnings',), out['warnings'] + [SOLUTION]), (('warnings',), out['warnings'] + [CURVATURE])):
        tried += 1
        assert not accepted(put(path, value)), (path, value)
    # Lost evaluations: a row without any, and sums of the displaced points that are zero or less than one for each point.
    zero, changes = jsontext.JsonNumber('0'), []
    if OPTIMIZE:
        nothing = {'amplitude_iterations': zero, 'multiplier_iterations': zero, 'multiplier_residual': None,
                   'amplitude_residual': {'value': jsontext.JsonNumber('0.0'), 'unit': 'hartree'}}
        changes = [lambda d: at(d, places[0]).update(nothing)]
    else:
        few = jsontext.JsonNumber(str(out['results']['displacements']['count'] - 1))
        changes = [put((*places[0], f'total_{kind}_iterations'), x) for kind in ('amplitude', 'multiplier') for x in (zero, few)]
    assert not any(map(accepted, changes)), 'lost evaluations'
    print(f'{tried + len(changes)} changed outputs, accepted: {sorted(missed)}')


MODES = {'keys': keys, 'first': first, 'log': log, 'special': special, 'replay': replay, 'errors': errors, 'observed': observed,
         'floors': floors, 'memory': memory, 'types': types, 'harness': harness}
if __name__ == '__main__':
    with TemporaryDirectory() as scratch:
        os.chdir(scratch)
        MODES[MODE]()
        os.chdir('/')
