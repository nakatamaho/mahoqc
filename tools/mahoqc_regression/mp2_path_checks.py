"""M10 part E: the members that `mahoqc-optimize` and `mahoqc-frequencies` have with MP2.

docs/design/regression-harness.md, "MP2 path checks", states what is checked within one output. The
records of the final or reference point are those of `mahoqc-mp2-gradient` and are checked by
mp2_checks.py and mp2_gradient_checks.py.
"""

import re
from fractions import Fraction

from . import cc_checks, mp2_checks, mp2_gradient_checks
from .cc_checks import SPINS, count, energy, members, positive, real
from .documents import DocumentError, integer_value
from .exact import NumberError
from .jsontext import JsonNumber
from .mp2_gradient_checks import near, quantity

PROGRAMS = ('mahoqc-optimize', 'mahoqc-frequencies')
CURVATURE = ('Negative curvature was observed in the response equation at one or more evaluations. Inspect the flags of '
             'the final or reference point separately; optimization lists the flags by row and frequencies counts the '
             'observations at displaced points. Stability was not tested.')
SINGULAR = ('The response appears nearly singular at one or more evaluations. Relaxed density matrices and natural '
            'occupations may be nonunique or inaccurate there. A small residual does not establish the accuracy of the '
            'forces.')
FLAGS = {'negative_curvature_observed': CURVATURE, 'near_singular_observed': SINGULAR}
ENERGIES = ('total', 'one_electron', 'two_electron', 'nuclear_repulsion')
ROW = ('scf_total', 'total', 'energy_correction', 'response_iterations', 'response_residual', *FLAGS,
       'frozen_active_mixing')
DISPLACED = ('total_response_iterations', 'max_response_residual', 'max_multiplier', 'max_energy_correction',
             'max_condition_residual', 'max_frozen_active_mixing', 'negative_curvature_points', 'near_singular_points')


def require(ok, message):
    if not ok:
        raise DocumentError([f'MP2 path: {message}'])


def asks_for_mp2(program, document):
    """Whether the input of this program selects MP2; everything else is an input of M5."""
    method = document.get('method')
    return program in PROGRAMS and isinstance(method, dict) and method.get('correlation') == 'mp2'


def echo(controls):
    """The object `mp2_gradient` with its default; `density` is refused and never inserted."""
    if not isinstance(controls, dict) or not controls.keys() <= {'max_iterations'}:
        raise DocumentError(['Invalid mp2_gradient controls'])
    return {'max_iterations': JsonNumber('200')} | controls


def mp2_member(program, results):
    """`results.mp2` of a program for one geometry."""
    return results['final_mp2'] if program == 'mahoqc-optimize' else results['reference']['mp2']


def one_point(program, document):
    """The point of the output in the form of mahoqc-mp2-gradient with order one."""
    results = document['results']
    if program == 'mahoqc-optimize':
        point, whole = results, results['final_mp2_gradient']
        energies, places = results['final_energy'], results['final_geometry']
        gradient, scf = results['final_gradient'], results['final_scf']
        mp2, counts, space = results['final_mp2'], scf['electron_counts'], scf['orthogonalization']
        require({k: energies[k] for k in ENERGIES} == scf['energy'], 'final_energy is not that of final_scf')
    else:
        point, whole = results['reference'], results['reference']['mp2_gradient']
        energies, places, gradient, mp2 = (point[k] for k in ('energy', 'geometry', 'gradient', 'mp2'))
        # The program writes no orbitals: the numbers of the electrons and of the functions from what it does write.
        spins = {s: [len(mp2[s]['frozen']) + count(mp2[s]['active_occupied'], s), count(mp2[s]['active_virtual'], s)]
                 for s in SPINS}
        ranks = {sum(x) for x in spins.values()}
        require(len(ranks) == 1, 'the spins have different numbers of orbitals')
        dropped = [int(m[1]) for w in document['warnings'] if (m := re.fullmatch(r'Dropped (\d+) overlap modes', w))]
        require(len(dropped) <= 1, 'two numbers of dropped modes')
        dropped, rank = sum(dropped), ranks.pop()
        counts = {f'n_{s}': JsonNumber(str(x[0])) for s, x in spins.items()}
        space = {'ao_count': JsonNumber(str(rank + dropped)), 'retained_count': JsonNumber(str(rank)),
                 'dropped_count': JsonNumber(str(dropped))}
    members(energies, (*ENERGIES, 'mp2_total', 'mp2_corrected'), 'the energies of the point')
    require(energies['mp2_total'] == mp2['total'] and energies['mp2_corrected'] == whole['corrected_energy'],
            'mp2_total or mp2_corrected is another number than that of the records')
    require(list(whole)[-1] == 'gradient_terms', 'gradient_terms is not the last member')
    record = {k: v for k, v in whole.items() if k != 'gradient_terms'}
    record['density'] = dict(record['density'])
    if program == 'mahoqc-frequencies':
        require(record['density']['frame'] is None, 'a frame without coefficients')
        method = document['input']['method']['name']
        record['density']['frame'] = {s: f'coefficients_{s if method == "uhf" else "spatial"}' for s in SPINS} | {
            'orbitals': space['retained_count']}
    # The texts of a path stand for all evaluations; the checks below compare them. Here those of the point.
    warnings = [w for w in document['warnings'] if w not in FLAGS.values()] + [
        text for key, text in mp2_gradient_checks.OBSERVATIONS.items() if record['response'][key] is True]
    controls = document['input']['mp2_gradient'] | {'density': {'max_order': JsonNumber('1'), 'write': []}}
    return {
        'input': document['input'] | {'mp2_gradient': controls},
        'thresholds': {k: v for k, v in document['thresholds'].items() if k not in ('gradient_noise', 'energy_resolution')},
        'warnings': warnings,
        'results': {'energy': {k: energies[k] for k in ENERGIES}, 'mp2': mp2, 'geometry': places, 'gradient': gradient,
                    'gradient_terms': whole['gradient_terms'], 'electron_counts': counts, 'orthogonalization': space,
                    'mp2_gradient': record}}


def check_thresholds(program, document, point, supplied, scalar):
    """The noise, the floors that it raises, and the resolution of the energies."""
    thresholds = document['thresholds']
    e = Fraction(2)**(1 - scalar.precision_bits)
    noise = real(thresholds['gradient_noise'], 'gradient_noise', scalar)
    # Both thresholds as they are applied, with the factors of docs/design/mp2-gradients.md, "Scale of the noise".
    wanted = (2 * real(thresholds['mp2_orbital_gradient'], 'mp2_orbital_gradient', scalar)
              + 5 * real(thresholds['mp2_response'], 'mp2_response', scalar))
    require(abs(noise - wanted) <= 4 * e * wanted, 'gradient_noise is not that of the thresholds')
    if program == 'mahoqc-optimize':
        for key, factor in (('max_force', 16), ('rms_force', 8)):
            value = real(thresholds[key], key, scalar)
            require(value >= noise, f'{key} is below the noise')
            if key not in supplied:
                # The square of factor e^(1/2), which the program forms as exp(x).
                default = factor**2 * e
                require(value == noise if default < noise**2 else
                        abs(value**2 - default) <= 8 * scalar.precision_bits * e * default, f'{key} is not its default')
    # |E_1| + |E_2| + E_nuc + |E_SS| + |E_OS| + |E_S| and the terms of the correction, which are not printed: their sum
    # is not below the correction and not above twice the number of unknowns times both largest factors (RSP-EQ-011). Eight
    # in place of two leaves room for rounding.
    results = point['results']
    mp2, record = results['mp2'], results['mp2_gradient']
    parts = [energy(results['energy'][k], k, scalar) for k in ENERGIES[1:]]
    parts += [energy(mp2[k], k, scalar) for k in ('same_spin', 'opposite_spin', 'singles') if k in mp2]
    least = sum(map(abs, parts))
    response = record['response']
    most = least + 8 * integer_value(response['unknowns']) * real(response['max_multiplier']['value'], 'max_multiplier', scalar) \
        * energy(record['condition_residual'], 'condition_residual', scalar)
    least += abs(energy(record['energy_correction'], 'energy_correction', scalar))
    found = real(thresholds['energy_resolution'], 'energy_resolution', scalar) / (16 * e)
    width = 32 * e * max(1, least)
    require(max(1, least) - width <= found <= max(1, most) + width, 'energy_resolution is not that of the scale')


def check_energies(point, scalar):
    """The sums, signs and orbitals that mp2_checks.py tests for ROHF alone."""
    results, e = point['results'], Fraction(2)**(1 - scalar.precision_bits)
    total, *parts = (energy(results['energy'][k], k, scalar) for k in ENERGIES)
    require(near(total, *parts, e=e), 'the parts of the energy of the determinant')
    mp2 = results['mp2']
    value = {k: energy(mp2[k], k, scalar) for k in (*mp2_checks.DOUBLES, 'correlation', 'total', 'canonical_defect')}
    singles = energy(mp2['singles'], 'singles', scalar) if 'singles' in mp2 else 0
    require(near(value['total'], total, value['correlation'], e=e), 'the total energy')
    require(near(value['same_spin'], value['alpha_alpha'], value['beta_beta'], e=e), 'the parts of same_spin')
    require(near(value['correlation'], value['same_spin'], value['opposite_spin'], singles, e=e),
            'the parts of the correlation energy')
    require(all(value[k] <= 0 for k in mp2_checks.DOUBLES), 'a part of the correlation energy is positive')
    require(value['canonical_defect'] >= 0, 'canonical_defect is negative')
    cc_checks.check_orbitals(mp2, results, integer_value(point['input']['mp2']['frozen_core']),
                             positive(point['thresholds']['mp2_gap'], 'mp2_gap', scalar), scalar)


def check_mixing(node, cut, scalar, what):
    """A mixing that was accepted, null without a cut."""
    require((node is not None) == cut, f'{what}: null or not')
    if cut:
        value = quantity(node, 'dimensionless', scalar, what)
        # Above 1/sqrt(2) in the arithmetic of the program is an exchange.
        require(0 <= value and value**2 <= Fraction(1, 2) + Fraction(8, 2**scalar.precision_bits), f'{what} is an exchange')
        return value
    return None


def cuts(point):
    """The spins with frozen and active occupied orbitals."""
    mp2 = point['results']['mp2']
    return {s: bool(mp2[s]['frozen']) and count(mp2[s]['active_occupied'], s) > 0 for s in SPINS}


def check_rows(document, point, scalar):
    """The rows of an optimization against each other and the last accepted one against the final point."""
    results, e = document['results'], Fraction(2)**(1 - scalar.precision_bits)
    limit = integer_value(document['input']['mp2_gradient']['max_iterations'])
    threshold = real(document['thresholds']['mp2_response'], 'mp2_response', scalar)
    cut, accepted, last = cuts(point), None, None
    for i, row in enumerate(results['iterations']):
        what = f'row {i + 1}'
        require(list(row)[-1] == 'mp2', f'{what}: mp2 is not the last member')
        record = row['mp2']
        members(record, ROW, f'{what}: mp2')
        value = {k: energy(record[k], k, scalar) for k in ('scf_total', 'total', 'energy_correction', 'response_residual')}
        corrected = energy(row['energy'], 'energy', scalar)
        require(near(corrected, value['total'], value['energy_correction'], e=e), f'{what}: the corrected energy')
        steps = count(record['response_iterations'], 'response_iterations')
        require(steps <= limit and 0 <= value['response_residual'] <= threshold, f'{what}: the response')
        require(all(isinstance(record[k], bool) for k in FLAGS), f'{what}: the observations')
        mixing = record['frozen_active_mixing']
        members(mixing, SPINS, f'{what}: frozen_active_mixing')
        for s in SPINS:
            check_mixing(mixing[s], i > 0 and cut[s], scalar, f'{what}: mixing of {s}')
        if document['input']['method']['name'] == 'rhf':
            require(mixing['alpha'] == mixing['beta'], f'{what}: two mixings of a closed shell')
        if accepted is None:
            require(row['energy_change'] is None, f'{what}: a change of the energy')
        else:
            change = energy(row['energy_change'], 'energy_change', scalar)
            require(abs(change - (corrected - accepted)) <= 2 * e * max(abs(corrected), abs(accepted)), f'{what}: energy_change')
        if row['accepted'] is True:
            accepted, last = corrected, row
    final = point['results']
    record, response = last['mp2'], final['mp2_gradient']['response']
    require(last['energy'] == final['mp2_gradient']['corrected_energy'] and record['total'] == final['mp2']['total']
            and record['scf_total'] == final['energy']['total']
            and record['energy_correction'] == final['mp2_gradient']['energy_correction']
            and record['response_iterations'] == response['iterations'] and record['response_residual'] == response['residual']
            and all(record[k] == response[k] for k in FLAGS), 'the final point is not the last accepted row')
    for key, text in FLAGS.items():
        require(document['warnings'].count(text) == int(any(row['mp2'][key] for row in results['iterations'])),
                f'{key} and its warning')


def check_displacements(document, point, scalar):
    """Numbers over the displaced points."""
    displaced = document['results']['displacements']
    require(list(displaced)[-1] == 'mp2', 'displacements: mp2 is not the last member')
    record, points = displaced['mp2'], count(displaced['count'], 'count')
    members(record, DISPLACED, 'displacements.mp2')
    require(points == 6 * len(point['results']['geometry']['atoms']), 'the number of displaced points')
    limit = integer_value(document['input']['mp2_gradient']['max_iterations'])
    require(count(record['total_response_iterations'], 'total_response_iterations') <= points * limit, 'the steps of the response')
    for key, unit in (('max_response_residual', 'hartree'), ('max_multiplier', 'dimensionless'),
                      ('max_energy_correction', 'hartree'), ('max_condition_residual', 'hartree')):
        require(quantity(record[key], unit, scalar, key) >= 0, f'{key} is negative')
    threshold = real(document['thresholds']['mp2_response'], 'mp2_response', scalar)
    require(energy(record['max_response_residual'], 'max_response_residual', scalar) <= threshold, 'max_response_residual')
    check_mixing(record['max_frozen_active_mixing'], any(cuts(point).values()), scalar, 'max_frozen_active_mixing')
    response = point['results']['mp2_gradient']['response']
    for (key, text), name in zip(FLAGS.items(), ('negative_curvature_points', 'near_singular_points')):
        number = count(record[name], name)
        require(number <= points, f'{name} is above the number of points')
        require(document['warnings'].count(text) == int(number > 0 or response[key]), f'{key} and its warning')


def check_record(program, document, supplied, scalar):
    """Everything that one output with MP2 must satisfy by itself. `supplied`: the thresholds of the input."""
    try:
        point = one_point(program, document)
        mp2_checks.check_record(point, scalar)
        mp2_gradient_checks.check_record(point, scalar, diagnosed=False)
        check_energies(point, scalar)
        check_thresholds(program, document, point, supplied, scalar)
        if program == 'mahoqc-optimize':
            check_rows(document, point, scalar)
        else:
            check_displacements(document, point, scalar)
    except DocumentError as error:
        raise DocumentError([p.replace('CC: ', 'MP2 path: ', 1) for p in error.problems]) from None
    except (KeyError, IndexError, TypeError, ValueError, AttributeError, NumberError) as error:
        raise DocumentError([f'Invalid MP2 path results: {error!r}']) from None
