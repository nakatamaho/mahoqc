"""M10 part D: the members of an output that only `mahoqc-mp2-gradient` has, and that the final or reference
point of an optimization or of frequencies with MP2 has too (mp2_path_checks.py).

docs/design/regression-harness.md, "MP2 gradient checks", states what is checked within one output.
`results.mp2` is checked by mp2_checks.py. Of a regression run `check_files` also reads the packed files.
What the gradient of any correlated energy has in this form is shared with cc_gradient_checks.py: the functions take
what a method has of its own from an object like MP2 below.
"""

from fractions import Fraction
from math import comb
from types import SimpleNamespace

from .cc_checks import SPINS, count, energy, members, positive, real, root
from .density_checks import norms_agree, packed_blocks
from .documents import DocumentError, integer_value
from .exact import NumberError, parse_scalar_tag, real_of_json
from .jsontext import JsonNumber
from .quantities import QuantityError, read_quantity

FILES = ('unrelaxed_mo', 'relaxed_mo', 'relaxed_ao', 'energy_weighted_ao', 'two_particle_unrelaxed',
         'two_particle_relaxed')
# The names of the quantities, with that of the method.
QUANTITIES = {'unrelaxed_mo': '{}_rdm1_unrelaxed', 'relaxed_mo': '{}_rdm1_relaxed', 'relaxed_ao': 'density_{}_relaxed',
              'energy_weighted_ao': 'density_{}_energy_weighted', 'two_particle_unrelaxed': '{}_rdm2_unrelaxed',
              'two_particle_relaxed': '{}_rdm2_relaxed'}
HARTREE_FOCK = ('nuclear_repulsion', 'one_electron', 'two_electron', 'overlap', 'truncation')
CORRELATION = ('one_electron', 'two_electron_separable', 'two_electron_nonseparable', 'overlap', 'truncation')
# Where both files exist, their difference is compared too: a sign in one of them alone changes its norm.
PAIRS = (('unrelaxed_mo', 'relaxed_mo'), ('two_particle_unrelaxed', 'two_particle_relaxed'))
PHASES = ('energy', 'densities', 'contraction', 'order_two')
NAMES = ('check', 'matrix', 'spin', 'removed_spin', 'part')
IN_HARTREE = ('theta_trace', 'energy_one', 'energy_two')
STABILITY = 'stability of the {} solution was not tested'
OBSERVATIONS = {'negative_curvature_observed': 'Negative curvature was observed in the response equation',
                'near_singular_observed': 'The response appears nearly singular'}


# How many times the gate of the covariance contains the residual of the response, in hartree/bohr: the number
# scf_gradient::covariance_response of the program, by decision of the owner of 2026-12-29.
COVARIANCE_RESPONSE = 5


def require(ok, message):
    if not ok:
        raise DocumentError([f'MP2 gradient: {message}'])


def echo(controls, section='mp2_gradient'):
    """The object `mp2_gradient` or `cc_gradient` with its defaults."""
    if (not isinstance(controls, dict) or not controls.keys() <= {'max_iterations', 'density'}
            or not isinstance(controls.get('density', {}), dict)
            or not controls.get('density', {}).keys() <= {'max_order', 'write'}):
        raise DocumentError([f'Invalid {section} controls'])
    return {'max_iterations': JsonNumber('200')} | controls | {
        'density': {'max_order': JsonNumber('1'), 'write': []} | controls.get('density', {})}


def rounded_default(scalar, factor=8, power=(3, 4)):
    """factor e^(m/n), 8 e^(3/4) if nothing else is said, and a width for its rounding: the program forms exp(x), whose
    relative error is |x| e with |x| below the number of bits."""
    e = Fraction(2)**(1 - scalar.precision_bits)
    bits, (m, n) = 4 * scalar.precision_bits, power
    # The n-th root of e^m times 2^(n bits), rounded down.
    scaled, low, high = int(e**m * 2**(n * bits)), 0, 2**bits
    while high - low > 1:
        middle = (low + high) // 2
        low, high = (middle, high) if middle**n <= scaled else (low, middle)
    value = factor * Fraction(low, 2**bits)
    return value, 2 * scalar.precision_bits * e * value


def check_capped(key, effective, supplied, default, width):
    """The value in effect is the smaller one of the request and the default, which is known within `width`."""
    require(effective <= default + width, f'{key} is above its default')
    if abs(effective - default) <= width:
        require(supplied is None or supplied >= effective, f'{key} is above the request')
    else:
        require(supplied == effective, f'{key} is neither the request nor the default')


def check_response_threshold(effective, supplied, scalar, key='mp2_response'):
    check_capped(key, effective, supplied, *rounded_default(scalar))


def quantity(node, unit, scalar, what):
    members(node, ('value', 'unit'), what)
    require(node['unit'] == unit, f'{what} is not a quantity in {unit}')
    return real(node['value'], what, scalar)


def array(node, unit, shape, scalar, what):
    members(node, ('unit', 'shape', 'values'), what)
    require(node['unit'] == unit and list(map(integer_value, node['shape'])) == shape, f'{what}: unit or shape')
    values = [real(x, what, scalar) for x in node['values']]
    size = 1
    for n in shape:
        size *= n
    require(len(values) == size, f'{what}: number of values')
    return values


def expected_checks(method, species, order):
    """The names of all records in their order. `species`: the parts that this run compares, by spin."""
    spins = ('summed',) if method == 'rhf' else SPINS

    def trace(matrix):
        return [('trace', matrix, s, None, None) for s in spins] + (
            [('theta_trace', 'theta', None, None, p) for p in ('occupied', 'virtual')]
            if matrix == 'unrelaxed' else []) + [('energy_one', matrix, None, None, None)]
    names = [('species', 'unrelaxed', s, None, p) for s, p in species] + trace('unrelaxed') + trace('relaxed')
    sums = ('summed',) if method == 'rhf' else ('summed', *SPINS)
    names += [('occupations', m, s, None, None) for m in ('unrelaxed', 'relaxed') for s in sums]
    if order == 2:
        kept = SPINS[:1] if method == 'rhf' else SPINS
        for m in ('unrelaxed', 'relaxed'):
            names += [('partial_trace', m, s, t, None) for s in kept for t in SPINS]
            names.append(('energy_two', m, None, None, None))
    return names


def species_parts(document, method):
    """Within the spaces for every spin; between them for ROHF if a spin has active holes and virtuals."""
    if not document['input']['symmetry']['enabled']:
        return []
    if method == 'rhf':
        return [('summed', 'within')]
    parts = []
    for spin in SPINS:
        parts.append((spin, 'within'))
        space = document['results']['mp2'][spin]
        if method == 'rohf' and count(space['active_occupied'], spin) and count(space['active_virtual'], spin):
            parts.append((spin, 'between'))
    return parts


def near(result, *terms, e):
    return abs(result - sum(terms)) <= 32 * e * max(map(abs, (result, *terms)))


def largest(values):
    return max(map(abs, values))


def check_diagnostics(results, total, gate, symmetric, e, scalar):
    """The sums over the nuclei again, and the members that depend on symmetry and on the dropped modes."""
    diagnostics = results['gradient_diagnostics']
    members(diagnostics, ('net_force', 'net_torque', 'term_scale', 'symmetry_defect', 'dropped_overlap_modes',
                          'overlap_gap', 'overlap_gap_gate'), 'gradient_diagnostics')
    atoms = results['geometry']['atoms']
    n = len(atoms)
    places = [[real(x, 'position', scalar) for x in atom['position']] for atom in atoms]
    center = [sum(x) / n for x in zip(*places)]
    arms = [[x - c for x, c in zip(place, center)] for place in places]
    gradient = [total[3 * a:3 * a + 3] for a in range(n)]
    force = [sum(g[d] for g in gradient) for d in range(3)]
    torque = [sum(r[(d + 1) % 3] * g[(d + 2) % 3] - r[(d + 2) % 3] * g[(d + 1) % 3] for r, g in zip(arms, gradient))
              for d in range(3)]
    size = 64 * n * e * largest(total)
    reach = max(1, largest(x for place in places for x in place))
    for key, unit, wanted, width in (('net_force', 'hartree_per_bohr', force, size),
                                     ('net_torque', 'hartree', torque, size * reach)):
        found = array(diagnostics[key], unit, [3], scalar, key)
        require(all(abs(x - y) <= width for x, y in zip(found, wanted, strict=True)), f'{key} is not that of the gradient')
    if symmetric or diagnostics['symmetry_defect'] is not None:
        defect = quantity(diagnostics['symmetry_defect'], 'hartree_per_bohr', scalar, 'symmetry_defect')
        require(defect >= 0 and (not symmetric or defect <= gate), 'symmetry_defect')
    dropped = count(diagnostics['dropped_overlap_modes'], 'dropped_overlap_modes')
    require(dropped == count(results['orthogonalization']['dropped_count'], 'dropped_count'), 'dropped_overlap_modes')
    least = quantity(diagnostics['overlap_gap_gate'], 'dimensionless', scalar, 'overlap_gap_gate')
    require(least > 0, 'overlap_gap_gate')
    if dropped == 0:
        require(diagnostics['overlap_gap'] is None, 'overlap_gap without a dropped mode')
    else:
        require(quantity(diagnostics['overlap_gap'], 'dimensionless', scalar, 'overlap_gap') >= least, 'overlap_gap')


def check_gradient(results, gate, residual, symmetric, scalar, diagnosed):
    """`diagnosed` is false for a path alone, whose output has no `gradient_diagnostics`; the scale of its gate is that of
    the ten terms all the same."""
    e = Fraction(2)**(1 - scalar.precision_bits)
    atoms = len(results['geometry']['atoms'])
    shape = [3, atoms]

    def matrix(node, what):
        return array(node, 'hartree_per_bohr', shape, scalar, what)
    total = matrix(results['gradient'], 'gradient')
    terms = results['gradient_terms']
    members(terms, ('hartree_fock', 'correlation'), 'gradient_terms')
    members(terms['hartree_fock'], (*HARTREE_FOCK, 'total'), 'gradient_terms.hartree_fock')
    members(terms['correlation'], CORRELATION, 'gradient_terms.correlation')
    first = [matrix(terms['hartree_fock'][k], k) for k in HARTREE_FOCK]
    second = [matrix(terms['correlation'][k], k) for k in CORRELATION]
    reference = matrix(terms['hartree_fock']['total'], 'the total of Hartree-Fock')
    require(all(near(x, *parts, e=e) for x, *parts in zip(reference, *first, strict=True)),
            'the terms of the Hartree-Fock gradient')
    require(all(near(x, *parts, e=e) for x, *parts in zip(total, *first, *second, strict=True)),
            'the terms of the gradient')
    scale = max(abs(x) for term in (*first, *second) for x in term)
    if diagnosed:
        stated = quantity(results['gradient_diagnostics']['term_scale'], 'hartree_per_bohr', scalar, 'term_scale')
        require(stated == scale, 'term_scale is not that of the ten terms')
    # The gate of the covariance: rounding, which follows the scale (docs/design/gradients.md, "Clarified in
    # implementation"), and the residual of the response (docs/design/mp2-gradients.md, "covariance-response").
    gate = real(gate, 'gradient_symmetry', scalar)
    # The part for rounding is at most 4 e^(1/2), which the program forms as exp(x) like the default threshold.
    cap = 4 * root(e, scalar)
    wanted = min(256 * e * max(1, scale), cap) + COVARIANCE_RESPONSE * residual
    width = 8 * e * gate + (2 * scalar.precision_bits * e * cap if 256 * e * scale >= cap / 2 else 0)
    require(abs(gate - wanted) <= width, 'gradient_symmetry is not that of the total')
    if diagnosed:
        check_diagnostics(results, total, gate, symmetric, e, scalar)


def check_checks(document, density, own, scalar):
    records, limits = density['checks'], document['thresholds'][own.limits]
    wanted = own.expected(document, integer_value(density['max_order']))
    for record in records:
        members(record, (*NAMES, 'value', 'limit'), 'a record of the checks')
    require([tuple(r[k] for k in NAMES) for r in records] == wanted, 'the records of the checks or their order')
    require(limits == [{k: r[k] for k in (*NAMES, 'limit')} for r in records],
            f'thresholds.{own.limits} is not the list of the limits')
    for record in records:
        unit = 'hartree' if record['check'] in IN_HARTREE else 'dimensionless'
        value, limit = (quantity(record[k], unit, scalar, f'{k} of {record["check"]}') for k in ('value', 'limit'))
        require(0 <= value <= limit, f'the check {record["check"]} has not passed')


def check_description(node, quantity_name, unit, shape, order, orbitals, scalar, what):
    """A file as docs/design/side-car-format.md describes it; the file itself is not read here."""
    packed, binary = order is not None, scalar.name != 'mpfr'
    members(node, ('unit', 'shape', 'file', 'element_type', 'complex', 'symmetry', 'sha256')
            + (('byte_order',) if binary else ('precision_bits',)) + (('packing',) if packed else ()), what)
    require(node['unit'] == unit and list(map(integer_value, node['shape'])) == shape, f'{what}: unit or shape')
    require(node['element_type'] == scalar.name and node['complex'] is False, f'{what}: element type')
    require(node['byte_order'] == 'little' if binary else integer_value(node['precision_bits']) == scalar.precision_bits,
            f'{what}: byte order or precision')
    require(node['symmetry'] == ('rdm_spin_blocks' if packed else 'none'), f'{what}: layout')
    if packed:
        members(node['packing'], ('order', 'orbitals'), f'{what}: packing')
        require([integer_value(node['packing'][k]) for k in ('order', 'orbitals')] == [order, orbitals], f'{what}: packing')
    require(node['file'].endswith(f'.{quantity_name}.{"bin" if binary else "txt"}'), f'{what}: name of the file')
    require(len(node['sha256']) == 64 and set(node['sha256']) <= set('0123456789abcdef'), f'{what}: checksum')


def check_descriptions(side_cars, results, method, scalar, named):
    functions, n = (integer_value(results['orthogonalization'][k]) for k in ('ao_count', 'retained_count'))
    for name, node in side_cars.items():
        quantity_of_file = QUANTITIES[name].format(named)
        unit = 'hartree' if name == 'energy_weighted_ao' else 'dimensionless'
        if name == 'relaxed_ao':
            spins = ('total', *(SPINS if method != 'rhf' else ()))
            members(node, spins, name)
            files = [(node[s], f'{quantity_of_file}_{s}') for s in spins]
        else:
            files = [(node, quantity_of_file)]
        order = None if name.endswith('_ao') else 1 if name.endswith('_mo') else 2
        shape = [functions, functions]
        if order is not None:
            rows = [comb(n, k) * comb(n, order - k) for k in range(order + 1)]
            shape = [sum(r * (r + 1) // 2 for r in rows)]
        for description, quantity_name in files:
            check_description(description, quantity_name, unit, shape, order, n, scalar, f'side_cars.{name}')


def check_order_two(two, results, checks, occupations, electrons, e, scalar, own):
    """Energies against their targets and the reported defects, and the whole trace."""
    members(two, ('unrelaxed', 'relaxed'), 'order_two')
    n = integer_value(results['orthogonalization']['retained_count'])
    for kind, node in two.items():
        members(node, ('energy', 'target', 'whole_trace'), f'order_two.{kind}')
        own.check_target(kind, node['target'], results, e, scalar)
        found, target = energy(node['energy'], f'order_two.{kind}', scalar), energy(node['target'], 'target', scalar)
        value, limit = checks['energy_two', kind, None]
        require(abs(abs(found - target) - value) <= 4 * e * max(abs(found), abs(target)) and abs(found - target) <= 2 * limit,
                f'order_two.{kind}: the energy is not the one that was checked')
        own.check_whole_trace(kind, quantity(node['whole_trace'], 'dimensionless', scalar, f'order_two.{kind}'), results,
                              checks, occupations, electrons, n, e)


def check_mp2_target(kind, target, results, e, scalar):
    wanted = {'unrelaxed': results['mp2']['total'], 'relaxed': results['mp2_gradient']['corrected_energy']}
    require(target == wanted[kind], f'order_two.{kind}: another target')


def check_mp2_whole_trace(kind, whole, results, checks, occupations, electrons, n, e):
    """N(N-1) + 2 sum_A D_AA. No subspace of the size of the virtual one has a smaller trace of gamma than its lowest
    occupations."""
    lowest, width = 0, 0
    for key, values in occupations[kind].items():
        holes = sum(electrons) // 2 if key == 'spin_summed' else electrons[SPINS.index(key)]
        lowest += sum(values[holes:])
        width += checks['occupations', kind, 'summed' if key == 'spin_summed' else key][1]
    number = sum(electrons)
    width = 4 * width + 64 * n * n * e * (1 + number * number)
    require(whole >= number * (number - 1) + 2 * lowest - width, f'order_two.{kind}: the whole trace is too small')
    require(whole <= number * (number - 1) + 2 * number, f'order_two.{kind}: the whole trace is too large')


def check_mp2_species(document, species, density, scalar):
    found = [quantity(r['value'], 'dimensionless', scalar, 'species') for r in density['checks'] if r['check'] == 'species']
    require(quantity(species['unrelaxed'], 'dimensionless', scalar, 'unrelaxed') == max(found),
            'species_defect.unrelaxed is not the largest value of its checks')


def mp2_checks_of(document, order):
    method = document['input']['method']['name']
    return expected_checks(method, species_parts(document, method), order)


# What a method has of its own: its name in the quantities, the section of the input and of the results, the thresholds
# of the density checks, of the metric and of the response, those of all residuals that the matrices follow, the records of the checks and three tests.
MP2 = SimpleNamespace(name='mp2', section='mp2_gradient', limits='mp2_density', metric='mp2_metric', response='mp2_response',
                      residuals=('mp2_response',),
                      expected=mp2_checks_of, check_target=check_mp2_target, check_whole_trace=check_mp2_whole_trace,
                      check_species=check_mp2_species)


def check_density(document, density, scalar, own=MP2):
    results, method = document['results'], document['input']['method']['name']
    controls = document['input'][own.section]['density']
    members(density, ('max_order', 'frame', 'natural_occupations', 'species_defect', 'order_two', 'checks', 'side_cars'),
            f'{own.section}.density')
    order = integer_value(density['max_order'])
    require(order == integer_value(controls['max_order']) and order in (1, 2), 'max_order')
    n = integer_value(results['orthogonalization']['retained_count'])
    names = [f'coefficients_{s if method == "uhf" else "spatial"}' for s in SPINS]
    members(density['frame'], (*SPINS, 'orbitals'), 'frame')
    require([density['frame'][s] for s in SPINS] == names and integer_value(density['frame']['orbitals']) == n, 'frame')
    electrons = [integer_value(results['electron_counts'][f'n_{s}']) for s in SPINS]
    e = Fraction(2)**(1 - scalar.precision_bits)
    checks = {(r['check'], r['matrix'], r['spin']): [real_of_json(r[k]['value']) for k in ('value', 'limit')]
              for r in density['checks'] if r['check'] in ('occupations', 'energy_two')}
    traces = {(r['matrix'], r['spin']): real_of_json(r['limit']['value']) for r in density['checks'] if r['check'] == 'trace'}
    metric = real(document['thresholds'][own.metric], own.metric, scalar)
    functions = integer_value(results['orthogonalization']['ao_count'])
    occupations = {'unrelaxed': {}, 'relaxed': {}}
    members(density['natural_occupations'], ('unrelaxed', 'relaxed'), 'natural_occupations')
    for kind, lists in density['natural_occupations'].items():
        members(lists, ('spin_summed', *(SPINS if method != 'rhf' else ())), f'occupations, {kind}')
        for key, node in lists.items():
            values = array(node, 'dimensionless', [n], scalar, f'occupations, {kind}, {key}')
            require(values == sorted(values, reverse=True), f'occupations, {kind}, {key}: order')
            spin = 'summed' if key == 'spin_summed' else key
            number = sum(electrons) if spin == 'summed' else electrons[SPINS.index(spin)]
            # The program compares the sum in its own arithmetic.
            value, limit = checks['occupations', kind, spin]
            width = 4 * n * e * (1 + number)
            defect = abs(sum(values) - number)
            require(defect <= limit + width and abs(defect - value) <= width, f'occupations, {kind}, {key}: sum')
            # The one limit that the output allows to be formed again, docs/design/mp2-gradients.md, "Checks".
            wanted = (64 * functions * e * sum(map(abs, values)) + metric * root(sum(x * x for x in values), scalar)
                      + sum(x for (matrix, s), x in traces.items() if matrix == kind and spin in ('summed', s)))
            require(abs(limit - wanted) <= 64 * functions * e * wanted, f'occupations, {kind}, {key}: limit')
            if key != 'spin_summed' or method == 'rhf':
                occupations[kind][key] = values
    species = density['species_defect']
    if document['input']['symmetry']['enabled']:
        members(species, ('unrelaxed', 'relaxed', 'energy_weighted'), 'species_defect')
        own.check_species(document, species, density, scalar)
        for key, node in species.items():
            require(quantity(node, 'hartree' if key == 'energy_weighted' else 'dimensionless', scalar, key) >= 0, key)
    else:
        require(species is None, 'species_defect without symmetry')
    two = density['order_two']
    require((two is None) == (order == 1), 'order_two and max_order')
    if two is not None:
        check_order_two(two, results, checks, occupations, electrons, e, scalar, own)
    require(list(density['side_cars']) == [f for f in FILES if f in controls['write']], 'side_cars and write')
    check_descriptions(density['side_cars'], results, method, scalar, own.name)


def check_memory(memory, blocks, order):
    members(memory, ('phases', 'peak_payload_bytes'), 'memory')
    require(list(memory['phases']) == list(PHASES), 'the phases of the memory')
    planned = []
    for name, phase in memory['phases'].items():
        members(phase, ('minimum_bytes', 'planned_bytes'), name)
        least, most = count(phase['minimum_bytes'], name), count(phase['planned_bytes'], name)
        require(least == most or (name == 'energy' and least < most), f'{name}: minimum and planned bytes')
        planned.append(most)
    require((planned[-1] > 0) == (order == 2), 'the phase of order two')
    require(count(memory['peak_payload_bytes'], 'peak') == max(planned), 'the peak is not the largest phase')
    require(planned[0] == count(blocks['peak_payload_bytes'], 'peak'), 'energy: another plan than that of results.mp2')


def check_response(document, response, scalar, observations, own=MP2):
    """The record of the response with its warnings. Returns the residual."""
    method = document['input']['method']['name']
    members(response, ('unknowns', 'iterations', 'residual_checks', 'residual', 'max_multiplier', *OBSERVATIONS,
                       'stability'), f'{own.section}.response')
    unknowns, steps = count(response['unknowns'], 'unknowns'), count(response['iterations'], 'iterations')
    require(steps <= (integer_value(document['input'][own.section]['max_iterations']) if unknowns else 0),
            'the steps of the response')
    # Every cycle of the solver has a step and ends with one check.
    found = count(response['residual_checks'], 'residual_checks')
    require(found <= steps and (found > 0) == (steps > 0), 'residual_checks')
    thresholds = document['thresholds']
    residual = energy(response['residual'], 'residual', scalar)
    require(0 <= residual <= real(thresholds[own.response], own.response, scalar), 'the residual of the response')
    require(unknowns > 0 or residual == 0, 'a residual without unknowns')
    multiplier = quantity(response['max_multiplier'], 'dimensionless', scalar, 'max_multiplier')
    require(multiplier >= 0 and (steps > 0 or multiplier == 0), 'max_multiplier')
    require(response['stability'] == 'not_tested', 'stability')
    warnings = document['warnings']
    require(warnings.count(STABILITY.format(method.upper())) == 1, 'the warning on stability')
    for key, text in observations.items():
        require(isinstance(response[key], bool)
                and sum(w.startswith(text) for w in warnings) == int(response[key]), f'{key} and its warning')
    return residual


def check_record(document, scalar, *, diagnosed=True):
    """Everything that one output must satisfy by itself; for `diagnosed` see check_gradient."""
    try:
        results, method = document['results'], document['input']['method']['name']
        record = results['mp2_gradient']
        e = Fraction(2)**(1 - scalar.precision_bits)
        members(record, ('energy_correction', 'corrected_energy', 'condition_residual', 'response', 'density', 'memory'),
                'results.mp2_gradient')
        require(near(energy(record['corrected_energy'], 'corrected_energy', scalar),
                     energy(results['mp2']['total'], 'mp2.total', scalar),
                     energy(record['energy_correction'], 'energy_correction', scalar), e=e), 'the corrected energy')
        require(energy(record['condition_residual'], 'condition_residual', scalar) >= 0, 'condition_residual')
        thresholds = document['thresholds']
        residual = check_response(document, record['response'], scalar, OBSERVATIONS)
        # The limit of the orbital gradient over 0.1 hartree, docs/design/mp2-gradients.md, "Solver settings".
        resolution = real(thresholds['mp2_response_resolution'], 'mp2_response_resolution', scalar)
        require(near(resolution, 10 * real(thresholds['mp2_orbital_gradient'], 'mp2_orbital_gradient', scalar), e=e),
                'mp2_response_resolution')
        check_gradient(results, thresholds['gradient_symmetry'], residual, document['input']['symmetry']['enabled'], scalar,
                       diagnosed)
        check_checks(document, record['density'], MP2, scalar)
        check_density(document, record['density'], scalar)
        check_memory(record['memory'], results['mp2']['blocks'], integer_value(record['density']['max_order']))
    except DocumentError as error:
        raise DocumentError([p.replace('CC: ', 'MP2 gradient: ', 1) for p in error.problems]) from None
    except (KeyError, IndexError, TypeError, ValueError, AttributeError, NumberError) as error:
        raise DocumentError([f'Invalid MP2 gradient results: {error!r}']) from None


def packed_files(document, directory, scalar, own=MP2):
    """The squared norm of every spin block of every packed file, by the name of the file, after the traces: those of
    order one are the sums of the natural occupations, that of order two is the whole trace. Then, by the names of both,
    those of relaxed minus unrelaxed, which refer to the same orbitals."""
    density = document['results'][own.section]['density']
    n = integer_value(density['frame']['orbitals'])
    e, norms, elements = Fraction(2)**(1 - scalar.precision_bits), {}, {}
    for name, node in density['side_cars'].items():
        if name.endswith('_ao'):
            continue  # over functions: compared element by element, if comparison.json names it
        order, matrix = 1 if name.endswith('_mo') else 2, 'unrelaxed' if 'unrelaxed' in name else 'relaxed'
        file = read_quantity(node, f'side_cars.{name}', directory, scalar, spin_blocks=True)
        blocks = packed_blocks(file.values, order, n)
        if order == 1:
            lists = density['natural_occupations'][matrix]
            sums = {k: sum(real(x, k, scalar) for x in v['values']) for k, v in lists.items()}
            found = [(trace, sums[s] if s in sums else sums['spin_summed'] / 2)  # the block of beta is the first one
                     for (_, trace), s in zip(blocks, reversed(SPINS), strict=True)]
        else:  # every pair of spin orbitals stands for both of its orders
            found = [(2 * sum(trace for _, trace in blocks), real_of_json(density['order_two'][matrix]['whole_trace']['value']))]
        # A chain of additions over the diagonal, and the eigenvalues, as in the limits of the checks of the program.
        width = 64 * n**order * e
        for trace, stated in found:
            require(abs(trace - stated) <= width * max(1, abs(stated)), f'{name}: a trace of the file is not that of the output')
        norms[name], elements[name] = [norm for norm, _ in blocks], (file.values, order)
    for pair in PAIRS:
        if elements.keys() >= {*pair}:
            (first, order), (second, _) = (elements[name] for name in pair)
            change = [y - x for x, y in zip(first, second, strict=True)]
            norms[pair] = [norm for norm, _ in packed_blocks(change, order, n)]
    return norms


def check_files(result, reference, reference_directory, own=MP2):
    """A run against the archive of its type: the norm of each spin block, which does not depend on the choice of the
    orbitals of a spin, also of the difference of two matrices. The checksums were compared with the files when these were read."""
    try:
        scalar = result.document['provenance']['scalar_type']
        scalar = parse_scalar_tag(scalar['name'] if scalar['name'] != 'mpfr' else f"mpfr-{scalar['precision_bits'].text}")
        new, old = (packed_files(d, directory, scalar, own) for d, directory in (
            (result.document, result.side_car_directory), (reference, reference_directory)))
        require(new.keys() == old.keys(), 'other packed files than in the archive')
        # The tolerance of the natural occupations in the cases, regressions/M000010/README.md.
        limit = 64 * max(positive(reference['thresholds'][k], k, scalar) for k in own.residuals)
        for key in old:
            # A difference has the errors of both matrices.
            name, width = (f'{key[1]} minus {key[0]}', 2 * limit) if key in PAIRS else (key, limit)
            for i, (x, y) in enumerate(zip(new[key], old[key], strict=True)):
                require(norms_agree(x, y, width), f'{name}: the norm of spin block {i} differs from the archive')
    except (OSError, KeyError, IndexError, TypeError, ValueError, AttributeError, NumberError, QuantityError) as error:
        raise DocumentError([f'Invalid MP2 gradient regression data: {error!r}']) from None
