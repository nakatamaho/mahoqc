"""Outputs of mahoqc-gausslet-cc: the echo with its defaults, and the record by itself.

docs/design/regression-harness.md, "Gausslet CC checks", states what is checked.
"""

from fractions import Fraction

from . import exact
from .documents import DocumentError, integer_value
from .gausslet_checks import value
from .jsontext import JsonNumber

PROGRAM = 'mahoqc-gausslet-cc'
RESULTS = ('energy', 'standard_deviation', 'left', 'ratio', 'second_order', 'active_space', 'singles', 'triples',
           'solver', 't1_diagnostic', 'not_estimated', 'statement', 'memory')


def require(ok, message):
    if not ok:
        raise DocumentError([f'Gausslet CC: {message}'])


def echo(document, scalar):
    """The section `gausslet_cc` of a case with its defaults."""
    given = document.get('gausslet_cc')
    require(isinstance(given, dict) and 'space' in given, 'invalid section of a case')
    require(not document.keys() & {'method', 'basis', 'symmetry'} and
            not document['numerics'].get('thresholds'), 'a section or threshold that the program refuses')
    number = JsonNumber
    return {'gausslet_cc': {'model': 'ccsd', 'random_vectors': number('16'), 'seed': number('1'),
                            'max_iterations': number('300' if scalar.name == 'mpfr' else '100'),
                            'diis_size': number('8'), 'memory_mib': number('16384')} | given}


def check_record(output, echoed, scalar):
    """Sums and relations within one output. `e` is the spacing at one of the type."""
    results, asked = output['results'], echoed['gausslet_cc']
    require(tuple(results) == RESULTS, 'members of the results')
    require(tuple(output['input'])[2] == 'gausslet_cc', 'order of the echo')
    e = Fraction(1, 2**(scalar.precision_bits - 1))

    def hartree(node, what):
        return value(node, 'hartree', what)

    def near(what, found, expected, size, roundings=8):
        require(abs(found - expected) <= roundings * e * size, f'{what} is not formed from its parts')
    record = results['energy']
    energy = {key: hartree(node, f'energy.{key}') for key, node in record.items()
              if key not in ('kind', 'reason', 'outside_resolved') and node is not None}
    kind, vectors = record['kind'], integer_value(asked['random_vectors'])
    require(kind in ('whole_basis', 'whole_active', 'active_space'), 'kind of the energy')
    computed = kind == 'whole_basis'
    require((record['reason'] is None) == computed == isinstance(record['outside_resolved'], bool) and
            ('outside' in energy) == ('singles_outside' in energy) == (kind != 'active_space') and
            (not computed or vectors > 0), 'members that belong to the kind')
    for key in ('standard_deviation', 'left', 'ratio', 'singles'):
        require((results[key] is not None) == computed, f'{key} does not belong to the kind')
    outside = energy.get('outside', Fraction(0)), energy.get('singles_outside', Fraction(0))
    require(computed or outside == (0, 0), 'a part outside that was not computed')
    size = max(map(abs, (*outside, energy['active_space'])))
    near('correlation', energy['correlation'], energy['active_space'] + sum(outside), size)
    near('total', energy['total'], energy['reference'] + energy['correlation'], abs(energy['total']))

    second = {key: hartree(node, f'second_order.{key}') for key, node in results['second_order'].items()
              if node is not None}
    require(('whole_basis' in second) == ('standard_deviation' in second) and
            ('whole_basis' in second or kind != 'whole_basis'), 'second-order energies')
    if computed:
        ratio = results['ratio']
        f, deviation = (exact.real_of_json(ratio[key]) for key in ('value', 'standard_deviation'))
        remainder = second['whole_basis'] - second['active_space']
        size = abs(second['whole_basis']) + abs(second['active_space'])
        require(f > 0 and deviation >= 0, 'ratio')
        near('outside', outside[0], f * remainder, f * size)
        lowerings = hartree(ratio['lowering'], 'lowering'), hartree(ratio['lowering_second_order'], 'lowering')
        near('ratio', f, lowerings[0] / lowerings[1], f)
        squares = (deviation * remainder)**2 + (f * second['standard_deviation'])**2
        found = hartree(results['standard_deviation'], 'standard_deviation')
        near('standard_deviation', found**2, squares, squares + 4 * deviation**2 * abs(remainder) * size, 32)
        near('left', hartree(results['left'], 'left'), Fraction(3, 50) * abs(sum(outside)),
             max(map(abs, outside)))
        limit = -3 * second['standard_deviation']
        if abs(remainder - limit) > 8 * e * size:
            require(record['outside_resolved'] == (remainder < limit), 'outside_resolved')
        require((integer_value(ratio['random_vectors']), ratio['seed'], integer_value(ratio['length_vectors'])) ==
                (vectors, asked['seed'], 8), 'random_vectors or seed of the ratio')
        inside = ratio['residual_in_space']
        require(0 <= hartree(inside['largest'], 'largest') <= hartree(inside['limit'], 'limit'),
                'residual in the space')
        for orbital in results['singles']['orbitals']:
            require(integer_value(orbital['iterations']) >= 0 and 0 <= exact.real_of_json(orbital['residual']) <=
                    exact.real_of_json(orbital['residual_limit']), 'residual of the singles outside')
        # The tolerance of a case can be larger than this energy; every solution lowers it.
        solved = any(integer_value(orbital['iterations']) > 0 for orbital in results['singles']['orbitals'])
        require((outside[1] < 0) == solved and outside[1] <= 0, 'sign of the singles outside')

    active = results['active_space']
    counts = [integer_value(active[key]) for key in ('functions', 'occupied', 'active')]
    require(counts[1] > 0 and 0 < counts[2] <= counts[0] - counts[1] and
            (counts[2] == counts[0] - counts[1]) == (kind == 'whole_active') and
            (not computed or len(results['singles']['orbitals']) == counts[1]), 'numbers of the active space')
    parts = [hartree(active[key], key) for key in ('singles', 'same_spin', 'opposite_spin')]
    near('active_space', energy['active_space'], sum(parts), max(map(abs, parts)))
    triples = results['triples']
    require((triples is not None) == (asked['model'] == 'ccsd(t)'), 'triples of another model')
    if triples is not None:
        terms = [hartree(triples[key], key) for key in ('connected', 'singles', 'fock')]
        correction = hartree(triples['correction'], 'correction')
        near('triples', correction, sum(terms), max(map(abs, terms)))
        near('total with the triples', hartree(triples['total'], 'total'), energy['total'] + correction,
             abs(energy['total']))
        require('active space alone' in triples['statement'], 'statement of the triples')

    solver, thresholds = results['solver'], output['thresholds']
    rows = solver['history']
    require(tuple(thresholds) == ('reference_residual', 'level_gap', 'cc_residual', 'cc_energy_change'), 'thresholds')
    require(integer_value(solver['iterations']) == len(rows) <= integer_value(asked['max_iterations']) and rows and
            all(solver[key] == rows[-1][key] for key in ('residual', 'energy_change')) and
            hartree(rows[-1]['correlation_energy'], 'history') == energy['active_space'], 'history of the solver')
    require(hartree(solver['residual'], 'residual') < exact.real_of_json(thresholds['cc_residual']) and
            abs(hartree(solver['energy_change'], 'change')) < exact.real_of_json(thresholds['cc_energy_change']),
            'a solution above its thresholds')
    require(exact.real_of_json(results['t1_diagnostic']) >= 0, 'T1 diagnostic')
    memory = {key: integer_value(node) for key, node in results['memory'].items()}
    require(0 < memory['planned_bytes'] <= memory['limit_bytes'] == integer_value(asked['memory_mib']) * 2**20, 'memory')
    names = ['basis_and_box', 'diagonal_rule', 'coulomb_sum', 'other_solutions']
    if kind == 'active_space':
        names.append('virtual_space')
    if computed and 'left' not in second:
        names.append('second_order_step')
    if kind != 'whole_active' and triples is not None and counts[1] > 1:
        names.append('triples_outside')
    require(results['not_estimated'] == names, 'names of what is not estimated')
    kinds = [x['kind'] for x in output['provenance']['data_files']]
    require(kinds[:6] == ['gausslet_space'] + ['gausslet_space_file'] * 4 + ['gausslet_reference'] and
            len(kinds) > 6 and set(kinds[6:]) == {'gausslet_reference_file'}, 'record of the two documents')
