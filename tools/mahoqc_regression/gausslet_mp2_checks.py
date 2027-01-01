"""Outputs of mahoqc-gausslet-mp2: the echo with its defaults, and the record by itself.

docs/design/regression-harness.md, "Gausslet MP2 checks", states what is checked.
"""

from fractions import Fraction

from . import exact
from .documents import DocumentError, integer_value
from .gausslet_checks import value
from .jsontext import JsonNumber

PROGRAM = 'mahoqc-gausslet-mp2'
RESULTS = ('energy', 'opposite_spin', 'same_spin', 'pairs', 'space', 'step', 'active_space', 'not_estimated',
           'statement', 'memory')
FILES = ('orbitals', 'rotation', 'one_body', 'two_body')


def require(ok, message):
    if not ok:
        raise DocumentError([f'Gausslet MP2: {message}'])


def echo(document):
    """The section `gausslet_mp2` of a case with its defaults."""
    given = document.get('gausslet_mp2')
    require(isinstance(given, dict) and given.keys() >= {'reference', 'functions'}, 'invalid section of a case')
    require(not document.keys() & {'method', 'basis', 'symmetry'} and
            not document['numerics'].get('thresholds'), 'a section or threshold that the program refuses')
    number = JsonNumber
    defaults = {'frozen_core': number('0'), 'space': number(str(functions(given))), 'random_vectors': number('128'),
                'seed': number('1'), 'memory_mib': number('2048')}
    result = defaults | given
    result.setdefault('second_step_vectors', number('8' if integer_value(result['random_vectors']) else '0'))
    if 'active' in given:
        result['active'] = {'integrals': False} | given['active']
    return {'gausslet_mp2': result}


def functions(section):
    try:
        return sum((2 * integer_value(shell['angular_momentum']) + 1) * len(shell['exponents'])
                   for shell in section['functions'])
    except (KeyError, TypeError):
        raise DocumentError(['Gausslet MP2: invalid functions of a case']) from None


def check_record(output, echoed, scalar):
    """Sums and relations within one output. `e` is the spacing at one of the type."""
    results, asked = output['results'], echoed['gausslet_mp2']
    require(tuple(results) == RESULTS, 'members of the results')
    require(tuple(output['input'])[2] == 'gausslet_mp2', 'order of the echo')
    e = Fraction(1, 2**(scalar.precision_bits - 1))

    def hartree(node, what):
        return value(node, 'hartree', what)

    def adds(what, whole, *terms, roundings=4):
        require(abs(whole - sum(terms)) <= roundings * e * max(map(abs, (whole, *terms))),
                f'{what} is not the sum of its parts')
    energy = {key: hartree(node, f'energy.{key}') for key, node in results['energy'].items()
              if key not in ('kind', 'reason') and node is not None}
    vectors = integer_value(asked['random_vectors'])
    stepped = results['step'] is not None
    require(results['energy']['kind'] == ('one_step' if stepped else 'space') and
            stepped == ('step' in energy) == (results['energy']['reason'] is None) and
            (not stepped or vectors > 0), 'kind of the energy')
    adds('correlation', energy['correlation'], energy['space'], energy.get('step', Fraction(0)))
    adds('total', energy['total'], energy['hartree_fock'], energy['correlation'])

    # Pairs: S and 3 T, twice for two orbitals. The sums over pairs and vectors are plain ones.
    pairs = results['pairs']
    sums = {(part, spin): Fraction(0) for part in ('space', 'step') for spin in ('opposite', 'same')}
    size = Fraction(0)
    for pair in pairs:
        weight = 1 if pair['i'] == pair['j'] else 2
        for part in ('space', 'step'):
            if part == 'step' and not stepped:
                require(pair['singlet'][part] is None and pair['triplet'][part] is None, 'a step of pairs without one')
                continue
            s, t = (hartree(pair[spin][part], f'pairs {spin}.{part}') for spin in ('singlet', 'triplet'))
            sums[part, 'opposite'] += weight * (s + t)
            sums[part, 'same'] += weight * 2 * t
            size += weight * (abs(s) + 3 * abs(t))
    room = 8 * (len(pairs) + vectors) * e * size
    for part in ('space', 'step') if stepped else ('space',):
        require(abs(energy[part] - sums[part, 'opposite'] - sums[part, 'same']) <= room,
                f'pairs do not add up to the {part}')
    for spin in ('opposite', 'same'):
        found = hartree(results[f'{spin}_spin'], f'{spin}_spin')
        require(abs(found - sums['space', spin] - sums['step', spin]) <= room, f'pairs do not add up to {spin}_spin')

    space = {key: integer_value(node) for key, node in results['space'].items() if key != 'occupations'}
    require(space['given'] == functions(asked) and
            space['independent'] == space['given'] - space['occupied'] - space['dependent'] and
            0 < space['kept'] <= min(space['independent'], integer_value(asked['space'])) and
            len(results['space']['occupations']) == space['independent'], 'numbers of functions')
    second = integer_value(asked['second_step_vectors'])
    if stepped:
        step = results['step']
        require(hartree(step['lowering'], 'lowering') == -energy['step'], 'lowering is not that of the energy')
        require((integer_value(step['random_vectors']), step['seed']) == (vectors, asked['seed']),
                'random_vectors or seed of the step')
        require(hartree(step['standard_deviation'], 'deviation') >= 0 and exact.real_of_json(step['length']) > 0,
                'length or deviation of the step')
        inside = step['residual_in_space']
        require(0 <= hartree(inside['largest'], 'largest') <= hartree(inside['limit'], 'limit'), 'residual in the space')
        left = step['left']
        require((left is not None) == (second > 0), 'second step')
        if left is not None:
            parts = [hartree(left[key], key) for key in ('lowering', 'standard_deviation', 'magnitude')]
            require(integer_value(left['random_vectors']) == second, 'vectors of the second step')
            adds('magnitude', parts[2], Fraction(3, 2) * parts[0], Fraction(9, 2) * parts[1], roundings=8)

    active, request = results['active_space'], asked.get('active')
    require((active is not None) == (request is not None), 'active space')
    if active is not None:
        occupied, virtual = integer_value(active['occupied']), integer_value(active['active'])
        m = occupied + virtual
        n = m * (m + 1) // 2
        shapes = {'orbitals': [None, virtual], 'rotation': [occupied] * 2, 'one_body': [m, m], 'two_body': [n * (n + 1) // 2]}
        require(active['frozen'] == asked['frozen_core'] and 0 < virtual <= space['kept'] and
                len(active['occupations']) == space['kept'] and
                virtual <= integer_value(request.get('orbitals', JsonNumber(str(virtual)))), 'numbers of the active space')
        for key in FILES:
            node = active[key]
            if key in ('one_body', 'two_body') and not request['integrals']:
                require(node is None, f'{key} without a request')
                continue
            require(isinstance(node, dict) and str(node.get('file')).endswith(
                (f'.gausslet_active_{key}.bin', f'.gausslet_active_{key}.txt')), f'no file for {key}')
            shape = [integer_value(x) for x in node['shape']]
            require(len(shape) == len(shapes[key]) and all(w in (None, x) for x, w in zip(shape, shapes[key])),
                    f'shape of {key}')
    memory = {key: integer_value(node) for key, node in results['memory'].items()}
    require(0 < memory['planned_bytes'] <= memory['limit_bytes'] == integer_value(asked['memory_mib']) * 2**20, 'memory')
    # Whether the second step or the whole space judges the space of virtual functions.
    judged = second > 0 if stepped else 'all empty orbitals' in results['energy']['reason']
    require(('virtual_space' in results['not_estimated']) != judged, 'names of what is not estimated')
    files = output['provenance']['data_files']
    require(len(files) > 1 and files[0]['kind'] == 'gausslet_reference' and
            {x['kind'] for x in files[1:]} == {'gausslet_reference_file'}, 'record of the reference')
