"""Symmetry checks on the actual regression run and its same-precision archive."""

from collections import Counter
from fractions import Fraction

from . import exact
from .documents import DocumentError, first_difference, integer_value
from .tree import MP2_PROGRAMS, expected_echo

GROUPS = {
    'sym-detect-icosahedron': 'Ih', 'sym-detect-octahedron': 'Oh', 'sym-rhf-water': 'C2v',
    'sym-rhf-water-off': 'C2v', 'sym-rhf-c3-pair': 'C3', 'sym-rhf-ethylene': 'D2h',
    'sym-rhf-ammonia': 'C3v', 'sym-rhf-methane': 'Td', 'sym-rhf-hf': 'Cinfv', 'sym-rhf-n2': 'Dinfh',
    'sym-uhf-o2': 'Dinfh', 'sym-rohf-o2': 'Dinfh', 'sym-rohf-oh-auto': 'Cinfv', 'sym-rohf-b-auto': 'O(3)',
}
DESCENTS = {'sym-rohf-oh-auto': ('C2v', 'pi', 'beta'), 'sym-rohf-b-auto': ('D2h', 'l1', 'alpha')}


def require(condition, field):
    if not condition:
        raise DocumentError([f'Incorrect symmetry result: {field}'])


def check_sites(output, expected, scalar):
    # Same 4 bohr, 64 spacing allowance as comparison.json. Use rational
    # distances squared so even MPFR sites need no conversion to float.
    limit = 256 * Fraction(2)**(1 - scalar.precision_bits)
    geom = output['results']['symmetry']['symmetrized_geometry']
    require(geom['unit'] == 'bohr', 'geometry unit')
    points = []
    for atom, ref in zip(geom['atoms'], expected['symmetrized_geometry']['atoms'], strict=True):
        require(atom['element'] == ref['element'], 'element')
        point = list(map(exact.real_of_json, atom['position']))
        target = list(map(exact.real_of_json, ref['position']))
        require(len(point) == 3 and sum((x-y)**2 for x, y in zip(point, target, strict=True)) <= limit**2,
                'projected site')
        if points:
            distance = exact.real_of_json(output['thresholds']['symmetry_distance'])
            require(all(sum((x-y)**2 for x, y in zip(point, other)) > (4*distance)**2 for other in points),
                    'site separation')
        points.append(point)


def check_results(name, output, reference, scalar):
    result = output['results']
    s = result['symmetry']
    expected = reference['symmetry']
    off = name.endswith('-off')
    for key in ('detected_group', 'working_group', 'selection', 'enabled', 'geometry_used'):
        require(s[key] == expected[key], key)
    require(s['detected_group'] == GROUPS[name], 'detected_group')
    require(s['enabled'] is not off and s['geometry_used'] == ('original' if off else 'symmetrized'), 'usage')
    if name in DESCENTS:
        group, species, spin = DESCENTS[name]
        require(s['selection'] == 'partial_aufbau' and s['working_group'] == group, 'descent subgroup')
        event = dict(s['descent'])
        require(event.pop('source_catalogue')['working'] == s['detected'], 'descent source')
        require(event == {k: v for k, v in expected['descent'].items() if k != 'source_catalogue'}, 'descent')
        require(integer_value(event.pop('step')) == 0 and integer_value(event.pop('remaining')) == 1 and
                event == dict(stage='core', reason='partial_multiplet', species=species, spin=spin,
                              from_group=GROUPS[name], to_group=group), 'core split')
    else:
        require('descent' not in s and s['selection'] == ('off' if off else 'full'), 'selection')
        require(s['working_group'] == (None if off else GROUPS[name]), 'working_group')
    check_sites(output, expected, scalar)
    if off:
        require(s['working'] is s['occupations'] is result['orbitals']['spatial']['labels'] is None, 'off')
        return
    require(s['blocks'] == expected['blocks'], 'blocks')
    rank = sum(integer_value(b['copies'])*integer_value(b['dimension']) for b in s['blocks'])
    require(rank == integer_value(result['orthogonalization']['retained_count']), 'block rank')
    if name.startswith('sym-detect-'):
        order = {'Oh': 48, 'Ih': 120}[GROUPS[name]]
        require(len(s['working']['operations']) == order, 'group order')
        require(sum(integer_value(m['degree'])**2 for t in s['species'] for m in t['members']) == order,
                'species degrees')
        require(list(map(integer_value, s['adapted_coefficients']['shape'])) == [rank, rank], 'adapted shape')
        return
    require(s['occupations'] == expected['occupations'], 'occupations')
    if 'occupations' in output['input']['symmetry']:
        require(s['occupations'] == output['input']['symmetry']['occupations'], 'requested occupations')
    # SYM-EQ-012: every row exactly once, equally occupied within a copy.
    for index, spin in enumerate(('alpha', 'beta')):
        key = spin if spin in reference['orbitals'] else 'spatial'
        block = result['orbitals'][key]
        require(block['labels'] == reference['orbitals'][key]['labels'], f'{spin} labels')
        rows = {(b['species'], j, r) for b in s['blocks'] for j in range(integer_value(b['copies']))
                for r in range(integer_value(b['dimension']))}
        counts = Counter()
        copies = {}
        for label, value in zip(block['labels'], block['occupations'], strict=True):
            t, j = label['species'], integer_value(label['copy'])
            rows.remove((t, j, integer_value(label['row'])))
            occ = integer_value(value)
            require(occ in range(3 if key == 'spatial' else 2) and copies.setdefault((t, j), occ) == occ,
                    f'{spin} whole copy')
            if occ > (index if key == 'spatial' else 0):
                counts[t] += 1
        require(not rows and counts == Counter({o['species']: integer_value(o[spin]) for o in s['occupations']}),
                f'{spin} species counts and rows')
        require(sum(counts.values()) == integer_value(result['electron_counts']['n_'+spin]), f'{spin} total')


def check_symmetry(case, scalar, output, reference):
    try:
        echo = expected_echo(case, scalar, output=output)
        difference = first_difference(echo, output['input'], 'input')
        if difference:
            raise DocumentError([f'Incorrect symmetry run echo: {difference}'])
        if case.comparison.program in MP2_PROGRAMS:
            actual, expected = output['results'], reference['results']
            for key in ('enabled', 'detected_group', 'working_group', 'selection', 'geometry_used', 'occupations'):
                require(first_difference(actual['symmetry'][key], expected['symmetry'][key]) is None, key)
            for spin in ('alpha', 'beta'):
                require(first_difference(actual['mp2'][spin]['frozen'], expected['mp2'][spin]['frozen']) is None,
                        f'{spin} frozen IDs')
        else:
            check_results(case.name, output, reference['results'], scalar)
    except (KeyError, TypeError, ValueError, AttributeError) as error:
        raise DocumentError([f'Malformed symmetry result: {error}']) from error
