"""M8 checks of `results.ci.density` (docs/design/regression-harness.md#density-checks).

`check_record` verifies one document by itself: members, check records, copies of
one number, and the `rdm_*` limits against the checks they were applied to.
`check_density` also reads the files and compares a run with the archive of the
same scalar type. With t the archived `ci_spin_squared`:

  trace of a state, not zero            t times the exact integer
  trace that the electron count forbids exactly zero
  overlap and traces of a pair          t, against zero
  occupations, eigenvalues, norms       t, absolute, isolated roots only

Defects, limits, elements and signs of two runs are not compared.
"""

from collections import Counter
from math import comb
import re

from .documents import DocumentError, first_difference, integer_value
from .exact import real_of_json
from .jsontext import JsonNumber
from .quantities import read_quantity

RDM_LIMITS = ('rdm_trace', 'rdm_transition_trace', 'rdm_contraction', 'rdm_spin', 'rdm_energy', 'rdm_eigenvalue')
DEFAULTS = {'max_order': JsonNumber('2'), 'write': [], 'three_index': False, 'transitions': False}
STATUSES = ('passed', 'not_decisive', 'not_applicable')
ONE_BODY, TWO_INDEX, THREE_INDEX = ('one_particle', 'one_hole'), ('p', 'q', 'g'), ('t1', 't2', 't2_prime')
CONDITIONS = ONE_BODY + TWO_INDEX + THREE_INDEX
FAMILIES = {'trace': 'rdm_trace', 'transition_trace': 'rdm_transition_trace', 'contraction': 'rdm_contraction',
            'spin': 'rdm_spin', 'energy': 'rdm_energy'} | dict.fromkeys(CONDITIONS, 'rdm_eigenvalue')
SPINS = ('alpha', 'beta')
UNDECIDED = 'rounding_not_separated'


def require(ok, message):
    if not ok:
        raise DocumentError([message])


def same(a, b, where):
    difference = first_difference(a, b)
    require(difference is None, f'{where} differs: {difference}')


def members(node, names, where):
    require(isinstance(node, dict) and node.keys() == set(names), f'{where}: wrong members')


def array(node, where):
    require(isinstance(node, list), f'{where}: an array is required')
    return node


def integer(value, where):
    found = integer_value(value)
    require(found is not None, f'{where}: an integer is required')
    return found


def real(value, scalar, where):
    """The exact value of a real in the form of its scalar type."""
    require(isinstance(value, JsonNumber if scalar.name in ('binary32', 'binary64') else str),
            f'{where}: a number in the form of {scalar.name} is required')
    found = real_of_json(value)
    require(found is not None, f'{where}: a number is required')
    return found


def quantity(node, unit, scalar, where):
    members(node, ('value', 'unit'), where)
    require(node['unit'] == unit, f'{where}: the unit is {unit}')
    return real(node['value'], scalar, f'{where} value')


def identity(value):
    """A hashable form that keeps every member, not the order of the members."""
    if isinstance(value, dict):
        return 'object', tuple(sorted((key, identity(member)) for key, member in value.items()))
    if isinstance(value, list):
        return 'array', tuple(identity(member) for member in value)
    if isinstance(value, JsonNumber):
        return 'number', real_of_json(value)
    return type(value).__name__, value


def shown(key):
    """An identity in a message."""
    kind, value = key
    if kind == 'object':
        return ' '.join(f'{name} {shown(member)}' for name, member in value)
    if kind == 'array':
        return ' '.join(map(shown, value))
    return f'{float(value):.6g}' if kind == 'number' else str(value)


def same_records(a, b, where):
    """Two multisets of identities."""
    a, b = Counter(list(a)), Counter(list(b))
    difference = sorted(f'{shown(key)} ({a[key]} against {b[key]})' for key in a.keys() | b.keys() if a[key] != b[key])
    require(not difference, f'{where} differ: {"; ".join(difference[:3])}')


# ---------------------------------------------------------------------------
# One document by itself


def named(name, *keys):
    """An identity from a name and further identities."""
    return 'array', (('str', name), *keys)


def block(**values):
    return identity({key: JsonNumber(str(value)) if isinstance(value, int) else value for key, value in values.items()})


def check_condition(name, records, lowest, labels, scalar, where):
    """The blocks of one condition and its summary, which has a null block."""
    blocks = [r for r in records if r['block'] is not None]
    summaries = [r for r in records if r['block'] is None]
    require(len(summaries) == 1, f'{where}: one summary is required')
    summary = summaries[0]
    if summary['status'] == 'not_applicable':
        require(not blocks and lowest.get(name) is None, f'{where}: not applicable, but it has a value')
        return
    require(blocks, f'{where}: no block')
    for record in blocks:
        members(record['block'], ('removed_alpha', 'removed_beta', 'label'), f'{where} block')
        require(record['block']['label'] in labels, f'{where}: unknown label')
        for key in ('removed_alpha', 'removed_beta'):
            integer(record['block'][key], f'{where} {key}')
        require(record['status'] != 'not_applicable', f'{where}: a block that is not applicable')
    undecided = any(r['status'] == 'not_decisive' for r in blocks)
    require(summary['status'] == ('not_decisive' if undecided else 'passed'), f'{where}: status of the summary')
    require(summary['limit'] is None, f'{where}: the summary has no limit')
    value = real(summary['value'], scalar, f'{where} summary')
    require(value == min(real(r['value'], scalar, where) for r in blocks),
            f'{where}: the summary is not the least value')
    require(name in lowest and real(lowest[name], scalar, where) == value,
            f'{where}: lowest_eigenvalues is not the summary')


def check_records(records, expected, zeros, conditions, lowest, labels, scalar, where):
    """The records of a root or pair. `expected`: identities of (check, block) other
    than the conditions; `zeros`: those that are exactly zero. Returns the values by
    identity, the applied limits, and the names of the undecided checks."""
    values, applied, undecided, by_condition = {}, [], set(), {name: [] for name in conditions}
    for record in array(records, where):
        members(record, ('check', 'block', 'status', 'value', 'limit', 'reason'), f'{where} record')
        name, status, limit = record['check'], record['status'], record['limit']
        require(isinstance(name, str), f'{where}: the name of a check is a string')
        key = name, identity(record['block'])
        at = f'{where}: {name} {shown(key[1])}'
        require(key not in values, f'{at}: repeated')
        require(status in STATUSES, f'{at}: unknown status')
        reasons = {'passed': (None,), 'not_decisive': (UNDECIDED,),
                   'not_applicable': ('not_requested', 'empty_spectrum') if name in CONDITIONS else ('not_requested',)}
        require(record['reason'] in reasons[status], f'{at}: status and reason disagree')
        if name in by_condition:
            by_condition[name].append(record)
        summary = name in CONDITIONS and record['block'] is None
        if status == 'not_applicable':
            require(record['block'] is None and record['value'] is None and limit is None,
                    f'{at}: not applicable, but it has a block, value or limit')
            values[key] = None
            continue
        value = values[key] = real(record['value'], scalar, f'{at} value')
        if name not in CONDITIONS:
            require(value >= 0, f'{at}: a negative defect')
        if key in zeros:
            require(status == 'passed' and value == 0 and real(limit, scalar, f'{at} limit') == 0,
                    f'{at}: an exact zero with a limit of zero is required')
        elif status == 'not_decisive':
            undecided.add(name)
            require(limit is None, f'{at}: undecided, but it has a limit')
        elif not summary:
            bound = real(limit, scalar, f'{at} limit')
            require(bound > 0, f'{at}: the limit is not positive')
            require(value >= -bound if name in CONDITIONS else value <= bound, f'{at}: passed outside its limit')
            applied.append((name, record['block'], bound))
    same_records([named(*key) for key in values if key[0] not in by_condition],
                 [named(*key) for key in expected], where)
    for name, found in by_condition.items():
        check_condition(name, found, lowest, labels, scalar, f'{where}: {name}')
    return values, applied, undecided


def limit_records(subject, applied):
    """The members of `thresholds` that belong to applied limits: (family, identity, limit)."""
    return [(FAMILIES[name], identity(subject | ({'check': name} if name in CONDITIONS else {}) | (place or {})), bound)
            for name, place, bound in applied]


def check_root(entry, index, density, labels, active, scalar):
    where = f'density root {index}'
    order = integer(density['max_order'], 'density max_order')
    members(entry, ('root', 'cluster_size', 'natural_occupations', 'traces', 'contraction_defects', 'energy',
                    'energy_defect', 'spin_squared', 'spin_squared_summed', 'lowest_eigenvalues', 'checks',
                    'side_cars'), where)
    require(integer(entry['root'], where) == index, f'{where}: wrong index')
    require(integer(entry['cluster_size'], where) >= 1, f'{where}: cluster_size')

    found = {}
    for item in array(entry['natural_occupations'], f'{where} occupations'):
        members(item, ('label', 'code', 'occupations'), f'{where} occupations')
        label = item['label']
        require(label not in found, f'{where}: repeated occupation label {label}')
        require(label in labels and integer(item['code'], where) == labels[label], f'{where}: occupation label or code')
        found[label] = len([real(x, scalar, f'{where} occupation') for x in array(item['occupations'], where)])
    require(found == Counter(active), f'{where}: sizes of the occupation labels')

    traces = {}
    for item in array(entry['traces'], f'{where} traces'):
        members(item, ('order', 'k_alpha', 'value', 'exact'), f'{where} trace')
        key = integer(item['order'], where), integer(item['k_alpha'], where)
        require(key not in traces, f'{where}: repeated trace')
        traces[key] = real(item['value'], scalar, f'{where} trace'), integer(item['exact'], where)
    spins = {}
    for item in array(entry['contraction_defects'], f'{where} contraction_defects'):
        members(item, ('order', 'removed_spin', 'value'), f'{where} contraction defect')
        key = block(order=integer(item['order'], where), removed_spin=item['removed_spin'])
        require(key not in spins, f'{where}: repeated contraction defect')
        spins[key] = real(item['value'], scalar, f'{where} contraction defect')
        require(spins[key] >= 0, f'{where}: negative contraction defect')

    orders = range(1, order + 1)
    places = {(k, m): ('trace', block(order=k, k_alpha=m)) for k in orders for m in range(k + 1)}
    require(traces.keys() == places.keys(), f'{where}: orders of the traces')
    structure = [('structural_zero', block(order=k)) for k in orders]
    contractions = {('contraction', block(order=k, removed_spin=s)) for k in orders[1:] for s in (*SPINS, 'summed')}
    same_records(spins, [key for _, key in contractions], f'{where} contraction_defects')
    null = identity(None)
    rest = ([*contractions, ('spin', block(form='spin_blocks')), ('spin', block(form='spin_summed')), ('energy', null)]
            if order > 1 else [('contraction', null), ('spin', null), ('energy', null)])
    zeros = {*structure, *(places[key] for key, (_, exact) in traces.items() if exact == 0)}

    lowest = entry['lowest_eigenvalues']
    require(isinstance(lowest, dict) and lowest.keys() in ({*ONE_BODY, *TWO_INDEX}, {*CONDITIONS}),
            f'{where}: wrong members of lowest_eigenvalues')
    values, applied, undecided = check_records(entry['checks'], [*structure, *places.values(), *rest], zeros,
                                               CONDITIONS, lowest, labels, scalar, f'{where} checks')
    for key, (value, exact) in traces.items():
        require(exact != 0 or value == 0, f'{where}: a trace that is not exactly zero')
    for key, value in spins.items():
        require(values['contraction', key] == value, f'{where}: a contraction defect is not that of its check')
    for key, unit in (('energy', 'hartree'), ('energy_defect', 'hartree'), ('spin_squared', 'dimensionless'),
                      ('spin_squared_summed', 'dimensionless')):
        if order == 1:
            require(entry[key] is None, f'{where} {key}: null is required at max_order 1')
        else:
            value = quantity(entry[key], unit, scalar, f'{where} {key}')
            require(key != 'energy_defect' or abs(value) == values['energy', null],
                    f'{where}: energy_defect is not that of its check')
    require((order > 1) == (values['energy', null] is not None), f'{where}: energy check and max_order disagree')
    require(isinstance(entry['side_cars'], dict), f'{where}: side_cars')
    return limit_records({'root': entry['root']}, applied), undecided


def check_pair(entry, roots, electrons, labels, scalar):
    members(entry, ('bra', 'ket', 'trace', 'overlap', 'frobenius_norm', 'checks', 'side_car'), 'density pair')
    bra, ket = integer(entry['bra'], 'bra'), integer(entry['ket'], 'ket')
    where = f'density pair {bra}, {ket}'
    require(0 <= bra < ket < roots, f'{where}: wrong roots')
    for key in ('trace', 'frobenius_norm'):
        members(entry[key], SPINS, f'{where} {key}')
        for spin in SPINS:
            value = real(entry[key][spin], scalar, f'{where} {key}')
            require(key == 'trace' or value >= 0, f'{where}: negative norm')
    real(entry['overlap'], scalar, f'{where} overlap')
    traces = {spin: ('transition_trace', block(spin=spin)) for spin in SPINS}
    zero = 'structural_zero', identity(None)
    _, applied, undecided = check_records(
        entry['checks'], [zero, *traces.values()], {zero, *(traces[s] for s in SPINS if electrons[s] == 0)},
        (), {}, labels, scalar, f'{where} checks')
    require(isinstance(entry['side_car'], dict), f'{where}: side_car')
    return limit_records({'bra': entry['bra'], 'ket': entry['ket']}, applied), undecided


def check_warnings(warnings, undecided):
    """One warning about density checks lists every undecided check."""
    texts = [w for w in array(warnings, 'warnings') if isinstance(w, str) and 'density checks' in w]
    require(not undecided or any(undecided <= set(re.findall(r'\w+', w)) for w in texts),
            f'No warning lists the undecided density checks {", ".join(sorted(undecided))}')


def check_record(document, scalar):
    """Raise DocumentError unless the density record of a document agrees with itself."""
    try:
        ci, thresholds = document['results']['ci'], document['thresholds']
        require('density' in ci, 'The density record is missing')
        density = ci['density']
        require(isinstance(density, dict), 'Invalid density record')
        members(density, {'max_order', 'electrons', 'roots'} | (density.keys() & {'transitions'}), 'density')
        require(1 <= integer(density['max_order'], 'density max_order') <= 4, 'density max_order')
        members(density['electrons'], SPINS, 'density electrons')
        electrons = {spin: integer(density['electrons'][spin], 'density electrons') for spin in SPINS}
        labels = label_codes(ci)
        active = [orbital['label'] for orbital in ci['orbitals']['active']]
        roots = array(density['roots'], 'density roots')
        require(len(roots) == len(ci['roots']), 'density root count differs from the CI roots')
        applied, undecided = [], set()
        found = [check_root(entry, i, density, labels, active, scalar) for i, entry in enumerate(roots)]
        if 'transitions' in density:
            pairs = array(density['transitions'], 'density transitions')
            found += [check_pair(entry, len(roots), electrons, labels, scalar) for entry in pairs]
            count = len({(integer_value(p['bra']), integer_value(p['ket'])) for p in pairs})
            require(count == len(pairs) == comb(len(roots), 2), 'density pairs are missing or repeated')
        for limits, names in found:
            applied += limits
            undecided |= names
        listed = []
        for family in RDM_LIMITS:
            for record in array(thresholds.get(family), family):
                require(isinstance(record, dict) and 'limit' in record, f'{family}: a limit is required')
                listed.append((family, identity(without(record, 'limit')), real(record['limit'], scalar, family)))
        for family in RDM_LIMITS:
            # The number is part of the identity here: both are of one run.
            own, stated = ([named(family, key, ('number', bound)) for f, key, bound in entries if f == family]
                           for entries in (applied, listed))
            same_records(stated, own, f'{family} and the limits of the checks')
        check_warnings(document.get('warnings'), undecided)
    except (AttributeError, IndexError, KeyError, TypeError, ValueError) as error:
        raise DocumentError([f'Invalid density record: {type(error).__name__}: {error}']) from None


def without(record, name):
    return {key: value for key, value in record.items() if key != name}


def label_codes(ci):
    found = {}
    for item in ci['blocking']['labels']:
        require(item['label'] not in found, 'repeated blocking label')
        found[item['label']] = integer(item['code'], 'label code')
    return found


# ---------------------------------------------------------------------------
# Files. Each is read once, with its checksum, size and layout.


def read_file(description, shape, packing, directory, scalar, where):
    found = read_quantity(description, where, directory, scalar, spin_blocks=True)
    require(found.unit == 'dimensionless' and not found.is_complex and found.shape == shape, f'{where}: unit or shape')
    stated = description.get('packing')
    if stated is not None:
        stated = integer(stated['order'], where), integer(stated['orbitals'], where)
    require(stated == packing, f'{where}: packing')
    return found.values


def packed_length(order, n):
    return sum(comb(comb(n, m) * comb(n, order - m) + 1, 2) for m in range(order + 1))


def packed_blocks(values, order, n):
    """(squared norm, trace) of every spin block: canonical tuples, upper triangle by columns."""
    found, start = [], 0
    for m in range(order + 1):
        norm = trace = 0
        for j in range(comb(n, m) * comb(n, order - m)):
            diagonal = values[start + j]
            norm += 2 * sum(x * x for x in values[start:start + j] if x) + diagonal * diagonal
            trace += diagonal
            start += j + 1
        found.append((norm, trace))
    return found


def norms_agree(x, y, limit):
    """|sqrt(x) - sqrt(y)| <= limit for exact squares, without a square root."""
    rest = x + y - limit * limit
    return rest <= 0 or rest * rest <= 4 * x * y


def state_files(entry, density, n, directory, scalar, limit):
    """Squared norms by file name, after the checks of names, shapes and traces."""
    index, electrons = integer_value(entry['root']), sum(integer_value(v) for v in density['electrons'].values())
    exact = {(integer_value(t['order']), integer_value(t['k_alpha'])): integer_value(t['exact'])
             for t in entry['traces']}
    norms = {}
    for name, description in entry['side_cars'].items():
        where = f'density root {index} {name}'
        match = re.fullmatch(rf'ci_rdm([1-4])(_sum)?_root{index}', name)
        require(match is not None and int(match[1]) <= integer_value(density['max_order']), f'{where}: unknown file')
        order = int(match[1])
        if match[2]:
            require(order <= 2, f'{where}: unknown file')
            values = read_file(description, (n,) * (2 * order), None, directory, scalar, where)
            # Axes [p, q] and [p, q, r, s], first index fastest: p = q, and p = r with q = s.
            size = n ** order
            blocks = [(sum(x * x for x in values), sum(values[i * (size + 1)] for i in range(size)))]
            targets = [electrons if order == 1 else electrons * (electrons - 1)]
        else:
            values = read_file(description, (packed_length(order, n),), (order, n), directory, scalar, where)
            blocks, targets = packed_blocks(values, order, n), [exact[order, m] for m in range(order + 1)]
        for m, ((_, trace), target) in enumerate(zip(blocks, targets, strict=True)):
            require(abs(trace - target) <= limit * target, f'{where}: trace {m} of the elements is not {target}')
        norms[name] = [norm for norm, _ in blocks]
    return norms


def pair_file(entry, ci, codes, directory, scalar, limit):
    """Squared norms of the alpha and the beta matrix, [p, q, spin] with p fastest."""
    n, bra, ket = len(codes), integer_value(entry['bra']), integer_value(entry['ket'])
    where = f'density pair {bra}, {ket} file'
    labels, electrons = label_codes(ci), ci['density']['electrons']
    change = labels[ci['roots'][bra]['label']] ^ labels[ci['roots'][ket]['label']]
    values, norms = read_file(entry['side_car'], (n, n, 2), None, directory, scalar, where), []
    for s, spin in enumerate(SPINS):
        plane, occupied = values[s * n * n:(s + 1) * n * n], integer_value(electrons[spin]) > 0
        require(all(x == 0 or (occupied and codes[i % n] ^ codes[i // n] == change) for i, x in enumerate(plane)),
                f'{where}: RDM-EQ-005: a forbidden {spin} element is not zero')
        require(abs(sum(plane[::n + 1])) <= limit, f'{where}: {spin} trace of the elements')
        norms.append(sum(x * x for x in plane))
        require(norms_agree(norms[-1], real_of_json(entry['frobenius_norm'][spin]) ** 2, limit),
                f'{where}: {spin} norm of the elements is not the reported one')
    return norms


def check_files(ci, directory, scalar, limit):
    """The norms of all files of a run, of roots and of pairs."""
    density, labels = ci['density'], label_codes(ci)
    codes = [labels[orbital['label']] for orbital in ci['orbitals']['active']]
    return ([state_files(entry, density, len(codes), directory, scalar, limit) for entry in density['roots']],
            [pair_file(entry, ci, codes, directory, scalar, limit) for entry in density.get('transitions', [])])


# ---------------------------------------------------------------------------
# A run and its archive


def close(a, b, limit, where):
    if a is None or b is None:
        require(a is None and b is None, f'{where}: null differs')
        return
    require(abs(real_of_json(a) - real_of_json(b)) <= limit, f'{where} differs by more than {float(limit):.3g}')


def degenerate(root, density_root):
    """A partner in another label (no single full-group label) or in the same one."""
    return root['full_group_label'] is None or integer_value(density_root['cluster_size']) != 1


def compare_checks(new, old, limit, minima, where):
    a, b = ({(r['check'], identity(r['block'])): r for r in records} for records in (new, old))
    state = lambda found: [named(name, key, identity(r['status']), identity(r['reason']))  # noqa: E731
                           for (name, key), r in found.items()]
    same_records(state(a), state(b), f'{where} states')
    for key, record in b.items():
        if minima and key[0] in CONDITIONS:
            close(a[key]['value'], record['value'], limit, f'{where}: lowest eigenvalue of {key[0]} {shown(key[1])}')


def compare_descriptions(new, old, where):
    # The checksum is one of a run; names, shape and layout are discrete.
    same(without(new, 'sha256'), without(old, 'sha256'), where)


def compare_norms(new, old, limit, where):
    for i, (x, y) in enumerate(zip(new, old, strict=True)):
        require(norms_agree(x, y, limit), f'{where}: Frobenius norm {i} differs by more than {float(limit):.3g}')


def compare_limits(new, old):
    """The identities of the applied limits, with multiplicity; not the limits."""
    for family in RDM_LIMITS:
        same_records(*([identity(without(r, 'limit')) for r in t[family]] for t in (new, old)), f'{family} records')


def check_density(document, directory, saved, saved_directory, scalar):
    """Raise DocumentError unless both documents are consistent and their invariants agree."""
    for item in (document, saved):
        check_record(item, scalar)
    ci, archive = document['results']['ci'], saved['results']['ci']
    new, old = ci['density'], archive['density']
    limit = real_of_json(saved['thresholds']['ci_spin_squared'])
    require(limit is not None and limit > 0, 'Invalid archived CI spin threshold')
    same(sorted(new), sorted(old), 'density members')
    for key in ('max_order', 'electrons'):
        same(new[key], old[key], f'density {key}')
    require(len(new['roots']) == len(old['roots']), 'density root count differs')
    compare_limits(document['thresholds'], saved['thresholds'])
    isolated = []
    for r, (a, b) in enumerate(zip(new['roots'], old['roots'])):
        where = f'density root {r}'
        single = not degenerate(archive['roots'][r], b)
        isolated.append(single)
        for key in ('root', 'cluster_size'):
            same(a[key], b[key], f'{where} {key}')
        for key, names in (('traces', ('order', 'k_alpha', 'exact')),
                           ('contraction_defects', ('order', 'removed_spin'))):
            same_records(*([identity({n: t[n] for n in names}) for t in d[key]] for d in (a, b)),
                         f'{where} exact {key}')
        for t in a['traces']:
            # Relative to the exact integer; the exact zeros were checked.
            close(t['value'], t['exact'], limit * real_of_json(t['exact']), f'{where} trace, order {t["order"].text}')
        x, y = ({o['label']: o for o in d['natural_occupations']} for d in (a, b))
        same({k: [v['code'], len(v['occupations'])] for k, v in x.items()},
             {k: [v['code'], len(v['occupations'])] for k, v in y.items()}, f'{where} occupation labels')
        same(sorted(a['lowest_eigenvalues']), sorted(b['lowest_eigenvalues']), f'{where} conditions')
        if single:
            for label in y:
                for i, (p, q) in enumerate(zip(x[label]['occupations'], y[label]['occupations'])):
                    close(p, q, limit, f'{where} natural occupation {label}[{i}]')
            for key, value in b['lowest_eigenvalues'].items():
                close(a['lowest_eigenvalues'][key], value, limit, f'{where} lowest eigenvalue {key}')
        compare_checks(a['checks'], b['checks'], limit, single, f'{where} checks')
        same(sorted(a['side_cars']), sorted(b['side_cars']), f'{where} files')
        for key, description in b['side_cars'].items():
            compare_descriptions(a['side_cars'][key], description, f'{where} {key}')
    pairs = list(zip(new.get('transitions', []), old.get('transitions', []), strict=True))
    for a, b in pairs:
        same([a['bra'], a['ket']], [b['bra'], b['ket']], 'density pair')
        bra, ket = integer_value(b['bra']), integer_value(b['ket'])
        where = f'density pair {bra}, {ket}'
        # Orthogonal roots: the overlap and both traces vanish for any sign.
        close(a['overlap'], JsonNumber('0'), limit, f'{where} overlap')
        for spin in SPINS:
            close(a['trace'][spin], JsonNumber('0'), limit, f'{where} {spin} trace')
            if isolated[bra] and isolated[ket]:
                close(a['frobenius_norm'][spin], b['frobenius_norm'][spin], limit, f'{where} {spin} norm')
        compare_checks(a['checks'], b['checks'], limit, False, f'{where} checks')
        compare_descriptions(a['side_car'], b['side_car'], f'{where} file')
    norms, archived = (check_files(c, d, scalar, limit) for c, d in ((ci, directory), (archive, saved_directory)))
    for r, (x, y) in enumerate(zip(norms[0], archived[0])):
        for key in y if isolated[r] else ():
            compare_norms(x[key], y[key], limit, f'density root {r} {key}')
    for (a, _), x, y in zip(pairs, norms[1], archived[1]):
        bra, ket = integer_value(a['bra']), integer_value(a['ket'])
        if isolated[bra] and isolated[ket]:
            compare_norms(x, y, limit, f'density pair {bra}, {ket} file')
