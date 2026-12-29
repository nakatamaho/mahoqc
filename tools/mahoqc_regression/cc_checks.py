"""M9: results.cc beyond the quantities of comparison.json.

docs/design/regression-harness.md, "CC checks", states what is checked within one
output and what is compared with the archive.
"""

from fractions import Fraction
import math

from .documents import DocumentError, first_difference, integer_value
from .exact import NumberError, parse_scalar_tag, real_of_json
from .jsontext import JsonNumber, get_path, load_file
from .quantities import QuantityError, read_quantity

SPINS = ('alpha', 'beta')
MODELS = ('ccsd', 'ccsd(t)')
DEFAULTS = {'model': 'ccsd', 'formulation': 'auto', 'frozen_core': JsonNumber('0'),
            'diis_size': JsonNumber('8'), 'memory_mib': JsonNumber('512')}
BLOCKS = {'rhf': ('alpha_occupied_virtual', 'beta_occupied_virtual'),
          'rohf': ('alpha_open_virtual', 'beta_closed_open', 'sum_closed_virtual')}
WARNING = 'spin_squared is that of the reference determinant'
# Archives of the same milestone that must give the same number: the other
# formulation, and full CI for two electrons.
SAME = {'cc-water-r-blocks': 'cc-water-r-triples', 'cc-water-r-core-blocks': 'cc-water-r-core',
        'cc-water-2r-blocks': 'cc-water-2r-triples', 'cc-water-2r-core-blocks': 'cc-water-2r-core',
        'cc-water-r-ccsd': 'cc-water-r-triples', 'cc-water-2r-ccsd': 'cc-water-2r-triples',
        'cc-ch2-singlet-blocks': 'cc-ch2-singlet-rhf'}
FULL_CI = {'cc-h2-rhf-fci': 'ci-h2-singlet-fci', 'cc-h2-uhf-triplet': 'ci-h2-triplet-fci'}
# Published full CI of water, docs/verification/cc.md, "Published values", and
# whether CCSD(T) is above it.
WATER = {'cc-water-r-triples': ('-76.241860', True), 'cc-water-2r-triples': ('-75.951665', False)}
# Beside half a unit of the last printed digit, the same section, in hartree.
PUBLISHED = Fraction(1, 10**9)


def require(ok, message):
    if not ok:
        raise DocumentError([f'CC: {message}'])


def real(node, what, scalar):
    """A dimensionless number in the form that an output of this type has."""
    value = real_of_json(node)
    require(value is not None, f'{what} is not a number')
    require(isinstance(node, JsonNumber if scalar.name in ('binary32', 'binary64') else str),
            f'{what} has not the number form of {scalar.tag}')
    return value


def positive(node, what, scalar):
    value = real(node, what, scalar)
    require(value > 0, f'{what} is not positive')
    return value


def energy(node, what, scalar):
    members(node, ('value', 'unit'), what)
    require(node['unit'] == 'hartree', f'{what} is not a quantity in hartree')
    return real(node['value'], what, scalar)


def root(value, scalar):
    """The square root, rounded down far below the precision of the type."""
    bits = 2 * scalar.precision_bits
    return Fraction(math.isqrt(math.floor(value * 4**bits)), 2**bits)


def count(node, what):
    value = integer_value(node)
    require(value is not None and value >= 0, f'{what} is not a count')
    return value


def members(node, names, what):
    require(node.keys() == set(names), f'{what} has wrong members')


def cc_echo(controls, method, scalar):
    """The object `cc` as a successful run echoes it: complete, and never `auto`."""
    if not isinstance(controls, dict) or not controls.keys() <= DEFAULTS.keys() | {'max_iterations'}:
        raise DocumentError(['Invalid cc controls'])
    echo = DEFAULTS | {'max_iterations': JsonNumber('300' if scalar.name == 'mpfr' else '100')} | controls
    if echo['formulation'] == 'auto':
        echo['formulation'] = 'closed_shell' if method == 'rhf' else 'spin_orbital'
    return echo


def check_solver(cc, controls, limits, near, scalar):
    solver = cc['solver']
    members(solver, ('iterations', 'residual', 'energy_change', 'history'), 'solver')
    rows = solver['history']
    require(count(solver['iterations'], 'iterations') == len(rows) <= integer_value(controls['max_iterations']),
            'the number of iterations is not that of the history')
    correlation = energy(cc['ccsd']['correlation'], 'correlation', scalar)
    if not rows:
        require(solver['residual'] is None and solver['energy_change'] is None and correlation == 0,
                'an empty history with a residual, an energy change or a correlation energy')
        return
    last = None
    for number, row in enumerate(rows, 1):
        members(row, ('iteration', 'correlation_energy', 'energy_change', 'residual', 'diis_pairs'), 'history')
        require(integer_value(row['iteration']) == number, 'the rows of the history are not numbered from one')
        value, residual = (energy(row[k], 'history', scalar) for k in ('correlation_energy', 'residual'))
        require(residual >= 0, f'row {number} has a negative residual')
        pairs = count(row['diis_pairs'], 'diis_pairs')
        require(pairs == 0 or 2 <= pairs <= min(number - 1, integer_value(controls['diis_size'])),
                f'row {number} has {pairs} DIIS pairs')
        converged = False
        if number == 1:
            require(row['energy_change'] is None, 'the first row has an energy change')
        else:
            change = energy(row['energy_change'], 'history', scalar)
            require(near(change, value, -last), f'the energy change of row {number} is not that of the energies')
            converged = residual < limits['cc_residual'] and abs(change) < limits['cc_energy_change']
        require(converged == (number == len(rows)), f'row {number} of {len(rows)} against the two thresholds')
        last = value
    for key, row_key in (('residual', 'residual'), ('energy_change', 'energy_change')):
        require(solver[key] == rows[-1][row_key], f'solver.{key} is not that of the last row')
    require(near(last, correlation), 'the last energy of the history is not the correlation energy')


def check_excitation(record, double, cc, counts, rank, what):
    """Members, spins and orbital numbers of one amplitude, a single or a double."""
    keys = ('spins' if double else 'spin', 'occupied', 'virtual')
    members(record, (*keys, 'value'), what)
    require(not double or all(isinstance(record[k], list) and len(record[k]) == 2 for k in keys), f'{what}: not two of each')
    spins, occupied, virtual = (record[k] if double else [record[k]] for k in keys)
    allowed = [['alpha', 'beta']] if double else [['alpha']]
    if cc['formulation'] != 'closed_shell':
        allowed += [[s] * len(spins) for s in SPINS]
    require(spins in allowed, f'{what}: the spins {spins}')
    occupied, virtual = ([count(k, what) for k in numbers] for numbers in (occupied, virtual))
    for s, i, a in zip(spins, occupied, virtual):
        frozen = [integer_value(k) for k in cc[s]['frozen']]
        require(i < counts[s] and i not in frozen, f'{what}: {i} is not an active occupied orbital')
        require(counts[s] <= a < rank, f'{what}: {a} is not a virtual orbital')
    require(not double or spins[0] != spins[1] or occupied[0] < occupied[1] and virtual[0] < virtual[1],
            f'{what}: a pair of equal spins is not increasing')


def check_amplitudes(cc, method, counts, rank, rough, limit, scalar):
    a = cc['amplitudes']
    members(a, ('singles_norm', 'doubles_norm', 't1_diagnostic', 'largest_singles', 'largest_doubles'), 'amplitudes')
    norms = [real(a[k], k, scalar) for k in ('singles_norm', 'doubles_norm')]
    require(min(norms) >= 0, 'a negative norm')
    correlated = sum(integer_value(cc[s]['active_occupied']) for s in SPINS)
    if method != 'rhf' or correlated == 0:
        require(a['t1_diagnostic'] is None, 't1_diagnostic must be null')
    else:
        # CC-EQ-036; singles_norm counts both spins.
        t1 = real(a['t1_diagnostic'], 't1_diagnostic', scalar)
        squared = norms[0]**2
        require(t1 >= 0 and abs(2 * correlated * t1**2 - squared) <= rough * squared,
                't1_diagnostic is not that of singles_norm')
    for key, norm in zip(('largest_singles', 'largest_doubles'), norms):
        for x in a[key]:
            check_excitation(x, key == 'largest_doubles', cc, counts, rank, key)
        sizes = [abs(real(x['value'], key, scalar)) for x in a[key]]
        require(len(sizes) <= 5 and sizes == sorted(sizes, reverse=True) and all(sizes)
                and bool(sizes) == (norm > 0) and all(x <= norm * (1 + rough) for x in sizes),
                f'{key} do not fit the norm')
    if limit is None:
        require(cc['symmetry'] is None, 'forbidden amplitudes without symmetry')
        return
    members(cc['symmetry'], ('forbidden_singles', 'forbidden_doubles'), 'symmetry')
    for key, value in cc['symmetry'].items():
        require(0 <= real(value, key, scalar) <= limit, f'{key} is above cc_forbidden')
    # limit = 8 sqrt(e) max(1, |t|), with rough = 64 e.
    require(abs(limit**2 - rough * max(1, norms[0]**2 + norms[1]**2)) <= rough * limit**2,
            'cc_forbidden is not that of the amplitudes')


def check_orbitals(record, results, frozen_core, gate, scalar):
    """The orbitals of each spin, of results.cc or results.mp2 with any reference."""
    rank = integer_value(results['orthogonalization']['retained_count'])
    for s in SPINS:
        spin, whole = record[s], integer_value(results['electron_counts'][f'n_{s}'])
        members(spin, ('frozen', 'active_occupied', 'active_virtual', 'gap', 'freeze_gap'), s)
        frozen = [integer_value(k) for k in spin['frozen']]
        require(len(set(frozen)) == len(frozen) == frozen_core and all(k in range(whole) for k in frozen),
                f'the frozen orbitals of {s}')
        require(integer_value(spin['active_occupied']) == whole - frozen_core
                and integer_value(spin['active_virtual']) == rank - whole, f'the active orbitals of {s}')
        for key, absent in (('gap', whole in (0, rank)), ('freeze_gap', frozen_core in (0, whole))):
            require((spin[key] is None) == absent, f'{s} {key} is null, or is not')
            require(absent or energy(spin[key], key, scalar) > gate, f'{s} {key} is not above the gate')


def check_reference(cc, results, method, frozen_core, metric_limit, rough, scalar):
    """The reference checks and the orbitals of each spin, of results.cc or, with ROHF, results.mp2."""
    checks = cc['reference_checks']
    members(checks, ('spectrum', 'stationarity', 'metric_defect', 'fock_coupling'), 'reference_checks')
    spectrum, stationary = checks['spectrum'], checks['stationarity']
    members(spectrum, ('defect', 'scale', 'resolution', 'gate'), 'spectrum')
    members(stationary, ('scale', 'limit', 'blocks'), 'stationarity')
    defect, scale, resolution, gate = (energy(spectrum[k], k, scalar) for k in ('defect', 'scale', 'resolution', 'gate'))
    require(resolution > 0, 'the resolution is not positive')
    require(defect >= 0 and scale >= 1 and gate == max(resolution, 4 * defect), 'the gate is not max(d, 4r)')
    require(abs(resolution**2 - rough * scale**2) <= rough * resolution**2, 'the resolution is not that of the scale')
    stationary_scale, limit = (energy(stationary[k], k, scalar) for k in ('scale', 'limit'))
    require(limit > 0, 'the stationarity limit is not positive')
    require(stationary_scale >= 1 and abs(limit**2 - rough * stationary_scale**2) <= rough * limit**2,
            'the stationarity limit is not that of its scale')
    members(stationary['blocks'], BLOCKS.get(method, BLOCKS['rhf']), 'stationarity.blocks')
    for key, value in stationary['blocks'].items():
        require(0 <= energy(value, key, scalar) <= limit, f'{key} is above the stationarity limit')
    members(checks['metric_defect'], ('scf', 'semicanonical'), 'metric_defect')
    for key, node in checks['metric_defect'].items():
        if key == 'semicanonical' and method != 'rohf':
            require(node is None, 'semicanonical metric without ROHF')
            continue
        members(node, SPINS, f'metric_defect.{key}')
        require(all(0 <= real(node[s], key, scalar) <= metric_limit for s in SPINS), f'the {key} metric is above its limit')
    members(checks['fock_coupling'], SPINS, 'fock_coupling')
    require(all(energy(checks['fock_coupling'][s], 'fock_coupling', scalar) >= 0 for s in SPINS), 'a negative fock_coupling')

    functions, rank = (integer_value(results['orthogonalization'][k]) for k in ('ao_count', 'retained_count'))
    # a_K = 32 K e / (1 - K e), with rough = 64 e. cc_metric is not below it and exceeds it for a large
    # condition number of the overlap; the reduction limit keeps a_K.
    unit = functions * rough / 64
    allowance = 32 * unit / (1 - unit)
    # The margin leaves small changes to the comparison with the archive.
    require(metric_limit * 65536 >= allowance * 65535, 'the metric limit is below 32 K e / (1 - K e)')
    semicanonical = cc['semicanonical']
    if method == 'rohf':
        members(semicanonical, SPINS, 'semicanonical')
    else:
        require(semicanonical is None, 'semicanonical orbitals without ROHF')
    check_orbitals(cc, results, frozen_core, gate, scalar)
    defects = []
    for s in SPINS:
        spin, whole = cc[s], integer_value(results['electron_counts'][f'n_{s}'])
        if method == 'rohf':
            node = semicanonical[s]
            members(node, ('occupied_energies', 'virtual_energies', 'reduction_defect', 'reduction_limit'), s)
            levels = [energies(node[k], n, scalar) for k, n in (('occupied_energies', whole), ('virtual_energies', rank - whole))]
            require(all(scale >= abs(x) for x in levels[0] + levels[1]), 'a level above the scale of the spectrum')
            require(spin['gap'] is None or abs(min(levels[1]) - max(levels[0]) - energy(spin['gap'], 'gap', scalar))
                    <= rough * scale, f'the gap of {s} is not that of its levels')
            defects.append(energy(node['reduction_defect'], 'reduction_defect', scalar))
            allowed = energy(node['reduction_limit'], 'reduction_limit', scalar)
            require(allowed > 0, f'the reduction_limit of {s} is not positive')
            require(0 <= defects[-1] <= allowed, f'the reduction of {s}')
            # The code takes the norm of both Fock blocks after the step: the levels plus the defect.
            norm = root(sum(x**2 for x in levels[0] + levels[1]), scalar)
            require(abs(allowed - allowance * max(1, norm)) <= allowance * (root(2, scalar) * defects[-1] + rough * norm),
                    f'the reduction_limit of {s} is not that of its levels')
    require(not defects or max(defects) == defect, 'the defect is not the larger reduction defect')


def energies(node, size, scalar):
    members(node, ('unit', 'shape', 'values'), 'semicanonical energies')
    require(node['unit'] == 'hartree' and [integer_value(n) for n in node['shape']] == [size]
            and len(node['values']) == size, 'semicanonical energies')
    return [real(x, 'semicanonical energy', scalar) for x in node['values']]


def check_record(document, scalar):
    """Everything that one output must satisfy by itself."""
    try:
        controls, method = document['input']['cc'], document['input']['method']['name']
        results = document['results']
        cc, thresholds = results['cc'], document['thresholds']
        e = Fraction(2)**(1 - scalar.precision_bits)

        def near(result, *terms):
            """A sum, on the scale of its largest term: a fixed scale would hide small terms."""
            return abs(result - sum(terms)) <= 16 * e * max(map(abs, (result, *terms)))
        members(cc, ('model', 'formulation', 'reference_energy', 'ccsd', 'triples', 'solver', 'amplitudes', *SPINS,
                     'reference_checks', 'semicanonical', 'symmetry', 'memory'), 'results.cc')
        require(cc['model'] == controls['model'] in MODELS and cc['formulation'] == controls['formulation'],
                'model or formulation differ from the echo')
        with_triples = cc['model'] == 'ccsd(t)'
        ccsd, triples = cc['ccsd'], cc['triples']
        members(ccsd, ('correlation', 'total', 'singles', 'same_spin', 'opposite_spin'), 'ccsd')
        require(cc['reference_energy'] == results['energy']['total'], 'reference_energy is not energy.total')
        reference = energy(cc['reference_energy'], 'reference_energy', scalar)
        total, correlation = (energy(ccsd[k], k, scalar) for k in ('total', 'correlation'))
        require(near(correlation, *(energy(ccsd[k], k, scalar) for k in ('singles', 'same_spin', 'opposite_spin'))),
                'the parts of CCSD')
        require(near(total, reference, correlation), 'the CCSD total')
        require((triples is not None) == with_triples, 'triples are null, or are not')
        if with_triples:
            members(triples, ('correction', 'connected', 'singles', 'fock', 'total'), 'triples')
            correction = energy(triples['correction'], 'correction', scalar)
            require(near(correction, *(energy(triples[k], k, scalar) for k in ('connected', 'singles', 'fock'))),
                    'the parts of the triples')
            require(near(energy(triples['total'], 'triples.total', scalar), total, correction), 'the CCSD(T) total')
        memory = cc['memory']
        members(memory, ('planned_bytes', 'limit_bytes'), 'memory')
        planned = memory['planned_bytes']
        members(planned, MODELS[:1] + ('triples',), 'planned_bytes')
        require((planned['triples'] is not None) == with_triples, 'the plan of the triples')
        allowed = count(memory['limit_bytes'], 'limit_bytes')
        require(allowed == integer_value(controls['memory_mib']) * 2**20
                and all(count(b, 'planned_bytes') <= allowed for b in planned.values() if b is not None),
                'the memory limit')
        limits = {k: positive(thresholds[k], k, scalar) for k in ('cc_residual', 'cc_energy_change')}
        check_solver(cc, controls, limits, near, scalar)
        forbidden = thresholds['cc_forbidden']
        require((forbidden is not None) == document['input']['symmetry']['enabled'], 'cc_forbidden is null, or is not')
        counts = {s: integer_value(results['electron_counts'][f'n_{s}']) for s in SPINS}
        check_reference(cc, results, method, integer_value(controls['frozen_core']),
                        positive(thresholds['cc_metric'], 'cc_metric', scalar), 64 * e, scalar)
        check_amplitudes(cc, method, counts, integer_value(results['orthogonalization']['retained_count']), 64 * e,
                         None if forbidden is None else positive(forbidden, 'cc_forbidden', scalar), scalar)
        require(any(w.startswith(WARNING) for w in document['warnings']) == (method != 'rhf'), 'the warning about the spin')
    except (KeyError, IndexError, TypeError, ValueError, AttributeError, NumberError) as error:
        raise DocumentError([f'Invalid CC results: {error!r}']) from None


def discrete(document):
    results = document['results']
    cc, symmetry = results['cc'], results['symmetry']
    return {'cc': {k: cc[k] for k in ('model', 'formulation', 'memory')},
            'orbitals': {s: {k: cc[s][k] for k in ('frozen', 'active_occupied', 'active_virtual')} for s in SPINS},
            'symmetry': {k: symmetry[k] for k in ('enabled', 'detected_group', 'working_group', 'selection',
                                                  'geometry_used', 'occupations')}}


def numbers(document, scalar):
    """What does not depend on the choice of the orbitals, by name."""
    cc = document['results']['cc']
    amplitudes = cc['amplitudes']
    found = {k: real(amplitudes[k], k, scalar) for k in ('singles_norm', 'doubles_norm')}
    if amplitudes['t1_diagnostic'] is not None:
        found['t1_diagnostic'] = real(amplitudes['t1_diagnostic'], 't1_diagnostic', scalar)
    return found | reference_numbers(cc, scalar)


def reference_numbers(cc, scalar):
    """The same of the reference, for results.cc and, with ROHF, results.mp2."""
    checks, found = cc['reference_checks'], {}
    for key in ('spectrum', 'stationarity'):
        found[f'{key}.scale'] = energy(checks[key]['scale'], key, scalar)
    for s in SPINS:
        found[f'{s} fock_coupling'] = energy(checks['fock_coupling'][s], s, scalar)
        for key in ('gap', 'freeze_gap'):
            if cc[s][key] is not None:
                found[f'{s} {key}'] = energy(cc[s][key], key, scalar)
        if cc['semicanonical'] is not None:
            for key in ('occupied_energies', 'virtual_energies'):
                values = energies(cc['semicanonical'][s][key], len(cc['semicanonical'][s][key]['values']), scalar)
                found |= {f'{s} {key}[{i}]': x for i, x in enumerate(values)}
    return found


def tolerance(thresholds, scalar):
    """16 times the larger of the two first-order limits, as comparison.json."""
    return 16 * max(real(thresholds[k], k, scalar) for k in ('cc_residual', 'orbital_gradient'))


def check_energies(cc, saved, limit, what, scalar):
    for part in ('ccsd', 'triples'):
        if cc[part] is None or saved[part] is None:
            continue
        for key in cc[part]:
            require(abs(energy(cc[part][key], key, scalar) - energy(saved[part][key], key, scalar)) <= limit,
                    f'{part}.{key} differs from {what}')


def check_published(document, external, scalar):
    """The bound of docs/verification/cc.md, narrower than that of the external comparison."""
    for quantity in external or ():
        value = energy(get_path(document, quantity.path), quantity.path, scalar)
        require(abs(value - quantity.value) <= quantity.half_unit + PUBLISHED,
                f'{quantity.path} is not the published {quantity.value_text}')


def check_files(results, method, directory, scalar):
    """The Hartree-Fock coefficients and densities of the run: presence, shape, type, size and
    checksum. The coefficients are not compared, because their phases are free."""
    functions, rank = (integer_value(results['orthogonalization'][k]) for k in ('ao_count', 'retained_count'))
    orbitals, densities = results['orbitals'], results['densities']
    spins = SPINS if method == 'uhf' else ('spatial',)
    require({k for k, node in orbitals.items() if isinstance(node, dict)} == set(spins), 'results.orbitals has wrong members')
    members(densities, ('total',) if method == 'rhf' else ('total', *SPINS), 'results.densities')
    arrays = {f'results.orbitals.{s}.coefficients': (orbitals[s]['coefficients'], (functions, rank)) for s in spins}
    arrays |= {f'results.densities.{k}': (node, (functions, functions)) for k, node in densities.items()}
    for path, (node, shape) in arrays.items():
        array = read_quantity(node, path, directory, scalar)
        require(array.shape == shape and array.unit == 'dimensionless' and not array.is_complex, f'{path} has another form')


def check_cc(case, result, reference):
    try:
        document = result.document
        scalar = document['provenance']['scalar_type']
        tag = scalar['name'] if scalar['name'] != 'mpfr' else f"mpfr-{scalar['precision_bits'].text}"
        scalar_type = parse_scalar_tag(tag)
        for one in (document, reference):
            check_record(one, scalar_type)
        check_files(document['results'], document['input']['method']['name'], result.side_car_directory, scalar_type)
        difference = first_difference(discrete(document), discrete(reference))
        require(difference is None, f'discrete results differ at {difference}')
        for key in ('cc_residual', 'cc_energy_change', 'cc_metric'):
            new, old = (real(d['thresholds'][key], key, scalar_type) for d in (document, reference))
            require(abs(new - old) <= old / 2**20, f'the threshold {key} is not that of the archive')
        limit = tolerance(reference['thresholds'], scalar_type)
        new, old = numbers(document, scalar_type), numbers(reference, scalar_type)
        for key in new.keys() | old.keys():  # a number that one of them lacks is a KeyError
            require(abs(new[key] - old[key]) <= limit, f'{key} differs from the archive')
        cc = document['results']['cc']
        if scalar['name'] == 'binary64':
            check_published(document, case.external, scalar_type)
        archive = lambda name: load_file(case.directory.parent / name / f'self-reference.{tag}.json')['results']  # noqa: E731
        if case.name in SAME:
            check_energies(cc, archive(SAME[case.name])['cc'], limit, SAME[case.name], scalar_type)
        if case.name in FULL_CI:
            roots = archive(FULL_CI[case.name])['ci']['roots']
            lowest = min(energy(state['energy'], 'full CI', scalar_type) for state in roots)
            require(abs(energy(cc['ccsd']['total'], 'ccsd.total', scalar_type) - lowest) <= limit,
                    'CCSD of two electrons is not full CI')
            require(energy(cc['triples']['correction'], 'correction', scalar_type) == 0, 'triples of two electrons')
        if case.name in WATER:
            full, above = WATER[case.name]
            require((energy(cc['triples']['total'], 'triples.total', scalar_type) > Fraction(full)) == above,
                    'CCSD(T) is on the other side of full CI')
    except (OSError, KeyError, IndexError, TypeError, ValueError, AttributeError, NumberError, QuantityError) as error:
        raise DocumentError([f'Invalid CC regression data: {error!r}']) from None
