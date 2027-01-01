"""M11: the members of an output that only `mahoqc-cc-gradient` has, and that the final or reference point of an
optimization or of frequencies with CCSD or CCSD(T) has too (cc_path_checks.py).

docs/design/regression-harness.md, "CC gradient checks", states what is checked within one output. `results.cc` is
checked by cc_checks.py. What has the same form with MP2 is checked by the functions of mp2_gradient_checks.py.
"""

from fractions import Fraction
from types import SimpleNamespace

from . import mp2_gradient_checks as shared
from .cc_checks import SPINS, count, energy, members, positive, real, tolerance
from .documents import DocumentError, integer_value
from .exact import NumberError, parse_scalar_tag
from .mp2_gradient_checks import near, quantity, require, rounded_default

THRESHOLDS = ('cc_residual', 'cc_energy_change', 'cc_multipliers', 'cc_response')
DIAGNOSTICS = {'cc_metric', 'cc_forbidden', 'gradient_symmetry', 'cc_multipliers_forbidden', 'cc_response_resolution'}
PHASES = ('amplitudes', 'triples', 'multipliers', 'residual_check', 'densities', 'response', 'contraction', 'order_two')
SOLUTION = ('The coupled-cluster solution was reached from zero amplitudes; no check identifies it among several '
            'solutions.')
NORMS = ('singles_norm', 'doubles_norm')


def renamed(error):
    """The texts of the shared functions with the name of this method."""
    return DocumentError([p.replace('CC: ', 'CC gradient: ', 1).replace('MP2 gradient', 'CC gradient', 1)
                          for p in error.problems])


def echo(controls):
    """The object `cc_gradient` with its defaults."""
    return shared.echo(controls, 'cc_gradient')


def check_thresholds(thresholds, supplied, retained, scalar):
    """The four values in effect: each the smaller one of the request and the default for `retained` orbitals."""
    e = Fraction(2)**(1 - scalar.precision_bits)
    first, width = rounded_default(scalar)
    of_rank = 32 * e * retained
    by_rank = (of_rank, 4 * e * of_rank) if of_rank > first else (first, width)
    defaults = {'cc_residual': by_rank, 'cc_multipliers': by_rank, 'cc_response': (first, width),
                'cc_energy_change': rounded_default(scalar, 16, (4, 5))}
    for key, default in defaults.items():
        shared.check_capped(key, in_type(thresholds, key, scalar), in_type(supplied, key, scalar), *default)


def in_type(thresholds, key, scalar):
    """A threshold as the program reads it, a number or a text, rounded to the type; none without this key."""
    from .tree import positive_threshold  # which imports this module
    return positive_threshold(key, thresholds, scalar) if key in thresholds else None


def expected_checks(document, order):
    """The names of all records in their order: those of MP2 without species and without the trace of Theta."""
    names = shared.expected_checks(document['input']['method']['name'], [], order)
    return [n for n in names if n[0] != 'theta_trace']


def raw_total(cc):
    """E_raw, the energy of the model."""
    return (cc['ccsd'] if cc['triples'] is None else cc['triples'])['total']


def check_target(kind, target, results, e, scalar):
    record = results['cc_gradient']
    if kind == 'relaxed':
        require(target == record['corrected_energy'], 'order_two.relaxed: another target')
        return
    terms = energy(raw_total(results['cc']), 'total', scalar), energy(record['energy_correction']['amplitudes'],
                                                                      'amplitudes', scalar)
    require(near(energy(target, 'target', scalar), *terms, e=e), 'order_two.unrelaxed: another target')


def check_whole_trace(kind, whole, results, checks, occupations, electrons, n, e):
    """CCG-EQ-070: N(N-1), with the triples plus twice the particles of D(T), of which nothing is printed."""
    number = sum(electrons)
    width = 64 * n * n * e * (1 + number * number) + 4 * sum(
        limit for (check, matrix, _), (_, limit) in checks.items() if check == 'occupations' and matrix == kind)
    width *= number
    if results['cc']['triples'] is not None:
        width += 2 * number
    require(abs(whole - number * (number - 1)) <= width, f'order_two.{kind}: the whole trace')


def check_species(document, species, density, scalar):
    """No check has a limit for them."""


CC = SimpleNamespace(name='cc', section='cc_gradient', limits='cc_density', metric='cc_metric', response='cc_response',
                     residuals=('cc_residual', 'cc_multipliers', 'cc_response'), expected=expected_checks,
                     check_target=check_target, check_whole_trace=check_whole_trace, check_species=check_species)


def size(norms):
    """A bound of a norm from those of singles and doubles."""
    return sum(norms)


def check_multipliers(node, document, scalar):
    controls, thresholds = document['input']['cc'], document['thresholds']
    members(node, ('iterations', 'residual', 'history', *NORMS, 'forbidden_singles', 'forbidden_doubles'), 'multipliers')
    rows, limit = node['history'], positive(thresholds['cc_multipliers'], 'cc_multipliers', scalar)
    require(count(node['iterations'], 'iterations') == len(rows) <= integer_value(controls['max_iterations']),
            'the number of iterations of the multipliers is not that of the history')
    require(bool(rows) == bool(document['results']['cc']['solver']['history']), 'multipliers without amplitudes, or the reverse')
    norms = [real(node[k], k, scalar) for k in NORMS]
    require(min(norms) >= 0 and (rows or max(norms) == 0), 'the norms of the multipliers')
    if not rows:
        require(node['residual'] is None, 'a residual of the multipliers without an evaluation')
    else:
        require(node['residual'] == rows[-1]['residual'], 'the residual of the multipliers is not that of the last row')
    for number, row in enumerate(rows, 1):
        members(row, ('iteration', 'residual', 'diis_pairs'), 'history of the multipliers')
        require(integer_value(row['iteration']) == number, 'the rows of the multipliers are not numbered from one')
        residual, pairs = energy(row['residual'], 'residual', scalar), count(row['diis_pairs'], 'diis_pairs')
        require(residual >= 0 and (residual < limit) == (number == len(rows)),
                f'row {number} of {len(rows)} of the multipliers against the threshold')
        require(pairs == 0 or 2 <= pairs <= min(number - 1, integer_value(controls['diis_size'])),
                f'row {number} of the multipliers has {pairs} DIIS pairs')
    allowed, found = thresholds['cc_multipliers_forbidden'], [node[f'forbidden_{k}'] for k in ('singles', 'doubles')]
    enabled = document['input']['symmetry']['enabled']
    require((allowed is not None) == enabled and all((x is not None) == enabled for x in found),
            'forbidden multipliers are null, or are not')
    if enabled:
        allowed, rough = positive(allowed, 'cc_multipliers_forbidden', scalar), 64 * Fraction(2)**(1 - scalar.precision_bits)
        require(all(0 <= real(x, 'forbidden', scalar) <= allowed for x in found), 'forbidden multipliers above their limit')
        # 8 sqrt(e) max(1, |lambda|)
        require(abs(allowed**2 - rough * max(1, sum(x * x for x in norms))) <= rough * allowed**2,
                'cc_multipliers_forbidden is not that of the multipliers')


def check_passes(node, cc, scalar):
    """The two energies of the triples."""
    require((node is None) == (cc['triples'] is None), 'triples are null, or are not')
    if node is None:
        return
    members(node, ('second_pass_difference', 'limit', 'smallest_denominator'), 'triples')
    difference, limit = (energy(node[k], k, scalar) for k in ('second_pass_difference', 'limit'))
    require(0 <= difference <= limit, 'the two passes of the triples')
    planned = count(cc['memory']['planned_bytes']['triples'], 'planned_bytes')
    require((node['smallest_denominator'] is None) == (planned == 0), 'smallest_denominator is null, or is not')
    if planned:
        gate = energy(cc['reference_checks']['spectrum']['gate'], 'gate', scalar)
        require(energy(node['smallest_denominator'], 'smallest_denominator', scalar) > 3 * gate, 'smallest_denominator')


def check_memory(memory, document, order):
    members(memory, ('phases', 'peak_bytes', 'limit_bytes'), 'memory')
    phases = memory['phases']
    require(list(phases) == list(PHASES), 'the phases of the memory')
    planned = {k: count(v, k) for k, v in phases.items()}
    limit = integer_value(document['input']['cc']['memory_mib']) * 2**20
    require(count(memory['peak_bytes'], 'peak_bytes') == max(planned.values()) <= count(memory['limit_bytes'], 'limit') == limit,
            'the peak or the limit of the memory')
    stated = document['results']['cc']['memory']['planned_bytes']
    require(planned['amplitudes'] == integer_value(stated['ccsd'])
            and planned['triples'] == (integer_value(stated['triples']) if stated['triples'] is not None else 0),
            'another plan than that of results.cc')
    require((planned['order_two'] > 0) == (order == 2), 'the phase of order two')


def check_record(document, scalar, *, diagnosed=True):
    """Everything that one output must satisfy by itself; for `diagnosed` see mp2_gradient_checks.check_gradient."""
    try:
        results, thresholds = document['results'], document['thresholds']
        record, cc = results['cc_gradient'], results['cc']
        e = Fraction(2)**(1 - scalar.precision_bits)
        members(record, ('energy_correction', 'corrected_energy', 'amplitude_residual', 'multipliers', 'triples',
                         'condition_residual', 'response', 'density', 'memory'), 'results.cc_gradient')
        parts = record['energy_correction']
        members(parts, ('amplitudes', 'orbitals', 'total'), 'energy_correction')
        amplitudes, orbitals, both = (energy(parts[k], k, scalar) for k in ('amplitudes', 'orbitals', 'total'))
        require(near(both, amplitudes, orbitals, e=e), 'the parts of energy_correction')
        require(near(energy(record['corrected_energy'], 'corrected_energy', scalar), energy(raw_total(cc), 'total', scalar),
                     both, e=e), 'the corrected energy')
        check_multipliers(record['multipliers'], document, scalar)
        residual = energy(record['amplitude_residual'], 'amplitude_residual', scalar)
        rows = cc['solver']['history']
        require(0 <= residual < positive(thresholds['cc_residual'], 'cc_residual', scalar) and (rows or residual == 0),
                'amplitude_residual')
        # |<lambda, Omega>| <= |lambda| |Omega|.
        norm = size(real(record['multipliers'][k], k, scalar) for k in NORMS)
        require(abs(amplitudes) <= (1 + 64 * e) * norm * residual, 'the correction of the amplitudes is above its bound')
        check_passes(record['triples'], cc, scalar)
        require(energy(record['condition_residual'], 'condition_residual', scalar) >= 0, 'condition_residual')
        response = shared.check_response(document, record['response'], scalar, shared.OBSERVATIONS, CC)
        # The limit of the orbital gradient in effect over 0.1 hartree.
        first, width = rounded_default(scalar)
        orbital = min(first, in_type(thresholds, 'orbital_gradient', scalar))
        resolution = real(thresholds['cc_response_resolution'], 'cc_response_resolution', scalar)
        require(abs(resolution - 10 * orbital) <= 10 * width + 32 * e * resolution, 'cc_response_resolution')
        require(document['warnings'].count(SOLUTION) == 1, 'the warning on the solution')
        shared.check_gradient(results, thresholds['gradient_symmetry'], response, document['input']['symmetry']['enabled'],
                              scalar, diagnosed)
        shared.check_checks(document, record['density'], CC, scalar)
        shared.check_density(document, record['density'], scalar, CC)
        check_memory(record['memory'], document, integer_value(record['density']['max_order']))
    except DocumentError as error:
        raise renamed(error) from None
    except (KeyError, IndexError, TypeError, ValueError, AttributeError, NumberError) as error:
        raise DocumentError([f'Invalid CC gradient results: {error!r}']) from None


def check_files(result, reference, reference_directory):
    """A run against the archive of its type, beside check_cc: the norms of the multipliers, and the packed files as with
    MP2."""
    try:
        name = result.document['provenance']['scalar_type']
        scalar = parse_scalar_tag(name['name'] if name['name'] != 'mpfr' else f"mpfr-{name['precision_bits'].text}")
        limit = tolerance(reference['thresholds'], scalar)
        new, old = (d['results']['cc_gradient']['multipliers'] for d in (result.document, reference))
        for key in NORMS:
            require(abs(real(new[key], key, scalar) - real(old[key], key, scalar)) <= limit, f'{key} differs from the archive')
        shared.check_files(result, reference, reference_directory, CC)
    except DocumentError as error:
        raise renamed(error) from None
    except (KeyError, TypeError, ValueError, AttributeError, NumberError) as error:
        raise DocumentError([f'Invalid CC gradient regression data: {error!r}']) from None
