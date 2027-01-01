"""M11 part F: the members that `mahoqc-optimize` and `mahoqc-frequencies` have with CCSD or CCSD(T).

docs/design/regression-harness.md, "CC path checks", states what is checked within one output. The records of the final
or reference point are those of `mahoqc-cc-gradient` and are checked by cc_checks.py and cc_gradient_checks.py, what
has the same form with MP2 by the functions of mp2_path_checks.py.
"""

from types import SimpleNamespace

from . import cc_checks, cc_gradient_checks
from . import mp2_path_checks as shared
from .cc_checks import SPINS, count, energy, members, positive, real
from .documents import DocumentError, integer_value
from .exact import NumberError
from .mp2_path_checks import require

SOLUTION = ('The coupled-cluster solution was reached from zero amplitudes at every evaluation; no check identifies it '
            'among several solutions or shows that all evaluations follow the same one.')
NORMS = ('amplitude_singles', 'amplitude_doubles', 'multiplier_singles', 'multiplier_doubles')
ROW = ('ccsd_total', 'amplitude_iterations', 'amplitude_residual', 'multiplier_iterations', 'multiplier_residual', 'norms')
DISPLACED = ('total_amplitude_iterations', 'max_amplitude_residual', 'total_multiplier_iterations', 'max_multiplier_residual',
             'max_norm_changes')


def model_of(program, document):
    """The model that the input of one of both programs selects, or none."""
    method = document.get('method')
    model = method.get('correlation') if program in shared.PROGRAMS and isinstance(method, dict) else None
    return model if model in cc_checks.MODELS else None


def cc_echo(controls, method, scalar):
    """The object `cc` without the model, which `method.correlation` names."""
    if not isinstance(controls, dict) or 'model' in controls:
        raise DocumentError(['Invalid cc controls'])
    echo = cc_checks.cc_echo(controls, method, scalar)
    del echo['model']
    return echo


def noise(thresholds, scalar):
    """Two and five times the thresholds of the determinant and of the response, and one times those of the amplitudes and
    of the multipliers, as they are applied (docs/design/cc-gradients.md, "Noise of the gradient")."""
    # Ten times the limit of the orbital gradient is printed.
    orbital = real(thresholds['cc_response_resolution'], 'cc_response_resolution', scalar) / 10
    return 2 * orbital + 5 * positive(thresholds['cc_response'], 'cc_response', scalar) + sum(
        positive(thresholds[k], k, scalar) for k in ('cc_residual', 'cc_multipliers'))


def scale(results, scalar):
    """The parts of CCSD and of the triples. Not printed are the terms of <lambda, Omega>: for a closed shell each has the
    form lambda (2 Omega - Omega'), so that three times the product of the norms is a bound; four leaves room."""
    cc, record = results['cc'], results['cc_gradient']
    parts = [energy(cc['ccsd'][k], k, scalar) for k in ('singles', 'same_spin', 'opposite_spin')]
    if cc['triples'] is not None:
        parts += [energy(cc['triples'][k], k, scalar) for k in ('connected', 'singles', 'fock')]
    norm = cc_gradient_checks.size(real(record['multipliers'][k], k, scalar) for k in cc_gradient_checks.NORMS)
    return sum(map(abs, parts)), 4 * norm * energy(record['amplitude_residual'], 'amplitude_residual', scalar)


def limits(document, scalar):
    """The largest number of evaluations and both thresholds."""
    return integer_value(document['input']['cc']['max_iterations']), *(
        positive(document['thresholds'][k], k, scalar) for k in ('cc_residual', 'cc_multipliers'))


def has_excitations(point):
    """Whether the active spaces have an excitation. Rank and occupations are the same at every evaluation."""
    return any(count(x['active_occupied'], 'active_occupied') and count(x['active_virtual'], 'active_virtual')
               for x in (point['results']['cc'][s] for s in SPINS))


def check_norms(node, what, scalar):
    members(node, NORMS, what)
    require(all(real(node[k], k, scalar) >= 0 for k in NORMS), f'{what}: a negative number')


def check_row(record, document, point, what, scalar):
    most, of_amplitudes, of_multipliers = limits(document, scalar)
    steps, later = (count(record[f'{k}_iterations'], k) for k in ('amplitude', 'multiplier'))
    require(max(steps, later) <= most and {bool(steps), bool(later)} == {has_excitations(point)},
            f'{what}: the numbers of evaluations')
    residual = energy(record['amplitude_residual'], 'amplitude_residual', scalar)
    require(0 <= residual < of_amplitudes and (steps or residual == 0), f'{what}: amplitude_residual')
    residual = record['multiplier_residual']
    require((residual is None) == (later == 0), f'{what}: multiplier_residual is null, or is not')
    require(residual is None or 0 <= energy(residual, 'multiplier_residual', scalar) < of_multipliers,
            f'{what}: multiplier_residual')
    energy(record['ccsd_total'], 'ccsd_total', scalar)
    require(document['input']['method']['correlation'] != 'ccsd' or record['ccsd_total'] == record['total'],
            f'{what}: two energies of CCSD')
    check_norms(record['norms'], f'{what}: norms', scalar)


def check_last(record, final):
    """The numbers of the row against those of the final point."""
    cc, whole = final['cc'], final['cc_gradient']
    norms = {f'{name}_{k}': node[f'{k}_norm'] for name, node in (('amplitude', cc['amplitudes']),
                                                               ('multiplier', whole['multipliers']))
             for k in ('singles', 'doubles')}
    return (record['ccsd_total'] == cc['ccsd']['total'] and record['amplitude_iterations'] == cc['solver']['iterations']
            and record['amplitude_residual'] == whole['amplitude_residual']
            and record['multiplier_iterations'] == whole['multipliers']['iterations']
            and record['multiplier_residual'] == whole['multipliers']['residual'] and record['norms'] == norms)


def check_displaced(record, document, point, points, scalar):
    """With an excitation every displaced point has at least one evaluation of each kind, otherwise none has any."""
    excited = has_excitations(point)
    most, of_amplitudes, of_multipliers = limits(document, scalar)
    for key, limit in (('amplitude', of_amplitudes), ('multiplier', of_multipliers)):
        steps = count(record[f'total_{key}_iterations'], key)
        residual = energy(record[f'max_{key}_residual'], key, scalar)
        require(points <= steps <= points * most and 0 <= residual < limit if excited else steps == residual == 0,
                f'the {key}s of the displaced points')
    check_norms(record['max_norm_changes'], 'max_norm_changes', scalar)


def controls(given):
    """The input of mahoqc-cc-gradient, with the model."""
    return given | {'cc': {'model': given['method']['correlation']} | given['cc']}


def warnings(given):
    """The text on the solution stands for all evaluations; here that of the point."""
    require(cc_gradient_checks.SOLUTION not in given, 'the warning of mahoqc-cc-gradient on the solution')
    return [cc_gradient_checks.SOLUTION if w == SOLUTION else w for w in given]


CC = SimpleNamespace(name='cc', section='cc_gradient', row=ROW, displaced=DISPLACED, noise=noise, scale=scale,
                     check_row=check_row, check_last=check_last, check_displaced=check_displaced, controls=controls,
                     warnings=warnings, response='cc_response')


def check_record(program, document, supplied, scalar):
    """Everything that one output with CCSD or CCSD(T) must satisfy by itself. `supplied`: the thresholds of the input."""
    try:
        point = shared.one_point(program, document, CC)
        retained = integer_value(point['results']['orthogonalization']['retained_count'])
        cc_gradient_checks.check_thresholds(point['thresholds'], supplied, retained, scalar)
        cc_checks.check_record(point, scalar)
        cc_gradient_checks.check_record(point, scalar, diagnosed=False)
        shared.check_determinant(point, scalar)
        shared.check_thresholds(program, document, point, supplied, scalar, CC)
        if program == 'mahoqc-optimize':
            shared.check_rows(document, point, scalar, CC)
        else:
            shared.check_displacements(document, point, scalar, CC)
    except DocumentError as error:
        raise DocumentError([p.replace('MP2 path: ', 'CC path: ', 1).replace('CC: ', 'CC path: ', 1)
                             .replace('MP2 gradient: ', 'CC path: ', 1) for p in error.problems]) from None
    except (KeyError, IndexError, TypeError, ValueError, AttributeError, NumberError) as error:
        raise DocumentError([f'Invalid CC path results: {error!r}']) from None
