"""M10: results.mp2 beyond the quantities of comparison.json.

docs/design/regression-harness.md, "MP2 checks", states what is checked. The reference of
ROHF has the form of `mahoqc-cc` and is checked by its functions.
"""

from fractions import Fraction

from . import cc_checks
from .cc_checks import SPINS, energy, members, positive
from .documents import DocumentError, integer_value
from .exact import NumberError, parse_scalar_tag
from .quantities import QuantityError

DOUBLES = ('alpha_alpha', 'beta_beta', 'same_spin', 'opposite_spin')
SINGLES = ('singles', 'alpha_singles', 'beta_singles')
COMMON = ('correlation', 'total', *SPINS, 'canonical_defect', 'blocks')
REFERENCE = ('reference_checks', 'semicanonical')
WARNINGS = ('spin_squared is that of the reference determinant; the first-order wave function is in general not a '
            'spin eigenfunction', 'stability of the ROHF solution was not tested')


def require(ok, message):
    if not ok:
        raise DocumentError([f'MP2: {message}'])


def check_record(document, scalar):
    """Everything that one output must satisfy by itself."""
    try:
        results, thresholds = document['results'], document['thresholds']
        method, mp2 = document['input']['method']['name'], results['mp2']
        rohf = method == 'rohf'
        members(mp2, (*DOUBLES, *COMMON, *((*SINGLES, *REFERENCE) if rohf else ())), 'results.mp2')
        for text in WARNINGS:
            require(document['warnings'].count(text) == int(rohf), f'the warning "{text}"')
        if not rohf:
            return
        e = Fraction(2)**(1 - scalar.precision_bits)
        value = {k: energy(mp2[k], k, scalar) for k in (*DOUBLES, *SINGLES, 'correlation', 'total', 'canonical_defect')}

        def near(result, *terms):
            return abs(result - sum(terms)) <= 16 * e * max(map(abs, (result, *terms)))
        require(near(value['same_spin'], value['alpha_alpha'], value['beta_beta']), 'the parts of same_spin')
        require(near(value['singles'], value['alpha_singles'], value['beta_singles']), 'the parts of the singles')
        require(near(value['correlation'], value['same_spin'], value['opposite_spin'], value['singles']),
                'the parts of the correlation energy')
        require(near(value['total'], energy(results['energy']['total'], 'energy.total', scalar), value['correlation']),
                'the total energy')
        for key in (*DOUBLES, *SINGLES, 'correlation'):
            require(value[key] <= 0, f'{key} is positive')
        limits = {k: positive(thresholds[f'mp2_{k}'], f'mp2_{k}', scalar) for k in ('resolution', 'gap', 'metric')}
        cc_checks.check_reference(mp2, results, method, integer_value(document['input']['mp2']['frozen_core']),
                                  limits['metric'], 64 * e, scalar)
        spectrum = mp2['reference_checks']['spectrum']
        for key, wanted in (('resolution', limits['resolution']), ('gate', limits['gap']),
                            ('defect', value['canonical_defect'])):
            require(energy(spectrum[key], key, scalar) == wanted, f'{key} of the spectrum has two values')
        denominator = thresholds['mp2_denominator']
        # Two numbers that were rounded to decimals.
        require(denominator is None or near(positive(denominator, 'mp2_denominator', scalar), 2 * limits['gap']),
                'mp2_denominator is not twice mp2_gap')
        # MP2-EQ-120 with all occupied orbitals, a wider bound than that of the active ones.
        for s in SPINS:
            singles, spin = -value[f'{s}_singles'], mp2[s]
            if spin['gap'] is None or integer_value(spin['active_occupied']) == 0:
                require(singles == 0, f'singles of {s} without a pair of orbitals')
                continue
            coupling = energy(mp2['reference_checks']['fock_coupling'][s], 'fock_coupling', scalar)
            require(singles * energy(spin['gap'], 'gap', scalar) <= (1 + 256 * e) * coupling**2,
                    f'the singles of {s} are above the bound of fock_coupling and gap')
    except DocumentError as error:
        raise DocumentError([p.replace('CC: ', 'MP2: ', 1) for p in error.problems]) from None
    except (KeyError, IndexError, TypeError, ValueError, AttributeError, NumberError) as error:
        raise DocumentError([f'Invalid MP2 results: {error!r}']) from None


def check_mp2(case, result, reference):
    """A run with ROHF against the archive of its type: what does not depend on the choice of the
    orbitals. Frozen numbers and symmetry are compared for every method in symmetry_checks.py."""
    try:
        document = result.document
        method = document['input']['method']['name']
        if method != 'rohf':
            return
        scalar = document['provenance']['scalar_type']
        tag = scalar['name'] if scalar['name'] != 'mpfr' else f"mpfr-{scalar['precision_bits'].text}"
        scalar_type = parse_scalar_tag(tag)
        for one in (document, reference):
            check_record(one, scalar_type)
        cc_checks.check_files(document['results'], method, result.side_car_directory, scalar_type)
        limit = 16 * positive(reference['thresholds']['orbital_gradient'], 'orbital_gradient', scalar_type)
        new, old = (cc_checks.reference_numbers(d['results']['mp2'], scalar_type) for d in (document, reference))
        for key in new.keys() | old.keys():  # a number that one of them lacks is a KeyError
            require(abs(new[key] - old[key]) <= limit, f'{key} differs from the archive')
        if tag == 'binary64':
            cc_checks.check_published(document, case.external, scalar_type)
    except DocumentError as error:
        raise DocumentError([p.replace('CC: ', 'MP2: ', 1) for p in error.problems]) from None
    except (OSError, KeyError, IndexError, TypeError, ValueError, AttributeError, NumberError, QuantityError) as error:
        raise DocumentError([f'Invalid MP2 regression data: {error!r}']) from None
