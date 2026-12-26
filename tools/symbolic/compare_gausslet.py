#!/usr/bin/env python3
"""Independent numerical comparison of filter banks on the G1 rows of the promotion table.

Criteria, maps and expected outcomes: docs/verification/gausslet-integrals.md, "Part E
plan". Equations: GLT-EQ-001 and GCM-EQ-001 to GCM-EQ-004, GIN-EQ-001 and CGS-EQ-001 of
docs/formulation/gausslet/. Assumptions: core sizes, strength and spacing positive, all
real. This is high-precision numerics, not symbolic proof.

--locality compares the squared norm beyond eight sites from the amplitudes of the line
data, as a sum over pairs of primitives, with quadrature of the G0 reference line. --weights
compares the smallest weight ratio that production reports for a map with the smallest
one of the panels in x over all sites; the printed site and largest ratio are those of
the panels. --terms compares the number of terms of the pilot request with a search for
the nodes; the nodes of production are compared in integrate_gausslet.py. A screen is
decided on the value with its uncertainty on the unfavorable side. A test fails if two
values disagree or if the outcome is not the planned one; the planned failure of W872 is
such an outcome. Nothing here chooses a default. Common inputs are the amplitudes of the
line, the definition of the map and, for the G0 reference, the pinned isolators.
"""
import argparse
import time
from pathlib import Path

from mpmath import mp, mpf

from integrate_gausslet import (GOAL, Function, Integrals, Map, Reference, check, encode, node_range,
                                rounded, steepest)

BITS = 53
SITES = 8
LIMITS = {'locality': mpf(10)**-10, 'weights': mpf(9)/10, 'terms': 100}
# Fixed before the first run: the probe value and whether the screen is passed.
LOCALITY = {'W432': ('2.6e-12', True), 'W652': ('1.6e-12', True), 'W872': ('3.4e-7', False)}
TERMS = 94
# Centers and nuclear charges of one axis, and the planned number of sites. An axis across
# a molecule has one center with the smallest core size, that of the largest charge.
MAPS = {'he': (('0',), (2,), 37), 'be': (('0',), (4,), 43),
        'h2-along': (('0', '1.4'), (1, 1), 66), 'h2-across': (('0',), (1,), 33),
        'lih-along': (('0', '3.015'), (3, 1), 76), 'lih-across': (('0',), (3,), 41)}


def show(v, digits=6):
    return mp.nstr(v, digits)


# Locality -------------------------------------------------------------------

def pair_mass(words, reach):
    """Squared norm of the stored G_0 at |u| >= reach. Two primitives at m and n fine
    steps have the overlap exp(-(m-n)^2/(4 rho^2)) and a Gaussian product at (m+n)/2.
    Pairs with an overlap below 2^-bits are left out. They change the result by at most
    2^-bits times the squared sum of the absolute amplitudes."""
    bits = 320
    mp.prec = bits+64
    g = Function(words, bits)
    rho, half = g.rho, g.half
    span = int(2*rho*mp.sqrt(bits*mp.log(2)))+1
    overlap = [mp.exp(-(k/rho)**2/4) for k in range(span+1)]
    total = mpf(0)
    for s in range(-2*half, 2*half+1):  # s = m+n
        pairs = mpf(0)
        for k in range(s % 2, span+1, 2):
            m, n = (s+k)//2, (s-k)//2
            if m <= half and n >= -half:
                pairs += (1+(k > 0))*overlap[k]*mpf(g.taps[m+half]*g.taps[n+half])
        # Both tails of the product, a Gaussian of width rho/sqrt(2).
        total += pairs*sum(mp.erfc((reach*g.stride+sign*mpf(s)/2)/rho) for sign in (1, -1))/2
    return mp.ldexp(total, -2*bits)


def reference_masses(bank, isolators):
    """1 minus the squared norm at |x| <= 4 and at |x| <= 8 of the G0 reference line."""
    import isolate_gausslet
    import measure_gausslet
    records = isolate_gausslet.pinned(Path(isolators))
    line = measure_gausslet.Prepared(None, [bank], records, (1, 1), 2, BITS)
    uncertainty = measure_gausslet.power(-64)
    masses = measure_gausslet.inside(measure_gausslet.Reference(line), SITES, uncertainty)
    mp.prec = 384
    return [1-measure_gausslet.real(masses[k-1]) for k in (4, SITES)], \
        measure_gausslet.real(uncertainty)


def locality(bank, line, isolators):
    limit = LIMITS['locality']
    words = Path(line).read_text().split()
    near, far = (pair_mass(words, k) for k in (4, SITES))
    (near_reference, reference), uncertainty = reference_masses(bank, isolators)
    difference = abs(far-reference)
    print(f'  {bank}: squared norm beyond {SITES} sites {show(far, 8)}, reference '
          f'{show(reference, 8)}, difference {show(difference, 3)}')
    print(f'  {bank}: beyond 4 sites {show(near, 8)}, reference {show(near_reference, 8)}')
    for a, b in ((near, near_reference), (far, reference)):
        check(abs(a-b)+uncertainty <= limit/10**6+b/10**9, f'{bank}: the two masses differ')
    expected, passes = LOCALITY[bank]
    outcome = max(far, reference)+uncertainty <= limit
    print(f'  {bank}: locality screen {"passed" if outcome else "FAILED"}, planned '
          f'{"passed" if passes else "FAILED"}; {show(far/limit, 4)} of the limit')
    check(outcome == passes, f'{bank}: locality screen, not the planned outcome')
    check(mpf(expected)/2 <= far <= 2*mpf(expected), f'{bank}: not within a factor of two')


# Weights --------------------------------------------------------------------

def axis(name):
    """Map and site range by GCM-EQ-003 and GCM-EQ-004, without production."""
    centers, charges, count = MAPS[name]
    strength, spacing, margin = rounded(mpf('0.28'), BITS), mpf(10), 10
    cores = [rounded(strength/z, BITS) for z in charges]
    places = [rounded(mpf(x), BITS) for x in centers]
    distance = places[-1]-places[0]
    if distance:
        turns = sum(mp.asinh(distance/c) for c in cores)
        n = mp.ceil(distance/spacing+turns/strength)
        strength = turns/(n-distance/spacing)
    mapping = Map(BITS, places, cores, strength, spacing, site=places[0])
    first = int(mp.ceil(mapping.u(places[0]-margin)))
    last = int(mp.floor(mapping.u(places[-1]+margin)))
    check(last-first+1 == count, f'{name}: {last-first+1} sites, planned {count}')
    return mapping, first, last


def weights(bank, probe, line, names):
    limit = LIMITS['weights']
    integrals = Integrals(probe, BITS, line)
    for name in names:
        begin = time.monotonic()
        mapping, first, last = axis(name)
        basis, = integrals.results([integrals.basis(mapping, first, last)])
        middle = time.monotonic()
        reference = Reference(integrals.text.split(), BITS, mapping, first, last)
        values, uncertainty = reference.weights()
        g = reference.g
        area = mpf((sum(g.taps)*g.height, -2*g.bits))*mp.sqrt(2*mp.pi)*g.rho/g.stride
        ratios = [w*mp.sqrt(k)/area for w, k in zip(values, reference.densities)]
        ratio = min(ratios)
        uncertainty *= mp.sqrt(max(reference.densities))/abs(area)
        error = abs(basis.ratio-ratio)+uncertainty
        allowed = 2*mpf(2)**-GOAL[BITS]*(1+abs(ratio))
        print(f'  {bank}, {name}: strength {show(mapping.strength)}, sites {first}..{last}, halo '
              f'{basis.halo}, smallest ratio {show(basis.ratio, 8)}, panels: '
              f'{show(ratio, 8)} at site {first+ratios.index(ratio)}, largest '
              f'{show(max(ratios), 8)}; difference with uncertainty '
              f'{show(error, 3)} (limit {show(allowed, 3)}); basis '
              f'{middle-begin:.1f} s, panels {time.monotonic()-middle:.1f} s', flush=True)
        check(error <= allowed, f'{bank}, {name}: weight ratio against the panels')
        check(min(basis.ratio, ratio)-error >= limit,
              f'{bank}, {name}: weight screen, not the planned outcome')


# Terms ----------------------------------------------------------------------

def terms(probe, line):
    """The pilot request; the sum does not depend on the bank."""
    integrals = Integrals(probe, BITS, line)
    request = [rounded(mpf(v), BITS) for v in ('1e-10', '55', '4e4')]
    row, = integrals.run([['sum', *map(encode, request)]])
    check(row[0] == 'sum' and len(row) % 2 == 1, ' '.join(row[:20]))
    count = (len(row)-1)//2
    first, last = node_range(steepest(request[0]), *request)
    print(f'  terms {count}; checker: nodes {first} to {last} and the merged term, '
          f'{last-first+2}')
    check(count == last-first+2 == TERMS and count <= LIMITS['terms'],
          'number of terms, not the planned outcome')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bank', choices=LOCALITY, required=True)
    parser.add_argument('--line', required=True, help='line data of this bank, binary64')
    parser.add_argument('--probe', help='probe of the one-body integrals')
    parser.add_argument('--isolators')
    parser.add_argument('--locality', action='store_true')
    parser.add_argument('--weights', nargs='+', choices=MAPS, default=[])
    parser.add_argument('--terms', action='store_true')
    args = parser.parse_args()
    mp.prec = 384
    if args.locality:
        locality(args.bank, args.line, args.isolators)
    if args.weights:
        weights(args.bank, args.probe, args.line, args.weights)
    if args.terms:
        terms(args.probe, args.line)


if __name__ == '__main__':
    main()
