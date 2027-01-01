#!/usr/bin/env python3
"""Rows of the promotion table that belong to G2, for one bank (part D).

Limits: docs/verification/gausslet-integrals.md, "Promotion of a default", frozen on 2026-12-24.
Method: docs/verification/gausslet-product.md, "Part D: sample and decisions". Equations:
GPB-EQ-105, GPB-EQ-111, GPB-EQ-112 and GPB-EQ-114 of docs/derivations/gausslet/product-basis.md.
This is high-precision numerics, not symbolic proof.

The energies are quotients of vectors that the probe prints, formed here in integer arithmetic
by the checker of part A, each from two start vectors and with its lower limit. The references
are -Z^2/2 and tools/symbolic/solve_two_centers.py. For the candidate a row above its limit is a
failure; other banks are computed for information. Nothing here chooses a default.
Common inputs are the amplitudes of the line, the definition of the map and the request.
Assumptions: charges, core sizes, strength and spacing positive, all real.
"""
import argparse
from collections import namedtuple
from fractions import Fraction

from mpmath import mp, mpf

import integrate_gausslet as one
import solve_two_centers
from integrate_gausslet import check, rounded
from product_gausslet import FULL_SUM, Plan, Product, Request

BITS = 53
CANDIDATE = 'W652'
BANKS = CANDIDATE, 'W432'
MEH = Fraction(1, 1000)
LIMITS = {'cusp': Fraction(20, 1000), 'margin': Fraction(2, 100)*MEH,
          'spacing': Fraction(2, 100)*MEH, 'functions': Fraction(150000),
          'basis and box': Fraction(4, 10)*MEH}
SUMS = {'stored': (FULL_SUM, 95), 'finer': (('1e-12', '150', '1.6e5'), 131)}
BOXES = {'point': ('10', '10'), 'margin': ('20', '10'), 'spacing': ('10', '3')}  # B, l
SYSTEMS = {'1': [(1, ('0', '0', '0'))], '4': [(4, ('0', '0', '0'))],
           'h2': [(1, ('0', '0', '0')), (1, ('0', '0', '2'))]}
ROWS = {'1': ('margin', 'spacing'), 'h2': ('margin', 'spacing'),
        '4': ('cusp', 'margin', 'spacing', 'basis and box')}
LIH = [(3, ('0', '0', '0')), (1, ('0', '0', '3.015'))]
# Functions of each box in the order of BOXES. The sites do not depend on the bank; they are
# found again from the request by the checker of part A.
FUNCTIONS = {'1': (35937, 59319, 50653), '4': (79507, 117649, 103823),
             'h2': (72963, 120159, 97199), 'lih': (127756,)}
# Of the prototype, in mEh or as it is: to be compared by eye, no limit.
PROTOTYPE = {('4', 'cusp'): 0.01787, ('4', 'margin'): 1e-4, ('4', 'spacing'): 0.0086,
             ('4', 'basis and box'): 0.146, ('1', 'margin'): 1e-4, ('1', 'spacing'): 0.0012,
             ('h2', 'margin'): 1e-4, ('h2', 'spacing'): 0.0016}

# Energy and p of one box with the stored and with the finer sum.
Energy = namedtuple('Energy', 'value doubt finer finer_doubt')


def effect(e):
    """sigma, the effect of the sum."""
    return abs(e.finer-e.value)+e.finer_doubt


def excess(e, reference, doubt):
    """Error of the basis with all uncertainties."""
    return abs(e.value-reference)+doubt+e.doubt+effect(e)


def change(a, b):
    return abs(a.value-b.value)+a.doubt+b.doubt+effect(a)+effect(b)


def rows(system, energies, reference, doubt, charge, spacing):
    """All rows of one system. `spacing` is delta at the nucleus."""
    point = energies['point']
    result = {k: change(energies[k], point) for k in ('margin', 'spacing')}
    if 'cusp' in ROWS[system]:
        error = excess(point, reference, doubt)
        result['cusp'] = error/(charge**2*(charge*spacing)**3)
        result['basis and box'] = error+result['margin']+result['spacing']
    check(set(result) == set(ROWS[system]), f'{system}: rows')
    return result


def met(row, value):
    """Exact comparison, so that no rounding decides."""
    if isinstance(value, mpf):
        check(mp.isfinite(value), f'{row}: not finite')
        sign, man, exponent, _ = value._mpf_
        value = Fraction(int(man))*Fraction(2)**exponent*(-1 if sign else 1)
    return value <= LIMITS[row]


def judge(bank, label, found):
    for row, value in found.items():
        good = met(row, value)
        small = row not in ('cusp', 'functions')
        size = value*1000 if small else value
        print(f'  {bank}, {label}: {row} {mp.nstr(mpf(size), 6)}{" mEh" if small else ""}, '
              f'{mp.nstr(value/mpf(LIMITS[row].numerator)*LIMITS[row].denominator, 4)} of the '
              f'limit, {"met" if good else "NOT MET"}'
              + (f', prototype {PROTOTYPE[label, row]}' if (label, row) in PROTOTYPE and
                 bank == CANDIDATE else ''), flush=True)
        check(good or bank != CANDIDATE, f'{bank}, {label}: {row} above its limit')


class Promotion(Product):
    def __init__(self, probe, line, bank):
        super().__init__(probe, BITS, line)
        self.bank = bank

    def request(self, nuclei, box, sums):
        margin, spacing = BOXES[box]
        return Request(BITS, nuclei, strength='0.28', core='1', spacing=spacing, margin=margin,
                       alignment=('both',)*3, sums=sums)

    def terms(self, name):
        """The number of terms of the plan, found again from the request."""
        sums, planned = SUMS[name]
        request = [rounded(mpf(v), BITS) for v in sums]
        first, last = one.node_range(one.steepest(request[0]), *request)
        check(last-first+2 == planned, f'{name} sum: {last-first+2} terms')
        return planned

    def system(self, name):
        nuclei = SYSTEMS[name]
        charges = [z for z, _ in nuclei]
        if len(nuclei) == 1:
            def reference(scale):
                return -(scale*charges[0])**2/2, mpf(0)
        else:
            def reference(scale):
                return solve_two_centers.energy(mpf(2), *(scale*z for z in charges))
        exact, doubt = reference(mpf(1))
        energies, delta, sizes = {}, None, []
        for box in BOXES:
            parts = []
            for kind in SUMS:
                terms = self.terms(kind)
                r = self.energy(f'{self.bank}, {name}, {box}, {kind} sum',
                                self.request(nuclei, box, SUMS[kind][0]), reference)
                check(r['plan'].terms == terms, f'{box}, {kind} sum: terms')
                parts += [r['E'], r['whole']+r['delta']*abs(r['E'])]
                sizes.append(r['plan'].functions)
                if (box, kind) == ('point', 'stored'):
                    delta = 1/r['plan'].axes[0].map(BITS).density(mpf(0), 60)
            energies[box] = Energy(*parts)
            print(f'    {box}: p {mp.nstr(1000*energies[box].doubt, 3)}, change by the finer sum '
                  f'{mp.nstr(1000*(energies[box].finer-energies[box].value), 3)}, its p '
                  f'{mp.nstr(1000*energies[box].finer_doubt, 3)} mEh', flush=True)
        check(len(BOXES) == 3 and len(SUMS) == 2 and
              sizes == [n for n in FUNCTIONS[name] for _ in SUMS], f'energies of the plan: {sizes}')
        for box in ('margin', 'spacing'):
            print(f'    {box}: signed change '
                  f'{mp.nstr(1000*(energies[box].value-energies["point"].value), 4)} mEh')
        judge(self.bank, name, rows(name, energies, exact, doubt, charges[0], delta))

    def functions(self):
        request = self.request(LIH, 'point', FULL_SUM)
        row, = self.good([request.words()])
        plan = Plan(row)
        self.planned('LiH', request, plan)
        check((plan.functions,) == FUNCTIONS['lih'], f'LiH: {plan.functions} functions')
        judge(self.bank, f'LiH, {"x".join(map(str, plan.shape))}', {'functions':
                                                                   mpf(plan.functions)})


def rules():
    """The rows on made-up exact numbers: every limit from both sides, every part alone."""
    zero = Fraction(0)
    tiny, count = Fraction(1, 10**30), 0
    base = Energy(zero, zero, zero, zero)

    def value(system, row, energies, doubt=zero, z=4, spacing=Fraction(1, 4)):
        return rows(system, energies, zero, doubt, z, spacing)[row]

    def moved(which, part, amount):
        energies = {k: base for k in BOXES}
        change_ = {part: amount}
        if part == 'value':  # the finer sum moves with it, so that sigma stays zero
            change_['finer'] = amount
        energies[which] = base._replace(**change_)
        return energies
    # Every part of every row, counted once and with weight one.
    parts = {'cusp': [('point', p) for p in Energy._fields],
             'margin': [(b, p) for b in ('point', 'margin') for p in Energy._fields],
             'spacing': [(b, p) for b in ('point', 'spacing') for p in Energy._fields]}
    for row, places in parts.items():
        scale = 16 if row == 'cusp' else 1  # Z^2 (Z delta)^3 with Z delta = 1
        for box, part in places:
            for amount, good in ((LIMITS[row], True), (LIMITS[row]+tiny, False)):
                found = value('4', row, moved(box, part, amount*scale))
                check(found == amount and met(row, found) == good, f'rules: {row}, {box}, {part}')
                count += 1
            for system in ('1', 'h2'):
                if row != 'cusp':
                    found = value(system, row, moved(box, part, amount))
                    check(found == amount, f'rules: {system}, {row}, {box}, {part}')
                    count += 1
    # The sign: a lower energy with the finer sum, or in the other box, adds as well.
    for row, box in ('margin', 'margin'), ('spacing', 'spacing'), ('cusp', 'point'):
        for part in 'finer', 'value':
            size = LIMITS[row]*(16 if row == 'cusp' else 1)
            check(value('4', row, moved(box, part, -size)) == LIMITS[row], f'rules: sign, {row}')
            count += 1
    # The cusp: reference with its uncertainty, charge and spacing.
    point = {k: base for k in BOXES}
    check(rows('4', point, Fraction(-1), zero, 4, Fraction(1, 4))['cusp'] == Fraction(1, 16) and
          value('4', 'cusp', point, Fraction(16)) == 1, 'rules: reference')
    one_ = moved('point', 'value', Fraction(1))
    check(value('4', 'cusp', one_, z=2, spacing=Fraction(1, 3)) == Fraction(27, 32),
          'rules: charge and spacing')
    count += 2
    # The sum of the parts, of which none can cancel another.
    mixed = {'point': Energy(Fraction(5), Fraction(1), Fraction(3), Fraction(7)),
             'margin': Energy(Fraction(4), Fraction(11), Fraction(17), Fraction(13)),
             'spacing': Energy(Fraction(9), Fraction(19), Fraction(6), Fraction(23))}
    # point 2+7, margin 13+13, spacing 3+23 for sigma.
    found = rows('4', mixed, Fraction(1), Fraction(2), 1, Fraction(1))
    error, margin, spacing = 4+2+1+9, 1+1+11+9+26, 4+1+19+9+26
    check(found == {'cusp': error, 'margin': margin, 'spacing': spacing,
                    'basis and box': error+margin+spacing}, f'rules: {found}')
    count += 4
    low = rows('4', {k: base for k in BOXES}, Fraction(3), zero, 1, Fraction(1))
    check(low['basis and box'] == 3, 'rules: an energy below the reference is an error too')
    count += 1
    for row in LIMITS:
        check(met(row, LIMITS[row]) and not met(row, LIMITS[row]+tiny), f'rules: limit of {row}')
        count += 2
    frozen = {'cusp': '0.020', 'margin': '0.00002', 'spacing': '0.00002', 'functions': '150000',
              'basis and box': '0.0004'}
    check({k: Fraction(v) for k, v in frozen.items()} == LIMITS, 'rules: frozen limits')
    for bank, good in ((CANDIDATE, False), ('W432', True)):
        try:
            judge(bank, 'made-up', {'margin': mpf(1)})
            accepted = True
        except AssertionError as error:
            check('above its limit' in str(error), 'rules: reason')
            accepted = False
        check(accepted == good, f'rules: outcome of {bank}')
        count += 1
    planned = 4*2+2*8*(2+2)+3*2+2+4+1+2*5+2
    check(count == planned, f'rules: {count} comparisons, planned {planned}')
    print(f'  rules: {count} comparisons')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--probe')
    parser.add_argument('--line', help='line data of this bank, binary64')
    parser.add_argument('--bank', choices=BANKS)
    parser.add_argument('--run', choices=('rules', 'functions', *SYSTEMS), required=True)
    args = parser.parse_args()
    mp.prec = 180
    if args.run == 'rules':
        rules()
        return
    checks = Promotion(args.probe, args.line, args.bank)
    checks.functions() if args.run == 'functions' else checks.system(args.run)
    for label, ratio in sorted(one.WORST.items()):
        print(f'  {label}: {mp.nstr(ratio, 5)}')


if __name__ == '__main__':
    main()
