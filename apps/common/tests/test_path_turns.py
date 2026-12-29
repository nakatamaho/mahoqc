"""The turns U = C^T S C_sigma that test_mp2_path_energies supplies to the function of a path.

Usage: test_path_turns.py PROGRAM FIXTURE TYPE

PROGRAM prints every element within the occupied or the virtual space as the decimal of its type. Here the
same element is formed in fractions from the texts of FIXTURE (`path` of orbital-sets.json) and rounded once
to the precision of the type, to nearest and to even in the middle. Both must be equal, element by element.
"""
from fractions import Fraction
import json
import subprocess
import sys

sys.set_int_max_str_digits(0)
FUNCTIONS, ORBITALS = 4, 3


def rounded(x, precision):
    """The nearest number with `precision` binary digits."""
    if x == 0:
        return x
    exponent = abs(x.numerator).bit_length() - x.denominator.bit_length()
    if abs(x) < Fraction(2) ** exponent:
        exponent -= 1
    unit = Fraction(2) ** (exponent + 1 - precision)
    return unit * round(x / unit)


def main():
    program, fixture, kind = sys.argv[1:]
    with open(fixture, encoding='utf-8') as file:
        path = json.load(file)['path']
    run = subprocess.run([program, fixture, kind, 'turns'], capture_output=True, text=True, check=False)
    if run.returncode != 0:
        sys.exit(run.stdout + run.stderr)
    found = {}
    for line in run.stdout.splitlines():
        if line.startswith('turn '):
            _, precision, *place, value = line.split()
            place = (int(precision), *map(int, place))
            assert place not in found, f'{place} twice'
            found[place] = Fraction(value)
    precisions = sorted({place[0] for place in found})
    assert precisions in ([24, 53], [24, 53, 113]) if kind == 'binary' else precisions == [int(kind)], precisions

    wanted = {}
    for at, point in enumerate(path['points']):
        overlap = [Fraction(x) for x in point['overlap']]
        for which, determinant in enumerate(point['determinants']):
            common = [[Fraction(x) for x in column] for column in determinant['common_orbitals']]
            for spin, given in enumerate(determinant['spins']):
                own = [[Fraction(x) for x in column] for column in given['orbitals']]
                for q in range(ORBITALS):
                    for p in range(ORBITALS):
                        if (p < given['occupied']) != (q < given['occupied']):
                            continue
                        exact = sum(common[p][a] * overlap[max(a, b) * (max(a, b) + 1) // 2 + min(a, b)] * own[q][b]
                                    for a in range(FUNCTIONS) for b in range(FUNCTIONS))
                        for precision in precisions:
                            wanted[precision, at, which, spin, p, q] = rounded(exact, precision)
    assert len(wanted) == 40 * len(precisions) and wanted.keys() == found.keys(), 'other elements'
    # The printed decimal is that of a number of the type.
    wrong = [place for place, x in wanted.items() if rounded(found[place], place[0]) != x]
    if wrong:
        sys.exit(f'{len(wrong)} of {len(wanted)} elements are not the rounded exact ones: {wrong[:5]}')
    print(f'{len(wanted)} elements, precisions {precisions}: equal')


main()
