"""Independent reader of the density files of mahoqc-ci, M8 part E, and of mahoqc-mp2-gradient, M10 part D.

Written from docs/design/side-car-format.md only, with the standard library only. Every
number is an exact Fraction, so nothing is rounded on reading. The position of an element
is counted by listing the tuples, not computed with the binomial formula of the document;
the formula is compared with the list.
"""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from math import comb
from pathlib import Path

FRACTION_BITS = {'binary32': 23, 'binary64': 52, 'binary128': 112}


def decode(data, kind):
    """IEEE 754 interchange encodings, least significant byte first."""
    width, fraction = int(kind[6:]), FRACTION_BITS[kind]
    exponent_bits = width - 1 - fraction
    bias = 2 ** (exponent_bits - 1) - 1
    size = width // 8
    assert len(data) % size == 0
    values = []
    for start in range(0, len(data), size):
        word = int.from_bytes(data[start:start + size], 'little')
        sign = -1 if word >> (width - 1) else 1
        exponent = word >> fraction & (2 ** exponent_bits - 1)
        mantissa = word & (2 ** fraction - 1)
        assert exponent != 2 ** exponent_bits - 1, 'not finite'
        if exponent:
            mantissa += 2 ** fraction
        values.append(sign * mantissa * Q(2) ** (max(exponent, 1) - bias - fraction))
    return values


def elements(desc, directory, shape, symmetry, scalar, unit='dimensionless'):
    """The numbers of one file, after every check of its description."""
    keys = {'unit', 'shape', 'file', 'element_type', 'complex', 'symmetry', 'sha256'}
    text = desc['element_type'] == 'mpfr'
    keys |= {'precision_bits'} if text else {'byte_order'}
    keys |= {'packing'} if symmetry != 'none' else set()
    assert set(desc) == keys, set(desc) ^ keys
    assert desc['unit'] == unit and desc['shape'] == shape, desc
    assert desc['symmetry'] == symmetry and desc['complex'] is False
    assert desc['element_type'] == scalar['name']
    data = (Path(directory) / desc['file']).read_bytes()
    assert sha256(data).hexdigest() == desc['sha256']
    if text:
        assert desc['precision_bits'] == scalar['precision_bits'] and desc['file'].endswith('.txt')
        lines = data.decode('ascii').split('\n')
        assert lines.pop() == '' and '' not in lines
        values = [Q(line) for line in lines]
    else:
        assert desc['byte_order'] == 'little' and desc['file'].endswith('.bin')
        values = decode(data, desc['element_type'])
    count = 1
    for extent in shape:
        count *= extent
    assert len(values) == count
    return values


def spin_block_tuples(n, order):
    """For m = 0..order the tuples of spin orbitals (beta p is n + p) in the file order."""
    def by_last(j):  # the largest orbital decides first
        return sorted(combinations(range(n), j), key=lambda t: t[::-1])

    def position(t):
        return sum(comb(p, i + 1) for i, p in enumerate(t))

    blocks = []
    for m in range(order + 1):
        block = []
        for b in by_last(order - m):
            for a in by_last(m):
                assert len(block) == position(a) + comb(n, m) * position(b)
                block.append(a + tuple(n + p for p in b))
        blocks.append(block)
    return blocks


class Density:
    """One packed matrix; element(P, Q) for spin-orbital tuples in any order."""

    def __init__(self, desc, directory, n, order, scalar):
        assert desc['packing'] == {'order': order, 'orbitals': n}
        blocks = spin_block_tuples(n, order)
        length = sum(len(b) * (len(b) + 1) // 2 for b in blocks)
        values = iter(elements(desc, directory, [length], 'rdm_spin_blocks', scalar))
        self.n, self.order, self.blocks, self.stored = n, order, blocks, {}
        for block in blocks:
            for j, lower in enumerate(block):
                for upper in block[:j + 1]:
                    self.stored[upper, lower] = next(values)

    def element(self, upper, lower):
        sign = 1
        ordered = []
        for t in (upper, lower):
            if len(set(t)) < len(t):
                return Q(0)
            sign *= (-1) ** sum(t[i] > t[j] for i, j in combinations(range(len(t)), 2))
            ordered.append(tuple(sorted(t)))
        value = self.stored.get(tuple(ordered))
        if value is None:
            value = self.stored.get(tuple(ordered[::-1]), Q(0))
        return sign * value

    def trace(self, m):
        return sum((self.stored[t, t] for t in self.blocks[m]), Q(0))


def full_array(desc, directory, shape, scalar, unit='dimensionless'):
    """An array stored with the first index fastest, as a function of its indices."""
    values = elements(desc, directory, shape, 'none', scalar, unit)

    def at(*index):
        position = 0
        for i, extent in zip(reversed(index), reversed(shape)):
            assert 0 <= i < extent
            position = position * extent + i
        return values[position]
    return at
