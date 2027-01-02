#!/usr/bin/env python3
"""Exact rational checks of SCF-EQ-001 and SCF-EQ-051 leading to SCF-EQ-151.

See docs/derivations/scf/hartree-fock.md, "Energy after a step with lowered
occupied levels". In real orthonormal coordinates, the old and new RHF or
UHF spin densities are projectors of equal rank in each spin; the new ones
occupy the lowest shifted levels. The Fock map is linear in the densities
apart from the common one-electron matrix, with a self-adjoint linear part.
These finite examples check the steps of the derivation, not a general proof.
"""

try:
    from sympy import Matrix, Rational, diag, trace
except ImportError:
    raise SystemExit(77)


def check_step(paired, gap):
    """Two orbitals per spin, with a strict gap or a tie at the occupation boundary."""
    rotation = Matrix([[3, -4], [4, 3]]) / 5
    old = (diag(1, 0), diag(1, 0) if paired else diag(0, 1))
    occupied = rotation[:, :1]
    new = (occupied * occupied.T,) * 2
    eta = Rational(3, 2)
    levels = diag(-2, -2 + gap)
    shifted = rotation * levels * rotation.T

    def two_electron(d):
        # Self-adjoint with respect to the sum of spin trace products.
        return tuple(eta * spin + sum(d, Matrix.zeros(2)) / 3 for spin in d)

    h = shifted - sum(old, Matrix.zeros(2)) / 3

    def energy(d):
        return sum(trace((h + g / 2) * spin) for g, spin in zip(two_electron(d), d))

    change = tuple(after - before for before, after in zip(old, new))
    quadratic = sum(trace(g * delta) for g, delta in zip(two_electron(change), change))
    linear = 0
    norm = 0
    for before, after, delta, g in zip(old, new, change, two_electron(old)):
        assert before == before.T and after == after.T
        assert before**2 == before and after**2 == after and trace(before) == trace(after)
        fock = h + g
        fock_shifted = fock - eta * before
        assert fock_shifted * rotation == rotation * levels and levels[0, 0] <= levels[1, 1]
        assert fock_shifted * occupied * occupied.T == levels[0, 0] * after
        assert fock_shifted * before - before * fock_shifted == fock * before - before * fock
        assert trace(fock_shifted * delta) <= 0
        norm_spin = trace(delta**2)
        assert trace(before * delta) == -norm_spin / 2
        norm += norm_spin
        linear += trace(fock * delta)

    difference = energy(new) - energy(old)
    assert difference == linear + quadratic / 2
    bound = (quadratic - eta * norm) / 2
    assert norm > 0
    assert difference <= bound
    assert (difference == bound) == (gap == 0)


if __name__ == "__main__":
    for paired in (True, False):
        for gap in (0, 5):
            check_step(paired, gap)
    print("SCF-EQ-151: four exact rational checks passed")
