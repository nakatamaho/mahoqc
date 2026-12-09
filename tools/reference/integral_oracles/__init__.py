"""Independent integral oracles of docs/verification/integrals.md.

Section "Independent oracles" of that document defines three oracles; this
package implements them for primitive Cartesian Gaussians. Contraction,
renormalization of contracted functions, and the solid-harmonic
transformation are not part of this package.

Modules
-------

``common``
    Primitive and Shell, the component order of GBS-EQ-003
    (``cartesian_components``, ``component_position``), and the primitive
    normalization factor N_l(xi) C_a of GBS-EQ-005 and GBS-EQ-006.
``exact``
    Oracle 1 (SymPy): exact overlap and kinetic energy from the defining
    integrals, and the s-type closed forms of Boys (1950), Eqs. (17), (26).
``transform``
    Oracle 2 (mpmath): nuclear attraction and repulsion by the Gaussian
    transform HER-EQ-151 and mpmath.quad; no Hermite Gaussian, no Boys
    function.
``obara_saika``
    Oracle 3 (mpmath, and exact rationals for overlap and kinetic energy):
    Obara-Saika recurrences with the Head-Gordon-Pople horizontal step, any
    angular momentum (verified up to l = 6), with Boys values from
    ``boys_reference``.
``boys_reference``
    F_n(w) by mpmath.gammainc and mpmath.quad (and mpmath.erf for n = 0),
    required to agree.
``selfcheck``
    The cross-checks run by tools/reference/integral-oracles.py.

Interface for test generators
-----------------------------

All functions take ``Primitive(powers, exponent, center)`` objects (or
``Shell(l, exponent, center)`` for the block functions), with numbers as
described in ``common``. Positions are in bohr and exponents in bohr^-2.

Integrals are over the unnormalized G_a of GBS-EQ-001, exactly as
[a|b], [a|T|b], [a|V|b], [ab|cd] of molecular-integrals.md. With
``normalized=True`` each primitive is multiplied by N_l(xi) C_a, so that it
has unit norm. ``dps`` is the number of decimal digits of the returned mpf
values; the oracles work internally with ``guard`` more digits (default 50
for oracle 3, ``obara_saika.DEFAULT_GUARD_DIGITS``, and 30 for oracle 2 and
the Boys references, ``common.DEFAULT_GUARD_DIGITS``; at least
``common.MIN_GUARD_DIGITS`` = 10 everywhere).

Every numerical function of oracle 3 verifies its own accuracy by default
(``verify=True``): it evaluates at ``guard`` and at ``guard + dps`` digits
and raises ``obara_saika.PrecisionLossError`` unless the two agree to
``dps`` digits (or the value is zero at that precision relative to its
absolute companion; pass ``info={}`` to receive the list of such values).
The validated region of the default guard is stated in ``obara_saika``.
Test generators should keep ``verify=True``.

Oracle 3 (the main reference)::

    obara_saika.overlap(ga, gb, dps=50, normalized=False, verify=True, info=None)
    obara_saika.kinetic(ga, gb, dps=50, normalized=False, verify=True, info=None)
    obara_saika.nuclear_attraction(ga, gb, nuclei, dps=50, normalized=False, ...)
        # nuclei: sequence of (Z_C, R_C); includes -Z_C as in NAI-EQ-002
    obara_saika.electron_repulsion(ga, gb, gc, gd, dps=50, normalized=False, ...)
        # chemists' order: G_a G_b electron 1, G_c G_d electron 2
    obara_saika.overlap_rational(ga, gb) / kinetic_rational(ga, gb)
        # exact (c, zeta, xi_ab |R_a-R_b|^2) for rational input:
        # value = c (pi/zeta)^(3/2) exp(-xi_ab |R_a-R_b|^2)
    obara_saika.one_electron_blocks(sa, sb, nuclei=(), dps=50, normalized=False, ...)
        # dict of blocks [pos(a)][pos(b)] in GBS-EQ-003 order
    obara_saika.repulsion_components(sa, sb, sc, sd, components=None, dps=50,
                                     normalized=False, ...)
        # {(pos_a, pos_b, pos_c, pos_d): value}

Oracle 1::

    exact.overlap(ga, gb) / exact.kinetic(ga, gb)            # SymPy expressions
    exact.overlap_cofactor(ga, gb) / exact.kinetic_cofactor(ga, gb)  # Fraction c
    exact.nuclear_attraction_s(ga, gb, nuclei)              # s functions only
    exact.electron_repulsion_s(ga, gb, gc, gd)              # s functions only
    exact.evaluate(expr, dps)                               # mpf

Oracle 2::

    transform.nuclear_attraction(ga, gb, nuclei, dps=50, normalized=False)
    transform.electron_repulsion(ga, gb, gc, gd, dps=50, normalized=False)

Boys function::

    boys_reference.boys(n, w, dps) / boys_list(nmax, w, dps)

Only the Python standard library, SymPy (core), and mpmath are used.
"""

from .common import (DEFAULT_GUARD_DIGITS, MIN_GUARD_DIGITS, Primitive, Shell,
                     cartesian_components, component_position, primitive_normalization)

__all__ = [
    "DEFAULT_GUARD_DIGITS",
    "MIN_GUARD_DIGITS",
    "Primitive",
    "Shell",
    "cartesian_components",
    "component_position",
    "primitive_normalization",
]
