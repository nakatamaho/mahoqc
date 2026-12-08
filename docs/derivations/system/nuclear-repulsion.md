# Derivation: nuclear repulsion energy in atomic units

Status: derivation for milestone M1. The normative result is
[`GEO-EQ-004`](../../formulation/system/molecular-system.md#geo-eq-004) in
[`molecular-system.md`](../../formulation/system/molecular-system.md). Notation
follows [`notation.md`](../../formulation/notation.md), in particular the
section [Molecular system](../../formulation/notation.md#molecular-system).

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`GEO-EQ-101`](#geo-eq-101) | Coulomb energy of two point charges in SI units | [`GEO-EQ-101`](#geo-eq-101) |
| [`GEO-EQ-102`](#geo-eq-102) | Charge of a point nucleus | [`GEO-EQ-102`](#geo-eq-102) |
| [`GEO-EQ-103`](#geo-eq-103) | Physical distance from its value in bohr | [`GEO-EQ-103`](#geo-eq-103) |
| [`GEO-EQ-104`](#geo-eq-104) | Hartree energy in terms of $e$, $\epsilon_0$, $a_0$ | [`GEO-EQ-104`](#geo-eq-104) |
| [`GEO-EQ-105`](#geo-eq-105) | Pair energy expressed with the Hartree energy | [`GEO-EQ-105`](#geo-eq-105) |
| [`GEO-EQ-106`](#geo-eq-106) | Pair energy in hartree | [`GEO-EQ-106`](#geo-eq-106) |
| [`GEO-EQ-107`](#geo-eq-107) | Total energy as half the sum over ordered pairs | [`GEO-EQ-107`](#geo-eq-107) |
| [`GEO-EQ-108`](#geo-eq-108) | Symmetry of the pair energy | [`GEO-EQ-108`](#geo-eq-108) |
| [`GEO-EQ-109`](#geo-eq-109) | Total energy as the sum over unordered pairs | [`GEO-EQ-004`](../../formulation/system/molecular-system.md#geo-eq-004) |

## Sources

- [CODATA 2022](../../references/bibliography.md#codata-2022): the
  expression $E_{\mathrm h} = e^2/(4\pi\epsilon_0 a_0)$ for the Hartree energy,
  printed with the entry "Hartree energy" in Table XXXIII and with "a.u. of
  energy" in Table XXXV, and the atomic units of charge ($e$) and length
  ($a_0$) in Table XXXV.
- [Loos (2026)](../../references/bibliography.md#loos-2026): the nucleus-nucleus
  repulsion operator in atomic units, Eq. (1.3b), and its role as a constant
  added to the clamped-nuclei electronic energy, Eqs. (1.6) and (1.66)–(1.67).
  Used to check the result, not as its starting point.

External equation numbers in parentheses are those of the source and are not
MahoQC IDs.

## Assumptions

The assumptions are stated normatively in
[`molecular-system.md`](../../formulation/system/molecular-system.md#assumptions)
and restated here in the form this derivation uses.

- [`GEO-AS-001`](../../formulation/system/molecular-system.md#geo-as-001)
  (point nuclei): each nucleus is a point charge $Z_A e$ at a fixed position
  $\mathbf R_A$, with $Z_A$ the atomic number of its element. Finite nuclear
  charge distributions are excluded (owner decision 2; deferred to M11).
- [`GEO-AS-002`](../../formulation/system/molecular-system.md#geo-as-002)
  (electrostatics of point charges): two point charges $q_1$ and $q_2$ at a
  distance $\bar r > 0$ in vacuum have the potential energy of
  [`GEO-EQ-101`](#geo-eq-101), with the energy zero at infinite separation,
  and the energy of a set of point charges is the sum of the energies of its
  pairs (superposition). This is standard classical electrostatics; it is
  stated as the starting point and is not taken from a cited text.
- [`GEO-AS-003`](../../formulation/system/molecular-system.md#geo-as-003)
  (distinct positions): $R_{AB} > 0$ for $A \neq B$. The energy of two
  coincident point charges is not defined.
- The interaction of a nucleus with itself is not part of the energy. For a
  point charge it is infinite, and it does not depend on the geometry.

Quantities with a bar, such as $\bar r$ and $\bar U$, are dimensional SI
quantities. Quantities without a bar are the dimensionless numerical values of
the corresponding quantities in atomic units, as everywhere in MahoQC
([`NOT-EQ-001`](../../formulation/notation.md#not-eq-001)).

## Pair energy

Assumption [`GEO-AS-002`](../../formulation/system/molecular-system.md#geo-as-002) gives, in SI units,

<a id="geo-eq-101"></a>
**Equation `GEO-EQ-101`**

$$
\bar U(q_1, q_2, \bar r) = \frac{q_1 q_2}{4 \pi \epsilon_0 \bar r}.
$$

By [`GEO-AS-001`](../../formulation/system/molecular-system.md#geo-as-001) the charge of nucleus $A$ is

<a id="geo-eq-102"></a>
**Equation `GEO-EQ-102`**

$$
q_A = Z_A e .
$$

The distance between nuclei $A$ and $B$ is a length; its numerical value in
the atomic unit of length, the bohr, is $R_{AB}$:

<a id="geo-eq-103"></a>
**Equation `GEO-EQ-103`**

$$
\bar r_{AB} = R_{AB} a_0 .
$$

CODATA 2022 gives the atomic unit of energy, the Hartree energy, as

<a id="geo-eq-104"></a>
**Equation `GEO-EQ-104`**

$$
E_{\mathrm h} = \frac{e^2}{4 \pi \epsilon_0 a_0}.
$$

Substituting [`GEO-EQ-102`](#geo-eq-102) and [`GEO-EQ-103`](#geo-eq-103) into
[`GEO-EQ-101`](#geo-eq-101) and grouping the constants as in
[`GEO-EQ-104`](#geo-eq-104):

<a id="geo-eq-105"></a>
**Equation `GEO-EQ-105`**

$$
\bar U_{AB} = \frac{Z_A e \, Z_B e}{4 \pi \epsilon_0 R_{AB} a_0} = \frac{Z_A Z_B}{R_{AB}} \frac{e^2}{4 \pi \epsilon_0 a_0} = \frac{Z_A Z_B}{R_{AB}} E_{\mathrm h}.
$$

The numerical value of the pair energy in hartree is therefore

<a id="geo-eq-106"></a>
**Equation `GEO-EQ-106`**

$$
U_{AB} = \frac{\bar U_{AB}}{E_{\mathrm h}} = \frac{Z_A Z_B}{R_{AB}}.
$$

The step from [`GEO-EQ-101`](#geo-eq-101) to [`GEO-EQ-106`](#geo-eq-106) is
transformation **`GEO-TR-001`**:

```text
GEO-TR-001
From: GEO-EQ-101
To: GEO-EQ-106
Using: GEO-EQ-102, GEO-EQ-103, GEO-EQ-104
Assumptions: GEO-AS-001, GEO-AS-002, GEO-AS-003 (R_AB > 0, so the division is defined)
Verification: by inspection; symbolic check planned (docs/verification/system.md)
```

The same result follows directly from [`NOT-EQ-001`](../../formulation/notation.md#not-eq-001):
with $e = 4\pi\epsilon_0 = 1$, the pair energy of [`GEO-EQ-101`](#geo-eq-101)
with charges $Z_A$ and $Z_B$ at distance $R_{AB}$ is $Z_A Z_B / R_{AB}$. The
explicit route above shows that the unit of the result is the hartree defined by
CODATA, and that no conversion factor enters: only the identity
[`GEO-EQ-104`](#geo-eq-104), which holds by the definition of $E_{\mathrm h}$
and is independent of the numerical values of the constants.

## Sum over pairs

By the superposition part of [`GEO-AS-002`](../../formulation/system/molecular-system.md#geo-as-002), and excluding
self-interaction, the energy of $N_{\mathrm{nuc}}$ point nuclei is the sum of
the pair energies over all unordered pairs. Written over ordered pairs, every
unordered pair occurs twice:

<a id="geo-eq-107"></a>
**Equation `GEO-EQ-107`**

$$
E_{\mathrm{nuc}} = \frac{1}{2} \sum_{A=1}^{N_{\mathrm{nuc}}} \sum_{\substack{B=1 \\ B \neq A}}^{N_{\mathrm{nuc}}} U_{AB}.
$$

Because $R_{AB} = \lVert \mathbf R_A - \mathbf R_B \rVert = \lVert \mathbf R_B - \mathbf R_A \rVert = R_{BA}$
and multiplication of the charges is commutative,

<a id="geo-eq-108"></a>
**Equation `GEO-EQ-108`**

$$
U_{AB} = U_{BA}.
$$

Splitting the double sum of [`GEO-EQ-107`](#geo-eq-107) into the terms with
$B > A$ and those with $B < A$, and renaming the summation labels of the
second part, the two parts are equal by [`GEO-EQ-108`](#geo-eq-108). Hence

<a id="geo-eq-109"></a>
**Equation `GEO-EQ-109`**

$$
E_{\mathrm{nuc}} = \sum_{A=1}^{N_{\mathrm{nuc}} - 1} \sum_{B=A+1}^{N_{\mathrm{nuc}}} \frac{Z_A Z_B}{R_{AB}}.
$$

This is the normative [`GEO-EQ-004`](../../formulation/system/molecular-system.md#geo-eq-004).
For $N_{\mathrm{nuc}} = 1$ both sums are empty and $E_{\mathrm{nuc}} = 0$.

```text
GEO-TR-002
From: GEO-EQ-106, GEO-EQ-107
To: GEO-EQ-109
Using: GEO-EQ-108
Assumptions: GEO-AS-002 (superposition), GEO-AS-003
Verification: by inspection; symbolic check planned (docs/verification/system.md)
```

## Check against the literature

Eq. (1.3b) of Loos (2026) writes the nucleus-nucleus repulsion operator in
atomic units as the sum over $A < B$ of $Z_A Z_B / R_{AB}$, and Eqs. (1.6) and
(1.66)–(1.67) treat it as a constant added to the clamped-nuclei electronic
energy. [`GEO-EQ-109`](#geo-eq-109) agrees with that expression. Loos (2026)
labels nuclei $A = 1, \ldots, M$; MahoQC writes $N_{\mathrm{nuc}}$ for the
number of nuclei because $\mathcal M$ is the multiplicity
([`notation.md`](../../formulation/notation.md#relation-to-the-source-notation)).

## Properties used in verification

These follow from [`GEO-EQ-109`](#geo-eq-109) and are not further
assumptions:

- $E_{\mathrm{nuc}}$ depends on the positions only through the distances
  $R_{AB}$; it is invariant under translations, rotations, and reflections of
  the whole geometry.
- It is invariant under a relabelling of the nuclei, because the set of
  unordered pairs does not change.
- Under a uniform scaling $\mathbf R_A \to \lambda \mathbf R_A$ with
  $\lambda > 0$, every $R_{AB}$ scales by $\lambda$ and $E_{\mathrm{nuc}}$ by
  $1/\lambda$.
- Every term is positive, so $E_{\mathrm{nuc}} > 0$ when
  $N_{\mathrm{nuc}} \ge 2$.
