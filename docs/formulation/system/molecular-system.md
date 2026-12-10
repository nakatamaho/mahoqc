# Molecular system

**Status: normative** for milestone M1. This document defines the molecular
system of MahoQC: the elements and nuclear charges, the internuclear distances,
the nuclear repulsion energy, the electron count, and the numbers of electrons
of each spin, together with the conditions under which a system is admissible.
Notation follows [`notation.md`](../notation.md#molecular-system). All
quantities are in Hartree atomic units
([`NOT-EQ-001`](../notation.md#not-eq-001)): positions and distances in bohr,
energies in hartree, charges in units of the elementary charge.

The derivations are
[`nuclear-repulsion.md`](../../derivations/system/nuclear-repulsion.md) and
[`electron-counts.md`](../../derivations/system/electron-counts.md). Software
design is in [`system.md`](../../design/system.md) and verification in
[`system.md`](../../verification/system.md).

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`GEO-EQ-001`](#geo-eq-001) | Nuclear charge is the atomic number of the element | [`GEO-EQ-001`](#geo-eq-001) |
| [`GEO-EQ-002`](#geo-eq-002) | Internuclear distance | [`GEO-EQ-002`](#geo-eq-002) |
| [`GEO-EQ-003`](#geo-eq-003) | Distinct nuclear positions | [`GEO-EQ-003`](#geo-eq-003) |
| [`GEO-EQ-004`](#geo-eq-004) | Nuclear repulsion energy | [`GEO-EQ-004`](#geo-eq-004) |
| [`GEO-EQ-005`](#geo-eq-005) | Electron count | [`GEO-EQ-005`](#geo-eq-005) |
| [`GEO-EQ-006`](#geo-eq-006) | Total spin from the multiplicity | [`GEO-EQ-006`](#geo-eq-006) |
| [`GEO-EQ-007`](#geo-eq-007) | Difference of the spin counts (high-spin convention) | [`GEO-EQ-007`](#geo-eq-007) |
| [`GEO-EQ-008`](#geo-eq-008) | Sum of the spin counts | [`GEO-EQ-008`](#geo-eq-008) |
| [`GEO-EQ-009`](#geo-eq-009) | Number of alpha electrons | [`GEO-EQ-009`](#geo-eq-009) |
| [`GEO-EQ-010`](#geo-eq-010) | Number of beta electrons | [`GEO-EQ-010`](#geo-eq-010) |
| [`GEO-EQ-011`](#geo-eq-011) | Admissibility of charge and multiplicity | [`GEO-EQ-011`](#geo-eq-011) |
| [`GEO-EQ-012`](#geo-eq-012) | Ordering of the spin counts | [`GEO-EQ-012`](#geo-eq-012) |

<a id="assumptions"></a>
## Assumptions

The system is defined under the following assumptions. Their justification
and use are in the derivations, which link back here.

- <a id="geo-as-001"></a>**`GEO-AS-001` (point nuclei).** Each nucleus $A$ is
  a point charge $Z_A$, in units of the elementary charge, at a fixed position
  $\mathbf R_A$; $Z_A$ is the atomic number of its element
  ([`GEO-EQ-001`](#geo-eq-001)). Finite nuclear charge distributions are
  excluded (deferred to M16).
- <a id="geo-as-002"></a>**`GEO-AS-002` (electrostatics of point charges).**
  Two point charges $q_1$ and $q_2$ at a distance $r > 0$ in vacuum have the
  potential energy $q_1 q_2 / r$ in atomic units, with the energy zero at
  infinite separation (Coulomb's law; its SI form is
  [`GEO-EQ-101`](../../derivations/system/nuclear-repulsion.md#geo-eq-101)),
  and the energy of a set of point charges is the sum of the energies of its
  pairs. The interaction of a nucleus with itself is not part of the energy.
- <a id="geo-as-003"></a>**`GEO-AS-003` (distinct positions).** The energy is
  defined only when no two nuclei coincide ([`GEO-EQ-003`](#geo-eq-003)).
- <a id="geo-as-004"></a>**`GEO-AS-004` (electrons).** Each electron carries
  the charge $-1$, in units of the elementary charge, and spin $1/2$. The
  system consists of $N_{\mathrm{nuc}} \ge 1$ nuclei and $N$ electrons and
  nothing else: there are no ghost atoms, no external point charges, and no
  nuclear charge other than the atomic number.
- <a id="geo-as-005"></a>**`GEO-AS-005` (input integers).** The total charge
  $\mathcal Q$ is an integer and the multiplicity $\mathcal M$ is an integer
  with $\mathcal M \ge 1$. Both are given by the input.
- <a id="geo-as-006"></a>**`GEO-AS-006` (high-spin convention).** The spin
  counts describe the component $\mathcal M_S = \mathcal S$ of the multiplet
  of total spin $\mathcal S$. The justification is in
  [`electron-counts.md`](../../derivations/system/electron-counts.md#geo-eq-157).
- <a id="geo-as-007"></a>**`GEO-AS-007` (spin operators).** The operators
  $\hat{\mathcal S}^2$ and $\hat{\mathcal S}_z$ act on the spin coordinates of
  the electrons only. They are Hermitian and commute; their simultaneous
  eigenvalues are $\mathcal S(\mathcal S + 1)$ with
  $\mathcal S \in \{0, 1/2, 1, \ldots\}$ and $\mathcal M_S$ with
  $\mathcal M_S \in \{-\mathcal S, -\mathcal S + 1, \ldots, \mathcal S\}$
  ([Loos (2026)](../../references/bibliography.md#loos-2026),
  Eqs. (1.238)–(1.240)).

Nuclei are labelled in the order of the input, and the order is never
changed.

## Elements and nuclear charges

<a id="geo-def-001"></a>
**Definition `GEO-DEF-001` (element symbols).** The element symbols are the
118 symbols of the [IUPAC Periodic Table of the Elements, version dated 4 May
2022](../../references/bibliography.md#iupac-periodic-table-2022), written with
the capitalization printed there. The symbol at position $Z$ of the list below
denotes the element with atomic number $Z$.

| $Z$ | Symbols in order of increasing $Z$ |
| --- | --- |
| 1–10 | `H` `He` `Li` `Be` `B` `C` `N` `O` `F` `Ne` |
| 11–20 | `Na` `Mg` `Al` `Si` `P` `S` `Cl` `Ar` `K` `Ca` |
| 21–30 | `Sc` `Ti` `V` `Cr` `Mn` `Fe` `Co` `Ni` `Cu` `Zn` |
| 31–40 | `Ga` `Ge` `As` `Se` `Br` `Kr` `Rb` `Sr` `Y` `Zr` |
| 41–50 | `Nb` `Mo` `Tc` `Ru` `Rh` `Pd` `Ag` `Cd` `In` `Sn` |
| 51–60 | `Sb` `Te` `I` `Xe` `Cs` `Ba` `La` `Ce` `Pr` `Nd` |
| 61–70 | `Pm` `Sm` `Eu` `Gd` `Tb` `Dy` `Ho` `Er` `Tm` `Yb` |
| 71–80 | `Lu` `Hf` `Ta` `W` `Re` `Os` `Ir` `Pt` `Au` `Hg` |
| 81–90 | `Tl` `Pb` `Bi` `Po` `At` `Rn` `Fr` `Ra` `Ac` `Th` |
| 91–100 | `Pa` `U` `Np` `Pu` `Am` `Cm` `Bk` `Cf` `Es` `Fm` |
| 101–110 | `Md` `No` `Lr` `Rf` `Db` `Sg` `Bh` `Hs` `Mt` `Ds` |
| 111–118 | `Rg` `Cn` `Nh` `Fl` `Mc` `Lv` `Ts` `Og` |

A string that is not one of these 118 symbols, exactly, does not denote an
element. In particular, symbols are case-sensitive, and isotope labels such as
`D` and `T` and placeholder symbols for unnamed elements are not element
symbols. Which elements a method supports is decided by that method.

Each nucleus $A$ is given by an element symbol and a position $\mathbf R_A$.
Its charge is the atomic number of its element:

<a id="geo-eq-001"></a>
**Equation `GEO-EQ-001`**

$$
Z_A \equiv Z(\text{element of nucleus } A) \in \{1, 2, \ldots, 118\}.
$$

## Geometry

The distance between nuclei $A$ and $B$ is the Euclidean distance

<a id="geo-eq-002"></a>
**Equation `GEO-EQ-002`**

$$
R_{AB} \equiv \lVert \mathbf R_A - \mathbf R_B \rVert = \sqrt{(R_{A,x} - R_{B,x})^2 + (R_{A,y} - R_{B,y})^2 + (R_{A,z} - R_{B,z})^2}.
$$

A geometry is admissible only if no two nuclei coincide:

<a id="geo-eq-003"></a>
**Equation `GEO-EQ-003`**

$$
R_{AB} > 0 \quad \text{for all } A \neq B .
$$

No lower bound other than $R_{AB} > 0$ is imposed, and a short distance is not
reported. Whether two nuclei coincide is decided on the positions as
represented in the working scalar type; see
[`system.md`](../../design/system.md#validation-and-errors).

## Nuclear repulsion energy

The nuclear repulsion energy is the electrostatic energy of the point nuclei:

<a id="geo-eq-004"></a>
**Equation `GEO-EQ-004`**

$$
E_{\mathrm{nuc}} \equiv \sum_{A=1}^{N_{\mathrm{nuc}} - 1} \sum_{B=A+1}^{N_{\mathrm{nuc}}} \frac{Z_A Z_B}{R_{AB}}.
$$

It is in hartree when $R_{AB}$ is in bohr. For $N_{\mathrm{nuc}} = 1$ the sum
is empty and $E_{\mathrm{nuc}} = 0$. It is defined only for admissible
geometries ([`GEO-EQ-003`](#geo-eq-003)). The order in which the terms are
added in finite precision is fixed by the design document; mathematically the
sum does not depend on it.

## Electron count

With the total charge $\mathcal Q$ given by the input, the number of electrons
is

<a id="geo-eq-005"></a>
**Equation `GEO-EQ-005`**

$$
N \equiv \sum_{A=1}^{N_{\mathrm{nuc}}} Z_A - \mathcal Q .
$$

## Spin counts

The multiplicity $\mathcal M$ given by the input determines the total spin
quantum number

<a id="geo-eq-006"></a>
**Equation `GEO-EQ-006`**

$$
\mathcal S \equiv \frac{\mathcal M - 1}{2}.
$$

The spin counts describe the component $\mathcal M_S = \mathcal S$ of the
multiplet ([`GEO-AS-006`](#geo-as-006)), so that

<a id="geo-eq-007"></a>
**Equation `GEO-EQ-007`**

$$
N_{\alpha} - N_{\beta} = 2 \mathcal M_S = \mathcal M - 1,
$$

<a id="geo-eq-008"></a>
**Equation `GEO-EQ-008`**

$$
N_{\alpha} + N_{\beta} = N .
$$

Their solution defines the numbers of alpha and beta electrons:

<a id="geo-eq-009"></a>
**Equation `GEO-EQ-009`**

$$
N_{\alpha} \equiv \frac{N + \mathcal M - 1}{2},
$$

<a id="geo-eq-010"></a>
**Equation `GEO-EQ-010`**

$$
N_{\beta} \equiv \frac{N - \mathcal M + 1}{2}.
$$

## Admissibility of charge and multiplicity

A charge and a multiplicity are admissible exactly when all three of the
following hold:

<a id="geo-eq-011"></a>
**Equation `GEO-EQ-011`**

$$
N \ge 0, \qquad \mathcal M - 1 \le N, \qquad N - (\mathcal M - 1) \equiv 0 \pmod 2 .
$$

These are the conditions for $N_{\alpha}$ and $N_{\beta}$ to be nonnegative
integers, and they are exactly the conditions under which a state of $N$
electrons with total spin $\mathcal S$ exists: they are necessary
([`GEO-EQ-165`](../../derivations/system/electron-counts.md#geo-eq-165)), and
when they hold the determinant with $N_{\beta}$ doubly occupied and
$2\mathcal S$ singly occupied $\alpha$ spatial orbitals is an eigenfunction of
$\hat{\mathcal S}^2$ with total spin $\mathcal S$ and $\mathcal M_S = \mathcal S$
([`electron-counts.md`](../../derivations/system/electron-counts.md#sufficiency)).
$N = 0$ is admissible, with $\mathcal M = 1$ and
$N_{\alpha} = N_{\beta} = 0$. For an admissible system,

<a id="geo-eq-012"></a>
**Equation `GEO-EQ-012`**

$$
N_{\alpha} \ge N_{\beta} \ge 0 .
$$

## A molecular system

A molecular system is admissible when every nucleus has an element of
[`GEO-DEF-001`](#geo-def-001), its geometry satisfies
[`GEO-EQ-003`](#geo-eq-003), and its charge and multiplicity satisfy
[`GEO-EQ-011`](#geo-eq-011). For an admissible system MahoQC defines the
quantities $E_{\mathrm{nuc}}$ ([`GEO-EQ-004`](#geo-eq-004)), $N$
([`GEO-EQ-005`](#geo-eq-005)), $N_{\alpha}$ ([`GEO-EQ-009`](#geo-eq-009)), and
$N_{\beta}$ ([`GEO-EQ-010`](#geo-eq-010)). A system that is not admissible is
rejected; nothing is computed for it.
