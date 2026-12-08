# Gaussian basis functions

**Status: normative** for milestone M2. This document defines the Gaussian
atomic-orbital (AO) basis functions of MahoQC: primitive Cartesian Gaussians,
contraction and normalization, the real solid harmonics, the order of the
functions of a shell, and the transformation from Cartesian to real
solid-harmonic functions. Notation follows
[`notation.md`](../notation.md#gaussian-basis-functions-and-integrals). All
quantities are in Hartree atomic units
([`NOT-EQ-001`](../notation.md#not-eq-001)): positions in bohr, exponents in
$\mathrm{bohr}^{-2}$.

The derivation is
[`gaussian-basis-functions.md`](../../derivations/basis/gaussian-basis-functions.md).
The integrals over these functions are defined in
[`molecular-integrals.md`](../integrals/molecular-integrals.md). Software
design is in [`basis.md`](../../design/basis.md) and verification in
[`basis.md`](../../verification/basis.md).

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`GBS-EQ-001`](#gbs-eq-001) | Primitive Cartesian Gaussian | [`GBS-EQ-001`](#gbs-eq-001) |
| [`GBS-EQ-002`](#gbs-eq-002) | Cartesian components of a shell and their number | [`GBS-EQ-002`](#gbs-eq-002) |
| [`GBS-EQ-003`](#gbs-eq-003) | Position of a Cartesian component within its shell | [`GBS-EQ-003`](#gbs-eq-003) |
| [`GBS-EQ-004`](#gbs-eq-004) | Double factorial of odd numbers | [`GBS-EQ-004`](#gbs-eq-004) |
| [`GBS-EQ-005`](#gbs-eq-005) | Normalization constant of a primitive | [`GBS-EQ-005`](#gbs-eq-005) |
| [`GBS-EQ-006`](#gbs-eq-006) | Normalization factor of a Cartesian component | [`GBS-EQ-006`](#gbs-eq-006) |
| [`GBS-EQ-007`](#gbs-eq-007) | Normalization constant of a contracted function | [`GBS-EQ-007`](#gbs-eq-007) |
| [`GBS-EQ-008`](#gbs-eq-008) | Contracted Cartesian basis function | [`GBS-EQ-008`](#gbs-eq-008) |
| [`GBS-EQ-009`](#gbs-eq-009) | Real solid harmonic as a polynomial | [`GBS-EQ-009`](#gbs-eq-009) |
| [`GBS-EQ-010`](#gbs-eq-010) | Normalization constant of a real solid harmonic | [`GBS-EQ-010`](#gbs-eq-010) |
| [`GBS-EQ-011`](#gbs-eq-011) | Contracted real-solid-harmonic basis function | [`GBS-EQ-011`](#gbs-eq-011) |
| [`GBS-EQ-012`](#gbs-eq-012) | Position of a solid-harmonic component within its shell | [`GBS-EQ-012`](#gbs-eq-012) |
| [`GBS-EQ-013`](#gbs-eq-013) | Monomial coefficients of a real solid harmonic | [`GBS-EQ-013`](#gbs-eq-013) |
| [`GBS-EQ-014`](#gbs-eq-014) | Solid-harmonic functions as combinations of Cartesian functions | [`GBS-EQ-014`](#gbs-eq-014) |
| [`GBS-EQ-015`](#gbs-eq-015) | Cartesian-to-solid-harmonic matrix | [`GBS-EQ-015`](#gbs-eq-015) |
| [`GBS-EQ-016`](#gbs-eq-016) | Transformation of one-electron integrals | [`GBS-EQ-016`](#gbs-eq-016) |
| [`GBS-EQ-017`](#gbs-eq-017) | Transformation of two-electron integrals | [`GBS-EQ-017`](#gbs-eq-017) |
| [`GBS-EQ-018`](#gbs-eq-018) | Every basis function has unit norm | [`GBS-EQ-018`](#gbs-eq-018) |
| [`GBS-EQ-019`](#gbs-eq-019) | Cartesian basis function as a sum of primitives | [`GBS-EQ-019`](#gbs-eq-019) |
| [`GBS-EQ-020`](#gbs-eq-020) | One-electron AO integral from primitive integrals | [`GBS-EQ-020`](#gbs-eq-020) |
| [`GBS-EQ-021`](#gbs-eq-021) | Two-electron AO integral from primitive integrals | [`GBS-EQ-021`](#gbs-eq-021) |

<a id="assumptions"></a>
## Assumptions

- <a id="gbs-as-001"></a>**`GBS-AS-001` (normalized-primitive coefficients).**
  The contraction coefficients $D_g$ of a shell refer to normalized primitives:
  the contracted radial function is $\sum_g D_g \mathcal N_{\ell}(\xi_g) \exp(-\xi_g r^2)$
  before renormalization (owner decision 3 of 2026-12-08). This is the
  convention of the basis-set data MahoQC imports
  ([`basis.md`](../../design/basis.md#basis-set-data)).
- <a id="gbs-as-002"></a>**`GBS-AS-002` (exponents).** Every exponent is a
  positive real number, $\xi_g > 0$. Two primitives of one contraction may
  have equal exponents.
- <a id="gbs-as-003"></a>**`GBS-AS-003` (nonzero contraction).** The
  contracted radial function of a shell is not identically zero, so that the
  sum of [`GBS-EQ-007`](#gbs-eq-007) is positive. A contraction for which it is
  not is not a basis function and is rejected.
- <a id="gbs-as-004"></a>**`GBS-AS-004` (real functions).** All basis
  functions are real. Complex conjugation in the integral definitions of
  [`notation.md`](../notation.md#not-eq-007) has no effect on them.
- <a id="gbs-as-005"></a>**`GBS-AS-005` (centers on nuclei).** Every shell is
  centered on a nucleus of the molecular system
  ([`molecular-system.md`](../system/molecular-system.md)). Basis functions
  without a nucleus (ghost centers) are excluded in M2.

## Shells

<a id="gbs-def-001"></a>
**Definition `GBS-DEF-001` (shell).** A shell consists of a center
$\mathbf R_A$, the position of nucleus $A$; an angular momentum $\ell \ge 0$;
and $N_{\mathrm{prim}} \ge 1$ primitives, each an exponent $\xi_g$ and a contraction
coefficient $D_g$. A shell defines one contracted radial function and its
angular components: $(\ell + 1)(\ell + 2)/2$ Cartesian components
([`GBS-EQ-008`](#gbs-eq-008)) or $2\ell + 1$ real solid-harmonic components
([`GBS-EQ-011`](#gbs-eq-011)).

A basis-set entry whose coefficients form a matrix (a general contraction,
several contracted functions over the same exponents) defines one shell per
column. An entry that lists several angular momenta over the same exponents,
for example an $s$ and a $p$ function sharing exponents, defines one shell per
angular momentum, each with its own column of coefficients. The order of the
shells this produces is fixed in [`GBS-DEF-002`](#gbs-def-002).

## Primitive Cartesian Gaussians

A primitive Cartesian Gaussian with power triple $\mathbf a$, exponent $\xi$,
and center $\mathbf R$ is

<a id="gbs-eq-001"></a>
**Equation `GBS-EQ-001`**

$$
G_{\mathbf a}(\mathbf r; \xi, \mathbf R) \equiv (x - R_x)^{a_x} (y - R_y)^{a_y} (z - R_z)^{a_z} \exp\left(-\xi \lVert \mathbf r - \mathbf R \rVert^2\right).
$$

It is unnormalized. The Cartesian components of a shell of angular momentum
$\ell$ are all power triples of total degree $\ell$:

<a id="gbs-eq-002"></a>
**Equation `GBS-EQ-002`**

$$
\mathcal A_{\ell} \equiv \{ \mathbf a \in \mathbb N_0^3 : a_x + a_y + a_z = \ell \}, \qquad \lvert \mathcal A_{\ell} \rvert = \frac{(\ell + 1)(\ell + 2)}{2}.
$$

The components are ordered lexicographically by decreasing $a_x$ and, for
equal $a_x$, by decreasing $a_y$ (owner decision 2): for $\ell = 2$ the order
is $xx, xy, xz, yy, yz, zz$. The position of $\mathbf a$ within its shell,
counted from 0, is

<a id="gbs-eq-003"></a>
**Equation `GBS-EQ-003`**

$$
\operatorname{pos}(\mathbf a) \equiv \frac{(\ell - a_x)(\ell - a_x + 1)}{2} + a_z .
$$

## Normalization

The double factorial of an odd number is

<a id="gbs-eq-004"></a>
**Equation `GBS-EQ-004`**

$$
(2k - 1)!! \equiv \prod_{i=1}^{k} (2i - 1) \quad (k \ge 1), \qquad (-1)!! \equiv 1 .
$$

The normalization constant of a primitive of angular momentum $\ell$ and
exponent $\xi$ is

<a id="gbs-eq-005"></a>
**Equation `GBS-EQ-005`**

$$
\mathcal N_{\ell}(\xi) \equiv \left(\frac{2\xi}{\pi}\right)^{3/4} \frac{(4\xi)^{\ell/2}}{\sqrt{(2\ell - 1)!!}} .
$$

It normalizes $G_{(\ell,0,0)}$ and every real-solid-harmonic primitive
$\mathsf S_{\ell m}(\mathbf r - \mathbf R) \exp(-\xi \lVert \mathbf r - \mathbf R \rVert^2)$
of the same exponent
([`GBS-EQ-117`](../../derivations/basis/gaussian-basis-functions.md#gbs-eq-117)).
The component $\mathbf a$ differs from $x^{\ell}$ in norm by the factor

<a id="gbs-eq-006"></a>
**Equation `GBS-EQ-006`**

$$
\mathcal C_{\mathbf a} \equiv \sqrt{\frac{(2\ell - 1)!!}{(2a_x - 1)!! (2a_y - 1)!! (2a_z - 1)!!}} .
$$

The normalization constant of a contracted function of a shell is

<a id="gbs-eq-007"></a>
**Equation `GBS-EQ-007`**

$$
\mathcal N^{\mathrm c} \equiv \left( \sum_{g=1}^{N_{\mathrm{prim}}} \sum_{g'=1}^{N_{\mathrm{prim}}} D_g D_{g'} \left( \frac{2\sqrt{\xi_g \xi_{g'}}}{\xi_g + \xi_{g'}} \right)^{\ell + 3/2} \right)^{-1/2} .
$$

The double sum is positive under [`GBS-AS-003`](#gbs-as-003). It is the same
for the Cartesian and the solid-harmonic components of the shell.

## Cartesian basis functions

The Cartesian basis function of component $\mathbf a$ of a shell centered on
nucleus $A$ is

<a id="gbs-eq-008"></a>
**Equation `GBS-EQ-008`**

$$
\phi_{\mathbf a}(\mathbf r) \equiv \mathcal N^{\mathrm c} \mathcal C_{\mathbf a} \sum_{g=1}^{N_{\mathrm{prim}}} D_g \mathcal N_{\ell}(\xi_g) G_{\mathbf a}(\mathbf r; \xi_g, \mathbf R_A) .
$$

Each Cartesian basis function is normalized by itself
([`GBS-EQ-018`](#gbs-eq-018)); components of one shell are not orthogonal in
general.

## Real solid harmonics

The real solid harmonics are those of
[Helgaker, Jørgensen, and Olsen (2000)](../../references/bibliography.md#helgaker-jorgensen-olsen-mest),
Eqs. (6.4.19)–(6.4.21), in their definition, normalization, and phase (owner
decision 2). As polynomials in $\mathbf r = (x, y, z)$, for $-\ell \le m \le \ell$,

<a id="gbs-eq-009"></a>
**Equation `GBS-EQ-009`**

$$
\mathsf S_{\ell m}(\mathbf r) \equiv \mathcal N^{\mathrm S}_{\ell m} \sum_{t=0}^{\lfloor (\ell - \lvert m \rvert)/2 \rfloor} \sum_{u=0}^{t} \sum_{k \in \mathcal K_m} \left(-\frac{1}{4}\right)^{t} \binom{\ell}{t} \binom{\ell - t}{\lvert m \rvert + t} \binom{t}{u} \binom{\lvert m \rvert}{k} (-1)^{\lfloor k/2 \rfloor} x^{2t - 2u + \lvert m \rvert - k} y^{2u + k} z^{\ell - 2t - \lvert m \rvert},
$$

where $t$, $u$, and $k$ are summation indices, and $\mathcal K_m$ is the set
of even integers $k$ with $0 \le k \le \lvert m \rvert$ when $m \ge 0$, and the
set of odd integers $k$ with $1 \le k \le \lvert m \rvert$ when $m < 0$. The
normalization constant is

<a id="gbs-eq-010"></a>
**Equation `GBS-EQ-010`**

$$
\mathcal N^{\mathrm S}_{\ell m} \equiv \frac{1}{2^{\lvert m \rvert} \ell!} \sqrt{\frac{2 (\ell + \lvert m \rvert)! (\ell - \lvert m \rvert)!}{2^{\delta_{m0}}}} .
$$

The functions are homogeneous of degree $\ell$, harmonic, mutually orthogonal
on the unit sphere, and normalized so that the angular integral of
$\mathsf S_{\ell m}^2$ is $4\pi/(2\ell + 1)$ times $r^{2\ell}$
([`GBS-EQ-115`](../../derivations/basis/gaussian-basis-functions.md#gbs-eq-115)).
For $\ell \le 1$: $\mathsf S_{00} = 1$, $\mathsf S_{11} = x$, $\mathsf S_{10} = z$,
$\mathsf S_{1,-1} = y$.

The real-solid-harmonic basis function of index $m$ of a shell centered on
nucleus $A$ is

<a id="gbs-eq-011"></a>
**Equation `GBS-EQ-011`**

$$
\phi_{\ell m}(\mathbf r) \equiv \mathcal N^{\mathrm c} \sum_{g=1}^{N_{\mathrm{prim}}} D_g \mathcal N_{\ell}(\xi_g) \mathsf S_{\ell m}(\mathbf r - \mathbf R_A) \exp\left(-\xi_g \lVert \mathbf r - \mathbf R_A \rVert^2\right) .
$$

The $2\ell + 1$ components of a shell are ordered by decreasing $m$, from
$m = \ell$ to $m = -\ell$, the order of the rows of Table 6.3 of
Helgaker, Jørgensen, and Olsen (2000) (owner decision 2, with the order
confirmed by the owner on 2026-12-09; see the
[notes](../../notes/integrals/m2-integrals-notes.md#open-questions)).
The position of $m$ within its shell, counted from 0, is

<a id="gbs-eq-012"></a>
**Equation `GBS-EQ-012`**

$$
\operatorname{pos}(m) \equiv \ell - m .
$$

For $\ell = 1$ the solid-harmonic order is therefore $x, z, y$, which differs
from the Cartesian order $x, y, z$ of [`GBS-EQ-003`](#gbs-eq-003).

## From Cartesian to solid-harmonic functions

The monomial coefficients of a real solid harmonic are defined by

<a id="gbs-eq-013"></a>
**Equation `GBS-EQ-013`**

$$
\mathsf S_{\ell m}(\mathbf r) = \sum_{\mathbf a \in \mathcal A_{\ell}} \mathsf S^{\ell m}_{\mathbf a} x^{a_x} y^{a_y} z^{a_z} ;
$$

they are obtained by collecting the terms of [`GBS-EQ-009`](#gbs-eq-009) with
equal powers. Each is a rational number times $\mathcal N^{\mathrm S}_{\ell m}$.
For a shell, the solid-harmonic functions are linear combinations of the
Cartesian functions of the same shell:

<a id="gbs-eq-014"></a>
**Equation `GBS-EQ-014`**

$$
\phi_{\ell m}(\mathbf r) = \sum_{\mathbf a \in \mathcal A_{\ell}} \mathsf U^{(\ell)}_{\mathbf a m} \phi_{\mathbf a}(\mathbf r),
$$

with the matrix, of $(\ell + 1)(\ell + 2)/2$ rows in the order of
[`GBS-EQ-003`](#gbs-eq-003) and $2\ell + 1$ columns in the order of
[`GBS-EQ-012`](#gbs-eq-012),

<a id="gbs-eq-015"></a>
**Equation `GBS-EQ-015`**

$$
\mathsf U^{(\ell)}_{\mathbf a m} \equiv \frac{\mathsf S^{\ell m}_{\mathbf a}}{\mathcal C_{\mathbf a}} .
$$

The matrix depends on $\ell$ only, not on exponents or coefficients. Let
$O^{\mathrm{cart}}$ be the block of a one-electron operator between the
Cartesian functions of two shells of angular momenta $\ell_1$ and $\ell_2$.
The block between their solid-harmonic functions is

<a id="gbs-eq-016"></a>
**Equation `GBS-EQ-016`**

$$
O^{\mathrm{sph}}_{m_1 m_2} = \sum_{\mathbf a \in \mathcal A_{\ell_1}} \sum_{\mathbf b \in \mathcal A_{\ell_2}} \mathsf U^{(\ell_1)}_{\mathbf a m_1} \mathsf U^{(\ell_2)}_{\mathbf b m_2} O^{\mathrm{cart}}_{\mathbf a \mathbf b},
$$

and the block of electron-repulsion integrals over four shells is

<a id="gbs-eq-017"></a>
**Equation `GBS-EQ-017`**

$$
(m_1 m_2 | m_3 m_4)^{\mathrm{sph}} = \sum_{\mathbf a \in \mathcal A_{\ell_1}} \sum_{\mathbf b \in \mathcal A_{\ell_2}} \sum_{\mathbf c \in \mathcal A_{\ell_3}} \sum_{\mathbf d \in \mathcal A_{\ell_4}} \mathsf U^{(\ell_1)}_{\mathbf a m_1} \mathsf U^{(\ell_2)}_{\mathbf b m_2} \mathsf U^{(\ell_3)}_{\mathbf c m_3} \mathsf U^{(\ell_4)}_{\mathbf d m_4} (\mathbf a \mathbf b | \mathbf c \mathbf d)^{\mathrm{cart}} .
$$

With these definitions every basis function, Cartesian or solid-harmonic, has
unit norm:

<a id="gbs-eq-018"></a>
**Equation `GBS-EQ-018`**

$$
\int \phi_{\mu}(\mathbf r)^2 \mathrm{d}\mathbf r = 1 .
$$

## Integrals over basis functions

By [`GBS-EQ-008`](#gbs-eq-008), the Cartesian function $\mu$ with component
$\mathbf a_{\mu}$ on center $\mathbf R_{\mu}$ is a fixed linear combination of the
$N_{\mathrm{prim},\mu}$ primitives of its shell:

<a id="gbs-eq-019"></a>
**Equation `GBS-EQ-019`**

$$
\phi_{\mu}(\mathbf r) = \sum_{g=1}^{N_{\mathrm{prim},\mu}} \bar D_{\mu g} G_{\mathbf a_{\mu}}(\mathbf r; \xi_{\mu g}, \mathbf R_{\mu}), \qquad \bar D_{\mu g} \equiv \mathcal N^{\mathrm c}_{\mu} \mathcal C_{\mathbf a_{\mu}} D_{\mu g} \mathcal N_{\ell_{\mu}}(\xi_{\mu g}) .
$$

For a one-electron operator $\hat O$ (the identity, the kinetic-energy
operator, or the nuclear attraction) the integral over Cartesian basis
functions is therefore

<a id="gbs-eq-020"></a>
**Equation `GBS-EQ-020`**

$$
\langle \phi_{\mu} | \hat O | \phi_{\nu} \rangle = \sum_{g_1=1}^{N_{\mathrm{prim},\mu}} \sum_{g_2=1}^{N_{\mathrm{prim},\nu}} \bar D_{\mu g_1} \bar D_{\nu g_2} [\mathbf a_{\mu} | \hat O | \mathbf a_{\nu}]_{g_1 g_2},
$$

where $[\mathbf a_{\mu} | \hat O | \mathbf a_{\nu}]_{g_1 g_2}$ is the integral over
the primitives $g_1$ of $\mu$ and $g_2$ of $\nu$ defined in
[`molecular-integrals.md`](../integrals/molecular-integrals.md). Likewise, for
the electron-repulsion integral of [`NOT-EQ-007`](../notation.md#not-eq-007),

<a id="gbs-eq-021"></a>
**Equation `GBS-EQ-021`**

$$
(\mu\nu|\lambda\kappa) = \sum_{g_1=1}^{N_{\mathrm{prim},\mu}} \sum_{g_2=1}^{N_{\mathrm{prim},\nu}} \sum_{g_3=1}^{N_{\mathrm{prim},\lambda}} \sum_{g_4=1}^{N_{\mathrm{prim},\kappa}} \bar D_{\mu g_1} \bar D_{\nu g_2} \bar D_{\lambda g_3} \bar D_{\kappa g_4} [\mathbf a_{\mu} \mathbf a_{\nu} | \mathbf a_{\lambda} \mathbf a_{\kappa}]_{g_1 g_2 g_3 g_4} .
$$

Integrals over solid-harmonic functions follow from
[`GBS-EQ-016`](#gbs-eq-016) and [`GBS-EQ-017`](#gbs-eq-017).

## The basis of a molecule

<a id="gbs-def-002"></a>
**Definition `GBS-DEF-002` (order of the basis functions).** The basis
functions of a molecule are ordered as follows, and the order is never
changed:

1. by nucleus, in the order of the input
   ([`molecular-system.md`](../system/molecular-system.md));
2. within a nucleus, by shell, in the order in which the basis-set data lists
   its entries for the element; within an entry, angular momenta in the order
   the entry lists them, and for each angular momentum the contracted
   functions in the order of the columns of its coefficients;
3. within a shell, by component, in the order of [`GBS-EQ-003`](#gbs-eq-003)
   for Cartesian functions and of [`GBS-EQ-012`](#gbs-eq-012) for
   solid-harmonic functions.

The index $\mu$ of a basis function is its position in this order, from 1 in
formulas and from 0 in implementation and output. The Cartesian and the
solid-harmonic basis of a molecule have the same shells in the same order and
differ only in the components; their sizes are
$K^{\mathrm{cart}} = \sum_{\text{shells}} (\ell + 1)(\ell + 2)/2$ and
$K^{\mathrm{sph}} = \sum_{\text{shells}} (2\ell + 1)$.

## Scope

The formulation holds for every $\ell \ge 0$ (owner decision 1). Which values of
$\ell$ the implementation accepts, and the verification up to $\ell = 6$, are
stated in [`basis.md`](../../design/basis.md) and
[`basis.md`](../../verification/basis.md).
