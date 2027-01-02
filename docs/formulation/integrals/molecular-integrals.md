# Molecular integrals over Gaussian functions

**Status: normative** for milestone M2. This document defines the overlap,
kinetic-energy, nuclear-attraction, and electron-repulsion integrals over
primitive Cartesian Gaussians and the McMurchie–Davidson expressions by which
MahoQC evaluates them (owner decision 5 of 2026-12-08). Integrals over basis
functions follow from them by
[`GBS-EQ-020`](../basis/gaussian-basis.md#gbs-eq-020),
[`GBS-EQ-021`](../basis/gaussian-basis.md#gbs-eq-021),
[`GBS-EQ-016`](../basis/gaussian-basis.md#gbs-eq-016), and
[`GBS-EQ-017`](../basis/gaussian-basis.md#gbs-eq-017). The Boys function is
defined in [`boys-function.md`](boys-function.md). Notation follows
[`notation.md`](../notation.md#gaussian-basis-functions-and-integrals); all
quantities are in Hartree atomic units.

The derivations are
[`hermite-gaussians.md`](../../derivations/integrals/hermite-gaussians.md),
[`one-electron-integrals.md`](../../derivations/integrals/one-electron-integrals.md),
and [`electron-repulsion.md`](../../derivations/integrals/electron-repulsion.md).
Software design is in [`integrals.md`](../../design/integrals.md) and
verification in [`integrals.md`](../../verification/integrals.md).

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`GPT-EQ-001`](#gpt-eq-001) | Total exponent of a pair | [`GPT-EQ-001`](#gpt-eq-001) |
| [`GPT-EQ-002`](#gpt-eq-002) | Product center of a pair | [`GPT-EQ-002`](#gpt-eq-002) |
| [`GPT-EQ-003`](#gpt-eq-003) | Reduced exponent of a pair | [`GPT-EQ-003`](#gpt-eq-003) |
| [`GPT-EQ-004`](#gpt-eq-004) | Gaussian product rule | [`GPT-EQ-004`](#gpt-eq-004) |
| [`GPT-EQ-005`](#gpt-eq-005) | Factorization of the product prefactor | [`GPT-EQ-005`](#gpt-eq-005) |
| [`HER-EQ-001`](#her-eq-001) | One-dimensional Hermite Gaussian | [`HER-EQ-001`](#her-eq-001) |
| [`HER-EQ-002`](#her-eq-002) | Three-dimensional Hermite Gaussian | [`HER-EQ-002`](#her-eq-002) |
| [`HER-EQ-003`](#her-eq-003) | Hermite expansion of a one-dimensional Gaussian product | [`HER-EQ-003`](#her-eq-003) |
| [`HER-EQ-004`](#her-eq-004) | Starting coefficient | [`HER-EQ-004`](#her-eq-004) |
| [`HER-EQ-005`](#her-eq-005) | Recurrence in the power of the first Gaussian | [`HER-EQ-005`](#her-eq-005) |
| [`HER-EQ-006`](#her-eq-006) | Recurrence in the power of the second Gaussian | [`HER-EQ-006`](#her-eq-006) |
| [`HER-EQ-007`](#her-eq-007) | Range of nonzero coefficients | [`HER-EQ-007`](#her-eq-007) |
| [`HER-EQ-008`](#her-eq-008) | Three-dimensional expansion coefficient | [`HER-EQ-008`](#her-eq-008) |
| [`HER-EQ-009`](#her-eq-009) | Integral of a Hermite Gaussian | [`HER-EQ-009`](#her-eq-009) |
| [`HER-EQ-010`](#her-eq-010) | Hermite Coulomb integrals of zero Hermite indices | [`HER-EQ-010`](#her-eq-010) |
| [`HER-EQ-011`](#her-eq-011) | Recurrence in $t$ | [`HER-EQ-011`](#her-eq-011) |
| [`HER-EQ-012`](#her-eq-012) | Recurrence in $u$ | [`HER-EQ-012`](#her-eq-012) |
| [`HER-EQ-013`](#her-eq-013) | Recurrence in $v$ | [`HER-EQ-013`](#her-eq-013) |
| [`OVL-EQ-001`](#ovl-eq-001) | Overlap matrix | [`OVL-EQ-001`](#ovl-eq-001) |
| [`OVL-EQ-002`](#ovl-eq-002) | One-dimensional primitive overlap | [`OVL-EQ-002`](#ovl-eq-002) |
| [`OVL-EQ-003`](#ovl-eq-003) | Primitive overlap | [`OVL-EQ-003`](#ovl-eq-003) |
| [`KIN-EQ-001`](#kin-eq-001) | Kinetic-energy matrix | [`KIN-EQ-001`](#kin-eq-001) |
| [`KIN-EQ-002`](#kin-eq-002) | One-dimensional second-derivative integral | [`KIN-EQ-002`](#kin-eq-002) |
| [`KIN-EQ-003`](#kin-eq-003) | Primitive kinetic-energy integral | [`KIN-EQ-003`](#kin-eq-003) |
| [`NAI-EQ-001`](#nai-eq-001) | Nuclear-attraction matrix | [`NAI-EQ-001`](#nai-eq-001) |
| [`NAI-EQ-002`](#nai-eq-002) | Primitive nuclear-attraction integral | [`NAI-EQ-002`](#nai-eq-002) |
| [`ERI-EQ-001`](#eri-eq-001) | Electron-repulsion integral over real functions | [`ERI-EQ-001`](#eri-eq-001) |
| [`ERI-EQ-002`](#eri-eq-002) | Total exponent and center of the ket pair | [`ERI-EQ-002`](#eri-eq-002) |
| [`ERI-EQ-003`](#eri-eq-003) | Reduced exponent of two pairs | [`ERI-EQ-003`](#eri-eq-003) |
| [`ERI-EQ-004`](#eri-eq-004) | Primitive electron-repulsion integral | [`ERI-EQ-004`](#eri-eq-004) |
| [`ERI-EQ-005`](#eri-eq-005) | Permutational symmetry | [`ERI-EQ-005`](#eri-eq-005) |
| [`ERI-EQ-006`](#eri-eq-006) | Contracted integral from data of the two pairs of shells | [`ERI-EQ-006`](#eri-eq-006) |
| [`ERI-EQ-007`](#eri-eq-007) | One range test for all products of two tables | [`ERI-EQ-007`](#eri-eq-007) |

<a id="assumptions"></a>
## Assumptions

- <a id="int-as-001"></a>**`INT-AS-001` (functions).** The integrals are over
  the real Gaussian functions of
  [`gaussian-basis.md`](../basis/gaussian-basis.md), under its assumptions
  [`GBS-AS-001`](../basis/gaussian-basis.md#gbs-as-001) to
  [`GBS-AS-005`](../basis/gaussian-basis.md#gbs-as-005). Every exponent is
  positive, so every integral below converges.
- <a id="int-as-002"></a>**`INT-AS-002` (Hamiltonian).** The kinetic-energy
  operator is $-\tfrac{1}{2}\nabla^2$, and the nuclei are the point charges of
  [`GEO-AS-001`](../system/molecular-system.md#geo-as-001); the Coulomb
  interaction is $1/r$ in atomic units
  ([`GEO-AS-002`](../system/molecular-system.md#geo-as-002)). This is the
  clamped-nuclei, nonrelativistic electronic Hamiltonian of
  [Loos (2026)](../../references/bibliography.md#loos-2026), Section 1.1.1.
- <a id="int-as-003"></a>**`INT-AS-003` (no screening).** Every integral is
  evaluated; none is neglected because it is small (owner decision 8).

The prefix `INT` names what the integral topics share
([`equation-id-prefixes.md`](../../provenance/equation-id-prefixes.md)).

## The Gaussian product

Let $G_a = G_{\mathbf a}(\mathbf r; \xi_a, \mathbf R_a)$ and
$G_b = G_{\mathbf b}(\mathbf r; \xi_b, \mathbf R_b)$ be primitives of
[`GBS-EQ-001`](../basis/gaussian-basis.md#gbs-eq-001). Their pair quantities
are

<a id="gpt-eq-001"></a>
**Equation `GPT-EQ-001`**

$$
\zeta \equiv \xi_a + \xi_b,
$$

<a id="gpt-eq-002"></a>
**Equation `GPT-EQ-002`**

$$
\mathbf P \equiv \frac{\xi_a \mathbf R_a + \xi_b \mathbf R_b}{\zeta},
$$

<a id="gpt-eq-003"></a>
**Equation `GPT-EQ-003`**

$$
\xi_{ab} \equiv \frac{\xi_a \xi_b}{\zeta} .
$$

The product of the two exponential factors is a single Gaussian centered at
$\mathbf P$:

<a id="gpt-eq-004"></a>
**Equation `GPT-EQ-004`**

$$
\exp\left(-\xi_a \lVert \mathbf r - \mathbf R_a \rVert^2\right) \exp\left(-\xi_b \lVert \mathbf r - \mathbf R_b \rVert^2\right) = \Xi_{ab} \exp\left(-\zeta \lVert \mathbf r - \mathbf P \rVert^2\right),
$$

with the prefactor, a product of one factor per Cartesian direction,

<a id="gpt-eq-005"></a>
**Equation `GPT-EQ-005`**

$$
\Xi_{ab} \equiv \exp\left(-\xi_{ab} \lVert \mathbf R_a - \mathbf R_b \rVert^2\right) = \Xi^{x}_{ab} \Xi^{y}_{ab} \Xi^{z}_{ab}, \qquad \Xi^{x}_{ab} \equiv \exp\left(-\xi_{ab} X_{ab}^2\right) .
$$

Here $X_{ab} = R_{a,x} - R_{b,x}$, $X_{Pa} = P_x - R_{a,x}$, and
$X_{Pb} = P_x - R_{b,x}$, and likewise $Y$ and $Z$ for the other directions.

## Hermite Gaussians and the Hermite expansion

The Hermite Gaussians of exponent $\varpi > 0$ and center $\mathbf P$ are, for
integers $t, u, v \ge 0$,

<a id="her-eq-001"></a>
**Equation `HER-EQ-001`**

$$
\Lambda_{t}(x; \varpi, P_x) \equiv \left(\frac{\partial}{\partial P_x}\right)^{t} \exp\left(-\varpi (x - P_x)^2\right),
$$

<a id="her-eq-002"></a>
**Equation `HER-EQ-002`**

$$
\Lambda_{tuv}(\mathbf r; \varpi, \mathbf P) \equiv \Lambda_{t}(x; \varpi, P_x) \Lambda_{u}(y; \varpi, P_y) \Lambda_{v}(z; \varpi, P_z) .
$$

The product of the $x$ factors of $G_a$ and $G_b$ is a finite sum of Hermite
Gaussians of exponent $\zeta$ centered at $P_x$:

<a id="her-eq-003"></a>
**Equation `HER-EQ-003`**

$$
(x - R_{a,x})^{a_x} \exp\left(-\xi_a (x - R_{a,x})^2\right) (x - R_{b,x})^{b_x} \exp\left(-\xi_b (x - R_{b,x})^2\right) = \sum_{t=0}^{a_x + b_x} E^{a_x b_x}_{t} \Lambda_{t}(x; \zeta, P_x) .
$$

The coefficients are determined by the starting value

<a id="her-eq-004"></a>
**Equation `HER-EQ-004`**

$$
E^{00}_{0} = \Xi^{x}_{ab},
$$

and, for $a_x, b_x \ge 0$ and $t \ge 0$, the recurrences

<a id="her-eq-005"></a>
**Equation `HER-EQ-005`**

$$
E^{a_x + 1, b_x}_{t} = \frac{1}{2\zeta} E^{a_x b_x}_{t-1} + X_{Pa} E^{a_x b_x}_{t} + (t + 1) E^{a_x b_x}_{t+1},
$$

<a id="her-eq-006"></a>
**Equation `HER-EQ-006`**

$$
E^{a_x, b_x + 1}_{t} = \frac{1}{2\zeta} E^{a_x b_x}_{t-1} + X_{Pb} E^{a_x b_x}_{t} + (t + 1) E^{a_x b_x}_{t+1},
$$

with

<a id="her-eq-007"></a>
**Equation `HER-EQ-007`**

$$
E^{a_x b_x}_{t} = 0 \quad \text{for } t < 0 \text{ or } t > a_x + b_x .
$$

The recurrences define every coefficient uniquely: any sequence of applications
of [`HER-EQ-005`](#her-eq-005) and [`HER-EQ-006`](#her-eq-006) from
[`HER-EQ-004`](#her-eq-004) gives the same values
([`HER-EQ-110`](../../derivations/integrals/hermite-gaussians.md#her-eq-110)).
The coefficients of the $y$ and $z$ directions are defined in the same way with
$b_y$, $Y_{Pa}$, $\Xi^{y}_{ab}$, and so on. The three-dimensional coefficient is

<a id="her-eq-008"></a>
**Equation `HER-EQ-008`**

$$
E^{\mathbf a \mathbf b}_{tuv} \equiv E^{a_x b_x}_{t} E^{a_y b_y}_{u} E^{a_z b_z}_{v},
$$

so that $G_a G_b = \sum_{t,u,v} E^{\mathbf a \mathbf b}_{tuv} \Lambda_{tuv}(\mathbf r; \zeta, \mathbf P)$.
The integral of a Hermite Gaussian over the real line is

<a id="her-eq-009"></a>
**Equation `HER-EQ-009`**

$$
\int_{-\infty}^{\infty} \Lambda_{t}(x; \varpi, P_x) \mathrm{d}x = \delta_{t0} \sqrt{\frac{\pi}{\varpi}} .
$$

## Hermite Coulomb integrals

For an exponent $\varpi > 0$, a vector $\mathbf X = (X, Y, Z)$, and integers
$n, t, u, v \ge 0$, the Hermite Coulomb integrals are defined by

<a id="her-eq-010"></a>
**Equation `HER-EQ-010`**

$$
\mathcal R^{(n)}_{000}(\varpi, \mathbf X) \equiv (-2\varpi)^{n} F_n\left(\varpi \lVert \mathbf X \rVert^2\right),
$$

with $F_n$ the Boys function of
[`BOY-EQ-001`](boys-function.md#boy-eq-001), and, for higher Hermite indices,
by the recurrences

<a id="her-eq-011"></a>
**Equation `HER-EQ-011`**

$$
\mathcal R^{(n)}_{t+1,u,v} = t \mathcal R^{(n+1)}_{t-1,u,v} + X \mathcal R^{(n+1)}_{tuv},
$$

<a id="her-eq-012"></a>
**Equation `HER-EQ-012`**

$$
\mathcal R^{(n)}_{t,u+1,v} = u \mathcal R^{(n+1)}_{t,u-1,v} + Y \mathcal R^{(n+1)}_{tuv},
$$

<a id="her-eq-013"></a>
**Equation `HER-EQ-013`**

$$
\mathcal R^{(n)}_{t,u,v+1} = v \mathcal R^{(n+1)}_{t,u,v-1} + Z \mathcal R^{(n+1)}_{tuv},
$$

where a term with a negative Hermite index is zero and every quantity has the
arguments $(\varpi, \mathbf X)$. The value does not depend on the order in
which the three recurrences are applied: $\mathcal R^{(n)}_{tuv}$ is the
derivative $\partial^{t+u+v} / \partial X^{t} \partial Y^{u} \partial Z^{v}$ of
$\mathcal R^{(n)}_{000}$
([`HER-EQ-154`](../../derivations/integrals/one-electron-integrals.md#her-eq-154)).
$\mathcal R^{(n)}_{tuv}$ with $t + u + v \le L$ requires $F_n$ for orders up to
$n + L$. Only $\mathcal R^{(0)}_{tuv}$ enters the integrals; the orders
$n > 0$ are intermediate.

## Overlap integrals

The overlap matrix, $S_{\mu\nu}$ of [`notation.md`](../notation.md), is

<a id="ovl-eq-001"></a>
**Equation `OVL-EQ-001`**

$$
S_{\mu\nu} \equiv \int \phi_{\mu}(\mathbf r) \phi_{\nu}(\mathbf r) \mathrm{d}\mathbf r .
$$

For primitives, the one-dimensional overlap is

<a id="ovl-eq-002"></a>
**Equation `OVL-EQ-002`**

$$
s^{x}_{a_x b_x} \equiv \int_{-\infty}^{\infty} (x - R_{a,x})^{a_x} (x - R_{b,x})^{b_x} \exp\left(-\xi_a (x - R_{a,x})^2 - \xi_b (x - R_{b,x})^2\right) \mathrm{d}x = E^{a_x b_x}_{0} \sqrt{\frac{\pi}{\zeta}},
$$

and the primitive overlap is

<a id="ovl-eq-003"></a>
**Equation `OVL-EQ-003`**

$$
[\mathbf a | \mathbf b] \equiv \int G_a G_b \mathrm{d}\mathbf r = s^{x}_{a_x b_x} s^{y}_{a_y b_y} s^{z}_{a_z b_z} = E^{\mathbf a \mathbf b}_{000} \left(\frac{\pi}{\zeta}\right)^{3/2} .
$$

## Kinetic-energy integrals

The kinetic-energy matrix is

<a id="kin-eq-001"></a>
**Equation `KIN-EQ-001`**

$$
T_{\mu\nu} \equiv \int \phi_{\mu}(\mathbf r) \left(-\frac{1}{2}\nabla^2\right) \phi_{\nu}(\mathbf r) \mathrm{d}\mathbf r .
$$

For primitives, the one-dimensional integral of the second derivative of the
second Gaussian is

<a id="kin-eq-002"></a>
**Equation `KIN-EQ-002`**

$$
d^{x}_{a_x b_x} \equiv \int_{-\infty}^{\infty} G^{x}_{a} \frac{\partial^2 G^{x}_{b}}{\partial x^2} \mathrm{d}x = b_x (b_x - 1) s^{x}_{a_x, b_x - 2} - 2\xi_b (2b_x + 1) s^{x}_{a_x b_x} + 4\xi_b^2 s^{x}_{a_x, b_x + 2},
$$

where $G^{x}_{a}$ and $G^{x}_{b}$ are the $x$ factors of $G_a$ and $G_b$, and a
term whose power is negative is zero (its factor $b_x(b_x - 1)$ vanishes). The
primitive kinetic-energy integral is

<a id="kin-eq-003"></a>
**Equation `KIN-EQ-003`**

$$
[\mathbf a | \hat T | \mathbf b] \equiv \int G_a \left(-\frac{1}{2}\nabla^2\right) G_b \mathrm{d}\mathbf r = -\frac{1}{2}\left( d^{x}_{a_x b_x} s^{y}_{a_y b_y} s^{z}_{a_z b_z} + s^{x}_{a_x b_x} d^{y}_{a_y b_y} s^{z}_{a_z b_z} + s^{x}_{a_x b_x} s^{y}_{a_y b_y} d^{z}_{a_z b_z} \right) .
$$

The coefficients $E^{a_x, b_x + 2}_{0}$ it needs come from the same
recurrences, applied two steps further in $b_x$.

## Nuclear-attraction integrals

The nuclear-attraction matrix, for the point nuclei of the molecular system, is

<a id="nai-eq-001"></a>
**Equation `NAI-EQ-001`**

$$
V_{\mu\nu} \equiv -\sum_{C=1}^{N_{\mathrm{nuc}}} Z_C \int \frac{\phi_{\mu}(\mathbf r) \phi_{\nu}(\mathbf r)}{\lVert \mathbf r - \mathbf R_C \rVert} \mathrm{d}\mathbf r .
$$

For primitives, with $\mathbf X_{PC} = \mathbf P - \mathbf R_C$,

<a id="nai-eq-002"></a>
**Equation `NAI-EQ-002`**

$$
[\mathbf a | \hat V | \mathbf b] \equiv -\sum_{C=1}^{N_{\mathrm{nuc}}} Z_C \int \frac{G_a G_b}{\lVert \mathbf r - \mathbf R_C \rVert} \mathrm{d}\mathbf r = -\frac{2\pi}{\zeta} \sum_{C=1}^{N_{\mathrm{nuc}}} Z_C \sum_{t=0}^{a_x + b_x} \sum_{u=0}^{a_y + b_y} \sum_{v=0}^{a_z + b_z} E^{\mathbf a \mathbf b}_{tuv} \mathcal R^{(0)}_{tuv}(\zeta, \mathbf X_{PC}) .
$$

The integral is defined also when $\mathbf R_C$ coincides with $\mathbf P$ or
with a center of the Gaussians: then $\mathbf X_{PC}$ or a component of it is
zero, and the expressions remain finite. The core Hamiltonian
$h_{\mu\nu} = T_{\mu\nu} + V_{\mu\nu}$ is formed by the methods that use it and
is not an integral of this milestone.

## Electron-repulsion integrals

The electron-repulsion integral over real basis functions is the chemists'
integral of [`NOT-EQ-007`](../notation.md#not-eq-007), in which complex
conjugation has no effect:

<a id="eri-eq-001"></a>
**Equation `ERI-EQ-001`**

$$
(\mu\nu|\lambda\kappa) = \iint \frac{\phi_{\mu}(\mathbf r_1) \phi_{\nu}(\mathbf r_1) \phi_{\lambda}(\mathbf r_2) \phi_{\kappa}(\mathbf r_2)}{\lVert \mathbf r_1 - \mathbf r_2 \rVert} \mathrm{d}\mathbf r_1 \mathrm{d}\mathbf r_2 .
$$

For primitives $G_a$, $G_b$ of electron 1 and $G_c$, $G_d$ of electron 2, the
bra pair has $\zeta$ and $\mathbf P$, and the ket pair

<a id="eri-eq-002"></a>
**Equation `ERI-EQ-002`**

$$
\eta \equiv \xi_c + \xi_d, \qquad \mathbf Q \equiv \frac{\xi_c \mathbf R_c + \xi_d \mathbf R_d}{\eta},
$$

with its own coefficients $E^{\mathbf c \mathbf d}_{t'u'v'}$ of exponent $\eta$
and center $\mathbf Q$. The reduced exponent of the two pairs is

<a id="eri-eq-003"></a>
**Equation `ERI-EQ-003`**

$$
\vartheta \equiv \frac{\zeta \eta}{\zeta + \eta},
$$

and, with $\mathbf X_{PQ} = \mathbf P - \mathbf Q$, the primitive
electron-repulsion integral is

<a id="eri-eq-004"></a>
**Equation `ERI-EQ-004`**

$$
[\mathbf a \mathbf b | \mathbf c \mathbf d] = \frac{2\pi^{5/2}}{\zeta \eta \sqrt{\zeta + \eta}} \sum_{t,u,v} E^{\mathbf a \mathbf b}_{tuv} \sum_{t',u',v'} (-1)^{t' + u' + v'} E^{\mathbf c \mathbf d}_{t'u'v'} \mathcal R^{(0)}_{t+t', u+u', v+v'}(\vartheta, \mathbf X_{PQ}),
$$

where $t$, $u$, $v$ run to $a_x + b_x$, $a_y + b_y$, $a_z + b_z$, and $t'$,
$u'$, $v'$ to $c_x + d_x$, $c_y + d_y$, $c_z + d_z$. The Boys function is
needed for orders up to $\ell_a + \ell_b + \ell_c + \ell_d$, the sum of the
angular momenta of the four Gaussians.

Over real functions the integral has the permutational symmetry

<a id="eri-eq-005"></a>
**Equation `ERI-EQ-005`**

$$
(\mu\nu|\lambda\kappa) = (\nu\mu|\lambda\kappa) = (\mu\nu|\kappa\lambda) = (\lambda\kappa|\mu\nu),
$$

together with the four further permutations that these generate, eight in
all; it holds for primitive, Cartesian, and
solid-harmonic integrals alike. In M2 the full tensor is computed and stored
(owner decision 7); the symmetry is a property used in verification and in the
design of the evaluation order, not a storage format.

<a id="pair-data"></a>
## Pair data and the range test

M23, part 2, proposed on 2027-01-02, [reviewed and judged](../../verification/larger-bases.md#review-documents)
by AI agents; acceptance by the owner open. It changes no
integral and no bit of one: it says which numbers depend on one pair of shells
only, and when the [range checks](../../design/integrals.md#range-of-the-scalar-type)
of many products may be replaced by one. Every integral is still evaluated
([`INT-AS-003`](#int-as-003)). See the
[derivation](../../derivations/integrals/electron-repulsion.md#pair-data-derivation).

Let $\mathsf b=(g_1,g_2)$ run over the pairs of primitives of the shells of $\mu$ and
$\nu$, with $\zeta_{\mathsf b}$ and $\mathbf P_{\mathsf b}$, and $\mathsf k=(g_3,g_4)$
over those of $\lambda$ and $\kappa$, with $\eta_{\mathsf k}$ and $\mathbf Q_{\mathsf k}$.
With $\bar D$ of [`GBS-EQ-019`](../basis/gaussian-basis.md#gbs-eq-019), for Cartesian functions,

<a id="eri-eq-006"></a>
**Equation `ERI-EQ-006`**

$$
\begin{aligned}
(\mu\nu|\lambda\kappa)&=\sum_{\mathsf b}\sum_{\mathsf k}\frac{2\pi^{5/2}}{\zeta_{\mathsf b}\eta_{\mathsf k}\sqrt{\zeta_{\mathsf b}+\eta_{\mathsf k}}}\sum_{tuv}\mathfrak E^{\mathsf b}_{\mu\nu,tuv}\sum_{t'u'v'}(-1)^{t'+u'+v'}\mathfrak E^{\mathsf k}_{\lambda\kappa,t'u'v'}\mathcal R^{(0)}_{t+t',u+u',v+v'}(\vartheta_{\mathsf b\mathsf k},\mathbf P_{\mathsf b}-\mathbf Q_{\mathsf k}),\\
\mathfrak E^{\mathsf b}_{\mu\nu,tuv}&=\bar D_{\mu g_1}\bar D_{\nu g_2}E^{\mathbf a_{\mu}\mathbf a_{\nu}}_{tuv}(\mathsf b),\qquad
\vartheta_{\mathsf b\mathsf k}=\frac{\zeta_{\mathsf b}\eta_{\mathsf k}}{\zeta_{\mathsf b}+\eta_{\mathsf k}} .
\end{aligned}
$$

So exponents, centers, prefactors, coefficients and contraction factors belong to
one pair of shells and can be formed once and kept. A program keeps the factors of
$\mathfrak E$ apart and multiplies them in the order of its
[design](../../design/integrals.md#evaluation-order); then a kept number has the bits
of a number formed again, because it comes from the same operations on the same input.

For a finite table $A$ of computed numbers let $\mathsf m(A)$ be the smallest
magnitude of its elements that are not zero, and $+\infty$ if there is none. With
$t_{\min}$ of the design, for every scalar type,

<a id="eri-eq-007"></a>
**Equation `ERI-EQ-007`**

$$
\mathrm{fl}\bigl(\mathsf m(A)\mathsf m(B)\bigr)\ge t_{\min}\quad\Longrightarrow\quad|\mathrm{fl}(ab)|\ge t_{\min}\ \text{for all }a\in A,\ b\in B\text{ with }ab\ne0 .
$$

If the left side holds, every term of every sum of products $ab$ has an exactly zero
factor or is admissible, and the rule of the design holds for all these sums,
whatever their values are. In the recurrences
[`HER-EQ-011`](#her-eq-011) to [`HER-EQ-013`](#her-eq-013) the products with an integer
factor $\ge1$ are covered as well if $\min(1,\mathsf m(\mathbf X))$ stands for the table
of the coordinates. Finiteness, the Boys values, the powers of $-2\varpi$, the pair
quantities and the limit of the cofactors are tested as before.

The condition is sufficient and not necessary. **If it fails, nothing is refused:**
the evaluation with a test of each single quantity decides for this quartet, with its
result, its refusal and its message. So the two ways differ in time only.

## Scope

The formulation holds for every angular momentum (owner decision 1). No
integral is screened (owner decision 8). Gradients, multipole integrals, and
integrals over non-Coulomb operators are not part of M2.
