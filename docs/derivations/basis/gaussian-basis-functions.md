# Derivation: Gaussian basis functions, normalization, and real solid harmonics

Status: derivation for milestone M2. The normative results are in
[`gaussian-basis.md`](../../formulation/basis/gaussian-basis.md). Notation
follows [`notation.md`](../../formulation/notation.md#gaussian-basis-functions-and-integrals).

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`GBS-EQ-101`](#gbs-eq-101) | One-dimensional Gaussian moments | [`GBS-EQ-101`](#gbs-eq-101) |
| [`GBS-EQ-102`](#gbs-eq-102) | Overlap of two same-center primitives with equal powers | [`GBS-EQ-102`](#gbs-eq-102) |
| [`GBS-EQ-103`](#gbs-eq-103) | Squared norm of a primitive | [`GBS-EQ-103`](#gbs-eq-103) |
| [`GBS-EQ-104`](#gbs-eq-104) | Normalization constant of $x^{\ell}$ primitives | [`GBS-EQ-005`](../../formulation/basis/gaussian-basis.md#gbs-eq-005) |
| [`GBS-EQ-105`](#gbs-eq-105) | Squared norm of a component relative to $x^{\ell}$ | [`GBS-EQ-006`](../../formulation/basis/gaussian-basis.md#gbs-eq-006) |
| [`GBS-EQ-106`](#gbs-eq-106) | Overlap of two normalized primitives of one component | [`GBS-EQ-106`](#gbs-eq-106) |
| [`GBS-EQ-107`](#gbs-eq-107) | Squared norm of a contracted Cartesian function | [`GBS-EQ-107`](#gbs-eq-107) |
| [`GBS-EQ-108`](#gbs-eq-108) | Complex solid harmonics as polynomials (source form) | [`GBS-EQ-108`](#gbs-eq-108) |
| [`GBS-EQ-109`](#gbs-eq-109) | Expansion coefficients of the complex solid harmonics | [`GBS-EQ-109`](#gbs-eq-109) |
| [`GBS-EQ-110`](#gbs-eq-110) | Normalization of the complex solid harmonics | [`GBS-EQ-110`](#gbs-eq-110) |
| [`GBS-EQ-111`](#gbs-eq-111) | Real solid harmonics from the complex ones | [`GBS-EQ-111`](#gbs-eq-111) |
| [`GBS-EQ-112`](#gbs-eq-112) | Real and imaginary parts of a power of $x + \mathrm{i} y$ | [`GBS-EQ-112`](#gbs-eq-112) |
| [`GBS-EQ-113`](#gbs-eq-113) | Binomial expansion of $(x^2 + y^2)^t$ | [`GBS-EQ-113`](#gbs-eq-113) |
| [`GBS-EQ-114`](#gbs-eq-114) | Explicit real solid harmonics | [`GBS-EQ-009`](../../formulation/basis/gaussian-basis.md#gbs-eq-009) |
| [`GBS-EQ-115`](#gbs-eq-115) | Angular orthogonality and normalization of real solid harmonics | [`GBS-EQ-115`](#gbs-eq-115) |
| [`GBS-EQ-116`](#gbs-eq-116) | Angular integral of $x^{2\ell}$ | [`GBS-EQ-116`](#gbs-eq-116) |
| [`GBS-EQ-117`](#gbs-eq-117) | Solid-harmonic primitives share the norm of $x^{\ell}$ primitives | [`GBS-EQ-117`](#gbs-eq-117) |
| [`GBS-EQ-118`](#gbs-eq-118) | Solid-harmonic function from Cartesian functions | [`GBS-EQ-014`](../../formulation/basis/gaussian-basis.md#gbs-eq-014) |
| [`GBS-EQ-119`](#gbs-eq-119) | Bilinear transformation of one-electron integrals | [`GBS-EQ-016`](../../formulation/basis/gaussian-basis.md#gbs-eq-016) |

## Sources

- [Helgaker, Jørgensen, and Olsen (2000)](../../references/bibliography.md#helgaker-jorgensen-olsen-mest)
  (MEST), Chapter 6: the complex solid harmonics as Cartesian polynomials,
  Eqs. (6.4.14)–(6.4.16); their symmetry relations, Eqs. (6.4.17)–(6.4.18);
  the real solid harmonics, Eqs. (6.4.19)–(6.4.21); Racah's normalization and
  the unitary relation between complex and real solid harmonics,
  Eqs. (6.4.22)–(6.4.23); the coefficients, Eqs. (6.4.40)–(6.4.42); the
  explicit real solid harmonics, Eqs. (6.4.43)–(6.4.50), and Table 6.3.
  Chapter 9: primitive Cartesian Gaussians, Eq. (9.1.3); spherical-harmonic
  Gaussians and their expansion in Cartesian Gaussians, Eqs. (9.1.7)–(9.1.12);
  contraction, Eq. (9.1.13); the self-overlap of a one-dimensional Cartesian
  Gaussian, Eq. (9.2.4).
- [McMurchie and Davidson (1978)](../../references/bibliography.md#mcmurchie-davidson-1978),
  Eqs. (2.1)–(2.4): the normalization constant of a Cartesian Gaussian and a
  contracted function with coefficients independent of the Cartesian
  component. Used to check [`GBS-EQ-104`](#gbs-eq-104) and
  [`GBS-EQ-105`](#gbs-eq-105).
- [Obara and Saika (1986)](../../references/bibliography.md#obara-saika-1986),
  Eq. (3): the same normalization constant. Used as a check.
- [Loos (2026)](../../references/bibliography.md#loos-2026), Section 4.3.1,
  Eqs. (4.16)–(4.19): primitive and contracted Cartesian Gaussians and the
  numbers of Cartesian and spherical components; notation.

External equation numbers in parentheses are those of the source and are not
MahoQC IDs.

## Assumptions

[`GBS-AS-001`](../../formulation/basis/gaussian-basis.md#gbs-as-001) to
[`GBS-AS-004`](../../formulation/basis/gaussian-basis.md#gbs-as-004). In
addition, two standard results are used and not re-derived: the Gaussian
integral $\int_{-\infty}^{\infty} \exp(-p u^2) \mathrm{d}u = \sqrt{\pi/p}$ for
$p > 0$, and the orthonormality of the spherical harmonics on the unit
sphere, on which MEST bases the orthogonality of the solid harmonics
(Section 6.4.1, with Eq. (6.3.9)).

## Moments and norms of primitives

For $p > 0$ and an integer $k \ge 0$, repeated integration by parts of the
Gaussian integral (or differentiation of it with respect to $p$) gives

<a id="gbs-eq-101"></a>
**Equation `GBS-EQ-101`**

$$
\int_{-\infty}^{\infty} u^{2k} \exp(-p u^2) \mathrm{d}u = \frac{(2k - 1)!!}{(2p)^{k}} \sqrt{\frac{\pi}{p}}, \qquad \int_{-\infty}^{\infty} u^{2k+1} \exp(-p u^2) \mathrm{d}u = 0 .
$$

The step from $k$ to $k + 1$ is $-\mathrm{d}/\mathrm{d}p$ applied to both
sides, which multiplies the right-hand side by $(2k + 1)/(2p)$. The
primitives of [`GBS-EQ-001`](../../formulation/basis/gaussian-basis.md#gbs-eq-001)
factor into the three Cartesian directions, so the overlap of two primitives
with the same center and the same powers $\mathbf a$, and exponents $\xi_g$ and
$\xi_{g'}$, is, with $s = \xi_g + \xi_{g'}$ and $\ell = a_x + a_y + a_z$,

<a id="gbs-eq-102"></a>
**Equation `GBS-EQ-102`**

$$
\int G_{\mathbf a}(\mathbf r; \xi_g, \mathbf R) G_{\mathbf a}(\mathbf r; \xi_{g'}, \mathbf R) \mathrm{d}\mathbf r = \left(\frac{\pi}{s}\right)^{3/2} \frac{(2a_x - 1)!! (2a_y - 1)!! (2a_z - 1)!!}{(2s)^{\ell}} .
$$

With $\xi_g = \xi_{g'} = \xi$, so $s = 2\xi$, the squared norm of a primitive is

<a id="gbs-eq-103"></a>
**Equation `GBS-EQ-103`**

$$
\lVert G_{\mathbf a}(\cdot; \xi, \mathbf R) \rVert^2 = \left(\frac{\pi}{2\xi}\right)^{3/2} \frac{(2a_x - 1)!! (2a_y - 1)!! (2a_z - 1)!!}{(4\xi)^{\ell}} .
$$

For $\mathbf a = (\ell, 0, 0)$ the product of double factorials is
$(2\ell - 1)!!$, and the constant that makes the primitive of norm one is

<a id="gbs-eq-104"></a>
**Equation `GBS-EQ-104`**

$$
\mathcal N_{\ell}(\xi) = \left(\frac{2\xi}{\pi}\right)^{3/4} \frac{(4\xi)^{\ell/2}}{\sqrt{(2\ell - 1)!!}},
$$

which is [`GBS-EQ-005`](../../formulation/basis/gaussian-basis.md#gbs-eq-005).
The ratio of the squared norm of component $\mathbf a$ to that of
$(\ell, 0, 0)$, at the same exponent, is independent of the exponent:

<a id="gbs-eq-105"></a>
**Equation `GBS-EQ-105`**

$$
\frac{\lVert G_{\mathbf a} \rVert^2}{\lVert G_{(\ell,0,0)} \rVert^2} = \frac{(2a_x - 1)!! (2a_y - 1)!! (2a_z - 1)!!}{(2\ell - 1)!!} = \mathcal C_{\mathbf a}^{-2},
$$

which gives [`GBS-EQ-006`](../../formulation/basis/gaussian-basis.md#gbs-eq-006).
The product of double factorials is the same for both exponents in
[`GBS-EQ-102`](#gbs-eq-102), so this ratio also holds for the overlap of two
different exponents. Multiplying [`GBS-EQ-102`](#gbs-eq-102) by
$\mathcal C_{\mathbf a}^2 \mathcal N_{\ell}(\xi_g) \mathcal N_{\ell}(\xi_{g'})$ and
inserting [`GBS-EQ-104`](#gbs-eq-104):

<a id="gbs-eq-106"></a>
**Equation `GBS-EQ-106`**

$$
\mathcal C_{\mathbf a}^2 \mathcal N_{\ell}(\xi_g) \mathcal N_{\ell}(\xi_{g'}) \int G_{\mathbf a}(\mathbf r; \xi_g, \mathbf R) G_{\mathbf a}(\mathbf r; \xi_{g'}, \mathbf R) \mathrm{d}\mathbf r = \left(\frac{2\sqrt{\xi_g \xi_{g'}}}{\xi_g + \xi_{g'}}\right)^{\ell + 3/2} .
$$

The powers combine because
$(4\sqrt{\xi_g \xi_{g'}})^{\ell} / (2(\xi_g + \xi_{g'}))^{\ell} = (2\sqrt{\xi_g \xi_{g'}}/(\xi_g + \xi_{g'}))^{\ell}$
and $(4\xi_g \xi_{g'} / \pi^2)^{3/4} (\pi/(\xi_g + \xi_{g'}))^{3/2} = (2\sqrt{\xi_g \xi_{g'}}/(\xi_g + \xi_{g'}))^{3/2}$.
For $\xi_g = \xi_{g'}$ the value is 1. Expanding the square of
[`GBS-EQ-008`](../../formulation/basis/gaussian-basis.md#gbs-eq-008) without
the factor $\mathcal N^{\mathrm c}$:

<a id="gbs-eq-107"></a>
**Equation `GBS-EQ-107`**

$$
\left\lVert \mathcal C_{\mathbf a} \sum_{g=1}^{N_{\mathrm{prim}}} D_g \mathcal N_{\ell}(\xi_g) G_{\mathbf a}(\cdot; \xi_g, \mathbf R_A) \right\rVert^2 = \sum_{g=1}^{N_{\mathrm{prim}}} \sum_{g'=1}^{N_{\mathrm{prim}}} D_g D_{g'} \left(\frac{2\sqrt{\xi_g \xi_{g'}}}{\xi_g + \xi_{g'}}\right)^{\ell + 3/2} .
$$

The right-hand side does not depend on $\mathbf a$, so the single constant
$\mathcal N^{\mathrm c}$ of
[`GBS-EQ-007`](../../formulation/basis/gaussian-basis.md#gbs-eq-007)
normalizes every Cartesian component of the shell, which proves
[`GBS-EQ-018`](../../formulation/basis/gaussian-basis.md#gbs-eq-018) for
Cartesian functions. The double sum is the squared norm of a nonzero
function under [`GBS-AS-003`](../../formulation/basis/gaussian-basis.md#gbs-as-003),
hence positive.

```text
GBS-TR-001
From: GBS-EQ-101
To: GBS-EQ-104, GBS-EQ-105 (= GBS-EQ-005, GBS-EQ-006)
Using: GBS-EQ-102, GBS-EQ-103
Assumptions: GBS-AS-002 (xi > 0); integer powers a_x, a_y, a_z >= 0
Verification: tools/symbolic/verify_gaussian_basis.py, CTest
              symbolic-gaussian-basis (GBS-EQ-101 by SymPy integration for
              k <= 2l; for every power triple with l <= 6 and a positive
              symbolic exponent, the exact integral of G_a^2 equals
              GBS-EQ-103 and N_l^2 C_a^2 times it simplifies to 1)

GBS-TR-002
From: GBS-EQ-102, GBS-EQ-104, GBS-EQ-105
To: GBS-EQ-107 (with GBS-EQ-007, GBS-EQ-018 for Cartesian functions)
Using: GBS-EQ-106
Assumptions: GBS-AS-001, GBS-AS-002, GBS-AS-003
Verification: tools/symbolic/verify_gaussian_basis.py, CTest
              symbolic-gaussian-basis (for three primitives with rational
              exponents and coefficients of both signs and l = 0..6, the
              exact norm of the contracted function of every component,
              from exact one-dimensional integrals, equals GBS-EQ-107)
```

The check against the sources: the three-dimensional normalization constant
of McMurchie and Davidson (1978), Eqs. (2.2)–(2.3), and of Obara and Saika
(1986), Eq. (3), is $\mathcal N_{\ell}(\xi) \mathcal C_{\mathbf a}$ in MahoQC
notation; MEST, Eq. (9.2.4), is the one-dimensional case of
[`GBS-EQ-103`](#gbs-eq-103).

## Real solid harmonics

MEST, Eq. (6.4.14), writes the complex solid harmonics, in MahoQC symbols and
with summation index $t$, as

<a id="gbs-eq-108"></a>
**Equation `GBS-EQ-108`**

$$
\mathcal Y_{\ell m}(\mathbf r) = \mathcal B_{\ell m} \left(x + \operatorname{sgn}(m) \mathrm{i} y\right)^{\lvert m \rvert} \sum_{t=0}^{\lfloor (\ell - \lvert m \rvert)/2 \rfloor} c^{\ell m}_{t} (x^2 + y^2)^{t} z^{\ell - 2t - \lvert m \rvert},
$$

where $\operatorname{sgn}(m) = 1$ for $m \ge 0$ and $-1$ for $m < 0$. The
coefficients are MEST, Eq. (6.4.15), equal to Eq. (6.4.42):

<a id="gbs-eq-109"></a>
**Equation `GBS-EQ-109`**

$$
c^{\ell m}_{t} = \left(-\frac{1}{4}\right)^{t} \binom{\ell - t}{\lvert m \rvert + t} \binom{\ell}{t},
$$

and the normalization constant, in the Condon–Shortley phase, is MEST,
Eq. (6.4.16):

<a id="gbs-eq-110"></a>
**Equation `GBS-EQ-110`**

$$
\mathcal B_{\ell m} = (-1)^{(m + \lvert m \rvert)/2} \frac{1}{2^{\lvert m \rvert} \ell!} \sqrt{\frac{2\ell + 1}{4\pi} (\ell + \lvert m \rvert)! (\ell - \lvert m \rvert)!} .
$$

The symbol $\mathcal B_{\ell m}$ is local to this section; MEST writes
$N_{\ell m}$, which MahoQC uses for no constant because $N$ is the electron
count. The real solid harmonics are defined by MEST, Eqs. (6.4.19)–(6.4.21),
for $m > 0$:

<a id="gbs-eq-111"></a>
**Equation `GBS-EQ-111`**

$$
\mathsf S_{\ell 0} = \sqrt{\frac{4\pi}{2\ell + 1}} \mathcal Y_{\ell 0}, \qquad \mathsf S_{\ell m} = (-1)^{m} \sqrt{\frac{8\pi}{2\ell + 1}} \operatorname{Re} \mathcal Y_{\ell m}, \qquad \mathsf S_{\ell, -m} = (-1)^{m} \sqrt{\frac{8\pi}{2\ell + 1}} \operatorname{Im} \mathcal Y_{\ell m} .
$$

Only the factor $(x + \mathrm{i} y)^{\lvert m \rvert}$ of
[`GBS-EQ-108`](#gbs-eq-108) is complex; the sum is real. Both $\mathsf S_{\ell m}$
and $\mathsf S_{\ell,-m}$ with $m > 0$ use $\mathcal Y_{\ell m}$, with the
sign $+$ in $x + \mathrm{i} y$. By the binomial theorem, with summation index
$k$, and $\mathrm{i}^{k} = (-1)^{k/2}$ for even $k$ and
$\mathrm{i}^{k} = \mathrm{i}(-1)^{(k-1)/2}$ for odd $k$:

<a id="gbs-eq-112"></a>
**Equation `GBS-EQ-112`**

$$
\operatorname{Re} (x + \mathrm{i} y)^{\lvert m \rvert} = \sum_{\substack{k = 0 \\ k \text{ even}}}^{\lvert m \rvert} \binom{\lvert m \rvert}{k} (-1)^{\lfloor k/2 \rfloor} x^{\lvert m \rvert - k} y^{k}, \qquad \operatorname{Im} (x + \mathrm{i} y)^{\lvert m \rvert} = \sum_{\substack{k = 1 \\ k \text{ odd}}}^{\lvert m \rvert} \binom{\lvert m \rvert}{k} (-1)^{\lfloor k/2 \rfloor} x^{\lvert m \rvert - k} y^{k} .
$$

The radial-in-the-plane factor expands as, with summation index $u$,

<a id="gbs-eq-113"></a>
**Equation `GBS-EQ-113`**

$$
(x^2 + y^2)^{t} = \sum_{u=0}^{t} \binom{t}{u} x^{2t - 2u} y^{2u} .
$$

Collecting the constants: for $m > 0$,
$(-1)^{m} \sqrt{8\pi/(2\ell + 1)} \mathcal B_{\ell m} = \sqrt{2} (\ell + m)!^{1/2} (\ell - m)!^{1/2} / (2^{m} \ell!)$,
because $(-1)^{m} (-1)^{(m + m)/2} = 1$; for $m = 0$,
$\sqrt{4\pi/(2\ell + 1)} \mathcal B_{\ell 0} = 1$. Both equal
$\mathcal N^{\mathrm S}_{\ell m}$ of
[`GBS-EQ-010`](../../formulation/basis/gaussian-basis.md#gbs-eq-010), with
$\lvert m \rvert$ in place of $m$ for the function $\mathsf S_{\ell,-m}$, which
uses the same constant. Inserting [`GBS-EQ-112`](#gbs-eq-112) and
[`GBS-EQ-113`](#gbs-eq-113) into [`GBS-EQ-108`](#gbs-eq-108) and
[`GBS-EQ-111`](#gbs-eq-111), with $\mathcal K_m$ the even $k$ for $m \ge 0$ and
the odd $k$ for $m < 0$:

<a id="gbs-eq-114"></a>
**Equation `GBS-EQ-114`**

$$
\mathsf S_{\ell m}(\mathbf r) = \mathcal N^{\mathrm S}_{\ell m} \sum_{t=0}^{\lfloor (\ell - \lvert m \rvert)/2 \rfloor} \sum_{u=0}^{t} \sum_{k \in \mathcal K_m} \left(-\frac{1}{4}\right)^{t} \binom{\ell}{t} \binom{\ell - t}{\lvert m \rvert + t} \binom{t}{u} \binom{\lvert m \rvert}{k} (-1)^{\lfloor k/2 \rfloor} x^{2t - 2u + \lvert m \rvert - k} y^{2u + k} z^{\ell - 2t - \lvert m \rvert},
$$

which is [`GBS-EQ-009`](../../formulation/basis/gaussian-basis.md#gbs-eq-009).
It agrees with MEST, Eqs. (6.4.47)–(6.4.50), whose half-integer index
$v$ is $k/2$; MahoQC sums over $k$ so that every index is an integer, and the
sign $(-1)^{t + v - v_m}$ of MEST, Eq. (6.4.48), equals
$(-1)^{t} (-1)^{\lfloor k/2 \rfloor}$.

```text
GBS-TR-003
From: GBS-EQ-108, GBS-EQ-109, GBS-EQ-110, GBS-EQ-111
To: GBS-EQ-114 (= GBS-EQ-009, GBS-EQ-010)
Using: GBS-EQ-112, GBS-EQ-113
Assumptions: integers l >= 0, -l <= m <= l
Verification: tools/symbolic/verify_gaussian_basis.py, CTest
              symbolic-gaussian-basis (exact polynomial identity for l <= 6
              against the real and imaginary parts of GBS-EQ-108 computed
              by SymPy). Source fidelity: the polynomials for l <= 4,
              printed by the program with --print-solid-harmonics, compared
              by a reviewer with MEST Table 6.3 on 2026-12-09; all 25 agree
              (the table is not copied into any file)
```

## Normalization of the solid harmonics

MEST shows, Eqs. (6.4.22)–(6.4.23), that the real solid harmonics are a unitary
transformation of the complex solid harmonics in Racah's normalization, which
are $r^{\ell}$ times spherical harmonics scaled by $\sqrt{4\pi/(2\ell + 1)}$.
With $\hat{\mathbf r} = \mathbf r / r$ and $\mathrm{d}\Omega$ the element of
solid angle, the orthonormality of the spherical harmonics therefore gives

<a id="gbs-eq-115"></a>
**Equation `GBS-EQ-115`**

$$
\int \mathsf S_{\ell m}(r \hat{\mathbf r}) \mathsf S_{\ell m'}(r \hat{\mathbf r}) \mathrm{d}\Omega = \frac{4\pi}{2\ell + 1} r^{2\ell} \delta_{m m'} .
$$

For the monomial $x^{\ell}$ the corresponding angular integral follows without
spherical harmonics. By [`GBS-EQ-101`](#gbs-eq-101),
$\int x^{2\ell} \exp(-r^2) \mathrm{d}\mathbf r = (2\ell - 1)!! \pi^{3/2} / 2^{\ell}$;
in spherical coordinates the same integral is the angular integral times
$\int_0^{\infty} r^{2\ell + 2} \exp(-r^2) \mathrm{d}r = (2\ell + 1)!! \sqrt{\pi} / 2^{\ell + 2}$,
which is half of [`GBS-EQ-101`](#gbs-eq-101) with $k = \ell + 1$ and $p = 1$.
Dividing,

<a id="gbs-eq-116"></a>
**Equation `GBS-EQ-116`**

$$
\int (r \hat x)^{2\ell} \mathrm{d}\Omega = \frac{4\pi}{2\ell + 1} r^{2\ell} .
$$

A primitive of either kind is its angular factor times the same radial
function $\exp(-\xi r^2)$ (MEST, Eq. (9.1.7)), so its squared norm is the
angular integral times $\int_0^{\infty} r^{2\ell + 2} \exp(-2\xi r^2) \mathrm{d}r$.
Since [`GBS-EQ-115`](#gbs-eq-115) with $m = m'$ and [`GBS-EQ-116`](#gbs-eq-116)
are equal,

<a id="gbs-eq-117"></a>
**Equation `GBS-EQ-117`**

$$
\int \left( \mathsf S_{\ell m}(\mathbf r - \mathbf R) \exp(-\xi \lVert \mathbf r - \mathbf R \rVert^2) \right)^2 \mathrm{d}\mathbf r = \lVert G_{(\ell,0,0)}(\cdot; \xi, \mathbf R) \rVert^2 \quad \text{for every } m .
$$

The same argument holds for two exponents $\xi_g$, $\xi_{g'}$, so
[`GBS-EQ-106`](#gbs-eq-106) and [`GBS-EQ-107`](#gbs-eq-107) hold for the
solid-harmonic primitives with $\mathcal C_{\mathbf a}$ replaced by 1. The
constant $\mathcal N^{\mathrm c}$ of
[`GBS-EQ-007`](../../formulation/basis/gaussian-basis.md#gbs-eq-007) therefore
normalizes the solid-harmonic functions of
[`GBS-EQ-011`](../../formulation/basis/gaussian-basis.md#gbs-eq-011) as well,
which completes [`GBS-EQ-018`](../../formulation/basis/gaussian-basis.md#gbs-eq-018).
Functions of one shell with different $m$ are orthogonal by
[`GBS-EQ-115`](#gbs-eq-115).

```text
GBS-TR-004
From: GBS-EQ-101, GBS-EQ-115
To: GBS-EQ-117 (completing GBS-EQ-018)
Using: GBS-EQ-116
Assumptions: GBS-AS-002, GBS-AS-003; orthonormality of spherical harmonics
             (cited, MEST Section 6.4.1)
Verification: tools/symbolic/verify_gaussian_basis.py, CTest
              symbolic-gaussian-basis (for l <= 6: every S_lm is harmonic, and the Gaussian-weighted integrals
              of S_lm S_lm' equal delta_mm' times that of x^(2l), exactly;
              this checks GBS-EQ-115 without spherical harmonics)
```

A preliminary run of the checks of `GBS-TR-003` and `GBS-TR-004` for
$\ell \le 6$ was made while drafting with a temporary SymPy script, which is
not part of the repository
([notes](../../notes/integrals/m2-integrals-notes.md#checks-made-while-drafting)).

## From Cartesian to solid-harmonic functions

By [`GBS-EQ-013`](../../formulation/basis/gaussian-basis.md#gbs-eq-013),
$\mathsf S_{\ell m}(\mathbf r - \mathbf R_A)$ is a sum of monomials
$\mathsf S^{\ell m}_{\mathbf a} (x - R_{A,x})^{a_x} (y - R_{A,y})^{a_y} (z - R_{A,z})^{a_z}$.
Inserting it into
[`GBS-EQ-011`](../../formulation/basis/gaussian-basis.md#gbs-eq-011),
exchanging the finite sums, and comparing with
[`GBS-EQ-008`](../../formulation/basis/gaussian-basis.md#gbs-eq-008), in which
the same radial sum appears multiplied by $\mathcal C_{\mathbf a}$:

<a id="gbs-eq-118"></a>
**Equation `GBS-EQ-118`**

$$
\phi_{\ell m}(\mathbf r) = \sum_{\mathbf a \in \mathcal A_{\ell}} \mathsf S^{\ell m}_{\mathbf a} \mathcal N^{\mathrm c} \sum_{g=1}^{N_{\mathrm{prim}}} D_g \mathcal N_{\ell}(\xi_g) G_{\mathbf a}(\mathbf r; \xi_g, \mathbf R_A) = \sum_{\mathbf a \in \mathcal A_{\ell}} \frac{\mathsf S^{\ell m}_{\mathbf a}}{\mathcal C_{\mathbf a}} \phi_{\mathbf a}(\mathbf r),
$$

which is [`GBS-EQ-014`](../../formulation/basis/gaussian-basis.md#gbs-eq-014)
with [`GBS-EQ-015`](../../formulation/basis/gaussian-basis.md#gbs-eq-015). The
two kinds of functions share $\mathcal N^{\mathrm c}$, so no further factor
enters. For a one-electron operator, the integral is bilinear in its two
functions, and the functions are real
([`GBS-AS-004`](../../formulation/basis/gaussian-basis.md#gbs-as-004)):

<a id="gbs-eq-119"></a>
**Equation `GBS-EQ-119`**

$$
\langle \phi_{\ell_1 m_1} | \hat O | \phi_{\ell_2 m_2} \rangle = \sum_{\mathbf a \in \mathcal A_{\ell_1}} \sum_{\mathbf b \in \mathcal A_{\ell_2}} \mathsf U^{(\ell_1)}_{\mathbf a m_1} \mathsf U^{(\ell_2)}_{\mathbf b m_2} \langle \phi_{\mathbf a} | \hat O | \phi_{\mathbf b} \rangle,
$$

which is [`GBS-EQ-016`](../../formulation/basis/gaussian-basis.md#gbs-eq-016);
the electron-repulsion integral is linear in each of its four functions, which
gives [`GBS-EQ-017`](../../formulation/basis/gaussian-basis.md#gbs-eq-017) in
the same way. [`GBS-EQ-019`](../../formulation/basis/gaussian-basis.md#gbs-eq-019)
to [`GBS-EQ-021`](../../formulation/basis/gaussian-basis.md#gbs-eq-021) are the
same linearity applied to the primitive sum of
[`GBS-EQ-008`](../../formulation/basis/gaussian-basis.md#gbs-eq-008). The
same structure is MEST, Eqs. (9.1.9)–(9.1.13), which apply the
Cartesian-to-spherical and the primitive-to-contracted transformations
independently.

```text
GBS-TR-005
From: GBS-EQ-008, GBS-EQ-011, GBS-EQ-013
To: GBS-EQ-118, GBS-EQ-119 (= GBS-EQ-014 to GBS-EQ-017)
Using: linearity of the integrals; GBS-EQ-117 (common N^c)
Assumptions: GBS-AS-004 (real functions)
Verification: tools/symbolic/verify_gaussian_basis.py, CTest
              symbolic-gaussian-basis (for l <= 6, U^T S_cart U equals the identity matrix exactly for a
              one-primitive shell, which checks GBS-EQ-015 together with
              GBS-EQ-115 and GBS-EQ-117)
```

## Properties used in verification

- The solid-harmonic overlap block of one shell with itself is the identity
  matrix ([`GBS-EQ-115`](#gbs-eq-115), [`GBS-EQ-117`](#gbs-eq-117)); the
  Cartesian block has unit diagonal but nonzero off-diagonal elements for
  $\ell \ge 2$, for example between $xx$ and $yy$.
- For $\ell \le 1$ the two kinds of functions coincide up to order:
  $\mathsf U^{(0)} = (1)$ and $\mathsf U^{(1)}$ is the permutation that takes
  $x, y, z$ to $x, z, y$.
- Every entry of $\mathsf U^{(\ell)}$ is a rational number times the square
  root of a rational number, and can be computed exactly.
