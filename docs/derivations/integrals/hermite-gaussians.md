# Derivation: Gaussian product rule, Hermite Gaussians, and Hermite expansion coefficients

Status: derivation for milestone M2. The normative results are
[`GPT-EQ-001`](../../formulation/integrals/molecular-integrals.md#gpt-eq-001)
to [`HER-EQ-009`](../../formulation/integrals/molecular-integrals.md#her-eq-009)
in [`molecular-integrals.md`](../../formulation/integrals/molecular-integrals.md).
Notation follows
[`notation.md`](../../formulation/notation.md#gaussian-basis-functions-and-integrals).

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`GPT-EQ-101`](#gpt-eq-101) | Completing the square in one direction | [`GPT-EQ-101`](#gpt-eq-101) |
| [`GPT-EQ-102`](#gpt-eq-102) | Gaussian product rule | [`GPT-EQ-004`](../../formulation/integrals/molecular-integrals.md#gpt-eq-004) |
| [`GPT-EQ-103`](#gpt-eq-103) | Distances of the product center from the two centers | [`GPT-EQ-103`](#gpt-eq-103) |
| [`HER-EQ-101`](#her-eq-101) | Hermite Gaussian of order zero | [`HER-EQ-101`](#her-eq-101) |
| [`HER-EQ-102`](#her-eq-102) | Differentiation of Hermite Gaussians | [`HER-EQ-102`](#her-eq-102) |
| [`HER-EQ-103`](#her-eq-103) | Commutator of a derivative power with the coordinate | [`HER-EQ-103`](#her-eq-103) |
| [`HER-EQ-104`](#her-eq-104) | Three-term relation of Hermite Gaussians | [`HER-EQ-104`](#her-eq-104) |
| [`HER-EQ-105`](#her-eq-105) | Polynomial form of a Hermite Gaussian | [`HER-EQ-105`](#her-eq-105) |
| [`HER-EQ-106`](#her-eq-106) | One-dimensional Gaussian product as a polynomial times a Gaussian | [`HER-EQ-106`](#her-eq-106) |
| [`HER-EQ-107`](#her-eq-107) | Raising the power of the first Gaussian | [`HER-EQ-107`](#her-eq-107) |
| [`HER-EQ-108`](#her-eq-108) | Multiplication of a Hermite expansion by the coordinate | [`HER-EQ-108`](#her-eq-108) |
| [`HER-EQ-109`](#her-eq-109) | Recurrence in the power of the first Gaussian | [`HER-EQ-005`](../../formulation/integrals/molecular-integrals.md#her-eq-005) |
| [`HER-EQ-110`](#her-eq-110) | Uniqueness of the expansion coefficients | [`HER-EQ-110`](#her-eq-110) |
| [`HER-EQ-111`](#her-eq-111) | Integral of a Hermite Gaussian | [`HER-EQ-009`](../../formulation/integrals/molecular-integrals.md#her-eq-009) |

## Sources

- [Helgaker, Jørgensen, and Olsen (2000)](../../references/bibliography.md#helgaker-jorgensen-olsen-mest)
  (MEST), Chapter 9: the Gaussian product rule, Eqs. (9.2.10)–(9.2.15);
  overlap distributions and their factorization, Eqs. (9.2.18)–(9.2.23);
  Hermite Gaussians, Eqs. (9.4.1)–(9.4.12); the McMurchie–Davidson
  expansion coefficients, Eqs. (9.5.1)–(9.5.10).
- [McMurchie and Davidson (1978)](../../references/bibliography.md#mcmurchie-davidson-1978),
  Section 2, Eqs. (2.6)–(2.22): the product of two Cartesian Gaussians, the
  functions $\Lambda_N$ defined by differentiation, and the recursion of their
  expansion coefficients, which are written there without the prefactor
  ($d^{00}_0 = 1$, Eq. (2.22)).
- [Boys (1950)](../../references/bibliography.md#boys-1950): the overlap of two
  $s$ Gaussians with its exponential prefactor, Eq. (10), in the notation for
  an $s$ Gaussian and the squared distance of two centers defined in Eq. (12);
  the product center, Eq. (14); and Eq. (15), whose second line writes the
  product of the two exponentials as that prefactor times one Gaussian at the
  product center.
- [Loos (2026)](../../references/bibliography.md#loos-2026), Section 5.1,
  Eqs. (5.1)–(5.5): the Gaussian product theorem in the notation MahoQC
  follows.

External equation numbers in parentheses are those of the source and are not
MahoQC IDs.

## Assumptions

[`INT-AS-001`](../../formulation/integrals/molecular-integrals.md#int-as-001):
exponents are positive. Differentiation with respect to $P_x$ under an integral
over $x$ is used for integrands of the form polynomial times
$\exp(-\varpi (x - P_x)^2)$; their derivatives with respect to $P_x$ are bounded,
uniformly for $P_x$ in a bounded interval, by an integrable function of $x$, so
the exchange is permitted.

## The Gaussian product rule

For positive $\xi_a$, $\xi_b$ and the quantities of
[`GPT-EQ-001`](../../formulation/integrals/molecular-integrals.md#gpt-eq-001)
to [`GPT-EQ-003`](../../formulation/integrals/molecular-integrals.md#gpt-eq-003),
expanding both sides as polynomials in $x$ shows, for each direction,

<a id="gpt-eq-101"></a>
**Equation `GPT-EQ-101`**

$$
\xi_a (x - R_{a,x})^2 + \xi_b (x - R_{b,x})^2 = \zeta (x - P_x)^2 + \xi_{ab} (R_{a,x} - R_{b,x})^2 .
$$

The coefficients of $x^2$ are $\zeta$ on both sides and those of $x$ are
$-2(\xi_a R_{a,x} + \xi_b R_{b,x}) = -2\zeta P_x$. The constant terms differ by
$\xi_a R_{a,x}^2 + \xi_b R_{b,x}^2 - \zeta P_x^2 = (\xi_a \xi_b / \zeta)(R_{a,x} - R_{b,x})^2$,
since $\zeta(\xi_a R_{a,x}^2 + \xi_b R_{b,x}^2) - (\xi_a R_{a,x} + \xi_b R_{b,x})^2 = \xi_a \xi_b (R_{a,x} - R_{b,x})^2$.
Summing over the three directions and exponentiating,

<a id="gpt-eq-102"></a>
**Equation `GPT-EQ-102`**

$$
\exp\left(-\xi_a \lVert \mathbf r - \mathbf R_a \rVert^2\right) \exp\left(-\xi_b \lVert \mathbf r - \mathbf R_b \rVert^2\right) = \exp\left(-\xi_{ab} \lVert \mathbf R_a - \mathbf R_b \rVert^2\right) \exp\left(-\zeta \lVert \mathbf r - \mathbf P \rVert^2\right),
$$

which is [`GPT-EQ-004`](../../formulation/integrals/molecular-integrals.md#gpt-eq-004)
with [`GPT-EQ-005`](../../formulation/integrals/molecular-integrals.md#gpt-eq-005).
From [`GPT-EQ-002`](../../formulation/integrals/molecular-integrals.md#gpt-eq-002),

<a id="gpt-eq-103"></a>
**Equation `GPT-EQ-103`**

$$
X_{Pa} = -\frac{\xi_b}{\zeta} X_{ab}, \qquad X_{Pb} = \frac{\xi_a}{\zeta} X_{ab} .
$$

```text
GPT-TR-001
From: GPT-EQ-101
To: GPT-EQ-102 (= GPT-EQ-004, GPT-EQ-005), GPT-EQ-103
Using: GPT-EQ-001, GPT-EQ-002, GPT-EQ-003
Assumptions: xi_a > 0, xi_b > 0 (so zeta > 0); real coordinates
Verification: planned, tools/symbolic/verify_hermite.py (polynomial identity
              in x with symbolic positive exponents and real centers)
```

The result agrees with MEST, Eqs. (9.2.10)–(9.2.15), with Boys (1950),
Eqs. (14) and (15) (product center and product of the exponentials) and
Eq. (10) (the prefactor in the $s$-type overlap), and with Loos (2026),
Eqs. (5.2)–(5.4).

## Hermite Gaussians

Write $x_P = x - P_x$. By
[`HER-EQ-001`](../../formulation/integrals/molecular-integrals.md#her-eq-001),

<a id="her-eq-101"></a>
**Equation `HER-EQ-101`**

$$
\Lambda_{0}(x; \varpi, P_x) = \exp(-\varpi x_P^2),
$$

and, because $\Lambda_t$ depends on $x$ and $P_x$ only through $x_P$,

<a id="her-eq-102"></a>
**Equation `HER-EQ-102`**

$$
\frac{\partial \Lambda_{t}}{\partial P_x} = \Lambda_{t+1}, \qquad \frac{\partial \Lambda_{t}}{\partial x} = -\Lambda_{t+1} .
$$

For a smooth function $f$ of $x$ and $P_x$, since $\partial x_P / \partial P_x = -1$,
induction on $t$ with the product rule gives

<a id="her-eq-103"></a>
**Equation `HER-EQ-103`**

$$
\left(\frac{\partial}{\partial P_x}\right)^{t} (x_P f) = x_P \left(\frac{\partial}{\partial P_x}\right)^{t} f - t \left(\frac{\partial}{\partial P_x}\right)^{t-1} f .
$$

Since $\partial \Lambda_0 / \partial P_x = 2\varpi x_P \Lambda_0$, applying
[`HER-EQ-103`](#her-eq-103) to $f = \Lambda_0$:

<a id="her-eq-104"></a>
**Equation `HER-EQ-104`**

$$
\Lambda_{t+1} = 2\varpi \left( x_P \Lambda_{t} - t \Lambda_{t-1} \right), \qquad \text{that is,} \qquad x_P \Lambda_{t} = \frac{1}{2\varpi} \Lambda_{t+1} + t \Lambda_{t-1},
$$

with $\Lambda_{-1} \equiv 0$. This is MEST, Eq. (9.4.10), and the relation
McMurchie and Davidson (1978) state through the Hermite polynomials,
Eqs. (2.16)–(2.19). By induction on [`HER-EQ-104`](#her-eq-104), from
$\Lambda_0$,

<a id="her-eq-105"></a>
**Equation `HER-EQ-105`**

$$
\Lambda_{t}(x; \varpi, P_x) = \left( (2\varpi)^{t} x_P^{t} + \text{terms of lower degree in } x_P \right) \exp(-\varpi x_P^2) .
$$

The polynomial factors of $\Lambda_0, \ldots, \Lambda_T$ have the degrees
$0, \ldots, T$ with nonzero leading coefficients, so they form a basis of the
polynomials of degree at most $T$ in $x_P$.

## The Hermite expansion

By [`GPT-EQ-101`](#gpt-eq-101), with $x_a = x - R_{a,x} = x_P + X_{Pa}$ and
$x_b = x - R_{b,x} = x_P + X_{Pb}$, the one-dimensional product is

<a id="her-eq-106"></a>
**Equation `HER-EQ-106`**

$$
\Omega_{a_x b_x}(x) \equiv x_a^{a_x} \exp(-\xi_a x_a^2) x_b^{b_x} \exp(-\xi_b x_b^2) = \Xi^{x}_{ab} (x_P + X_{Pa})^{a_x} (x_P + X_{Pb})^{b_x} \exp(-\zeta x_P^2) .
$$

The polynomial factor has degree $a_x + b_x$ in $x_P$, so by
[`HER-EQ-105`](#her-eq-105) the expansion
[`HER-EQ-003`](../../formulation/integrals/molecular-integrals.md#her-eq-003)
in $\Lambda_0, \ldots, \Lambda_{a_x + b_x}$ of exponent $\zeta$ exists and is
unique, and its coefficients vanish outside $0 \le t \le a_x + b_x$, which is
[`HER-EQ-007`](../../formulation/integrals/molecular-integrals.md#her-eq-007).
For $a_x = b_x = 0$ the polynomial is the constant $\Xi^{x}_{ab}$ and
$\Lambda_0 = \exp(-\zeta x_P^2)$, which gives
[`HER-EQ-004`](../../formulation/integrals/molecular-integrals.md#her-eq-004).
Raising the power of the first Gaussian multiplies the product by $x_a$:

<a id="her-eq-107"></a>
**Equation `HER-EQ-107`**

$$
\Omega_{a_x + 1, b_x} = x_a \Omega_{a_x b_x} = x_P \Omega_{a_x b_x} + X_{Pa} \Omega_{a_x b_x} .
$$

Inserting the expansion of $\Omega_{a_x b_x}$ and using
[`HER-EQ-104`](#her-eq-104) with $\varpi = \zeta$, then shifting the summation
index in each of the two sums so that both are sums of $\Lambda_t$:

<a id="her-eq-108"></a>
**Equation `HER-EQ-108`**

$$
x_P \sum_{t} E^{a_x b_x}_{t} \Lambda_{t} = \sum_{t} E^{a_x b_x}_{t} \left( \frac{1}{2\zeta} \Lambda_{t+1} + t \Lambda_{t-1} \right) = \sum_{t} \left( \frac{1}{2\zeta} E^{a_x b_x}_{t-1} + (t + 1) E^{a_x b_x}_{t+1} \right) \Lambda_{t} .
$$

Adding $X_{Pa} \sum_t E^{a_x b_x}_t \Lambda_t$ and comparing coefficients, which
is permitted because the expansion is unique:

<a id="her-eq-109"></a>
**Equation `HER-EQ-109`**

$$
E^{a_x + 1, b_x}_{t} = \frac{1}{2\zeta} E^{a_x b_x}_{t-1} + X_{Pa} E^{a_x b_x}_{t} + (t + 1) E^{a_x b_x}_{t+1},
$$

which is [`HER-EQ-005`](../../formulation/integrals/molecular-integrals.md#her-eq-005).
Multiplying by $x_b = x_P + X_{Pb}$ instead gives
[`HER-EQ-006`](../../formulation/integrals/molecular-integrals.md#her-eq-006).
The coefficients are those of a fixed function in a fixed basis:

<a id="her-eq-110"></a>
**Equation `HER-EQ-110`**

$$
E^{a_x b_x}_{t} \text{ is determined by } (a_x, b_x, t) \text{ and by } \xi_a, \xi_b, R_{a,x}, R_{b,x} \text{ alone},
$$

so every order of applying the two recurrences yields the same numbers in
exact arithmetic. In floating-point arithmetic different orders round
differently; the design fixes one
([`integrals.md`](../../design/integrals.md#evaluation-order)). The
three-dimensional coefficient
[`HER-EQ-008`](../../formulation/integrals/molecular-integrals.md#her-eq-008)
follows from the factorization of $G_a G_b$ into its three Cartesian factors
and of $\Lambda_{tuv}$ into
[`HER-EQ-002`](../../formulation/integrals/molecular-integrals.md#her-eq-002).

```text
HER-TR-001
From: HER-EQ-101, HER-EQ-102
To: HER-EQ-104, HER-EQ-105
Using: HER-EQ-103
Assumptions: varpi > 0; t >= 0 integer
Verification: planned, tools/symbolic/verify_hermite.py (HER-EQ-104 as an
              identity of functions for t <= 12, by SymPy differentiation)

HER-TR-002
From: GPT-EQ-101, HER-EQ-104, HER-EQ-105
To: HER-EQ-109 (= HER-EQ-005), HER-EQ-006, HER-EQ-004, HER-EQ-007
Using: HER-EQ-106, HER-EQ-107, HER-EQ-108, HER-EQ-110
Assumptions: INT-AS-001
Verification: planned, tools/symbolic/verify_hermite.py (for a_x, b_x <= 8
              and rational exponents and centers, the sum of HER-EQ-003
              with coefficients from the recurrences minus the product
              Omega is identically zero; checked by SymPy after division
              by exp(-zeta x_P^2), exactly)
```

The recurrences agree with MEST, Eqs. (9.5.6)–(9.5.8), and, after division by
the prefactor, with McMurchie and Davidson (1978), Eqs. (2.20)–(2.22). The
check of `HER-TR-002` for $a_x, b_x \le 3$ was run while drafting with a
temporary SymPy script
([notes](../../notes/integrals/m2-integrals-notes.md#checks-made-while-drafting)).

## Integral of a Hermite Gaussian

Integrating [`HER-EQ-001`](../../formulation/integrals/molecular-integrals.md#her-eq-001)
over $x$ and exchanging the integral with the derivatives with respect to $P_x$
(permitted by the assumptions above):

<a id="her-eq-111"></a>
**Equation `HER-EQ-111`**

$$
\int_{-\infty}^{\infty} \Lambda_{t}(x; \varpi, P_x) \mathrm{d}x = \left(\frac{\partial}{\partial P_x}\right)^{t} \int_{-\infty}^{\infty} \exp\left(-\varpi (x - P_x)^2\right) \mathrm{d}x = \left(\frac{\partial}{\partial P_x}\right)^{t} \sqrt{\frac{\pi}{\varpi}} = \delta_{t0} \sqrt{\frac{\pi}{\varpi}},
$$

which is [`HER-EQ-009`](../../formulation/integrals/molecular-integrals.md#her-eq-009)
and MEST, Eq. (9.4.12); McMurchie and Davidson (1978), Eq. (3.3), state the
same result from the orthogonality of the Hermite polynomials.

```text
HER-TR-003
From: HER-EQ-001
To: HER-EQ-111 (= HER-EQ-009)
Using: Gaussian integral; differentiation under the integral sign
Assumptions: varpi > 0
Verification: planned, tools/symbolic/verify_hermite.py (exact integration
              for t <= 12)
```

## Properties used in verification

- $E^{a_x b_x}_t$ for $\mathbf R_a = \mathbf R_b$ (one center) has
  $X_{Pa} = X_{Pb} = 0$ and $\Xi^{x}_{ab} = 1$, and is a rational function of the
  exponents alone; for $a_x = b_x = 0$ it is 1.
- Exchanging the two Gaussians exchanges $X_{Pa}$ and $X_{Pb}$ and leaves
  $\zeta$, $\mathbf P$, and $\Xi_{ab}$ unchanged, so
  $E^{a_x b_x}_t(a, b) = E^{b_x a_x}_t(b, a)$.
- For $t = a_x + b_x$ only the first term of the recurrences contributes, and
  $E^{a_x b_x}_{a_x + b_x} = \Xi^{x}_{ab} (2\zeta)^{-(a_x + b_x)}$.
