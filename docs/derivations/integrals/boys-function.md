# Derivation: the Boys function, its recursion, series, and asymptotic expansion

Status: derivation for milestone M2. The normative results are
[`BOY-EQ-001`](../../formulation/integrals/boys-function.md#boy-eq-001) to
[`BOY-EQ-017`](../../formulation/integrals/boys-function.md#boy-eq-017) in
[`boys-function.md`](../../formulation/integrals/boys-function.md). The error
analysis of the evaluation algorithm built on these results is in
[`integrals.md`](../../design/integrals.md#boys-function). Notation follows
[`notation.md`](../../formulation/notation.md#gaussian-basis-functions-and-integrals).

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`BOY-EQ-101`](#boy-eq-101) | Integration by parts of the definition | [`BOY-EQ-004`](../../formulation/integrals/boys-function.md#boy-eq-004) |
| [`BOY-EQ-102`](#boy-eq-102) | Iterated downward recursion with remainder | [`BOY-EQ-102`](#boy-eq-102) |
| [`BOY-EQ-103`](#boy-eq-103) | Bounds of the remainder of the iterated recursion | [`BOY-EQ-103`](#boy-eq-103) |
| [`BOY-EQ-104`](#boy-eq-104) | Ratio of consecutive series terms | [`BOY-EQ-104`](#boy-eq-104) |
| [`BOY-EQ-105`](#boy-eq-105) | Substitution leading to the incomplete gamma integral | [`BOY-EQ-008`](../../formulation/integrals/boys-function.md#boy-eq-008) |
| [`BOY-EQ-106`](#boy-eq-106) | Complete half-integer gamma integral | [`BOY-EQ-106`](#boy-eq-106) |
| [`BOY-EQ-107`](#boy-eq-107) | Boys function as leading term minus an upper integral | [`BOY-EQ-107`](#boy-eq-107) |
| [`BOY-EQ-108`](#boy-eq-108) | One integration by parts of the upper integral | [`BOY-EQ-108`](#boy-eq-108) |
| [`BOY-EQ-109`](#boy-eq-109) | Iterated integration by parts of the upper integral | [`BOY-EQ-109`](#boy-eq-109) |
| [`BOY-EQ-110`](#boy-eq-110) | Bound of the remaining upper integral | [`BOY-EQ-110`](#boy-eq-110) |
| [`BOY-EQ-111`](#boy-eq-111) | Magnitude of an asymptotic coefficient beyond the order | [`BOY-EQ-111`](#boy-eq-111) |
| [`BOY-EQ-112`](#boy-eq-112) | Markov-type bound of the upper integral | [`BOY-EQ-112`](#boy-eq-112) |
| [`BOY-EQ-113`](#boy-eq-113) | Upper bound of the factorial | [`BOY-EQ-113`](#boy-eq-113) |
| [`BOY-EQ-114`](#boy-eq-114) | Remainder bound at $j = \lfloor w \rfloor$ | [`BOY-EQ-017`](../../formulation/integrals/boys-function.md#boy-eq-017) |
| [`BOY-EQ-115`](#boy-eq-115) | Order zero by substitution | [`BOY-EQ-016`](../../formulation/integrals/boys-function.md#boy-eq-016) |

## Sources

- [Helgaker, Jørgensen, and Olsen (2000)](../../references/bibliography.md#helgaker-jorgensen-olsen-mest)
  (MEST), Section 9.8: the definition, Eq. (9.8.1); positivity, derivative,
  and value at zero, Eqs. (9.8.2)–(9.8.7); the leading term for large
  arguments, Eqs. (9.8.8)–(9.8.10); the Taylor series at zero, Eq. (9.8.11);
  upward and downward recursion, Eqs. (9.8.13)–(9.8.14), with the remark that
  downward recursion is the stable direction for small arguments; the
  relation to the incomplete gamma function, Eqs. (9.8.19)–(9.8.21); the
  error function, Eqs. (9.8.22)–(9.8.24).
- [Boys (1950)](../../references/bibliography.md#boys-1950), Eq. (16): the
  function $F(z)$, which is $F_0(z)$.
- [McMurchie and Davidson (1978)](../../references/bibliography.md#mcmurchie-davidson-1978),
  Eqs. (4.5) and (4.10): the same function and the downward recursion. Their
  evaluation by tabulation and fitted asymptotic series is not used.
- [Loos (2026)](../../references/bibliography.md#loos-2026), Eqs. (5.29)–(5.31).

External equation numbers in parentheses are those of the source and are not
MahoQC IDs.

## Assumptions

$n \ge 0$ is an integer and $w \ge 0$ a real number; where $w$ divides, $w > 0$.
Standard results used: integration by parts, differentiation under the
integral sign for a smooth integrand on a compact interval, the Gaussian
integral, and the concavity of the logarithm. The symbol $\Gamma$ is not used
for the gamma function, because MahoQC reserves it for the two-particle
reduced density matrix; the integrals are written out instead.

## Elementary properties

[`BOY-EQ-002`](../../formulation/integrals/boys-function.md#boy-eq-002) is the
integral of $s^{2n}$ over $[0, 1]$.
[`BOY-EQ-003`](../../formulation/integrals/boys-function.md#boy-eq-003) is
differentiation under the integral sign of
[`BOY-EQ-001`](../../formulation/integrals/boys-function.md#boy-eq-001). The
lower bound of [`BOY-EQ-015`](../../formulation/integrals/boys-function.md#boy-eq-015)
follows from $\exp(-w s^2) \ge \exp(-w)$ on $[0, 1]$, the upper bound from
$\exp(-w s^2) \le 1$, and $F_n \le \mathcal L_n$ from
[`BOY-EQ-107`](#boy-eq-107) below. Integrating
[`BOY-EQ-001`](../../formulation/integrals/boys-function.md#boy-eq-001) by
parts with $s^{2n}$ integrated and $\exp(-w s^2)$ differentiated:

<a id="boy-eq-101"></a>
**Equation `BOY-EQ-101`**

$$
F_n(w) = \left[ \frac{s^{2n+1}}{2n + 1} \exp(-w s^2) \right]_0^1 + \frac{2w}{2n + 1} \int_0^1 s^{2n+2} \exp(-w s^2) \mathrm{d}s = \frac{\exp(-w) + 2w F_{n+1}(w)}{2n + 1},
$$

which is [`BOY-EQ-004`](../../formulation/integrals/boys-function.md#boy-eq-004),
MEST, Eq. (9.8.14), McMurchie and Davidson (1978), Eq. (4.10), and Loos (2026),
Eq. (5.31). Both terms of the numerator are nonnegative.

```text
BOY-TR-001
From: BOY-EQ-001
To: BOY-EQ-101 (= BOY-EQ-004), BOY-EQ-002, BOY-EQ-003, BOY-EQ-015
Using: integration by parts; differentiation under the integral sign
Assumptions: n >= 0 integer, w >= 0
Verification: tools/symbolic/verify_boys.py, CTest symbolic-boys (for
              n <= 30 with symbolic w > 0, exactly: the integration by parts
              at the level of the integrand with its boundary values, the
              derivative of the integrand in w, and BOY-EQ-002 by exact
              integration; for n <= 2 also the exact SymPy integrals;
              BOY-EQ-015 numerically with mpmath at 110 digits on a grid)
```

## Convergent series

Applying [`BOY-EQ-101`](#boy-eq-101) to $F_n$, then to $F_{n+1}$, and so on,
$J$ times, with $f_{n,k}$ of
[`BOY-EQ-006`](../../formulation/integrals/boys-function.md#boy-eq-006):

<a id="boy-eq-102"></a>
**Equation `BOY-EQ-102`**

$$
F_n(w) = \exp(-w) \sum_{k=0}^{J-1} f_{n,k}(w) + \frac{(2w)^{J}}{\prod_{i=0}^{J-1} (2n + 2i + 1)} F_{n+J}(w) .
$$

The step from $J$ to $J + 1$ replaces $F_{n+J}$ by
$(\exp(-w) + 2w F_{n+J+1})/(2n + 2J + 1)$, which adds the term
$\exp(-w) f_{n,J}$ and multiplies the remainder coefficient by
$2w/(2n + 2J + 1)$. By the bounds $\exp(-w)/(2m + 1) \le F_m(w) \le 1/(2m + 1)$
with $m = n + J$, and the definition of $f_{n,J}$, the remainder satisfies

<a id="boy-eq-103"></a>
**Equation `BOY-EQ-103`**

$$
\exp(-w) f_{n,J}(w) \le \frac{(2w)^{J}}{\prod_{i=0}^{J-1} (2n + 2i + 1)} F_{n+J}(w) \le f_{n,J}(w) .
$$

The ratio of consecutive terms is

<a id="boy-eq-104"></a>
**Equation `BOY-EQ-104`**

$$
\frac{f_{n,k+1}(w)}{f_{n,k}(w)} = \frac{2w}{2n + 2k + 3},
$$

which tends to zero as $k$ grows, so $f_{n,J} \to 0$ and, by
[`BOY-EQ-103`](#boy-eq-103), the remainder of [`BOY-EQ-102`](#boy-eq-102)
tends to zero. This proves [`BOY-EQ-005`](../../formulation/integrals/boys-function.md#boy-eq-005)
for every $w \ge 0$. The ratio decreases with $k$; once it is at most one half
for the index $k$, that is, once $4w \le 2n + 2k + 3$, every later ratio is at
most one half as well, and the tail after $f_{n,k}$ is at most
$f_{n,k} (1/2 + 1/4 + \cdots) = f_{n,k}$, which is
[`BOY-EQ-007`](../../formulation/integrals/boys-function.md#boy-eq-007). The
series has positive terms; MEST, Eq. (9.8.11), is the Taylor series with terms
of alternating sign, which is a different series for the same function.

```text
BOY-TR-002
From: BOY-EQ-101, BOY-EQ-015
To: BOY-EQ-005, BOY-EQ-006, BOY-EQ-007
Using: BOY-EQ-102, BOY-EQ-103, BOY-EQ-104
Assumptions: n >= 0 integer, w >= 0
Verification: tools/symbolic/verify_boys.py, CTest symbolic-boys
              (BOY-EQ-102 as an exact identity for J <= 10 with F_m kept
              symbolic and BOY-EQ-101 used as a rewrite rule; BOY-EQ-104
              exactly for k <= 50; BOY-EQ-005 against mpmath quadrature of
              BOY-EQ-001, BOY-EQ-007 and BOY-EQ-103 numerically, at 110
              digits)
```

## Incomplete gamma form

For $w > 0$, the substitution $q = w s^2$, with
$\mathrm{d}s = \mathrm{d}q/(2\sqrt{w q})$ and $s^{2n} = (q/w)^{n}$, gives

<a id="boy-eq-105"></a>
**Equation `BOY-EQ-105`**

$$
F_n(w) = \int_0^{w} \left(\frac{q}{w}\right)^{n} \exp(-q) \frac{\mathrm{d}q}{2\sqrt{w q}} = \frac{1}{2 w^{n + 1/2}} \int_0^{w} \exp(-q) q^{n - 1/2} \mathrm{d}q,
$$

which is [`BOY-EQ-008`](../../formulation/integrals/boys-function.md#boy-eq-008)
and MEST, Eq. (9.8.20). The complete integral is, by the substitution
$q = u^2$ and [`GBS-EQ-101`](../basis/gaussian-basis-functions.md#gbs-eq-101)
with $k = n$ and $p = 1$ (half of the integral over the real line),

<a id="boy-eq-106"></a>
**Equation `BOY-EQ-106`**

$$
\int_0^{\infty} \exp(-q) q^{n - 1/2} \mathrm{d}q = 2 \int_0^{\infty} u^{2n} \exp(-u^2) \mathrm{d}u = \frac{(2n - 1)!!}{2^{n}} \sqrt{\pi} .
$$

Write $U_{c}(w) \equiv \int_w^{\infty} \exp(-q) q^{c - 1} \mathrm{d}q$ for real
$c$ and $w > 0$, and $a \equiv n + 1/2$. Splitting $\int_0^{w}$ in
[`BOY-EQ-105`](#boy-eq-105) as $\int_0^{\infty} - \int_w^{\infty}$ and using
[`BOY-EQ-106`](#boy-eq-106) with $\mathcal L_n$ of
[`BOY-EQ-009`](../../formulation/integrals/boys-function.md#boy-eq-009):

<a id="boy-eq-107"></a>
**Equation `BOY-EQ-107`**

$$
F_n(w) = \mathcal L_n(w) - \frac{U_{a}(w)}{2 w^{a}}, \qquad \mathcal L_n(w) = \frac{1}{2}\sqrt{\frac{\pi}{w}} \frac{(2n - 1)!!}{(2w)^{n}} = \frac{1}{2}\sqrt{\frac{\pi}{w}} \prod_{i=1}^{n} \frac{2i - 1}{2w} .
$$

Since $U_a(w) > 0$, $F_n(w) < \mathcal L_n(w)$. This is MEST, Eqs. (9.8.9) and (9.8.21).

## Asymptotic expansion

Integrating $U_c$ by parts with $\exp(-q)$ integrated:

<a id="boy-eq-108"></a>
**Equation `BOY-EQ-108`**

$$
U_{c}(w) = w^{c - 1} \exp(-w) + (c - 1) U_{c-1}(w) .
$$

Applying [`BOY-EQ-108`](#boy-eq-108) $J$ times, starting from $c = a$:

<a id="boy-eq-109"></a>
**Equation `BOY-EQ-109`**

$$
U_{a}(w) = \exp(-w) \sum_{k=0}^{J-1} \left( \prod_{i=1}^{k} (a - i) \right) w^{a - 1 - k} + \left( \prod_{i=1}^{J} (a - i) \right) U_{a - J}(w) .
$$

Dividing by $2w^{a}$ and using $\prod_{i=1}^{k} (a - i)/w = \prod_{i=1}^{k} (2n + 1 - 2i)/(2w) = c_{n,k}(w)$
of [`BOY-EQ-010`](../../formulation/integrals/boys-function.md#boy-eq-010),
[`BOY-EQ-107`](#boy-eq-107) becomes
[`BOY-EQ-011`](../../formulation/integrals/boys-function.md#boy-eq-011) with the
remainder $\rho_{n,J}(w) = \left(\prod_{i=1}^{J} (a - i)\right) U_{a-J}(w) / (2w^{a})$.
For $J \ge n$, the exponent $a - J - 1 = n - J - 1/2$ is negative, so
$q^{a - J - 1} \le w^{a - J - 1}$ on $[w, \infty)$ and

<a id="boy-eq-110"></a>
**Equation `BOY-EQ-110`**

$$
0 < U_{a-J}(w) \le w^{a - J - 1} \int_w^{\infty} \exp(-q) \mathrm{d}q = w^{a - J - 1} \exp(-w) .
$$

Therefore $\lvert \rho_{n,J}(w) \rvert \le \exp(-w) \lvert c_{n,J}(w) \rvert / (2w)$,
which is [`BOY-EQ-012`](../../formulation/integrals/boys-function.md#boy-eq-012).
The sign of $\rho_{n,J}$ is that of $c_{n,J}$. For $J = n + j$, the first $n$
factors of $c_{n,J}$ are $(2n - 1)/(2w), (2n - 3)/(2w), \ldots, 1/(2w)$ and the
next $j$ are $-1/(2w), -3/(2w), \ldots, -(2j - 1)/(2w)$:

<a id="boy-eq-111"></a>
**Equation `BOY-EQ-111`**

$$
\lvert c_{n,n+j}(w) \rvert = \frac{(2n - 1)!!}{(2w)^{n}} \frac{(2j - 1)!!}{(2w)^{j}} .
$$

Dividing $\exp(-w) \lvert c_{n,n+j} \rvert/(2w)$ by $\mathcal L_n$ of
[`BOY-EQ-107`](#boy-eq-107) cancels $(2n - 1)!!/(2w)^{n}$ and gives $r_j(w)$
of [`BOY-EQ-013`](../../formulation/integrals/boys-function.md#boy-eq-013).

```text
BOY-TR-003
From: BOY-EQ-001
To: BOY-EQ-105 (= BOY-EQ-008), BOY-EQ-107 (= BOY-EQ-009), BOY-EQ-011,
    BOY-EQ-012, BOY-EQ-013
Using: BOY-EQ-106, BOY-EQ-108, BOY-EQ-109, BOY-EQ-110, BOY-EQ-111
Assumptions: n >= 0 integer, w > 0, J >= n
Verification: tools/symbolic/verify_boys.py, CTest symbolic-boys
              (BOY-EQ-105 to BOY-EQ-107 and BOY-EQ-111 exactly; BOY-EQ-108 and
              BOY-EQ-109 as exact SymPy identities with symbolic c, w and
              U_c kept as a function; BOY-EQ-110 to BOY-EQ-013 by mpmath at
              110 digits on a grid of n <= 24, w in (0, 400], j < 60, as
              inequalities with a margin of 10^-90 relative)
```

## Lower bound for large arguments

On $[w, \infty)$, $1 \le q/w$, so
$U_a(w) \le w^{-1} \int_w^{\infty} \exp(-q) q^{a} \mathrm{d}q \le w^{-1} \int_0^{\infty} \exp(-q) q^{a} \mathrm{d}q$.
The last integral equals $a$ times the complete integral of
[`BOY-EQ-106`](#boy-eq-106), by [`BOY-EQ-108`](#boy-eq-108) with $w \to 0$
(integration by parts over $[0, \infty)$, whose boundary terms vanish for
$a > 0$). Hence

<a id="boy-eq-112"></a>
**Equation `BOY-EQ-112`**

$$
\frac{U_a(w)}{2w^{a}} \le \frac{a}{w} \mathcal L_n(w) = \frac{2n + 1}{2w} \mathcal L_n(w),
$$

and by [`BOY-EQ-107`](#boy-eq-107), $F_n(w) \ge \mathcal L_n(w) (1 - (2n + 1)/(2w))$,
which is at least $\mathcal L_n(w)/2$ for $w \ge 2n + 1$: this is
[`BOY-EQ-014`](../../formulation/integrals/boys-function.md#boy-eq-014). With
the upper bound $F_n < \mathcal L_n$, the truncated expansion therefore has a relative
error of at most $2 r_j(w)$ when $w \ge 2n + 1$.

## Existence of a sufficient truncation

For an integer $j \ge 1$, the logarithm is concave, so the trapezoidal sum of
$\ln x$ over the unit intervals of $[1, j]$ does not exceed the integral:
$\sum_{i=1}^{j} \ln i - \frac{1}{2} \ln j \le \int_1^{j} \ln x \mathrm{d}x = j \ln j - j + 1$.
Exponentiating:

<a id="boy-eq-113"></a>
**Equation `BOY-EQ-113`**

$$
j! \le \mathrm{e} \, j^{j + 1/2} \exp(-j) .
$$

Let $w \ge 1$ and $j = \lfloor w \rfloor$, so $1 \le j \le w < j + 1$. Each
factor $(2i - 1)/(2w)$ of $(2j - 1)!!/(2w)^{j}$ is at most $i/w$, so
$(2j - 1)!!/(2w)^{j} \le j!/w^{j} \le j!/j^{j} \le \mathrm{e} \sqrt{j} \exp(-j)$
by [`BOY-EQ-113`](#boy-eq-113), and $\exp(-j) < \mathrm{e} \exp(-w)$. With
$\sqrt{j} \le \sqrt{w}$, $r_j(w)$ of
[`BOY-EQ-013`](../../formulation/integrals/boys-function.md#boy-eq-013) is
bounded by

<a id="boy-eq-114"></a>
**Equation `BOY-EQ-114`**

$$
r_{\lfloor w \rfloor}(w) \le \mathrm{e}^2 \sqrt{w} \exp(-w) \frac{\exp(-w)}{\sqrt{\pi w}} = \frac{\mathrm{e}^2}{\sqrt{\pi}} \exp(-2w) \quad (w \ge 1),
$$

which is [`BOY-EQ-017`](../../formulation/integrals/boys-function.md#boy-eq-017).
It shows that for $w \ge 2n + 1$ some truncation $J = n + j$ with
$j \le \lfloor w \rfloor$ reaches a relative error of at most
$(2\mathrm{e}^2/\sqrt{\pi}) \exp(-2w)$; the design turns this into the
switching rule.

```text
BOY-TR-004
From: BOY-EQ-106, BOY-EQ-107, BOY-EQ-013
To: BOY-EQ-112 (= BOY-EQ-014), BOY-EQ-114 (= BOY-EQ-017)
Using: BOY-EQ-108; BOY-EQ-113 (concavity of the logarithm)
Assumptions: n >= 0 integer; w >= 2n + 1 for BOY-EQ-014; w >= 1 for
             BOY-EQ-017
Verification: tools/symbolic/verify_boys.py, CTest symbolic-boys
              (BOY-EQ-113 exactly in
              integers for j <= 2000 by comparing j! with a rational upper
              bound of e j^(j+1/2) exp(-j); BOY-EQ-014 and BOY-EQ-017 by
              mpmath at 110 digits on a grid, as inequalities)
```

## Order zero

For $w > 0$, the substitution $u = \sqrt{w} s$ in
[`BOY-EQ-001`](../../formulation/integrals/boys-function.md#boy-eq-001) with
$n = 0$ and $\operatorname{erf}(x) = (2/\sqrt{\pi}) \int_0^{x} \exp(-u^2) \mathrm{d}u$
gives

<a id="boy-eq-115"></a>
**Equation `BOY-EQ-115`**

$$
F_0(w) = \frac{1}{\sqrt{w}} \int_0^{\sqrt{w}} \exp(-u^2) \mathrm{d}u = \frac{1}{2}\sqrt{\frac{\pi}{w}} \operatorname{erf}\left(\sqrt{w}\right),
$$

which is [`BOY-EQ-016`](../../formulation/integrals/boys-function.md#boy-eq-016),
MEST, Eq. (9.8.24), Loos (2026), Eq. (5.29), and the function $F$ of Boys
(1950), Eq. (16), written with the error function. MahoQC does not evaluate
$F_0$ this way; the relation provides an independent reference for order
zero through the `erf` of `mahoqc::math` and of `mpmath`.

```text
BOY-TR-005
From: BOY-EQ-001
To: BOY-EQ-115 (= BOY-EQ-016)
Using: substitution
Assumptions: w > 0
Verification: tools/symbolic/verify_boys.py, CTest symbolic-boys
              (exact SymPy integration)
```
