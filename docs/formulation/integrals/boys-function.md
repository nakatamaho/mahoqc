# The Boys function

**Status: normative** for milestone M2. This document defines the Boys function
and the identities on which its evaluation in MahoQC rests: the downward
recursion, the convergent series, and the asymptotic expansion with its
remainder bound (owner decision 6 of 2026-12-08). The evaluation algorithm, its
switching rule, and its error analysis per scalar type are in
[`integrals.md`](../../design/integrals.md#boys-function); the derivations are
in [`boys-function.md`](../../derivations/integrals/boys-function.md). Notation
follows [`notation.md`](../notation.md#gaussian-basis-functions-and-integrals).

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`BOY-EQ-001`](#boy-eq-001) | Definition of the Boys function | [`BOY-EQ-001`](#boy-eq-001) |
| [`BOY-EQ-002`](#boy-eq-002) | Value at zero argument | [`BOY-EQ-002`](#boy-eq-002) |
| [`BOY-EQ-003`](#boy-eq-003) | Derivative with respect to the argument | [`BOY-EQ-003`](#boy-eq-003) |
| [`BOY-EQ-004`](#boy-eq-004) | Downward recursion | [`BOY-EQ-004`](#boy-eq-004) |
| [`BOY-EQ-005`](#boy-eq-005) | Convergent series with positive terms | [`BOY-EQ-005`](#boy-eq-005) |
| [`BOY-EQ-006`](#boy-eq-006) | Terms of the series | [`BOY-EQ-006`](#boy-eq-006) |
| [`BOY-EQ-007`](#boy-eq-007) | Tail bound of the series | [`BOY-EQ-007`](#boy-eq-007) |
| [`BOY-EQ-008`](#boy-eq-008) | Relation to the lower incomplete gamma function | [`BOY-EQ-008`](#boy-eq-008) |
| [`BOY-EQ-009`](#boy-eq-009) | Leading term for large argument | [`BOY-EQ-009`](#boy-eq-009) |
| [`BOY-EQ-010`](#boy-eq-010) | Coefficients of the asymptotic expansion | [`BOY-EQ-010`](#boy-eq-010) |
| [`BOY-EQ-011`](#boy-eq-011) | Asymptotic expansion with remainder | [`BOY-EQ-011`](#boy-eq-011) |
| [`BOY-EQ-012`](#boy-eq-012) | Bound of the remainder | [`BOY-EQ-012`](#boy-eq-012) |
| [`BOY-EQ-013`](#boy-eq-013) | Remainder relative to the leading term | [`BOY-EQ-013`](#boy-eq-013) |
| [`BOY-EQ-014`](#boy-eq-014) | Lower bound by half the leading term | [`BOY-EQ-014`](#boy-eq-014) |
| [`BOY-EQ-015`](#boy-eq-015) | Bounds of the Boys function | [`BOY-EQ-015`](#boy-eq-015) |
| [`BOY-EQ-016`](#boy-eq-016) | Order zero through the error function | [`BOY-EQ-016`](#boy-eq-016) |
| [`BOY-EQ-017`](#boy-eq-017) | Remainder bound at the truncation $j = \lfloor w \rfloor$ | [`BOY-EQ-017`](#boy-eq-017) |

## Definition

For an integer order $n \ge 0$ and a real argument $w \ge 0$, the Boys function
is

<a id="boy-eq-001"></a>
**Equation `BOY-EQ-001`**

$$
F_n(w) \equiv \int_0^1 s^{2n} \exp(-w s^2) \mathrm{d}s .
$$

This is the definition of
[Helgaker, Jørgensen, and Olsen (2000)](../../references/bibliography.md#helgaker-jorgensen-olsen-mest),
Eq. (9.8.1). [Boys (1950)](../../references/bibliography.md#boys-1950),
Eq. (16), defines $F(z) = z^{-1/2} \int_0^{\sqrt z} \exp(-u^2) \mathrm{d}u$, which
is $F_0(z)$. The variable $s$ is a dummy integration variable.

## Elementary properties

<a id="boy-eq-002"></a>
**Equation `BOY-EQ-002`**

$$
F_n(0) = \frac{1}{2n + 1},
$$

<a id="boy-eq-003"></a>
**Equation `BOY-EQ-003`**

$$
\frac{\mathrm{d} F_n(w)}{\mathrm{d} w} = -F_{n+1}(w),
$$

<a id="boy-eq-004"></a>
**Equation `BOY-EQ-004`**

$$
F_n(w) = \frac{2w F_{n+1}(w) + \exp(-w)}{2n + 1} .
$$

Every term on the right-hand side of [`BOY-EQ-004`](#boy-eq-004) is
nonnegative for $w \ge 0$. The function is bounded by

<a id="boy-eq-015"></a>
**Equation `BOY-EQ-015`**

$$
\frac{\exp(-w)}{2n + 1} \le F_n(w) \le \frac{1}{2n + 1}, \qquad F_n(w) \le \mathcal L_n(w) \quad (w > 0),
$$

with $\mathcal L_n$ of [`BOY-EQ-009`](#boy-eq-009). For order zero, with the error
function $\operatorname{erf}$,

<a id="boy-eq-016"></a>
**Equation `BOY-EQ-016`**

$$
F_0(w) = \frac{1}{2}\sqrt{\frac{\pi}{w}} \operatorname{erf}\left(\sqrt{w}\right) \quad (w > 0) .
$$

## Convergent series

For every $w \ge 0$,

<a id="boy-eq-005"></a>
**Equation `BOY-EQ-005`**

$$
F_n(w) = \exp(-w) \sum_{k=0}^{\infty} f_{n,k}(w),
$$

with the positive terms

<a id="boy-eq-006"></a>
**Equation `BOY-EQ-006`**

$$
f_{n,k}(w) \equiv \frac{(2w)^{k}}{\prod_{i=0}^{k} (2n + 2i + 1)}, \qquad f_{n,0} = \frac{1}{2n + 1}, \qquad f_{n,k} = f_{n,k-1} \frac{2w}{2n + 2k + 1} .
$$

The series converges for every $w$. Once the ratio of consecutive terms is at
most one half, the tail is bounded by the last term:

<a id="boy-eq-007"></a>
**Equation `BOY-EQ-007`**

$$
\sum_{i=k+1}^{\infty} f_{n,i}(w) \le f_{n,k}(w) \quad \text{if} \quad 4w \le 2n + 2k + 3 .
$$

## Asymptotic expansion

In terms of the lower incomplete gamma integral, written out because MahoQC
reserves the symbol $\gamma$ for the one-particle reduced density matrix, for
$w > 0$,

<a id="boy-eq-008"></a>
**Equation `BOY-EQ-008`**

$$
F_n(w) = \frac{1}{2 w^{n + 1/2}} \int_0^{w} \exp(-q) q^{n - 1/2} \mathrm{d}q .
$$

The variable $q$ is a dummy integration variable. The leading term for large
$w$ is

<a id="boy-eq-009"></a>
**Equation `BOY-EQ-009`**

$$
\mathcal L_n(w) \equiv \frac{1}{2 w^{n + 1/2}} \int_0^{\infty} \exp(-q) q^{n - 1/2} \mathrm{d}q = \frac{1}{2}\sqrt{\frac{\pi}{w}} \prod_{i=1}^{n} \frac{2i - 1}{2w} .
$$

The complete integral is written out instead of the gamma function at
$n + 1/2$, because MahoQC reserves $\Gamma$ for the two-particle reduced
density matrix ([`notation.md`](../notation.md), "Matrix notation").

Let

<a id="boy-eq-010"></a>
**Equation `BOY-EQ-010`**

$$
c_{n,0}(w) \equiv 1, \qquad c_{n,k}(w) \equiv \prod_{i=1}^{k} \frac{2n + 1 - 2i}{2w} \quad (k \ge 1) .
$$

For every integer $J \ge 0$ and $w > 0$,

<a id="boy-eq-011"></a>
**Equation `BOY-EQ-011`**

$$
F_n(w) = \mathcal L_n(w) - \frac{\exp(-w)}{2w} \sum_{k=0}^{J-1} c_{n,k}(w) - \rho_{n,J}(w),
$$

where the remainder satisfies, for $J \ge n$,

<a id="boy-eq-012"></a>
**Equation `BOY-EQ-012`**

$$
\lvert \rho_{n,J}(w) \rvert \le \frac{\exp(-w)}{2w} \lvert c_{n,J}(w) \rvert .
$$

For $J = n + j$ with $j \ge 0$, relative to the leading term,

<a id="boy-eq-013"></a>
**Equation `BOY-EQ-013`**

$$
\frac{\lvert \rho_{n,n+j}(w) \rvert}{\mathcal L_n(w)} \le r_j(w) \equiv \frac{(2j - 1)!!}{(2w)^{j}} \frac{\exp(-w)}{\sqrt{\pi w}},
$$

a bound that does not depend on $n$. Finally, for $w \ge 2n + 1$ the function is
at least half its leading term:

<a id="boy-eq-014"></a>
**Equation `BOY-EQ-014`**

$$
F_n(w) \ge \frac{1}{2} \mathcal L_n(w) \quad \text{for} \quad w \ge 2n + 1 .
$$

[`BOY-EQ-013`](#boy-eq-013) and [`BOY-EQ-014`](#boy-eq-014) together bound the
relative error of the truncated expansion by $2 r_j(w)$ for $w \ge 2n + 1$.
A truncation that makes this small exists once $w$ is large enough: with
$\mathrm{e}$ Euler's number,

<a id="boy-eq-017"></a>
**Equation `BOY-EQ-017`**

$$
r_{\lfloor w \rfloor}(w) \le \frac{\mathrm{e}^2}{\sqrt{\pi}} \exp(-2w) \quad \text{for} \quad w \ge 1 .
$$

These three results are the basis of the switching rule in the design.

## Scope

The identities hold for every order $n \ge 0$. Integrals of total angular
momentum $L = \ell_a + \ell_b + \ell_c + \ell_d$ need orders $0 \le n \le L$; for
the verification limit $\ell \le 6$ (owner decision 1) that is $n \le 24$.
