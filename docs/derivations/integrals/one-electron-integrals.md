# Derivation: overlap, kinetic-energy, and nuclear-attraction integrals, and Hermite Coulomb integrals

Status: derivation for milestone M2. The normative results are in
[`molecular-integrals.md`](../../formulation/integrals/molecular-integrals.md):
[`OVL-EQ-002`](../../formulation/integrals/molecular-integrals.md#ovl-eq-002),
[`OVL-EQ-003`](../../formulation/integrals/molecular-integrals.md#ovl-eq-003),
[`KIN-EQ-002`](../../formulation/integrals/molecular-integrals.md#kin-eq-002),
[`KIN-EQ-003`](../../formulation/integrals/molecular-integrals.md#kin-eq-003),
[`HER-EQ-010`](../../formulation/integrals/molecular-integrals.md#her-eq-010)
to [`HER-EQ-013`](../../formulation/integrals/molecular-integrals.md#her-eq-013),
and [`NAI-EQ-002`](../../formulation/integrals/molecular-integrals.md#nai-eq-002).
It builds on [`hermite-gaussians.md`](hermite-gaussians.md). Notation follows
[`notation.md`](../../formulation/notation.md#gaussian-basis-functions-and-integrals).

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`OVL-EQ-101`](#ovl-eq-101) | One-dimensional overlap from the Hermite expansion | [`OVL-EQ-002`](../../formulation/integrals/molecular-integrals.md#ovl-eq-002) |
| [`KIN-EQ-101`](#kin-eq-101) | Second derivative of a one-dimensional Gaussian factor | [`KIN-EQ-101`](#kin-eq-101) |
| [`KIN-EQ-102`](#kin-eq-102) | Laplacian of a primitive as a sum over directions | [`KIN-EQ-003`](../../formulation/integrals/molecular-integrals.md#kin-eq-003) |
| [`KIN-EQ-103`](#kin-eq-103) | Kinetic energy as a gradient product | [`KIN-EQ-103`](#kin-eq-103) |
| [`HER-EQ-151`](#her-eq-151) | Gaussian transform of the inverse distance | [`HER-EQ-151`](#her-eq-151) |
| [`HER-EQ-152`](#her-eq-152) | Potential of a spherical Gaussian at a point | [`HER-EQ-152`](#her-eq-152) |
| [`HER-EQ-153`](#her-eq-153) | First derivative of the Hermite Coulomb integral of zero indices | [`HER-EQ-153`](#her-eq-153) |
| [`HER-EQ-154`](#her-eq-154) | Hermite Coulomb integrals are derivatives | [`HER-EQ-154`](#her-eq-154) |
| [`NAI-EQ-101`](#nai-eq-101) | Potential of a Hermite Gaussian at a point | [`NAI-EQ-101`](#nai-eq-101) |
| [`NAI-EQ-102`](#nai-eq-102) | Primitive nuclear-attraction integral | [`NAI-EQ-002`](../../formulation/integrals/molecular-integrals.md#nai-eq-002) |

## Sources

- [Helgaker, Jørgensen, and Olsen (2000)](../../references/bibliography.md#helgaker-jorgensen-olsen-mest)
  (MEST), Chapter 9: integration of Hermite Gaussians, Eqs. (9.4.11)–(9.4.12);
  one-dimensional differentiated overlaps and the kinetic-energy integral,
  Eqs. (9.3.31) and (9.3.37); the potential of a spherical Gaussian,
  Section 9.7 as used in Eqs. (9.9.5)–(9.9.7); Hermite Coulomb integrals and
  their recurrences, Eqs. (9.9.9) and (9.9.13)–(9.9.20); the Cartesian
  nuclear-attraction integral, Eqs. (9.9.32) and (9.9.34).
- [McMurchie and Davidson (1978)](../../references/bibliography.md#mcmurchie-davidson-1978):
  the overlap, Eqs. (3.3)–(3.4); the nuclear-attraction integral as a
  derivative of the $s$-type integral, Eqs. (3.9)–(3.14); the auxiliary
  integrals and their recursion, Eqs. (4.1)–(4.8).
- [Boys (1950)](../../references/bibliography.md#boys-1950), Eqs. (10), (11),
  (13)–(17): the $s$-type overlap, kinetic-energy, and nuclear-attraction
  integrals, used as special cases.
- [Loos (2026)](../../references/bibliography.md#loos-2026), Eqs. (5.18)–(5.20)
  and (5.23): the $s$-type kinetic-energy and nuclear-attraction integrals and
  the Gaussian transform of $1/r$.

External equation numbers in parentheses are those of the source and are not
MahoQC IDs.

<a id="assumptions"></a>
## Assumptions

[`INT-AS-001`](../../formulation/integrals/molecular-integrals.md#int-as-001)
and [`INT-AS-002`](../../formulation/integrals/molecular-integrals.md#int-as-002).
Standard results used without re-derivation: the Gaussian integral
$\int_{-\infty}^{\infty} \exp(-p u^2) \mathrm{d}u = \sqrt{\pi/p}$ for $p > 0$;
Tonelli's theorem for exchanging integrals of nonnegative functions; and
differentiation under the integral sign when the derivative of the integrand
is bounded, uniformly in the parameter on a bounded interval, by an integrable
function. Every integrand below is a polynomial times a Gaussian, possibly
times $1/\lVert \mathbf r - \mathbf R_C \rVert$, which is integrable in three
dimensions, so the last condition holds.

## Overlap

By [`HER-EQ-003`](../../formulation/integrals/molecular-integrals.md#her-eq-003),
the integrand of [`OVL-EQ-002`](../../formulation/integrals/molecular-integrals.md#ovl-eq-002)
is a finite sum of Hermite Gaussians of exponent $\zeta$. Integrating term by
term with [`HER-EQ-009`](../../formulation/integrals/molecular-integrals.md#her-eq-009),
only $t = 0$ survives:

<a id="ovl-eq-101"></a>
**Equation `OVL-EQ-101`**

$$
s^{x}_{a_x b_x} = \sum_{t=0}^{a_x + b_x} E^{a_x b_x}_{t} \int_{-\infty}^{\infty} \Lambda_{t}(x; \zeta, P_x) \mathrm{d}x = E^{a_x b_x}_{0} \sqrt{\frac{\pi}{\zeta}} .
$$

The primitive $G_a G_b$ is the product of its three directional factors, and
so is the integral over $\mathbf r$; with
[`HER-EQ-008`](../../formulation/integrals/molecular-integrals.md#her-eq-008)
this gives [`OVL-EQ-003`](../../formulation/integrals/molecular-integrals.md#ovl-eq-003).
For $\mathbf a = \mathbf b = \mathbf 0$ the result is
$\Xi_{ab} (\pi/\zeta)^{3/2}$, which is Boys (1950), Eq. (10), with
$\Xi_{ab}$ of [`GPT-EQ-005`](../../formulation/integrals/molecular-integrals.md#gpt-eq-005),
and McMurchie and Davidson (1978), Eq. (3.4).

```text
OVL-TR-001
From: HER-EQ-003, HER-EQ-009
To: OVL-EQ-101 (= OVL-EQ-002), OVL-EQ-003
Using: HER-EQ-008; factorization of the integrand
Assumptions: INT-AS-001
Verification: planned, tools/symbolic/verify_integrals.py (exact SymPy
              integration of the product of two primitives for powers up to 6
              per direction, rational exponents and centers, against
              OVL-EQ-003 with E from the recurrences)
```

## Kinetic energy

Write $x_b = x - R_{b,x}$ and $G^{x}_{b} = x_b^{b_x} \exp(-\xi_b x_b^2)$.
Differentiating twice with the product rule,

<a id="kin-eq-101"></a>
**Equation `KIN-EQ-101`**

$$
\frac{\partial^2 G^{x}_{b}}{\partial x^2} = \left( b_x (b_x - 1) x_b^{b_x - 2} - 2\xi_b (2 b_x + 1) x_b^{b_x} + 4 \xi_b^2 x_b^{b_x + 2} \right) \exp(-\xi_b x_b^2) .
$$

The first derivative is $(b_x x_b^{b_x - 1} - 2\xi_b x_b^{b_x + 1}) \exp(-\xi_b x_b^2)$;
differentiating again gives $b_x (b_x - 1) x_b^{b_x - 2} - 2\xi_b (b_x + 1) x_b^{b_x}$
from the polynomial and $-2\xi_b x_b (b_x x_b^{b_x - 1} - 2\xi_b x_b^{b_x + 1})$
from the exponential, whose sum is the bracket. For $b_x \le 1$ the first term
vanishes, so no negative power occurs. Multiplying by $G^{x}_{a}$ and
integrating, each term is a one-dimensional overlap of
[`OVL-EQ-002`](../../formulation/integrals/molecular-integrals.md#ovl-eq-002)
with the power of the second Gaussian changed by $-2$, $0$, or $+2$, which is
[`KIN-EQ-002`](../../formulation/integrals/molecular-integrals.md#kin-eq-002).
The Laplacian of the product $G_b = G^{x}_{b} G^{y}_{b} G^{z}_{b}$ is

<a id="kin-eq-102"></a>
**Equation `KIN-EQ-102`**

$$
\nabla^2 G_b = \frac{\partial^2 G^{x}_{b}}{\partial x^2} G^{y}_{b} G^{z}_{b} + G^{x}_{b} \frac{\partial^2 G^{y}_{b}}{\partial y^2} G^{z}_{b} + G^{x}_{b} G^{y}_{b} \frac{\partial^2 G^{z}_{b}}{\partial z^2},
$$

and the integral of $G_a$ times each term factorizes into one
second-derivative integral and two overlaps, which is
[`KIN-EQ-003`](../../formulation/integrals/molecular-integrals.md#kin-eq-003).
It agrees with MEST, Eqs. (9.3.31) and (9.3.37), where the second derivative
acts on the first Gaussian instead of the second; the two forms are equal by
[`KIN-EQ-103`](#kin-eq-103). For $s$ functions, $d^{x}_{00} = -2\xi_b s^{x}_{00} + 4\xi_b^2 s^{x}_{02}$
with $s^{x}_{02} = (X_{Pb}^2 + 1/(2\zeta)) s^{x}_{00}$, and summing the three
directions reproduces Boys (1950), Eq. (11), and Loos (2026), Eq. (5.19).

Integrating by parts in each direction, with boundary terms that vanish
because the functions decay as Gaussians,

<a id="kin-eq-103"></a>
**Equation `KIN-EQ-103`**

$$
\int G_a \left(-\frac{1}{2}\nabla^2\right) G_b \mathrm{d}\mathbf r = \frac{1}{2} \int \nabla G_a \cdot \nabla G_b \mathrm{d}\mathbf r = \int G_b \left(-\frac{1}{2}\nabla^2\right) G_a \mathrm{d}\mathbf r .
$$

Hence the kinetic-energy matrix $T_{\mu\nu}$ of real functions is symmetric,
and $\sum_{\mu} \sum_{\nu} c_{\mu} c_{\nu} T_{\mu\nu} = \frac{1}{2} \int \lVert \nabla \sum_{\mu} c_{\mu} \phi_{\mu} \rVert^2 \mathrm{d}\mathbf r \ge 0$
for real $c_{\mu}$: it is positive semidefinite, and positive definite when the
functions are linearly independent, since a nonzero square-integrable
function with zero gradient does not exist.

```text
KIN-TR-001
From: KIN-EQ-101, OVL-EQ-002
To: KIN-EQ-002, KIN-EQ-102 (= KIN-EQ-003)
Using: product rule; factorization
Assumptions: INT-AS-001, INT-AS-002
Verification: planned, tools/symbolic/verify_integrals.py (exact SymPy
              differentiation and integration for powers up to 6 per
              direction; symmetry KIN-EQ-103 checked exactly on the same
              cases)
```

## Hermite Coulomb integrals

For $r > 0$, the substitution $u = q r$ in the Gaussian integral gives the
Gaussian transform of the inverse distance, with $q$ a dummy variable:

<a id="her-eq-151"></a>
**Equation `HER-EQ-151`**

$$
\frac{1}{r} = \frac{2}{\sqrt{\pi}} \int_0^{\infty} \exp(-q^2 r^2) \mathrm{d}q .
$$

This is Loos (2026), Eq. (5.23). Let $\varpi > 0$ and
$\mathbf X = \mathbf P - \mathbf R_C$. Inserting
[`HER-EQ-151`](#her-eq-151) with $r = \lVert \mathbf r - \mathbf R_C \rVert$,
exchanging the integrals (the integrand is positive), and applying the
Gaussian product rule [`GPT-EQ-102`](hermite-gaussians.md#gpt-eq-102) to the
exponents $\varpi$ and $q^2$, the integral over $\mathbf r$ is
$(\pi/(\varpi + q^2))^{3/2} \exp(-\varpi q^2 \lVert \mathbf X \rVert^2 / (\varpi + q^2))$.
The substitution $s^2 = q^2/(\varpi + q^2)$, which maps $q \in [0, \infty)$ onto
$s \in [0, 1)$ with $\varpi + q^2 = \varpi/(1 - s^2)$ and
$\mathrm{d}q = \sqrt{\varpi} (1 - s^2)^{-3/2} \mathrm{d}s$, cancels every power
of $1 - s^2$:

<a id="her-eq-152"></a>
**Equation `HER-EQ-152`**

$$
\int \frac{\exp\left(-\varpi \lVert \mathbf r - \mathbf P \rVert^2\right)}{\lVert \mathbf r - \mathbf R_C \rVert} \mathrm{d}\mathbf r = \frac{2}{\sqrt{\pi}} \frac{\pi^{3/2}}{\varpi} \int_0^1 \exp\left(-\varpi \lVert \mathbf X \rVert^2 s^2\right) \mathrm{d}s = \frac{2\pi}{\varpi} F_0\left(\varpi \lVert \mathbf X \rVert^2\right) .
$$

This is the integral of Boys (1950), Eq. (17), without its prefactor, of
McMurchie and Davidson (1978), Eq. (3.10), and of Loos (2026), Eq. (5.20).
By [`HER-EQ-010`](../../formulation/integrals/molecular-integrals.md#her-eq-010)
its right-hand side is $(2\pi/\varpi) \mathcal R^{(0)}_{000}(\varpi, \mathbf X)$.

Now let $\mathcal R^{(n)}_{000}(\varpi, \mathbf X) = (-2\varpi)^{n} F_n(\varpi \lVert \mathbf X \rVert^2)$
as a function of $\mathbf X$ at fixed $\varpi$. By the chain rule and
[`BOY-EQ-003`](../../formulation/integrals/boys-function.md#boy-eq-003),
$\partial F_n(\varpi \lVert \mathbf X \rVert^2)/\partial X = -2\varpi X F_{n+1}(\varpi \lVert \mathbf X \rVert^2)$,
so

<a id="her-eq-153"></a>
**Equation `HER-EQ-153`**

$$
\frac{\partial}{\partial X} \mathcal R^{(n)}_{000} = X \mathcal R^{(n+1)}_{000},
$$

and likewise for $Y$ and $Z$. For a smooth $f$, the Leibniz rule gives
$\partial_X^{t} (X f) = X \partial_X^{t} f + t \partial_X^{t-1} f$, since the
second derivative of $X$ vanishes. Let $D^{(n)}_{tuv} \equiv \partial_X^{t} \partial_Y^{u} \partial_Z^{v} \mathcal R^{(n)}_{000}$.
Applying $\partial_X^{t} \partial_Y^{u} \partial_Z^{v}$ to
[`HER-EQ-153`](#her-eq-153) and moving the derivatives in $Y$ and $Z$ past $X$,
$D^{(n)}_{t+1,u,v} = t D^{(n+1)}_{t-1,u,v} + X D^{(n+1)}_{tuv}$, which is the
recurrence [`HER-EQ-011`](../../formulation/integrals/molecular-integrals.md#her-eq-011);
the same argument in $Y$ and $Z$ gives
[`HER-EQ-012`](../../formulation/integrals/molecular-integrals.md#her-eq-012) and
[`HER-EQ-013`](../../formulation/integrals/molecular-integrals.md#her-eq-013).
Each recurrence expresses an integral of total index $t + u + v + 1$ by
integrals of total index at most $t + u + v$, and the $D^{(n)}_{tuv}$ satisfy
all three with the same starting values. By induction on $t + u + v$, every
value produced by the recurrences, in whatever order they are applied, equals
the derivative:

<a id="her-eq-154"></a>
**Equation `HER-EQ-154`**

$$
\mathcal R^{(n)}_{tuv}(\varpi, \mathbf X) = \frac{\partial^{t + u + v}}{\partial X^{t} \partial Y^{u} \partial Z^{v}} \mathcal R^{(n)}_{000}(\varpi, \mathbf X) .
$$

For $n = 0$ this is the Hermite Coulomb integral $R_{tuv}$ of MEST,
Eq. (9.9.9), and $R_{NLM}$ of McMurchie and Davidson (1978), Eq. (3.13) with
Eq. (4.1); the intermediate orders are MEST, Eqs. (9.9.13)–(9.9.14), and
McMurchie and Davidson (1978), Eq. (4.4), and the recurrences are MEST,
Eqs. (9.9.18)–(9.9.20), and McMurchie and Davidson (1978), Eqs. (4.6)–(4.8).
Each step raises the order $n$ by one, so $\mathcal R^{(0)}_{tuv}$ with
$t + u + v \le L$ requires $F_n$ for $n \le L$.

```text
HER-TR-004
From: HER-EQ-151
To: HER-EQ-152
Using: GPT-EQ-102; Gaussian integral; substitution s^2 = q^2/(varpi + q^2)
Assumptions: varpi > 0; Tonelli
Verification: planned, tools/symbolic/verify_integrals.py (the substitution
              step as an exact SymPy identity of integrands; the result
              against mpmath quadrature of the left-hand side in spherical
              coordinates about R_C, 50 digits)

HER-TR-005
From: HER-EQ-010, BOY-EQ-003
To: HER-EQ-153, HER-EQ-154 (justifying HER-EQ-011 to HER-EQ-013)
Using: chain rule; Leibniz rule; induction on t + u + v
Assumptions: varpi > 0; n, t, u, v >= 0 integers
Verification: planned, tools/symbolic/verify_integrals.py (for t + u + v <= 12,
              the recurrence values in all three orders of application equal
              the SymPy derivatives of (-2 varpi)^n F_n(varpi |X|^2), with F_n
              kept as an undefined function obeying BOY-EQ-003)
```

## Nuclear attraction

By [`HER-EQ-001`](../../formulation/integrals/molecular-integrals.md#her-eq-001)
and [`HER-EQ-002`](../../formulation/integrals/molecular-integrals.md#her-eq-002),
$\Lambda_{tuv}(\mathbf r; \zeta, \mathbf P)$ is the derivative of
$\exp(-\zeta \lVert \mathbf r - \mathbf P \rVert^2)$ with respect to $P_x$, $P_y$,
$P_z$. Differentiating [`HER-EQ-152`](#her-eq-152) under the integral sign
(permitted by the assumptions above), and noting that the derivative with
respect to $P_x$ of a function of $\mathbf X = \mathbf P - \mathbf R_C$ is its
derivative with respect to $X$, [`HER-EQ-154`](#her-eq-154) gives

<a id="nai-eq-101"></a>
**Equation `NAI-EQ-101`**

$$
\int \frac{\Lambda_{tuv}(\mathbf r; \zeta, \mathbf P)}{\lVert \mathbf r - \mathbf R_C \rVert} \mathrm{d}\mathbf r = \frac{2\pi}{\zeta} \mathcal R^{(0)}_{tuv}(\zeta, \mathbf P - \mathbf R_C) .
$$

Expanding $G_a G_b$ by [`HER-EQ-008`](../../formulation/integrals/molecular-integrals.md#her-eq-008),
integrating term by term with [`NAI-EQ-101`](#nai-eq-101), multiplying by
$-Z_C$, and summing over the nuclei:

<a id="nai-eq-102"></a>
**Equation `NAI-EQ-102`**

$$
[\mathbf a | \hat V | \mathbf b] = -\sum_{C=1}^{N_{\mathrm{nuc}}} Z_C \sum_{t=0}^{a_x + b_x} \sum_{u=0}^{a_y + b_y} \sum_{v=0}^{a_z + b_z} E^{\mathbf a \mathbf b}_{tuv} \frac{2\pi}{\zeta} \mathcal R^{(0)}_{tuv}(\zeta, \mathbf X_{PC}),
$$

which is [`NAI-EQ-002`](../../formulation/integrals/molecular-integrals.md#nai-eq-002).
It agrees with MEST, Eqs. (9.9.32) and (9.9.34), and McMurchie and Davidson
(1978), Eq. (3.14). The orders of the Boys function needed are
$0, \ldots, \ell_a + \ell_b$. When $\mathbf R_C = \mathbf P$, $\mathbf X_{PC} = \mathbf 0$
and $\mathcal R^{(0)}_{tuv}$ is finite: $F_n(0) = 1/(2n + 1)$
([`BOY-EQ-002`](../../formulation/integrals/boys-function.md#boy-eq-002)), and
the recurrences then give zero for every odd $t$, $u$, or $v$.

```text
NAI-TR-001
From: HER-EQ-152, HER-EQ-154, HER-EQ-008
To: NAI-EQ-101, NAI-EQ-102 (= NAI-EQ-002)
Using: differentiation under the integral sign; linearity
Assumptions: INT-AS-001, INT-AS-002
Verification: planned, tools/symbolic/verify_integrals.py and the oracle of
              verification/integrals.md (independent route: HER-EQ-151 with
              exact one-dimensional Gaussian moments and mpmath quadrature
              over q; a drafting check agreed to 1.7e-39 relative, see the
              notes)
```

## Properties used in verification

- The overlap and kinetic-energy matrices of real functions are symmetric;
  the overlap matrix is a Gram matrix and is positive definite for linearly
  independent functions, and so is the kinetic-energy matrix
  ([`KIN-EQ-103`](#kin-eq-103)).
- The nuclear-attraction integral of a single primitive pair is negative for
  $\mathbf a = \mathbf b$ and the same center, since the integrand
  $G_a^2/\lVert \mathbf r - \mathbf R_C \rVert$ is positive.
- Every integral is invariant under a common translation of all centers and
  nuclei, and changes by the corresponding orthogonal transformation of the
  Cartesian components under a common rotation; for a rotation by a multiple
  of 90 degrees about a coordinate axis, Cartesian components map to
  Cartesian components with signs.
- For $\mathbf a = \mathbf b = \mathbf 0$ the integrals reduce to the closed
  forms of Boys (1950), Eqs. (10), (11), and (17).
