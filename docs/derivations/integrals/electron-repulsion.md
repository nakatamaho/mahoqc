# Derivation: electron-repulsion integrals in McMurchie–Davidson form

Status: derivation for milestone M2. The normative results are
[`ERI-EQ-001`](../../formulation/integrals/molecular-integrals.md#eri-eq-001)
to [`ERI-EQ-005`](../../formulation/integrals/molecular-integrals.md#eri-eq-005)
in [`molecular-integrals.md`](../../formulation/integrals/molecular-integrals.md).
It builds on [`hermite-gaussians.md`](hermite-gaussians.md) and
[`one-electron-integrals.md`](one-electron-integrals.md). Notation follows
[`notation.md`](../../formulation/notation.md#gaussian-basis-functions-and-integrals).

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`ERI-EQ-101`](#eri-eq-101) | Repulsion of two spherical Gaussians as a transform integral | [`ERI-EQ-101`](#eri-eq-101) |
| [`ERI-EQ-102`](#eri-eq-102) | Exponent and prefactor after both spatial integrations | [`ERI-EQ-102`](#eri-eq-102) |
| [`ERI-EQ-103`](#eri-eq-103) | Repulsion of two spherical Gaussians | [`ERI-EQ-103`](#eri-eq-103) |
| [`ERI-EQ-104`](#eri-eq-104) | Repulsion of two Hermite Gaussians | [`ERI-EQ-104`](#eri-eq-104) |
| [`ERI-EQ-105`](#eri-eq-105) | Primitive electron-repulsion integral | [`ERI-EQ-004`](../../formulation/integrals/molecular-integrals.md#eri-eq-004) |
| [`ERI-EQ-106`](#eri-eq-106) | Exchange of the two electrons | [`ERI-EQ-005`](../../formulation/integrals/molecular-integrals.md#eri-eq-005) |
| [`ERI-EQ-107`](#eri-eq-107) | Gaussian kernel as an integral of products | [`ERI-EQ-107`](#eri-eq-107) |
| [`ERI-EQ-108`](#eri-eq-108) | Nonnegativity of the self-repulsion of a real distribution | [`ERI-EQ-108`](#eri-eq-108) |
| [`ERI-EQ-109`](#eri-eq-109) | Rounded products keep the order of their factors | [`ERI-EQ-007`](../../formulation/integrals/molecular-integrals.md#eri-eq-007) |
| [`ERI-EQ-110`](#eri-eq-110) | A zero term does not change a sum of admissible terms | [`ERI-EQ-110`](#eri-eq-110) |

## Sources

- [Helgaker, Jørgensen, and Olsen (2000)](../../references/bibliography.md#helgaker-jorgensen-olsen-mest)
  (MEST), Chapter 9: two-electron Hermite Coulomb integrals,
  Eqs. (9.9.2), (9.9.4), (9.9.6), (9.9.8), and (9.9.11); the Cartesian
  repulsion integral, Eq. (9.9.33), with Eqs. (9.9.28)–(9.9.31).
- [McMurchie and Davidson (1978)](../../references/bibliography.md#mcmurchie-davidson-1978),
  Eqs. (3.29)–(3.34): the repulsion integral as a derivative of the $s$-type
  integral, with the sign $(-1)^{N' + L' + M'}$.
- [Boys (1950)](../../references/bibliography.md#boys-1950), Eqs. (18)–(26):
  the repulsion of two spherical Gaussians and of four $s$ Gaussians.
- [Loos (2026)](../../references/bibliography.md#loos-2026), Eqs. (5.21)–(5.28):
  the $s$-type integral by the Gaussian transform, and the reduced exponent
  $\vartheta$, Eq. (5.25).

External equation numbers in parentheses are those of the source and are not
MahoQC IDs.

## Assumptions

[`INT-AS-001`](../../formulation/integrals/molecular-integrals.md#int-as-001)
and [`INT-AS-002`](../../formulation/integrals/molecular-integrals.md#int-as-002),
with the standard results listed in
[`one-electron-integrals.md`](one-electron-integrals.md#assumptions). The
integrand $\lVert \mathbf r_1 - \mathbf r_2 \rVert^{-1}$ is integrable against
Gaussians in six dimensions, so the same differentiation argument applies.

## Two spherical Gaussians

Let $\zeta, \eta > 0$, $\vartheta = \zeta\eta/(\zeta + \eta)$
([`ERI-EQ-003`](../../formulation/integrals/molecular-integrals.md#eri-eq-003)),
and $\mathbf X = \mathbf P - \mathbf Q$. Inserting
[`HER-EQ-151`](one-electron-integrals.md#her-eq-151) for
$1/\lVert \mathbf r_1 - \mathbf r_2 \rVert$ and exchanging the integrals of the
positive integrand,

<a id="eri-eq-101"></a>
**Equation `ERI-EQ-101`**

$$
\iint \frac{\exp\left(-\zeta \lVert \mathbf r_1 - \mathbf P \rVert^2\right) \exp\left(-\eta \lVert \mathbf r_2 - \mathbf Q \rVert^2\right)}{\lVert \mathbf r_1 - \mathbf r_2 \rVert} \mathrm{d}\mathbf r_1 \mathrm{d}\mathbf r_2 = \frac{2}{\sqrt{\pi}} \int_0^{\infty} \iint \exp\left(-\zeta \lVert \mathbf r_1 - \mathbf P \rVert^2 - q^2 \lVert \mathbf r_1 - \mathbf r_2 \rVert^2 - \eta \lVert \mathbf r_2 - \mathbf Q \rVert^2\right) \mathrm{d}\mathbf r_1 \mathrm{d}\mathbf r_2 \mathrm{d}q .
$$

The integral over $\mathbf r_1$ is, by the Gaussian product rule
[`GPT-EQ-102`](hermite-gaussians.md#gpt-eq-102) and the Gaussian integral,
$(\pi/(\zeta + q^2))^{3/2} \exp(-\mathcal E_q \lVert \mathbf r_2 - \mathbf P \rVert^2)$
with the local abbreviation $\mathcal E_q \equiv \zeta q^2/(\zeta + q^2)$. The
integral over $\mathbf r_2$ is then
$(\pi/(\eta + \mathcal E_q))^{3/2} \exp(-\eta \mathcal E_q \lVert \mathbf X \rVert^2/(\eta + \mathcal E_q))$.
Since $(\zeta + q^2)(\eta + \mathcal E_q) = \zeta\eta + (\zeta + \eta) q^2 = (\zeta + \eta)(\vartheta + q^2)$
and $\eta \mathcal E_q (\zeta + q^2) = \zeta \eta q^2$, the integrand of the
$q$ integral is

<a id="eri-eq-102"></a>
**Equation `ERI-EQ-102`**

$$
\left(\frac{\pi}{\zeta + q^2}\right)^{3/2} \left(\frac{\pi}{\eta + \mathcal E_q}\right)^{3/2} \exp\left(-\frac{\eta \mathcal E_q}{\eta + \mathcal E_q} \lVert \mathbf X \rVert^2\right) = \frac{\pi^3}{(\zeta + \eta)^{3/2} (\vartheta + q^2)^{3/2}} \exp\left(-\frac{\vartheta q^2}{\vartheta + q^2} \lVert \mathbf X \rVert^2\right) .
$$

The substitution $s^2 = q^2/(\vartheta + q^2)$, with
$\vartheta + q^2 = \vartheta/(1 - s^2)$ and
$\mathrm{d}q = \sqrt{\vartheta} (1 - s^2)^{-3/2} \mathrm{d}s$, turns the $q$
integral of [`ERI-EQ-102`](#eri-eq-102) into
$\pi^3 (\zeta + \eta)^{-3/2} \vartheta^{-1} \int_0^1 \exp(-\vartheta \lVert \mathbf X \rVert^2 s^2) \mathrm{d}s$.
With the factor $2/\sqrt{\pi}$ and $(\zeta + \eta)^{3/2} \vartheta = \zeta \eta \sqrt{\zeta + \eta}$,

<a id="eri-eq-103"></a>
**Equation `ERI-EQ-103`**

$$
\iint \frac{\exp\left(-\zeta \lVert \mathbf r_1 - \mathbf P \rVert^2\right) \exp\left(-\eta \lVert \mathbf r_2 - \mathbf Q \rVert^2\right)}{\lVert \mathbf r_1 - \mathbf r_2 \rVert} \mathrm{d}\mathbf r_1 \mathrm{d}\mathbf r_2 = \frac{2\pi^{5/2}}{\zeta \eta \sqrt{\zeta + \eta}} F_0\left(\vartheta \lVert \mathbf P - \mathbf Q \rVert^2\right) .
$$

Multiplied by $\Xi_{ab} \Xi_{cd}$, this is Boys (1950), Eq. (26), for four $s$
Gaussians, and the result of Loos (2026), Eq. (5.27). By
[`HER-EQ-010`](../../formulation/integrals/molecular-integrals.md#her-eq-010)
its right-hand side is
$(2\pi^{5/2}/(\zeta\eta\sqrt{\zeta + \eta})) \mathcal R^{(0)}_{000}(\vartheta, \mathbf X)$.

```text
ERI-TR-001
From: HER-EQ-151
To: ERI-EQ-101, ERI-EQ-102, ERI-EQ-103
Using: GPT-EQ-102; Gaussian integral; substitution s^2 = q^2/(vartheta + q^2)
Assumptions: zeta > 0, eta > 0; Tonelli
Verification: tools/symbolic/verify_integrals.py (the two
              simplifications of ERI-EQ-102 and the substitution as exact
              SymPy identities with positive symbols; ERI-EQ-103 against
              Boys (1950), Eq. (26), which it equals symbolically)
```

## Hermite Gaussians and Cartesian Gaussians

The Hermite Gaussians $\Lambda_{tuv}(\mathbf r_1; \zeta, \mathbf P)$ and
$\Lambda_{t'u'v'}(\mathbf r_2; \eta, \mathbf Q)$ are derivatives of the two
spherical Gaussians with respect to $\mathbf P$ and $\mathbf Q$
([`HER-EQ-001`](../../formulation/integrals/molecular-integrals.md#her-eq-001)).
Differentiating [`ERI-EQ-103`](#eri-eq-103) under the integral sign, the right-hand side
depends on the centers only through $\mathbf X = \mathbf P - \mathbf Q$, and
$\vartheta$ does not depend on them; so a derivative with respect to $P_x$ is
one with respect to $X$, and a derivative with respect to $Q_x$ is minus one
with respect to $X$. By [`HER-EQ-154`](one-electron-integrals.md#her-eq-154),

<a id="eri-eq-104"></a>
**Equation `ERI-EQ-104`**

$$
\iint \frac{\Lambda_{tuv}(\mathbf r_1; \zeta, \mathbf P) \Lambda_{t'u'v'}(\mathbf r_2; \eta, \mathbf Q)}{\lVert \mathbf r_1 - \mathbf r_2 \rVert} \mathrm{d}\mathbf r_1 \mathrm{d}\mathbf r_2 = \frac{2\pi^{5/2}}{\zeta \eta \sqrt{\zeta + \eta}} (-1)^{t' + u' + v'} \mathcal R^{(0)}_{t + t', u + u', v + v'}(\vartheta, \mathbf P - \mathbf Q) .
$$

Expanding $G_a G_b$ and $G_c G_d$ by
[`HER-EQ-008`](../../formulation/integrals/molecular-integrals.md#her-eq-008),
the first with exponent $\zeta$ and center $\mathbf P$, the second with $\eta$
and $\mathbf Q$ ([`ERI-EQ-002`](../../formulation/integrals/molecular-integrals.md#eri-eq-002)),
and integrating term by term with [`ERI-EQ-104`](#eri-eq-104):

<a id="eri-eq-105"></a>
**Equation `ERI-EQ-105`**

$$
[\mathbf a \mathbf b | \mathbf c \mathbf d] = \sum_{t,u,v} \sum_{t',u',v'} E^{\mathbf a \mathbf b}_{tuv} E^{\mathbf c \mathbf d}_{t'u'v'} \frac{2\pi^{5/2}}{\zeta \eta \sqrt{\zeta + \eta}} (-1)^{t' + u' + v'} \mathcal R^{(0)}_{t + t', u + u', v + v'}(\vartheta, \mathbf X_{PQ}),
$$

which is [`ERI-EQ-004`](../../formulation/integrals/molecular-integrals.md#eri-eq-004).
The largest total Hermite index is $\ell_a + \ell_b + \ell_c + \ell_d$, which
is therefore the highest order of the Boys function required
([`HER-EQ-154`](one-electron-integrals.md#her-eq-154)). The result agrees with
MEST, Eq. (9.9.33), and McMurchie and Davidson (1978), Eq. (3.34), whose
$\alpha_p \alpha_q/(\alpha_p + \alpha_q)$ in Eq. (3.32) is $\vartheta$.

```text
ERI-TR-002
From: ERI-EQ-103, HER-EQ-154, HER-EQ-008
To: ERI-EQ-104, ERI-EQ-105 (= ERI-EQ-004)
Using: differentiation under the integral sign; chain rule for X = P - Q
Assumptions: INT-AS-001, INT-AS-002
Verification: by the oracles of verification/integrals.md, which do not
              use ERI-EQ-104 or ERI-EQ-105: the Obara-Saika oracle
              (tools/reference/integral_oracles/obara_saika.py) gives the
              references of the repulsion integrals of CTest
              integrals-primitive and integrals-contracted (generated by
              tools/reference/integrals-test-values.py, which cross-checks
              sampled values against the Gaussian-transform quadrature,
              tools/reference/integral_oracles/transform.py); the oracles
              are cross-checked by the long checks
              integral-oracles-selfcheck and integral-oracles-selfcheck-full.
              A drafting check
              compared (p_x s|ss) and (ss|p_z p_y) with central differences
              of Boys (1950), Eq. (26), see the notes
```

## Permutational symmetry

The integral [`ERI-EQ-001`](../../formulation/integrals/molecular-integrals.md#eri-eq-001)
of real functions is unchanged when the two factors of one electron are
exchanged, because multiplication is commutative, and when the integration
variables $\mathbf r_1$ and $\mathbf r_2$ are renamed, because
$\lVert \mathbf r_1 - \mathbf r_2 \rVert = \lVert \mathbf r_2 - \mathbf r_1 \rVert$:

<a id="eri-eq-106"></a>
**Equation `ERI-EQ-106`**

$$
(\mu\nu|\lambda\kappa) = \iint \frac{\phi_{\lambda}(\mathbf r_1) \phi_{\kappa}(\mathbf r_1) \phi_{\mu}(\mathbf r_2) \phi_{\nu}(\mathbf r_2)}{\lVert \mathbf r_2 - \mathbf r_1 \rVert} \mathrm{d}\mathbf r_1 \mathrm{d}\mathbf r_2 = (\lambda\kappa|\mu\nu) .
$$

The three generators of [`ERI-EQ-005`](../../formulation/integrals/molecular-integrals.md#eri-eq-005)
follow, and with them the group of eight permutations they generate. The same
holds for primitives, and, by the linearity of
[`GBS-EQ-017`](../../formulation/basis/gaussian-basis.md#gbs-eq-017) and
[`GBS-EQ-021`](../../formulation/basis/gaussian-basis.md#gbs-eq-021), for
Cartesian and solid-harmonic functions. In finite precision the McMurchie–Davidson
expression for a permuted quartet is a different arithmetic route; equality
of the computed values is therefore a design property, not a consequence of
this identity ([`integrals.md`](../../design/integrals.md#evaluation-order)).

## Positive semidefiniteness

For $q > 0$, the Gaussian product rule with equal exponents $2q^2$ at the
centers $\mathbf r_1$ and $\mathbf r_2$, integrated over the product center
variable $\mathbf u$, gives $(\pi/(4q^2))^{3/2} \exp(-q^2 \lVert \mathbf r_1 - \mathbf r_2 \rVert^2)$,
so the Gaussian kernel factorizes:

<a id="eri-eq-107"></a>
**Equation `ERI-EQ-107`**

$$
\exp\left(-q^2 \lVert \mathbf r_1 - \mathbf r_2 \rVert^2\right) = \left(\frac{4q^2}{\pi}\right)^{3/2} \int \exp\left(-2q^2 \lVert \mathbf r_1 - \mathbf u \rVert^2\right) \exp\left(-2q^2 \lVert \mathbf r_2 - \mathbf u \rVert^2\right) \mathrm{d}\mathbf u .
$$

Let $f$ be a real function that is a finite linear combination of products of
Gaussians, $f = \sum_{\mu} \sum_{\nu} c_{\mu\nu} \phi_{\mu} \phi_{\nu}$ with real
$c_{\mu\nu}$. Inserting [`HER-EQ-151`](one-electron-integrals.md#her-eq-151)
and [`ERI-EQ-107`](#eri-eq-107) into the repulsion of $f$ with itself, and
exchanging the order of integration (the integrals converge absolutely
because $f$ decays as a Gaussian):

<a id="eri-eq-108"></a>
**Equation `ERI-EQ-108`**

$$
\sum_{\mu\nu} \sum_{\lambda\kappa} c_{\mu\nu} c_{\lambda\kappa} (\mu\nu|\lambda\kappa) = \frac{2}{\sqrt{\pi}} \int_0^{\infty} \left(\frac{4q^2}{\pi}\right)^{3/2} \int \left( \int f(\mathbf r) \exp\left(-2q^2 \lVert \mathbf r - \mathbf u \rVert^2\right) \mathrm{d}\mathbf r \right)^2 \mathrm{d}\mathbf u \mathrm{d}q \ge 0 .
$$

Hence the matrix of order $K^2$ with rows $(\mu\nu)$ and columns
$(\lambda\kappa)$ formed by the integrals is symmetric positive semidefinite.
Consequences used in verification: $(\mu\nu|\mu\nu) \ge 0$, and
$\lvert (\mu\nu|\lambda\kappa) \rvert \le \sqrt{(\mu\nu|\mu\nu)(\lambda\kappa|\lambda\kappa)}$
(the Cauchy–Schwarz inequality for a positive semidefinite form).

```text
ERI-TR-003
From: GPT-EQ-102, HER-EQ-151
To: ERI-EQ-107, ERI-EQ-108
Using: Gaussian integral; Fubini for absolutely convergent integrals
Assumptions: real coefficients; GBS-AS-004 (real functions)
Verification: tools/symbolic/verify_integrals.py (ERI-EQ-107 as an
              exact SymPy identity in one dimension, cubed); numerically, the
              eigenvalues of the K^2 x K^2 matrix in verification/integrals.md
```

<a id="pair-data-derivation"></a>
## Pair data, range test and identical bits

M23, part 2, proposed on 2027-01-02.

*Pair data.* Insert [`ERI-EQ-004`](../../formulation/integrals/molecular-integrals.md#eri-eq-004) into [`GBS-EQ-021`](../../formulation/basis/gaussian-basis.md#gbs-eq-021). The coefficients $E^{\mathbf a_\mu\mathbf a_\nu}_{tuv}$ depend on the primitives $g_1,g_2$ only, those of the ket on $g_3,g_4$ only, and the contraction factors split in the same way. Collecting them gives [`ERI-EQ-006`](../../formulation/integrals/molecular-integrals.md#eri-eq-006). Only $\vartheta$, the constant in front and $\mathcal R^{(0)}$ depend on both pairs.

*Range test.* Rounding to nearest does not decrease: $x\le y$ gives $\mathrm{fl}(x)\le\mathrm{fl}(y)$, also below the normal range and with a flush to zero. For $|a|\ge a_0>0$ and $|b|\ge b_0>0$ the exact products satisfy $|ab|\ge a_0b_0$, hence

<a id="eri-eq-109"></a>
**Equation `ERI-EQ-109`**

$$
|\mathrm{fl}(ab)|=\mathrm{fl}(|a||b|)\ge\mathrm{fl}(a_0b_0) .
$$

With $a_0=\mathsf m(A)$, $b_0=\mathsf m(B)$ this is [`ERI-EQ-007`](../../formulation/integrals/molecular-integrals.md#eri-eq-007). For an integer $k\ge1$ and a coordinate $X\ne0$ both $k|b|$ and $|X||b|$ are at least $\min(1,|X|)b_0$, which covers the recurrences of $\mathcal R^{(n)}_{tuv}$. The rule of the design asks for admissible terms only if the sum is small; the test asks for them always, so it is stricter and can fail where the rule is met. Then the single tests decide.
The rule also asks that every checked quantity is finite. An overflow inside a sum leaves an infinity or a NaN in its value, because no later addition makes it finite again. It is found by testing each element of each table that is formed, before a table is used as a factor.

*Zero terms.* Let a sum be built from $s=+0$ by additions that are rounded to nearest, and let **every term be zero or admissible**, $|t|\ge t_{\min}$, with $t_{\min}$ and the smallest normal number $n_{\min}$ of the [design](../../design/integrals.md#range-of-the-scalar-type). We assume the usual rule for signed zeros in this direction of rounding, for the IEEE types and for MPFR: two numbers of opposite sign and equal magnitude give $+0$, and so does $(+0)+(-0)$.
Then a partial sum can be $-0$ only if an exact sum that is negative is rounded to zero, and this does not happen. All terms are integer multiples of $2^{1-p}t_{\min}$, which is a number of every type: the smallest subnormal number of an IEEE type, and $2n_{\min}$ for MPFR. A rounded sum of two such multiples is again one, because rounding either changes nothing or goes to a multiple of a larger power of two. So a partial sum is zero or has at least this magnitude. Hence for every partial sum $s$ that occurs

<a id="eri-eq-110"></a>
**Equation `ERI-EQ-110`**

$$
\mathrm{fl}(s+(\pm0))=s\quad\text{including the sign of a zero.}
$$

Terms with an exactly zero coefficient may be left out without a change of any bit, if the other factor is finite.

*The condition is needed.* A type with gradual underflow never rounds a sum to zero, and there the statement holds for all terms. MPFR has no subnormal numbers: with its smallest positive number $x$ the sum of $x$ and $-\tfrac54x$ is $-\tfrac14x$ and is rounded to $-0$, which a further term $+0$ turns into $+0$. Nor does it hold for a sum whose first term is a product, as in the recurrences, since that can be $-0$.

*Consequence.* An evaluation gives the bits of the reference evaluation if (i) kept numbers come from the same operations on the same input, (ii) each number is formed by the same operations in the same order, whatever is done for other numbers in between, (iii) terms are left out only under the conditions of [`ERI-EQ-110`](#eri-eq-110), for which a passed test [`ERI-EQ-007`](../../formulation/integrals/molecular-integrals.md#eri-eq-007) of the two tables is sufficient, and (iv) a quartet for which [`ERI-EQ-007`](../../formulation/integrals/molecular-integrals.md#eri-eq-007) or a test of finiteness fails is given to the reference evaluation. Another order of a contraction or of the harmonics is not covered: it changes the order of sums.

```text
ERI-TR-004
From: ERI-EQ-109
To: ERI-EQ-007
Assumptions: rounding to nearest; finite factors
Verification: tools/symbolic/verify_direct_fock.py (all products of the positive
              numbers of a format with four bits, with and without gradual underflow;
              random rounded sums against the rule of the design, with the cases
              that are left to the single tests)
```

```text
ERI-TR-005
From: rules of addition for signed zeros
To: ERI-EQ-110
Assumptions: rounding to nearest; the usual rule for signed zeros; the sum starts
             from +0; every term is zero or at least t_min
Verification: tools/symbolic/verify_direct_fock.py (all sums that a format with three
              bits can reach, with and without gradual underflow; control: the
              counterexample without the last condition)
```

[`ERI-EQ-006`](../../formulation/integrals/molecular-integrals.md#eri-eq-006) only collects factors and has no program.

## Properties used in verification

- All eight index permutations of [`ERI-EQ-005`](../../formulation/integrals/molecular-integrals.md#eri-eq-005).
- Positive semidefiniteness of the $(\mu\nu),(\lambda\kappa)$ matrix
  ([`ERI-EQ-108`](#eri-eq-108)) and the Cauchy–Schwarz bound.
- For four $s$ functions, Boys (1950), Eq. (26).
- Invariance under a common translation of all four centers.
