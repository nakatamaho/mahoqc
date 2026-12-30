# From the second-order functional to its densities

M10, part A. Independent derivation, proposed on 2026-12-26 by an AI agent, reviewed by a second and corrected after a judgement by a third; accepted by the owner on 2026-12-30. It starts from the functional [`MP2-EQ-116`](mp2.md#mp2-eq-116) and leads to the
[formulation](../../formulation/mp2/mp2-densities.md). Published equations are compared in the [notes](../../notes/mp2/m10-mp2-gradients-notes.md#gradient-comparison); they are not used here.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`MPG-EQ-101`](#mpg-eq-101) | Zeroth-order cost as a contraction with a density | [`MPG-EQ-002`](../../formulation/mp2/mp2-densities.md#mpg-eq-002) |
| [`MPG-EQ-102`](#mpg-eq-102) | Change of the integrals with the orbitals | [`MPG-EQ-003`](../../formulation/mp2/mp2-densities.md#mpg-eq-003) |
| [`MPG-EQ-103`](#mpg-eq-103) | Particles and holes | [`MPG-EQ-004`](../../formulation/mp2/mp2-densities.md#mpg-eq-004) |
| [`MPG-EQ-104`](#mpg-eq-104) | Rotation inside a space | [`MPG-EQ-005`](../../formulation/mp2/mp2-densities.md#mpg-eq-005) |
| [`MPG-EQ-105`](#mpg-eq-105) | Spin sum with antisymmetric amplitudes | [`MPG-EQ-008`](../../formulation/mp2/mp2-densities.md#mpg-eq-008) |
| [`MPG-EQ-106`](#mpg-eq-106) | Closed-shell reduction | [`MPG-EQ-009`](../../formulation/mp2/mp2-densities.md#mpg-eq-009) |
| [`MPG-EQ-107`](#mpg-eq-107) | Derivative at fixed orbitals | [`MPG-EQ-010`](../../formulation/mp2/mp2-densities.md#mpg-eq-010) |

## Assumptions

[MP2-AS-003 and MP2-AS-004](mp2.md#rohf): real orthonormal spin orbitals, one determinant, given $N_{\alpha}$ and $N_{\beta}$, antisymmetric amplitudes, gaps between occupied and virtual levels of each spin, frozen spaces spanned by eigenvectors of $f$ in the occupied space. Stationarity of the determinant is not assumed.

<a id="mpg-as-001"></a>**MPG-AS-001 (functional without singles).** For RHF and UHF the functional and its variations are restricted to doubles and all singles are zero, whether or not $f_{IA}$ is exactly zero. The singles part of [`MP2-EQ-010`](../../formulation/mp2/mp2.md#mp2-eq-010) is then not solved; with $f_{IA}\ne0$ its solution would not be zero. For ROHF both parts are solved. All equations below hold with $t_I^A=0$ in the first case, because $\hat H_0$ of [`MP2-EQ-009`](../../formulation/mp2/mp2.md#mp2-eq-009) does not mix singles and doubles.

## The density

Take $\Phi=\sum t_I^A|_I^A\rangle+\tfrac14\sum t_{IJ}^{AB}|_{IJ}^{AB}\rangle$ with active holes. The cost [`MP2-EQ-114`](mp2.md#mp2-eq-114) is linear in the blocks $f_{IJ}$ and $f_{AB}$. Multiply it by $\Phi$ from the left. A single contributes $\sum_{IAB}f_{AB}t_I^At_I^B-\sum_{IJA}f_{IJ}t_I^At_J^A$. For a double the four terms are equal in pairs, and the norm of the
antisymmetric amplitudes brings one factor $\tfrac14$, so that $\tfrac12$ remains:

<a id="mpg-eq-101"></a>
**Equation `MPG-EQ-101`**

$$
\langle\Phi|\hat H_0-E_{\mathrm{HF}}|\Phi\rangle=\sum_{AB}f_{AB}\Bigl(\tfrac12\sum_{IJC}t_{IJ}^{AC}t_{IJ}^{BC}+\sum_It_I^At_I^B\Bigr)-\sum_{IJ}f_{IJ}\Bigl(\tfrac12\sum_{KAB}t_{IK}^{AB}t_{JK}^{AB}+\sum_At_I^At_J^A\Bigr).
$$

The linear part of the functional is $2\langle0|\hat W|\Phi\rangle=2\sum_{IA}f_{IA}t_I^A+\tfrac12\sum t_{IJ}^{AB}\langle IJ\Vert AB\rangle$ by [`MP2-EQ-115`](mp2.md#mp2-eq-115). Its first term also contains $f$ and becomes $\sum_{IA}(D^{(0)}_{IA}f_{IA}+D^{(0)}_{AI}f_{AI})$ with $D^{(0)}_{IA}=t_I^A$. Collecting everything that multiplies $f$ gives
[`MPG-EQ-001`](../../formulation/mp2/mp2-densities.md#mpg-eq-001) with [`MPG-EQ-002`](../../formulation/mp2/mp2-densities.md#mpg-eq-002). In the language of operators, $D^{(0)}_{PQ}=\langle\Phi|\{a_P^\dagger a_Q\}|\Phi\rangle$ inside a space, and the elements between the spaces are those between $|0\rangle$ and $\Phi$. Products of singles and doubles would appear between the spaces in an expectation value. As a part of a density they are of second order, both amplitudes being of first order; contracted with $f_{IA}$, which is of first order, they would be of third order in the energy. They are not in the functional.

The two sums over amplitudes are Gram matrices. This gives the signs of the blocks.

## Change of the orbitals

Let $\delta\chi_P=\sum_R\chi_RU_{RP}$ with an arbitrary small matrix $U$; it need not be antisymmetric. Keep the amplitudes. In $\tfrac12\sum t_{IJ}^{AB}\langle IJ\Vert AB\rangle$ the changes of $I$ and of $J$ give the same number, since both the amplitude and the integral change sign under an exchange, and so do those of $A$ and $B$:

<a id="mpg-eq-102"></a>
**Equation `MPG-EQ-102`**

$$
\delta\,\tfrac12\sum_{IJAB}t_{IJ}^{AB}\langle IJ\Vert AB\rangle=\sum_{RI}U_{RI}\sum_{JAB}t_{IJ}^{AB}\langle RJ\Vert AB\rangle+\sum_{RA}U_{RA}\sum_{IJB}t_{IJ}^{AB}\langle IJ\Vert RB\rangle=\sum_{RP}\Theta_{RP}U_{RP} .
$$

This defines [`MPG-EQ-003`](../../formulation/mp2/mp2-densities.md#mpg-eq-003). A frozen column does not occur in the integrals of active amplitudes, hence $\Theta_{RM}=0$. If the change is given in AO coefficients, $\delta C_{\mu P}$, the same sum reads $\sum_{\mu P}\Theta_{\mu P}\delta C_{\mu P}$ with an AO in place of $R$. It then also covers changes that lead out of the space of the orbitals.

## Traces

A substitution removes one electron from a hole and puts one of the same spin populations into a particle state. With $\hat N_{\sigma}$ the number operator of spin $\sigma$,

<a id="mpg-eq-103"></a>
**Equation `MPG-EQ-103`**

$$
\sum_{P\in\sigma}D^{(0)}_{PP}=\langle\Phi|\hat N_{\sigma}-N_{\sigma}|\Phi\rangle=0 .
$$

Setting $R=I$ or $R=A$ in $\Theta$ gives $\sum t_{IJ}^{AB}\langle IJ\Vert AB\rangle=4E_{\mathrm D}$ in both cases. At the solution the linear part of the functional is twice the energy and the cost is minus the energy, separately for singles and doubles. The contraction of $D^{(0)}$ with $f$ contains the whole linear part of the singles but none of the doubles: $(2E_{\mathrm S}-E_{\mathrm S})-E_{\mathrm D}$. This is [`MPG-EQ-004`](../../formulation/mp2/mp2-densities.md#mpg-eq-004).

## Rotations inside the spaces

Rotate the active occupied or the virtual orbitals of a spin, $\delta\chi_P=\sum_R\chi_R\kappa_{RP}$ with antisymmetric $\kappa$. The determinant and hence $h$, the density and the operator $f$ stay as they are, and the solution changes with the orbitals only as in [`MP2-EQ-117`](mp2.md#mp2-eq-117); the value of the functional does not change. Split its change into that of the orbitals at fixed amplitudes and that of the amplitudes. The second vanishes
at the solution. The first consists of [`MPG-EQ-102`](#mpg-eq-102) and of the change of $f_{PQ}$, where only the two outer orbitals move:

<a id="mpg-eq-104"></a>
**Equation `MPG-EQ-104`**

$$
0=\sum_{RP}\kappa_{RP}\Bigl(\Theta_{RP}+2\sum_Qf_{RQ}D^{(0)}_{QP}\Bigr)\qquad\text{for every antisymmetric }\kappa\text{ inside one space}.
$$

So the antisymmetric part of the bracket is zero in this block, which is [`MPG-EQ-005`](../../formulation/mp2/mp2-densities.md#mpg-eq-005). The sum over $Q$ runs over all orbitals. For ROHF it contains $f_{IA}t_J^A$. The relation is necessary and not sufficient. It can show amplitudes that do not solve their equation or a missing occupied–virtual block, but it does not certify a solution: the singles and the doubles parts of the functional are stationary and invariant each by itself, so that it also holds if one of the two sets is left out completely, or both.
For a frozen and an active orbital it does **not** hold, since such a rotation changes the excitations; and $\Theta_{MI}$ need not vanish.

It is also the reason why no multiplier and no small denominator appears for these rotations. If one added the condition $f_{IJ}=0$ to this functional, its multiplier $x$ would have to satisfy $(\epsilon_I-\epsilon_J)x=0$: it is zero, or arbitrary at a degeneracy.

[`MPG-EQ-006`](../../formulation/mp2/mp2-densities.md#mpg-eq-006) follows from [`MP2-EQ-117`](mp2.md#mp2-eq-117), each amplitude index carrying one factor $R$. In $D^{(0)}$ and $\Theta$ all but the free indices are summed over a complete set, so $RR^{T}=1$ removes their factors.

## Spin blocks

Fix the spins of the free index, $\sigma$, and of the summed pair. For equal spins

<a id="mpg-eq-105"></a>
**Equation `MPG-EQ-105`**

$$
\sum_{jab}t_{ij}^{ab}{}^{\sigma\sigma}\bigl[(\mu a|jb)-(\mu b|ja)\bigr]=2\sum_{jab}t_{ij}^{ab}{}^{\sigma\sigma}(\mu a|jb),
$$

since an exchange of $a$ and $b$ changes the sign of the amplitude. For opposite spins two assignments of $A$ and $B$ are possible. With the spins exchanged the amplitude is $-t_{ij}^{ab}{}^{\sigma\tau}$ and only the exchange part of the integral survives, with another minus sign, which gives the same factor two. In $D^{(0)}$ the two assignments give $2\cdot\tfrac12=1$ and equal spins keep $\tfrac12$.
This yields [`MPG-EQ-007`](../../formulation/mp2/mp2-densities.md#mpg-eq-007) and [`MPG-EQ-008`](../../formulation/mp2/mp2-densities.md#mpg-eq-008).

For the closed shell insert $t_{ij}^{ab}{}^{\alpha\alpha}=t_{ij}^{ab}-t_{ij}^{ba}$ and $t_{ij}^{ab}{}^{\alpha\beta}=t_{ij}^{ab}$, where $t_{ij}^{ab}=t_{ji}^{ba}$:

<a id="mpg-eq-106"></a>
**Equation `MPG-EQ-106`**

$$
\tfrac12\sum_{ab}(t_{ik}^{ab}-t_{ik}^{ba})(t_{jk}^{ab}-t_{jk}^{ba})+\sum_{ab}t_{ik}^{ab}t_{jk}^{ab}=\sum_{ab}\tilde t_{ik}^{ab}t_{jk}^{ab},\qquad
\sum_{\tau}t_{ij}^{ab}{}^{\alpha\tau}=\tilde t_{ij}^{ab} .
$$

The sum over $\sigma$ doubles both, [`MPG-EQ-009`](../../formulation/mp2/mp2-densities.md#mpg-eq-009).

## One-electron operator

With $\hat H\to\hat H+\eta\hat V$ and fixed orbitals, $h$ and $f$ change by $\eta V$, the integrals $\langle IJ\Vert AB\rangle$ do not. The functional is stationary in the amplitudes, so its derivative is the explicit one:

<a id="mpg-eq-107"></a>
**Equation `MPG-EQ-107`**

$$
\frac{\partial E_{\mathrm{HF}}}{\partial\eta}=\sum_IV_{II}\ (\text{all occupied}),\qquad \frac{\partial E^{(2)}}{\partial\eta}=\sum_{PQ}D^{(0)}_{PQ}V_{PQ} .
$$

A part $V_{MI}$ between frozen and active orbitals has no effect here, because the frozen set is kept by hand. If the frozen orbitals are chosen again as eigenvectors of the new $f$, as an actual calculation does, further terms appear; they belong to the response of the orbitals.

<a id="mpg-checks"></a>
## Transformations and checks

Exact rational arithmetic in [`verify_mp2_densities.py`](../../../tools/symbolic/verify_mp2_densities.py) (CTest `symbolic-mp2-densities`). The references are operators on determinants, or integrals over orbitals that were really changed. Finite evidence for models with four or five spatial orbitals; the text above is the general argument.

| ID | Transformation | Check |
| --- | --- | --- |
| `MPG-TR-001` | [`MP2-EQ-114`](mp2.md#mp2-eq-114), [`MP2-EQ-116`](mp2.md#mp2-eq-116) → [`MPG-EQ-101`](#mpg-eq-101) → [`MPG-EQ-001`](../../formulation/mp2/mp2-densities.md#mpg-eq-001), [`MPG-EQ-002`](../../formulation/mp2/mp2-densities.md#mpg-eq-002) | Every element from operators on determinants; the functional at arbitrary amplitudes |
| `MPG-TR-002` | [`MPG-EQ-102`](#mpg-eq-102) → [`MPG-EQ-003`](../../formulation/mp2/mp2-densities.md#mpg-eq-003) | Exact derivative of a polynomial of degree four in a change of all orbitals |
| `MPG-TR-003` | [`MPG-EQ-103`](#mpg-eq-103) → [`MPG-EQ-004`](../../formulation/mp2/mp2-densities.md#mpg-eq-004) | Traces for each spin; energies from determinants |
| `MPG-TR-004` | [`MPG-EQ-104`](#mpg-eq-104) → [`MPG-EQ-005`](../../formulation/mp2/mp2-densities.md#mpg-eq-005) | Each space; doubles alone, singles alone. Controls for each space apart: other amplitudes; no occupied–virtual block |
| `MPG-TR-005` | [`MP2-EQ-117`](mp2.md#mp2-eq-117) → [`MPG-EQ-006`](../../formulation/mp2/mp2-densities.md#mpg-eq-006) | Equations solved again in rotated orbitals, where $f$ is not diagonal; [`MPG-EQ-005`](../../formulation/mp2/mp2-densities.md#mpg-eq-005) there |
| `MPG-TR-006` | [`MPG-EQ-105`](#mpg-eq-105) → [`MPG-EQ-007`](../../formulation/mp2/mp2-densities.md#mpg-eq-007), [`MPG-EQ-008`](../../formulation/mp2/mp2-densities.md#mpg-eq-008) | Against the spin-orbital matrices, also for unequal cores, a fully frozen spin and no beta electron |
| `MPG-TR-007` | [`MPG-EQ-106`](#mpg-eq-106) → [`MPG-EQ-009`](../../formulation/mp2/mp2-densities.md#mpg-eq-009) | Sum over the spins, with and without a core |
| `MPG-TR-008` | [`MPG-EQ-107`](#mpg-eq-107) → [`MPG-EQ-010`](../../formulation/mp2/mp2-densities.md#mpg-eq-010) | Derivative of the first-order equation on determinants; the part of $E_{\mathrm{HF}}$ as the expectation value of $\hat V$ with the determinant |

`MPG-TR-004`, `MPG-TR-006` and `MPG-TR-008` are repeated for determinants with $f_{IA}\ne0$ and a functional without singles, [MPG-AS-001](#mpg-as-001).
