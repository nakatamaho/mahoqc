# Derivative of the triples correction

M11, part A. Independent derivation, proposed, [reviewed and judged](../../verification/cc-gradients.md#review-a) on 2026-12-30 by AI agents; accepted by the owner on 2026-12-30. The results are in the [formulation](../../formulation/cc/triples-gradient.md). It differentiates the energy in the form [`CC-EQ-030`](../../formulation/cc/cc.md#cc-eq-030), which does not depend on the choice of orbitals inside the spaces, and not the quotient [`CC-EQ-029`](../../formulation/cc/cc.md#cc-eq-029). Published equations are compared [afterwards](../../notes/cc/m11-cc-gradients-notes.md#triples-comparison).

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`CCG-EQ-131`](#ccg-eq-131) | Lagrangian of the triples | [`CCG-EQ-042`](../../formulation/cc/triples-gradient.md#ccg-eq-042) |
| [`CCG-EQ-132`](#ccg-eq-132) | Explicit derivative | [`CCG-EQ-042`](../../formulation/cc/triples-gradient.md#ccg-eq-042) |
| [`CCG-EQ-133`](#ccg-eq-133) | Derivatives of the numerators | [`CCG-EQ-043`](../../formulation/cc/triples-gradient.md#ccg-eq-043) |
| [`CCG-EQ-134`](#ccg-eq-134) | Derivative of the Fock action | [`CCG-EQ-044`](../../formulation/cc/triples-gradient.md#ccg-eq-044) |
| [`CCG-EQ-135`](#ccg-eq-135) | Multiplier equation of CCSD(T) | [`CCG-EQ-043`](../../formulation/cc/triples-gradient.md#ccg-eq-043) |
| [`CCG-EQ-136`](#ccg-eq-136) | Separable part if $f$ is built from $h$ and the integrals | [`CCG-EQ-061`](../../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-061) |
| [`CCG-EQ-137`](#ccg-eq-137) | Independence of the orbitals inside the spaces | [`CCG-EQ-041`](../../formulation/cc/triples-gradient.md#ccg-eq-041) |
| [`CCG-EQ-138`](#ccg-eq-138) | Change of the energy with a rotation inside a space | [`CCG-EQ-047`](../../formulation/cc/triples-gradient.md#ccg-eq-047) |
| [`CCG-EQ-139`](#ccg-eq-139) | Multiplicities of the spin blocks | [`CCG-EQ-051`](../../formulation/cc/triples-gradient.md#ccg-eq-051) |
| [`CCG-EQ-140`](#ccg-eq-140) | Closed-shell form of the explicit derivative | [`CCG-EQ-055`](../../formulation/cc/triples-gradient.md#ccg-eq-055) |
| [`CCG-EQ-141`](#ccg-eq-141) | Conversion of the closed-shell source | [`CCG-EQ-058`](../../formulation/cc/triples-gradient.md#ccg-eq-058) |

<a id="assumptions"></a>
## Assumptions

- <a id="ccg-as-004"></a>**CCG-AS-004 (levels).** Real orbitals. For every triple the sum of the levels of the occupied minus that of the virtual orbitals is not zero, so that $\mathsf F_3$ of [`CCG-EQ-041`](../../formulation/cc/triples-gradient.md#ccg-eq-041) has an inverse. This is the condition of the energy itself. Nothing is assumed about two levels of the same space.

The amplitudes $t_1,t_2$ are arbitrary unless said. $f$ is symmetric, in general not diagonal and with $f_{IA}\ne0$; $f$ and the integrals are independent variables.

## The multiplier

Treat $\mathsf F_3t_3=W$ as a condition with a multiplier $q$:

<a id="ccg-eq-131"></a>
**Equation `CCG-EQ-131`**

$$
\mathcal L_3=(W+U,t_3)_3+(q,W-\mathsf F_3t_3)_3 .
$$

Its value is $E_{(\mathrm T)}$ if the condition holds. Stationarity in $t_3$ is $\mathsf F_3^{T}q=W+U$. $\mathsf F_3$ is symmetric in the product $(\cdot,\cdot)_3$, because $f$ is. So the multiplier obeys the equation of $t_3$ with another right-hand side, which the energy needs anyway. In semicanonical orbitals both are divisions by $\Delta$: no second system of equations is solved. What remains is the explicit derivative; with $y=t_3+q$

<a id="ccg-eq-132"></a>
**Equation `CCG-EQ-132`**

$$
\mathrm dE_{(\mathrm T)}=(y,\mathrm dW)_3+(t_3,\mathrm dU)_3-(q,(\mathrm d\mathsf F_3)t_3)_3 .
$$

The last term contains $\mathrm df_{IJ}$ with $I\ne J$ also where $f$ is diagonal at the point. This is the whole difference from a derivative of [`CC-EQ-029`](../../formulation/cc/cc.md#cc-eq-029) with its levels.

## Spin orbitals

The nine terms of $P(I/JK)P(A/BC)$ in [`CC-EQ-028`](../../formulation/cc/cc.md#cc-eq-028) give equal contributions in a product with an antisymmetric array, and $\tfrac9{36}=\tfrac14$:

<a id="ccg-eq-133"></a>
**Equation `CCG-EQ-133`**

$$
\begin{aligned}
(y,\mathrm dW)_3&=\tfrac14\sum_{IJKABC}y_{IJK}^{ABC}\,\mathrm d\Bigl[\sum_Dt_{JK}^{AD}\langle BC\Vert DI\rangle-\sum_Lt_{IL}^{BC}\langle LA\Vert JK\rangle\Bigr],\\
(t_3,\mathrm dU)_3&=\tfrac14\sum_{IJKABC}t_{IJK}^{ABC}\,\mathrm d\Bigl[t_I^A\langle BC\Vert JK\rangle+f_{AI}t_{JK}^{BC}\Bigr].
\end{aligned}
$$

*Amplitudes.* The coefficient of $\mathrm dt_I^A$ is $s_I^A$. For the doubles use the rule [`CCG-EQ-105`](ccsd-multipliers.md#ccg-eq-105). In the first term the coefficient of $\mathrm dt_{JK}^{AD}$ is antisymmetric in $J,K$ already, so $P(JK)$ gives two and $\tfrac12P(AD)$ remains; after a cyclic renaming this is the term with $\langle CD\Vert BK\rangle$ of [`CCG-EQ-043`](../../formulation/cc/triples-gradient.md#ccg-eq-043). In the second the pair $B,C$ is antisymmetric and $-\tfrac12P(IL)$ remains. In the last one both pairs are and the factor is one.

*Integrals.* The block $\langle BC\Vert DI\rangle$ has four images in $\tfrac14\sum\Gamma\,\mathrm d\langle\Vert\rangle$, so $\Gamma_{BCDI}$ is the whole coefficient $\tfrac14\sum y\,t_2$. For $\langle LA\Vert JK\rangle=\langle JK\Vert LA\rangle$ the same holds; the sign is cancelled by the reordering $t_{IL}^{BC}=-t_{LI}^{BC}$. The block $\langle BC\Vert JK\rangle$ has two images, hence $\tfrac12$ in $\Gamma_{IJAB}$. This is [`CCG-EQ-045`](../../formulation/cc/triples-gradient.md#ccg-eq-045).

*Fock matrix.* From $U$ the derivative with respect to $f_{AI}$ is $\tfrac14\sum t_{IJK}^{ABC}t_{JK}^{BC}$, and each of $D_{IA}$, $D_{AI}$ is half of it. From $\mathsf F_3$ the three terms of a kind are equal, $\tfrac3{36}=\tfrac1{12}$:

<a id="ccg-eq-134"></a>
**Equation `CCG-EQ-134`**

$$
-(q,(\mathrm d\mathsf F_3)t_3)_3=-\tfrac1{12}\sum_{IJ}\mathrm df_{JI}\sum_{KLABC}q_{IKL}^{ABC}t_{JKL}^{ABC}+\tfrac1{12}\sum_{AB}\mathrm df_{AB}\sum_{IJKCD}q_{IJK}^{ACD}t_{IJK}^{BCD}.
$$

Only the symmetric part of the coefficient counts, [`CCG-EQ-044`](../../formulation/cc/triples-gradient.md#ccg-eq-044).

*Use in the multiplier equations.* For $\mathcal L=E_{\mathrm{CCSD}}+E_{(\mathrm T)}+\langle\lambda,\Omega\rangle$ stationarity in $t$ reads

<a id="ccg-eq-135"></a>
**Equation `CCG-EQ-135`**

$$
\frac{\partial E_{\mathrm{CCSD}}}{\partial t}+s+\mathsf J^{T}\lambda=0 .
$$

There is one $\lambda$. Since $\langle\lambda,\Omega\rangle$ is linear in it, all densities of CCSD keep their form with the new $\lambda$, and $D^{(\mathrm T)}$ and $\Gamma^{(\mathrm T)}$ are added.

*Separable part.* If $f$ is not independent but built from $h$ and the integrals with all occupied orbitals, the derivative with respect to the integrals contains in addition

<a id="ccg-eq-136"></a>
**Equation `CCG-EQ-136`**

$$
(D\wedge n+n\wedge D)_{PQRS}=D_{PR}n_Q\delta_{QS}+n_P\delta_{PR}D_{QS}-D_{PS}n_Q\delta_{QR}-n_P\delta_{PS}D_{QR},
$$

by the step [`MPG-EQ-109`](../mp2/mp2-density-matrices.md#mpg-eq-109). The frozen core enters the triples only here. This part is contained in the matrix of order two and in the separable weight of the gradient, with the whole $D$, and must not be added to $\Gamma_{\mathrm c}$.

*Identities.* $E_{\mathrm c}$, $E_{\mathrm s}$ and $E_f$ are homogeneous functions. In $t_1$ their degrees are 0, 1, 0; in $t_2$ 2, 1, 2; in the integrals 2, 2, 1; in the blocks $f_{IJ},f_{AB}$ together $-1$ each, and in $f_{IA}$ 0, 0, 1. Euler's relation gives [`CCG-EQ-046`](../../formulation/cc/triples-gradient.md#ccg-eq-046). Its first line: a common shift of all levels of one spin does not change $\mathsf F_3$, because a triple has as many holes as particles of each spin.

## Rotations inside the spaces

Let $R$ be an orthogonal matrix that mixes active occupied orbitals among themselves and virtual orbitals among themselves, without mixing the spins. $W$ and $U$ turn like tensors if $f$, the integrals and the amplitudes do, and $\mathsf F_3$ commutes with this turn:

<a id="ccg-eq-137"></a>
**Equation `CCG-EQ-137`**

$$
\mathsf F_3[R^{T}fR]\,\mathsf R=\mathsf R\,\mathsf F_3[f],\qquad t_3'=\mathsf Rt_3,\quad q'=\mathsf Rq,\quad E_{(\mathrm T)}'=E_{(\mathrm T)},
$$

where $\mathsf R$ turns each index of a triple. Consequences:

1. Along a path the energy may be differentiated with **any** differentiable orbitals that span the spaces. A condition that the orbitals stay semicanonical is not needed, and the turn that makes them so need not be differentiable. At a crossing of levels it can fail to be.
2. At the point of evaluation the semicanonical orbitals are chosen. There $t_3$ and $q$ are quotients. The price is that the off-diagonal elements $D_{IJ}$, $D_{AB}$ are needed, because $\mathrm df_{IJ}$ along the path is not zero.

Now let the turn be infinitesimal, $\delta\chi_P=\sum_R\chi_R\kappa_{RP}$ with antisymmetric $\kappa$ inside a space. The four places of an integral give $\sum\Theta_{RP}\kappa_{RP}$ with $\Theta$ of [`CCG-EQ-004`](../../formulation/cc/cc-gradient-conventions.md#ccg-eq-004), the two of $f$ give $2\sum(fD)_{RP}\kappa_{RP}$, and those of the amplitudes, $\delta t_I^A=\sum_R\kappa_{RI}t_R^A+\cdots$, give $\mathfrak B$ of [`CCG-EQ-048`](../../formulation/cc/triples-gradient.md#ccg-eq-048), where the two equal places of a double turn $\tfrac14$ into $\tfrac12$:

<a id="ccg-eq-138"></a>
**Equation `CCG-EQ-138`**

$$
0=\delta E_{(\mathrm T)}=\sum_{RP}\kappa_{RP}\bigl(\Theta^{(\mathrm T)}+2fD^{(\mathrm T)}+\mathfrak B\bigr)_{RP}.
$$

The antisymmetric part of the bracket vanishes, [`CCG-EQ-047`](../../formulation/cc/triples-gradient.md#ccg-eq-047), for any amplitudes. In semicanonical orbitals $2(fD)_{IJ}-2(Df)_{IJ}$ contains $2(\epsilon_I-\epsilon_J)D_{IJ}$. The off-diagonal elements could therefore be found by a division with a difference of levels. This is the [published route](../../notes/cc/m11-cc-gradients-notes.md#quotient-route); the quotient is undefined for equal levels and can lose digits, up to all of them, for nearly equal ones, and is not used.

$\mathcal L$ of CCSD(T) has the same invariance in all its variables. With $\partial\mathcal L/\partial t=\partial\mathcal L/\partial\lambda=0$ the terms of the amplitudes and multipliers are absent, and [`MPG-EQ-005`](../../formulation/mp2/mp2-densities.md#mpg-eq-005) follows for the total $\Theta$ and $D^{(0)}$.

A rotation between frozen and active orbitals changes the energy. The condition $f_{MI}=0$ that says which orbitals are frozen has a multiplier, [`RSP-EQ-028`](../../formulation/gradients/orbital-response.md#rsp-eq-028), whose divisor is at least the gap at the cut.

## Spin blocks

For given spins of the indices written, sums over spin orbitals contain equal contributions from every arrangement of the remaining spins. An array antisymmetric in a pair, contracted with $\langle\Vert\rangle$, gives twice the contraction with the ordinary integral of the matching spins; the exchange part is contained in this, so no exchange integral remains. This turns $\tfrac14$ into $\tfrac12$ in $s_1$, removes $\tfrac12$ in $s_2$, and gives $\mathcal G=\mathcal H=2\Gamma$ (four images) and $\mathcal K=\Gamma$ (two images) in [`CCG-EQ-052`](../../formulation/cc/triples-gradient.md#ccg-eq-052). The exchanged terms of $P(AB)$ and $P(IJ)$ are written as $y_{ijk}^{cbd}$ and $y_{kjl}^{abc}$, whose reordering cancels the minus sign.

For contractions of two arrays of triples let the first pair have the spin $\sigma$. If the spins of the holes are $\sigma,\tau,\upsilon$, the particles can carry the same spins in one order for three equal spins and in three orders otherwise:

<a id="ccg-eq-139"></a>
**Equation `CCG-EQ-139`**

$$
\tfrac1{12}\cdot1=w_{\sigma\sigma\sigma},\qquad\tfrac1{12}\cdot3=w_{\sigma\tau\upsilon}\ \text{(not all equal)},\qquad\tfrac18\cdot\{1,2\}=\tfrac14w_{\tau\upsilon},\qquad\tfrac14\cdot2\cdot\{1,2\}=w_{\sigma\upsilon}.
$$

The third relation is for $D_{IA}$, whose double carries the pair $\tau\upsilon$, the last one for $\mathcal G$ and $\mathcal H$ with the double $\sigma\upsilon$. For $D_{ij}$ the first **hole** has the spin $\sigma$ and the three orders of the particles are equal after a common reordering of the particles in both arrays; the same holds for $D_{ab}$ with holes and particles exchanged. The blocks $\sigma\bar\sigma\sigma$ and $\bar\sigma\sigma\sigma$ are reorderings of the computed one, with an even number of exchanges, [`CCG-EQ-049`](../../formulation/cc/triples-gradient.md#ccg-eq-049).

## Closed shell

[`CCG-EQ-054`](../../formulation/cc/triples-gradient.md#ccg-eq-054) is [`CC-EQ-034`](../../formulation/cc/cc.md#cc-eq-034). $r$ is a sum of permutations of the particles that contains each one together with its inverse, so $\sum r[x]v=\sum x\,r[v]$, and it commutes with $\mathsf F_3$, which treats the three places alike. All arrays are unchanged if holes and particles are permuted together. The argument of the first section can be repeated with $\tfrac13\sum r[x]v$ as the product of two arrays:

<a id="ccg-eq-140"></a>
**Equation `CCG-EQ-140`**

$$
\mathrm dE_{(\mathrm T)}=\tfrac13\sum_{ijkabc}\Bigl\{r[y]_{ijk}^{abc}\,\mathrm dw_{ijk}^{abc}+r[t]_{ijk}^{abc}\,\mathrm dz_{ijk}^{abc}-r[q]_{ijk}^{abc}\bigl((\mathrm d\mathsf F_3)t_3\bigr)_{ijk}^{abc}\Bigr\}.
$$

The six terms of $\mathcal P$ in $w$ are equal here and give the factor $6\cdot\tfrac13=2$. The three terms of each kind in $z$ and the three occupied and three virtual terms of $\mathsf F_3$ give one. With $w=\mathcal P[\sum_dt_{ij}^{ad}(ck|bd)-\sum_lt_{il}^{ab}(ck|lj)]$ this is [`CCG-EQ-055`](../../formulation/cc/triples-gradient.md#ccg-eq-055) and [`CCG-EQ-056`](../../formulation/cc/triples-gradient.md#ccg-eq-056). The source of the doubles is symmetrized, because $\mathrm dt_{ij}^{ab}=\mathrm dt_{ji}^{ba}$. In $D_{ij}$ the operator $r$ may stand on either factor.

*Conversion.* $\bar s$ belongs to unrestricted sums over ordered indices of the spatial amplitudes. The source of the multiplier equations belongs to the product [`CCG-EQ-001`](../../formulation/cc/cc-gradient-conventions.md#ccg-eq-001). Both describe one differential:

<a id="ccg-eq-141"></a>
**Equation `CCG-EQ-141`**

$$
\sum_{ia}\bar s_i^a\mathrm dt_i^a+\sum_{ijab}\bar s_{ij}^{ab}\mathrm dt_{ij}^{ab}=2\sum_{ia}s_i^a\mathrm dt_i^a+\sum_{ijab}s_{ij}^{ab}\bigl(2\mathrm dt_{ij}^{ab}-\mathrm dt_{ij}^{ba}\bigr)\quad\Longrightarrow\quad\bar s_i^a=2s_i^a,\quad\bar s_{ij}^{ab}=2s_{ij}^{ab}-s_{ij}^{ba}.
$$

Solving with $2\bar s_{ij}^{ab}+\bar s_{ij}^{ba}=3s_{ij}^{ab}$ gives [`CCG-EQ-058`](../../formulation/cc/triples-gradient.md#ccg-eq-058).

<a id="triples-checks"></a>
## Transformations and checks

Exact rational arithmetic in [`verify_cc_triples_gradient.py`](../../../tools/symbolic/verify_cc_triples_gradient.py) (CTest `symbolic-cc-triples-gradient`). The reference is the derivative of [`CC-EQ-030`](../../formulation/cc/cc.md#cc-eq-030) by exact first-order arithmetic: every number carries its derivative, and $\mathsf F_3t_3=W$ is solved as a linear system with a changed $\mathsf F_3$, without a multiplier. Random models, $f$ not diagonal unless said, $f_{IA}\ne0$, amplitudes that solve no equation. Finite evidence.

| ID | Transformation | Check |
| --- | --- | --- |
| `CCG-TR-008` | [`CCG-EQ-131`](#ccg-eq-131) to [`CCG-EQ-134`](#ccg-eq-134) → [`CCG-EQ-042`](../../formulation/cc/triples-gradient.md#ccg-eq-042) to [`CCG-EQ-045`](../../formulation/cc/triples-gradient.md#ccg-eq-045) | Derivatives along random changes of $t_1$, of $t_2$, of each block of $f$ and of the integrals, one kind at a time. Control: diagonal blocks of $D^{(\mathrm T)}$ alone |
| `CCG-TR-009` | [`CCG-EQ-046`](../../formulation/cc/triples-gradient.md#ccg-eq-046), [`CCG-EQ-138`](#ccg-eq-138) → [`CCG-EQ-047`](../../formulation/cc/triples-gradient.md#ccg-eq-047), [`CCG-EQ-048`](../../formulation/cc/triples-gradient.md#ccg-eq-048) | All six identities; the relation for every pair inside both spaces. Control: without $\mathfrak B$ |
| `CCG-TR-010` | [`CCG-EQ-137`](#ccg-eq-137) | $E_{(\mathrm T)}$, $D^{(\mathrm T)}$ and $s$ after exact rotations; two **equal** occupied and two equal virtual levels, where the quotient route is not defined, against the derivative with off-diagonal changes of $f$ |
| `CCG-TR-011` | [`CCG-EQ-139`](#ccg-eq-139) → [`CCG-EQ-049`](../../formulation/cc/triples-gradient.md#ccg-eq-049) to [`CCG-EQ-053`](../../formulation/cc/triples-gradient.md#ccg-eq-053) | Every element against spin orbitals, different orbitals of the spins, unequal sizes, one beta electron, semicanonical $f$ |
| `CCG-TR-012` | [`CCG-EQ-140`](#ccg-eq-140), [`CCG-EQ-141`](#ccg-eq-141) → [`CCG-EQ-054`](../../formulation/cc/triples-gradient.md#ccg-eq-054) to [`CCG-EQ-058`](../../formulation/cc/triples-gradient.md#ccg-eq-058) | Closed shell against spin blocks. Control: $\bar s$ in place of $s$ |
