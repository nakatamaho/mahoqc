# Coupled cluster in the product basis of gausslets

G6 specification, 2026-12-30, accepted by the owner on 2026-12-30; reviewed once by AI and [corrected](../../notes/gausslet/g6-gausslet-cc-notes.md#review). It continues the [specification of G5](gausslet-mp2.md) and defines a closed-shell CCSD energy for the two-index interaction of the gausslets: CCSD of an active space, plus what the whole empty space adds in second order in the residual of the same equations. See
[notation](../notation.md#gausslet-cc-notation),
[notes with the pilot](../../notes/gausslet/g6-gausslet-cc-notes.md),
[derivation](../../derivations/gausslet/gausslet-cc.md),
[design](../../design/gausslet-cc.md) and
[verification plan](../../verification/gausslet-cc.md).
Everything is real. Lengths are in bohr, energies in hartree. The metric is the identity by [`GPB-EQ-002`](product-basis.md#gpb-eq-002).

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`GCL-EQ-001`](#gcl-eq-001) | CCSD of the active space | [`GCL-EQ-001`](#gcl-eq-001) |
| [`GCL-EQ-002`](#gcl-eq-002) | Dressed orbitals, projector and pair function on the sites | [`GCL-EQ-002`](#gcl-eq-002) |
| [`GCL-EQ-003`](#gcl-eq-003) | Doubles residual in the whole empty space | [`GCL-EQ-003`](#gcl-eq-003) |
| [`GCL-EQ-004`](#gcl-eq-004) | Its part with one index in the active space | [`GCL-EQ-004`](#gcl-eq-004) |
| [`GCL-EQ-005`](#gcl-eq-005) | Singles residual in the whole empty space | [`GCL-EQ-005`](#gcl-eq-005) |
| [`GCL-EQ-006`](#gcl-eq-006) | Energy of the doubles outside, to second order in the residual | [`GCL-EQ-006`](#gcl-eq-006) |
| [`GCL-EQ-007`](#gcl-eq-007) | Energy of the singles outside | [`GCL-EQ-007`](#gcl-eq-007) |
| [`GCL-EQ-008`](#gcl-eq-008) | Result: the second-order remainder times a computed ratio | [`GCL-EQ-008`](#gcl-eq-008) |
| [`GCL-EQ-009`](#gcl-eq-009) | The ratio from random signs, and its uncertainty | [`GCL-EQ-009`](#gcl-eq-009) |
| [`GCL-EQ-010`](#gcl-eq-010) | Estimate of what the result leaves | [`GCL-EQ-010`](#gcl-eq-010) |
| [`GCL-EQ-011`](#gcl-eq-011) | Shares of the error of the CCSD energy | [`GCL-EQ-011`](#gcl-eq-011) |

## Active space

$c_i$, $\epsilon_i$, $F$, $\Pi$, $G^{ij}$, $\mathcal V$ and $\circ$ are those of [G5](gausslet-mp2.md). $X$ has the $M_{\rm act}$ orbitals of the active space as columns, $X^{\mathsf T}FX=\operatorname{diag}(\epsilon_a)$, and $P=XX^{\mathsf T}$. This $X$ is $X_{\rm act}$ of G5, not its first and larger space, which enters only through $E^{(2)}_1$. All electrons are correlated. With the arrays [`GMP-EQ-012`](gausslet-mp2.md#gmp-eq-012) the closed-shell equations of M9 are solved as in any orthonormal basis:

<a id="gcl-eq-001"></a>
**Equation `GCL-EQ-001`**

$$
\Omega_i^a[t]=0,\quad\Omega_{ij}^{ab}[t]=0\quad(a,b\in X),\qquad
E_{\rm act}=2\sum_{ia}f_{ia}t_i^a+\sum_{ijab}(ia|jb)\left(2\tau_{ij}^{ab}-\tau_{ij}^{ba}\right)
$$

with [`CC-EQ-019`](../cc/cc.md#cc-eq-019), [`CC-EQ-020`](../cc/cc.md#cc-eq-020) and [`CC-EQ-018`](../cc/cc.md#cc-eq-018). $E_{\rm act}$ is a correlation energy. The amplitudes are zero for every function outside of $X$, but the residual there is not zero.

## Residual in the whole basis

<a id="gcl-eq-002"></a>
**Equation `GCL-EQ-002`**

$$
y_i=c_i+\sum_at_i^ax_a,\qquad
\tilde\Pi=\Pi-\sum_{ka}t_k^a\,x_ac_k^{\mathsf T},\qquad
\Psi^{ij}=y_iy_j^{\mathsf T}+\sum_{ab}t_{ij}^{ab}\,x_ax_b^{\mathsf T}.
$$

$y_i$ are the annihilation-side orbitals of [`CC-EQ-004`](../cc/cc.md#cc-eq-004), $\tilde\Pi$ applies the creation-side dressing. $\Psi^{ij}$ is the pair function on the sites. The **ladder**, the only term with four virtual orbitals, is a product element by element, because the interaction has two indices:

<a id="gcl-eq-003"></a>
**Equation `GCL-EQ-003`**

$$
\mathcal K^{ij}=\tilde\Pi\left(\mathcal V\circ\Psi^{ij}\right)\tilde\Pi^{\mathsf T}+\sum_b\left[\zeta^{ij}_b\,x_b^{\mathsf T}+x_b\,(\zeta^{ji}_b)^{\mathsf T}\right],\qquad
\mathcal Q^{ij}=\mathcal K^{ij}-P\mathcal K^{ij}P .
$$

At the solution of [`GCL-EQ-001`](#gcl-eq-001) $\mathcal Q^{ij}$ is the whole doubles residual [`CC-EQ-020`](../cc/cc.md#cc-eq-020) for all pairs of functions of the empty space, and $\mathcal Q^{ji}=(\mathcal Q^{ij})^{\mathsf T}$. The terms of that equation that have both free indices on amplitudes live in the active space only and are not contained. The vectors $\zeta$ come from the Fock and ring terms:

<a id="gcl-eq-004"></a>
**Equation `GCL-EQ-004`**

$$
\begin{aligned}
\zeta^{ij}_b=\tilde\Pi\Bigl\{&\sum_ct_{ji}^{bc}\,\tilde Fx_c
-\sum_{kc}\left(\tfrac12t_{kj}^{bc}\,x_c\circ\mathcal V(c_k\circ y_i)+t_{ki}^{bc}\,x_c\circ\mathcal V(c_k\circ y_j)\right)\\
&+\sum_{kc}u_{jk}^{bc}\left(y_i\circ\mathcal V(c_k\circ x_c)-\tfrac12x_c\circ\mathcal V(c_k\circ y_i)\right)\Bigr\},\\
\tilde Fx={}&hx+2x\circ\mathcal V\Bigl(\sum_kc_k\circ y_k\Bigr)-\sum_ky_k\circ\mathcal V(c_k\circ x),\qquad u_{ij}^{ab}=2t_{ij}^{ab}-t_{ij}^{ba}.
\end{aligned}
$$

<a id="gcl-eq-005"></a>
**Equation `GCL-EQ-005`**

$$
\varrho_i=(1-P)\,\Pi\Bigl[\tilde Fy_i+\sum_{kcd}u_{ik}^{cd}\,x_c\circ\mathcal V(c_k\circ x_d)\Bigr].
$$

If all singles and doubles vanish, $\mathcal Q^{ij}$ becomes $\Pi G^{ij}\Pi-PG^{ij}P$.

## Energy outside of the active space

With $\mathcal A_{ij}$ of [`GMP-EQ-002`](gausslet-mp2.md#gmp-eq-002), and $\mathcal Q^{ij}_\Lambda$ the symmetric and antisymmetric parts as in [`GMP-EQ-003`](gausslet-mp2.md#gmp-eq-003):

<a id="gcl-eq-006"></a>
**Equation `GCL-EQ-006`**

$$
\Delta E_{\rm D}=\min_d\sum_{i\le j}(2-\delta_{ij})\sum_\Lambda g_\Lambda\left[2\,\mathcal Q^{ij}_\Lambda:d^{ij}_\Lambda+d^{ij}_\Lambda:\mathcal A_{ij}d^{ij}_\Lambda\right]
=-\sum_{i\le j}(2-\delta_{ij})\sum_\Lambda g_\Lambda\,\mathcal Q^{ij}_\Lambda:\mathcal A_{ij}^{-1}\mathcal Q^{ij}_\Lambda .
$$

This is [`GMP-EQ-006`](gausslet-mp2.md#gmp-eq-006) with the residual of CCSD in the place of that of the second-order energy; the minimum is over the **whole** empty space, active part included. Both formulas are one if $t$ is the first-order amplitude and $\mathcal Q$ keeps only the bare source $\Pi G^{ij}\Pi$ and the linear action of $F$.

<a id="gcl-eq-007"></a>
**Equation `GCL-EQ-007`**

$$
\Delta E_{\rm S}=-2\sum_i\varrho_i\cdot\left[\Pi(F-\epsilon_i)\Pi\right]^{-1}\varrho_i ,
$$

with the inverse on the empty space, where $\Pi(F-\epsilon_i)\Pi$ is positive by [GMP-AS-001](../../derivations/gausslet/gausslet-mp2.md#gmp-as-001); on all sites it is singular. That is a linear equation for one vector for each $i$ and needs no random vector.

*What is approximated.* [`GCL-EQ-006`](#gcl-eq-006) is no upper value of the CCSD energy. In third order of the interaction beyond $F$ it lacks one term, the interaction of the correction with itself; from the fourth order on more is missing ([derivation](../../derivations/gausslet/gausslet-cc.md#gcl-eq-102)). In the pilot, with 60 or more active orbitals, the result was always too low, by 1.5 to 4.4 % of what was added.

<a id="result"></a>
**Result.** $E^{(2)}_1$ is the second-order energy of the whole basis from G5 and $E^{(2)}[X]$ that of the active space. $\delta E_1[\mathcal R]=-2\theta b+\theta^2a$ is the change by one step [`GMP-EQ-007`](gausslet-mp2.md#gmp-eq-007) for a residual $\mathcal R$, with the same $\mathcal P_{ij}$. $\mathcal R$ alone is that of the second-order energy for **the same** $X$:

<a id="gcl-eq-008"></a>
**Equation `GCL-EQ-008`**

$$
f=\frac{\delta E_1[\mathcal Q]}{\delta E_1[\mathcal R]},\qquad
E_{\rm cc}=E_{\rm act}+f\left(E^{(2)}_1-E^{(2)}[X]\right)+\Delta E_{\rm S}.
$$

$f$ is computed for each system and space; it is no parameter and is fitted to nothing. $f=1$ would be the plain correction by the second-order energy.

**Random signs.** $z_k$ are vectors of random signs, projected with $\Pi$, as in [`GMP-EQ-009`](gausslet-mp2.md#gmp-eq-009). $b,a$ are formed for both residuals with **the same** vectors; $\theta$ and $\theta'$ are fixed from other vectors, or from the same if stated. With $q_k$ and $q'_k$ the lowerings by $\mathcal Q$ and by $\mathcal R$

<a id="gcl-eq-009"></a>
**Equation `GCL-EQ-009`**

$$
\hat f=\frac{\bar q}{\bar q'},\qquad
\sigma_f^2=\frac{1}{n_f(n_f-1)\,\bar q'^2}\sum_{k=1}^{n_f}\left(q_k-\hat fq'_k\right)^2,\qquad
\sigma_{\rm cc}=\left[\left(\sigma_f\left(E^{(2)}_1-E^{(2)}[X]\right)\right)^2+\left(\hat f\sigma_z\right)^2\right]^{1/2}.
$$

$\sigma_f$ and $\sigma_{\rm cc}$ are [first-order estimates](../../derivations/gausslet/gausslet-cc.md#gcl-eq-106) for given lengths. A quotient of means also has a bias of the order $1/n_f$. In the [pilot](../../notes/gausslet/g6-gausslet-cc-notes.md#program-pilot) at $\gamma_0=0.5$ it was at most 0.0005 mEh for 16 vectors, a fortieth or less of $\sigma_{\rm cc}$. $\sigma_z$ is that of $E^{(2)}_1$, whose vectors are others.

**What is left.** The magnitude of what [`GCL-EQ-008`](#gcl-eq-008) leaves is estimated as a fixed part of what it adds:

<a id="gcl-eq-010"></a>
**Equation `GCL-EQ-010`**

$$
\Lambda_{\rm cc}=0.06\,\left|E_{\rm cc}-E_{\rm act}\right| .
$$

It is an **estimate**, no bound, and it is not subtracted. The reason for a fixed part is [`GCL-EQ-102`](../../derivations/gausslet/gausslet-cc.md#gcl-eq-102): the missing term of third order is a square in the same correction as the kept one, with the interaction in the place of $\mathcal A$. The number 0.06 is an engineering value above the largest part found in the [pilot](../../notes/gausslet/g6-gausslet-cc-notes.md#whole-pilot) with 60 or more active orbitals; it enters no energy and is not raised after a measurement. It does not contain what the step of G5 leaves of $E^{(2)}$, which enters $E_{\rm cc}$ times $f$ and has its own estimate $\Lambda_1$ ([share](../../verification/gausslet-cc.md#shares)).

<a id="triples"></a>
**Triples.** $E_{(\mathrm T)}$ is [`CC-EQ-034`](../cc/cc.md#cc-eq-034) in the active space. No correction for the functions outside is defined. It is zero for two electrons.

<a id="shares"></a>
## Shares of the error

$E^{\rm cc}$ is the CCSD correlation energy of the whole gausslet basis with the diagonal rule, $E^{\rm cc}_{\rm c}$ that with complete integrals, $E^{\rm cc}_{\rm ref}$ that for $1/r$ in the complete space:

<a id="gcl-eq-011"></a>
**Equation `GCL-EQ-011`**

$$
E_{\rm cc}-E^{\rm cc}_{\rm ref}=
\underbrace{\left[E_{\rm cc}-E^{\rm cc}\right]}_{\text{virtual space}}+
\underbrace{\left[E^{\rm cc}-E^{\rm cc}_{\rm c}\right]}_{\text{diagonal rule}}+
\underbrace{\left[E^{\rm cc}_{\rm c}-E^{\rm cc}_{\rm ref}\right]}_{\text{basis and box}} .
$$

For two electrons $E^{\rm cc}_{\rm ref}$ is the exact correlation energy. The diagonal rule enters all integrals, also those with three and four virtual orbitals. How each share is judged is in the [plan](../../verification/gausslet-cc.md#shares).
