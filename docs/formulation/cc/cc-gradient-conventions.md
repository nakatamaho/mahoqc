# Conventions of the CCSD and CCSD(T) gradient

M11, part A. Proposed, [reviewed and judged](../../verification/cc-gradients.md#review-a) on 2026-12-30 by AI agents; accepted by the owner on 2026-12-30. This document is the **one** normative place for the factors, signs, spin sums and the order of the hand-over between [multipliers and CCSD densities](ccsd-multipliers.md), [triples](triples-gradient.md), [orbital response](../gradients/orbital-response.md#occupied-virtual-block) and [gradient and density matrices](../gradients/coupled-cluster-gradients.md). The other documents define the quantities; if a sentence there seems to say something else, this document holds and the other is to be corrected.
See the [notation](../notation.md#m11-notation), the derivations of the [multipliers](../../derivations/cc/ccsd-multipliers.md), the [triples](../../derivations/cc/triples-gradient.md) and the [gradient](../../derivations/gradients/coupled-cluster-gradients.md), and the [notes](../../notes/cc/m11-cc-gradients-notes.md). Energies are in hartree.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`CCG-EQ-001`](#ccg-eq-001) | Scalar product of amplitude arrays in the three forms | [`CCG-EQ-001`](#ccg-eq-001) |
| [`CCG-EQ-002`](#ccg-eq-002) | Normalization of the derivatives at fixed $\lambda$, spin orbitals | [`CCG-EQ-002`](#ccg-eq-002) |
| [`CCG-EQ-003`](#ccg-eq-003) | The same for a closed shell | [`CCG-EQ-003`](#ccg-eq-003) |
| [`CCG-EQ-004`](#ccg-eq-004) | $\Theta$ from the connected two-particle part | [`CCG-EQ-004`](#ccg-eq-004) |

<a id="domain"></a>
## Domain

| Rule | Meaning |
| --- | --- |
| Orbitals and perturbations | Real orbitals, real perturbations that conserve the number of electrons of each spin. Complex orbitals are excluded. For RHF only perturbations that do not change when the spins are exchanged |
| Reference | [`CC-EQ-001`](cc.md#cc-eq-001) with the physical $f$ of **all** occupied orbitals. No element of $f$ is dropped, for no reference |
| Solution | One root of the CCSD equations that can be continued along the perturbation, with a regular Jacobian on the space of amplitudes that is solved: for the closed shell the spin-symmetric one. A regular response matrix, or the limited statements on [uniqueness](../gradients/orbital-response.md#singular-response) |
| Index sets | $I,J,\dots$ active occupied, $M$ frozen, $A,B,\dots$ virtual, $P,Q,\dots$ any. Amplitudes, multipliers, sources, residuals, $D^{(0)}$ and $\Gamma_{\mathrm c}$ have no element with a frozen index. The occupation $n_P$ always counts **all** occupied orbitals |
| Order of the semicanonical step and the core | First diagonalize the full occupied and the full virtual space of each spin, then cut, as in [M9](cc.md#frozen-core) |
| Creation and annihilation | The first index, or the first pair, belongs to creation operators, as in [`NOT-EQ-009`](../notation.md#not-eq-009) and [`NOT-EQ-010`](../notation.md#not-eq-010). In $(pq\vert rs)$ these are $p$ and $r$ |

## Amplitude arrays

Let $x$ and $y$ stand for any two of $t$, $\lambda$, the residual $\Omega$ of the amplitudes, the residual $\eta$ of the multipliers and the source $s$ of the triples. All have the same places of indices, the same symmetries and the same scalar product, that of [`CC-EQ-022`](cc.md#cc-eq-022).

| | Spin orbitals | Spin blocks (UHF, ROHF) | Closed shell (RHF) |
| --- | --- | --- | --- |
| Independent blocks | $x_I^A$; $x_{IJ}^{AB}$, antisymmetric in both pairs | $x_i^{a,\sigma}$; $x_{ij}^{ab,\sigma\sigma}$, antisymmetric in both pairs; $x_{ij}^{ab,\alpha\beta}$ | $x_i^a$ of **one** spin; $x_{ij}^{ab}=x_{ij}^{ab,\alpha\beta}=x_{ji}^{ba}$ |
| Other blocks | none | $x_{ij}^{ab,\beta\alpha}=x_{ji}^{ba,\alpha\beta}$ | $x_{ij}^{ab,\sigma\sigma}=x_{ij}^{ab}-x_{ij}^{ba}$ |

<a id="ccg-eq-001"></a>
**Equation `CCG-EQ-001`**

$$
\begin{aligned}
\langle x,y\rangle&=\sum_{IA}x_I^Ay_I^A+\tfrac14\sum_{IJAB}x_{IJ}^{AB}y_{IJ}^{AB}\\
&=\sum_{\sigma}\Bigl[\sum_{ia}x_i^{a,\sigma}y_i^{a,\sigma}+\tfrac14\sum_{ijab}x_{ij}^{ab,\sigma\sigma}y_{ij}^{ab,\sigma\sigma}\Bigr]+\sum_{ijab}x_{ij}^{ab,\alpha\beta}y_{ij}^{ab,\alpha\beta}\\
&=2\sum_{ia}x_i^ay_i^a+\sum_{ijab}x_{ij}^{ab}\bigl(2y_{ij}^{ab}-y_{ij}^{ba}\bigr)\qquad\text{(closed shell)}.
\end{aligned}
$$

A derivative with respect to amplitudes is always the array that belongs to this product: the differential of the Lagrangian is $\langle\eta,\mathrm dt\rangle$. Singles count once and every unique double once.

There is **one** $\lambda$ for a model. For CCSD(T) its equation contains the source $s$, and every CCSD formula is then used with this $\lambda$.

| Rule | Spin orbitals | Spin blocks | Closed shell |
| --- | --- | --- | --- |
| Equation of the multipliers, CCSD | [`CCG-EQ-009`](ccsd-multipliers.md#ccg-eq-009), [`CCG-EQ-010`](ccsd-multipliers.md#ccg-eq-010) equal to zero | [`CCG-EQ-024`](ccsd-multipliers.md#ccg-eq-024), [`CCG-EQ-020`](ccsd-multipliers.md#ccg-eq-020), [`CCG-EQ-021`](ccsd-multipliers.md#ccg-eq-021) equal to zero | [`CCG-EQ-031`](ccsd-multipliers.md#ccg-eq-031), [`CCG-EQ-030`](ccsd-multipliers.md#ccg-eq-030) equal to zero |
| Added for CCSD(T), **plus** sign, factor one | [`CCG-EQ-043`](triples-gradient.md#ccg-eq-043) | [`CCG-EQ-050`](triples-gradient.md#ccg-eq-050) | [`CCG-EQ-058`](triples-gradient.md#ccg-eq-058): the **converted** source, never the spin sum $\bar s$ itself |
| Step | $\delta\lambda=\eta/\Delta$ with the negative $\Delta$ of [`CC-EQ-023`](cc.md#cc-eq-023) | the same | the same |

## Densities

With $E_{\mathrm{ref}}$ the energy of the determinant, the derivatives of the Lagrangian of either model at **fixed multipliers** $\lambda$ are normalized by

<a id="ccg-eq-002"></a>
**Equation `CCG-EQ-002`**

$$
\mathrm d\mathcal L=\mathrm dE_{\mathrm{ref}}+\langle\eta,\mathrm dt\rangle+\sum_{PQ}D^{(0)}_{PQ}\,\mathrm df_{PQ}+\tfrac14\sum_{PQRS}(\Gamma_{\mathrm c})^{PQ}_{RS}\,\mathrm d\langle PQ\Vert RS\rangle ,
$$

with $f$ and the integrals taken as independent and, for CCSD(T), $t_3$ and $q$ eliminated by their equations [`CCG-EQ-041`](triples-gradient.md#ccg-eq-041) and [`CCG-EQ-042`](triples-gradient.md#ccg-eq-042). If $\lambda$ changes too, $\langle\mathrm d\lambda,\Omega\rangle$ is added; it vanishes at converged amplitudes. Both sums run over **all** orbitals and all orders of the indices; $D^{(0)}$ is symmetric and $\Gamma_{\mathrm c}$ antisymmetric in each pair and symmetric under the exchange of the pairs. The sum over $PQ$ contains $IA$ and $AI$, so $D^{(0)}_{IA}=D^{(0)}_{AI}$ is **half** of the derivative with respect to $f_{IA}$. In spin blocks the third sum is $\sum_{\sigma}\sum_{pq}D^{(0)\sigma}_{pq}\mathrm df^{\sigma}_{pq}$ and the last one $\tfrac12\sum_{\sigma\tau}\sum_{pqrs}(\Gamma_{\mathrm c}^{\sigma\tau})_{pq,rs}\,\mathrm d(pr\vert qs)^{\sigma\tau}$, where $p,r$ have spin $\sigma$ and $q,s$ spin $\tau$.

For a closed shell $D^{(0)}$, $\Theta$, $z$ and $\Gamma_{\mathrm c}$ are **sums over the spins**, $\Gamma_{\mathrm c}^{\mathrm{tot}}=\sum_{\sigma\tau}\Gamma_{\mathrm c}^{\sigma\tau}$, while $f$, $t_i^a$ and $\lambda_i^a$ are those of one spin:

<a id="ccg-eq-003"></a>
**Equation `CCG-EQ-003`**

$$
\mathrm d\mathcal L=\mathrm dE_{\mathrm{ref}}+\langle\eta,\mathrm dt\rangle+\sum_{pq}D^{(0)}_{pq}\,\mathrm df_{pq}+\tfrac12\sum_{pqrs}(\Gamma_{\mathrm c}^{\mathrm{tot}})_{pq,rs}\,\mathrm d(pr|qs).
$$

| Object | What it contains | Closed shell |
| --- | --- | --- |
| $D^{(0)}$ | A symmetric **correction** without $n$: [`CCG-EQ-013`](ccsd-multipliers.md#ccg-eq-013) with the $\lambda$ of the model, plus $D^{(\mathrm T)}$ of [`CCG-EQ-044`](triples-gradient.md#ccg-eq-044) or [`CCG-EQ-051`](triples-gradient.md#ccg-eq-051) for CCSD(T) | [`CCG-EQ-032`](ccsd-multipliers.md#ccg-eq-032) plus [`CCG-EQ-056`](triples-gradient.md#ccg-eq-056) |
| $\Gamma_{\mathrm c}$ | No product with $n$: [`CCG-EQ-013`](ccsd-multipliers.md#ccg-eq-013), plus $\Gamma^{(\mathrm T)}$ of [`CCG-EQ-045`](triples-gradient.md#ccg-eq-045) with **all** images. The separable part [`CCG-EQ-136`](../../derivations/cc/triples-gradient.md#ccg-eq-136) is never added here: it is contained in the next row | [`CCG-EQ-032`](ccsd-multipliers.md#ccg-eq-032) plus the weights of [`CCG-EQ-056`](triples-gradient.md#ccg-eq-056) by [`CCG-EQ-069`](../gradients/coupled-cluster-gradients.md#ccg-eq-069) |
| Whole matrix of order two | $n\wedge n+D\wedge n+n\wedge D+\Gamma_{\mathrm c}$, [`CCG-EQ-061`](../gradients/coupled-cluster-gradients.md#ccg-eq-061), with $D=D^{(0)}$ (unrelaxed) or the relaxed $D$. $\Gamma_{\mathrm c}$ is the **same** in both | Spin blocks from [`CCG-EQ-068`](../gradients/coupled-cluster-gradients.md#ccg-eq-068) |
| Weights of ordinary integrals, triples | $\mathcal G=2\Gamma$, $\mathcal H=2\Gamma$, $\mathcal K=\Gamma$ with the index order of [`CCG-EQ-052`](triples-gradient.md#ccg-eq-052); each contains all its images | The same with the spin sums |
| Averaged weights | $\mathcal G$ averaged over its two particles $b,d$ and $\mathcal H$ over $l,j$ serve the **gradient only**. A matrix of order two needs the weights as they stand | the same |

## The matrix $\Theta$

<a id="ccg-eq-004"></a>
**Equation `CCG-EQ-004`**

$$
\begin{aligned}
\Theta_{RP}&=\sum_{QST}\langle RQ\Vert ST\rangle(\Gamma_{\mathrm c})^{PQ}_{ST},\qquad\Theta_{RM}=0,\\
\Theta^{\sigma}_{\mu p}&=2\sum_{\tau}\sum_{qrs}(\mu r|qs)^{\sigma\tau}(\Gamma_{\mathrm c}^{\sigma\tau})_{pq,rs},\qquad
\Theta_{\mu p}=2\sum_{qrs}(\mu r|qs)(\Gamma_{\mathrm c}^{\mathrm{tot}})_{pq,rs}\ \text{(closed shell, spin sum)}.
\end{aligned}
$$

- $\Theta$ comes from $\Gamma_{\mathrm c}$ **alone**. $D^{(0)}$ enters the response by terms of its own. No further factor appears. For the second-order energy this is [`MPG-EQ-003`](../mp2/mp2-densities.md#mpg-eq-003).
- The row is a free AO index, or any orbital. It stays an AO index until the dropped overlap modes are treated. Rows of frozen orbitals are in general not zero, columns of frozen orbitals are.
- The total $\Theta$ is [`CCG-EQ-036`](ccsd-multipliers.md#ccg-eq-036) of CCSD plus [`CCG-EQ-053`](triples-gradient.md#ccg-eq-053) of the triples.

<a id="order"></a>
## Order of the calculation

1. **Amplitudes** of CCSD.
2. For CCSD(T) the **triples**: energy, source $s$, $D^{(\mathrm T)}$ and the weights.
3. **Multipliers** with the source.
4. **Densities** $D^{(0)}$ and $\Gamma_{\mathrm c}$ of the model, then the total $\Theta$.
5. **Frozen–active multipliers**, once, with the total $\Theta$, the total $D^{(0)}$ and the physical $f$.
6. **Response equation** and relaxed density.
7. **Assembly** of the gradient, corrected energy, density matrices.

In steps 5 and 6 $i$ runs over all occupied orbitals.

| Step | UHF | RHF, spin sums | ROHF |
| --- | --- | --- | --- |
| Frozen–active block | [`RSP-EQ-028`](../gradients/orbital-response.md#rsp-eq-028) | [`RSP-EQ-028`](../gradients/orbital-response.md#rsp-eq-028) | [`RSP-EQ-013`](../gradients/rohf-response.md#rsp-eq-013) |
| Right-hand side with $D'$ | $\tfrac12(\Theta_{ia}-\Theta_{ai})-[f,D']_{ai}-G^{\sigma}[D']_{ai}$, [`RSP-EQ-029`](../gradients/orbital-response.md#rsp-eq-029) | $\cdots-2\bar G[D']_{ai}$, [`RSP-EQ-030`](../gradients/orbital-response.md#rsp-eq-030) | [`RSP-EQ-014`](../gradients/rohf-response.md#rsp-eq-014), projected on the common rotations |
| Left-hand side | $(\epsilon_a-\epsilon_i)z_{ai}+G^{\sigma}[Z]_{ai}$ | $(\epsilon_a-\epsilon_i)z_{ai}+2\bar G[Z]_{ai}$ | [`RSP-EQ-016`](../gradients/rohf-response.md#rsp-eq-016) with $\hat f$ |
| Relaxed density | $D_{ai}=D^{(0)}_{ai}+z_{ai}$: **added** | the same with $z=2z^{\alpha}$ | [`RSP-EQ-018`](../gradients/rohf-response.md#rsp-eq-018) |

| Assembly | Rule |
| --- | --- |
| $\mathcal X$, $\Omega_{\mu\nu}$, dropped modes | [`RSP-EQ-002`](../gradients/orbital-response.md#rsp-eq-002), [`RSP-EQ-007`](../gradients/orbital-response.md#rsp-eq-007), [`RSP-EQ-008`](../gradients/orbital-response.md#rsp-eq-008), closed shell [`RSP-EQ-010`](../gradients/orbital-response.md#rsp-eq-010), with the relaxed $D$ and the total $\Theta$ |
| Separable weight | [`RSP-EQ-021`](../gradients/correlated-gradients.md#rsp-eq-021), closed shell [`RSP-EQ-023`](../gradients/correlated-gradients.md#rsp-eq-023), with the relaxed $D$ |
| Amplitude term of [`RSP-EQ-009`](../gradients/orbital-response.md#rsp-eq-009) | Replaced as a **whole**, its factor $\tfrac12$ included, by $\tfrac14\sum\Gamma_{\mathrm c}\langle PQ\Vert RS\rangle^x$ over all indices, [`CCG-EQ-064`](../gradients/coupled-cluster-gradients.md#ccg-eq-064); over basis functions [`CCG-EQ-065`](../gradients/coupled-cluster-gradients.md#ccg-eq-065) with the factor $\tfrac12$ and the average over eight permutations |
| Corrected energy | $E_{\mathrm{rc}}=E_{\mathrm{raw}}+\langle\lambda,\Omega\rangle+2\sum zf$, for ROHF $2\sum zg$, [`CCG-EQ-067`](../gradients/coupled-cluster-gradients.md#ccg-eq-067). $z$ **alone**, in the coordinates of the solution, never $D_{ai}$. For RHF the spin-summed $z$ with the $f$ of one spin |
| Which energy is where | Reported: $E_{\mathrm{raw}}$ of the model. Compared along a path: $E_{\mathrm{rc}}$. Contracted from the unrelaxed matrices: $E_{\mathrm{raw}}+\langle\lambda,\Omega\rangle$; from the relaxed ones $E_{\mathrm{rc}}$ |
| Finite residuals | The error of $E_{\mathrm{rc}}$ is of second order in all residuals. The error of the gradient is of **first** order in $\Omega$, $\eta$, the SCF residual and the residual of the response equation |

At a stationary RHF or UHF determinant $f_{ma}=0$, and the frozen–active block is that of [`RSP-EQ-003`](../gradients/orbital-response.md#rsp-eq-003).
