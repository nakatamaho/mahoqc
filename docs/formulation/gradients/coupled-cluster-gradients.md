# Gradient and density matrices of CCSD and CCSD(T)

M11, part A, for RHF, UHF and ROHF. Proposed, [reviewed and judged](../../verification/cc-gradients.md#review-a) on 2026-12-30 by AI agents; accepted by the owner on 2026-12-30. This document takes $D^{(0)}$, $\Gamma_{\mathrm c}$, $\Theta$ and the multipliers of a coupled-cluster model as given, from [CCSD](../cc/ccsd-multipliers.md) and the [triples](../cc/triples-gradient.md), and the relaxed density from the [response](orbital-response.md#occupied-virtual-block). It defines the derivative of the energy, its weights over basis functions, the energy that belongs to it, and the density matrices of orders one and two.
Factors and the order of the steps are those of the [conventions](../cc/cc-gradient-conventions.md). See the [derivation](../../derivations/gradients/coupled-cluster-gradients.md), the [notation](../notation.md#m11-notation) and the [notes](../../notes/cc/m11-cc-gradients-notes.md). Energies are in hartree.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`CCG-EQ-061`](#ccg-eq-061) | Density matrices of orders one and two | [`CCG-EQ-061`](#ccg-eq-061) |
| [`CCG-EQ-062`](#ccg-eq-062) | Energies from the matrices | [`CCG-EQ-062`](#ccg-eq-062) |
| [`CCG-EQ-063`](#ccg-eq-063) | Definition of the matrices as derivatives | [`CCG-EQ-063`](#ccg-eq-063) |
| [`CCG-EQ-064`](#ccg-eq-064) | Derivative of the energy | [`CCG-EQ-064`](#ccg-eq-064) |
| [`CCG-EQ-065`](#ccg-eq-065) | Nonseparable weight over basis functions | [`CCG-EQ-065`](#ccg-eq-065) |
| [`CCG-EQ-066`](#ccg-eq-066) | The same for a closed shell | [`CCG-EQ-066`](#ccg-eq-066) |
| [`CCG-EQ-067`](#ccg-eq-067) | Energy corrected for all residuals | [`CCG-EQ-067`](#ccg-eq-067) |
| [`CCG-EQ-068`](#ccg-eq-068) | Spin blocks from the closed-shell sum | [`CCG-EQ-068`](#ccg-eq-068) |
| [`CCG-EQ-069`](#ccg-eq-069) | The same from the weights of the triples | [`CCG-EQ-069`](#ccg-eq-069) |
| [`CCG-EQ-070`](#ccg-eq-070) | Partial traces | [`CCG-EQ-070`](#ccg-eq-070) |

<a id="density-matrices"></a>
## Density matrices

$P,Q,R,S$ run over **all** retained spin orbitals, frozen ones included, and $N$ counts all electrons. $D$ is a symmetric correction without elements between different spins: $D^{(0)}$ of the model, or the relaxed one. $\Gamma_{\mathrm c}$ is that of the model, the part of the triples included. With $(U\wedge V)_{PQRS}=U_{PR}V_{QS}-U_{PS}V_{QR}$ and $n$ the diagonal matrix of the occupations

<a id="ccg-eq-061"></a>
**Equation `CCG-EQ-061`**

$$
\gamma^P_Q[D]=n_P\delta_{PQ}+D_{PQ},\qquad
\Gamma^{PQ}_{RS}[D]=(n\wedge n+D\wedge n+n\wedge D)_{PQRS}+(\Gamma_{\mathrm c})^{PQ}_{RS}.
$$

This is [`MPG-EQ-011`](../mp2/mp2-density-matrices.md#mpg-eq-011) and [`MPG-EQ-012`](../mp2/mp2-density-matrices.md#mpg-eq-012) with $t_{PQ}^{RS}+t_{RS}^{PQ}$ replaced by $\Gamma_{\mathrm c}$. No product of two $D$ is added. The names are those of M10: **unrelaxed** with $D^{(0)}$, **relaxed** with the $D$ of [`RSP-EQ-029`](orbital-response.md#rsp-eq-029), [`RSP-EQ-030`](orbital-response.md#rsp-eq-030) or [`RSP-EQ-018`](rohf-response.md#rsp-eq-018). The relaxed matrix of order two follows from the unrelaxed one by [`MPG-EQ-018`](../mp2/mp2-density-matrices.md#mpg-eq-018), whose derivation uses only the terms with $D$.

For **every** symmetric $D$ and every $\Gamma_{\mathrm c}$ with the symmetries of the [conventions](../cc/cc-gradient-conventions.md#ccg-eq-002)

<a id="ccg-eq-062"></a>
**Equation `CCG-EQ-062`**

$$
\begin{aligned}
E[\gamma,\Gamma]&=E_{\mathrm{nuc}}+\sum_{PQ}h_{PQ}\gamma^P_Q+\tfrac14\sum_{PQRS}\langle PQ\Vert RS\rangle\Gamma^{PQ}_{RS}\\
&=E_{\mathrm{ref}}+\sum_{PQ}D_{PQ}f_{PQ}+\tfrac14\sum_{PQRS}\langle PQ\Vert RS\rangle(\Gamma_{\mathrm c})^{PQ}_{RS}.
\end{aligned}
$$

The unrelaxed pair gives $E_{\mathrm{raw}}+\langle\lambda,\Omega\rangle$ for **any** amplitudes and multipliers, where $E_{\mathrm{raw}}$ is $E_{\mathrm{CCSD}}$ or $E_{\mathrm{CCSD(T)}}$ of the given amplitudes; the relaxed pair gives $E_{\mathrm{rc}}$ of [`CCG-EQ-067`](#ccg-eq-067). At converged amplitudes the first is the energy of the model, whatever $\lambda$ is.

Add $\xi(\hat V+\hat W)$ to the Hamiltonian, with $\hat V$ and $\hat W$ as in the definition of the [matrices of M10](../mp2/mp2-density-matrices.md#mpg-eq-013): real, conserving the electrons of each spin, $W$ antisymmetric in each pair and symmetric under the exchange of the pairs. Then

<a id="ccg-eq-063"></a>
**Equation `CCG-EQ-063`**

$$
\left.\frac{\mathrm d E}{\mathrm d\xi}\right|_{\xi=0}=\sum_{PQ}V_{PQ}\gamma^P_Q+\tfrac14\sum_{PQRS}W_{PQRS}\Gamma^{PQ}_{RS}.
$$

- *Unrelaxed pair:* the derivative of the energy of the model at fixed orbitals and a fixed frozen set, at $\Omega=0$ and $\eta=0$.
- *Relaxed pair:* the total derivative along the branch of stationary determinants, with a solved response equation.
- General operators fix every element. For RHF these are the operators that do not change when alpha and beta are exchanged at all indices at once, as in [M10](../mp2/mp2-density-matrices.md#mpg-eq-013). The statement is made for a regular root and a regular response matrix only.

For two active electrons, with a fixed core, the converged amplitudes and multipliers of a regular root give, as the **unrelaxed** pair, the matrices of the full CI state that belongs to this root. Other $t$ and $\lambda$ in general do not. Without a frozen core this full CI energy does not change with the orbitals, so that $z=0$ and the relaxed pair is the same; a core that follows the determinant can change it, by $z$ and $D_{MI}$, with the difference $-D_{MI}$ of the table below. This holds for CCSD(T) too, which then has no triples.

### Partial traces

$D^{(\mathrm T)}$ is the part of the triples in $D^{(0)}$, [`CCG-EQ-044`](../cc/triples-gradient.md#ccg-eq-044), and zero for CCSD. For $P,Q$ of spin $\sigma$ and a removed index of spin $\tau$, for any amplitudes and multipliers,

<a id="ccg-eq-070"></a>
**Equation `CCG-EQ-070`**

$$
\begin{aligned}
\sum_{R\in\tau}\Gamma^{PR}_{QR}[D]&=(N_{\tau}-\delta_{\sigma\tau})\gamma^P_Q[D]+\delta_{\sigma\tau}(1-n_P-n_Q)\bigl[D^{(\mathrm T)}+D-D^{(0)}\bigr]_{PQ},\\
\sum_{PR}\Gamma^{PR}_{PR}[D]&=N(N-1)+2\sum_AD^{(\mathrm T)}_{AA},\qquad\sum_{P\in\sigma}D_{PP}=0 .
\end{aligned}
$$

| Pair | Difference from the rule of a state, [`RDM-EQ-007`](../rdm/rdm.md#rdm-eq-007) |
| --- | --- |
| CCSD, unrelaxed | None |
| CCSD, relaxed | $-D_{MI}$ in the frozen–active block only |
| CCSD(T), unrelaxed | $-D^{(\mathrm T)}_{IJ}$ and $+D^{(\mathrm T)}_{AB}$ inside the spaces |
| CCSD(T), relaxed | Both |

The change $D-D^{(0)}$ of the occupied–virtual block causes no difference. It is $z$ for RHF and UHF; for ROHF it is $z$ of the common orbitals, distributed over the spins by [`RSP-EQ-018`](rohf-response.md#rsp-eq-018). The differences are a property of the definition and no numerical error. This is unlike the second-order energy, where [`MPG-EQ-015`](../mp2/mp2-density-matrices.md#mpg-eq-015) has the whole $D$. The rule of CCSD does **not** make its matrices those of a state: no bound of eigenvalues is guaranteed, and the natural occupations of [`MPG-EQ-019`](../mp2/mp2-density-matrices.md#mpg-eq-019) can lie outside $[0,1]$.

### Spin blocks of a closed shell

The blocks $\Gamma^{\sigma\tau}_{pq,rs}$ with $p,r$ of spin $\sigma$ and $q,s$ of spin $\tau$ follow from the **full** sum $\Gamma^{\mathrm{tot}}_{pq,rs}=\sum_{\sigma\tau}\Gamma^{\sigma\tau}_{pq,rs}$, for $\Gamma_{\mathrm c}$ and for the whole matrix, if the solution is a spin scalar:

<a id="ccg-eq-068"></a>
**Equation `CCG-EQ-068`**

$$
\Gamma^{\alpha\beta}_{pq,rs}=\tfrac16\bigl(2\Gamma^{\mathrm{tot}}_{pq,rs}+\Gamma^{\mathrm{tot}}_{pq,sr}\bigr),\qquad
\Gamma^{\alpha\alpha}_{pq,rs}=\Gamma^{\beta\beta}_{pq,rs}=\tfrac16\bigl(\Gamma^{\mathrm{tot}}_{pq,rs}-\Gamma^{\mathrm{tot}}_{pq,sr}\bigr).
$$

With the weights of [`CCG-EQ-056`](../cc/triples-gradient.md#ccg-eq-056), **as they stand**, the part of the triples in $\Gamma_{\mathrm c}^{\mathrm{tot}}$ is $\Gamma^{\mathrm{tot}}_{bc,dk}=\tfrac12\mathcal G_{bd,ck}$, $\Gamma^{\mathrm{tot}}_{la,jk}=\tfrac12\mathcal H_{lj,ka}$, $\Gamma^{\mathrm{tot}}_{jk,bc}=\mathcal K_{jb,kc}$, hence

<a id="ccg-eq-069"></a>
**Equation `CCG-EQ-069`**

$$
\begin{aligned}
\Gamma^{\alpha\beta}_{bc,dk}&=\tfrac1{12}\bigl(2\mathcal G_{bd,ck}+\mathcal G_{cd,bk}\bigr),&\Gamma^{\alpha\alpha}_{bc,dk}&=\tfrac1{12}\bigl(\mathcal G_{bd,ck}-\mathcal G_{cd,bk}\bigr),\\
\Gamma^{\alpha\beta}_{la,jk}&=\tfrac1{12}\bigl(2\mathcal H_{lj,ka}+\mathcal H_{lk,ja}\bigr),&\Gamma^{\alpha\alpha}_{la,jk}&=\tfrac1{12}\bigl(\mathcal H_{lj,ka}-\mathcal H_{lk,ja}\bigr),\\
\Gamma^{\alpha\beta}_{jk,bc}&=\tfrac16\bigl(2\mathcal K_{jb,kc}+\mathcal K_{jc,kb}\bigr),&\Gamma^{\alpha\alpha}_{jk,bc}&=\tfrac16\bigl(\mathcal K_{jb,kc}-\mathcal K_{jc,kb}\bigr),
\end{aligned}
$$

and the other elements are images. Weights that were averaged over $b,d$ or over $l,j$ have lost what is needed here; they serve the gradient alone.

<a id="derivative"></a>
## Derivative

Let $x$ be a nuclear coordinate and a superscript $x$ the derivative of AO integrals transformed with fixed coefficients. With the **relaxed** $D$, $\Omega_{\mu\nu}$ and $E^x_{\mathrm{trunc}}$ of [`RSP-EQ-007`](orbital-response.md#rsp-eq-007) and [`RSP-EQ-008`](orbital-response.md#rsp-eq-008) formed with this $D$ and the total $\Theta$

<a id="ccg-eq-064"></a>
**Equation `CCG-EQ-064`**

$$
\begin{aligned}
\frac{\mathrm dE}{\mathrm dx}={}&E^x_{\mathrm{nuc}}+\sum_{PQ}(n_P\delta_{PQ}+D_{PQ})h^x_{PQ}+\tfrac12\sum_{IJ}^{\mathrm{occ}}\langle IJ\Vert IJ\rangle^x+\sum_{PQ}D_{PQ}\sum_J^{\mathrm{occ}}\langle PJ\Vert QJ\rangle^x\\
&+\tfrac14\sum_{PQRS}(\Gamma_{\mathrm c})^{PQ}_{RS}\langle PQ\Vert RS\rangle^x-\sum_{\mu\nu}\Omega_{\mu\nu}S^x_{\mu\nu}+E^x_{\mathrm{trunc}} .
\end{aligned}
$$

It is [`RSP-EQ-009`](orbital-response.md#rsp-eq-009) with one term exchanged: $\tfrac14\sum\Gamma_{\mathrm c}\langle PQ\Vert RS\rangle^x$ over **all** orbitals replaces the whole of $\tfrac12\sum t_{IJ}^{AB}\langle IJ\Vert AB\rangle^x$. For the second-order energy both are the same number. No derivative of an orbital, an amplitude or a multiplier occurs.

Over basis functions the derivative is [`RSP-EQ-020`](correlated-gradients.md#rsp-eq-020) with the separable weight [`RSP-EQ-021`](correlated-gradients.md#rsp-eq-021) or [`RSP-EQ-023`](correlated-gradients.md#rsp-eq-023) of the relaxed $D$ and, in place of [`RSP-EQ-022`](correlated-gradients.md#rsp-eq-022),

<a id="ccg-eq-065"></a>
**Equation `CCG-EQ-065`**

$$
\Gamma^{\mathrm{ns}}_{\mu\nu\lambda\kappa}=\tfrac18\sum_{\pi\in\mathcal G}\Gamma^{0}_{\pi(\mu\nu\lambda\kappa)},\qquad
\Gamma^{0}_{\mu\nu\lambda\kappa}=\tfrac12\sum_{\sigma\tau}\sum_{pqrs}(\Gamma_{\mathrm c}^{\sigma\tau})_{pq,rs}C^{\sigma}_{\mu p}C^{\sigma}_{\nu r}C^{\tau}_{\lambda q}C^{\tau}_{\kappa s} ,
$$

where the group $\mathcal G$ of the eight permutations is that of [`RSP-EQ-122`](../../derivations/gradients/correlated-gradients.md#rsp-eq-122). The sum over canonical shell quartets [`RSP-EQ-025`](correlated-gradients.md#rsp-eq-025) holds for this weight, because it has the symmetry of the integrals. For the closed shell

<a id="ccg-eq-066"></a>
**Equation `CCG-EQ-066`**

$$
\Gamma^{0}_{\mu\nu\lambda\kappa}=\tfrac12\sum_{pqrs}(\Gamma_{\mathrm c}^{\mathrm{tot}})_{pq,rs}C_{\mu p}C_{\nu r}C_{\lambda q}C_{\kappa s}.
$$

The part with four virtual indices need not be formed over orbitals. In spin blocks it is $\tfrac12\sum_{\sigma\tau}w_{\sigma\tau}\sum_{ij}(X^{\sigma}\lambda_{ij}X^{\tau T})_{\mu\lambda}(C^{\sigma}t_{ij}C^{\tau T})_{\nu\kappa}$ with the coefficients $X$ of the [dressing](../cc/cc.md#cc-eq-006). For the closed shell its spin sum is $\sum_{ij}(X\tilde\lambda_{ij}X^{T})_{\mu\lambda}(Ct_{ij}C^{T})_{\nu\kappa}$ with $\tilde\lambda=2\lambda-\lambda'$.

The [sum rules](correlated-gradients.md#sum-rules) and the split into reference and correlation parts [`RSP-EQ-026`](correlated-gradients.md#rsp-eq-026) hold unchanged.

<a id="corrected-energy"></a>
## Energy that belongs to the derivative

Iterations end with small residuals: $\Omega$ of the amplitudes, $\eta$ of the multipliers, $f_{ai}$ or $g_{rp}$ of the determinant and $\mathbf y-\mathbf A\mathbf z$ of the response equation.

<a id="ccg-eq-067"></a>
**Equation `CCG-EQ-067`**

$$
E_{\mathrm{rc}}=E_{\mathrm{raw}}+\langle\lambda,\Omega\rangle+2\sum_{\sigma}\sum_{ai}z^{\sigma}_{ai}f^{\sigma}_{ai}\qquad\Bigl(\text{RHF: }2\sum_{ai}z_{ai}f_{ai},\quad\text{ROHF: }2\sum_{rp}z_{rp}g_{rp}\Bigr).
$$

$\lambda$ is that of the model in use and $E_{\mathrm{raw}}$ its total energy, $E_{(\mathrm T)}$ included if it is part of the model. For RHF $z$ is summed over the spins and $f$ is that of one spin. For ROHF $z_{rp}$ and $g_{rp}$ both belong to rotations of the common orbitals, before the semicanonical turn; $g_{rp}$ is the condition [`RSP-EQ-012`](rohf-response.md#rsp-eq-012) and not an element of the physical Fock matrix of a spin. $z$ stands **alone**; with $D_{ai}=D^{(0)}_{ai}+z_{ai}$ in its place the first-order error would come back.

- $E_{\mathrm{raw}}$ has in general an error of **first** order in $\Omega$ and in the residual of the determinant. That of $E_{\mathrm{rc}}$ is of second order: every term is a product of two residuals, one of which is $\Omega$ or that of the determinant. These are orders, not bounds; the factors contain inverses of $\mathsf J$ and of $\mathbf A$.
- The derivative [`CCG-EQ-064`](#ccg-eq-064) evaluated with these residuals keeps an error of **first** order in each of them. No correction is added to it.
- $E_{\mathrm{rc}}$ serves the comparison of energies along a path. The energy of the model that is reported is $E_{\mathrm{raw}}$.

For CCSD without $\lambda$ and $\Omega$ this is [`RSP-EQ-011`](orbital-response.md#rsp-eq-011).
