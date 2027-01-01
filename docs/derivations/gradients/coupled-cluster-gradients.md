# Gradient, corrected energy and density matrices of coupled cluster

M11, part A. Independent derivation, proposed, [reviewed and judged](../../verification/cc-gradients.md#review-a) on 2026-12-30 by AI agents; accepted by the owner on 2026-12-30. The results are in the [formulation](../../formulation/gradients/coupled-cluster-gradients.md). It puts the densities of [CCSD](../cc/ccsd-multipliers.md) and of the [triples](../cc/triples-gradient.md) into the Lagrangians of the response for [RHF and UHF](orbital-response.md#occupied-virtual-derivation) and [ROHF](rohf-response.md), and follows the steps of the [second-order energy](../mp2/mp2-density-matrices.md) for the matrices.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`CCG-EQ-161`](#ccg-eq-161) | Lagrangian with the conditions of the orbitals | [`CCG-EQ-064`](../../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-064) |
| [`CCG-EQ-162`](#ccg-eq-162) | The nonseparable term with ordinary integrals | [`CCG-EQ-065`](../../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-065) |
| [`CCG-EQ-163`](#ccg-eq-163) | Total derivative with respect to a general operator | [`CCG-EQ-063`](../../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-063) |
| [`CCG-EQ-164`](#ccg-eq-164) | Error of the corrected energy | [`CCG-EQ-067`](../../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-067) |
| [`CCG-EQ-165`](#ccg-eq-165) | Spin sum of a spin scalar and its inversion | [`CCG-EQ-068`](../../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-068) |
| [`CCG-EQ-166`](#ccg-eq-166) | Partial trace of the CCSD matrix before the symmetrization | [`CCG-EQ-070`](../../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-070) |
| [`CCG-EQ-167`](#ccg-eq-167) | Partial trace of the connected part of CCSD | [`CCG-EQ-070`](../../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-070) |
| [`CCG-EQ-168`](#ccg-eq-168) | Partial trace of the part of the triples | [`CCG-EQ-070`](../../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-070) |

## Assumptions

[CCG-AS-001 and CCG-AS-002](../cc/ccsd-multipliers.md#assumptions) and, with triples, [CCG-AS-004](../cc/triples-gradient.md#assumptions). For everything that contains the response in addition [RSP-AS-001 to RSP-AS-003](orbital-response.md#assumptions) and [RSP-AS-008](orbital-response.md#rsp-as-008), for ROHF [RSP-AS-003 and RSP-AS-005 to RSP-AS-007](rohf-response.md#assumptions). The identities between sums need none of them; this is said.

The energy of the model is $E_{\mathrm{ref}}+\mathcal J$ with $\mathcal J=E_{\mathrm{CCSD}}-E_{\mathrm{ref}}+\langle\lambda,\Omega\rangle$, and for CCSD(T) with $\mathcal L_3$ of [`CCG-EQ-131`](../cc/triples-gradient.md#ccg-eq-131) added. It fulfils RSP-AS-008 and RSP-AS-007: $\mathcal J$ is stationary in amplitudes, multipliers and triples; it depends on the orbitals through $f$ and the integrals; it does not change under rotations inside the active spaces ([`CC-EQ-108`](../cc/cc.md#cc-eq-108), [`CCG-EQ-137`](../cc/triples-gradient.md#ccg-eq-137)); and its derivative at fixed parameters is [`CCG-EQ-002`](../../formulation/cc/cc-gradient-conventions.md#ccg-eq-002) without $\mathrm dt$.

## Derivative

Add the conditions of the orbitals. For RHF and UHF, with $D=D^{(0)}$ plus the multipliers of $f_{MI}=0$ and $f_{AI}=0$,

<a id="ccg-eq-161"></a>
**Equation `CCG-EQ-161`**

$$
\mathcal L=E_{\mathrm{ref}}+\sum_{PQ}D_{PQ}f_{PQ}+\tfrac14\sum_{PQRS}(\Gamma_{\mathrm c})^{PQ}_{RS}\langle PQ\Vert RS\rangle-\sum_{PQ}\Omega_{PQ}(S_{PQ}-\delta_{PQ}).
$$

This is [`RSP-EQ-101`](orbital-response.md#rsp-eq-101) with $\mathcal J_t=\tfrac14\sum\Gamma_{\mathrm c}\langle PQ\Vert RS\rangle$; for ROHF [`RSP-EQ-112`](rohf-response.md#rsp-eq-112) in the same way. A change of the coefficients $\delta\chi_P=\sum_R\chi_RU_{RP}$ changes the four places of $\mathcal J_t$ equally and gives $\sum\Theta_{RP}U_{RP}$ with $\Theta$ of [`CCG-EQ-004`](../../formulation/cc/cc-gradient-conventions.md#ccg-eq-004), which is what RSP-AS-004 calls $\Theta$. Every step of [`RSP-EQ-106`](orbital-response.md#rsp-eq-106) and [`RSP-EQ-107`](orbital-response.md#rsp-eq-107) then holds, for ROHF those of its [derivative](rohf-response.md#rsp-eq-113). The partial derivative at fixed coefficients replaces the integrals in [`CCG-EQ-161`](#ccg-eq-161) by their derivatives. That is [`CCG-EQ-064`](../../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-064).

For the second-order energy $\Gamma_{\mathrm c}$ is $t_{PQ}^{RS}+t_{RS}^{PQ}$, and $\tfrac14\sum\Gamma_{\mathrm c}\langle\Vert\rangle=\tfrac12\sum t_{IJ}^{AB}\langle IJ\Vert AB\rangle$. The factor $\tfrac12$ of [`RSP-EQ-009`](../../formulation/gradients/orbital-response.md#rsp-eq-009) belongs to that sum and must not be kept when $\Gamma_{\mathrm c}$ takes its place.

*Over basis functions.* Because $\Gamma_{\mathrm c}$ is antisymmetric, the exchange part of $\langle PQ\Vert RS\rangle$ gives the same as the direct one:

<a id="ccg-eq-162"></a>
**Equation `CCG-EQ-162`**

$$
\tfrac14\sum_{PQRS}(\Gamma_{\mathrm c})^{PQ}_{RS}\langle PQ\Vert RS\rangle^x=\tfrac12\sum_{\sigma\tau}\sum_{pqrs}(\Gamma_{\mathrm c}^{\sigma\tau})_{pq,rs}(pr|qs)^{x,\sigma\tau}=\sum_{\mu\nu\lambda\kappa}\Gamma^0_{\mu\nu\lambda\kappa}(\mu\nu|\lambda\kappa)^x .
$$

For equal spins the two parts of the integral are the two halves; for opposite spins the direct part occurs in the two orders of the annihilation indices. The average over the eight permutations changes no contraction with real integrals, [`RSP-EQ-122`](correlated-gradients.md#rsp-eq-122), and gives [`CCG-EQ-065`](../../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-065). The average also makes the symmetrization of [`CCG-EQ-013`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-013) unnecessary for this weight.

The part with four virtual indices follows from $c_{abcd}=w\sum\lambda_{ij}^{ab}t_{ij}^{cd}$ with $X$ on $a,b$; in $\bar\Gamma_{\mathrm c}$ over AOs it is a product of two back-transformed pairs. For the closed shell $\tfrac12\cdot2\hat c$ and $\hat c_{abcd}=\sum\tilde\lambda_{ij}^{ab}t_{ij}^{cd}$.

## Matrices as derivatives

$\Gamma$ of [`CCG-EQ-061`](../../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-061) collects the coefficients of $h$ and of the integrals in $E_{\mathrm{ref}}+\sum Df+\tfrac14\sum\Gamma_{\mathrm c}\langle\Vert\rangle$. The first two terms are those of [`MPG-EQ-109`](../mp2/mp2-density-matrices.md#mpg-eq-109), the last one has the right form already. This is [`CCG-EQ-062`](../../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-062), an identity for any $D$ and $\Gamma_{\mathrm c}$. With $D^{(0)}$ of CCSD its value is $\mathcal L=E_{\mathrm{CCSD}}+\langle\lambda,\Omega\rangle$ by [`CCG-EQ-107`](../cc/ccsd-multipliers.md#ccg-eq-107), for any $t$ and $\lambda$. The triples add $\sum D^{(\mathrm T)}f+\tfrac14\sum\Gamma^{(\mathrm T)}\langle\Vert\rangle=E_{(\mathrm T)}$ by [`CCG-EQ-046`](../../formulation/cc/triples-gradient.md#ccg-eq-046): $-E_{(\mathrm T)}+E_f+2E_{\mathrm c}+2E_{\mathrm s}+E_f$.

Now let the Hamiltonian be $\hat H+\xi(\hat V+\hat W)$. $\mathcal L$ with the orbital conditions is stationary in all its variables, so only the explicit dependence remains:

<a id="ccg-eq-163"></a>
**Equation `CCG-EQ-163`**

$$
\frac{\mathrm dE}{\mathrm d\xi}=\left.\frac{\partial\mathcal L}{\partial\xi}\right|_{C,t,\lambda,D}=\sum_{PQ}V_{PQ}\gamma^P_Q[D]+\tfrac14\sum_{PQRS}W_{PQRS}\Gamma^{PQ}_{RS}[D].
$$

At fixed orbitals the conditions of the orbitals are absent and $D=D^{(0)}$. The steps that need more than integrals over real orbitals are those of [M10](../mp2/mp2-density-matrices.md#mpg-eq-110), and so are the arguments for uniqueness, for general operators and for RHF. The CCSD equations with a general real $\hat W$ are those of M9, which use no symmetry of integrals over real orbitals; the symmetrization [`CCG-EQ-013`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-013) uses only that $V$ and $W$ are symmetric.

*Two electrons.* For two active electrons every state of the active space with the same numbers of electrons of each spin and a component on $|0\rangle$ is, up to normalization, $e^{\hat T}|0\rangle$, and $\langle0|(1+\hat\Lambda)e^{-\hat T}$ is a left eigenvector for the same eigenvalue if $\Omega=0$ and $\eta=0$. $\hat H$ is symmetric and the eigenvalue is simple for a regular root, so that it is the transposed state divided by its squared norm. The matrices are then those of the state, and are symmetric before the symmetrization.

## Corrected energy

Collect all variables in $\zeta$: rotations of the orbitals, amplitudes, multipliers of all conditions. The energy with multipliers is stationary at the exact point. The canonical or semicanonical step fulfils the condition of the frozen core exactly, and $t_3$ solves its linear equation exactly. The other conditions have the residuals $f_{AI}$ or $g_{rp}$, and $\Omega$. The value of the Lagrangian at the computed point is $E_{\mathrm{raw}}+\langle\lambda,\Omega\rangle+2\sum zf$, and

<a id="ccg-eq-164"></a>
**Equation `CCG-EQ-164`**

$$
E_{\mathrm{rc}}-E=\langle\lambda-\lambda_\star,\Omega\rangle+2\sum_{AI}(z_{AI}-z^{\star}_{AI})f_{AI}+O\bigl((\kappa,\delta t)^2\bigr).
$$

$\kappa$ and $\delta t$ are of the order of the residual of the determinant and of $\Omega$; $\lambda-\lambda_\star$ and $z-z^\star$ are of first order in all residuals. So every term is of second order and contains $\Omega$ or the residual of the determinant at least once. $E$ is the energy of the exact solution nearby. For CCSD alone at fixed orbitals this is [`CCG-EQ-118`](../cc/ccsd-multipliers.md#ccg-eq-118), for the orbitals [`RSP-EQ-109`](orbital-response.md#rsp-eq-109) and [`RSP-EQ-119`](rohf-response.md#rsp-eq-119).
$D^{(0)}_{AI}f_{AI}$ is contained in $E_{\mathrm{raw}}$ and $\langle\lambda,\Omega\rangle$ already, as [`CCG-EQ-062`](../../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-062) shows; writing $D_{AI}$ for $z_{AI}$ would count it twice. The derivative is no stationary function of its variables and keeps the first order, [`CCG-EQ-119`](../cc/ccsd-multipliers.md#ccg-eq-119).

## Spin sum of a closed shell

For a spin scalar the matrices do not change under rotations of the spins, hence $\Gamma^{\sigma\sigma}_{pq,rs}=\Gamma^{\alpha\beta}_{pq,rs}-\Gamma^{\alpha\beta}_{pq,sr}$ and $\Gamma^{\alpha\beta}=\Gamma^{\beta\alpha}$. With a prime for exchanged last indices

<a id="ccg-eq-165"></a>
**Equation `CCG-EQ-165`**

$$
\Gamma^{\mathrm{tot}}=2\Gamma^{\alpha\beta}+2(\Gamma^{\alpha\beta}-\Gamma^{\alpha\beta}{}')=4\Gamma^{\alpha\beta}-2\Gamma^{\alpha\beta}{}',\qquad2\Gamma^{\mathrm{tot}}+\Gamma^{\mathrm{tot}}{}'=6\Gamma^{\alpha\beta},
$$

which is [`CCG-EQ-068`](../../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-068). It uses the spin symmetry of the solution and is not valid for a root that breaks it. The relation holds for the products $D\wedge n$ with $D^{\alpha}=D^{\beta}$ as well. With $\mathcal G^{\sigma\tau}=2\Gamma$, $\mathcal H^{\sigma\tau}=2\Gamma$, $\mathcal K^{\sigma\tau}=\Gamma$ summed over the spins, and the exchange of the last pair written as an exchange of the first pair of the images, [`CCG-EQ-069`](../../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-069) follows, for example $\Gamma^{\mathrm{tot}}_{bc,kd}=\Gamma^{\mathrm{tot}}_{cb,dk}=\tfrac12\mathcal G_{cd,bk}$.

## Partial traces

*CCSD.* By [`CCG-EQ-107`](../cc/ccsd-multipliers.md#ccg-eq-107) $\bar\gamma$ and $\bar\Gamma$ are matrix elements between $\langle L|=\langle0|(1+\hat\Lambda)e^{-\hat T}$ and $|R\rangle=e^{\hat T}|0\rangle$, with $\langle L|R\rangle=1$. Both conserve the numbers of electrons, so that $\sum_{R\in\tau}a_R^{\dagger}a_R$ acts on $|R\rangle$ as $N_\tau$. For $P,Q$ of spin $\sigma$

<a id="ccg-eq-166"></a>
**Equation `CCG-EQ-166`**

$$
\sum_{R\in\tau}\bar\Gamma_{PRQR}=\sum_{R\in\tau}\langle L|a_P^{\dagger}a_R^{\dagger}a_Ra_Q|R\rangle=(N_{\tau}-\delta_{\sigma\tau})\bar\gamma_{PQ},\qquad\sum_{P\in\sigma}\bar\gamma_{PP}=N_{\sigma}.
$$

No equation for $t$ or $\lambda$ is used, and the symmetrization keeps the relation. The products with $n$ have the traces of [`MPG-EQ-112`](../mp2/mp2-density-matrices.md#mpg-eq-112) for any symmetric $D$ without trace. Subtracting them with $D=D^{(0)}$ leaves for the connected part of CCSD

<a id="ccg-eq-167"></a>
**Equation `CCG-EQ-167`**

$$
\sum_{R\in\tau}(\Gamma_{\mathrm c})^{PR}_{QR}=-\delta_{\sigma\tau}(1-n_P-n_Q)D^{(0)}_{PQ}.
$$

*Triples.* The blocks with a trace are those with three indices of one kind. With $P,Q=I,A$ they contribute

<a id="ccg-eq-168"></a>
**Equation `CCG-EQ-168`**

$$
\sum_{B\in\tau}\Gamma^{(\mathrm T)}_{IBAB}+\sum_{J\in\tau}\Gamma^{(\mathrm T)}_{IJAJ}=\tfrac14\sum_{JKBC}y_{IJK}^{ABC}t_{JK}^{BC}\bigl(\delta_{B\in\tau}-\delta_{J\in\tau}\bigr)=0,
$$

where $\delta_{B\in\tau}$ is one if $B$ has the spin $\tau$. The sum over $B$ may be replaced by half the number of indices of spin $\tau$ among $B,C$, that over $J$ by half the number among $J,K$; the double conserves the spins, so both are equal. All other blocks have no trace. For the matrix with any $D$ the products with $n$ give $\delta_{\sigma\tau}(1-n_P-n_Q)D_{PQ}$ and the connected part takes away $D^{(0)}-D^{(\mathrm T)}$, the part of CCSD. What remains is [`CCG-EQ-070`](../../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-070). In the whole trace $\sum_P(1-2n_P)[D^{(\mathrm T)}+D-D^{(0)}]_{PP}$ the multipliers have no diagonal elements, and $\sum_ID^{(\mathrm T)}_{II}=-\sum_AD^{(\mathrm T)}_{AA}$.

<a id="gradient-checks"></a>
## Transformations and checks

Exact rational arithmetic in [`verify_cc_gradient.py`](../../../tools/symbolic/verify_cc_gradient.py) (CTest `symbolic-cc-gradient-derivative`, `symbolic-cc-gradient-matrices`, `symbolic-cc-gradient-energy`). The amplitudes of the models are chosen first, as rational numbers, and the Hamiltonian is then determined so that they solve the CCSD equations and the determinant is stationary; the multipliers and the response equation are solved exactly. The reference carries the first derivative of every number through a change of $h$, the integrals and the overlap: orbitals from the conditions of the determinant and of the core, amplitudes from $\Omega=0$, triples from their linear equation. It contains no multiplier. Finite evidence.

| ID | Transformation | Check |
| --- | --- | --- |
| `CCG-TR-013` | [`RSP-EQ-126`](orbital-response.md#rsp-eq-126) to [`RSP-EQ-129`](orbital-response.md#rsp-eq-129) → [`RSP-EQ-028`](../../formulation/gradients/orbital-response.md#rsp-eq-028) to [`RSP-EQ-030`](../../formulation/gradients/orbital-response.md#rsp-eq-030) | Antisymmetric part of $\mathcal X$ at a residual with $\mathbf z$ that does not solve its equation; the block of $D^{(0)}$ left out at a stationary determinant; closed shell against spin orbitals |
| `CCG-TR-014` | [`CCG-EQ-161`](#ccg-eq-161) → [`CCG-EQ-064`](../../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-064) | Total derivative of $E_{\mathrm{CCSD}}$ and $E_{\mathrm{CCSD(T)}}$ with a changing overlap, for UHF, RHF and ROHF conditions and a frozen core that turns separately in each spin. At the point the orbitals of the ROHF model are common and semicanonical at once. The closed-shell equations once more from end to end, with quantities summed over the spins. Controls: no frozen–active multipliers, no commutator, block overwritten |
| `CCG-TR-015` | [`CCG-EQ-163`](#ccg-eq-163) → [`CCG-EQ-061`](../../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-061) to [`CCG-EQ-063`](../../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-063) | Both pairs of matrices against the derivative with respect to random $\hat V$ and $\hat W$, general and not of the form of repulsion integrals, for RHF unchanged if the spins are exchanged; at fixed and at following orbitals; the energies |
| `CCG-TR-016` | [`CCG-EQ-164`](#ccg-eq-164) → [`CCG-EQ-067`](../../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-067) | First-order coefficient of $E_{\mathrm{rc}}$ for simultaneous errors of orbitals, $t$, $\lambda$ and $z$ is zero. Control: $D_{AI}$ in place of $z_{AI}$. The size of the second order is not checked |
| `CCG-TR-017` | [`CCG-EQ-165`](#ccg-eq-165) → [`CCG-EQ-068`](../../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-068), [`CCG-EQ-069`](../../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-069) | Spin blocks of the closed shell from the sums, for CCSD and for the weights of the triples. Control: averaged weights |
| `CCG-TR-018` | [`CCG-EQ-166`](#ccg-eq-166) to [`CCG-EQ-168`](#ccg-eq-168) → [`CCG-EQ-070`](../../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-070) | Partial traces for each removed spin, both models, unrelaxed and relaxed; arbitrary amplitudes and multipliers |
| `CCG-TR-019` | [`CCG-EQ-162`](#ccg-eq-162) → [`CCG-EQ-065`](../../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-065), [`CCG-EQ-066`](../../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-066) | Weights over functions against the sum over spin orbitals for integrals with the eightfold symmetry; the part with four virtual indices from back-transformed pairs |
| `CCG-TR-020` | Two active electrons | Matrices of a full CI vector with one frozen orbital |

Not checked here: dropped overlap modes. Their term contains $\mathcal X$ with its AO row and nothing of the method ([`RSP-EQ-107`](orbital-response.md#rsp-eq-107)), and it was checked with the second-order energy.
