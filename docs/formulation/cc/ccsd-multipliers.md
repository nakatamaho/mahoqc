# Multipliers and densities of CCSD

M11, part A. Proposed, [reviewed and judged](../../verification/cc-gradients.md#review-a) on 2026-12-30 by AI agents; accepted by the owner on 2026-12-30. This document defines what a derivative of the CCSD energy needs from the amplitudes: the multipliers $\lambda$, the unrelaxed density correction $D^{(0)}$, the connected two-particle part $\Gamma_{\mathrm c}$ and $\Theta$. For CCSD(T) the same equations are used with a [source](triples-gradient.md); the orbitals follow in the [response](../gradients/orbital-response.md#occupied-virtual-block).
Factors, spin sums and the hand-over are fixed in the [conventions](cc-gradient-conventions.md). See the [derivation](../../derivations/cc/ccsd-multipliers.md), the [notation](../notation.md#m11-notation) and the [notes](../../notes/cc/m11-cc-gradients-notes.md#comparison). Energies are in hartree.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`CCG-EQ-005`](#ccg-eq-005) | Lagrangian of CCSD | [`CCG-EQ-005`](#ccg-eq-005) |
| [`CCG-EQ-006`](#ccg-eq-006) | Condition for the multipliers | [`CCG-EQ-006`](#ccg-eq-006) |
| [`CCG-EQ-007`](#ccg-eq-007) | Coefficients of the dressed Fock matrix | [`CCG-EQ-007`](#ccg-eq-007) |
| [`CCG-EQ-008`](#ccg-eq-008) | Coefficients of the dressed integrals | [`CCG-EQ-008`](#ccg-eq-008) |
| [`CCG-EQ-009`](#ccg-eq-009) | Singles equation, spin orbitals | [`CCG-EQ-009`](#ccg-eq-009) |
| [`CCG-EQ-010`](#ccg-eq-010) | Doubles equation, spin orbitals | [`CCG-EQ-010`](#ccg-eq-010) |
| [`CCG-EQ-011`](#ccg-eq-011) | Ring intermediate of the multipliers | [`CCG-EQ-011`](#ccg-eq-011) |
| [`CCG-EQ-012`](#ccg-eq-012) | Densities of the undressed operator | [`CCG-EQ-012`](#ccg-eq-012) |
| [`CCG-EQ-013`](#ccg-eq-013) | Symmetric densities | [`CCG-EQ-013`](#ccg-eq-013) |
| [`CCG-EQ-014`](#ccg-eq-014) | Order one written out | [`CCG-EQ-014`](#ccg-eq-014) |
| [`CCG-EQ-015`](#ccg-eq-015) | Order one of the dressed operator in spin blocks | [`CCG-EQ-015`](#ccg-eq-015) |
| [`CCG-EQ-016`](#ccg-eq-016) | Ring contractions of multipliers with amplitudes | [`CCG-EQ-016`](#ccg-eq-016) |
| [`CCG-EQ-017`](#ccg-eq-017) | Order two of the dressed operator in spin blocks | [`CCG-EQ-017`](#ccg-eq-017) |
| [`CCG-EQ-018`](#ccg-eq-018) | Its block with two holes and two particles | [`CCG-EQ-018`](#ccg-eq-018) |
| [`CCG-EQ-019`](#ccg-eq-019) | Ring intermediates in spin blocks | [`CCG-EQ-019`](#ccg-eq-019) |
| [`CCG-EQ-020`](#ccg-eq-020) | Same-spin doubles equation | [`CCG-EQ-020`](#ccg-eq-020) |
| [`CCG-EQ-021`](#ccg-eq-021) | Opposite-spin doubles equation | [`CCG-EQ-021`](#ccg-eq-021) |
| [`CCG-EQ-022`](#ccg-eq-022) | Transposed ladder over AO pairs | [`CCG-EQ-022`](#ccg-eq-022) |
| [`CCG-EQ-023`](#ccg-eq-023) | Fock matrix with the dressed density | [`CCG-EQ-023`](#ccg-eq-023) |
| [`CCG-EQ-024`](#ccg-eq-024) | Singles equation in spin blocks | [`CCG-EQ-024`](#ccg-eq-024) |
| [`CCG-EQ-025`](#ccg-eq-025) | Products of single multipliers with integrals | [`CCG-EQ-025`](#ccg-eq-025) |
| [`CCG-EQ-026`](#ccg-eq-026) | Densities in spin blocks | [`CCG-EQ-026`](#ccg-eq-026) |
| [`CCG-EQ-027`](#ccg-eq-027) | Closed shell: order one of the dressed operator | [`CCG-EQ-027`](#ccg-eq-027) |
| [`CCG-EQ-028`](#ccg-eq-028) | Closed shell: order two of the dressed operator | [`CCG-EQ-028`](#ccg-eq-028) |
| [`CCG-EQ-029`](#ccg-eq-029) | Closed shell: ring intermediates | [`CCG-EQ-029`](#ccg-eq-029) |
| [`CCG-EQ-030`](#ccg-eq-030) | Closed shell: doubles equation | [`CCG-EQ-030`](#ccg-eq-030) |
| [`CCG-EQ-031`](#ccg-eq-031) | Closed shell: singles equation | [`CCG-EQ-031`](#ccg-eq-031) |
| [`CCG-EQ-032`](#ccg-eq-032) | Closed shell: densities | [`CCG-EQ-032`](#ccg-eq-032) |
| [`CCG-EQ-033`](#ccg-eq-033) | Contraction with a free AO row | [`CCG-EQ-033`](#ccg-eq-033) |
| [`CCG-EQ-034`](#ccg-eq-034) | Its use for three virtual indices | [`CCG-EQ-034`](#ccg-eq-034) |
| [`CCG-EQ-035`](#ccg-eq-035) | Fock map of a nonsymmetric matrix | [`CCG-EQ-035`](#ccg-eq-035) |
| [`CCG-EQ-036`](#ccg-eq-036) | $\Theta$ of CCSD from dressed blocks | [`CCG-EQ-036`](#ccg-eq-036) |
| [`CCG-EQ-037`](#ccg-eq-037) | $\Theta$ of CCSD, closed shell | [`CCG-EQ-037`](#ccg-eq-037) |

## Setting

Real orthonormal orbitals, in general not canonical. $f$ is the physical Fock matrix [`CC-EQ-001`](cc.md#cc-eq-001); **no element of $f$ is assumed to vanish**, so ROHF needs no extra term. $I,J,K,L$ are active occupied, $A,B,C,D$ virtual, $P,Q,R,S$ general spin orbitals. Sums in amplitudes, multipliers and intermediates run over active orbitals; the occupied trace in $\tilde f$ contains the frozen ones.
Dressed quantities, $\mathcal F_{BC}$, $\mathcal F_{KJ}$ and $\mathcal W_{KLIJ}$ are those of [`CC-EQ-004`](cc.md#cc-eq-004) to [`CC-EQ-010`](cc.md#cc-eq-010). $P(\cdot)$ is defined [there](cc.md#scope). The assumptions CCG-AS-001 to CCG-AS-003 are in the [derivation](../../derivations/cc/ccsd-multipliers.md#assumptions).

<a id="ccg-eq-005"></a>
**Equation `CCG-EQ-005`**

$$
\mathcal L(t,\lambda)=E_{\mathrm{CCSD}}(t)+\langle\lambda,\Omega(t)\rangle=\langle0|(1+\hat\Lambda)e^{-\hat T}\hat He^{\hat T}|0\rangle,\qquad
\hat\Lambda=\sum_{IA}\lambda_I^Aa_I^{\dagger}a_A+\tfrac14\sum_{IJAB}\lambda_{IJ}^{AB}a_I^{\dagger}a_J^{\dagger}a_Ba_A .
$$

Stationarity in $\lambda$ is $\Omega=0$. Stationarity in $t$ is

<a id="ccg-eq-006"></a>
**Equation `CCG-EQ-006`**

$$
\eta\equiv\frac{\partial E_{\mathrm{CCSD}}}{\partial t}+\mathsf J^{T}\lambda=0,\qquad\langle\lambda,\mathsf Jr\rangle=\langle\mathsf J^{T}\lambda,r\rangle\ \text{for every }r ,
$$

with the Jacobian $\mathsf J$ of [`CC-EQ-024`](cc.md#cc-eq-024) and the product [`CCG-EQ-001`](cc-gradient-conventions.md#ccg-eq-001). The system is linear in $\lambda$ and its matrix is not symmetric.

<a id="spin-orbital"></a>
## Spin orbitals

$\mathcal L$ is linear in the dressed Fock matrix and the dressed integrals ([`CCG-EQ-101`](../../derivations/cc/ccsd-multipliers.md#ccg-eq-101)). The coefficients of $\tilde f_{PQ}$ are

<a id="ccg-eq-007"></a>
**Equation `CCG-EQ-007`**

$$
\begin{aligned}
d_{AI}&=\lambda_I^A,\\
d_{KC}&=\sum_{IA}\lambda_I^At_{IK}^{AC},\\
d_{BC}&=\tfrac12\sum_{IJA}\lambda_{IJ}^{BA}t_{IJ}^{CA},\\
d_{KJ}&=-\tfrac12\sum_{IAB}\lambda_{JI}^{AB}t_{KI}^{AB},
\end{aligned}
$$

and those of $\tfrac14\langle PQ\Vert RS\rangle^{\sim}$

<a id="ccg-eq-008"></a>
**Equation `CCG-EQ-008`**

$$
\begin{aligned}
c_{ABIJ}&=\lambda_{IJ}^{AB},\\
c_{ABCD}&=\tfrac12\sum_{IJ}\lambda_{IJ}^{AB}t_{IJ}^{CD},\\
c_{KLIJ}&=\tfrac12\sum_{AB}\lambda_{IJ}^{AB}t_{KL}^{AB},\\
c_{KBCJ}&=\sum_{IA}\lambda_{IJ}^{AB}t_{IK}^{AC},\\
c_{AKCD}&=\sum_I\lambda_I^At_{IK}^{CD},\\
c_{KLIC}&=-\sum_A\lambda_I^At_{KL}^{AC},\\
c_{KLCD}&=t_{KL}^{CD}+\tfrac12\sum_{IJ}c_{KLIJ}t_{IJ}^{CD}+P(KL)\sum_{JB}c_{KBCJ}t_{JL}^{BD}+P(KL)\sum_Jd_{KJ}t_{JL}^{CD}-P(CD)\sum_Bd_{BC}t_{KL}^{BD}.
\end{aligned}
$$

$c$ is antisymmetric in its first and in its last pair, which gives the other orders, for example $c_{BKCJ}=-c_{KBCJ}$. Blocks that are not listed are zero, in particular $c_{AIJK}$ and $c_{ABCI}$. Neither $d$ nor $c$ contains $t_I^A$. The ring term in $c_{KLCD}$ has the **full** factor one, although $\mathcal W_{KBCJ}$ has one half.

<a id="ccg-eq-009"></a>
**Equation `CCG-EQ-009`**

$$
\begin{aligned}
\eta_I^A={}&\tilde f_{IA}+\sum_P\tilde f_{PA}d_{PI}-\sum_Q\tilde f_{IQ}d_{AQ}+\sum_{PQ}d_{PQ}\langle PI\Vert QA\rangle^{\sim}\\
&+\tfrac12\sum_{PQR}\langle PQ\Vert AR\rangle^{\sim}c_{PQIR}-\tfrac12\sum_{QRS}\langle IQ\Vert RS\rangle^{\sim}c_{AQRS}.
\end{aligned}
$$

<a id="ccg-eq-010"></a>
**Equation `CCG-EQ-010`**

$$
\begin{aligned}
\eta_{IJ}^{AB}={}&\langle IJ\Vert AB\rangle+P(IJ)P(AB)\lambda_I^A\tilde f_{JB}+P(IJ)\sum_C\lambda_I^C\langle CJ\Vert AB\rangle^{\sim}-P(AB)\sum_K\lambda_K^A\langle IJ\Vert KB\rangle^{\sim}\\
&+P(AB)\sum_C\lambda_{IJ}^{AC}\mathcal F_{CB}-P(IJ)\sum_K\lambda_{IK}^{AB}\mathcal F_{JK}+\tfrac12\sum_{CD}\lambda_{IJ}^{CD}\langle CD\Vert AB\rangle^{\sim}+\tfrac12\sum_{KL}\lambda_{KL}^{AB}\mathcal W_{IJKL}\\
&+P(IJ)P(AB)\sum_{KC}\lambda_{IK}^{AC}\overline{\mathcal W}_{JCBK}+\tfrac12\sum_{KL}c_{KLIJ}\langle KL\Vert AB\rangle\\
&-P(AB)\sum_Cd_{AC}\langle IJ\Vert CB\rangle+P(IJ)\sum_Kd_{KI}\langle KJ\Vert AB\rangle ,
\end{aligned}
$$

<a id="ccg-eq-011"></a>
**Equation `CCG-EQ-011`**

$$
\overline{\mathcal W}_{JCBK}=\langle JC\Vert BK\rangle^{\sim}+\sum_{LD}\langle JL\Vert BD\rangle t_{KL}^{CD}.
$$

$\overline{\mathcal W}$ is **not** $\mathcal W_{KBCJ}$ of [`CC-EQ-010`](cc.md#cc-eq-010): its second term has the factor one and not one half.

- Under rotations inside the active occupied and inside the virtual space $\lambda$ and $\eta$ transform like the amplitudes ([`CC-EQ-108`](../../derivations/cc/cc.md#cc-eq-108)).
- For two systems without interaction $E$ and $D^{(0)}$ are additive. The mixed $\lambda_{IJ}^{AB}$ with $I,A$ on one and $J,B$ on the other system is in general **not** zero, unlike the mixed amplitude, because of $\lambda_I^A\tilde f_{JB}$.
- To leading order $\lambda=t$, [`CC-EQ-120`](../../derivations/cc/cc.md#cc-eq-120).

## Densities in spin orbitals

Let $X$ and $Y$ be the matrices of the [dressing](cc.md#cc-eq-004) in the orbital basis: $X_{PP}=Y_{PP}=1$, $X_{IA}=-t_I^A$, $Y_{AI}=t_I^A$, all other elements zero. Let $\mathsf t$ have the only elements $\mathsf t_{IA}=t_I^A$, and for matrices $(U\wedge V)_{PQRS}=U_{PR}V_{QS}-U_{PS}V_{QR}$.

<a id="ccg-eq-012"></a>
**Equation `CCG-EQ-012`**

$$
\bar d=X\,d\,Y^{T},\qquad\bar D=\mathsf t+\bar d,\qquad
(\bar\Gamma_{\mathrm c})_{PQRS}=\sum_{P'Q'R'S'}X_{PP'}X_{QQ'}c_{P'Q'R'S'}Y_{RR'}Y_{SS'}+(\mathsf t\wedge\mathsf t+\bar d\wedge\mathsf t+\mathsf t\wedge\bar d)_{PQRS}.
$$

<a id="ccg-eq-013"></a>
**Equation `CCG-EQ-013`**

$$
D^{(0)}=\tfrac12(\bar D+\bar D^{T}),\qquad(\Gamma_{\mathrm c})^{PQ}_{RS}=\tfrac12\bigl[(\bar\Gamma_{\mathrm c})_{PQRS}+(\bar\Gamma_{\mathrm c})_{RSPQ}\bigr].
$$

The product $\mathsf t\wedge\mathsf t$ is written once. All elements with a frozen index are zero. "Connected" is only a name: $\Gamma_{\mathrm c}$ contains products with $\mathsf t$. Order one written out is

<a id="ccg-eq-014"></a>
**Equation `CCG-EQ-014`**

$$
\begin{aligned}
\bar D_{IJ}&=d_{IJ}-\sum_At_I^A\lambda_J^A,\\
\bar D_{AB}&=d_{AB}+\sum_I\lambda_I^At_I^B,\\
\bar D_{AI}&=\lambda_I^A,\\
\bar D_{IA}&=t_I^A+d_{IA}+\sum_Jd_{IJ}t_J^A-\sum_Bt_I^Bd_{BA}-\sum_{JB}t_I^B\lambda_J^Bt_J^A .
\end{aligned}
$$

For the CCSD model this $D^{(0)}$ and this $\Gamma_{\mathrm c}$ belong to [`CCG-EQ-002`](cc-gradient-conventions.md#ccg-eq-002). The matrices of order one and two, their energy and their traces are in [another document](../gradients/coupled-cluster-gradients.md#density-matrices).

<a id="spin-blocks"></a>
## Spin blocks

For UHF and ROHF. $w_{\sigma\sigma}=\tfrac12$ and $w_{\sigma\bar\sigma}=1$. In $c^{\sigma\tau}_{pqrs}$ the indices $p,r$ have spin $\sigma$ and $q,s$ spin $\tau$, and $c^{\sigma\tau}_{pqrs}=c^{\tau\sigma}_{qpsr}$. The blocks $\beta\alpha$ of $\lambda$ and $t$ follow from [`CC-EQ-012`](cc.md#cc-eq-012).

<a id="ccg-eq-015"></a>
**Equation `CCG-EQ-015`**

$$
\begin{aligned}
d^{\sigma}_{ai}&=\lambda_i^{a,\sigma},\\
d^{\sigma}_{kc}&=\sum_{\tau}\sum_{ia}\lambda_i^{a,\tau}t_{ik}^{ac,\tau\sigma},\\
d^{\sigma}_{bc}&=\sum_{\tau}w_{\sigma\tau}\sum_{ija}\lambda_{ij}^{ba,\sigma\tau}t_{ij}^{ca,\sigma\tau},\\
d^{\sigma}_{kj}&=-\sum_{\tau}w_{\sigma\tau}\sum_{iab}\lambda_{ji}^{ab,\sigma\tau}t_{ki}^{ab,\sigma\tau}.
\end{aligned}
$$

The contractions of a double with a double over one hole and one particle are, with $kc$ of spin $\sigma$ and $bj$ of spin $\tau$ in the first and $kj$ of spin $\sigma$ and $bc$ of spin $\bar\sigma$ in the second,

<a id="ccg-eq-016"></a>
**Equation `CCG-EQ-016`**

$$
\begin{aligned}
\mathfrak R^{\sigma\tau}_{kc,bj}&=\sum_{\rho}\sum_{ia}\lambda_{ij}^{ab,\rho\tau}t_{ik}^{ac,\rho\sigma},\\
\mathfrak S^{\sigma}_{kj,bc}&=\sum_{ia}\lambda_{ji}^{ab,\sigma\bar\sigma}t_{ki}^{ac,\sigma\bar\sigma}.
\end{aligned}
$$

<a id="ccg-eq-017"></a>
**Equation `CCG-EQ-017`**

$$
\begin{aligned}
c^{\sigma\tau}_{abij}&=\lambda_{ij}^{ab,\sigma\tau},\\
c^{\sigma\tau}_{abcd}&=w_{\sigma\tau}\sum_{ij}\lambda_{ij}^{ab,\sigma\tau}t_{ij}^{cd,\sigma\tau},\\
c^{\sigma\tau}_{klij}&=w_{\sigma\tau}\sum_{ab}\lambda_{ij}^{ab,\sigma\tau}t_{kl}^{ab,\sigma\tau},\\
c^{\sigma\tau}_{akcd}&=\sum_i\lambda_i^{a,\sigma}t_{ik}^{cd,\sigma\tau},\\
c^{\sigma\tau}_{klic}&=-\sum_a\lambda_i^{a,\sigma}t_{kl}^{ac,\sigma\tau},\\
c^{\sigma\tau}_{kbcj}&=\mathfrak R^{\sigma\tau}_{kc,bj},\\
c^{\sigma\sigma}_{kbjc}&=-\mathfrak R^{\sigma\sigma}_{kc,bj},\\
c^{\sigma\bar\sigma}_{kbjc}&=-\mathfrak S^{\sigma}_{kj,bc}.
\end{aligned}
$$

In the next equation all $c$ and doubles without spins belong to the block on the left:

<a id="ccg-eq-018"></a>
**Equation `CCG-EQ-018`**

$$
\begin{aligned}
c^{\sigma\sigma}_{klcd}={}&t_{kl}^{cd}+\tfrac12\sum_{ij}c_{klij}t_{ij}^{cd}+P(kl)\sum_{\rho}\sum_{bj}\mathfrak R^{\sigma\rho}_{kc,bj}t_{jl}^{bd,\rho\sigma}+P(kl)\sum_jd^{\sigma}_{kj}t_{jl}^{cd}-P(cd)\sum_bd^{\sigma}_{bc}t_{kl}^{bd},\\
c^{\alpha\beta}_{klcd}={}&t_{kl}^{cd}+\sum_{ij}c_{klij}t_{ij}^{cd}+\sum_{\rho}\sum_{bj}\mathfrak R^{\alpha\rho}_{kc,bj}t_{jl}^{bd,\rho\beta}+\sum_{bj}\mathfrak S^{\beta}_{lj,bc}t_{kj}^{bd}\\
&+\sum_jd^{\alpha}_{kj}t_{jl}^{cd}+\sum_jd^{\beta}_{lj}t_{kj}^{cd}-\sum_bd^{\alpha}_{bc}t_{kl}^{bd}-\sum_bd^{\beta}_{bd}t_{kl}^{cb}.
\end{aligned}
$$

### Doubles

In $\overline{\mathcal M}^{\sigma}$ all indices have spin $\sigma$; in $\overline{\mathcal N}^{\sigma}$ the pair $jb$ has spin $\sigma$ and $ck$ spin $\bar\sigma$; in $\overline{\mathcal L}^{\sigma}$ the pair $ik$ has spin $\sigma$ and $cb$ spin $\bar\sigma$.

<a id="ccg-eq-019"></a>
**Equation `CCG-EQ-019`**

$$
\begin{aligned}
\overline{\mathcal M}^{\sigma}_{jb,ck}&=(jb|ck)^{\sim\sigma\sigma}-(jk|cb)^{\sim\sigma\sigma}+\sum_{ld}\bigl[(jb|ld)-(jd|lb)\bigr]^{\sigma\sigma}t_{kl}^{cd,\sigma\sigma}+\sum_{ld}(jb|ld)^{\sigma\bar\sigma}t_{kl}^{cd,\sigma\bar\sigma},\\
\overline{\mathcal N}^{\sigma}_{jb,ck}&=(jb|ck)^{\sim\sigma\bar\sigma}+\sum_{ld}\bigl[(jb|ld)-(jd|lb)\bigr]^{\sigma\sigma}t_{kl}^{cd,\bar\sigma\sigma}+\sum_{ld}(jb|ld)^{\sigma\bar\sigma}t_{kl}^{cd,\bar\sigma\bar\sigma},\\
\overline{\mathcal L}^{\sigma}_{ik,cb}&=-(ik|cb)^{\sim\sigma\bar\sigma}+\sum_{ld}(id|lb)^{\sigma\bar\sigma}t_{kl}^{dc,\sigma\bar\sigma}.
\end{aligned}
$$

$\mathcal F^{\sigma}$ and $\mathcal W^{\sigma\tau}$ are those of [`CC-EQ-013`](cc.md#cc-eq-013) and [`CC-EQ-014`](cc.md#cc-eq-014), and $[pq|rs]=(pq|rs)-(ps|rq)$. In the first equation every quantity without a spin belongs to $\sigma\sigma$ or $\sigma$, in the second every one without a spin to $\alpha\beta$:

<a id="ccg-eq-020"></a>
**Equation `CCG-EQ-020`**

$$
\begin{aligned}
\eta_{ij}^{ab,\sigma\sigma}={}&[ia|jb]+P(ij)P(ab)\lambda_i^a\tilde f_{jb}+P(ij)\sum_c\lambda_i^c[ca|jb]^{\sim}-P(ab)\sum_k\lambda_k^a[ik|jb]^{\sim}\\
&+P(ab)\sum_c\lambda_{ij}^{ac}\mathcal F_{cb}-P(ij)\sum_k\lambda_{ik}^{ab}\mathcal F_{jk}+\sum_{cd}\lambda_{ij}^{cd}(ca|db)^{\sim}+\tfrac12\sum_{kl}\lambda_{kl}^{ab}\mathcal W_{ijkl}\\
&+P(ij)P(ab)\Bigl[\sum_{kc}\lambda_{ik}^{ac,\sigma\sigma}\overline{\mathcal M}^{\sigma}_{jb,ck}+\sum_{kc}\lambda_{ik}^{ac,\sigma\bar\sigma}\overline{\mathcal N}^{\sigma}_{jb,ck}\Bigr]\\
&+\sum_{kl}c_{klij}(ka|lb)-P(ab)\sum_cd_{ac}[ic|jb]+P(ij)\sum_kd_{ki}[ka|jb],
\end{aligned}
$$

<a id="ccg-eq-021"></a>
**Equation `CCG-EQ-021`**

$$
\begin{aligned}
\eta_{ij}^{ab,\alpha\beta}={}&(ia|jb)+\lambda_i^{a,\alpha}\tilde f^{\beta}_{jb}+\tilde f^{\alpha}_{ia}\lambda_j^{b,\beta}\\
&+\sum_c\lambda_i^{c,\alpha}(ca|jb)^{\sim}+\sum_c\lambda_j^{c,\beta}(ia|cb)^{\sim}-\sum_k\lambda_k^{a,\alpha}(ik|jb)^{\sim}-\sum_k\lambda_k^{b,\beta}(ia|jk)^{\sim}\\
&+\sum_c\lambda_{ij}^{ac}\mathcal F^{\beta}_{cb}+\sum_c\lambda_{ij}^{cb}\mathcal F^{\alpha}_{ca}-\sum_k\lambda_{ik}^{ab}\mathcal F^{\beta}_{jk}-\sum_k\lambda_{kj}^{ab}\mathcal F^{\alpha}_{ik}\\
&+\sum_{cd}\lambda_{ij}^{cd}(ca|db)^{\sim}+\sum_{kl}\lambda_{kl}^{ab}\mathcal W^{\alpha\beta}_{ijkl}\\
&+\sum_{kc}\lambda_{ik}^{ac,\alpha\alpha}\overline{\mathcal N}^{\beta}_{jb,ck}+\sum_{kc}\lambda_{ik}^{ac}\overline{\mathcal M}^{\beta}_{jb,ck}+\sum_{kc}\lambda_{jk}^{bc,\beta\beta}\overline{\mathcal N}^{\alpha}_{ia,ck}+\sum_{kc}\lambda_{kj}^{cb}\overline{\mathcal M}^{\alpha}_{ia,ck}\\
&+\sum_{kc}\lambda_{kj}^{ac}\overline{\mathcal L}^{\alpha}_{ik,cb}+\sum_{kc}\lambda_{ik}^{cb}\overline{\mathcal L}^{\beta}_{jk,ca}+\sum_{kl}c^{\alpha\beta}_{klij}(ka|lb)\\
&-\sum_cd^{\alpha}_{ac}(ic|jb)-\sum_cd^{\beta}_{bc}(ia|jc)+\sum_kd^{\alpha}_{ki}(ka|jb)+\sum_kd^{\beta}_{kj}(ia|kb).
\end{aligned}
$$

As in M9 every sum has the domain given by the spins of its indices, and a block with an empty index set is absent.

### Singles with the ladder in the AO basis

With $X$ and $Y$ over basis functions as in [`CC-EQ-006`](cc.md#cc-eq-006) and an index $p$ on them that runs over holes and particles, [`CC-EQ-035`](cc.md#cc-eq-035) gives $Q^{\sigma\tau}_{ij}(p,q)=\sum_{cd}(pc|qd)^{\sim\sigma\tau}t_{ij}^{cd,\sigma\tau}$ for the amplitudes. The multipliers need the same contraction with exchanged coefficients:

<a id="ccg-eq-022"></a>
**Equation `CCG-EQ-022`**

$$
\bar Q^{\sigma\tau}_{ij}(p,q)=\sum_{cd}(cp|dq)^{\sim\sigma\tau}\lambda_{ij}^{cd,\sigma\tau}
=\sum_{\nu\kappa}Y^{\sigma}_{\nu p}Y^{\tau}_{\kappa q}\sum_{\mu\lambda}(\mu\nu|\lambda\kappa)\sum_{cd}X^{\sigma}_{\mu c}X^{\tau}_{\lambda d}\lambda_{ij}^{cd,\sigma\tau}.
$$

$\bar Q^{\sigma\tau}_{ij}(p,q)=\bar Q^{\tau\sigma}_{ji}(q,p)$, and for equal spins $\bar Q^{\sigma\sigma}_{ij}(q,p)=-\bar Q^{\sigma\sigma}_{ij}(p,q)$. The projection $p,q=a,b$ is the term $\sum_{cd}\lambda_{ij}^{cd}(ca|db)^{\sim}$ of the doubles, with no further factor. The products of $d$ with integrals are one Fock matrix of the nonsymmetric density $XdY^{T}$:

<a id="ccg-eq-023"></a>
**Equation `CCG-EQ-023`**

$$
\hat f^{\sigma}_{ia}=\tilde f^{\sigma}_{ia}+\sum_{\tau}\sum_{pq}d^{\tau}_{pq}(pq|ia)^{\sim\tau\sigma}-\sum_{pq}d^{\sigma}_{pq}(pa|iq)^{\sim\sigma\sigma}.
$$

<a id="ccg-eq-024"></a>
**Equation `CCG-EQ-024`**

$$
\begin{aligned}
\eta_i^{a,\sigma}={}&\hat f^{\sigma}_{ia}+\sum_b\lambda_i^{b,\sigma}\mathcal F^{\sigma}_{ba}-\sum_j\lambda_j^{a,\sigma}\mathcal F^{\sigma}_{ij}+\sum_kd^{\sigma}_{ki}\tilde f^{\sigma}_{ka}-\sum_cd^{\sigma}_{ac}\tilde f^{\sigma}_{ic}\\
&+\sum_{\tau}\sum_j\bar Q^{\sigma\tau}_{ij}(a,j)+\sum_{\tau}\sum_{klj}c^{\sigma\tau}_{klij}(ka|lj)^{\sim\sigma\tau}\\
&-\sum_{\tau}\sum_{klb}\lambda_{kl}^{ab,\sigma\tau}(ik|bl)^{\sim\sigma\tau}-\sum_{\tau}w_{\sigma\tau}\sum_{klb}\lambda_{kl}^{ab,\sigma\tau}Q^{\sigma\tau}_{kl}(i,b)\\
&+\sum_{\tau}\sum_{kbc}(ba|kc)^{\sim\sigma\tau}\mathfrak R^{\tau\sigma}_{kc,bi}-\sum_{kbc}(ka|bc)^{\sim\sigma\sigma}\mathfrak R^{\sigma\sigma}_{kc,bi}-\sum_{kbc}(ka|bc)^{\sim\sigma\bar\sigma}\mathfrak S^{\sigma}_{ki,bc}\\
&-\sum_{\tau}\sum_{kjc}(ij|kc)^{\sim\sigma\tau}\mathfrak R^{\tau\sigma}_{kc,aj}+\sum_{kjc}(ic|kj)^{\sim\sigma\sigma}\mathfrak R^{\sigma\sigma}_{kc,aj}+\sum_{kjc}(ic|kj)^{\sim\sigma\bar\sigma}\mathfrak S^{\bar\sigma}_{kj,ac}.
\end{aligned}
$$

The beta singles take $\sum_i\bar Q^{\alpha\beta}_{ij}(i,b)$ from the same contraction as the alpha singles. The blocks of $c$ with one $\lambda_i^a$ do not appear: they are contained in $\mathcal F$. The products of a single multiplier with a two-electron integral in the doubles are

<a id="ccg-eq-025"></a>
**Equation `CCG-EQ-025`**

$$
\mathcal U^{\sigma\tau}_{ia,jb}=\sum_c\lambda_i^{c,\sigma}(ca|jb)^{\sim\sigma\tau}-\sum_k\lambda_k^{a,\sigma}(ik|jb)^{\sim\sigma\tau}
$$

as $P(ij)P(ab)\,\mathcal U^{\sigma\sigma}_{ia,jb}$ for equal spins and $\mathcal U^{\alpha\beta}_{ia,jb}+\mathcal U^{\beta\alpha}_{jb,ia}$ for opposite ones. The first sum is a block of integrals with the hole column $\sum_cX_{\mu c}\lambda_i^c$.

### Densities

With $\mathsf t^{\sigma}$, $\bar d^{\sigma}=X^{\sigma}d^{\sigma}Y^{\sigma T}$ and $\bar D^{\sigma}=\mathsf t^{\sigma}+\bar d^{\sigma}$ in orbitals

<a id="ccg-eq-026"></a>
**Equation `CCG-EQ-026`**

$$
\begin{aligned}
(\bar\Gamma_{\mathrm c}^{\sigma\tau})_{pq,rs}={}&\sum_{p'q'r's'}X^{\sigma}_{pp'}X^{\tau}_{qq'}c^{\sigma\tau}_{p'q'r's'}Y^{\sigma}_{rr'}Y^{\tau}_{ss'}+\mathsf t^{\sigma}_{pr}\mathsf t^{\tau}_{qs}+\bar d^{\sigma}_{pr}\mathsf t^{\tau}_{qs}+\mathsf t^{\sigma}_{pr}\bar d^{\tau}_{qs}\\
&-\delta_{\sigma\tau}\bigl(\mathsf t^{\sigma}_{ps}\mathsf t^{\sigma}_{qr}+\bar d^{\sigma}_{ps}\mathsf t^{\sigma}_{qr}+\mathsf t^{\sigma}_{ps}\bar d^{\sigma}_{qr}\bigr),
\end{aligned}
$$

then symmetrized as in [`CCG-EQ-013`](#ccg-eq-013).

<a id="closed-shell"></a>
## Closed shell

An RHF reference and the solution that is a spin scalar. $\lambda_i^a$ is that of one spin and $\lambda_{ij}^{ab}=\lambda_{ij}^{ab,\alpha\beta}$; the other blocks follow from the [conventions](cc-gradient-conventions.md#ccg-eq-001). $\tilde\lambda_{ij}^{ab}=2\lambda_{ij}^{ab}-\lambda_{ij}^{ba}$, $u_{ij}^{ab}=2t_{ij}^{ab}-t_{ij}^{ba}$, and $d$ is that of **one** spin:

<a id="ccg-eq-027"></a>
**Equation `CCG-EQ-027`**

$$
\begin{aligned}
d_{ai}&=\lambda_i^a,\\
d_{kc}&=\sum_{ia}\lambda_i^au_{ik}^{ac},\\
d_{bc}&=\sum_{ija}\tilde\lambda_{ij}^{ba}t_{ij}^{ca},\\
d_{kj}&=-\sum_{iab}\tilde\lambda_{ji}^{ab}t_{ki}^{ab}.
\end{aligned}
$$

Without a spin label $c_{pqrs}$ is $c^{\alpha\beta}_{pqrs}=c_{qpsr}$. It is enough, since $c^{\sigma\sigma}_{pqrs}=c_{pqrs}-c_{pqsr}$. In this section the pairs of $\mathfrak R$ and $\mathfrak S$ are both $kc,bj$:

<a id="ccg-eq-028"></a>
**Equation `CCG-EQ-028`**

$$
\begin{aligned}
\mathfrak S_{kc,bj}&=\sum_{ia}\lambda_{ij}^{ba}t_{ik}^{ca},\\
\mathfrak R_{kc,bj}&=\tfrac12\sum_{ia}\tilde\lambda_{ij}^{ab}u_{ik}^{ac}-\tfrac12\mathfrak S_{kc,bj},\\
c_{abij}&=\lambda_{ij}^{ab},\\
c_{abcd}&=\sum_{ij}\lambda_{ij}^{ab}t_{ij}^{cd},\\
c_{klij}&=\sum_{ab}\lambda_{ij}^{ab}t_{kl}^{ab},\\
c_{akcd}&=\sum_i\lambda_i^at_{ik}^{cd},\\
c_{klic}&=-\sum_a\lambda_i^at_{kl}^{ac},\\
c_{kbcj}&=\mathfrak R_{kc,bj},\\
c_{kbjc}&=-\mathfrak S_{kc,bj},\\
c_{klcd}&=t_{kl}^{cd}+\sum_{ij}c_{klij}t_{ij}^{cd}+\sum_{bj}\bigl[\mathfrak R_{kc,bj}u_{jl}^{bd}+\mathfrak S_{kc,bj}t_{jl}^{bd}+\mathfrak S_{lc,bj}t_{kj}^{bd}\bigr]\\
&\quad+\sum_jd_{kj}t_{jl}^{cd}-\sum_bd_{bc}t_{kl}^{bd}+\sum_jd_{lj}t_{jk}^{dc}-\sum_bd_{bd}t_{lk}^{bc}.
\end{aligned}
$$

With $\tilde F$ of the section [closed-shell CCSD](cc.md#closed-shell) and $\mathcal F$ of [`CC-EQ-021`](cc.md#cc-eq-021)

<a id="ccg-eq-029"></a>
**Equation `CCG-EQ-029`**

$$
\begin{aligned}
\overline{\mathcal N}_{jb,ck}&=(jb|ck)^{\sim}+\sum_{ld}\bigl[(jb|ld)u_{kl}^{cd}-(jd|lb)t_{kl}^{cd}\bigr],\\
\overline{\mathcal L}_{jk,cb}&=-(jk|cb)^{\sim}+\sum_{ld}(jd|lb)t_{kl}^{dc},
\end{aligned}
$$

<a id="ccg-eq-030"></a>
**Equation `CCG-EQ-030`**

$$
\begin{aligned}
\eta_{ij}^{ab}={}&(ia|jb)+\sum_{cd}\lambda_{ij}^{cd}(ca|db)^{\sim}+\sum_{kl}\lambda_{kl}^{ab}\Bigl[(ik|jl)^{\sim}+\sum_{cd}(ic|jd)t_{kl}^{cd}\Bigr]+\sum_{kl}c_{klij}(ka|lb)+\Upsilon_{ij}^{ab}+\Upsilon_{ji}^{ba},\\
\Upsilon_{ij}^{ab}={}&\lambda_i^a\tilde F_{jb}+\sum_c\lambda_i^c(ca|jb)^{\sim}-\sum_k\lambda_k^a(ik|jb)^{\sim}+\sum_c\lambda_{ij}^{ac}\mathcal F_{cb}-\sum_k\lambda_{ik}^{ab}\mathcal F_{jk}\\
&+\sum_{kc}\bigl[\tilde\lambda_{ik}^{ac}\overline{\mathcal N}_{jb,ck}+\lambda_{ik}^{ac}\overline{\mathcal L}_{jk,cb}+\lambda_{ik}^{cb}\overline{\mathcal L}_{jk,ca}\bigr]+\sum_kd_{ki}(ka|jb)-\sum_cd_{ac}(ic|jb).
\end{aligned}
$$

The singles use $\hat F_{ia}=\tilde F_{ia}+\sum_{pq}d_{pq}[2(pq|ia)^{\sim}-(pa|iq)^{\sim}]$, the ladders $Q$ and $\bar Q$ of the opposite-spin block, and $\mathfrak T=2\mathfrak R+\mathfrak S$, $\mathfrak V=2\mathfrak S+\mathfrak R$:

<a id="ccg-eq-031"></a>
**Equation `CCG-EQ-031`**

$$
\begin{aligned}
\eta_i^a={}&\hat F_{ia}+\sum_b\lambda_i^b\mathcal F_{ba}-\sum_j\lambda_j^a\mathcal F_{ij}+\sum_kd_{ki}\tilde F_{ka}-\sum_cd_{ac}\tilde F_{ic}+\sum_j\bigl[2\bar Q_{ij}(a,j)-\bar Q_{ij}(j,a)\bigr]\\
&+\sum_{klj}(2c_{klij}-c_{klji})(ka|lj)^{\sim}-\sum_{klb}\tilde\lambda_{kl}^{ab}\bigl[(ik|bl)^{\sim}+Q_{kl}(i,b)\bigr]\\
&+\sum_{kbc}\bigl[(ba|kc)^{\sim}\mathfrak T_{kc,bi}-(ka|bc)^{\sim}\mathfrak V_{kc,bi}\bigr]-\sum_{kjc}\bigl[(ij|kc)^{\sim}\mathfrak T_{kc,aj}-(ic|kj)^{\sim}\mathfrak V_{kc,aj}\bigr].
\end{aligned}
$$

The combinations $2\lambda-\lambda'$ and $2c-c'$, where the prime exchanges the last two indices, occur in the singles; the doubles need the bare $\lambda$ and $c$ too. The densities summed over both spins are, with $\mathsf t$ and $\bar d$ of one spin and $\hat c_{pqrs}=2c_{pqrs}-c_{pqsr}$,

<a id="ccg-eq-032"></a>
**Equation `CCG-EQ-032`**

$$
\begin{aligned}
\bar D&=2(\mathsf t+\bar d),\\
\sum_{\sigma\tau}(\bar\Gamma^{\sigma\tau}_{\mathrm c})_{pq,rs}&=2\sum_{p'q'r's'}X_{pp'}X_{qq'}\hat c_{p'q'r's'}Y_{rr'}Y_{ss'}+4\bigl(\mathsf t_{pr}\mathsf t_{qs}+\bar d_{pr}\mathsf t_{qs}+\mathsf t_{pr}\bar d_{qs}\bigr)-2\bigl(\mathsf t_{ps}\mathsf t_{qr}+\bar d_{ps}\mathsf t_{qr}+\mathsf t_{ps}\bar d_{qr}\bigr),
\end{aligned}
$$

then symmetrized as in [`CCG-EQ-013`](#ccg-eq-013).

<a id="ao-contractions"></a>
## Contractions with a free AO row

The terms with three virtual indices in the singles and all of $\Theta$ need the transpose of a block of integrals: a weight and three coefficient matrices go in, a matrix with a free AO row comes out.

<a id="ccg-eq-033"></a>
**Equation `CCG-EQ-033`**

$$
\mathfrak M_{\mu p}=\sum_{\nu\lambda\kappa}(\mu\nu|\lambda\kappa)\sum_{qrs}C^{(2)}_{\nu q}C^{(3)}_{\lambda r}C^{(4)}_{\kappa s}\,\mathfrak w_{p;qrs}.
$$

With the ladders separated and the single multiplier taken out as a factor, as described below, at most two of the four indices $p,q,r,s$ of every such weight of CCSD are virtual. For example

<a id="ccg-eq-034"></a>
**Equation `CCG-EQ-034`**

$$
\sum_{kbc}(ba|kc)^{\sim\sigma\tau}\mathfrak R^{\tau\sigma}_{kc,bi}=\sum_{\mu}C^{\sigma}_{\mu a}\mathfrak M_{\mu i},\qquad
C^{(2)}_{\nu b}=X^{\sigma}_{\nu b},\quad C^{(3)}_{\lambda k}=C^{\tau}_{\lambda k},\quad C^{(4)}_{\kappa c}=C^{\tau}_{\kappa c},\quad\mathfrak w_{i;bkc}=\mathfrak R^{\tau\sigma}_{kc,bi},
$$

and $(ka|bc)^{\sim}$ has $C^{(2)}=C_{\nu k}$, $C^{(3)}=X_{\lambda b}$, $C^{(4)}=C_{\kappa c}$. No integral with three or four virtual indices has to be formed.

For a matrix $B$ over orbitals of each spin, not symmetric, with the creation index first, let $B_{\lambda\kappa}=(CBC^{T})_{\lambda\kappa}$ and

<a id="ccg-eq-035"></a>
**Equation `CCG-EQ-035`**

$$
\Phi^{\sigma}[B]_{\mu\nu}=\sum_{\lambda\kappa}\Bigl[(\mu\nu|\lambda\kappa)\sum_{\tau}B^{\tau}_{\lambda\kappa}-(\mu\kappa|\lambda\nu)B^{\sigma}_{\lambda\kappa}\Bigr].
$$

With $v=\mathsf t+\bar d$, $X_{pp'}$ and $Y_{pp'}$ over orbitals and $\mu$ a bare AO index in place of a dressed one

<a id="ccg-eq-036"></a>
**Equation `CCG-EQ-036`**

$$
\begin{aligned}
\Theta^{\sigma}_{\mu p}&=\sum_{p'}\Theta'^{\sigma}_{\mu p'}X^{\sigma}_{pp'}+\sum_{r'}\Theta''^{\sigma}_{\mu r'}Y^{\sigma}_{pr'}+\bigl(\Phi^{\sigma}[v]C\mathsf t^{T}+\Phi^{\sigma}[\mathsf t]C\bar d^{T}+\Phi^{\sigma}[v^{T}]C\mathsf t+\Phi^{\sigma}[\mathsf t^{T}]C\bar d\bigr)_{\mu p},\\
\Theta'^{\sigma}_{\mu p}&=\sum_{\tau}\sum_{qrs}(\mu r|qs)^{\sim\sigma\tau}c^{\sigma\tau}_{pqrs},\qquad
\Theta''^{\sigma}_{\mu r}=\sum_{\tau}\sum_{pqs}(\mu p|qs)^{\sim\sigma\tau}c^{\sigma\tau}_{pqrs}.
\end{aligned}
$$

In the matrix products $C$, $\mathsf t$ and $\bar d$ have spin $\sigma$. In $\Theta'$ $r,s$ are annihilation indices, with $Y$, and $q$ is a creation index, with $X$. In $\Theta''$ $p$ and $q$ are creation indices, with $X$, and $s$ has $Y$: there the place after $\mu$ carries the coefficient $X$. The parts with $c_{abcd}$ are ladders with the unit matrix over AOs in one place, $w_{\sigma\tau}\sum_{ijb}\lambda_{ij}^{ab,\sigma\tau}Q^{\sigma\tau}_{ij}(\mu,b)$ in $\Theta'_{\mu a}$ and $w_{\sigma\tau}\sum_{ijd}t_{ij}^{cd,\sigma\tau}\bar Q^{\sigma\tau}_{ij}(\mu,d)$ in $\Theta''_{\mu c}$. Those with $c_{akcd}$ contain a single multiplier as a factor.

For the closed shell $\Phi[B]_{\mu\nu}=\sum_{\lambda\kappa}[2(\mu\nu|\lambda\kappa)-(\mu\kappa|\lambda\nu)]B_{\lambda\kappa}$ with $B$ of one spin, and the sum over both spins is

<a id="ccg-eq-037"></a>
**Equation `CCG-EQ-037`**

$$
\begin{aligned}
\Theta_{\mu p}&=2\Bigl[\sum_{p'}\Theta'_{\mu p'}X_{pp'}+\sum_{r'}\Theta''_{\mu r'}Y_{pr'}+\bigl(\Phi[v]C\mathsf t^{T}+\Phi[\mathsf t]C\bar d^{T}+\Phi[v^{T}]C\mathsf t+\Phi[\mathsf t^{T}]C\bar d\bigr)_{\mu p}\Bigr],\\
\Theta'_{\mu p}&=\sum_{qrs}(\mu r|qs)^{\sim}\hat c_{pqrs},\qquad
\Theta''_{\mu r}=\sum_{pqs}(\mu p|qs)^{\sim}\hat c_{pqrs}.
\end{aligned}
$$

<a id="multiplier-iteration"></a>
## Iteration and residual

The step is $\delta\lambda=\eta/\Delta$ with the $\Delta$ of [`CC-EQ-023`](cc.md#cc-eq-023), starting from $\lambda=t$; for ROHF in semicanonical orbitals. Extrapolation is that of [M9](cc.md#solution) with $\delta\lambda$ and the scalar product [`CCG-EQ-001`](cc-gradient-conventions.md#ccg-eq-001). Only $\eta=0$ defines the solution. The measure of convergence is $\lVert\eta\rVert$ in this product, in hartree, formed again from the returned $\lambda$, and not the step. The energy does not depend on $\lambda$ to first order and is no criterion.
A gradient needs both $\lVert\Omega\rVert$ and $\lVert\eta\rVert$ small, because both enter its error linearly, [`CCG-EQ-120`](../../derivations/cc/ccsd-multipliers.md#ccg-eq-120). Neither is a bound of an error: near a singular Jacobian a small residual proves nothing.
