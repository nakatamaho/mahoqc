# CCSD and CCSD(T)

M9 normative specification, proposed, reviewed, judged, revised and rechecked on 2026-12-24 by AI agents; acceptance by the owner pending. See the
[notation](../notation.md#cc-notation), the [derivation](../../derivations/cc/cc.md),
the [design](../../design/cc.md), the [verification plan](../../verification/cc.md) and the
[working notes](../../notes/cc/m9-cc-notes.md). Energies are in hartree.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`CC-EQ-001`](#cc-eq-001) | Reference energy and Fock matrix of the reference | [`CC-EQ-001`](#cc-eq-001) |
| [`CC-EQ-002`](#cc-eq-002) | Cluster operator and wave function | [`CC-EQ-002`](#cc-eq-002) |
| [`CC-EQ-003`](#cc-eq-003) | CCSD energy and residuals as projections | [`CC-EQ-003`](#cc-eq-003) |
| [`CC-EQ-004`](#cc-eq-004) | Dressed creation-side and annihilation-side orbitals | [`CC-EQ-004`](#cc-eq-004) |
| [`CC-EQ-005`](#cc-eq-005) | Dressed integrals and dressed Fock matrix | [`CC-EQ-005`](#cc-eq-005) |
| [`CC-EQ-006`](#cc-eq-006) | Dressed Fock matrix from a nonsymmetric density | [`CC-EQ-006`](#cc-eq-006) |
| [`CC-EQ-007`](#cc-eq-007) | Energy with dressed integrals | [`CC-EQ-007`](#cc-eq-007) |
| [`CC-EQ-008`](#cc-eq-008) | Singles residual | [`CC-EQ-008`](#cc-eq-008) |
| [`CC-EQ-009`](#cc-eq-009) | Doubles residual | [`CC-EQ-009`](#cc-eq-009) |
| [`CC-EQ-010`](#cc-eq-010) | Intermediates of the doubles residual | [`CC-EQ-010`](#cc-eq-010) |
| [`CC-EQ-011`](#cc-eq-011) | Correlation energy and its parts | [`CC-EQ-011`](#cc-eq-011) |
| [`CC-EQ-012`](#cc-eq-012) | Relations between spin blocks | [`CC-EQ-012`](#cc-eq-012) |
| [`CC-EQ-013`](#cc-eq-013) | One-index intermediates in spin blocks | [`CC-EQ-013`](#cc-eq-013) |
| [`CC-EQ-014`](#cc-eq-014) | Two-index-pair intermediates in spin blocks | [`CC-EQ-014`](#cc-eq-014) |
| [`CC-EQ-015`](#cc-eq-015) | Singles residual in spin blocks | [`CC-EQ-015`](#cc-eq-015) |
| [`CC-EQ-016`](#cc-eq-016) | Same-spin doubles residual | [`CC-EQ-016`](#cc-eq-016) |
| [`CC-EQ-017`](#cc-eq-017) | Opposite-spin doubles residual | [`CC-EQ-017`](#cc-eq-017) |
| [`CC-EQ-018`](#cc-eq-018) | Closed-shell energy | [`CC-EQ-018`](#cc-eq-018) |
| [`CC-EQ-019`](#cc-eq-019) | Closed-shell singles residual | [`CC-EQ-019`](#cc-eq-019) |
| [`CC-EQ-020`](#cc-eq-020) | Closed-shell doubles residual | [`CC-EQ-020`](#cc-eq-020) |
| [`CC-EQ-021`](#cc-eq-021) | Closed-shell intermediates | [`CC-EQ-021`](#cc-eq-021) |
| [`CC-EQ-022`](#cc-eq-022) | Residual norm common to both formulations | [`CC-EQ-022`](#cc-eq-022) |
| [`CC-EQ-023`](#cc-eq-023) | Quasi-Newton step | [`CC-EQ-023`](#cc-eq-023) |
| [`CC-EQ-024`](#cc-eq-024) | Directional derivative of the residual | [`CC-EQ-024`](#cc-eq-024) |
| [`CC-EQ-025`](#cc-eq-025) | Folded one-body operator of the frozen core | [`CC-EQ-025`](#cc-eq-025) |
| [`CC-EQ-026`](#cc-eq-026) | Fock elements of a stationary ROHF determinant | [`CC-EQ-026`](#cc-eq-026) |
| [`CC-EQ-027`](#cc-eq-027) | Semicanonical orbitals | [`CC-EQ-027`](#cc-eq-027) |
| [`CC-EQ-028`](#cc-eq-028) | Connected and disconnected triples numerators | [`CC-EQ-028`](#cc-eq-028) |
| [`CC-EQ-029`](#cc-eq-029) | Triples energy | [`CC-EQ-029`](#cc-eq-029) |
| [`CC-EQ-030`](#cc-eq-030) | Triples amplitudes in arbitrary orbitals of the same spaces | [`CC-EQ-030`](#cc-eq-030) |
| [`CC-EQ-031`](#cc-eq-031) | Numerators of the mixed-spin triples | [`CC-EQ-031`](#cc-eq-031) |
| [`CC-EQ-032`](#cc-eq-032) | Triples energy as a sum over spin blocks | [`CC-EQ-032`](#cc-eq-032) |
| [`CC-EQ-033`](#cc-eq-033) | Closed-shell triples numerators | [`CC-EQ-033`](#cc-eq-033) |
| [`CC-EQ-034`](#cc-eq-034) | Closed-shell triples energy | [`CC-EQ-034`](#cc-eq-034) |
| [`CC-EQ-035`](#cc-eq-035) | Ladder contraction over AO pairs and its projections | [`CC-EQ-035`](#cc-eq-035) |
| [`CC-EQ-036`](#cc-eq-036) | $\mathcal T_1$ diagnostic of an RHF reference | [`CC-EQ-036`](#cc-eq-036) |

<a id="scope"></a>
## Scope and conventions

The reference $|0\rangle$ is one determinant of an RHF, UHF or ROHF solution
([`RHF-EQ-001`](../scf/hartree-fock.md#rhf-eq-001),
[`UHF-EQ-001`](../scf/hartree-fock.md#uhf-eq-001),
[`ROH-EQ-001`](../scf/hartree-fock.md#roh-eq-001)) over the
[retained span](../scf/hartree-fock.md#scf-eq-002). For ROHF the orbitals are
restricted and the amplitudes are those of spin orbitals; the wave function is
then in general **not** a spin eigenfunction, and this specification is not a
spin-adapted open-shell theory.

In the spin-orbital sections $I,J,K,L$ are occupied, $A,B,C,D$ virtual and
$P,Q,R,S$ general spin orbitals. In the spin-block and closed-shell sections
$i,j,k,l$ and $a,b,c,d$ are the spatial indices, and a superscript
$\sigma,\tau$ tells the spin set; $\bar\sigma$ is the spin opposite to
$\sigma$. Integrals are
$\langle PQ\Vert RS\rangle$ ([`NOT-EQ-015`](../notation.md#not-eq-015)) or
chemist's $(pq|rs)$ ([`NOT-EQ-007`](../notation.md#not-eq-007)); the first and
third index of the latter are complex conjugated. A superscript $\sigma\tau$ on $(pq|rs)$ gives $p,q$ the spin $\sigma$ and $r,s$ the spin $\tau$. Occupied and virtual sums run over the active sets
$\mathcal O_{\sigma},\mathcal V_{\sigma}$ after [freezing](#frozen-core), except as follows. With the original one-body operator and nuclear constant, occupied traces forming Fock matrices or reference
constants, including the dressed constants in [`CC-EQ-007`](#cc-eq-007), [`CC-EQ-018`](#cc-eq-018) and [`CC-EQ-102`](../../derivations/cc/cc.md#cc-eq-102), include all occupied orbitals;
extend amplitudes by zero on frozen indices. Alternatively use the folded operator and constant of [`CC-EQ-025`](#cc-eq-025) and active traces only, never both core contributions. Exchanges of indices are written with $P(pq)X=X-X(p\leftrightarrow q)$ and
$P(p/qr)X=X-X(p\leftrightarrow q)-X(p\leftrightarrow r)$.

Orbitals and amplitudes may be complex unless a section says "real". Every
conjugation is written.

<a id="hamiltonian"></a>
## Reference and Hamiltonian

<a id="cc-eq-001"></a>
**Equation `CC-EQ-001`**

$$
E_{\mathrm{ref}}=E_{\mathrm{nuc}}+\sum_I h_{II}+\tfrac12\sum_{IJ}\langle IJ\Vert IJ\rangle,\qquad
f_{PQ}=h_{PQ}+\sum_K\langle PK\Vert QK\rangle .
$$

The sums run over all occupied spin orbitals, frozen ones included. $f$ is the
physical spin Fock matrix. **No element of $f$ is assumed to vanish**: the
equations of CCSD below hold for any orthonormal orbitals, and $f_{IA}\ne0$ is the ordinary case for ROHF.

<a id="cc-eq-002"></a>
**Equation `CC-EQ-002`**

$$
|\Psi\rangle=e^{\hat T}|0\rangle,\qquad \hat T=\hat T_1+\hat T_2,\qquad
\hat T_1=\sum_{IA}t_I^A a_A^{\dagger}a_I,\qquad
\hat T_2=\tfrac14\sum_{IJAB}t_{IJ}^{AB}a_A^{\dagger}a_B^{\dagger}a_Ja_I .
$$

$t_{IJ}^{AB}=-t_{JI}^{AB}=-t_{IJ}^{BA}$. Amplitudes conserve $N_{\alpha}$ and $N_{\beta}$.
With $\langle{}_{I}^{A}|=\langle0|a_I^{\dagger}a_A$ and
$\langle{}_{IJ}^{AB}|=\langle0|a_I^{\dagger}a_J^{\dagger}a_Ba_A$ the CCSD
energy and residuals are

<a id="cc-eq-003"></a>
**Equation `CC-EQ-003`**

$$
E_{\mathrm{CCSD}}=\langle0|e^{-\hat T}\hat He^{\hat T}|0\rangle,\qquad
\Omega_I^A=\langle{}_{I}^{A}|e^{-\hat T}\hat He^{\hat T}|0\rangle,\qquad
\Omega_{IJ}^{AB}=\langle{}_{IJ}^{AB}|e^{-\hat T}\hat He^{\hat T}|0\rangle ,
$$

where $\hat H$ contains $E_{\mathrm{nuc}}$. The amplitudes solve $\Omega=0$.
$\Omega$ is a function of arbitrary amplitudes, defined also away from the solution, and this is the
quantity that an implementation and its verifier compare. The energy is not a
variational upper bound.

<a id="dressing"></a>
## Dressing by the singles

<a id="cc-eq-004"></a>
**Equation `CC-EQ-004`**

$$
\begin{aligned}
\text{creation index: }&\langle\chi'_A|=\langle\chi_A|-\sum_I t_I^A\langle\chi_I|,&\langle\chi'_I|&=\langle\chi_I|,\\
\text{annihilation index: }&|\chi''_I\rangle=|\chi_I\rangle+\sum_A t_I^A|\chi_A\rangle,&|\chi''_A\rangle&=|\chi_A\rangle .
\end{aligned}
$$

<a id="cc-eq-005"></a>
**Equation `CC-EQ-005`**

$$
\tilde h_{PQ}=\langle\chi'_P|\hat h|\chi''_Q\rangle,\qquad
\langle PQ\Vert RS\rangle^{\sim}=\langle\chi'_P\chi'_Q\Vert\chi''_R\chi''_S\rangle,\qquad
\tilde f_{PQ}=\tilde h_{PQ}+\sum_K\langle PK\Vert QK\rangle^{\sim}.
$$

$e^{-\hat T_1}\hat He^{\hat T_1}$ is the operator with these integrals
([`CC-EQ-101`](../../derivations/cc/cc.md#cc-eq-101), [`CC-EQ-102`](../../derivations/cc/cc.md#cc-eq-102)). A tilde marks a dressed quantity.
An integral whose creation indices are all occupied and whose annihilation
indices are all virtual is not changed; in particular
$\langle IJ\Vert AB\rangle^{\sim}=\langle IJ\Vert AB\rangle$. Dressed integrals keep the exchange of
the two particles but neither Hermiticity nor the exchange of the two orbitals of one electron.

With coefficient matrices $C$ (columns are orbitals), $X$ holds the kets whose bras are $\langle\chi'|$, so
$X_{\mu A}=C_{\mu A}-\sum_It_I^{A\ast}C_{\mu I}$, and $Y$ the $\chi''$. For each spin

<a id="cc-eq-006"></a>
**Equation `CC-EQ-006`**

$$
\begin{aligned}
D^{\sigma}_{\nu\mu}&=\sum_{k}^{\mathrm{occ}}Y^{\sigma}_{\nu k}C^{\sigma\ast}_{\mu k},\qquad
\tilde f^{\sigma}=X^{\sigma\dagger}\mathcal F^{\sigma}Y^{\sigma},\\
\mathcal F^{\sigma}_{\mu\nu}&=h_{\mu\nu}+\sum_{\lambda\kappa}(\mu\nu|\lambda\kappa)\bigl(D^{\alpha}+D^{\beta}\bigr)_{\kappa\lambda}
-\sum_{\lambda\kappa}(\mu\kappa|\lambda\nu)D^{\sigma}_{\kappa\lambda}.
\end{aligned}
$$

The sum over $k$ includes the frozen orbitals, for which $Y_{\nu k}=C_{\nu k}$.
$D^{\sigma}$ is not Hermitian; code written for a symmetric density must not be used for the exchange part.

<a id="spin-orbital"></a>
## CCSD in spin orbitals

<a id="cc-eq-007"></a>
**Equation `CC-EQ-007`**

$$
E_{\mathrm{CCSD}}=E_{\mathrm{nuc}}+\sum_I\tilde h_{II}+\tfrac12\sum_{IJ}\langle IJ\Vert IJ\rangle^{\sim}
+\tfrac14\sum_{IJAB}\langle IJ\Vert AB\rangle t_{IJ}^{AB}.
$$

<a id="cc-eq-008"></a>
**Equation `CC-EQ-008`**

$$
\Omega_I^A=\tilde f_{AI}+\sum_{KC}\tilde f_{KC}t_{IK}^{AC}
+\tfrac12\sum_{KCD}\langle AK\Vert CD\rangle^{\sim}t_{IK}^{CD}
-\tfrac12\sum_{KLC}\langle KL\Vert IC\rangle^{\sim}t_{KL}^{AC}.
$$

<a id="cc-eq-009"></a>
**Equation `CC-EQ-009`**

$$
\begin{aligned}
\Omega_{IJ}^{AB}={}&\langle AB\Vert IJ\rangle^{\sim}
+P(AB)\sum_C\mathcal F_{BC}t_{IJ}^{AC}-P(IJ)\sum_K\mathcal F_{KJ}t_{IK}^{AB}\\
&+\tfrac12\sum_{CD}\langle AB\Vert CD\rangle^{\sim}t_{IJ}^{CD}
+\tfrac12\sum_{KL}\mathcal W_{KLIJ}t_{KL}^{AB}
+P(IJ)P(AB)\sum_{KC}\mathcal W_{KBCJ}t_{IK}^{AC}.
\end{aligned}
$$

<a id="cc-eq-010"></a>
**Equation `CC-EQ-010`**

$$
\begin{aligned}
\mathcal F_{BC}&=\tilde f_{BC}-\tfrac12\sum_{KLD}\langle KL\Vert CD\rangle t_{KL}^{BD},&
\mathcal F_{KJ}&=\tilde f_{KJ}+\tfrac12\sum_{LCD}\langle KL\Vert CD\rangle t_{JL}^{CD},\\
\mathcal W_{KLIJ}&=\langle KL\Vert IJ\rangle^{\sim}+\tfrac12\sum_{CD}\langle KL\Vert CD\rangle t_{IJ}^{CD},&
\mathcal W_{KBCJ}&=\langle KB\Vert CJ\rangle^{\sim}-\tfrac12\sum_{LD}\langle KL\Vert CD\rangle t_{JL}^{DB}.
\end{aligned}
$$

The energy may equally be written without dressing. With
$\tau_{IJ}^{AB}=t_{IJ}^{AB}+t_I^At_J^B-t_I^Bt_J^A$,

<a id="cc-eq-011"></a>
**Equation `CC-EQ-011`**

$$
\begin{aligned}
E_{\mathrm{CCSD}}-E_{\mathrm{ref}}&=\sum_{IA}f_{IA}t_I^A+\tfrac14\sum_{IJAB}\langle IJ\Vert AB\rangle\tau_{IJ}^{AB}
=E_{\mathrm{S}}+E_{\mathrm{SS}}+E_{\mathrm{OS}},\\
E_{\mathrm S}&=\sum_{\sigma}\sum_{ia}f^{\sigma}_{ia}t_i^{a,\sigma},\qquad
E_{\mathrm{SS}}=\tfrac12\sum_{\sigma}\sum_{ijab}(ia|jb)^{\sigma\sigma}\tau_{ij}^{ab,\sigma\sigma},\\
E_{\mathrm{OS}}&=\sum_{ijab}(ia|jb)^{\alpha\beta}\bigl(t_{ij}^{ab,\alpha\beta}+t_i^{a,\alpha}t_j^{b,\beta}\bigr).
\end{aligned}
$$

This is the form to evaluate: it does not subtract two total energies.
The three parts are a decomposition of the converged CCSD energy, not separate observables. $E_{\mathrm S}$ is zero for stationary RHF and UHF.

<a id="spin-blocks"></a>
## CCSD in spin blocks

The independent amplitudes are
$t_i^{a,\sigma}$, $t_{ij}^{ab,\alpha\alpha}$, $t_{ij}^{ab,\beta\beta}$ (antisymmetric in $ij$ and in $ab$) and
$t_{ij}^{ab,\alpha\beta}$ (no symmetry), where the first electron, $i\to a$, has the first spin. The other blocks follow:

<a id="cc-eq-012"></a>
**Equation `CC-EQ-012`**

$$
t_{ij}^{ab,\beta\alpha}=t_{ji}^{ba,\alpha\beta},\qquad
t_{i\sigma\,j\tau}^{a\sigma\,b\tau}=-t_{i\sigma\,j\tau}^{b\tau\,a\sigma}=-t_{j\tau\,i\sigma}^{a\sigma\,b\tau}=t_{ij}^{ab,\sigma\tau},\qquad
\langle p\sigma\,q\tau\Vert r\sigma\,s\tau\rangle=(pr|qs)^{\sigma\tau}-\delta_{\sigma\tau}(ps|qr)^{\sigma\sigma}.
$$

In this section all sums run over both the spatial indices and, where written, the spin $\tau\in\{\alpha,\beta\}$ of the second electron.
The spin of every summed index is that of its position in the integral: in $(kc|ld)^{\sigma\tau}$ $k,c$ have spin $\sigma$ and $l,d$ spin $\tau$, and in
$(kd|lc)^{\sigma\tau}$ $k,d$ have spin $\sigma$ and $l,c$ spin $\tau$. Undressed $(kc|ld)$ appears because it equals its dressed form.

<a id="cc-eq-013"></a>
**Equation `CC-EQ-013`**

$$
\begin{aligned}
\mathcal F^{\sigma}_{bc}&=\tilde f^{\sigma}_{bc}-\sum_{\tau}\sum_{kld}(kc|ld)^{\sigma\tau}t_{kl}^{bd,\sigma\tau},\\
\mathcal F^{\sigma}_{kj}&=\tilde f^{\sigma}_{kj}+\sum_{\tau}\sum_{lcd}(kc|ld)^{\sigma\tau}t_{jl}^{cd,\sigma\tau}.
\end{aligned}
$$

<a id="cc-eq-014"></a>
**Equation `CC-EQ-014`**

$$
\begin{aligned}
\mathcal M^{\sigma}_{kc,bj}&=(kc|bj)^{\sim\sigma\sigma}-(kj|bc)^{\sim\sigma\sigma}
+\tfrac12\sum_{ld}\bigl[(kc|ld)-(kd|lc)\bigr]^{\sigma\sigma}t_{jl}^{bd,\sigma\sigma}
+\tfrac12\sum_{ld}(kc|ld)^{\sigma\bar\sigma}t_{jl}^{bd,\sigma\bar\sigma},\\
\mathcal N^{\sigma}_{kc,bj}&=(kc|bj)^{\sim\bar\sigma\sigma}
+\tfrac12\sum_{ld}(kc|ld)^{\bar\sigma\sigma}t_{jl}^{bd,\sigma\sigma}
+\tfrac12\sum_{ld}\bigl[(kc|ld)-(kd|lc)\bigr]^{\bar\sigma\bar\sigma}t_{jl}^{bd,\sigma\bar\sigma},\\
\mathcal L^{\sigma}_{ki,bc}&=-(ki|bc)^{\sim\sigma\bar\sigma}+\tfrac12\sum_{ld}(kd|lc)^{\sigma\bar\sigma}t_{il}^{db,\sigma\bar\sigma},\\
\mathcal W^{\sigma\sigma}_{klij}&=(ki|lj)^{\sim\sigma\sigma}-(kj|li)^{\sim\sigma\sigma}+\sum_{cd}(kc|ld)^{\sigma\sigma}t_{ij}^{cd,\sigma\sigma},\\
\mathcal W^{\alpha\beta}_{klij}&=(ki|lj)^{\sim\alpha\beta}+\sum_{cd}(kc|ld)^{\alpha\beta}t_{ij}^{cd,\alpha\beta}.
\end{aligned}
$$

In $\mathcal M^{\sigma}$ all four indices have spin $\sigma$; in $\mathcal N^{\sigma}$ the pair $kc$ has spin $\bar\sigma$ and
$bj$ spin $\sigma$; in $\mathcal L^{\sigma}$ the pair $ki$ has spin $\sigma$ and $bc$ spin $\bar\sigma$.

<a id="cc-eq-015"></a>
**Equation `CC-EQ-015`**

$$
\begin{aligned}
\Omega_i^{a,\sigma}={}&\tilde f^{\sigma}_{ai}+\sum_{\tau}\sum_{kc}\tilde f^{\tau}_{kc}t_{ik}^{ac,\sigma\tau}
+\sum_{\tau}\sum_{kcd}(ac|kd)^{\sim\sigma\tau}t_{ik}^{cd,\sigma\tau}
-\sum_{\tau}\sum_{klc}(ki|lc)^{\sim\sigma\tau}t_{kl}^{ac,\sigma\tau}.
\end{aligned}
$$

<a id="cc-eq-016"></a>
**Equation `CC-EQ-016`**

$$
\begin{aligned}
\Omega_{ij}^{ab,\sigma\sigma}={}&(ai|bj)^{\sim\sigma\sigma}-(aj|bi)^{\sim\sigma\sigma}
+P(ab)\sum_c\mathcal F^{\sigma}_{bc}t_{ij}^{ac,\sigma\sigma}-P(ij)\sum_k\mathcal F^{\sigma}_{kj}t_{ik}^{ab,\sigma\sigma}\\
&+\sum_{cd}(ac|bd)^{\sim\sigma\sigma}t_{ij}^{cd,\sigma\sigma}+\tfrac12\sum_{kl}\mathcal W^{\sigma\sigma}_{klij}t_{kl}^{ab,\sigma\sigma}\\
&+P(ij)P(ab)\Bigl[\sum_{k\in\mathcal O_{\sigma}}\sum_{c\in\mathcal V_{\sigma}}\mathcal M^{\sigma}_{kc,bj}t_{ik}^{ac,\sigma\sigma}+\sum_{k\in\mathcal O_{\bar\sigma}}\sum_{c\in\mathcal V_{\bar\sigma}}\mathcal N^{\sigma}_{kc,bj}t_{ik}^{ac,\sigma\bar\sigma}\Bigr].
\end{aligned}
$$

<a id="cc-eq-017"></a>
**Equation `CC-EQ-017`**

$$
\begin{aligned}
\Omega_{ij}^{ab,\alpha\beta}={}&(ai|bj)^{\sim\alpha\beta}
+\sum_{c\in\mathcal V_{\beta}}\mathcal F^{\beta}_{bc}t_{ij}^{ac,\alpha\beta}+\sum_{c\in\mathcal V_{\alpha}}\mathcal F^{\alpha}_{ac}t_{ij}^{cb,\alpha\beta}
-\sum_{k\in\mathcal O_{\beta}}\mathcal F^{\beta}_{kj}t_{ik}^{ab,\alpha\beta}-\sum_{k\in\mathcal O_{\alpha}}\mathcal F^{\alpha}_{ki}t_{kj}^{ab,\alpha\beta}\\
&+\sum_{c\in\mathcal V_{\alpha}}\sum_{d\in\mathcal V_{\beta}}(ac|bd)^{\sim\alpha\beta}t_{ij}^{cd,\alpha\beta}
+\sum_{k\in\mathcal O_{\alpha}}\sum_{l\in\mathcal O_{\beta}}\mathcal W^{\alpha\beta}_{klij}t_{kl}^{ab,\alpha\beta}\\
&+\sum_{k\in\mathcal O_{\alpha}}\sum_{c\in\mathcal V_{\alpha}}\mathcal N^{\beta}_{kc,bj}t_{ik}^{ac,\alpha\alpha}
+\sum_{k\in\mathcal O_{\beta}}\sum_{c\in\mathcal V_{\beta}}\mathcal M^{\beta}_{kc,bj}t_{ik}^{ac,\alpha\beta}\\
&+\sum_{k\in\mathcal O_{\beta}}\sum_{c\in\mathcal V_{\beta}}\mathcal N^{\alpha}_{kc,ai}t_{jk}^{bc,\beta\beta}
+\sum_{k\in\mathcal O_{\alpha}}\sum_{c\in\mathcal V_{\alpha}}\mathcal M^{\alpha}_{kc,ai}t_{kj}^{cb,\alpha\beta}\\
&+\sum_{k\in\mathcal O_{\alpha}}\sum_{c\in\mathcal V_{\beta}}\mathcal L^{\alpha}_{ki,bc}t_{kj}^{ac,\alpha\beta}
+\sum_{k\in\mathcal O_{\beta}}\sum_{c\in\mathcal V_{\alpha}}\mathcal L^{\beta}_{kj,ac}t_{ik}^{cb,\alpha\beta}.
\end{aligned}
$$

Every sum has its own domain, and the dimensions of these domains differ in general. The signs, in particular the plus sign before
$\mathcal L$, are derived in [`CC-EQ-116`](../../derivations/cc/cc.md#cc-eq-116) and [`CC-EQ-117`](../../derivations/cc/cc.md#cc-eq-117).

A block with an empty index set is absent and every sum over it is zero. A spin without electrons, or without
active virtual orbitals, therefore needs no special equation.

<a id="closed-shell"></a>
## Closed-shell CCSD (real)

For an RHF reference with real orbitals, $t_i^{a,\alpha}=t_i^{a,\beta}\equiv t_i^a$,
$t_{ij}^{ab,\alpha\beta}\equiv t_{ij}^{ab}=t_{ji}^{ba}$ and
$t_{ij}^{ab,\sigma\sigma}=t_{ij}^{ab}-t_{ij}^{ba}$. These relations are preserved by the residual. Define
$u_{ij}^{ab}=2t_{ij}^{ab}-t_{ij}^{ba}$, $\bar L_{pqrs}=2(pq|rs)-(ps|rq)$ and the closed-shell dressed Fock matrix
$\tilde F_{pq}=\tilde h_{pq}+\sum_k[2(pq|kk)^{\sim}-(pk|kq)^{\sim}]$.

<a id="cc-eq-018"></a>
**Equation `CC-EQ-018`**

$$
\begin{aligned}
E_{\mathrm{CCSD}}&=E_{\mathrm{nuc}}+\sum_i(\tilde h_{ii}+\tilde F_{ii})+\sum_{klcd}(kc|ld)u_{kl}^{cd}\\
&=E_{\mathrm{ref}}+2\sum_{ia}f_{ia}t_i^a+\sum_{ijab}(ia|jb)\bigl(2\tau_{ij}^{ab}-\tau_{ij}^{ba}\bigr),\qquad \tau_{ij}^{ab}=t_{ij}^{ab}+t_i^at_j^b .
\end{aligned}
$$

<a id="cc-eq-019"></a>
**Equation `CC-EQ-019`**

$$
\Omega_i^a=\tilde F_{ai}+\sum_{kc}u_{ik}^{ac}\tilde F_{kc}+\sum_{kcd}(ac|kd)^{\sim}u_{ik}^{cd}-\sum_{klc}(ki|lc)^{\sim}u_{kl}^{ac}.
$$

<a id="cc-eq-020"></a>
**Equation `CC-EQ-020`**

$$
\begin{aligned}
\Omega_{ij}^{ab}={}&(ai|bj)^{\sim}+\sum_{cd}(ac|bd)^{\sim}t_{ij}^{cd}
+\sum_{kl}t_{kl}^{ab}\Bigl[(ki|lj)^{\sim}+\sum_{cd}(kc|ld)t_{ij}^{cd}\Bigr]
+\Lambda_{ij}^{ab}+\Lambda_{ji}^{ba},\\
\Lambda_{ij}^{ab}={}&\sum_ct_{ij}^{ac}\mathcal F_{bc}-\sum_kt_{ik}^{ab}\mathcal F_{kj}
-\tfrac12\sum_{kc}t_{kj}^{bc}\mathcal C_{kiac}-\sum_{kc}t_{ki}^{bc}\mathcal C_{kjac}+\tfrac12\sum_{kc}u_{jk}^{bc}\mathcal D_{aikc}.
\end{aligned}
$$

<a id="cc-eq-021"></a>
**Equation `CC-EQ-021`**

$$
\begin{aligned}
\mathcal F_{bc}&=\tilde F_{bc}-\sum_{kld}u_{kl}^{bd}(kc|ld),&
\mathcal F_{kj}&=\tilde F_{kj}+\sum_{lcd}u_{jl}^{cd}(kc|ld),\\
\mathcal C_{kiac}&=(ki|ac)^{\sim}-\tfrac12\sum_{ld}t_{li}^{ad}(kd|lc),&
\mathcal D_{aikc}&=2(ai|kc)^{\sim}-(ki|ac)^{\sim}+\tfrac12\sum_{ld}u_{il}^{ad}\bar L_{ldkc}.
\end{aligned}
$$

This is an exact reduction of the spin-block equations, not another method: the corresponding spin-symmetric solution has the same energy and amplitudes
under the stated mapping; a common reference alone does not select a root.

<a id="solution"></a>
## Norm and iteration

The norm used for convergence and extrapolation is that of the unique spin-orbital amplitudes, whichever equations are solved.

<a id="cc-eq-022"></a>
**Equation `CC-EQ-022`**

$$
\begin{aligned}
\lVert\Omega\rVert^2&=\sum_{IA}|\Omega_I^A|^2+\tfrac14\sum_{IJAB}|\Omega_{IJ}^{AB}|^2\\
&=\sum_{\sigma}\sum_{ia}|\Omega_i^{a,\sigma}|^2+\sum_{\sigma}\sum_{i<j,\,a<b}|\Omega_{ij}^{ab,\sigma\sigma}|^2+\sum_{ijab}|\Omega_{ij}^{ab,\alpha\beta}|^2\\
&=2\sum_{ia}(\Omega_i^a)^2+\sum_{ijab}\Omega_{ij}^{ab}(2\Omega_{ij}^{ab}-\Omega_{ij}^{ba})\qquad\text{(closed shell, real)}.
\end{aligned}
$$

The last line holds for real amplitudes only, since it contains squares and not absolute squares. M9 has no complex closed-shell form.

<a id="t1-diagnostic"></a>
For an RHF reference let $N_{\mathrm{corr}}=2|\mathcal O|$ be the number of correlated electrons, with $\mathcal O$ the active occupied and $\mathcal V$ the virtual spatial orbitals.
For $N_{\mathrm{corr}}>0$ the converged CCSD singles have the dimensionless diagnostic

<a id="cc-eq-036"></a>
**Equation `CC-EQ-036`**

$$
\mathcal T_1=\left(\frac{1}{N_{\mathrm{corr}}}\sum_{i\in\mathcal O}\sum_{a\in\mathcal V}|t_i^a|^2\right)^{1/2}
=\left(\frac{1}{2N_{\mathrm{corr}}}\sum_{\sigma}\sum_{ia}|t_i^{a,\sigma}|^2\right)^{1/2}.
$$

The second form is used with spin blocks and equals the first for a closed-shell solution. The norm of the singles in [`CC-EQ-022`](#cc-eq-022) counts both spins, hence the factor two.
Two conventions are MahoQC's own: each spatial amplitude is counted once, and $N_{\mathrm{corr}}$ is the number of electrons actually correlated, core electrons included unless they are frozen.
Unitary rotations inside $\mathcal O$ and inside $\mathcal V$ leave $\mathcal T_1$ unchanged. It is not defined here for UHF and ROHF references, nor for $N_{\mathrm{corr}}=0$.

<a id="cc-eq-023"></a>
**Equation `CC-EQ-023`**

$$
\delta t_I^A=\frac{\Omega_I^A}{\epsilon_I-\epsilon_A},\qquad
\delta t_{IJ}^{AB}=\frac{\Omega_{IJ}^{AB}}{\epsilon_I+\epsilon_J-\epsilon_A-\epsilon_B},\qquad \epsilon_P=f_{PP}.
$$

The step from $t=0$ gives $t_I^A=f_{AI}/(\epsilon_I-\epsilon_A)$ and $t_{IJ}^{AB}=\langle AB\Vert IJ\rangle/(\epsilon_I+\epsilon_J-\epsilon_A-\epsilon_B)$.
Extrapolation over earlier steps uses [`DII-EQ-001`](../scf/hartree-fock.md#dii-eq-001) and
[`DII-EQ-002`](../scf/hartree-fock.md#dii-eq-002) with $\delta t$ as the residual vector and the scalar product of the norm above.
The step and the extrapolation do not define the solution; only $\Omega=0$ does. It has in general several solutions.

The residual is a polynomial of degree at most four in the amplitudes. Its directional derivative, needed
later for excited states and response, is

<a id="cc-eq-024"></a>
**Equation `CC-EQ-024`**

$$
(\mathsf Jr)_{\mu}=\left.\frac{\mathrm d}{\mathrm ds}\,\Omega_{\mu}(t+sr)\right|_{s=0}=\langle\mu|\bigl[e^{-\hat T}\hat He^{\hat T},\hat R\bigr]|0\rangle ,
$$

where $\hat R$ has the form of $\hat T$ with amplitudes $r$. M9 does not evaluate it; the terms are kept multilinear so that it can be formed term by term.

<a id="frozen-core"></a>
## Frozen core

The number $n_{\mathrm{fc}}$ of frozen orbitals is the same for both spins. For each spin they are the lowest occupied orbitals of its own physical Fock matrix: the canonical ones
for RHF and UHF, the [semicanonical ones](#rohf) of the **full** occupied space for ROHF. For RHF these are the same spatial orbitals for both spins; for UHF and ROHF they differ in general.
Amplitudes with a frozen index are absent, and residuals with a frozen index are not required to vanish.

<a id="cc-eq-025"></a>
**Equation `CC-EQ-025`**

$$
h^{\mathrm{fc}}_{PQ}=h_{PQ}+\sum_{M}^{\mathrm{frozen}}\langle PM\Vert QM\rangle,\qquad
E_{\mathrm{fc}}=E_{\mathrm{nuc}}+\sum_M^{\mathrm{frozen}}h_{MM}+\tfrac12\sum_{MN}^{\mathrm{frozen}}\langle MN\Vert MN\rangle .
$$

$M,N$ are spin orbitals of both spins, so the equation holds for two different cores. Then $h^{\mathrm{fc}}$ is in general a different spatial operator for each spin: the Coulomb part comes from both cores, the exchange part from the core of the
same spin. Frozen and active spin orbitals are orthogonal; their spatial factors need be orthogonal only within a spin.
The frozen-core equations are those of the active electrons with $h^{\mathrm{fc}}$ and $E_{\mathrm{fc}}$ in place of $h$ and $E_{\mathrm{nuc}}$. The Fock matrix, the
reference energy and the correlation energy expression keep their form.

<a id="rohf"></a>
## ROHF reference and semicanonical orbitals

Let c, o and v be the closed, open (occupied by alpha only) and virtual classes of a stationary ROHF determinant. In a common
orthonormal set, before any rotation that mixes these classes,

<a id="cc-eq-026"></a>
**Equation `CC-EQ-026`**

$$
f^{\beta}_{\mathrm{co}}=0,\qquad f^{\alpha}_{\mathrm{ov}}=0,\qquad f^{\alpha}_{\mathrm{cv}}+f^{\beta}_{\mathrm{cv}}=0 .
$$

For complex orbitals the real and imaginary parts of these conditions belong to separate variations ([`CC-EQ-109`](../../derivations/cc/cc.md#cc-eq-109), [`CC-EQ-119`](../../derivations/cc/cc.md#cc-eq-119)). Hence the occupied–virtual blocks vanish except for $f^{\alpha}_{\mathrm{cv}}=-f^{\beta}_{\mathrm{cv}}$, which is not zero in general.
Before freezing, choose for each spin orthonormal orbitals inside the full occupied and inside the full virtual space such that

<a id="cc-eq-027"></a>
**Equation `CC-EQ-027`**

$$
f^{\sigma}_{ij}=\epsilon^{\sigma}_i\delta_{ij},\qquad f^{\sigma}_{ab}=\epsilon^{\sigma}_a\delta_{ab},\qquad f^{\sigma}_{ia}\ \text{unrestricted}.
$$

Here $i,j$ run over all occupied orbitals. The $n_{\mathrm{fc}}$ orbitals of lowest $\epsilon^{\sigma}_i$ of each spin are then [frozen](#frozen-core); the active blocks stay diagonal. If the last frozen and the first active level are separated, the frozen space of each spin
is fixed by the determinant alone and does not depend on the choice of the ROHF orbitals inside their classes.
The two spins have different spatial orbitals, frozen ones included, although the determinant and its spin are unchanged. The alpha rotation may mix c with o and the beta rotation o with v, so [`CC-EQ-026`](#cc-eq-026) is not a statement about the rotated orbitals. Canonical RHF and UHF orbitals
are the special case $f_{ia}=0$. The CCSD energy does not depend on this choice; it is invariant under any unitary
rotation inside $\mathcal O_{\sigma}$ and inside $\mathcal V_{\sigma}$, and the residual transforms like the amplitudes.
It is **not** invariant under rotations that mix frozen and active, or occupied and virtual, orbitals. Freezing first and diagonalizing the active spaces afterwards is therefore another method.

<a id="triples"></a>
## Perturbative triples

Use converged CCSD amplitudes, **undressed** integrals and semicanonical orbitals. The connected and disconnected numerators are

<a id="cc-eq-028"></a>
**Equation `CC-EQ-028`**

$$
\begin{aligned}
W_{IJK}^{ABC}&=P(I/JK)P(A/BC)\Bigl[\sum_Dt_{JK}^{AD}\langle BC\Vert DI\rangle-\sum_Lt_{IL}^{BC}\langle LA\Vert JK\rangle\Bigr],\\
U_{IJK}^{ABC}&=P(I/JK)P(A/BC)\Bigl[t_I^A\langle BC\Vert JK\rangle+f_{AI}t_{JK}^{BC}\Bigr].
\end{aligned}
$$

<a id="cc-eq-029"></a>
**Equation `CC-EQ-029`**

$$
E_{(\mathrm T)}=\tfrac1{36}\sum_{IJKABC}\frac{\bigl(W_{IJK}^{ABC}+U_{IJK}^{ABC}\bigr)^{\ast}W_{IJK}^{ABC}}
{\epsilon_I+\epsilon_J+\epsilon_K-\epsilon_A-\epsilon_B-\epsilon_C},\qquad
E_{\mathrm{CCSD(T)}}=E_{\mathrm{CCSD}}+E_{(\mathrm T)} .
$$

For complex orbitals the reported correction is the real part. The term with $f_{AI}$ is part of the definition for **every** reference. It
vanishes for stationary RHF and UHF and is of the same order as the leading term for ROHF ([`CC-EQ-111`](../../derivations/cc/cc.md#cc-eq-111)).

The denominators are valid only in semicanonical orbitals. In any other orbitals of the same spaces the triples amplitudes solve

<a id="cc-eq-030"></a>
**Equation `CC-EQ-030`**

$$
\begin{aligned}
W_{IJK}^{ABC}&=\sum_L\bigl(f_{LI}t_{LJK}^{ABC}+f_{LJ}t_{ILK}^{ABC}+f_{LK}t_{IJL}^{ABC}\bigr)
-\sum_D\bigl(f_{AD}t_{IJK}^{DBC}+f_{BD}t_{IJK}^{ADC}+f_{CD}t_{IJK}^{ABD}\bigr),\\
E_{(\mathrm T)}&=\tfrac1{36}\sum_{IJKABC}\bigl(W_{IJK}^{ABC}+U_{IJK}^{ABC}\bigr)^{\ast}t_{IJK}^{ABC},
\end{aligned}
$$

and this form of the energy is invariant under the rotations named above. It is a definition for tests, not an algorithm.

### Spin blocks

The blocks $\alpha\alpha\alpha$ and $\beta\beta\beta$ use the spin-orbital form with same-spin quantities. In the mixed block
$i,j,a,b$ have spin $\sigma$ and $k,c$ spin $\bar\sigma$:

<a id="cc-eq-031"></a>
**Equation `CC-EQ-031`**

$$
\begin{aligned}
W_{ijk}^{abc,\sigma\sigma\bar\sigma}={}&P(ab)\sum_dt_{ij}^{ad,\sigma\sigma}(bd|ck)^{\sigma\bar\sigma}
+P(ij)P(ab)\sum_dt_{ik}^{ad,\sigma\bar\sigma}(bj|cd)^{\sigma\bar\sigma}\\
&+P(ij)\sum_dt_{ik}^{dc,\sigma\bar\sigma}\bigl[(ad|bj)-(bd|aj)\bigr]^{\sigma\sigma}
-P(ij)\sum_lt_{il}^{ab,\sigma\sigma}(lj|ck)^{\sigma\bar\sigma}\\
&-P(ij)P(ab)\sum_lt_{il}^{ac,\sigma\bar\sigma}(bj|lk)^{\sigma\bar\sigma}
-P(ab)\sum_lt_{lk}^{ac,\sigma\bar\sigma}\bigl[(li|bj)-(lj|bi)\bigr]^{\sigma\sigma},\\
U_{ijk}^{abc,\sigma\sigma\bar\sigma}={}&P(ij)P(ab)\bigl[t_i^{a,\sigma}(bj|ck)^{\sigma\bar\sigma}+f^{\sigma}_{ai}t_{jk}^{bc,\sigma\bar\sigma}\bigr]\\
&+t_k^{c,\bar\sigma}\bigl[(ai|bj)-(aj|bi)\bigr]^{\sigma\sigma}+f^{\bar\sigma}_{ck}t_{ij}^{ab,\sigma\sigma}.
\end{aligned}
$$

<a id="cc-eq-032"></a>
**Equation `CC-EQ-032`**

$$
E_{(\mathrm T)}=\sum_{\sigma}\Bigl[\tfrac1{36}\sum_{ijkabc}\frac{(W+U)^{\ast}W}{\Delta}\Big|^{\sigma\sigma\sigma}
+\tfrac14\sum_{ijkabc}\frac{(W+U)^{\ast}W}{\Delta}\Big|^{\sigma\sigma\bar\sigma}\Bigr],
$$

with $\Delta$ the occupied minus virtual energies of the block. A block without a possible triple is zero.

### Closed shell (real)

For RHF define, with $\mathcal P$ the sum over the six simultaneous permutations of the pairs $(ia),(jb),(kc)$,

<a id="cc-eq-033"></a>
**Equation `CC-EQ-033`**

$$
\begin{aligned}
w_{ijk}^{abc}&=\mathcal P\Bigl[\sum_dt_{ij}^{ad}(ck|bd)-\sum_lt_{il}^{ab}(ck|lj)\Bigr],\\
z_{ijk}^{abc}&=t_i^a(jb|kc)+t_j^b(ia|kc)+t_k^c(ia|jb)+f_{ai}t_{jk}^{bc}+f_{bj}t_{ik}^{ac}+f_{ck}t_{ij}^{ab}.
\end{aligned}
$$

<a id="cc-eq-034"></a>
**Equation `CC-EQ-034`**

$$
\begin{aligned}
r_{ijk}^{abc}&=4w_{ijk}^{abc}+w_{ijk}^{bca}+w_{ijk}^{cab}-2\bigl(w_{ijk}^{cba}+w_{ijk}^{acb}+w_{ijk}^{bac}\bigr),\\
E_{(\mathrm T)}&=\tfrac13\sum_{ijkabc}\frac{r_{ijk}^{abc}\bigl(w_{ijk}^{abc}+z_{ijk}^{abc}\bigr)}{\epsilon_i+\epsilon_j+\epsilon_k-\epsilon_a-\epsilon_b-\epsilon_c}
=\tfrac13\sum_{i\ge j\ge k}g_{ijk}\sum_{abc}(\cdots).
\end{aligned}
$$

The weight $g_{ijk}$ is 6 for three different indices, 3 when exactly two are equal, and the term with $i=j=k$ is exactly zero.

<a id="ladder"></a>
## Particle–particle ladder in the AO basis

For a pair of spins $\sigma\tau$ and coefficient matrices $C$, define for each pair $ij$

<a id="cc-eq-035"></a>
**Equation `CC-EQ-035`**

$$
\begin{aligned}
A_{ij}^{\nu\kappa}&=\sum_{cd}C^{\sigma}_{\nu c}C^{\tau}_{\kappa d}\,t_{ij}^{cd,\sigma\tau},\qquad
B_{ij}^{\mu\lambda}=\sum_{\nu\kappa}(\mu\nu|\lambda\kappa)A_{ij}^{\nu\kappa},\\
\sum_{cd}(pc|qd)^{\sim\sigma\tau}t_{ij}^{cd,\sigma\tau}&=\sum_{\mu\lambda}X^{\sigma\ast}_{\mu p}X^{\tau\ast}_{\lambda q}B_{ij}^{\mu\lambda}.
\end{aligned}
$$

Here $X_{\mu k}=C_{\mu k}$ for occupied $k$. The four projections $pq=ab$, $ak$, $kb$ and $kl$ give all terms of the residual that
contract two virtual annihilation indices with one doubles amplitude: the ladder of the doubles, the two spin forms of the
$(ac|kd)^{\sim}$ term of the singles, and the amplitude part of $\mathcal W_{klij}$. No integral with three or four virtual indices has to be formed for CCSD.

<a id="properties"></a>
## Exact properties

These statements are used as checks, each under its stated hypotheses. The equations are nonlinear and have several solutions; no statement
says which of them an iteration finds.

1. For at most two active electrons every full CI eigenstate of the same $N_{\alpha},N_{\beta}$ in the active spaces of the two spins with a nonzero overlap with $|0\rangle$ corresponds to a CCSD
   solution with the same energy, and conversely. The CCSD solution found need not be the lowest eigenstate. $E_{(\mathrm T)}=0$, since there is no triple.
2. For two systems without interaction, orbitals localized on the systems and a product reference, the sum of two separate solutions is a solution; for it the mixed amplitudes
   vanish and $E_{\mathrm{CCSD}}$ and $E_{(\mathrm T)}$ are sums of the separate values. Other solutions need not have this form.
3. With $\hat H(\lambda)-E_{\mathrm{ref}}=\hat F_0+\lambda\hat H_1$, $\hat F_0$ the diagonal part of $f$ and $\hat H_1$ the normal-ordered two-body operator plus the off-diagonal
   elements of $f$, the error relative to full CI is generically of order $\lambda^4$ for CCSD and $\lambda^5$ for CCSD(T). This holds on the solution branch that starts at $t=0$, with
   fixed semicanonical orbitals and same-spin virtual-minus-occupied gaps bounded below by a positive number. The leading coefficient may be small or zero in a particular system.
4. If the reference and all integrals are invariant under a point group, a solution that has this symmetry, such as the one reached from $t=0$ in exact arithmetic, has amplitudes only between species whose product
   contains the invariant species ([`MP2-EQ-008`](../mp2/mp2.md#mp2-eq-008) gives the rank).
