# From the CCSD Lagrangian to multipliers and densities

M11, part A. Independent derivation, proposed, [reviewed and judged](../../verification/cc-gradients.md#review-a) on 2026-12-30 by AI agents; accepted by the owner on 2026-12-30. The results are in the [formulation](../../formulation/cc/ccsd-multipliers.md), the factors in the [conventions](../../formulation/cc/cc-gradient-conventions.md). It starts from the [equations of M9](../../formulation/cc/cc.md). That a nonvariational energy is replaced by a Lagrangian is the idea of the [sources](../../notes/cc/m11-cc-gradients-notes.md#sources); published equations are compared [afterwards](../../notes/cc/m11-cc-gradients-notes.md#comparison).

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`CCG-EQ-101`](#ccg-eq-101) | Lagrangian as a linear function of the dressed operator | [`CCG-EQ-007`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-007) |
| [`CCG-EQ-102`](#ccg-eq-102) | Counting rule for the two-electron coefficients | [`CCG-EQ-008`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-008) |
| [`CCG-EQ-103`](#ccg-eq-103) | Terms quadratic in the doubles | [`CCG-EQ-008`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-008) |
| [`CCG-EQ-104`](#ccg-eq-104) | Change of the dressed orbitals with the singles | [`CCG-EQ-009`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-009) |
| [`CCG-EQ-105`](#ccg-eq-105) | Rule for the derivative with respect to doubles | [`CCG-EQ-010`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-010) |
| [`CCG-EQ-106`](#ccg-eq-106) | Derivative of the quadratic terms | [`CCG-EQ-011`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-011) |
| [`CCG-EQ-107`](#ccg-eq-107) | Lagrangian with undressed integrals | [`CCG-EQ-012`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-012) |
| [`CCG-EQ-108`](#ccg-eq-108) | Singles equation in spin blocks, all blocks of $c$ | [`CCG-EQ-024`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-024) |
| [`CCG-EQ-109`](#ccg-eq-109) | Blocks with a single multiplier inside the singles | [`CCG-EQ-024`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-024) |
| [`CCG-EQ-110`](#ccg-eq-110) | Ring coefficient with exchanged spins | [`CCG-EQ-016`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-016) |
| [`CCG-EQ-111`](#ccg-eq-111) | Closed shell: sums over the spin of a ring | [`CCG-EQ-028`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-028) |
| [`CCG-EQ-112`](#ccg-eq-112) | Closed shell: singles equation, all blocks of $c$ | [`CCG-EQ-031`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-031) |
| [`CCG-EQ-113`](#ccg-eq-113) | Transposition of the ladder | [`CCG-EQ-022`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-022) |
| [`CCG-EQ-114`](#ccg-eq-114) | $\Theta$ before the symmetrization | [`CCG-EQ-036`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-036) |
| [`CCG-EQ-118`](#ccg-eq-118) | Energy with inexact amplitudes and multipliers | [`CCG-EQ-067`](../../formulation/gradients/coupled-cluster-gradients.md#ccg-eq-067) |
| [`CCG-EQ-119`](#ccg-eq-119) | Derivative with inexact amplitudes and multipliers | [`CCG-EQ-119`](#ccg-eq-119) |
| [`CCG-EQ-120`](#ccg-eq-120) | Its size to first order | [`CCG-EQ-120`](#ccg-eq-120) |

<a id="assumptions"></a>
## Assumptions

- <a id="ccg-as-001"></a>**CCG-AS-001 (branch).** Real orbitals and integrals. The amplitudes belong to one root of $\Omega=0$ that depends differentiably on the perturbation. The identities between sums below need no solution; this is said where it is used.
- <a id="ccg-as-002"></a>**CCG-AS-002 (regular root).** The Jacobian $\mathsf J$ of [`CC-EQ-024`](../../formulation/cc/cc.md#cc-eq-024) has an inverse at the root, on the space of amplitudes that is solved: for the closed shell the spin-symmetric arrays.
- <a id="ccg-as-003"></a>**CCG-AS-003 (fixed orbitals).** In this document the orbitals and the frozen set are fixed. The [response](../gradients/orbital-response.md#occupied-virtual-derivation) drops this.

[CC-AS-001 to CC-AS-003](cc.md#assumptions) hold, the last one for the closed shell.

## Coefficients of the dressed operator

Insert [`CC-EQ-007`](../../formulation/cc/cc.md#cc-eq-007) to [`CC-EQ-010`](../../formulation/cc/cc.md#cc-eq-010) into $E_{\mathrm{CCSD}}+\langle\lambda,\Omega\rangle$. Energy and residuals are linear in the dressed Fock matrix and the dressed integrals, so

<a id="ccg-eq-101"></a>
**Equation `CCG-EQ-101`**

$$
\mathcal L=\tilde E_0+\sum_{PQ}\tilde f_{PQ}d_{PQ}+\tfrac14\sum_{PQRS}\langle PQ\Vert RS\rangle^{\sim}c_{PQRS},
$$

with $\tilde E_0$ of [`CC-EQ-102`](cc.md#cc-eq-102). Take $c$ antisymmetric in each pair. A term with a given kind of block, for example a creation pair of one hole and one particle, then appears as often as this block has images under the two exchanges inside the pairs:

<a id="ccg-eq-102"></a>
**Equation `CCG-EQ-102`**

$$
\tfrac14\sum_{PQRS}\langle PQ\Vert RS\rangle^{\sim}c_{PQRS}=\sum_{\mathrm{blocks}}\tfrac14m\sum_{PQRS\in\mathrm{block}}\langle PQ\Vert RS\rangle^{\sim}c_{PQRS},
$$

with $m=2^k$, $k$ the number of pairs that consist of a hole and a particle.

*Order one.* $\lambda_I^A\tilde f_{AI}$ gives $d_{AI}$ and $\lambda_I^At_{IK}^{AC}\tilde f_{KC}$ gives $d_{KC}$. In $\tfrac14\lambda_{IJ}^{AB}P(AB)\tilde f_{BC}t_{IJ}^{AC}$ both terms of $P(AB)$ are equal, hence the factor $\tfrac12$ of $d_{BC}$, and in the same way $d_{KJ}$ with the minus sign of the hole term.

*Order two, linear in $t_2$ or free of it.*

| Term of $\langle\lambda,\Omega\rangle$ | $m$ | Coefficient |
| --- | --- | --- |
| $\tfrac14\lambda_{IJ}^{AB}\langle AB\Vert IJ\rangle^{\sim}$ | 1 | $c_{ABIJ}=\lambda_{IJ}^{AB}$ |
| $\tfrac18\lambda_{IJ}^{AB}\langle AB\Vert CD\rangle^{\sim}t_{IJ}^{CD}$ | 1 | $c_{ABCD}$ |
| $\tfrac18\lambda_{IJ}^{AB}\langle KL\Vert IJ\rangle^{\sim}t_{KL}^{AB}$ | 1 | $c_{KLIJ}$ |
| $\lambda_{IJ}^{AB}\langle KB\Vert CJ\rangle^{\sim}t_{IK}^{AC}$, four equal terms of $P(IJ)P(AB)$ | 4 | $c_{KBCJ}$ |
| $\tfrac12\lambda_I^A\langle AK\Vert CD\rangle^{\sim}t_{IK}^{CD}$ | 2 | $c_{AKCD}$ |
| $-\tfrac12\lambda_I^A\langle KL\Vert IC\rangle^{\sim}t_{KL}^{AC}$ | 2 | $c_{KLIC}$ |

*Order two, block $KLCD$.* The energy contributes $t_{KL}^{CD}$. The rest is $\tfrac14\lambda_{IJ}^{AB}$ times the four classes of [`CC-EQ-105`](cc.md#cc-eq-105). With the coefficients already found they are

<a id="ccg-eq-103"></a>
**Equation `CCG-EQ-103`**

$$
\begin{aligned}
\langle\lambda,\Omega\rangle\big|_{t_2^2}={}&\sum_{KLCD}\langle KL\Vert CD\rangle\Bigl[\tfrac18\sum_{IJ}c_{KLIJ}t_{IJ}^{CD}+\tfrac12\sum_{JB}c_{KBCJ}t_{JL}^{BD}\\
&+\tfrac12\sum_Jd_{KJ}t_{JL}^{CD}-\tfrac12\sum_Bd_{BC}t_{KL}^{BD}\Bigr].
\end{aligned}
$$

The first term is $\tfrac1{16}\lambda tt$. In the second $P(IJ)$ gives two equal terms; in the third and fourth the products of $\lambda$ and $t$ with three common indices are $\mp2d$. Compare with $\tfrac14\sum\langle KL\Vert CD\rangle c_{KLCD}$ and antisymmetrize. The second bracket $x_{KLCD}=\sum c_{KBCJ}t_{JL}^{BD}$ does not change under $(KC)\leftrightarrow(LD)$, so that $P(KL)x$ is antisymmetric in $C,D$ as well and $\tfrac12\sum\langle KL\Vert CD\rangle x_{KLCD}=\tfrac14\sum\langle KL\Vert CD\rangle P(KL)x_{KLCD}$.
The ring term has the factor **one**. The one half of $\mathcal W_{KBCJ}$ belongs to a residual, where one of two equal amplitudes stays outside; here both are inside. This gives [`CCG-EQ-008`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-008).

## Multiplier equations

### Singles

$t_I^A$ occurs in the dressing only. By [`CC-EQ-004`](../../formulation/cc/cc.md#cc-eq-004) a change $\delta t_I^A$ gives

<a id="ccg-eq-104"></a>
**Equation `CCG-EQ-104`**

$$
\delta\langle\chi'_A|=-\sum_I\delta t_I^A\langle\chi'_I|,\qquad\delta|\chi''_I\rangle=\sum_A\delta t_I^A|\chi''_A\rangle ,
$$

because $\chi'_I=\chi_I$ and $\chi''_A=\chi_A$. In [`CCG-EQ-101`](#ccg-eq-101):

- an annihilation index $I$ of $\tilde f$ or of an integral becomes $A$: $\sum_P\tilde f_{PA}d_{PI}$ and, with two equal places, $\tfrac12\sum\langle PQ\Vert AR\rangle^{\sim}c_{PQIR}$;
- a creation index $A$ becomes $I$ with a minus sign: $-\sum_Q\tilde f_{IQ}d_{AQ}$ and $-\tfrac12\sum\langle IQ\Vert RS\rangle^{\sim}c_{AQRS}$;
- the occupied trace in $\tilde f_{PQ}$ contains $\chi''_K$ at an annihilation place and changes by $\langle PI\Vert QA\rangle^{\sim}$: the term with $d_{PQ}$. Its creation index is occupied and does not change;
- $\tilde E_0$ is the determinant energy of the dressed operator and changes by $\tilde f_{IA}$.

The sum is [`CCG-EQ-009`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-009). It holds for arbitrary $t$ and $\lambda$.

### Doubles

If $\delta\mathcal L=\sum_{IJAB}x_{IJAB}\,\delta t_{IJ}^{AB}$ with any numbers $x$, then, because $\delta t$ is antisymmetric in both pairs,

<a id="ccg-eq-105"></a>
**Equation `CCG-EQ-105`**

$$
\delta\mathcal L=\tfrac14\sum_{IJAB}\bigl[P(IJ)P(AB)x_{IJAB}\bigr]\delta t_{IJ}^{AB},\qquad\eta_{IJ}^{AB}=P(IJ)P(AB)x_{IJAB}.
$$

An $x$ that is already antisymmetric in a pair gets a factor two from it. The terms linear in $t_2$ give the first line of [`CCG-EQ-010`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-010), the parts of its other terms with bare dressed integrals and Fock matrices, and $\langle IJ\Vert AB\rangle$ from the energy. The four classes of [`CCG-EQ-103`](#ccg-eq-103) contain two amplitudes each:

<a id="ccg-eq-106"></a>
**Equation `CCG-EQ-106`**

$$
\begin{aligned}
\text{ladder: }&\tfrac12\sum_{KL}c_{KLIJ}\langle KL\Vert AB\rangle+\tfrac12\sum_{KL}\lambda_{KL}^{AB}\bigl(\mathcal W_{IJKL}-\langle IJ\Vert KL\rangle^{\sim}\bigr),\\
\text{ring: }&P(IJ)P(AB)\sum_{KC}\lambda_{IK}^{AC}\sum_{LD}\langle JL\Vert BD\rangle t_{KL}^{CD},\\
\text{hole: }&P(IJ)\sum_Kd_{KI}\langle KJ\Vert AB\rangle-P(IJ)\sum_K\lambda_{IK}^{AB}\bigl(\mathcal F_{JK}-\tilde f_{JK}\bigr),\\
\text{particle: }&-P(AB)\sum_Cd_{AC}\langle IJ\Vert CB\rangle+P(AB)\sum_C\lambda_{IJ}^{AC}\bigl(\mathcal F_{CB}-\tilde f_{CB}\bigr).
\end{aligned}
$$

In the ring class both amplitudes are equivalent. The class is $\tfrac12\sum\lambda tt\langle\Vert\rangle$, and the two equal derivatives cancel the one half. That is why $\overline{\mathcal W}$ of [`CCG-EQ-011`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-011) has the factor one where $\mathcal W_{KBCJ}$ has one half. In the hole and the particle class the two amplitudes are not equivalent; one derivative strips the amplitude inside $d$, the other the one outside.

The result is the transpose of the derivative of the residual, [`CCG-EQ-006`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-006), since both are derivatives of the same function.

## Undressed integrals and densities

$\tilde h=X^{T}hY$ and the same for each index of the integrals. A contraction with dressed integrals is one with undressed ones and coefficients $Xd\,Y^{T}$, $(X\otimes X)c(Y\otimes Y)^{T}$. The density of the dressed determinant is $XnY^{T}=n+\mathsf t$, frozen orbitals included, since $X_{PK}=\delta_{PK}$ for occupied $K$ and $Y_{QK}=\delta_{QK}+t_K^Q$. The trace in $\tilde f$ adds the products of $\bar d$ with it:

<a id="ccg-eq-107"></a>
**Equation `CCG-EQ-107`**

$$
\begin{aligned}
\mathcal L&=E_{\mathrm{nuc}}+\sum_{PQ}h_{PQ}\bar\gamma_{PQ}+\tfrac14\sum_{PQRS}\langle PQ\Vert RS\rangle\bar\Gamma_{PQRS},\qquad\bar\gamma=n+\mathsf t+\bar d,\\
\bar\Gamma&=(n+\mathsf t)\wedge(n+\mathsf t)+\bar d\wedge(n+\mathsf t)+(n+\mathsf t)\wedge\bar d+(X\otimes X)\,c\,(Y\otimes Y)^{T}.
\end{aligned}
$$

Take out $n\wedge n+\bar D\wedge n+n\wedge\bar D$ with $\bar D=\mathsf t+\bar d$. What is left has no $n$ and is $\bar\Gamma_{\mathrm c}$ of [`CCG-EQ-012`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-012); $\mathsf t\wedge\mathsf t$ remains once. $h$ and the integrals over real orbitals are symmetric under the exchange of creation with annihilation indices, so that only the symmetric parts count, [`CCG-EQ-013`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-013). Order one written out with $X$ and $Y$ is [`CCG-EQ-014`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-014). Frozen indices occur in $n$ alone.

$\bar\gamma$ and $\bar\Gamma$ are the matrix elements $\langle0|(1+\hat\Lambda)e^{-\hat T}a_P^{\dagger}a_Qe^{\hat T}|0\rangle$ and $\langle0|(1+\hat\Lambda)e^{-\hat T}a_P^{\dagger}a_Q^{\dagger}a_Sa_Re^{\hat T}|0\rangle$, since [`CCG-EQ-005`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-005) holds for every $\hat H$ of this form, symmetric or not. This is used for their [traces](../gradients/coupled-cluster-gradients.md#ccg-eq-166).

In terms of $f$ in place of $h$ the products with $n$ disappear, $\mathcal L=E_{\mathrm{ref}}+\sum D^{(0)}f+\tfrac14\sum\Gamma_{\mathrm c}\langle\Vert\rangle$. With the variation of $t$ this is [`CCG-EQ-002`](../../formulation/cc/cc-gradient-conventions.md#ccg-eq-002).

## Spin blocks

The rules of [M9](cc.md#cc-eq-106) apply to products of $\lambda$ and $t$ as well. A sum over an equivalent pair of spin orbitals with unlike spins occurs twice and cancels the one half, with like spins it does not: this is $w_{\sigma\tau}$ in [`CCG-EQ-015`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-015) and [`CCG-EQ-017`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-017). A contraction of an array that is antisymmetric in a pair with an antisymmetrized integral of equal spins is twice that with the ordinary integral, and for unlike spins the two orders of the pair give the same factor.

In $c_{KBCJ}=\sum\lambda_{IJ}^{AB}t_{IK}^{AC}$ the spins of $K,C$ agree and those of $B,J$ too, or $K,J$ have the spin $\sigma$ and $B,C$ the other one. The first case is $\mathfrak R^{\sigma\tau}_{kc,bj}$ with the sum over the spin $\rho$ of $I,A$. In the second $I$ must have the spin $\bar\sigma$ and $A$ the spin $\sigma$, and both amplitudes are brought to standard order by one exchange each:

<a id="ccg-eq-110"></a>
**Equation `CCG-EQ-110`**

$$
c_{k\sigma\,b\bar\sigma\,c\bar\sigma\,j\sigma}=\sum_{ia}\lambda_{i\bar\sigma\,j\sigma}^{a\sigma\,b\bar\sigma}\,t_{i\bar\sigma\,k\sigma}^{a\sigma\,c\bar\sigma}=\sum_{ia}(-\lambda_{ji}^{ab,\sigma\bar\sigma})(-t_{ki}^{ac,\sigma\bar\sigma})=\mathfrak S^{\sigma}_{kj,bc},\qquad c^{\sigma\bar\sigma}_{kbjc}=-\mathfrak S^{\sigma}_{kj,bc}.
$$

$\overline{\mathcal W}_{JCBK}$ has the same three spin cases as $\mathcal W_{KBCJ}$ in the [table of M9](cc.md#cc-eq-116), read with creation and annihilation exchanged, and the factor one in place of one half: $\overline{\mathcal M}$, $\overline{\mathcal N}$, $\overline{\mathcal L}$ of [`CCG-EQ-019`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-019). The six ring terms of [`CCG-EQ-021`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-021) are the six rows of that table. The remaining terms of the doubles follow by naming the spins.

For the singles the rules give

<a id="ccg-eq-108"></a>
**Equation `CCG-EQ-108`**

$$
\begin{aligned}
\eta_i^{a,\sigma}={}&\tilde f^{\sigma}_{ia}+\sum_p\tilde f^{\sigma}_{pa}d^{\sigma}_{pi}-\sum_q\tilde f^{\sigma}_{iq}d^{\sigma}_{aq}+\sum_{\tau}\sum_{pq}d^{\tau}_{pq}(pq|ia)^{\sim\tau\sigma}-\sum_{pq}d^{\sigma}_{pq}(pa|iq)^{\sim\sigma\sigma}\\
&+\sum_{\tau}\Bigl[\sum_{pqr}(pa|qr)^{\sim\sigma\tau}c^{\sigma\tau}_{pqir}-\sum_{qrs}(ir|qs)^{\sim\sigma\tau}c^{\sigma\tau}_{aqrs}\Bigr].
\end{aligned}
$$

The blocks in the bracket are now sorted by the number of virtual indices of the integral.

- $p,q,r=b,c,j$: $c_{bcij}=\lambda_{ij}^{bc}$ gives $\sum_{bc}(ba|cj)^{\sim}\lambda_{ij}^{bc}=\bar Q_{ij}(a,j)$.
- $p,q,r=k,l,j$ and $q,r,s=b,k,l$: the terms with $c_{klij}$ and with $(ik|bl)^{\sim}$.
- $p,q,r=k,l,c$ and $q,r,s=k,c,d$: the blocks with one $\lambda_i^a$ as a factor. The first is $-\sum_b\lambda_i^b\sum_{\tau klc}(ka|lc)t_{kl}^{bc}$ and completes $\tilde f_{ba}$ to $\mathcal F_{ba}$ of [`CC-EQ-013`](../../formulation/cc/cc.md#cc-eq-013). The second completes $\tilde f_{ij}$ to $\mathcal F_{ij}$. It stands with the other part that has two virtual annihilation indices, $q,r,s=b,c,d$, in

<a id="ccg-eq-109"></a>
**Equation `CCG-EQ-109`**

$$
-\sum_{qcd}(ic|qd)^{\sim\sigma\tau}c^{\sigma\tau}_{aqcd}=-w_{\sigma\tau}\sum_{klb}\lambda_{kl}^{ab,\sigma\tau}Q^{\sigma\tau}_{kl}(i,b)-\sum_{jk}\lambda_j^{a,\sigma}Q^{\sigma\tau}_{jk}(i,k).
$$

- The blocks with one hole and one particle in each pair of $c$ are $\mathfrak R$ and $\mathfrak S$: $c_{bkic}=\mathfrak R^{\tau\sigma}_{kc,bi}$ with $(ba|kc)^{\sim}$; $c_{kbic}$ with $(ka|bc)^{\sim}$, which is $-\mathfrak R^{\sigma\sigma}_{kc,bi}$ for equal and $-\mathfrak S^{\sigma}_{ki,bc}$ for opposite spins; and with $-1$ the same for $c_{akjc}$ and $c_{akcj}$.

Together with the first terms of $d$ this is [`CCG-EQ-024`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-024). The terms with $d_{pq}$ and a two-electron integral are the change of the dressed Fock matrix for the additional density $\sum_{pq}X_{\mu p}d_{pq}Y_{\nu q}$, projected on the bare orbitals $i$ and $a$. The density is not symmetric; its first index belongs to creation, as in [`CC-EQ-006`](../../formulation/cc/cc.md#cc-eq-006).

## Closed shell

The solution is a spin scalar. $\hat\Lambda$ then is one too, because the equation [`CCG-EQ-006`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-006) is covariant under spin rotations and its solution on the symmetric space is unique. Hence $\lambda^{\sigma\sigma}=\lambda-\lambda'$ with the prime for exchanged particles, and with $\lambda+(\lambda-\lambda')=\tilde\lambda$ and $t+(t-t')=u$ the sums over the second spin in [`CCG-EQ-015`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-015) give [`CCG-EQ-027`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-027). For $d_{bc}$, for example, $\tfrac12(\lambda-\lambda')(t-t')+\lambda t$ contracted over $i,j,a$ is $2\lambda t-\lambda't$, since $\lambda't'$ gives the same sum as $\lambda t$ and $\lambda t'$ the same as $\lambda't$.

$c^{\sigma\sigma}=c^{\alpha\beta}-c^{\alpha\beta}$ with exchanged last indices holds for every block, because $c$ belongs to a spin scalar. So the opposite-spin block is enough. Its ring part is, with sums over $ia$ understood,

<a id="ccg-eq-111"></a>
**Equation `CCG-EQ-111`**

$$
\mathfrak R=\lambda_{ij}^{ab}(t-t')_{ik}^{ac}+(\lambda-\lambda')_{ij}^{ab}t_{ik}^{ac}=\tfrac12\tilde\lambda_{ij}^{ab}u_{ik}^{ac}-\tfrac12\lambda'{}_{ij}^{ab}t'{}_{ik}^{ac},\qquad\mathfrak S=\lambda'{}_{ij}^{ab}t'{}_{ik}^{ac}.
$$

In [`CCG-EQ-018`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-018) the sum over $\rho$ needs $\mathfrak R^{\alpha\beta}t^{\beta\beta}+\mathfrak R^{\alpha\alpha}t^{\alpha\beta}$, and $\mathfrak R^{\alpha\alpha}=\mathfrak R+\mathfrak S$, which follows from $c^{\alpha\alpha}_{kbcj}=c_{kbcj}-c_{kbjc}$. This gives $\mathfrak Ru+\mathfrak St$. The terms of the doubles equation reduce in the same way, with $\overline{\mathcal M}_{jb,ck}=\overline{\mathcal N}_{jb,ck}+\overline{\mathcal L}_{jk,cb}$. For the singles

<a id="ccg-eq-112"></a>
**Equation `CCG-EQ-112`**

$$
\begin{aligned}
\eta_i^a={}&\tilde F_{ia}+\sum_b\lambda_i^b\tilde F_{ba}-\sum_j\lambda_j^a\tilde F_{ij}+\sum_kd_{ki}\tilde F_{ka}-\sum_cd_{ac}\tilde F_{ic}+\sum_{pq}d_{pq}\bigl[2(pq|ia)^{\sim}-(pa|iq)^{\sim}\bigr]\\
&+\sum_{pqr}(pa|qr)^{\sim}\hat c_{pqir}-\sum_{qrs}(ir|qs)^{\sim}\hat c_{aqrs},\qquad\hat c_{pqrs}=2c_{pqrs}-c_{pqsr}.
\end{aligned}
$$

Sorting the blocks as above gives [`CCG-EQ-031`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-031): $\hat c_{bkic}=2\mathfrak R+\mathfrak S=\mathfrak T$ and $\hat c_{kbic}=-(2\mathfrak S+\mathfrak R)=-\mathfrak V$. The densities summed over the four pairs of spins contain $\sum_{\sigma\tau}c^{\sigma\tau}=2c+2(c-c')=2\hat c$, four direct and two exchange products, [`CCG-EQ-032`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-032).

<a id="ao-derivation"></a>
## Contractions over basis functions

Let $Q_{ij}(p,q)$ be the ladder of the amplitudes and $\mathfrak z_{ij}^{pq}$ any array. By the symmetry of the integrals in $\mu\nu$ and in $\lambda\kappa$

<a id="ccg-eq-113"></a>
**Equation `CCG-EQ-113`**

$$
\sum_{ijpq}\mathfrak z_{ij}^{pq}Q_{ij}(p,q)=\sum_{ijcd}t_{ij}^{cd}\sum_{\nu\kappa}C^{\sigma}_{\nu c}C^{\tau}_{\kappa d}\sum_{\mu\lambda}(\mu\nu|\lambda\kappa)\sum_{pq}X^{\sigma}_{\mu p}X^{\tau}_{\lambda q}\mathfrak z_{ij}^{pq}.
$$

The contraction with the AO integrals is its own transpose; only the coefficients change their places. For $\mathfrak z=\lambda$ and with $Y$ for the outer coefficients this is $\bar Q$ of [`CCG-EQ-022`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-022). One array $\mathfrak z$ that contains $\lambda_{ij}^{cd}$, the products with single multipliers and $c_{klij}$ together would **not** do for the singles and for equal spins: they need $2\lambda-\lambda'$, or $w_{\sigma\tau}$, in another place than the doubles. Only the part with two virtual indices is a ladder. The rest are blocks of integrals.

*$\Theta$.* Insert [`CCG-EQ-013`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-013) into [`CCG-EQ-004`](../../formulation/cc/cc-gradient-conventions.md#ccg-eq-004). The factor two cancels the one half:

<a id="ccg-eq-114"></a>
**Equation `CCG-EQ-114`**

$$
\Theta^{\sigma}_{\mu p}=\sum_{\tau}\sum_{qrs}(\mu r|qs)^{\sigma\tau}\bigl[(\bar\Gamma^{\sigma\tau}_{\mathrm c})_{pq,rs}+(\bar\Gamma^{\sigma\tau}_{\mathrm c})_{rs,pq}\bigr].
$$

In the part $XXcYY$ the first term contains $X_{pp'}$ outside, and the other three coefficient matrices dress the integral: $\sum_{p'}X_{pp'}\Theta'_{\mu p'}$. In the second term $p$ is an annihilation index and $Y_{pr'}$ stands outside: $\sum_{r'}Y_{pr'}\Theta''_{\mu r'}$. The products $\mathsf t\,\mathsf t+\bar d\,\mathsf t+\mathsf t\,\bar d$ with their exchange parts are $v_{pr}\mathsf t_{qs}+\mathsf t_{pr}\bar d_{qs}$, or $\mathsf t_{pr}v_{qs}+\bar d_{pr}\mathsf t_{qs}$, $v=\mathsf t+\bar d$.
The sum over $q,s$ is $\Phi$ of [`CCG-EQ-035`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-035), and the second form gives $\Phi[v]C\mathsf t^{T}+\Phi[\mathsf t]C\bar d^{T}$; exchanged places give the transposed matrices. This is [`CCG-EQ-036`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-036), and with $\sum_{\sigma\tau}$ and $\hat c$ [`CCG-EQ-037`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-037).

<a id="inexact"></a>
## Amplitudes and multipliers that are not exact

Let $t=t_\star+\delta t$ and $\lambda=\lambda_\star+\delta\lambda$ with the exact $t_\star,\lambda_\star$. $\mathcal L$ is stationary there and linear in $\lambda$. With its second derivative $\mathcal L_{tt}$

<a id="ccg-eq-118"></a>
**Equation `CCG-EQ-118`**

$$
E(t)+\langle\lambda,\Omega(t)\rangle=E_\star+\langle\delta\lambda,\mathsf J\delta t\rangle+\tfrac12\langle\delta t,\mathcal L_{tt}\delta t\rangle+O(3).
$$

The error of $E(t)$ alone is of first order in $\Omega$, [`CC-EQ-115`](cc.md#cc-eq-115). With the multipliers it is of the orders $\lVert\Omega\rVert^2$ and $\lVert\Omega\rVert\lVert\eta\rVert$, with factors $\mathsf J^{-1}$.

A derivative keeps errors of first order. Let $x$ be the perturbation, $t^x,\lambda^x$ the derivatives of the exact solution and $\eta$, $\Omega$ the residuals at $(t,\lambda)$. Then

<a id="ccg-eq-119"></a>
**Equation `CCG-EQ-119`**

$$
\left(\frac{\partial\mathcal L}{\partial x}\right)_{t,\lambda}-\frac{\mathrm dE_\star}{\mathrm dx}=-\langle\eta,t^x\rangle-\langle\Omega,\lambda^x\rangle+O(2).
$$

*Proof.* Let $\zeta=(t,\lambda)$ and $\rho=\partial\mathcal L/\partial\zeta=(\eta,\Omega)$. To first order $\rho=\mathcal L_{\zeta\zeta}\delta\zeta$. Differentiating the condition $\partial\mathcal L/\partial\zeta=0$ along the solution gives $\zeta^x=-\mathcal L_{\zeta\zeta}^{-1}\mathcal L_{\zeta x}$. The left side is $\mathcal L_{x\zeta}\delta\zeta+O(2)=\mathcal L_{x\zeta}\mathcal L_{\zeta\zeta}^{-1}\rho+O(2)=-\langle\zeta^x,\rho\rangle+O(2)$. Hence, still to first order,

<a id="ccg-eq-120"></a>
**Equation `CCG-EQ-120`**

$$
\left|\left(\frac{\partial\mathcal L}{\partial x}\right)_{t,\lambda}-\frac{\mathrm dE_\star}{\mathrm dx}\right|\le\lVert\eta\rVert\,\lVert t^x\rVert+\lVert\Omega\rVert\,\lVert\lambda^x\rVert .
$$

The norms on the right are not computed. If they are of order one, the error is of the size of the two residuals; near a singular $\mathsf J$ they grow. The statement is for fixed orbitals; the errors of the determinant and of the response equation come on top.

<a id="multiplier-checks"></a>
## Transformations and checks

Exact rational arithmetic in [`verify_cc_multipliers.py`](../../../tools/symbolic/verify_cc_multipliers.py) (CTest `symbolic-cc-multipliers`), for small models with random integers, arbitrary amplitudes and multipliers unless said, $f$ not diagonal and $f_{IA}\ne0$, with and without frozen orbitals. The residual of M9 is that of [`verify_cc.py`](../../../tools/symbolic/verify_cc.py), where it is checked against operators on determinants. Finite evidence, not a proof for every size.

| ID | Transformation | Check |
| --- | --- | --- |
| `CCG-TR-001` | [`CCG-EQ-101`](#ccg-eq-101) to [`CCG-EQ-103`](#ccg-eq-103) → [`CCG-EQ-007`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-007), [`CCG-EQ-008`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-008) | The value of $\mathcal L$ from energy and residual of M9. Control: one half in the ring term of $c_{KLCD}$ |
| `CCG-TR-002` | [`CCG-EQ-104`](#ccg-eq-104) to [`CCG-EQ-106`](#ccg-eq-106) → [`CCG-EQ-009`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-009) to [`CCG-EQ-011`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-011) | $\langle\eta,r\rangle$ against the exact derivative of $E+\langle\lambda,\Omega\rangle$ along random $r$, which is the transposition of $\mathsf J$. Control: $\mathcal W$ of M9 in place of $\overline{\mathcal W}$ |
| `CCG-TR-003` | [`CCG-EQ-107`](#ccg-eq-107) → [`CCG-EQ-012`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-012) to [`CCG-EQ-014`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-014) | **Every** element of $\bar\gamma$ and $\bar\Gamma$ against operator strings between $\langle0\vert(1+\hat\Lambda)e^{-\hat T}$ and $e^{\hat T}\vert0\rangle$ on determinants |
| `CCG-TR-004` | [`CCG-EQ-108`](#ccg-eq-108) to [`CCG-EQ-110`](#ccg-eq-110) → [`CCG-EQ-015`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-015) to [`CCG-EQ-026`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-026) | All spin blocks of $c$, $\eta$, $D$, $\Gamma_{\mathrm c}$ against spin orbitals; unequal sizes of all spaces, different orbitals of the spins, an empty spin. Both forms of the singles |
| `CCG-TR-005` | [`CCG-EQ-111`](#ccg-eq-111), [`CCG-EQ-112`](#ccg-eq-112) → [`CCG-EQ-027`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-027) to [`CCG-EQ-032`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-032) | Closed shell against spin blocks |
| `CCG-TR-006` | [`CCG-EQ-113`](#ccg-eq-113), [`CCG-EQ-114`](#ccg-eq-114) → [`CCG-EQ-022`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-022), [`CCG-EQ-034`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-034) to [`CCG-EQ-037`](../../formulation/cc/ccsd-multipliers.md#ccg-eq-037) | Both forms of the transposed ladder; one use of the contraction with a free row; $\Theta$ from dressed blocks against its definition, spin blocks and closed shell |
| `CCG-TR-007` | [`CCG-EQ-118`](#ccg-eq-118), [`CCG-EQ-119`](#ccg-eq-119) | First-order coefficients at an exact solution of a model whose integrals are chosen so that rational amplitudes solve it: zero for the corrected energy, and as stated for the derivative. The bound [`CCG-EQ-120`](#ccg-eq-120) is not tested |

Not checked here: complex orbitals, which are excluded, and singular $\mathsf J$. That the existing contraction of M9 gives $\bar Q$ without a change was seen numerically, outside the repository.
