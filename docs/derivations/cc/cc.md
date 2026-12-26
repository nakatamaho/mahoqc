# CCSD and CCSD(T): derivations

M9, independent derivation, reviewed, judged, revised and rechecked on 2026-12-24 by AI agents; accepted by the owner on 2026-12-24. See the
[working notes](../../notes/cc/m9-cc-notes.md), the
[notation](../../formulation/notation.md#cc-notation), the
[normative results](../../formulation/cc/cc.md), the [design](../../design/cc.md) and the
[verification plan](../../verification/cc.md). External equation numbers belong to
their sources and are not MahoQC identifiers. The spin-orbital equations, the
spin blocks and the triples contractions were derived independently. The notes compare the
results with [MEST](../../notes/cc/m9-cc-notes.md#comparison) and with the
[original papers](../../notes/cc/m9-cc-notes.md#paper-comparison) and state the limits of the comparison.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`CC-EQ-101`](#cc-eq-101) | Elementary operators after the singles transformation | [`CC-EQ-004`](../../formulation/cc/cc.md#cc-eq-004) |
| [`CC-EQ-102`](#cc-eq-102) | Dressed Hamiltonian in normal order | [`CC-EQ-005`](../../formulation/cc/cc.md#cc-eq-005) |
| [`CC-EQ-103`](#cc-eq-103) | Terminating expansions of energy and residuals | [`CC-EQ-003`](../../formulation/cc/cc.md#cc-eq-003) |
| [`CC-EQ-104`](#cc-eq-104) | Terms linear in the doubles | [`CC-EQ-009`](../../formulation/cc/cc.md#cc-eq-009) |
| [`CC-EQ-105`](#cc-eq-105) | Terms quadratic in the doubles | [`CC-EQ-010`](../../formulation/cc/cc.md#cc-eq-010) |
| [`CC-EQ-106`](#cc-eq-106) | Spin summation of a pair contraction | [`CC-EQ-014`](../../formulation/cc/cc.md#cc-eq-014) |
| [`CC-EQ-107`](#cc-eq-107) | Closed-shell form of the ring intermediates | [`CC-EQ-021`](../../formulation/cc/cc.md#cc-eq-021) |
| [`CC-EQ-108`](#cc-eq-108) | Covariance under rotations inside the orbital classes | [`CC-EQ-027`](../../formulation/cc/cc.md#cc-eq-027) |
| [`CC-EQ-109`](#cc-eq-109) | Stationarity of the ROHF determinant | [`CC-EQ-026`](../../formulation/cc/cc.md#cc-eq-026) |
| [`CC-EQ-110`](#cc-eq-110) | Leading connected triples | [`CC-EQ-030`](../../formulation/cc/cc.md#cc-eq-030) |
| [`CC-EQ-111`](#cc-eq-111) | Order of the terms of the triples energy | [`CC-EQ-029`](../../formulation/cc/cc.md#cc-eq-029) |
| [`CC-EQ-112`](#cc-eq-112) | Triples energy as projections | [`CC-EQ-029`](../../formulation/cc/cc.md#cc-eq-029) |
| [`CC-EQ-113`](#cc-eq-113) | Spin-orbital numerators from the closed-shell ones | [`CC-EQ-033`](../../formulation/cc/cc.md#cc-eq-033) |
| [`CC-EQ-114`](#cc-eq-114) | Spin sum of the closed-shell triples energy | [`CC-EQ-034`](../../formulation/cc/cc.md#cc-eq-034) |
| [`CC-EQ-115`](#cc-eq-115) | Error of the energy for a nonzero residual | [`CC-EQ-022`](../../formulation/cc/cc.md#cc-eq-022) |
| [`CC-EQ-116`](#cc-eq-116) | Ring term with the external exchanges written out | [`CC-EQ-017`](../../formulation/cc/cc.md#cc-eq-017) |
| [`CC-EQ-117`](#cc-eq-117) | Ring intermediate for unlike contracted spins | [`CC-EQ-014`](../../formulation/cc/cc.md#cc-eq-014) |
| [`CC-EQ-118`](#cc-eq-118) | Ring value of the two-electron witness | [`CC-EQ-010`](../../formulation/cc/cc.md#cc-eq-010) |
| [`CC-EQ-119`](#cc-eq-119) | Imaginary orbital rotations | [`CC-EQ-026`](../../formulation/cc/cc.md#cc-eq-026) |
| [`CC-EQ-120`](#cc-eq-120) | Leading multipliers | [`CC-EQ-029`](../../formulation/cc/cc.md#cc-eq-029) |
| [`CC-EQ-121`](#cc-eq-121) | Leading order of the connected quadruples | [`CC-EQ-029`](../../formulation/cc/cc.md#cc-eq-029) |
| [`CC-EQ-122`](#cc-eq-122) | Nine choices of the triples numerators | [`CC-EQ-031`](../../formulation/cc/cc.md#cc-eq-031) |
| [`CC-EQ-123`](#cc-eq-123) | Singles ladder from a triangle of pairs | [`CC-EQ-019`](../../formulation/cc/cc.md#cc-eq-019) |

<a id="assumptions"></a>
## Assumptions

**CC-AS-001.** The spin orbitals are orthonormal, the reference is one determinant, and occupied and virtual spin orbitals are
disjoint sets. Nothing is assumed about $f$ until the triples correction. Orbitals, integrals and amplitudes may be complex.

**CC-AS-002.** The Hamiltonian has one- and two-body terms, conserves $N_{\alpha}$ and $N_{\beta}$, and is Hermitian. Hermiticity is
used only where a bra is turned into a ket, in the section on triples.

**CC-AS-003.** Closed-shell sections: both spins have the same real spatial orbitals and occupations.

**CC-AS-004.** Statements on perturbation orders: the reference is fixed, the orbitals are semicanonical, and
$\hat H-E_{\mathrm{ref}}=\hat F_0+\lambda\hat H_1$ with $\hat F_0$ the normal-ordered diagonal part of $f$. The perturbation
$\hat H_1=\hat V+\hat F_{\mathrm{od}}$ has two separate parts: $\hat V$ is **only** the normal-ordered two-body operator, and $\hat F_{\mathrm{od}}$ holds
the off-diagonal elements of $f$, here $\hat F_{\mathrm{ov}}$ (lowering, $f_{IA}$) and its adjoint $\hat F_{\mathrm{vo}}$ (raising, $f_{AI}$). In the order argument below, each
occurrence of $\hat V$, $\hat F_{\mathrm{ov}}$, $\hat F_{\mathrm{vo}}$ or one of their matrix elements in a contraction includes its factor $\lambda$; $\hat H_1$ itself denotes the unscaled
perturbation. A superscript $(n)$ denotes the entire term of order $n$, including $\lambda^n$. All same-spin virtual-minus-occupied gaps are positive and bounded away from zero, and the solution is the branch with $t\to0$ for $\lambda\to0$. An order is that of the leading term of a generic
system; its coefficient may vanish in a particular one.

**CC-AS-005.** The error estimate [`CC-EQ-115`](#cc-eq-115) assumes a nonsingular Jacobian at the solution $t_{\star}$ and amplitudes close to that same solution.

## Dressing by the singles

$\hat T_1$ contains only $a_A^{\dagger}a_I$. From $[a_P^{\dagger},a_A^{\dagger}a_I]=-\delta_{PI}a_A^{\dagger}$ and
$[a_P,a_A^{\dagger}a_I]=\delta_{PA}a_I$ the second commutators vanish, because $a_A^{\dagger}$ and $a_I$ commute with $\hat T_1$. Hence

<a id="cc-eq-101"></a>
**Equation `CC-EQ-101`**

$$
\begin{aligned}
e^{-\hat T_1}a_I^{\dagger}e^{\hat T_1}&=a_I^{\dagger}-\sum_A t_I^A a_A^{\dagger},&
e^{-\hat T_1}a_A^{\dagger}e^{\hat T_1}&=a_A^{\dagger},\\
e^{-\hat T_1}a_Ae^{\hat T_1}&=a_A+\sum_I t_I^A a_I,&
e^{-\hat T_1}a_Ie^{\hat T_1}&=a_I .
\end{aligned}
$$

Insert this in $\hat H$ and collect the coefficient of each original string. The string $a_A^{\dagger}a_Q$ receives $h_{AQ}$ and,
from every $a_I^{\dagger}$, $-t_I^Ah_{IQ}$: the index of a creation operator belongs to $\chi'$. The string $a_P^{\dagger}a_I$ receives
$h_{PI}+\sum_At_I^Ah_{PA}$: the index of an annihilation operator belongs to $\chi''$. The two-body part has the same rule for each
index, so [`CC-EQ-004`](../../formulation/cc/cc.md#cc-eq-004) and [`CC-EQ-005`](../../formulation/cc/cc.md#cc-eq-005) hold and nothing else changes. The transformation is a similarity transformation, not a
unitary one; $\langle\chi'_P|\chi''_Q\rangle=\delta_{PQ}$ remains. Since $\chi'_I=\chi_I$ and $\chi''_A=\chi_A$, an integral with
occupied creation and virtual annihilation indices is unchanged. The dressed operator has the same normal-ordered form as the original one,

<a id="cc-eq-102"></a>
**Equation `CC-EQ-102`**

$$
e^{-\hat T_1}\hat He^{\hat T_1}=\tilde E_0+\sum_{PQ}\tilde f_{PQ}\{a_P^{\dagger}a_Q\}
+\tfrac14\sum_{PQRS}\langle PQ\Vert RS\rangle^{\sim}\{a_P^{\dagger}a_Q^{\dagger}a_Sa_R\},\qquad
\tilde E_0=E_{\mathrm{nuc}}+\sum_I\tilde h_{II}+\tfrac12\sum_{IJ}\langle IJ\Vert IJ\rangle^{\sim} .
$$

because contractions with respect to $|0\rangle$ use only $\langle0|a_I^{\dagger}a_J|0\rangle=\delta_{IJ}$ and
$\langle0|a_Aa_B^{\dagger}|0\rangle=\delta_{AB}$, not the Hermiticity of the integrals.

In the AO basis the contracted density of $\tilde f$ is
$\sum_k|\chi''_k\rangle\langle\chi'_k|$ with $\chi'_k=\chi_k$, which gives $D^{\sigma}$ of [`CC-EQ-006`](../../formulation/cc/cc.md#cc-eq-006). In the exchange
term the first AO index of $(\mu\kappa|\lambda\nu)$ belongs to the free creation index and the third to the bra of the density, so the
density enters as $D_{\kappa\lambda}$ and not as its transpose. For a symmetric density the difference is invisible.

## Residuals in spin orbitals

Write $\tilde H$ for the operator [`CC-EQ-102`](#cc-eq-102). The normal-ordered $\tilde H$ changes the excitation level by $-2$ to $+2$ and every
$\hat T_2$ raises it by two. In a nested commutator each $\hat T_2$ shares at least one contraction with $\tilde H$; $\hat T_2$ operators do not
contract with each other. A term with $n$ operators $\hat T_2$ therefore has level at least $2n-2$. This terminates the expansions:

<a id="cc-eq-103"></a>
**Equation `CC-EQ-103`**

$$
\begin{aligned}
E_{\mathrm{CCSD}}&=\tilde E_0+\langle0|[\tilde H,\hat T_2]|0\rangle,\qquad
\Omega_I^A=\langle{}_I^A|\tilde H+[\tilde H,\hat T_2]|0\rangle,\\
\Omega_{IJ}^{AB}&=\langle{}_{IJ}^{AB}|\tilde H+[\tilde H,\hat T_2]+\tfrac12[[\tilde H,\hat T_2],\hat T_2]|0\rangle .
\end{aligned}
$$

**Energy.** Only the de-excitation part of level $-2$ closes $\hat T_2$: $\tfrac14\cdot\tfrac14$ times four equal contractions, [`CC-EQ-007`](../../formulation/cc/cc.md#cc-eq-007).
With the undressed operator the same quantity is the sum of the full contractions of $f$ with $\hat T_1$ and of $V$ with $\hat T_2$ and
$\tfrac12\hat T_1^2$, which gives [`CC-EQ-011`](../../formulation/cc/cc.md#cc-eq-011).

**Singles.** The bare term is $\tilde f_{AI}$. With $\hat T_2$ the level $-1$ part of $\tilde H$ is needed: $\tilde f_{KC}$ (all four pairings with
$\tfrac14t$ are equal), $\langle AK\Vert CD\rangle^{\sim}$ and $\langle KL\Vert IC\rangle^{\sim}$, each with one pair of equivalent
contracted lines and hence a factor one half. The external line on the integral instead of the amplitude gives the sign: [`CC-EQ-008`](../../formulation/cc/cc.md#cc-eq-008).

**Doubles, linear.** The level 0 part of $\tilde H$ has a particle, a hole, a particle–particle, a hole–hole and a particle–hole piece:

<a id="cc-eq-104"></a>
**Equation `CC-EQ-104`**

$$
\begin{aligned}
\langle{}_{IJ}^{AB}|[\tilde H,\hat T_2]|0\rangle={}&P(AB)\sum_C\tilde f_{BC}t_{IJ}^{AC}-P(IJ)\sum_K\tilde f_{KJ}t_{IK}^{AB}
+\tfrac12\sum_{CD}\langle AB\Vert CD\rangle^{\sim}t_{IJ}^{CD}\\
&+\tfrac12\sum_{KL}\langle KL\Vert IJ\rangle^{\sim}t_{KL}^{AB}+P(IJ)P(AB)\sum_{KC}\langle KB\Vert CJ\rangle^{\sim}t_{IK}^{AC} .
\end{aligned}
$$

The antisymmetrizers appear because each external line can be attached to the integral or to the amplitude; the ladder terms are already
antisymmetric.

**Doubles, quadratic.** Only $\langle KL\Vert CD\rangle$ has level $-2$. Its four lines are divided between two amplitudes. A division
two holes / two particles, one hole / one particle and hole-pair or particle-pair plus one line gives the four classes

<a id="cc-eq-105"></a>
**Equation `CC-EQ-105`**

$$
\begin{aligned}
\tfrac12\langle{}_{IJ}^{AB}|[[\tilde H,\hat T_2],\hat T_2]|0\rangle=\sum_{KLCD}\langle KL\Vert CD\rangle\Bigl[&
\tfrac14t_{IJ}^{CD}t_{KL}^{AB}+P(IJ)t_{IK}^{AC}t_{JL}^{BD}\\
&-\tfrac12P(IJ)t_{JL}^{CD}t_{IK}^{AB}-\tfrac12P(AB)t_{KL}^{BD}t_{IJ}^{AC}\Bigr].
\end{aligned}
$$

The two amplitudes are equivalent, which cancels the factor one half of the expansion. In the second class the simultaneous exchange
$(IAKC)\leftrightarrow(JBLD)$ maps the term on itself, so $P(IJ)=\tfrac12P(IJ)P(AB)$ there. This puts one half in $\mathcal W_{KBCJ}$; the
factor one half in $\mathcal W_{KLIJ}$ is the $\tfrac14=\tfrac12\cdot\tfrac12$ of the first class. The third and fourth class go completely into
$\mathcal F$. Collecting gives [`CC-EQ-009`](../../formulation/cc/cc.md#cc-eq-009) and [`CC-EQ-010`](../../formulation/cc/cc.md#cc-eq-010). An intermediate with a full instead of a half ring term is a double count.
The same quadratic ladder coefficient follows from the sum of the two ladder terms in [Stanton et al.](../../references/bibliography.md#stanton-1991) (2), (6) and (7); their (8) has the same half in the ring intermediate.

Two electrons are enough to detect it, also at $t_1=0$. With two holes $\hat T_2^2|0\rangle=0$, but the four classes do not vanish one by
one. Take only $t_{12}^{ab}=x$ and $\langle12\Vert ab\rangle=y$ (and their exchanges). In the order of [`CC-EQ-105`](#cc-eq-105),

<a id="cc-eq-118"></a>
**Equation `CC-EQ-118`**

$$
\tfrac12\langle{}_{12}^{ab}|[[\tilde H,\hat T_2],\hat T_2]|0\rangle=yx^2+2yx^2-2yx^2-2yx^2=-yx^2=-\langle{}_{12}^{ab}|\hat T_2\hat V\hat T_2|0\rangle .
$$

A wrong factor in the ring class alone changes the sum whenever $x$ and $y$ are not zero. What two electrons do not
reach are terms with more than two different holes.

The residual is at most quadratic in $\hat T_2$. The dressing adds at most one factor $\hat T_1$ per index of an integral, and counting excitation
levels as above, now with $\hat T_1$ (level one) included, gives a total degree of at most four.

## Spin blocks

Spin conservation makes $\langle p\sigma\,q\tau\Vert r\sigma'\,s\tau'\rangle$ vanish unless the spins of creation and annihilation indices
agree as sets. A sum over an equivalent pair of spin orbitals with unlike spins occurs twice, once per order, and cancels the one half; with
like spins the antisymmetry of $t$ turns the exchange integral into the direct one:

<a id="cc-eq-106"></a>
**Equation `CC-EQ-106`**

$$
\tfrac12\sum_{CD}\langle KL\Vert CD\rangle t_{IJ}^{CD}\longrightarrow
\begin{cases}
\sum_{cd}(kc|ld)^{\sigma\sigma}t_{ij}^{cd,\sigma\sigma},&\text{all spins }\sigma,\\
\sum_{cd}(kc|ld)^{\alpha\beta}t_{ij}^{cd,\alpha\beta},&KL\text{ and }IJ\text{ both }\alpha\beta .
\end{cases}
$$

The same rule applies to the ladder, to $\mathcal F$, and to the energy.

For the ring term $R_{IJ}^{AB}=P(IJ)P(AB)\sum_{KC}\mathcal W_{KBCJ}t_{IK}^{AC}$ write out the four external exchanges for
$I,A$ of spin $\alpha$ and $J,B$ of spin $\beta$, and call them (1) to (4):

<a id="cc-eq-116"></a>
**Equation `CC-EQ-116`**

$$
R_{IJ}^{AB}=\sum_{KC}\Bigl[\mathcal W_{KBCJ}t_{IK}^{AC}-\mathcal W_{KBCI}t_{JK}^{AC}-\mathcal W_{KACJ}t_{IK}^{BC}+\mathcal W_{KACI}t_{JK}^{BC}\Bigr].
$$

Spin conservation of the amplitude and of the integral fixes the spins of $K,C$ in each term:

| Term | Spins of $K$, $C$ | Amplitude in standard order | Intermediate | Contribution |
| --- | --- | --- | --- | --- |
| (1) | $\alpha,\alpha$ | $t_{ik}^{ac,\alpha\alpha}$ | $\mathcal N^{\beta}_{kc,bj}$ | $+\mathcal N^{\beta}t^{\alpha\alpha}$ |
| (1) | $\beta,\beta$ | $t_{ik}^{ac,\alpha\beta}$ | $\mathcal M^{\beta}_{kc,bj}$ | $+\mathcal M^{\beta}t^{\alpha\beta}$ |
| (2) | $\alpha,\beta$ | $t_{j\beta\,k\alpha}^{a\alpha\,c\beta}=-t_{kj}^{ac,\alpha\beta}$ | $\mathcal L^{\alpha}_{ki,bc}$ | $(-)(-)=+\mathcal L^{\alpha}t^{\alpha\beta}$ |
| (3) | $\beta,\alpha$ | $t_{i\alpha\,k\beta}^{b\beta\,c\alpha}=-t_{ik}^{cb,\alpha\beta}$ | $\mathcal L^{\beta}_{kj,ac}$ | $(-)(-)=+\mathcal L^{\beta}t^{\alpha\beta}$ |
| (4) | $\beta,\beta$ | $t_{jk}^{bc,\beta\beta}$ | $\mathcal N^{\alpha}_{kc,ai}$ | $+\mathcal N^{\alpha}t^{\beta\beta}$ |
| (4) | $\alpha,\alpha$ | $t_{j\beta\,k\alpha}^{b\beta\,c\alpha}=t_{kj}^{cb,\alpha\beta}$ | $\mathcal M^{\alpha}_{kc,ai}$ | $+\mathcal M^{\alpha}t^{\alpha\beta}$ |

The spins not listed give zero. In (2) and (3) the sign of the exchange is cancelled by the reordering of the amplitude, so $\mathcal L$ enters
with a plus sign; its own bare term is negative, because an integral with unlike $K$ and $C$ has only its exchange part:

<a id="cc-eq-117"></a>
**Equation `CC-EQ-117`**

$$
\begin{aligned}
\mathcal W_{k\sigma\,b\bar\sigma\,c\bar\sigma\,i\sigma}
&=\langle k\sigma\,b\bar\sigma\Vert c\bar\sigma\,i\sigma\rangle^{\sim}
-\tfrac12\sum_{ld}\langle k\sigma\,l\bar\sigma\Vert c\bar\sigma\,d\sigma\rangle t_{il}^{db,\sigma\bar\sigma}\\
&=-(ki|bc)^{\sim\sigma\bar\sigma}+\tfrac12\sum_{l\in\mathcal O_{\bar\sigma}}\sum_{d\in\mathcal V_{\sigma}}(kd|lc)^{\sigma\bar\sigma}t_{il}^{db,\sigma\bar\sigma}=\mathcal L^{\sigma}_{ki,bc}.
\end{aligned}
$$

For $K,C$ of one spin, $t_{JL}^{DB}=-t_{JL}^{BD}$ turns the $-\tfrac12$ of [`CC-EQ-010`](../../formulation/cc/cc.md#cc-eq-010) into the $+\tfrac12$ of $\mathcal M$ and $\mathcal N$; the sum over
the spin of $L,D$ gives their two terms. In the $\sigma\sigma$ block all four external spins are equal, so $K$ and $C$ have equal spins in every
term: $K,C$ of spin $\sigma$ give $\mathcal M^{\sigma}t^{\sigma\sigma}$, of spin $\bar\sigma$ $\mathcal N^{\sigma}t^{\sigma\bar\sigma}$, and $P(ij)P(ab)$ stays. There is no $\mathcal L$ in it.
The results are [`CC-EQ-013`](../../formulation/cc/cc.md#cc-eq-013)–[`CC-EQ-017`](../../formulation/cc/cc.md#cc-eq-017).

## Closed shell

With CC-AS-003 the reference is a singlet and $\hat H$ commutes with the spin operators. If $\hat T$ is a spin scalar, so is
$e^{-\hat T}\hat He^{\hat T}$, and the residual has the spin structure of the amplitudes; the relation
$t^{\sigma\sigma}=t-t'$ with $t'^{ab}_{ij}=t_{ij}^{ba}$ is thus preserved. It is enough to reduce the $\alpha\beta$ block. Let
$\mathcal N$, $\mathcal M$, $\mathcal L$ be the common values for both spins. Direct substitution of $t^{\sigma\sigma}=t-t'$ gives

<a id="cc-eq-107"></a>
**Equation `CC-EQ-107`**

$$
\mathcal L_{ki,bc}=-\mathcal C_{kibc},\qquad
\mathcal M_{kc,bj}=\mathcal N_{kc,bj}-\mathcal C_{kjbc},\qquad
\mathcal N_{kc,bj}=\tfrac12\bigl(\mathcal D_{bjkc}+\mathcal C_{kjbc}\bigr).
$$

Hence, with $t_{ik}^{ac,\sigma\sigma}+t_{ik}^{ac}=u_{ik}^{ac}$,
$\mathcal N(t-t')+\mathcal Mt=\mathcal Nu-\mathcal Ct=\tfrac12\mathcal Du-\tfrac12\mathcal Ct'$.
This is one half of the ring part of $\Lambda$ in [`CC-EQ-020`](../../formulation/cc/cc.md#cc-eq-020); the other half follows by exchanging the pairs, and $\mathcal L$ gives the
term without one half. The sums over $\tau$ in [`CC-EQ-013`](../../formulation/cc/cc.md#cc-eq-013) and [`CC-EQ-015`](../../formulation/cc/cc.md#cc-eq-015) give $u$ in the same way.
The contraction with $\mathcal D$ has $u_{jk}^{bc}$ outside and a positive quadratic part inside, as in [MEST](../../references/bibliography.md#helgaker-jorgensen-olsen-mest) (13.7.104); [Koch et al.](../../references/bibliography.md#koch-1996) (23) is printed with the other order of the outer indices and the other inner sign.
The positive inner half and the outer $u_{jk}^{bc}$ also follow by combining $2j-k$ and its multiplier in [Scuseria, Janssen and Schaefer](../../references/bibliography.md#scuseria-1988), Table II.

For the norm [`CC-EQ-022`](../../formulation/cc/cc.md#cc-eq-022) the two same-spin blocks give $2\cdot\tfrac14\sum(x-x')^2=\sum x(x-x')$ and the mixed block $\sum x^2$; the sum is
$\sum x(2x-x')$. It is positive for $x\ne0$, because $\sum xx'\le\sum x^2$.

## Rotations inside the classes

Let $a_I^{\dagger}\to\sum_Ja_J^{\dagger}V_{JI}$ and $a_A^{\dagger}\to\sum_Ba_B^{\dagger}U_{BA}$ with unitary $V,U$. The reference
changes by the phase $\det V$, the operator spaces of $\hat T_1$ and $\hat T_2$ and the bra spaces of the residuals are mapped on themselves, so

<a id="cc-eq-108"></a>
**Equation `CC-EQ-108`**

$$
t_I^A{}'=\sum_{JB}U^{\ast}_{BA}V_{JI}t_J^B\quad\Longrightarrow\quad
\Omega_I^A{}'=\sum_{JB}U^{\ast}_{BA}V_{JI}\Omega_J^B,\qquad E_{\mathrm{CCSD}}'=E_{\mathrm{CCSD}} ,
$$

with one factor per index for the doubles. The solution is mapped on the solution and the norm [`CC-EQ-022`](../../formulation/cc/cc.md#cc-eq-022) is invariant. A rotation between
occupied and virtual orbitals changes the reference, and one between frozen and active orbitals changes the space of $\hat T$; neither is covered.
The diagonal step [`CC-EQ-023`](../../formulation/cc/cc.md#cc-eq-023) is not covariant, so the iterations, unlike the solution, depend on the orbitals.

For the frozen core, separate in the normal ordering the contractions over frozen orbitals. They replace $h$ by $h^{\mathrm{fc}}$ and the
constant by $E_{\mathrm{fc}}$, [`CC-EQ-025`](../../formulation/cc/cc.md#cc-eq-025). The remaining operators with frozen indices need a frozen hole, which neither $\hat T$ nor the
projections supply. In the dressing $t_M^A=0$ for frozen $M$, hence $Y_{\nu M}=C_{\nu M}$.

This argument is made with spin orbitals. It uses that all spin orbitals are orthonormal, which between the two spins is given by the spin functions, and no relation between the spatial orbitals of the two spins. The cores of the two spins may
thus differ. In $\sum_M\langle PM\Vert QM\rangle$ with $P,Q$ of spin $\sigma$ the direct part runs over the frozen orbitals of both spins and the exchange part over those of spin $\sigma$, so that $h^{\mathrm{fc}}$ has one spatial
matrix per spin. Equal core projectors give equal folded operators; for different projectors the operators generally differ. A sub-block of a diagonal matrix is diagonal, so semicanonical orbitals of the full occupied space remain semicanonical in the active one.
The converse order is not equivalent: orbitals diagonal in the active space alone leave $f_{MI}\ne0$ in general, and removing this coupling is a rotation between frozen and active orbitals, which [`CC-EQ-108`](#cc-eq-108) does not cover.

<a id="rohf-derivation"></a>
## ROHF reference

Vary the determinant by a real rotation of a common spatial orbital $\psi_p\to\psi_p+\theta\psi_q$, $\psi_q\to\psi_q-\theta\psi_p$. For a spin in
which $p$ is occupied and $q$ empty the energy changes by $2\theta f^{\sigma}_{pq}$; if both are occupied or both empty it does not
change; if $q$ is occupied and $p$ empty the sign is reversed. For closed c, open o and virtual v,

<a id="cc-eq-109"></a>
**Equation `CC-EQ-109`**

$$
\frac{\partial E}{\partial\theta_{\mathrm{co}}}=2f^{\beta}_{\mathrm{co}},\qquad
\frac{\partial E}{\partial\theta_{\mathrm{ov}}}=2f^{\alpha}_{\mathrm{ov}},\qquad
\frac{\partial E}{\partial\theta_{\mathrm{cv}}}=2\bigl(f^{\alpha}_{\mathrm{cv}}+f^{\beta}_{\mathrm{cv}}\bigr).
$$

Here the matrix elements are real. For complex orbitals the right-hand sides are their real parts, and the rotations
$\psi_p\to\psi_p+\mathrm i\theta\psi_q$, $\psi_q\to\psi_q+\mathrm i\theta\psi_p$ give a second set of conditions. For one spin with $p$ occupied and $q$ empty

<a id="cc-eq-119"></a>
**Equation `CC-EQ-119`**

$$
\frac{\partial E}{\partial\theta}=2\operatorname{Re}\bigl(-\mathrm i f^{\sigma}_{qp}\bigr)=-2\operatorname{Im}f^{\sigma}_{pq},
$$

so that both sets together make the complex elements vanish. Setting these to zero is [`CC-EQ-026`](../../formulation/cc/cc.md#cc-eq-026). These are the three blocks tested by the [M3 commutator](../../formulation/scf/hartree-fock.md#roh-eq-002).
The occupied–virtual blocks of the physical Fock matrices are $f^{\alpha}$: cv and ov; $f^{\beta}$: cv and co. So
exactly $f^{\alpha}_{\mathrm{cv}}=-f^{\beta}_{\mathrm{cv}}$ survives. From
$f^{\alpha}-f^{\beta}=-\mathcal K[P_{\mathrm o}]$ it is $f^{\alpha}_{\mathrm{cv}}=-\tfrac12\mathcal K[P_{\mathrm o}]_{\mathrm{cv}}$, and is generally nonzero.
These conditions refer to the classes before the semicanonical rotation. That rotation mixes c with o for alpha and o with v for beta, so
the pattern must not be required of the rotated matrices. The rotation acts on the full occupied and the full virtual space, before freezing: a frozen alpha orbital may contain a part of o, a frozen beta orbital lies in c, and the two cores differ in general.

## Perturbative triples

### Connected triples to second order

Add $\hat T_3$ to $\hat T$ and use CC-AS-004. With $f$ diagonal inside the classes the triples projection is
$0=-\Delta t_{IJK}^{ABC}+\langle{}_{IJK}^{ABC}|[\hat V,\hat T_2]|0\rangle+\cdots$ with $\Delta$ the occupied minus the virtual energies.
$\hat T_1$ (if $f_{AI}\ne0$) and $\hat T_2$ start at first order. A connected term needs one annihilation line of the interaction per cluster operator, which
bounds the excitation level. The other candidates of second order are therefore absent:

- $[\hat V,\hat T_1]$ is of second order for ROHF, but one contracted line leaves $\hat V$ with level at most $+1$; with $\hat T_1$ it reaches at most doubles.
- $\hat F_{\mathrm{vo}}$ contains only excitation operators and commutes with $\hat T$.
- $\hat F_{\mathrm{ov}}$ has level $-1$; with one $\hat T_2$ it gives a single.

The remaining terms, $[[\hat F_{\mathrm{ov}},\hat T_2],\hat T_2]$, $[[\hat V,\hat T_1],\hat T_2]$, $[[\hat V,\hat T_2],\hat T_2]$ and $[\hat V,\hat T_3]$, are of third order or higher. Therefore

<a id="cc-eq-110"></a>
**Equation `CC-EQ-110`**

$$
\Delta_{IJK}^{ABC}t_{IJK}^{ABC}=\langle{}_{IJK}^{ABC}|[\hat V,\hat T_2]|0\rangle+O(\lambda^3)=W_{IJK}^{ABC}+O(\lambda^3).
$$

The two contractions with one line are a particle line, $\sum_Dt_{JK}^{AD}\langle BC\Vert DI\rangle$, and a hole line,
$-\sum_Lt_{IL}^{BC}\langle LA\Vert JK\rangle$. The external lines on the amplitude, two of one kind and one of the other, can be chosen in nine
ways: $P(I/JK)P(A/BC)$, as in [`CC-EQ-028`](../../formulation/cc/cc.md#cc-eq-028). With the indices ordered as here, the hole term has the opposite relative sign to the expansion printed in
[Watts, Gauss and Bartlett](../../references/bibliography.md#watts-1993) (19) and (25). If $f$ is not diagonal inside the classes its off-diagonal elements must be kept on the left, which
gives the linear equations [`CC-EQ-030`](../../formulation/cc/cc.md#cc-eq-030); their solution is covariant in the sense of [`CC-EQ-108`](#cc-eq-108). Dividing by $\Delta$ in such
orbitals is a different, orbital-dependent quantity. Watts, Gauss and Bartlett (28) and (29) apply the inverse Fock action to the sum of the connected and disconnected sources and contract with the connected one;
[`CC-EQ-030`](../../formulation/cc/cc.md#cc-eq-030) moves the inverse to the other side, which is allowed because the action is self-adjoint. For complex orbitals the real part is taken.

### The energy

The CCSD equations are stationary conditions of the functional $E+\sum_{\mu}\bar\Lambda_{\mu}\Omega_{\mu}$ with respect to the multipliers,
$\mu$ running over unique excitations. Stationarity with respect to the amplitudes determines $\bar\Lambda$. To leading order
$\partial\Omega_{\nu}/\partial t_{\mu}=-\Delta_{\mu}\delta_{\mu\nu}$, and by CC-AS-002 the derivative of the energy is the conjugate of the driving term:

<a id="cc-eq-120"></a>
**Equation `CC-EQ-120`**

$$
\frac{\partial E}{\partial t_{\mu}}+\sum_{\nu}\bar\Lambda_{\nu}\frac{\partial\Omega_{\nu}}{\partial t_{\mu}}=0
\quad\Longrightarrow\quad
\bar\Lambda_{\mu}=\lambda\frac{\langle0|\hat H_1|\mu\rangle}{\Delta_{\mu}}+O(\lambda^2)=t_{\mu}^{(1)\ast}+O(\lambda^2).
$$

For $f_{AI}=0$ the singles start at second order; there the term $\sum_{\nu}\bar\Lambda_{\nu}\langle\nu|[\hat V,\hat\tau_{\mu}]|0\rangle$ with doubles $\nu$ is the conjugate of the
source of $t_1^{(2)}$, and $\bar\Lambda_1=t_1^{(2)\ast}+O(\lambda^3)$.

Switching on $\hat T_3$ changes the singles and doubles residuals by
$\delta\Omega_1=\langle1|[\hat V,\hat T_3]|0\rangle$ and $\delta\Omega_2=\langle2|[\hat V+\hat F_{\mathrm{ov}},\hat T_3]|0\rangle$ to leading order, both
$O(\lambda^3)$, and to first order in this change the energy moves by $\sum\bar\Lambda\,\delta\Omega$. The quadratic response is $O(\lambda^6)$. Replacing the multipliers by the
converged CCSD amplitudes gives

<a id="cc-eq-111"></a>
**Equation `CC-EQ-111`**

$$
\begin{aligned}
E_{(\mathrm T)}&=\underbrace{\langle\hat T_2|\hat V|\hat T_3\rangle}_{\lambda\cdot\lambda\cdot\lambda^2=\lambda^4}
+\underbrace{\langle\hat T_2|\hat F_{\mathrm{ov}}|\hat T_3\rangle}_{\lambda\cdot\lambda\cdot\lambda^2=\lambda^4}
+\underbrace{\langle\hat T_1|\hat V|\hat T_3\rangle}_{t_1\cdot\lambda\cdot\lambda^2},\\
t_1&=O(\lambda)\ \text{if}\ f_{AI}\ne0,\qquad t_1=O(\lambda^2)\ \text{if}\ f_{AI}=0 .
\end{aligned}
$$

With the scaled off-diagonal element the first-order singles are $f_{AI}/(\epsilon_I-\epsilon_A)$. For an ROHF reference all three terms are thus of fourth order, and leaving
out the second or the third one leaves an error of order $\lambda^4$, no better than CCSD itself. With $f_{AI}=0$ the second term is absent and the
third is of fifth order. The first two terms use different operators, $\hat V$ and $\hat F_{\mathrm{ov}}$; writing the whole $\hat H_1$ in the first would count $f$ twice.

The neglected contributions are of fifth order: $\hat T_3$ of third order, the next order of the multipliers, and $[[\hat V,\hat T_1],\hat T_3]$ in the doubles.
Connected quadruples need two cluster operators of first order or $\hat T_3$, since $[\hat V,\hat T_2]$ reaches at most triples:

<a id="cc-eq-121"></a>
**Equation `CC-EQ-121`**

$$
\Delta\,t_4=\langle4|\tfrac12[[\hat V,\hat T_2],\hat T_2]+[\hat V,\hat T_3]|0\rangle+O(\lambda^4)=O(\lambda^3),\qquad
\delta E=\sum\bar\Lambda_2\langle2|[\hat V,\hat T_4]|0\rangle=O(\lambda\cdot\lambda\cdot\lambda^3)=O(\lambda^5).
$$

For example, the level-zero particle–hole part of $\hat V$ can contract a hole line with one double and a particle line with the other; two particle or two hole
contractions are also possible with the corresponding ladder parts. A singles projection of $\hat T_4$ would need an interaction of level $-3$ and is absent.
This is an argument by orders. It does not single out one method: other corrections with the same leading terms differ from fifth order on. It does not say that the truncated terms are small in a given molecule, and it is not a variational statement.
The measured orders are in the [plan](../../verification/cc.md#order-test).

Write the projections with integrals. $\langle\hat T_1|$ takes $\hat V$ with $\langle JK\Vert BC\rangle$, $\langle\hat T_2|$ takes
$f_{IA}$, and $W$ is by [`CC-EQ-110`](#cc-eq-110) the adjoint of the first term:

<a id="cc-eq-112"></a>
**Equation `CC-EQ-112`**

$$
\begin{aligned}
\langle\hat T_2|\hat V|\hat T_3\rangle&=\tfrac1{36}\sum W_{IJK}^{ABC\ast}t_{IJK}^{ABC},\qquad
\langle\hat T_1|\hat V|\hat T_3\rangle=\tfrac14\sum t_I^{A\ast}\langle JK\Vert BC\rangle t_{IJK}^{ABC},\\
\langle\hat T_2|\hat F_{\mathrm{ov}}|\hat T_3\rangle&=\tfrac14\sum f_{IA}t_{JK}^{BC\ast}t_{IJK}^{ABC}.
\end{aligned}
$$

Antisymmetrizing the last two over the nine choices, with $\tfrac14=\tfrac9{36}$, gives $U$ and [`CC-EQ-029`](../../formulation/cc/cc.md#cc-eq-029). $U$ contains
$f_{AI}=f_{IA}^{\ast}$ because the whole numerator is conjugated.

### Spin sums

In the spin-orbital sum the block $\sigma\sigma\bar\sigma$ occurs in $3\times3$ arrangements of the unlike hole and particle, so its weight is
$9/36=1/4$, [`CC-EQ-032`](../../formulation/cc/cc.md#cc-eq-032). To reduce the numerators, name each of the nine terms of
$P(I/JK)P(A/BC)$ by the hole $H$ that takes the place of $I$ and the particle $P$ that takes the place of $A$.
Here $I,J,K$ and $A,B,C$ in the choice sets label three positions each, even when two orbital values coincide. Equivalently evaluate only triples of distinct spin orbitals on each side and set
repeated-index components to zero by antisymmetry.

<a id="cc-eq-122"></a>
**Equation `CC-EQ-122`**

$$
\begin{aligned}
W_{IJK}^{ABC}&=\sum_{H\in\{I,J,K\}}\ \sum_{P\in\{A,B,C\}}\bigl(p_{HP}+h_{HP}\bigr),\qquad
U_{IJK}^{ABC}=\sum_{H\in\{I,J,K\}}\ \sum_{P\in\{A,B,C\}}u_{HP},\\
p_{IA}&=\sum_Dt_{JK}^{AD}\langle BC\Vert DI\rangle,\qquad
h_{IA}=-\sum_Lt_{IL}^{BC}\langle LA\Vert JK\rangle,\qquad
u_{IA}=t_I^A\langle BC\Vert JK\rangle+f_{AI}t_{JK}^{BC},
\end{aligned}
$$

where each other term follows by exchanging $I$ with $H$ and $A$ with $P$, with a minus sign for each exchange that is not the identity.
In the block $i,j,a,b$ of spin $\sigma$ and $k,c$ of spin $\bar\sigma$ (superscripts of $t$ omitted: $t_{ij}$, $t_{il}^{ab}$, $t_{jl}^{ab}$ are $\sigma\sigma$, all others
$\sigma\bar\sigma$; signs included):

| $H,P$ | Particle line $p_{HP}$, sum over $d$ | Hole line $h_{HP}$, sum over $l$ | Disconnected $u_{HP}$ |
| --- | --- | --- | --- |
| $i,a$ | $-t_{jk}^{ad}(bi\vert cd)$ | $+t_{il}^{bc}(aj\vert lk)$ | $+t_i^a(bj\vert ck)+f_{ai}t_{jk}^{bc}$ |
| $i,b$ | $+t_{jk}^{bd}(ai\vert cd)$ | $-t_{il}^{ac}(bj\vert lk)$ | $-t_i^b(aj\vert ck)-f_{bi}t_{jk}^{ac}$ |
| $i,c$ | $+t_{jk}^{dc}[(bd\vert ai)-(ad\vert bi)]$ | $-t_{il}^{ab}(lj\vert ck)$ | 0 |
| $j,a$ | $+t_{ik}^{ad}(bj\vert cd)$ | $-t_{jl}^{bc}(ai\vert lk)$ | $-t_j^a(bi\vert ck)-f_{aj}t_{ik}^{bc}$ |
| $j,b$ | $-t_{ik}^{bd}(aj\vert cd)$ | $+t_{jl}^{ac}(bi\vert lk)$ | $+t_j^b(ai\vert ck)+f_{bj}t_{ik}^{ac}$ |
| $j,c$ | $+t_{ik}^{dc}[(ad\vert bj)-(bd\vert aj)]$ | $+t_{jl}^{ab}(li\vert ck)$ | 0 |
| $k,a$ | $+t_{ij}^{ad}(bd\vert ck)$ | $+t_{lk}^{bc}[(li\vert aj)-(lj\vert ai)]$ | 0 |
| $k,b$ | $-t_{ij}^{bd}(ad\vert ck)$ | $-t_{lk}^{ac}[(li\vert bj)-(lj\vert bi)]$ | 0 |
| $k,c$ | 0 | 0 | $+t_k^c[(ai\vert bj)-(aj\vert bi)]+f_{ck}t_{ij}^{ab}$ |

The zeros are choices whose amplitude or integral violates spin conservation. For unlike spins only the direct or only the exchange part survives, according to the order of the spin labels; the two integrals in a bracket are the
direct and exchange parts for equal spins. Rows $ka,kb$; $ia,ib,ja,jb$; $ic,jc$ of the second column are the first three terms of [`CC-EQ-031`](../../formulation/cc/cc.md#cc-eq-031),
rows $ic,jc$; $ia,ib,ja,jb$; $ka,kb$ of the third column its last three, and the last column is $U$ with both of its $f$ contributions.

For the closed shell, let a permutation act on the virtual indices of $w_{ijk}^{abc}$, which is unchanged if holes and particles are permuted together:

<a id="cc-eq-113"></a>
**Equation `CC-EQ-113`**

$$
\begin{aligned}
W_{ijk}^{abc,\sigma\sigma\bar\sigma}&=w_{ijk}^{abc}-w_{ijk}^{bac},\\
W_{ijk}^{abc,\sigma\sigma\sigma}&=w_{ijk}^{abc}+w_{ijk}^{bca}+w_{ijk}^{cab}-w_{ijk}^{cba}-w_{ijk}^{acb}-w_{ijk}^{bac},
\end{aligned}
$$

and the same for $U$ and $z$. All three $f$ terms of $z$ are needed: in $z_{ijk}^{abc}-z_{ijk}^{bac}$ the terms with $f_{ai}$ and $f_{bj}$ and their exchanges are the four
terms of $P(ij)P(ab)$, and the term with $f_{ck}$ gives $f_{ck}(t_{ij}^{ab}-t_{ij}^{ba})=f_{ck}t_{ij}^{ab,\sigma\sigma}$. The two relations follow by inserting $t^{\sigma\sigma}=t-t'$ in [`CC-EQ-031`](../../formulation/cc/cc.md#cc-eq-031) and [`CC-EQ-028`](../../formulation/cc/cc.md#cc-eq-028). Let $\mathsf A$ be the
signed sum over the six permutations, $\mathsf s$ the exchange of $a$ and $b$, and
$(x,y)=\sum xy/\Delta$. $\Delta$ is symmetric, $\mathsf A^2=6\mathsf A$ and $(1-\mathsf s)^2=2(1-\mathsf s)$, and each block occurs for two spins:

<a id="cc-eq-114"></a>
**Equation `CC-EQ-114`**

$$
E_{(\mathrm T)}=\tfrac2{36}\bigl(\mathsf A(w+z),\mathsf Aw\bigr)+\tfrac24\bigl((1-\mathsf s)(w+z),(1-\mathsf s)w\bigr)
=\bigl(w+z,[\tfrac13\mathsf A+1-\mathsf s]w\bigr).
$$

The factors 2 count the two spins $\sigma$; $\tfrac2{36}\cdot6=\tfrac13$ and $\tfrac24\cdot2=1$. By relabelling holes and particles together, $\mathsf s$ may be replaced by the mean of the three transpositions. The bracket becomes
$\tfrac13(4+\mathsf c+\mathsf c^2-2\sum\mathsf s)$ with $\mathsf c$ the cyclic permutation, which is $r$ in [`CC-EQ-034`](../../formulation/cc/cc.md#cc-eq-034). The summand does not change if
$i,j,k$ are permuted, after summing over $a,b,c$, hence the weights 6 and 3. For $i=j=k$ all six permutations of $w$ are equal and
$4+1+1-6=0$.

For canonical RHF the same result follows from [Rendell, Lee and Komornicki](../../references/bibliography.md#rendell-1991) (3)–(7): move the reversal of the virtual labels from their $V$ to $W$ under the sum and average over simultaneous cyclic
relabellings of holes and particles. The three negative coefficients then all equal $-2$. Their (13)–(18) order the virtual triple as well; here it is unrestricted.

<a id="energy-error"></a>
## Error of the energy

The energy is not stationary in the amplitudes. Expand about the solution $t_{\star}$, with $\mathsf J$ of [`CC-EQ-024`](../../formulation/cc/cc.md#cc-eq-024):

<a id="cc-eq-115"></a>
**Equation `CC-EQ-115`**

$$
E(t)-E(t_{\star})=\sum_{\mu\nu}\frac{\partial E}{\partial t_{\mu}}(\mathsf J^{-1})_{\mu\nu}\Omega_{\nu}(t)+O(\lVert\Omega\rVert^2).
$$

The error is of **first** order in the residual, unlike that of a CI root. The factor is minus the multiplier vector and is not computed in M9, so
a small residual is a convergence criterion and not an error bound.

<a id="ladder-derivation"></a>
## Ladder and dressing in the AO basis

Insert $\chi''_c=\chi_c$ and $\chi'_p=\sum_{\mu}X_{\mu p}\phi_{\mu}$ into $(pc|qd)^{\sim}$ and move the sum over $c,d$ inside: [`CC-EQ-035`](../../formulation/cc/cc.md#cc-eq-035).
All dependence on $p$ and $q$ is in the last step, so one contraction with the AO integrals serves four projections:
$(a,b)$ is the ladder of the doubles, $(a,k)$ and $(k,b)$ the term $\sum(ac|kd)^{\sim}t_{ik}^{cd}$ of the singles after setting the hole of the
second index equal to $k$ and summing, and $(k,l)$ the amplitude part of $\mathcal W_{klij}$. The last is undressed because $X$ and $C$ agree for occupied columns.

Let $Q_{ij}(p,q)=\sum_{cd}(pc|qd)^{\sim}t_{ij}^{cd}$ be the projected result for one pair. For the closed shell, exchange of the two particles and
$t_{ij}^{cd}=t_{ji}^{dc}$ give $Q_{ji}(p,q)=Q_{ij}(q,p)$, so pairs $i\ge j$ suffice. The singles need $u=2t-t'$, and the exchanged amplitude is a transposed projection, not a second contraction:

<a id="cc-eq-123"></a>
**Equation `CC-EQ-123`**

$$
\sum_{kcd}(ac|kd)^{\sim}u_{ik}^{cd}=\sum_k\bigl[2Q_{ik}(a,k)-Q_{ik}(k,a)\bigr],\qquad
Q_{ik}(p,q)=Q_{ki}(q,p)\ \text{for}\ i<k .
$$

The second term is $\sum_{cd}(ac|kd)^{\sim}t_{ik}^{dc}=\sum_{cd}(kd|ac)^{\sim}t_{ik}^{dc}$. For equal spins pairs $i<j$ suffice, with
$Q^{\sigma\sigma}_{ji}(p,q)=-Q^{\sigma\sigma}_{ij}(p,q)$ and $Q^{\sigma\sigma}_{ij}(q,p)=-Q^{\sigma\sigma}_{ij}(p,q)$. For unlike spins all pairs are needed; the alpha singles take
$\sum_kQ^{\alpha\beta}_{ik}(a,k)$ and the beta singles $\sum_kQ^{\alpha\beta}_{ki}(k,a)$.

Only $T_2$ is transformed here; the terms with $\tau$ instead of $t$ that appear in undressed formulations are contained in $X$ and in the
dressed blocks with two occupied annihilation indices.

<a id="transformations-and-checks"></a>
## Transformations and checks

| ID | Transformation | Exact check |
| --- | --- | --- |
| `CC-TR-001` | [`CC-EQ-101`](#cc-eq-101), [`CC-EQ-102`](#cc-eq-102) → [`CC-EQ-004`](../../formulation/cc/cc.md#cc-eq-004)–[`CC-EQ-006`](../../formulation/cc/cc.md#cc-eq-006) | Operator strings with exact complex rational coefficients; dressed Fock matrix from the nonsymmetric density against the definition |
| `CC-TR-002` | [`CC-EQ-103`](#cc-eq-103)–[`CC-EQ-105`](#cc-eq-105) → [`CC-EQ-007`](../../formulation/cc/cc.md#cc-eq-007)–[`CC-EQ-011`](../../formulation/cc/cc.md#cc-eq-011) | Every component of $e^{-\hat T}\hat He^{\hat T}\lvert0\rangle$ on determinants for arbitrary amplitudes and nondiagonal $f$; the four classes of [`CC-EQ-118`](#cc-eq-118) |
| `CC-TR-003` | [`CC-EQ-106`](#cc-eq-106), [`CC-EQ-116`](#cc-eq-116), [`CC-EQ-117`](#cc-eq-117) → [`CC-EQ-012`](../../formulation/cc/cc.md#cc-eq-012)–[`CC-EQ-017`](../../formulation/cc/cc.md#cc-eq-017) | All spin blocks against the spin-orbital equations, unequal dimensions of all four spaces, one empty spin; each of the six rows of the ring table separately |
| `CC-TR-004` | [`CC-EQ-107`](#cc-eq-107) → [`CC-EQ-018`](../../formulation/cc/cc.md#cc-eq-018)–[`CC-EQ-022`](../../formulation/cc/cc.md#cc-eq-022) | Closed shell against spin blocks; the three relations for arbitrary dressed blocks |
| `CC-TR-005` | [`CC-EQ-108`](#cc-eq-108) → [`CC-EQ-025`](../../formulation/cc/cc.md#cc-eq-025), [`CC-EQ-027`](../../formulation/cc/cc.md#cc-eq-027) | Exact unitary rotations; folded operator with equal and with different cores of the two spins, against the equations with all orbitals |
| `CC-TR-006` | [`CC-EQ-109`](#cc-eq-109), [`CC-EQ-119`](#cc-eq-119) → [`CC-EQ-026`](../../formulation/cc/cc.md#cc-eq-026) | Derivative of the energy polynomial for exact real and imaginary rotations |
| `CC-TR-007` | [`CC-EQ-110`](#cc-eq-110), [`CC-EQ-112`](#cc-eq-112), [`CC-EQ-122`](#cc-eq-122) → [`CC-EQ-028`](../../formulation/cc/cc.md#cc-eq-028)–[`CC-EQ-032`](../../formulation/cc/cc.md#cc-eq-032) | Projections of $[\hat V,\hat T_2]$ and of $\hat T_3$ on determinants, $f_{IA}\ne0$; nondiagonal $f$; all 27 entries of the table of choices |
| `CC-TR-008` | [`CC-EQ-111`](#cc-eq-111), [`CC-EQ-120`](#cc-eq-120), [`CC-EQ-121`](#cc-eq-121) → [`CC-EQ-029`](../../formulation/cc/cc.md#cc-eq-029) | High-precision numerical slopes, labelled numerical; the ranks reached by $[\hat V,\hat T_1]$, $[\hat V,\hat T_2]$ and the double commutator on determinants |
| `CC-TR-009` | [`CC-EQ-113`](#cc-eq-113), [`CC-EQ-114`](#cc-eq-114) → [`CC-EQ-033`](../../formulation/cc/cc.md#cc-eq-033), [`CC-EQ-034`](../../formulation/cc/cc.md#cc-eq-034) | Closed shell against spin blocks with $f_{IA}\ne0$; ordered sum |
| `CC-TR-010` | [`CC-EQ-035`](../../formulation/cc/cc.md#cc-eq-035), [`CC-EQ-123`](#cc-eq-123) | All four projections against direct sums over dressed integrals; reconstruction from a triangle of pairs, closed shell and equal spins |

The program is [`tools/symbolic/verify_cc.py`](../../../tools/symbolic/verify_cc.py), implemented in part A of the
[design](../../design/cc.md#implementation-parts), reviewed and judged; results are in the [record](../../verification/cc.md#record-part-a-verifier). Sums over a few orbitals with random exact numbers are finite evidence, not a proof for every size;
the derivation above is the general argument. The scratch checks already made are in the [notes](../../notes/cc/m9-cc-notes.md#scratch-checks).
