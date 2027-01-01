# Contributions of the triples correction to derivatives

M11, part A. Proposed, [reviewed and judged](../../verification/cc-gradients.md#review-a) on 2026-12-30 by AI agents; accepted by the owner on 2026-12-30. This document defines what the correction $E_{(\mathrm T)}$ of [`CC-EQ-029`](cc.md#cc-eq-029) adds to the derivative of the CCSD energy: a source $s$ of the multiplier equations, a full one-particle density $D^{(\mathrm T)}$ and a two-particle density $\Gamma^{(\mathrm T)}$ or the weights that belong to it.
How they are combined with the quantities of [CCSD](ccsd-multipliers.md) is fixed in the [conventions](cc-gradient-conventions.md). See the [derivation](../../derivations/cc/triples-gradient.md), the [notation](../notation.md#m11-notation) and the [notes](../../notes/cc/m11-cc-gradients-notes.md#triples-comparison). Energies are in hartree.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`CCG-EQ-041`](#ccg-eq-041) | Action of the Fock matrix on triples and the energy | [`CCG-EQ-041`](#ccg-eq-041) |
| [`CCG-EQ-042`](#ccg-eq-042) | Multiplier of the triples equation | [`CCG-EQ-042`](#ccg-eq-042) |
| [`CCG-EQ-043`](#ccg-eq-043) | Source of the multiplier equations, spin orbitals | [`CCG-EQ-043`](#ccg-eq-043) |
| [`CCG-EQ-044`](#ccg-eq-044) | One-particle density, spin orbitals | [`CCG-EQ-044`](#ccg-eq-044) |
| [`CCG-EQ-045`](#ccg-eq-045) | Two-particle density, spin orbitals | [`CCG-EQ-045`](#ccg-eq-045) |
| [`CCG-EQ-046`](#ccg-eq-046) | Traces and energies | [`CCG-EQ-046`](#ccg-eq-046) |
| [`CCG-EQ-047`](#ccg-eq-047) | Relation from rotations inside the spaces | [`CCG-EQ-047`](#ccg-eq-047) |
| [`CCG-EQ-048`](#ccg-eq-048) | Sources contracted with amplitudes | [`CCG-EQ-048`](#ccg-eq-048) |
| [`CCG-EQ-049`](#ccg-eq-049) | Relations between spin blocks of triples | [`CCG-EQ-049`](#ccg-eq-049) |
| [`CCG-EQ-050`](#ccg-eq-050) | Source in spin blocks | [`CCG-EQ-050`](#ccg-eq-050) |
| [`CCG-EQ-051`](#ccg-eq-051) | One-particle density in spin blocks | [`CCG-EQ-051`](#ccg-eq-051) |
| [`CCG-EQ-052`](#ccg-eq-052) | Weights of ordinary repulsion integrals | [`CCG-EQ-052`](#ccg-eq-052) |
| [`CCG-EQ-053`](#ccg-eq-053) | $\Theta$ of the triples | [`CCG-EQ-053`](#ccg-eq-053) |
| [`CCG-EQ-054`](#ccg-eq-054) | Closed shell: permutation operator | [`CCG-EQ-054`](#ccg-eq-054) |
| [`CCG-EQ-055`](#ccg-eq-055) | Closed shell: source summed over the spins | [`CCG-EQ-055`](#ccg-eq-055) |
| [`CCG-EQ-056`](#ccg-eq-056) | Closed shell: densities and weights | [`CCG-EQ-056`](#ccg-eq-056) |
| [`CCG-EQ-057`](#ccg-eq-057) | Closed shell: relation to spin blocks | [`CCG-EQ-057`](#ccg-eq-057) |
| [`CCG-EQ-058`](#ccg-eq-058) | Closed shell: source of the multiplier equations | [`CCG-EQ-058`](#ccg-eq-058) |

## Setting

The amplitudes, $f$ and the integrals are those of [M9](cc.md#triples), real. All sums over occupied orbitals are over active ones. For arrays of triples $(x,y)_3=\tfrac1{36}\sum_{IJKABC}x_{IJK}^{ABC}y_{IJK}^{ABC}$. In this document $t_{IJK}^{ABC}$ is the **connected** array, the solution of [`CC-EQ-030`](cc.md#cc-eq-030); $q$ and $y$ have six orbital indices and are neither the density $\bar d$ nor the right-hand side $\mathbf y$ of the response; $z_{ijk}^{abc}$ is the numerator of [`CC-EQ-033`](cc.md#cc-eq-033) and never the response $z_{ai}$.
The assumption is [CCG-AS-004](../../derivations/cc/triples-gradient.md#assumptions): every $\Delta$ is different from zero. Nothing is assumed about equal or nearly equal levels **inside** the occupied or inside the virtual space.

<a id="spin-orbital"></a>
## Spin orbitals

<a id="ccg-eq-041"></a>
**Equation `CCG-EQ-041`**

$$
\begin{aligned}
(\mathsf F_3x)_{IJK}^{ABC}&=\sum_L\bigl(f_{LI}x_{LJK}^{ABC}+f_{LJ}x_{ILK}^{ABC}+f_{LK}x_{IJL}^{ABC}\bigr)-\sum_D\bigl(f_{AD}x_{IJK}^{DBC}+f_{BD}x_{IJK}^{ADC}+f_{CD}x_{IJK}^{ABD}\bigr),\\
\mathsf F_3t_3&=W,\qquad E_{(\mathrm T)}=(W+U,t_3)_3 ,
\end{aligned}
$$

with $t_3$ the array $t_{IJK}^{ABC}$. This is [`CC-EQ-030`](cc.md#cc-eq-030), valid in any orbitals of the spaces. The linear equation $\mathsf F_3t_3=W$ has a multiplier $q$. Since $\mathsf F_3$ is symmetric,

<a id="ccg-eq-042"></a>
**Equation `CCG-EQ-042`**

$$
q=\mathsf F_3^{-1}(W+U),\qquad y\equiv t_3+q .
$$

In semicanonical orbitals $\mathsf F_3$ is multiplication with $\Delta=\epsilon_I+\epsilon_J+\epsilon_K-\epsilon_A-\epsilon_B-\epsilon_C$, so $t_3=W/\Delta$ and $q=(W+U)/\Delta$: the multiplier needs a division and **no new solution** of an equation. All quantities below follow from the explicit derivative at fixed $t_3$ and $q$.

<a id="ccg-eq-043"></a>
**Equation `CCG-EQ-043`**

$$
\begin{aligned}
s_I^A&=\tfrac14\sum_{JKBC}t_{IJK}^{ABC}\langle BC\Vert JK\rangle,\\
s_{IJ}^{AB}&=\tfrac12P(AB)\sum_{KCD}y_{IJK}^{ACD}\langle CD\Vert BK\rangle-\tfrac12P(IJ)\sum_{KLC}y_{IKL}^{ABC}\langle JC\Vert KL\rangle+\sum_{KC}f_{KC}t_{IJK}^{ABC}.
\end{aligned}
$$

$s$ is **added** to $\eta$ of [`CCG-EQ-009`](ccsd-multipliers.md#ccg-eq-009) and [`CCG-EQ-010`](ccsd-multipliers.md#ccg-eq-010), with the factor one for singles and doubles.

<a id="ccg-eq-044"></a>
**Equation `CCG-EQ-044`**

$$
\begin{aligned}
D^{(\mathrm T)}_{IJ}&=-\tfrac1{24}\sum_{KLABC}\bigl(q_{IKL}^{ABC}t_{JKL}^{ABC}+q_{JKL}^{ABC}t_{IKL}^{ABC}\bigr),\\
D^{(\mathrm T)}_{AB}&=\tfrac1{24}\sum_{IJKCD}\bigl(q_{IJK}^{ACD}t_{IJK}^{BCD}+q_{IJK}^{BCD}t_{IJK}^{ACD}\bigr),\\
D^{(\mathrm T)}_{IA}&=D^{(\mathrm T)}_{AI}=\tfrac18\sum_{JKBC}t_{IJK}^{ABC}t_{JK}^{BC}.
\end{aligned}
$$

Every element with a frozen index is zero. The off-diagonal elements $I\ne J$ and $A\ne B$ are part of the definition also in semicanonical orbitals, where they do not contribute to the energy. No difference of two active occupied or of two virtual levels is a divisor. The block $D^{(\mathrm T)}_{IA}$ need not vanish for RHF and UHF, although $f_{IA}=0$ there: the term with $f_{AI}$ in $U$ is part of the energy for every reference, as in [M9](cc.md#triples).

<a id="ccg-eq-045"></a>
**Equation `CCG-EQ-045`**

$$
\Gamma^{(\mathrm T)}_{ABCI}=\tfrac14\sum_{JKD}y_{IJK}^{ABD}t_{JK}^{DC},\qquad
\Gamma^{(\mathrm T)}_{IJKA}=\tfrac14\sum_{LBC}y_{IJL}^{ABC}t_{KL}^{BC},\qquad
\Gamma^{(\mathrm T)}_{IJAB}=\tfrac12\sum_{KC}t_K^Ct_{IJK}^{ABC},
$$

and the images under the exchange inside a pair, with a sign, and of the two pairs. $\Gamma_{PQRS}$ stands for $\Gamma^{PQ}_{RS}$. The blocks $IJKL$, $IAJB$ and $ABCD$ are zero, and so is every element with a frozen index.

<a id="triples-identities"></a>
## Identities

Let $E_{\mathrm c}=(W,t_3)_3$ and let $E_{\mathrm s}$, $E_{f}$ be the parts of $(U,t_3)_3$ with $t_I^A$ and with $f_{AI}$.

<a id="ccg-eq-046"></a>
**Equation `CCG-EQ-046`**

$$
\begin{aligned}
&\sum_ID^{(\mathrm T)}_{II}+\sum_AD^{(\mathrm T)}_{AA}=0\ \text{for each spin},\qquad\sum_{IA}s_I^At_I^A=E_{\mathrm s},\\
&\sum_{IJ}D^{(\mathrm T)}_{IJ}f_{IJ}+\sum_{AB}D^{(\mathrm T)}_{AB}f_{AB}=-E_{(\mathrm T)},\qquad2\sum_{IA}D^{(\mathrm T)}_{IA}f_{IA}=E_{f},\\
&\tfrac14\sum_{IJAB}s_{IJ}^{AB}t_{IJ}^{AB}=2E_{\mathrm c}+E_{\mathrm s}+2E_{f},\qquad\tfrac14\sum_{PQRS}\Gamma^{(\mathrm T)}_{PQRS}\langle PQ\Vert RS\rangle=2E_{\mathrm c}+2E_{\mathrm s}+E_{f}.
\end{aligned}
$$

For $P,Q$ both active occupied or both virtual, for **any** amplitudes, and with $\Theta^{(\mathrm T)}$ from $\Gamma^{(\mathrm T)}$ by [`CCG-EQ-004`](cc-gradient-conventions.md#ccg-eq-004),

<a id="ccg-eq-047"></a>
**Equation `CCG-EQ-047`**

$$
\Theta^{(\mathrm T)}_{PQ}-\Theta^{(\mathrm T)}_{QP}+2\sum_R\bigl(f_{PR}D^{(\mathrm T)}_{RQ}-D^{(\mathrm T)}_{PR}f_{RQ}\bigr)+\mathfrak B_{PQ}-\mathfrak B_{QP}=0,
$$

<a id="ccg-eq-048"></a>
**Equation `CCG-EQ-048`**

$$
\mathfrak B_{RI}=\sum_At_R^As_I^A+\tfrac12\sum_{JAB}t_{RJ}^{AB}s_{IJ}^{AB},\qquad
\mathfrak B_{RA}=\sum_It_I^Rs_I^A+\tfrac12\sum_{IJB}t_{IJ}^{RB}s_{IJ}^{AB}.
$$

For the total Lagrangian with stationary $t$ and $\lambda$ the terms $\mathfrak B$ cancel, and the relation [`MPG-EQ-005`](../mp2/mp2-densities.md#mpg-eq-005) holds for the **total** $\Theta$ and $D^{(0)}$. It does not hold for the part of the triples alone.

<a id="spin-blocks"></a>
## Spin blocks

$x_{ijk}^{abc,\sigma\tau\upsilon}$ is the spin-orbital element with the spins $\sigma,\tau,\upsilon$ of the pairs $(i,a)$, $(j,b)$, $(k,c)$. Only the blocks $\sigma\sigma\sigma$ and $\sigma\sigma\bar\sigma$ of [`CC-EQ-031`](cc.md#cc-eq-031) are computed. For $x=t_3,q,y$

<a id="ccg-eq-049"></a>
**Equation `CCG-EQ-049`**

$$
x_{ijk}^{abc,\sigma\bar\sigma\sigma}=x_{ikj}^{acb,\sigma\sigma\bar\sigma},\qquad x_{ijk}^{abc,\bar\sigma\sigma\sigma}=x_{jki}^{bca,\sigma\sigma\bar\sigma}.
$$

$w_{\sigma\tau}$ is $\tfrac12$ for equal and one for opposite spins, and $w_{\sigma\tau\upsilon}$ is $\tfrac1{12}$ for three equal spins and $\tfrac14$ otherwise. The source, normalized as in [`CCG-EQ-001`](cc-gradient-conventions.md#ccg-eq-001), is for equal and for opposite spins

<a id="ccg-eq-050"></a>
**Equation `CCG-EQ-050`**

$$
\begin{aligned}
s_i^{a,\sigma}={}&\tfrac12\sum_{\tau\upsilon}\sum_{jkbc}t_{ijk}^{abc,\sigma\tau\upsilon}(jb|kc)^{\tau\upsilon},\\
s_{ij}^{ab,\sigma\tau}={}&\sum_{\upsilon}\Bigl[\sum_{kcd}y_{ijk}^{acd,\sigma\tau\upsilon}(bc|kd)^{\tau\upsilon}+\sum_{kcd}y_{ijk}^{cbd,\sigma\tau\upsilon}(ac|kd)^{\sigma\upsilon}\\
&-\sum_{klc}y_{ikl}^{abc,\sigma\tau\upsilon}(jk|lc)^{\tau\upsilon}-\sum_{klc}y_{kjl}^{abc,\sigma\tau\upsilon}(ik|lc)^{\sigma\upsilon}+\sum_{kc}f^{\upsilon}_{kc}t_{ijk}^{abc,\sigma\tau\upsilon}\Bigr].
\end{aligned}
$$

<a id="ccg-eq-051"></a>
**Equation `CCG-EQ-051`**

$$
\begin{aligned}
D^{(\mathrm T)\sigma}_{ij}&=-\tfrac12\sum_{\tau\upsilon}w_{\sigma\tau\upsilon}\sum_{klabc}\bigl(q_{ikl}^{abc,\sigma\tau\upsilon}t_{jkl}^{abc,\sigma\tau\upsilon}+q_{jkl}^{abc,\sigma\tau\upsilon}t_{ikl}^{abc,\sigma\tau\upsilon}\bigr),\\
D^{(\mathrm T)\sigma}_{ab}&=\tfrac12\sum_{\tau\upsilon}w_{\sigma\tau\upsilon}\sum_{ijkcd}\bigl(q_{ijk}^{acd,\sigma\tau\upsilon}t_{ijk}^{bcd,\sigma\tau\upsilon}+q_{ijk}^{bcd,\sigma\tau\upsilon}t_{ijk}^{acd,\sigma\tau\upsilon}\bigr),\\
D^{(\mathrm T)\sigma}_{ia}&=D^{(\mathrm T)\sigma}_{ai}=\tfrac14\sum_{\tau\upsilon}w_{\tau\upsilon}\sum_{jkbc}t_{ijk}^{abc,\sigma\tau\upsilon}t_{jk}^{bc,\tau\upsilon}.
\end{aligned}
$$

The two-particle part is written with weights of ordinary repulsion integrals:

<a id="ccg-eq-052"></a>
**Equation `CCG-EQ-052`**

$$
\begin{aligned}
\mathrm dE_{(\mathrm T)}\big|_{(pq|rs)}&=\sum_{\sigma\tau}\Bigl[\sum_{bdci}\mathcal G^{\sigma\tau}_{bd,ci}\,\mathrm d(bd|ci)^{\sigma\tau}+\sum_{ljka}\mathcal H^{\sigma\tau}_{lj,ka}\,\mathrm d(lj|ka)^{\sigma\tau}+\sum_{jbkc}\mathcal K^{\sigma\tau}_{jb,kc}\,\mathrm d(jb|kc)^{\sigma\tau}\Bigr],\\
\mathcal G^{\sigma\tau}_{bd,ci}&=\sum_{\upsilon}w_{\sigma\upsilon}\sum_{jka}y_{jki}^{bac,\sigma\upsilon\tau}t_{jk}^{da,\sigma\upsilon},\\
\mathcal H^{\sigma\tau}_{lj,ka}&=-\sum_{\upsilon}w_{\sigma\upsilon}\sum_{ibc}y_{jik}^{bca,\sigma\upsilon\tau}t_{li}^{bc,\sigma\upsilon},\\
\mathcal K^{\sigma\tau}_{jb,kc}&=\tfrac12\sum_{\upsilon}\sum_{ia}t_i^{a,\upsilon}t_{ijk}^{abc,\upsilon\sigma\tau}.
\end{aligned}
$$

They are $\mathcal G^{\sigma\tau}_{bd,ci}=2\Gamma^{(\mathrm T)}_{b\sigma\,c\tau\,d\sigma\,i\tau}$, $\mathcal H^{\sigma\tau}_{lj,ka}=2\Gamma^{(\mathrm T)}_{l\sigma\,a\tau\,j\sigma\,k\tau}$ and $\mathcal K^{\sigma\tau}_{jb,kc}=\Gamma^{(\mathrm T)}_{j\sigma\,k\tau\,b\sigma\,c\tau}$. For the gradient only the parts symmetric in $b,d$ and in $l,j$ count. With a free index $r$, an AO or any orbital,

<a id="ccg-eq-053"></a>
**Equation `CCG-EQ-053`**

$$
\begin{aligned}
\Theta^{(\mathrm T)\sigma}_{rb}=\sum_{\tau}\Bigl[&\sum_{dci}(\mathcal G^{\sigma\tau}_{bd,ci}+\mathcal G^{\sigma\tau}_{db,ci})(rd|ci)^{\sigma\tau}+\sum_{dei}\mathcal G^{\tau\sigma}_{de,bi}(de|ri)^{\tau\sigma}\\
&+\sum_{ljk}\mathcal H^{\tau\sigma}_{lj,kb}(lj|kr)^{\tau\sigma}+2\sum_{jkc}\mathcal K^{\sigma\tau}_{jb,kc}(jr|kc)^{\sigma\tau}\Bigr],\\
\Theta^{(\mathrm T)\sigma}_{ri}=\sum_{\tau}\Bigl[&\sum_{bdc}\mathcal G^{\tau\sigma}_{bd,ci}(bd|cr)^{\tau\sigma}+\sum_{jka}(\mathcal H^{\sigma\tau}_{ij,ka}+\mathcal H^{\sigma\tau}_{ji,ka})(rj|ka)^{\sigma\tau}\\
&+\sum_{lja}\mathcal H^{\tau\sigma}_{lj,ia}(lj|ra)^{\tau\sigma}+2\sum_{bkc}\mathcal K^{\sigma\tau}_{ib,kc}(rb|kc)^{\sigma\tau}\Bigr].
\end{aligned}
$$

ROHF uses the same equations in the semicanonical orbitals of each spin with $f^{\sigma}_{ia}\ne0$. A spin block without a possible triple is absent.

<a id="closed-shell"></a>
## Closed shell

With $w$ and $z$ of [`CC-EQ-033`](cc.md#cc-eq-033) let $t_{ijk}^{abc}=w_{ijk}^{abc}/\Delta$, $q=(w+z)/\Delta$ and $y=t_3+q$. For any array

<a id="ccg-eq-054"></a>
**Equation `CCG-EQ-054`**

$$
r[x]_{ijk}^{abc}=4x_{ijk}^{abc}+x_{ijk}^{bca}+x_{ijk}^{cab}-2\bigl(x_{ijk}^{cba}+x_{ijk}^{acb}+x_{ijk}^{bac}\bigr),\qquad
E_{(\mathrm T)}=\tfrac13\sum_{ijkabc}r[t]_{ijk}^{abc}(w+z)_{ijk}^{abc}.
$$

The following source is **summed over the spins**, $\mathrm dE_{(\mathrm T)}=\sum\bar s_i^a\mathrm dt_i^a+\sum\bar s_{ij}^{ab}\mathrm dt_{ij}^{ab}$ over all ordered indices with $\bar s_{ij}^{ab}=\bar s_{ji}^{ba}$:

<a id="ccg-eq-055"></a>
**Equation `CCG-EQ-055`**

$$
\begin{aligned}
\bar s_i^a&=\sum_{jkbc}r[t]_{ijk}^{abc}(jb|kc),\qquad\bar s_{ij}^{ab}=\tfrac12\bigl(a_{ij}^{ab}+a_{ji}^{ba}\bigr),\\
a_{ij}^{ab}&=\sum_{kc}f_{kc}\,r[t]_{ijk}^{abc}+2\sum_{kcd}r[y]_{ijk}^{acd}(bc|kd)-2\sum_{klc}r[y]_{ikl}^{abc}(jk|lc).
\end{aligned}
$$

The densities and weights are sums over the spins as well, and the derivative with respect to the integrals has the form of [`CCG-EQ-052`](#ccg-eq-052) without spins:

<a id="ccg-eq-056"></a>
**Equation `CCG-EQ-056`**

$$
\begin{aligned}
D^{(\mathrm T)}_{ij}&=-\tfrac12\sum_{klabc}\bigl(q_{ikl}^{abc}r[t]_{jkl}^{abc}+q_{jkl}^{abc}r[t]_{ikl}^{abc}\bigr),\\
D^{(\mathrm T)}_{ab}&=\tfrac12\sum_{ijkcd}\bigl(q_{ijk}^{acd}r[t]_{ijk}^{bcd}+q_{ijk}^{bcd}r[t]_{ijk}^{acd}\bigr),\\
D^{(\mathrm T)}_{ia}&=D^{(\mathrm T)}_{ai}=\tfrac12\sum_{jkbc}r[t]_{ijk}^{abc}t_{jk}^{bc},\\
\mathcal G_{bd,ck}&=2\sum_{ija}r[y]_{ijk}^{abc}t_{ij}^{ad},\\
\mathcal H_{lj,kc}&=-2\sum_{iab}r[y]_{ijk}^{abc}t_{il}^{ab},\\
\mathcal K_{jb,kc}&=\sum_{ia}t_i^ar[t]_{ijk}^{abc}.
\end{aligned}
$$

$\Theta^{(\mathrm T)}$ is [`CCG-EQ-053`](#ccg-eq-053) without spins and gives the spin sum. The relation to the spin blocks is

<a id="ccg-eq-057"></a>
**Equation `CCG-EQ-057`**

$$
\bar s_i^a=2s_i^{a,\alpha},\qquad\bar s_{ij}^{ab}=2s_{ij}^{ab,\alpha\beta}-s_{ij}^{ba,\alpha\beta},\qquad s_{ij}^{ab,\sigma\sigma}=s_{ij}^{ab,\alpha\beta}-s_{ij}^{ba,\alpha\beta},\qquad D^{(\mathrm T)}=2D^{(\mathrm T)\alpha}.
$$

The closed-shell multiplier equations [`CCG-EQ-031`](ccsd-multipliers.md#ccg-eq-031) and [`CCG-EQ-030`](ccsd-multipliers.md#ccg-eq-030) are those of one spin and of the block $\alpha\beta$. To their $\eta$ is **added**

<a id="ccg-eq-058"></a>
**Equation `CCG-EQ-058`**

$$
s_i^a=\tfrac12\bar s_i^a,\qquad s_{ij}^{ab}=\tfrac13\bigl(2\bar s_{ij}^{ab}+\bar s_{ij}^{ba}\bigr).
$$

Adding $\bar s$ itself is wrong.

<a id="triples-scope"></a>
## Differentiability

The derivative exists if the determinant, the frozen space and the CCSD solution depend differentiably on the perturbation and no $\Delta$ vanishes. Semicanonical orbitals need not be differentiable: at a crossing of two levels inside a space a turn of the orbitals can jump, but $E_{(\mathrm T)}$ in the form [`CCG-EQ-041`](#ccg-eq-041) does not contain the choice of orbitals. They are used at the point of evaluation only, to replace $\mathsf F_3^{-1}$ by a division. A small $\Delta$ between occupied and virtual levels is another matter: the densities contain $1/\Delta^2$, the energy $1/\Delta$.
