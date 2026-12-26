# Product basis of mapped gausslets and its Hamiltonian

G2 specification, 2026-12-26 (reviewed and accepted by the owner on 2026-12-26). It continues the
[specification of G1](mapped-integrals.md). See
[notation](../notation.md#product-gausslet-notation),
[notes and sources](../../notes/gausslet/g2-product-basis-notes.md),
[derivation](../../derivations/gausslet/product-basis.md),
[design](../../design/gausslet-product.md) and
[verification plan](../../verification/gausslet-product.md).
Everything is real. Lengths are in bohr, energies in hartree.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`GPB-EQ-001`](#gpb-eq-001) | Product functions and their order | [`GPB-EQ-001`](#gpb-eq-001) |
| [`GPB-EQ-002`](#gpb-eq-002) | Metric | [`GPB-EQ-002`](#gpb-eq-002) |
| [`GPB-EQ-003`](#gpb-eq-003) | Merging of projected nuclei | [`GPB-EQ-003`](#gpb-eq-003) |
| [`GPB-EQ-004`](#gpb-eq-004) | One-body matrix | [`GPB-EQ-004`](#gpb-eq-004) |
| [`GPB-EQ-005`](#gpb-eq-005) | Action of a product operator, axis by axis | [`GPB-EQ-005`](#gpb-eq-005) |
| [`GPB-EQ-006`](#gpb-eq-006) | Interaction in factored form and its action on charges | [`GPB-EQ-006`](#gpb-eq-006) |
| [`GPB-EQ-007`](#gpb-eq-007) | Condition on the weights | [`GPB-EQ-007`](#gpb-eq-007) |
| [`GPB-EQ-008`](#gpb-eq-008) | Shifted inverse of the kinetic energy | [`GPB-EQ-008`](#gpb-eq-008) |
| [`GPB-EQ-009`](#gpb-eq-009) | Error of the diagonal rule for given orbitals | [`GPB-EQ-009`](#gpb-eq-009) |
| [`GPB-EQ-010`](#gpb-eq-010) | Complete interaction of two pair densities | [`GPB-EQ-010`](#gpb-eq-010) |

## Basis

Each axis $\nu=x,y,z$ has its own map [`GCM-EQ-001`](mapped-integrals.md#gcm-eq-001) and its own $n_\nu$ consecutive sites
from $j^{\nu}_0$ on. $\mathbf i=(i_x,i_y,i_z)$ is a triple of positions in these ranges, each counted from zero.

<a id="gpb-eq-001"></a>
**Equation `GPB-EQ-001`**

$$
\begin{aligned}
\chi_{\mathbf i}(\mathbf r)&=\chi^{x}_{i_x}(x)\,\chi^{y}_{i_y}(y)\,\chi^{z}_{i_z}(z),\qquad
w_{\mathbf i}=w^{x}_{i_x}w^{y}_{i_y}w^{z}_{i_z},\\
\mu(\mathbf i)&=i_x+n_x\left(i_y+n_yi_z\right),\qquad N=n_xn_yn_z .
\end{aligned}
$$

$\chi^{\nu}_{i}$ is the function [`GCM-EQ-002`](mapped-integrals.md#gcm-eq-002) at the site $j^{\nu}_0+i$, and $\mu$ is the position in
every vector and in every requested dense matrix.

<a id="gpb-eq-002"></a>
**Equation `GPB-EQ-002`**

$$
\int_{\mathbb R^3}\chi_{\mathbf i}\chi_{\mathbf j}\,\mathrm{d}\mathbf r=S^{x}_{i_xj_x}S^{y}_{i_yj_y}S^{z}_{i_zj_z}=\delta_{\mathbf i\mathbf j}
$$

The second equality is exact for the infinite gausslet sums. For stored functions it is an approximation. The Hamiltonian uses the
identity, and the measured defects $\|S^{\nu}-1\|$ are charged to the energy by
[`GPB-EQ-114`](../../derivations/gausslet/product-basis.md#gpb-eq-114) and [`GPB-EQ-105`](../../derivations/gausslet/product-basis.md#gpb-eq-105).

## Centers of the maps

Nucleus $A$ has the charge $Z_A$ and the position $\mathbf R_A$, whose components are $R^{\nu}_A$. A core size $c_A>0$ is given for each nucleus,
for example $\gamma_0/Z_A$. On one axis two projected nuclei can coincide or nearly coincide, which a map does not allow or
resolves twice. Take the nuclei in the order of increasing $c_A$, equal ones in the order of the input. A nucleus $B$ starts a new center unless
an earlier center, made by nucleus $A$, satisfies

<a id="gpb-eq-003"></a>
**Equation `GPB-EQ-003`**

$$
\left|R^{\nu}_A-R^{\nu}_B\right|\le\tfrac14c_B .
$$

Then $B$ belongs to the first such center. A center keeps the position and the core size of the nucleus that made it. If core sizes are equal the center, and so the basis,
can depend on the order of the input. This choice concerns the **basis** only. All
operators below use the true $R^{\nu}_A$, so merging is no approximation of the Hamiltonian. The spacing at the projection of $B$ stays below
$1.031\,\gamma c_B$ ([derivation](../../derivations/gausslet/product-basis.md#merging)).

## One-body matrix

With $T$ and $I$ of [`GIN-EQ-002`](mapped-integrals.md#gin-eq-002) and [`GIN-EQ-003`](mapped-integrals.md#gin-eq-003) and all terms of the
Gaussian sum [`CGS-EQ-001`](mapped-integrals.md#cgs-eq-001), the merged one included:

<a id="gpb-eq-004"></a>
**Equation `GPB-EQ-004`**

$$
\begin{aligned}
h&=T^{x}\otimes1\otimes1+1\otimes T^{y}\otimes1+1\otimes1\otimes T^{z}+V,\\
V&=-\sum_AZ_A\sum_q\omega_q\,I^{x}(\zeta_q,R^{x}_A)\otimes I^{y}(\zeta_q,R^{y}_A)\otimes I^{z}(\zeta_q,R^{z}_A).
\end{aligned}
$$

The factors of a product stand in the order $x,y,z$ and act on $i_x,i_y,i_z$. Nuclei with two equal projections share two factors; their third factors,
multiplied by $Z_A$, may be added first. $V$ is negative semidefinite. $h$ is a complete matrix and is never replaced by a diagonal one.
The nuclear repulsion is [`GEO-EQ-004`](../system/molecular-system.md#geo-eq-004) and is kept apart.

<a id="gpb-eq-005"></a>
**Equation `GPB-EQ-005`**

$$
\left[(A\otimes B\otimes C)\,c\right]_{\mathbf i}
=\sum_{k_z}C_{i_zk_z}\left(\sum_{k_y}B_{i_yk_y}\left(\sum_{k_x}A_{i_xk_x}c_{k_xk_yk_z}\right)\right).
$$

One such product costs $N(n_x+n_y+n_z)$ multiply-adds.

## Interaction

The rule [`GIN-EQ-005`](mapped-integrals.md#gin-eq-005) defines the two-index interaction. As an operator on a vector $q$ of charges:

<a id="gpb-eq-006"></a>
**Equation `GPB-EQ-006`**

$$
\mathcal V=W^{-1}MW^{-1},\qquad M=\sum_q\omega_q\,P^{x}(\zeta_q)\otimes P^{y}(\zeta_q)\otimes P^{z}(\zeta_q),\qquad
(\mathcal Vq)_{\mathbf i}=\frac{1}{w_{\mathbf i}}\left[M\,\frac{q}{w}\right]_{\mathbf i},
$$

with the weights $W=\operatorname{diag}(w_{\mathbf i})$ and $(q/w)_{\mathbf k}=q_{\mathbf k}/w_{\mathbf k}$. $\mathcal V$ is symmetric and positive semidefinite. This is the exact matrix: $w$ and $P$ are integrals of the stored functions, for the stored sum.
A program uses and exports computed ones; [`GPB-EQ-107`](../../derivations/gausslet/product-basis.md#gpb-eq-107) compares the two. For two real orbitals with
coefficients $c_a,c_b$ the charges are $q^{ab}_{\mathbf i}=c_{\mathbf ia}c_{\mathbf ib}$, and $(ab|cd)$ in chemists' order becomes $q^{ab}\cdot\mathcal Vq^{cd}$.

The division needs weights that are safely away from zero. In this condition $w^{\nu}_i$ is the **computed** weight. With $r^{\nu}_i=w^{\nu}_i\sqrt{\kappa_{\nu}(x^{\nu}_i)}/\bar w$, its ratio to the leading value, and
the estimated error $e^{\nu}_w$ of the weights of an axis, the interaction is defined only if for every axis and site

<a id="gpb-eq-007"></a>
**Equation `GPB-EQ-007`**

$$
r^{\nu}_i\ge\tfrac12,\qquad e^{\nu}_w\le2^{-10}\,w^{\nu}_i .
$$

Equality is accepted. A negative or small weight is refused. This is a condition of safety and not the promotion screen of G1, which is 0.9.

## Shifted inverse of the kinetic energy

With the eigenvectors $U^{\nu}$ and eigenvalues $t^{\nu}$ of $T^{\nu}$ and a shift $\tau_0>0$ the kinetic part $T$ of [`GPB-EQ-004`](#gpb-eq-004) has the inverse

<a id="gpb-eq-008"></a>
**Equation `GPB-EQ-008`**

$$
(T+\tau_0)^{-1}=(U^{x}\otimes U^{y}\otimes U^{z})\operatorname{diag}\left(\frac{1}{t^{x}_{k_x}+t^{y}_{k_y}+t^{z}_{k_z}+\tau_0}\right)(U^{x}\otimes U^{y}\otimes U^{z})^{\mathsf T}.
$$

It serves as a preconditioner and enters no result.

## Error of the diagonal rule

Let $C$ hold $n_o$ real orthonormal orbitals, each doubly occupied. $(ab|cd)$ is the complete integral of the functions in the basis with the kernel
$S(r)$ of the Gaussian sum, and $(ab|cd)_{\rm d}=q^{ab}\cdot\mathcal Vq^{cd}$ its replacement with the **same** kernel:

<a id="gpb-eq-009"></a>
**Equation `GPB-EQ-009`**

$$
\Delta E_{\rm d}(C)=\sum_{a,b=1}^{n_o}\left\{2\left[(aa|bb)_{\rm d}-(aa|bb)\right]-\left[(ab|ab)_{\rm d}-(ab|ab)\right]\right\}.
$$

This is the diagonal share of the error budget at fixed orbitals. The change of the total energy with relaxed orbitals is related to it by
[`GPB-EQ-109`](../../derivations/gausslet/product-basis.md#gpb-eq-109), for global minima only. The two parts, Coulomb and exchange, are reported separately.

The complete integrals need no four-index array. A product of two orbitals is a finite sum of Gaussians $\hat g_a(u)$ in the reference
coordinates with the coefficients $D^{ab}_{\mathbf a}$ of [`GPB-EQ-110`](../../derivations/gausslet/product-basis.md#gpb-eq-110):

<a id="gpb-eq-010"></a>
**Equation `GPB-EQ-010`**

$$
\begin{aligned}
(ab|cd)&=\sum_q\omega_q\,D^{ab}\cdot\left[\hat P^{x}(\zeta_q)\otimes\hat P^{y}(\zeta_q)\otimes\hat P^{z}(\zeta_q)\right]D^{cd},\\
\hat P^{\nu}_{aa'}(\zeta)&=\iint_{\mathbb R^2}\hat g_a(u)\,e^{-\zeta\left(x_{\nu}(u)-x_{\nu}(u')\right)^2}\hat g_{a'}(u')\,\mathrm{d}u\,\mathrm{d}u' .
\end{aligned}
$$

For stored orbitals this is an identity. Cuts of the amplitudes, of any size, are charged by [`GPB-EQ-113`](../../derivations/gausslet/product-basis.md#gpb-eq-113). It makes $\Delta E_{\rm d}$ measurable for the complete bases of the pilot systems.
