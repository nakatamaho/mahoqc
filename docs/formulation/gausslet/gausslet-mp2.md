# Second-order energy in the product basis of gausslets

G5 specification, 2026-12-30, accepted by the owner the same day; reviewed once by AI and corrected. It continues the [specification of G3](gausslet-rhf.md) and defines the closed-shell second-order energy [`MP2-EQ-006`](../mp2/mp2.md#mp2-eq-006) for the two-index interaction of the gausslets, without a list of all virtual orbitals. See
[notation](../notation.md#gausslet-mp2-notation),
[notes with the pilot](../../notes/gausslet/g5-gausslet-mp2-notes.md),
[derivation](../../derivations/gausslet/gausslet-mp2.md),
[design](../../design/gausslet-mp2.md) and
[verification plan](../../verification/gausslet-mp2.md).
Everything is real. Lengths are in bohr, energies in hartree. The metric is the identity by [`GPB-EQ-002`](product-basis.md#gpb-eq-002).

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`GMP-EQ-001`](#gmp-eq-001) | Pair integrals with the two-index interaction | [`GMP-EQ-001`](#gmp-eq-001) |
| [`GMP-EQ-002`](#gmp-eq-002) | Pair equation in the whole empty space | [`GMP-EQ-002`](#gmp-eq-002) |
| [`GMP-EQ-003`](#gmp-eq-003) | Second-order energy by singlet and triplet pairs | [`GMP-EQ-003`](#gmp-eq-003) |
| [`GMP-EQ-004`](#gmp-eq-004) | Pair functional and its minimum | [`GMP-EQ-004`](#gmp-eq-004) |
| [`GMP-EQ-005`](#gmp-eq-005) | Energy in a space of virtual functions | [`GMP-EQ-005`](#gmp-eq-005) |
| [`GMP-EQ-006`](#gmp-eq-006) | Residual, and the exact remainder | [`GMP-EQ-006`](#gmp-eq-006) |
| [`GMP-EQ-007`](#gmp-eq-007) | One step in the whole space | [`GMP-EQ-007`](#gmp-eq-007) |
| [`GMP-EQ-008`](#gmp-eq-008) | The step as a sum of separable factors | [`GMP-EQ-008`](#gmp-eq-008) |
| [`GMP-EQ-009`](#gmp-eq-009) | Traces from random signs, and their uncertainty | [`GMP-EQ-009`](#gmp-eq-009) |
| [`GMP-EQ-010`](#gmp-eq-010) | Starting functions of the virtual space | [`GMP-EQ-010`](#gmp-eq-010) |
| [`GMP-EQ-011`](#gmp-eq-011) | Natural virtual orbitals and the active space | [`GMP-EQ-011`](#gmp-eq-011) |
| [`GMP-EQ-012`](#gmp-eq-012) | Hamiltonian of the active space | [`GMP-EQ-012`](#gmp-eq-012) |
| [`GMP-EQ-013`](#gmp-eq-013) | Shares of the error of the second-order energy | [`GMP-EQ-013`](#gmp-eq-013) |
| [`GMP-EQ-014`](#gmp-eq-014) | Second step: a lower value of what the first one leaves | [`GMP-EQ-014`](#gmp-eq-014) |

## Pair equation

$c_1,\dots,c_{n_o}$ are the converged occupied orbitals of G3, up to their residual, rotated so that $\epsilon_{ij}=\delta_{ij}\epsilon_i$ ([`GRH-EQ-005`](gausslet-rhf.md#grh-eq-005)). $F=F_C$ is the Fock operator [`GRH-EQ-004`](gausslet-rhf.md#grh-eq-004), $\Pi=1-\sum_ic_ic_i^{\mathsf T}$ the projector on the empty space, with **all** occupied orbitals. $i,j$ are active occupied orbitals; a frozen core removes only values of $i,j$. $A:B=\sum_{\mathbf i\mathbf k}A_{\mathbf i\mathbf k}B_{\mathbf i\mathbf k}$ for two $N\times N$ matrices.

<a id="gmp-eq-001"></a>
**Equation `GMP-EQ-001`**

$$
G^{ij}_{\mathbf i\mathbf k}=c_{\mathbf ii}\,\mathcal V_{\mathbf i\mathbf k}\,c_{\mathbf kj},\qquad
x\cdot G^{ij}y=(ix|jy)_{\rm d}=(c_i\circ x)\cdot\mathcal V(c_j\circ y),\qquad G^{ji}=(G^{ij})^{\mathsf T}.
$$

$G^{ij}$ is never stored. Its action on a vector is **one** action of $\mathcal V$: $G^{ij}y=c_i\circ\mathcal V(c_j\circ y)$. The first-order function of the pair is an $N\times N$ matrix $t^{ij}=\Pi t^{ij}\Pi$ with

<a id="gmp-eq-002"></a>
**Equation `GMP-EQ-002`**

$$
\mathcal A_{ij}t^{ij}=-\Pi G^{ij}\Pi,\qquad \mathcal A_{ij}t=\Pi\left(Ft+tF\right)\Pi-(\epsilon_i+\epsilon_j)\,t .
$$

In orbitals that make $\Pi F\Pi$ diagonal this is $t^{ij}_{ab}=(ia|jb)_{\rm d}/(\epsilon_i+\epsilon_j-\epsilon_a-\epsilon_b)$, the amplitude of [`MP2-EQ-012`](../mp2/mp2.md#mp2-eq-012). It is assumed that the lowest level of $F$ in the empty space lies above the highest occupied one; then $\mathcal A_{ij}$ is positive.

**Spin.** For any matrix let $X_{\rm S}=\frac12(X+X^{\mathsf T})$ and $X_{\rm T}=\frac12(X-X^{\mathsf T})$. $\mathcal A_{ij}$ does not mix them, and the energy [`MP2-EQ-006`](../mp2/mp2.md#mp2-eq-006) becomes a sum over pairs $i\le j$, with $\Lambda$ = S or T:

<a id="gmp-eq-003"></a>
**Equation `GMP-EQ-003`**

$$
E^{(2)}=\sum_{i\le j}(2-\delta_{ij})\left(e^{ij}_{\rm S}+3e^{ij}_{\rm T}\right),\qquad e^{ij}_\Lambda=G^{ij}_\Lambda:t^{ij}_\Lambda\le0,\qquad
E_{\rm OS}=\sum_{i\le j}(2-\delta_{ij})\left(e^{ij}_{\rm S}+e^{ij}_{\rm T}\right).
$$

$e^{ii}_{\rm T}=0$, and $E_{\rm SS}=E^{(2)}-E_{\rm OS}$.

<a id="gmp-eq-004"></a>
**Equation `GMP-EQ-004`**

$$
\mathcal J^{ij}_\Lambda[u]=2\,G^{ij}_\Lambda:u+u:\mathcal A_{ij}u,\qquad
\min_{u}\mathcal J^{ij}_\Lambda[u]=\mathcal J^{ij}_\Lambda[t^{ij}_\Lambda]=e^{ij}_\Lambda .
$$

The minimum is over all $u=\Pi u\Pi$ of the symmetry $\Lambda$. **Every** such $u$ gives an upper value of $e^{ij}_\Lambda$, and the error is of second order in $u-t^{ij}_\Lambda$. The statement concerns the finite basis and the given interaction. The energy with the diagonal rule is no upper value of that with complete integrals, and a value from [random vectors](#gmp-eq-009) has a statistical error on top.

## Energy in a space of virtual functions

Let $X$ be an $N\times M$ matrix with $X^{\mathsf T}X=1$, $C^{\mathsf T}X=0$ and $X^{\mathsf T}FX=\operatorname{diag}(\epsilon_a)$. The minimum over $u=X\tau X^{\mathsf T}$ is the ordinary formula:

<a id="gmp-eq-005"></a>
**Equation `GMP-EQ-005`**

$$
\tau^{ij}_{ab}=\frac{x_a\cdot G^{ij}x_b}{\epsilon_i+\epsilon_j-\epsilon_a-\epsilon_b},\qquad
E^{(2)}[X]=\sum_{ij}\sum_{ab}\left(x_a\cdot G^{ij}x_b\right)\left(2\tau^{ij}_{ab}-\tau^{ij}_{ba}\right)\ge E^{(2)},
$$

and it does not rise if functions are added to $X$. It needs $n_oM$ actions of $\mathcal V$ and $M$ of $h$. What the space lacks is seen from the residual in the **whole** empty space:

<a id="gmp-eq-006"></a>
**Equation `GMP-EQ-006`**

$$
\mathcal R^{ij}=\Pi G^{ij}\Pi+\mathcal A_{ij}\left(X\tau^{ij}X^{\mathsf T}\right),\qquad X^{\mathsf T}\mathcal R^{ij}X=0,\qquad
E^{(2)}=E^{(2)}[X]-\sum_{i\le j}(2-\delta_{ij})\sum_\Lambda g_\Lambda\,\mathcal R^{ij}_\Lambda:\mathcal A_{ij}^{-1}\mathcal R^{ij}_\Lambda,
$$

with $g_{\rm S}=1$, $g_{\rm T}=3$. The second relation is exact. $\mathcal A_{ij}^{-1}$ is not available, but any positive approximation gives a step. With **one length** $\theta$ for all pairs and spins:

<a id="gmp-eq-007"></a>
**Equation `GMP-EQ-007`**

$$
\begin{aligned}
\mathcal D^{ij}&=\Pi\left[\mathcal P_{ij}\mathcal R^{ij}\right]\Pi,\qquad
\begin{Bmatrix}b\\a\end{Bmatrix}=\sum_{i\le j}(2-\delta_{ij})\sum_\Lambda g_\Lambda\begin{Bmatrix}\mathcal R^{ij}_\Lambda:\mathcal D^{ij}_\Lambda\\ \mathcal D^{ij}_\Lambda:\mathcal A_{ij}\mathcal D^{ij}_\Lambda\end{Bmatrix},\\
E^{(2)}_1&=E^{(2)}[X]-2\theta b+\theta^2a\ge E^{(2)}\quad\text{for every }\theta .
\end{aligned}
$$

This is the energy of $X\tau^{ij}X^{\mathsf T}-\theta\mathcal D^{ij}$. It is lowest at $\theta=b/a$, and a deviation $\delta\theta$ from that costs $\delta\theta^2a$ only. $E^{(2)}_1$ is the **result** of G5 for the whole basis; $E^{(2)}[X]$ is an intermediate number.

**Choice of $\mathcal P_{ij}$.** The kinetic energy of both electrons and a positive constant $s_{ij}$:

<a id="gmp-eq-008"></a>
**Equation `GMP-EQ-008`**

$$
\mathcal P_{ij}\mathcal R=\sum_{k=1}^{n_\tau}\varpi_k\,e^{-\tau_ks_{ij}}\,e_k\mathcal Re_k,\qquad
e_k=e^{-\tau_kT^x}\otimes e^{-\tau_kT^y}\otimes e^{-\tau_kT^z},\qquad
s_{ij}=s_0+\max(0,-\epsilon_i-\epsilon_j),\quad s_0>0,
$$

with positive $\tau_k,\varpi_k$, the same for all pairs, such that $\sum_k\varpi_ke^{-\tau_kv}\approx1/v$ on the interval of the values $v=t_{\mathbf p}+t_{\mathbf q}+s_{ij}$, $t_{\mathbf p}>0$ the eigenvalues of $T$ as in [`GPB-EQ-008`](product-basis.md#gpb-eq-008). $v\ge s_0$ also if occupied levels are positive, as in a small box, so the interval always exists. The operator is positive for every such set. So the quality of the sum, and $s_0$, change how near $E^{(2)}_1$ is to $E^{(2)}$, and never the inequality. In exact arithmetic with exact traces no accuracy of the sum has to be proved.

**What the step leaves.** $\theta$ near one does not show it ([example](../../derivations/gausslet/gausslet-mp2.md#gmp-eq-104)). A second step of the same kind does, from below:

<a id="gmp-eq-014"></a>
**Equation `GMP-EQ-014`**

$$
\hat{\mathcal R}^{ij}=\mathcal R^{ij}-\theta\mathcal A_{ij}\mathcal D^{ij},\quad
\hat{\mathcal D}^{ij}=\Pi\left[\mathcal P_{ij}\hat{\mathcal R}^{ij}\right]\Pi,\qquad
\mathcal L=2\hat\theta\hat b-\hat\theta^2\hat a\le E^{(2)}_1-E^{(2)}\quad\text{for every }\hat\theta,
$$

with $\hat b,\hat a$ formed from $\hat{\mathcal R},\hat{\mathcal D}$ as in [`GMP-EQ-007`](#gmp-eq-007). $\hat\theta=1.2$ is fixed. $\mathcal L$ is no upper limit of what is left; how much of it $\mathcal L$ shows is measured where the whole space can be solved. It is reported and **not** subtracted.

<a id="random-vectors"></a>
## Traces from random vectors

$\mathcal R$ and $\mathcal D$ are $N\times N$ matrices that can only be applied. Let $z$ have independent components $\pm1$ with equal probability, and $z'=\Pi z$. The expectation value of $(Az)\cdot(Bz)$ is $A:B$. With $r=\mathcal R^{ij}z'$, $r'=\mathcal R^{ji}z'$, $y=\mathcal D^{ij}z'$, $y'=\mathcal D^{ji}z'$ and $r_{\rm S,T}=\frac12(r\pm r')$, $y_{\rm S,T}=\frac12(y\pm y')$

<a id="gmp-eq-009"></a>
**Equation `GMP-EQ-009`**

$$
\begin{aligned}
\begin{Bmatrix}b(z)\\a(z)\end{Bmatrix}&=\sum_{i\le j}(2-\delta_{ij})\sum_\Lambda g_\Lambda\begin{Bmatrix}r_\Lambda\cdot y_\Lambda\\2\,y_\Lambda\cdot Fy_\Lambda-(\epsilon_i+\epsilon_j)\,y_\Lambda\cdot y_\Lambda\end{Bmatrix},\qquad \left\langle b(z)\right\rangle=b,\quad\left\langle a(z)\right\rangle=a,\\
E^{(2)}_1&\approx E^{(2)}[X]-\bar q,\qquad q_k=2\theta b(z_k)-\theta^2a(z_k),\qquad
\sigma_z^2=\frac{1}{n_z(n_z-1)}\sum_{k=1}^{n_z}(q_k-\bar q)^2 .
\end{aligned}
$$

$\theta=\sum b/\sum a$ is formed from $n_\theta$ **other** vectors before and then fixed. So $\bar q$ is a mean of independent numbers: it has no bias, its expectation value is $2\theta b-\theta^2a$, and the energy is an upper value **on average**. One result can lie below $E^{(2)}$ by its statistical error. $\sigma_z$ estimates the standard deviation, with all correlations of the pairs, and is no bound. It falls as $n_z^{-1/2}$, and a larger $X$ usually reduces it. $a(z)>0$ under the assumption on the levels, unless all $y$ vanish; if all $y$ vanish for the $n_\theta$ vectors, there is no step and $E^{(2)}_1=E^{(2)}[X]$. $\mathcal L$ is formed in the same way with vectors of its own and the uncertainty $\hat\sigma$.
If $z$ runs over all $N$ unit vectors and the terms are **added**, the traces are exact; this is a test for small bases.

## Virtual functions

The space is started with solid harmonics $\mathsf S_{\ell m}$ ([`GBS-EQ-009`](../basis/gaussian-basis.md#gbs-eq-009)) times Gaussians at the nuclei, sampled at the sites as in [`GRH-EQ-008`](gausslet-rhf.md#grh-eq-008):

<a id="gmp-eq-010"></a>
**Equation `GMP-EQ-010`**

$$
x_{\mathbf i}\propto w_{\mathbf i}\,\mathsf S_{\ell m}(\mathbf r_{\mathbf i}-\mathbf R_A)\,e^{-\alpha\left|\mathbf r_{\mathbf i}-\mathbf R_A\right|^2},\qquad 0\le\ell\le\ell_{\max},\qquad X=\operatorname{orth}\left[\Pi x\right].
$$

They are vectors of the gausslet basis like any others: every number above is that of the vectors, and no property of a Gaussian basis is used. Exponents and $\ell_{\max}$ influence the remainder and its uncertainty, not what $E^{(2)}_1$ approximates.

**Natural orbitals.** The unrelaxed density of the virtual functions, [`MPG-EQ-009`](../mp2/mp2-densities.md#mpg-eq-009), is with $\tilde\tau=2\tau-\tau^{\mathsf T}$

<a id="gmp-eq-011"></a>
**Equation `GMP-EQ-011`**

$$
D_{ab}=\sum_{ij}\left[\tilde\tau^{ij}(\tau^{ij})^{\mathsf T}+(\tilde\tau^{ij})^{\mathsf T}\tau^{ij}\right]_{ab},\qquad
D\,v_p=n_pv_p,\quad n_1\ge n_2\ge\dots,\qquad X_{\rm act}=\left[Xv_1,\dots,Xv_{M_{\rm act}}\right].
$$

A set of equal $n_p$ is kept or dropped as a whole. The columns of $X_{\rm act}$ span a space; the orbitals in it are those that make $X_{\rm act}^{\mathsf T}FX_{\rm act}$ diagonal, and they have levels, not occupations. $E^{(2)}[X_{\rm act}]$ is formed anew by [`GMP-EQ-005`](#gmp-eq-005) and not by cutting sums. The same cut can make the space $X$ of the [step](#gmp-eq-007) smaller; the order of both cuts is in the [design](../../design/gausslet-mp2.md#interfaces).

**Handing on.** With $\mathcal X=[c_1,\dots,c_{n_o},X_{\rm act}]$ and $m=n_o+M_{\rm act}$ the problem in the active space is that of $m$ orthonormal functions:

<a id="gmp-eq-012"></a>
**Equation `GMP-EQ-012`**

$$
S^{\mathcal X}=1,\qquad h^{\mathcal X}_{pq}=x_p\cdot hx_q,\qquad (pq|rs)^{\mathcal X}=(x_p\circ x_q)\cdot\mathcal V(x_r\circ x_s),
$$

which needs $m(m+1)/2$ actions of $\mathcal V$. These are the arrays of [`GRH-EQ-006`](gausslet-rhf.md#grh-eq-006). The occupied orbitals are stationary in this space up to their residual in the full one. A new Hartree–Fock calculation there can therefore relax by an amount of that order, in the energy of second and in $E^{(2)}$ of first order. Every method that takes $S$, $h$ and four-index integrals can follow. The one-body term of [`GRH-EQ-003`](gausslet-rhf.md#grh-eq-003) is contained: these integrals belong to a normal-ordered two-body operator.

<a id="shares"></a>
## Shares of the error

$E^{(2)}_{\rm ref}$ is the second-order energy for $1/r$ in the complete space with the exact Hartree–Fock determinant. $E^{(2)}_{\rm c}$ is $E^{(2)}$ of the same basis with **complete** integrals of the basis functions, in the source $G^{ij}$ and in $F$ alike, for the same occupied space $C$: $C^{\mathsf T}F_{\rm c}C$ and $\Pi F_{\rm c}\Pi$ are made diagonal separately, and the sources are rotated with the first.

<a id="gmp-eq-013"></a>
**Equation `GMP-EQ-013`**

$$
E^{(2)}_1-E^{(2)}_{\rm ref}=
\underbrace{\left[E^{(2)}_1-E^{(2)}\right]}_{\text{virtual space}}+
\underbrace{\left[E^{(2)}-E^{(2)}_{\rm c}\right]}_{\Delta E^{(2)}_{\rm d}\text{, diagonal rule}}+
\underbrace{\left[E^{(2)}_{\rm c}-E^{(2)}_{\rm ref}\right]}_{\text{basis and box}} .
$$

The first bracket is not negative apart from the statistical error. The last one contains the electron–electron cusp, the Gaussian sum and the change of the reference determinant. The signs differ, so the total alone would hide them; how each is judged is in the [plan](../../verification/gausslet-mp2.md#long). The error of the Hartree–Fock energy has its own shares, [`GRH-EQ-011`](gausslet-rhf.md#grh-eq-011), and is added only for the total $E_{\rm d}+E^{(2)}_1$.
