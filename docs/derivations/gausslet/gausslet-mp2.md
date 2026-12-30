# Second-order energy in the product basis of gausslets: derivations

G5, 2026-12-30, accepted by the owner the same day; reviewed once by AI and corrected. See the
[notes](../../notes/gausslet/g5-gausslet-mp2-notes.md),
[notation](../../formulation/notation.md#gausslet-mp2-notation),
[normative results](../../formulation/gausslet/gausslet-mp2.md),
[design](../../design/gausslet-mp2.md) and
[verification plan](../../verification/gausslet-mp2.md).
All derivations are MahoQC's own, from the [second-order energy of M6](../../formulation/mp2/mp2.md), the results of G2 and G3 and elementary analysis. The exact steps marked *symbolic* are checked by [`verify_gausslet_mp2.py`](../../../tools/symbolic/verify_gausslet_mp2.py).

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`GMP-EQ-101`](#gmp-eq-101) | Closed-shell energy as singlet and triplet pairs | [`GMP-EQ-003`](../../formulation/gausslet/gausslet-mp2.md#gmp-eq-003) |
| [`GMP-EQ-102`](#gmp-eq-102) | Pair functional around its minimum | [`GMP-EQ-004`](../../formulation/gausslet/gausslet-mp2.md#gmp-eq-004) |
| [`GMP-EQ-103`](#gmp-eq-103) | Remainder of a trial function | [`GMP-EQ-006`](../../formulation/gausslet/gausslet-mp2.md#gmp-eq-006) |
| [`GMP-EQ-104`](#gmp-eq-104) | What one step leaves | [`GMP-EQ-007`](../../formulation/gausslet/gausslet-mp2.md#gmp-eq-007) |
| [`GMP-EQ-105`](#gmp-eq-105) | Sum of exponentials for the step | [`GMP-EQ-008`](../../formulation/gausslet/gausslet-mp2.md#gmp-eq-008) |
| [`GMP-EQ-106`](#gmp-eq-106) | Trace from random signs and its variance | [`GMP-EQ-009`](../../formulation/gausslet/gausslet-mp2.md#gmp-eq-009) |
| [`GMP-EQ-107`](#gmp-eq-107) | Blocks of the whole space by reflections | [`GMP-EQ-107`](#gmp-eq-107) |
| [`GMP-EQ-108`](#gmp-eq-108) | Complete integrals from a finer set of sites | [`GMP-EQ-013`](../../formulation/gausslet/gausslet-mp2.md#gmp-eq-013) |
| [`GMP-EQ-109`](#gmp-eq-109) | What a second step shows | [`GMP-EQ-014`](../../formulation/gausslet/gausslet-mp2.md#gmp-eq-014) |
| [`GMP-EQ-110`](#gmp-eq-110) | Reference for atoms with s orbitals: partial waves | [`GMP-EQ-110`](#gmp-eq-110) |
| [`GMP-EQ-111`](#gmp-eq-111) | Reference for two nuclei: forms for one azimuthal number | [`GMP-EQ-111`](#gmp-eq-111) |
| [`GMP-EQ-112`](#gmp-eq-112) | Reference for two nuclei: pair integrals and energy | [`GMP-EQ-112`](#gmp-eq-112) |
| [`GMP-EQ-113`](#gmp-eq-113) | Tail of the angular series | [`GMP-EQ-113`](#gmp-eq-113) |

## Pairs

**GMP-TR-001** (*symbolic*). From [`MP2-EQ-006`](../../formulation/mp2/mp2.md#mp2-eq-006) to [`GMP-EQ-003`](../../formulation/gausslet/gausslet-mp2.md#gmp-eq-003). With $t^{ij}_{ab}=G^{ij}_{ab}/\Delta_{ijab}$ and $G_{ibja}=(G^{ij})^{\mathsf T}_{ab}$ the energy is $\sum_{ij}t^{ij}:(2G^{ij}-G^{ij\mathsf T})$. Split $G=G_{\rm S}+G_{\rm T}$. Then $2G-G^{\mathsf T}=G_{\rm S}+3G_{\rm T}$. $\Delta_{ijab}$ is symmetric in $a,b$, so $t_\Lambda=G_\Lambda/\Delta$, and a symmetric and an antisymmetric matrix have the product zero:

<a id="gmp-eq-101"></a>
**Equation `GMP-EQ-101`**

$$
\sum_{ij}t^{ij}:\left(2G^{ij}-G^{ij\mathsf T}\right)=\sum_{ij}\left(G^{ij}_{\rm S}:t^{ij}_{\rm S}+3\,G^{ij}_{\rm T}:t^{ij}_{\rm T}\right),\qquad
\sum_{ij}t^{ij}:G^{ij}=\sum_{ij}\left(G^{ij}_{\rm S}:t^{ij}_{\rm S}+G^{ij}_{\rm T}:t^{ij}_{\rm T}\right).
$$

The pairs $ij$ and $ji$ give the same terms, because $G^{ji}=G^{ij\mathsf T}$; hence the sum over $i\le j$ with the factor $2-\delta_{ij}$.

**GMP-TR-002** (*symbolic*). *Functional.* $\mathcal A=\mathcal A_{ij}$ is symmetric for the product $A:B$, since $u:(Fv+vF)=(Fu+uF):v$. It is positive on $\Pi u\Pi$ if every sum of two levels of the empty space exceeds $\epsilon_i+\epsilon_j$ (GMP-AS-001). With $\mathcal At=-\Pi G\Pi$ and $\delta=u-t$

<a id="gmp-eq-102"></a>
**Equation `GMP-EQ-102`**

$$
\mathcal J[t+\delta]=2G:t+t:\mathcal At+2\,\delta:\left(\Pi G\Pi+\mathcal At\right)+\delta:\mathcal A\delta=G:t+\delta:\mathcal A\delta .
$$

This is [`GMP-EQ-004`](../../formulation/gausslet/gausslet-mp2.md#gmp-eq-004). A restriction of $u$ to $X\tau X^{\mathsf T}$ is a restriction of the minimum, so $E^{(2)}[X]\ge E^{(2)}$, and $E^{(2)}[X]$ falls or stays if the span of $X$ grows. In orbitals with $X^{\mathsf T}FX$ diagonal the condition $\partial\mathcal J/\partial\tau=0$ is [`GMP-EQ-005`](../../formulation/gausslet/gausslet-mp2.md#gmp-eq-005).

<a id="gmp-as-001"></a>
**GMP-AS-001.** The lowest level of $\Pi F\Pi$ in the empty space is above the highest occupied one. G3 tests this in its trial space only. In the space $X$ it is tested again; for the whole space it is an assumption, checked in the tests by the lowest levels of the [blocks](#gmp-eq-107).

**GMP-TR-003** (*symbolic*). *Remainder.* Let $u=X\tau X^{\mathsf T}$ be the minimum in the space and $\mathcal R=\Pi G\Pi+\mathcal Au$. Its derivative with respect to $\tau$ is zero, so $X^{\mathsf T}\mathcal RX=0$. For any $\delta$

<a id="gmp-eq-103"></a>
**Equation `GMP-EQ-103`**

$$
\mathcal J[u+\delta]=\mathcal J[u]+2\,\delta:\mathcal R+\delta:\mathcal A\delta,\qquad
\min_\delta\mathcal J[u+\delta]=\mathcal J[u]-\mathcal R:\mathcal A^{-1}\mathcal R .
$$

This holds for each pair and spin, so for the sum of all with the positive weights $(2-\delta_{ij})g_\Lambda$. For $\delta=-\theta\mathcal D$ with one $\theta$ the sum changes by $-2\theta b+\theta^2a$, [`GMP-EQ-007`](../../formulation/gausslet/gausslet-mp2.md#gmp-eq-007), smallest at $\theta=b/a$, where it is $-b^2/a$; at $b/a+\delta\theta$ it is larger by $\delta\theta^2a$. $a=0$ only if all $\mathcal D$ vanish, and since $\mathcal D=\Pi[\mathcal P\mathcal R]\Pi$ with a positive $\mathcal P$, $b=\sum\mathcal R:\mathcal P\mathcal R>0$ unless all $\mathcal R=0$. A $\theta$ for each pair and spin is never worse in exact arithmetic, but in the [pilot](../../notes/gausslet/g5-gausslet-mp2-notes.md#second-pilot) it gains at most 0.001 mEh in a usable space.

**GMP-TR-004.** *What is left.* All pairs and spins together are one problem with one positive operator. Let $\kappa_1$ and $\kappa_2$ be the smallest and the largest eigenvalue of $\mathcal A$ relative to $(\Pi\mathcal P\Pi)^{-1}$ over **all** of them. The step is one step of steepest descent in the metric of $\mathcal P$, and the inequality of Kantorovich for such a step gives

<a id="gmp-eq-104"></a>
**Equation `GMP-EQ-104`**

$$
0\le E^{(2)}_1-E^{(2)}\le\left(\frac{\kappa_2-\kappa_1}{\kappa_2+\kappa_1}\right)^2\left(E^{(2)}[X]-E^{(2)}\right)\qquad\text{for }\theta=b/a .
$$

If $T$ dominates $F$ on the residual, the eigenvalues that matter there are near one. This is expected because $X$ takes the smooth parts and leaves the short range of the two electrons; it says nothing about $\kappa_1,\kappa_2$ of the whole space, which contains the steep potential at a nucleus. So the bound is not evaluated.
**$\theta$ is no measure of the remainder.** Example: eigenvalues $\frac12$ and $\frac32$ with equal parts of the residual give $a=b$, $\theta=1$, and yet $b/3$ is left. $\theta$ is a mean of the inverse eigenvalues and not their spread.

**GMP-TR-005.** *Sum of exponentials.* From $1/v=\int_{-\infty}^{\infty}e^{q-ve^q}\,\mathrm{d}q$ the trapezoidal rule with the step $\eta$ gives

<a id="gmp-eq-105"></a>
**Equation `GMP-EQ-105`**

$$
\frac1v\approx\sum_k\varpi_ke^{-\tau_kv},\qquad \tau_k=e^{q_0+k\eta},\quad\varpi_k=\eta\,\tau_k .
$$

$e^{-\tau_kv}$ with $v=t_{\mathbf p}+t_{\mathbf q}+s_{ij}$ is a product of a factor for each electron, and $e^{-\tau_kt_{\mathbf p}}$ one of three factors for the axes. So $\mathcal P$ is a sum of terms $e_k\cdot e_k$, each of which maps a positive form to a positive form: $u:(e_kue_k)=\|e_k^{1/2}ue_k^{1/2}\|^2\ge0$. *End points.* With $v_{\min}=\min_{ij}s_{ij}\ge s_0$ and $v_{\max}=2\max t_{\mathbf p}+\max_{ij}s_{ij}$ the sum begins at $\tau=0.05/v_{\max}$ and ends with the first $\tau\ge6/v_{\min}$. That it is only roughly $1/v$ costs quality and no correctness.

**GMP-TR-006** (*symbolic* for small $N$). *Random signs.* Let $z$ have independent components with $\langle z_{\mathbf i}\rangle=0$, $z_{\mathbf i}^2=1$, and $M=\frac12(A^{\mathsf T}B+B^{\mathsf T}A)$. Then

<a id="gmp-eq-106"></a>
**Equation `GMP-EQ-106`**

$$
\left\langle(Az)\cdot(Bz)\right\rangle=\operatorname{Tr}A^{\mathsf T}B=A:B,\qquad
\operatorname{Var}\left[(Az)\cdot(Bz)\right]=2\left(\sum_{\mathbf i\mathbf k}M_{\mathbf i\mathbf k}^2-\sum_{\mathbf i}M_{\mathbf i\mathbf i}^2\right).
$$

*Uncertainty.* $q(z)=2\theta b(z)-\theta^2a(z)$ of [`GMP-EQ-009`](../../formulation/gausslet/gausslet-mp2.md#gmp-eq-009) is, for a fixed $\theta$, one quadratic form in $z$. Its matrix is $\Pi\left[\sum(2-\delta_{ij})g_\Lambda\left(2\theta\mathcal R^{\mathsf T}_\Lambda\mathcal D_\Lambda-\theta^2\mathcal D^{\mathsf T}_\Lambda(2F-\epsilon_i-\epsilon_j)\mathcal D_\Lambda\right)\right]\Pi$, and $M$ its symmetric part. So [`GMP-EQ-106`](#gmp-eq-106) gives the exact variance of one $q$, with all correlations of pairs and spins, and $\sigma_z^2$ is the usual estimate of that variance over $n_z$. In $a$ the relation $\mathcal D_\Lambda:(F\mathcal D_\Lambda+\mathcal D_\Lambda F)=2\langle(\mathcal D_\Lambda z)\cdot F(\mathcal D_\Lambda z)\rangle$ is used, which holds because $\mathcal D_\Lambda$ is symmetric or antisymmetric. $\Pi$ can be applied to $z$ first, since $\mathcal R\Pi=\mathcal R$.
*Why $\theta$ is fixed before.* The quotient $\bar b^2/\bar a$ of two means of the **same** vectors is larger than $b^2/a$ on average, by $\langle(\bar b-\theta\bar a)^2/\bar a\rangle$ with $\theta=b/a$. Its energy is then too low on average and no upper value even in the mean. With $\theta$ from other vectors $\bar q$ is linear in the means, and its expectation value is at most $b^2/a$.

## Tests of the whole space

**GMP-TR-007.** *Reflections.* These are blocks of the test only. If the sites of an axis are symmetric about a point, the functions $\chi_i$ and $\chi_{-i}$ of the axis combine to $(\chi_i\pm\chi_{-i})/\sqrt2$, and $T,I,P$ and the weights have no elements between the signs. For an atom all three axes have this property, for two equal nuclei too, for two different ones the two transverse axes; a site in the middle belongs to the even functions. The whole of $F$ and $G^{ij}$ then has the reflections if the nuclei have them **together** (the factors of one nucleus of H2 alone do not) and the occupied orbitals are even, as here. That no element between blocks remains is tested with $F$ and $\mathcal V$ applied to a vector of each block. The levels are those of $\Pi F\Pi$, because the orbitals have a residual. So with $\varsigma=(\pm,\pm,\pm)$ the matrices $F$ and $G^{ij}$ split into blocks of about $N/8$ or $N/4$ functions:

<a id="gmp-eq-107"></a>
**Equation `GMP-EQ-107`**

$$
G^{ij}=\bigoplus_\varsigma G^{ij,\varsigma},\qquad F=\bigoplus_\varsigma F^\varsigma,\qquad
E^{(2)}=\sum_\varsigma\sum_{ij}\sum_{a,b\in\varsigma}\frac{G^{ij}_{ab}\left(2G^{ij}_{ab}-G^{ij}_{ba}\right)}{\epsilon_i+\epsilon_j-\epsilon_a-\epsilon_b}.
$$

$a$ and $b$ are in the same block because $c_i$ and $c_j$ are even. With the candidate basis the largest block has order 6859 for He, 9537 for H2, 10648 for Be and 33516 for LiH, and all its orbitals are found by one diagonalization. For LiH this is affordable at $\gamma=0.35$ (order 14592), not at 0.28. If two axes have the same functions and nuclei, and the occupied orbitals do not change under the exchange of these axes, a block with the same parity on both splits once more, into functions that are even and odd under this exchange. This is the **complete** second-order energy of the basis without a virtual space, a residual or random vectors, and so the independent test of [`GMP-EQ-007`](../../formulation/gausslet/gausslet-mp2.md#gmp-eq-007). It is no production method, because a molecule has no such symmetry in general.

**GMP-TR-008.** *Complete integrals.* The rule is exact to high order for functions that vary slowly between the sites. Take a second gausslet basis with finer spacing, sites $\mathbf r'_{\mathbf f}$, weights $w'_{\mathbf f}$, interaction $\mathcal V'$. A function $x$ of the coarse basis has there the coefficients $(\mathsf Yx)_{\mathbf f}$ with

<a id="gmp-eq-108"></a>
**Equation `GMP-EQ-108`**

$$
\mathsf Y_{\mathbf f\mathbf i}=w'_{\mathbf f}\,\chi_{\mathbf i}(\mathbf r'_{\mathbf f}),\qquad
(ix|jy)=\left(\mathsf Yc_i\circ\mathsf Yx\right)\cdot\mathcal V'\left(\mathsf Yc_j\circ\mathsf Yy\right)+\text{error of the rule in the finer basis}.
$$

$\mathsf Y$ is a product of three small matrices, so $G^{ij}_{\rm c}=\mathsf Y^{\mathsf T}\left[\operatorname{diag}(\mathsf Yc_i)\mathcal V'\operatorname{diag}(\mathsf Yc_j)\right]\mathsf Y$ can be applied like $G^{ij}$. The charges are $w'_{\mathbf f}{}^2\,c_i(\mathbf r'_{\mathbf f})x(\mathbf r'_{\mathbf f})$, as [`GIN-EQ-005`](../../formulation/gausslet/mapped-integrals.md#gin-eq-005) asks for a product that is resolved by the finer sites. This is not exact as [`GPB-EQ-010`](../../formulation/gausslet/product-basis.md#gpb-eq-010) is, but it reaches **all** functions of the coarse basis, which that formula cannot at bearable cost. Its error is seen with two finer bases, and single integrals are compared with [`GPB-EQ-010`](../../formulation/gausslet/product-basis.md#gpb-eq-010).

**GMP-TR-009** (*symbolic*). *Second step.* [`GMP-EQ-103`](#gmp-eq-103) for $u-\theta\mathcal D$ in place of $u$, whose residual is $\hat{\mathcal R}=\mathcal R-\theta\mathcal A\mathcal D$, gives with $\langle A,B\rangle=\sum_{i\le j}(2-\delta_{ij})\sum_\Lambda g_\Lambda A^{ij}_\Lambda:B^{ij}_\Lambda$

<a id="gmp-eq-109"></a>
**Equation `GMP-EQ-109`**

$$
E^{(2)}_1-E^{(2)}=\langle\hat{\mathcal R},\mathcal A^{-1}\hat{\mathcal R}\rangle\ge2\hat\theta\langle\hat{\mathcal R},\hat{\mathcal D}\rangle-\hat\theta^2\langle\hat{\mathcal D},\mathcal A\hat{\mathcal D}\rangle=\mathcal L .
$$

It needs the residual after the first step only, not its optimal length. If $\mathcal P$ were $\mathcal A^{-1}$, $\mathcal L$ with $\hat\theta=1$ would be all that is left; if the first step leaves a part that $\mathcal P$ describes badly, $\mathcal L$ is too small. In the example above it is $\frac34$ of the remainder at the best $\hat\theta$. $\hat{\mathcal R}z$ needs $\mathcal Dz$ and $\mathcal D(\Pi Fz)$, so one vector of $\mathcal L$ costs about $2n_\tau$ times as much as $\mathcal D z$. But $\mathcal L$ is small, and a relative uncertainty of about 20 % from eight vectors is enough.

## Reference energies

These programs contain no gausslet. They give $E^{(2)}_{\rm ref}$ of [`GMP-EQ-013`](../../formulation/gausslet/gausslet-mp2.md#gmp-eq-013).

**GMP-TR-010.** *Atoms with occupied s orbitals.* Let $\psi_i=P_i(r)/(\sqrt{4\pi}\,r)$ and a virtual orbital $P_a(r)Y_{\ell m}/r$. In the multipole expansion of $1/r_{12}$ only the term $\ell$ connects $\psi_i\psi_a$ with $\psi_j\psi_b$, and both virtual orbitals have this $\ell$. The angular integrals give $1/(2\ell+1)$ for each of the $2\ell+1$ values of $m$, and the square of it times their number is $1/(2\ell+1)$:

<a id="gmp-eq-110"></a>
**Equation `GMP-EQ-110`**

$$
E^{(2)}=\sum_{\ell=0}^{\infty}\varepsilon_\ell,\quad
\varepsilon_\ell=\frac{1}{2\ell+1}\sum_{ij}\sum_{ab}\frac{\mathcal G^\ell_{ia,jb}\left(2\mathcal G^\ell_{ia,jb}-\mathcal G^\ell_{ib,ja}\right)}{\epsilon_i+\epsilon_j-\epsilon_a-\epsilon_b},\quad
\mathcal G^\ell_{ia,jb}=\iint P_iP_a(r)\frac{r_<^\ell}{r_>^{\ell+1}}P_jP_b(r')\,\mathrm{d}r\,\mathrm{d}r' .
$$

The radial functions are polynomials on finite elements. The Fock operator for $\ell$ has the exchange $\sum_j\mathcal G^\ell_{ja,jb}/(2\ell+1)$. $\mathcal G^\ell$ follows from a weak Poisson equation on the elements plus the solution $r^\ell$ of the homogeneous one, as in [`GRH-EQ-114`](gausslet-rhf.md#grh-eq-114).

**GMP-TR-011.** *Two nuclei.* Coordinates and notation as in [`GRH-EQ-112`](gausslet-rhf.md#grh-eq-112): $\xi,\eta$ with half the distance $\varrho_0=R/2$. A function with azimuthal number $m$ is $g(\xi,\eta)e^{\mathrm im\varphi}/\sqrt{2\pi}$, and after the integral over $\varphi$

<a id="gmp-eq-111"></a>
**Equation `GMP-EQ-111`**

$$
\begin{aligned}
\mathcal Q_m[g,g']&=\varrho_0\iint\left[(\xi^2-1)\partial_\xi g\,\partial_\xi g'+(1-\eta^2)\partial_\eta g\,\partial_\eta g'+m^2\left(\frac{1}{\xi^2-1}+\frac{1}{1-\eta^2}\right)gg'\right]\mathrm{d}\xi\,\mathrm{d}\eta,\\
\langle g|g'\rangle&=\varrho_0^3\iint(\xi^2-\eta^2)gg'\,\mathrm{d}\xi\,\mathrm{d}\eta,\qquad T=\tfrac12\mathcal Q_m,\qquad
V=-\varrho_0^2\iint\left[Z_A(\xi-\eta)+Z_B(\xi+\eta)\right]gg'\,\mathrm{d}\xi\,\mathrm{d}\eta .
\end{aligned}
$$

The functions are associated Legendre functions in $\eta$, for which the $\eta$ part of $\mathcal Q_m$ is diagonal with $\ell(\ell+1)$, times polynomials on finite elements in $\xi$, with the factor $\sqrt{\xi^2-1}$ for odd $m$ and the value zero at $\xi=1$ for $m\ge2$. The potential of the product $g_ig_ae^{\mathrm im\varphi}/(2\pi)$ solves $-\nabla^2U=4\pi\rho$. With $\beta_{f}^{ia}=\langle f|g_ig_a\rangle$ over the functions $f$ of a much longer domain:

<a id="gmp-eq-112"></a>
**Equation `GMP-EQ-112`**

$$
(ia|jb)_m=2\,\beta^{ia}\cdot\mathcal Q_m^{-1}\beta^{jb},\qquad
E^{(2)}=\sum_{m=-\infty}^{\infty}\sum_{ij}\sum_{ab}\frac{(ia|jb)_m\left[2(ia|jb)_m-(ib|ja)_m\right]}{\epsilon_i+\epsilon_j-\epsilon_a-\epsilon_b}.
$$

*Factor.* The amplitude of the density is $g_ig_a/(2\pi)$, so $U=(4\pi/2\pi)\mathcal Q_m^{-1}\beta$, and the integral over $\varphi$ of density times potential gives $2\pi\cdot\frac{1}{2\pi}\cdot2$. Virtual orbitals with $m$ and $-m$ are paired, and both signs give the same term. The Coulomb potential of the occupied orbitals uses the same formula with $m=0$; it falls as $1/\xi$, so the end of the domain must be very far (relative error of the repulsion about the inverse of the end).

**GMP-TR-012.** *Tail.* In both references the angular series is cut at $\ell\le L$. The terms of [`GMP-EQ-110`](#gmp-eq-110) fall as the inverse fourth power, which the cusp of the singlet pairs causes and the odd powers of the distance of the electrons continue. We **assume** an expansion in inverse powers:

<a id="gmp-eq-113"></a>
**Equation `GMP-EQ-113`**

$$
\varepsilon_\ell\approx\sum_{k=0}^{n-1}A_k\left(\ell+\tfrac12\right)^{-4-k},\qquad
E^{(2)}\approx E^{(2)}_L+\sum_{k=0}^{n-1}B_k\left(L+1\right)^{-3-k}.
$$

The first form is fitted to the last $n$ terms for atoms and summed; the second one is fitted to energies $E^{(2)}_L$ for two nuclei, where all $\ell\le L$ and $|m|\le L$ belong to one calculation. The spread for different $n$ and $L$ is the estimate of its error. It is not derived here, and the two references are compared with each other for He, which the second program treats with one charge zero.
