# Determinant configuration interaction: derivations

M7, independent derivation, reviewed and judged on 2026-12-19;
accepted by the owner on 2026-12-23.
See the [working notes](../../notes/ci/m7-ci-notes.md), the
[notation](../../formulation/notation.md#ci-notation), the
[normative results](../../formulation/ci/ci.md), the [design](../../design/ci.md)
and the [verification plan](../../verification/ci.md). External equation
numbers quoted below belong to their sources and are not MahoQC identifiers.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`DET-EQ-101`](#det-eq-101) | Creation and annihilation phases on canonical determinants | [`DET-EQ-001`](../../formulation/ci/ci.md#det-eq-001) |
| [`DET-EQ-102`](#det-eq-102) | Spin summation to the spin-free Hamiltonian | [`CI-EQ-003`](../../formulation/ci/ci.md#ci-eq-003) |
| [`DET-EQ-103`](#det-eq-103) | Determinant matrix elements with phases | [`DET-EQ-103`](#det-eq-103) |
| [`DET-EQ-104`](#det-eq-104) | Spin-string factorization and replacement phase | [`DET-EQ-002`](../../formulation/ci/ci.md#det-eq-002) |
| [`DET-EQ-105`](#det-eq-105) | Same-spin and opposite-spin parts of the Hamiltonian action | [`DET-EQ-003`](../../formulation/ci/ci.md#det-eq-003) |
| [`DET-EQ-106`](#det-eq-106) | Diagonal element in occupation numbers | [`DET-EQ-004`](../../formulation/ci/ci.md#det-eq-004) |
| [`DET-EQ-107`](#det-eq-107) | Abelian characters of determinants and block selection | [`DET-EQ-005`](../../formulation/ci/ci.md#det-eq-005) |
| [`SPN-EQ-101`](#spn-eq-101) | Spin operators and the string form of the total spin | [`SPN-EQ-001`](../../formulation/ci/ci.md#spn-eq-001) |
| [`SPN-EQ-102`](#spn-eq-102) | Configuration closure under the spin operators | [`SPN-EQ-002`](../../formulation/ci/ci.md#spn-eq-002) |
| [`SPN-EQ-103`](#spn-eq-103) | Determinant and multiplet counts of a configuration | [`SPN-EQ-002`](../../formulation/ci/ci.md#spn-eq-002) |
| [`SPN-EQ-104`](#spn-eq-104) | Ladder norms and degeneracy of projections | [`SPN-EQ-104`](#spn-eq-104) |
| [`SPN-EQ-105`](#spn-eq-105) | Ordered spin projector and its stage bound | [`SPN-EQ-003`](../../formulation/ci/ci.md#spn-eq-003) |
| [`SPN-EQ-106`](#spn-eq-106) | Spin flip of zero-projection coefficients | [`SPN-EQ-106`](#spn-eq-106) |
| [`CI-EQ-101`](#ci-eq-101) | Inactive folding from the determinant rules | [`CI-EQ-002`](../../formulation/ci/ci.md#ci-eq-002) |
| [`CI-EQ-102`](#ci-eq-102) | Class number operators under class rotations | [`CI-EQ-004`](../../formulation/ci/ci.md#ci-eq-004) |
| [`CI-EQ-103`](#ci-eq-103) | Excitation level from class occupations | [`CI-EQ-004`](../../formulation/ci/ci.md#ci-eq-004) |
| [`CI-EQ-109`](#ci-eq-109) | Spin content of the sector without excitation | [`CI-EQ-004`](../../formulation/ci/ci.md#ci-eq-004) |
| [`CI-EQ-110`](#ci-eq-110) | Determinants of the ROHF sector of level one at the reference projection | [`CI-EQ-004`](../../formulation/ci/ci.md#ci-eq-004) |
| [`CI-EQ-104`](#ci-eq-104) | Restricted Brillouin conditions | [`CI-EQ-104`](#ci-eq-104) |
| [`CI-EQ-105`](#ci-eq-105) | Spin-adapted closed-shell singles matrices | [`CI-EQ-105`](#ci-eq-105) |
| [`CI-EQ-106`](#ci-eq-106) | Minimal-basis two-electron cases | [`CI-EQ-106`](#ci-eq-106) |
| [`CI-EQ-107`](#ci-eq-107) | Truncated CI for noninteracting copies | [`CI-EQ-107`](#ci-eq-107) |
| [`CI-EQ-108`](#ci-eq-108) | Unique real integral quadruples | [`CI-EQ-007`](../../formulation/ci/ci.md#ci-eq-007) |
| [`DAV-EQ-101`](#dav-eq-101) | Residual bounds for a Ritz pair | [`DAV-EQ-001`](../../formulation/ci/ci.md#dav-eq-001) |
| [`DAV-EQ-102`](#dav-eq-102) | Preconditioned correction and spin preservation | [`DAV-EQ-002`](../../formulation/ci/ci.md#dav-eq-002) |
| [`DAV-EQ-103`](#dav-eq-103) | Spin-averaged diagonal | [`DAV-EQ-003`](../../formulation/ci/ci.md#dav-eq-003) |
| [`CI-EQ-111`](#ci-eq-111) | Exact joint resolution of an invariant cluster | [`CI-EQ-006`](../../formulation/ci/ci.md#ci-eq-006) |
| [`CI-EQ-112`](#ci-eq-112) | Antisymmetry of the rotation generators | [`CI-EQ-008`](../../formulation/ci/ci.md#ci-eq-008) |
| [`CI-EQ-113`](#ci-eq-113) | Derivative of the shell action | [`CI-EQ-008`](../../formulation/ci/ci.md#ci-eq-008) |
| [`CI-EQ-114`](#ci-eq-114) | Level structure of the generators | [`CI-EQ-009`](../../formulation/ci/ci.md#ci-eq-009) |
| [`CI-EQ-115`](#ci-eq-115) | Commutators of the many-electron generators | [`CI-EQ-010`](../../formulation/ci/ci.md#ci-eq-010) |
| [`CI-EQ-116`](#ci-eq-116) | Abelian label of the generator images | [`CI-EQ-010`](../../formulation/ci/ci.md#ci-eq-010) |
| [`CI-EQ-117`](#ci-eq-117) | Angular-momentum values and their integrality | [`CI-EQ-011`](../../formulation/ci/ci.md#ci-eq-011) |
| [`CI-EQ-118`](#ci-eq-118) | Second-order error of a commuting expectation value | [`CI-EQ-012`](../../formulation/ci/ci.md#ci-eq-012) |
| [`CI-EQ-119`](#ci-eq-119) | Restriction of angular-momentum species to frame-sign groups | [`CI-EQ-012`](../../formulation/ci/ci.md#ci-eq-012) |

<a id="assumptions"></a>
## Assumptions

**CI-AS-001.** Clamped nuclei and the nonrelativistic, spin-free electronic
Hamiltonian of [M3](../../formulation/scf/hartree-fock.md#scf-eq-001), written
in the real orthonormal spatial orbitals $\psi_p$ of a converged M3 RHF or
ROHF solution in the [retained span](../../formulation/scf/hartree-fock.md#scf-eq-002).
Both spins use the same spatial orbitals ([`NOT-EQ-006`](../../formulation/notation.md#not-eq-006)).
Integrals are in [chemists' order](../../formulation/notation.md#not-eq-007).
Where a step uses the reality of the orbitals this is stated, together with
what changes for complex orbitals.

**CI-AS-002.** The Abelian group $\mathcal H$ used for blocking has only
one-dimensional real irreducible representations with characters $\pm1$,
and every orbital is an eigenfunction of every operation of $\mathcal H$.

## Determinant phases and matrix elements

Order the spin orbitals once: all alpha spin orbitals before all beta spin
orbitals, and within one spin by increasing spatial index. A determinant
$|\Theta\rangle$ with occupied spin orbitals $P_1<\cdots<P_N$ is
$a_{P_1}^{\dagger}\cdots a_{P_N}^{\dagger}|\mathrm{vac}\rangle$. Moving an
operator for spin orbital $P$ to its canonical slot passes every occupied
spin orbital before $P$, each anticommutation ([`NOT-EQ-008`](../../formulation/notation.md#not-eq-008))
contributing $-1$. With $\nu_P(\Theta)$ the number of occupied spin
orbitals of $\Theta$ that precede $P$,

<a id="det-eq-101"></a>
**Equation `DET-EQ-101`**

$$
a_P^{\dagger}|\Theta\rangle=(1-n_P)(-1)^{\nu_P(\Theta)}|\Theta\cup P\rangle,\qquad
a_P|\Theta\rangle=n_P(-1)^{\nu_P(\Theta)}|\Theta\setminus P\rangle .
$$

Here $n_P\in\{0,1\}$ is the occupation of $P$ in $\Theta$. Compare
[MEST](../../references/bibliography.md#helgaker-jorgensen-olsen-mest)
(1.2.1)–(1.2.3) and (1.2.16).

Integrate spin in the spin-orbital Hamiltonian with [physicists' brackets](../../formulation/notation.md#not-eq-014):
$h_{p\sigma,q\tau}=\delta_{\sigma\tau}h_{pq}$ and
$\langle p\sigma\,q\tau|r\sigma'\,s\tau'\rangle=\delta_{\sigma\sigma'}\delta_{\tau\tau'}(pr|qs)$
by [`NOT-EQ-016`](../../formulation/notation.md#not-eq-016). Relabel the two-body
sum so that electron one carries $p,q$ and electron two $r,s$, and use
$a_P^{\dagger}a_R^{\dagger}a_Sa_Q=a_P^{\dagger}a_Qa_R^{\dagger}a_S-\delta_{QR}a_P^{\dagger}a_S$,
which follows from one anticommutation. Summing over $\sigma,\tau$ with
$\hat E_{pq}\equiv\sum_{\sigma}a_{p\sigma}^{\dagger}a_{q\sigma}$ gives

<a id="det-eq-102"></a>
**Equation `DET-EQ-102`**

$$
\hat H_{\mathrm{el}}=\sum_{pq}h_{pq}\hat E_{pq}
+\frac12\sum_{pqrs}(pq|rs)\left(\hat E_{pq}\hat E_{rs}-\delta_{qr}\hat E_{ps}\right).
$$

This agrees with [MEST](../../references/bibliography.md#helgaker-jorgensen-olsen-mest)
(11.7.1)–(11.7.2), where the two-electron integral is in the same order.
Nothing here uses reality; for complex orbitals $h_{pq}$ and $(pq|rs)$ carry
the conjugation of [`NOT-EQ-007`](../../formulation/notation.md#not-eq-007).

Matrix elements follow from [`DET-EQ-101`](#det-eq-101) in the spin-orbital
form $\hat H_{\mathrm{el}}=\sum h_{PQ}a_P^{\dagger}a_Q+\tfrac14\sum\langle PQ\Vert RS\rangle a_P^{\dagger}a_Q^{\dagger}a_Sa_R$.
Take $P,Q$ occupied and distinct, $R,S$ unoccupied and distinct, and $T$
running over the occupied spin orbitals of $\Theta$. Projecting
$a_P^{\dagger}a_R\hat H_{\mathrm{el}}|\Theta\rangle$ onto $\Theta$ (the adjoint
of the excitation acts to the left of the Hamiltonian), the one-body
term contributes only with the pair $(R,P)$; the two-body term needs one
created and one destroyed common spin orbital, and its four index orders
cancel the quarter. For a double replacement only the four orders of
$(R,S)$ and $(P,Q)$ survive. Hence

<a id="det-eq-103"></a>
**Equation `DET-EQ-103`**

$$
\begin{aligned}
\langle\Theta|\hat H_{\mathrm{el}}|\Theta\rangle&=\sum_{T}h_{TT}+\frac12\sum_{T}\sum_{T'}\langle TT'\Vert TT'\rangle,\\
\langle\Theta|a_P^{\dagger}a_R\hat H_{\mathrm{el}}|\Theta\rangle&=h_{RP}+\sum_{T}\langle RT\Vert PT\rangle,\\
\langle\Theta|a_P^{\dagger}a_Q^{\dagger}a_Sa_R\hat H_{\mathrm{el}}|\Theta\rangle&=\langle RS\Vert PQ\rangle .
\end{aligned}
$$

All other matrix elements vanish, and the term $T=P$ in the second line is
zero. The left-hand bras are the replaced determinants including their
phases from [`DET-EQ-101`](#det-eq-101); this is how a verifier attaches the
sign of a canonical determinant. The same rules appear in
[Loos (2026)](../../references/bibliography.md#loos-2026), (1.204)–(1.231),
with lower-case spin-orbital labels. For comparison (AI second reading on
page images, 2026-12-19, see the [notes](../../notes/ci/m7-ci-notes.md#second-reading)):
[Slater (1929)](../../references/bibliography.md#slater-1929), pp. 1305–1307
and 1310, gives only the diagonal element, as one-electron terms plus
direct minus exchange terms over pairs with exchange for parallel spins
only, which is the first line; [Condon (1930)](../../references/bibliography.md#condon-1930),
pp. 1129–1131, rules (a)–(g), gives the elements between sets differing in
one or two spin orbitals. Condon prints a factor 2 before the replacement
elements, consistent with his pair sum $\sum_{12}$ read as a sum over ordered
pairs, and writes the replaced set in the position of the one it replaces,
so no permutation phase appears; with the phase of [`DET-EQ-101`](#det-eq-101)
the lines above agree with his rules.

## Spin strings

Collect the occupied alpha spatial orbitals of a determinant as the
**alpha string** $I_{\alpha}$ and the beta ones as $I_{\beta}$, each written
in increasing order. With all alpha spin orbitals first,
$|I_{\alpha}I_{\beta}\rangle=\hat\alpha_{I_{\alpha}}^{\dagger}\hat\beta_{I_{\beta}}^{\dagger}|\mathrm{vac}\rangle$,
as in [MEST](../../references/bibliography.md#helgaker-jorgensen-olsen-mest) (11.6.3).
A product of two fermion operators commutes with any single creation
operator of another spin orbital, so $\hat E^{\beta}_{pq}=a_{p\beta}^{\dagger}a_{q\beta}$
passes the alpha string without a sign, and $\hat E^{\alpha}_{pq}$ never
reaches the beta string. For $p\ne q$, $q\in J$, $p\notin J$, apply
[`DET-EQ-101`](#det-eq-101) twice inside one string $J$: the annihilation
counts the string members below $q$, the creation those below $p$ after
removing $q$. The members below the lower of $p,q$ are counted twice, so

<a id="det-eq-104"></a>
**Equation `DET-EQ-104`**

$$
\hat E^{\sigma}_{pq}|J_{\sigma}\rangle=(-1)^{\left|J_{\sigma}\cap(\min(p,q),\max(p,q))\right|}\,|(J_{\sigma}\setminus\{q\})\cup\{p\}\rangle,\qquad
\hat E^{\sigma}_{pp}|J_{\sigma}\rangle=n_{p}(J_{\sigma})|J_{\sigma}\rangle .
$$

The open interval excludes $p$ and $q$. The string matrix element on the
full determinant is this string factor times a Kronecker delta in the other
string.

Write $\hat E_{pq}=\hat E^{\alpha}_{pq}+\hat E^{\beta}_{pq}$ in
[`DET-EQ-102`](#det-eq-102). The mixed products $\hat E^{\alpha}_{pq}\hat E^{\beta}_{rs}$
and $\hat E^{\beta}_{pq}\hat E^{\alpha}_{rs}$ commute, and $(pq|rs)=(rs|pq)$
lets the two orders be combined into one term without the half. Collect
the contraction term into the one-body integrals,

<a id="det-eq-105"></a>
**Equation `DET-EQ-105`**

$$
\begin{aligned}
\hat H&=E_0+\sum_{\sigma}\Big[\sum_{pq}h^{\mathrm{eff}}_{pq}\hat E^{\sigma}_{pq}
+\frac12\sum_{pqrs}(pq|rs)\hat E^{\sigma}_{pq}\hat E^{\sigma}_{rs}\Big]
+\sum_{pqrs}(pq|rs)\hat E^{\alpha}_{pq}\hat E^{\beta}_{rs},\\
h^{\mathrm{eff}}_{pq}&=h_{pq}-\frac12\sum_{r}(pr|rq),\\
\sum_{pq}h^{\mathrm{eff}}_{pq}\hat E^{\sigma}_{pq}+\frac12\sum_{pqrs}(pq|rs)\hat E^{\sigma}_{pq}\hat E^{\sigma}_{rs}
&=\sum_{pq}h_{pq}\hat E^{\sigma}_{pq}+\sum_{p<r}\sum_{q<s}\left[(pq|rs)-(ps|rq)\right]a_{p\sigma}^{\dagger}a_{r\sigma}^{\dagger}a_{s\sigma}a_{q\sigma}.
\end{aligned}
$$

$E_0$ is any scalar added to the Hamiltonian. The last line follows from
$\hat E^{\sigma}_{pq}\hat E^{\sigma}_{rs}=\delta_{qr}\hat E^{\sigma}_{ps}+a_{p\sigma}^{\dagger}a_{r\sigma}^{\dagger}a_{s\sigma}a_{q\sigma}$
and from grouping the four orders of each ordered pair of creators and of
annihilators, using $(pq|rs)=(rs|pq)$ and $(rq|ps)=(ps|rq)$, which hold for
complex orbitals as well. In that form a same-spin term connects two strings
directly, without an intermediate string that might lie outside a truncated
space. The derivation of the effective one-body integrals matches [MEST](../../references/bibliography.md#helgaker-jorgensen-olsen-mest)
(11.8.7)–(11.8.8) and the three-part split matches (11.8.29)–(11.8.32).
The same-spin parts act inside one string space and leave the other string
untouched; the mixed part is one replacement in each string.
[Olsen et al. (1988)](../../references/bibliography.md#olsen-1988), p. 2187,
(6) and (9a)–(9c), and [Roos et al. (1980)](../../references/bibliography.md#roos-taylor-siegbahn-1980),
p. 159, (3), write the same spin-free Hamiltonian, and Olsen et al. split
its action into the same three parts with the same effective one-electron
integrals and no half on the mixed part; their same-spin parts are written
as products of two string replacements. [Knowles and Handy (1984)](../../references/bibliography.md#knowles-handy-1984),
pp. 316–318, also insert intermediate determinants between two replacements
and restrict that scheme to complete spaces. Olsen et al., p. 2189,
(27)–(29), avoid intermediate strings outside a restricted space by an
orbital ordering and a modified one-electron matrix; the normal-ordered
last line above reaches the same goal without an ordering and was derived
independently of their construction.

The diagonal follows from the first line of [`DET-EQ-103`](#det-eq-103).
With spatial occupations $n_p=n_{p\alpha}+n_{p\beta}$, the Coulomb part sums
over both spin labels and the exchange part only over equal spins; the
terms with $T=T'$ cancel automatically. Adding a scalar $E_0$,

<a id="det-eq-106"></a>
**Equation `DET-EQ-106`**

$$
H_{\Theta\Theta}=E_0+\sum_{p}n_ph_{pp}+\frac12\sum_{pq}n_pn_q(pp|qq)
-\frac12\sum_{\sigma}\sum_{pq}n_{p\sigma}n_{q\sigma}(pq|qp).
$$

## Abelian blocking

Let $R$ be an operation of $\mathcal H$ under [CI-AS-002](#assumptions) and
$\chi^{[\Gamma_p]}(R)=\pm1$ the character of orbital $\psi_p$. A spatial
operation acts on every electron coordinate and leaves spin alone, so each
occupied spin orbital of a determinant is multiplied by its character. A
doubly occupied orbital contributes its character squared, which is one.
Because $\hat H$ commutes with $R$, inserting $R^{-1}R$ around it gives the
second relation; the third is the same argument for the integral itself:

<a id="det-eq-107"></a>
**Equation `DET-EQ-107`**

$$
R|I_{\alpha}I_{\beta}\rangle=\prod_{p\in I_{\alpha}}\chi^{[\Gamma_p]}(R)\prod_{q\in I_{\beta}}\chi^{[\Gamma_q]}(R)\,|I_{\alpha}I_{\beta}\rangle,\qquad
\Gamma_{\Theta}\ne\Gamma_{\Theta'}\Rightarrow\langle\Theta|\hat H|\Theta'\rangle=0,\qquad
\Gamma_p\otimes\Gamma_q\otimes\Gamma_r\otimes\Gamma_s\ne A\Rightarrow(pq|rs)=0 .
$$

$\Gamma_{\Theta}$ is the representation with these products as characters,
and $A$ the totally symmetric one. The label of a determinant is the
product of the string labels, and a string label is the product of its
orbital labels. Repeated orbitals in different strings combine to $A$.

## Spin

The spin operators in the orbital basis are
$\hat{\mathcal S}_z=\tfrac12\sum_p(n_{p\alpha}-n_{p\beta})$,
$\hat{\mathcal S}_+=\sum_pa_{p\alpha}^{\dagger}a_{p\beta}$ and
$\hat{\mathcal S}_-=\hat{\mathcal S}_+^{\dagger}$, as in
[MEST](../../references/bibliography.md#helgaker-jorgensen-olsen-mest) (2.2.28)–(2.2.31),
and $\hat{\mathcal S}^2=\hat{\mathcal S}_-\hat{\mathcal S}_++\hat{\mathcal S}_z(\hat{\mathcal S}_z+1)$
is the identity (2.2.38). Expand $\hat{\mathcal S}_-\hat{\mathcal S}_+=\sum_{pq}a_{p\beta}^{\dagger}a_{p\alpha}a_{q\alpha}^{\dagger}a_{q\beta}$.
Replace $a_{p\alpha}a_{q\alpha}^{\dagger}=\delta_{pq}-a_{q\alpha}^{\dagger}a_{p\alpha}$:
the delta term is the beta number operator $\hat N_{\beta}$. In the other term
exchange $a_{p\beta}^{\dagger}$ with $a_{q\alpha}^{\dagger}$ and then with
$a_{p\alpha}$, two sign changes. On a space of fixed $\mathcal M_S$,

<a id="spn-eq-101"></a>
**Equation `SPN-EQ-101`**

$$
\hat{\mathcal S}^2=\hat N_{\beta}+\mathcal M_S(\mathcal M_S+1)-\sum_{pq}\hat E^{\alpha}_{qp}\hat E^{\beta}_{pq}.
$$

The last term is the opposite-spin part of [`DET-EQ-105`](#det-eq-105) with
each integral $(ab|cd)$ replaced by $-\delta_{ad}\delta_{bc}$, so it uses the
same string replacement lists. Its diagonal part $-\sum_pn_{p\alpha}n_{p\beta}$
removes the doubly occupied orbitals from $\hat N_{\beta}$.

A **configuration** $\Phi$ is a list of spatial occupations $n_p\in\{0,1,2\}$.
Every term of $\hat{\mathcal S}_{\pm}$ moves one electron between the two
spin orbitals of one spatial orbital, so it preserves $n_p$ for all $p$;
$\hat{\mathcal S}_z$ is diagonal. Let $\mathcal F_{\Phi}(\mathcal M)$ be the
span of the determinants of $\Phi$ with projection $\mathcal M$. Then

<a id="spn-eq-102"></a>
**Equation `SPN-EQ-102`**

$$
\hat{\mathcal S}_{\pm}\mathcal F_{\Phi}(\mathcal M)\subseteq\mathcal F_{\Phi}(\mathcal M\pm1),\qquad
\hat{\mathcal S}^2\mathcal F_{\Phi}(\mathcal M)\subseteq\mathcal F_{\Phi}(\mathcal M).
$$

Consequently any space that is a direct sum of whole spaces
$\mathcal F_{\Phi}(\mathcal M)$ is invariant under $\hat{\mathcal S}^2$; we call
it **spin complete**. A space selected by a property of each spatial
occupation list, never by the spin labels, is spin complete.

In a configuration with $k$ singly occupied orbitals and $d$ doubly
occupied ones, a determinant of projection $\mathcal M$ puts
$a=k/2+\mathcal M$ of the open-shell electrons in alpha spin orbitals.
Every total spin $\mathcal S'\ge|\mathcal M|$ in $\mathcal F_{\Phi}(\mathcal M)$
occurs once per multiplet, so the multiplet count is the difference of two
consecutive projection counts:

<a id="spn-eq-103"></a>
**Equation `SPN-EQ-103`**

$$
\dim\mathcal F_{\Phi}(\mathcal M)=\binom{k}{k/2+\mathcal M},\qquad
f(k,\mathcal S)=\binom{k}{k/2-\mathcal S}-\binom{k}{k/2-\mathcal S-1},\qquad 0\le\mathcal S\le k/2 .
$$

A binomial with a negative lower entry is zero, and $k/2-\mathcal S$ must be
a nonnegative integer. Spatial operations, and hence the Abelian labels of
[`DET-EQ-107`](#det-eq-107), depend only on $\Phi$. The dimension of the
spin-$\mathcal S$ part of a spin-complete block of label $\Gamma$ is the sum of
$f(k_{\Phi},\mathcal S)$ over its configurations of label $\Gamma$, for every
admissible $\mathcal M$ with $|\mathcal M|\le\mathcal S$.

The spin-free Hamiltonian commutes with $\hat{\mathcal S}_{\pm}$ and
$\hat{\mathcal S}_z$. For an eigenvector of $\hat{\mathcal S}^2$ with
quantum numbers $\mathcal S,\mathcal M$, using
$\hat{\mathcal S}_+^{\dagger}=\hat{\mathcal S}_-$ and the identity above,

<a id="spn-eq-104"></a>
**Equation `SPN-EQ-104`**

$$
\left\|\hat{\mathcal S}_+\Psi\right\|^2=\langle\Psi|\hat{\mathcal S}^2-\hat{\mathcal S}_z(\hat{\mathcal S}_z+1)|\Psi\rangle=\mathcal S(\mathcal S+1)-\mathcal M(\mathcal M+1).
$$

For $\mathcal M<\mathcal S$ the raised vector is nonzero, lies in the same
configurations by [`SPN-EQ-102`](#spn-eq-102), and has the same energy.
Lowering is analogous. In a spin-complete space built from one
configuration set for every projection, each spin-$\mathcal S$ level therefore
appears with the same energy for every $|\mathcal M|\le\mathcal S$.

Let $\Sigma$ be the set of total spins present: $|\mathcal M_S|\le\mathcal S'\le\mathcal S_{\max}$,
$\mathcal S'-\mathcal M_S$ an integer, with $\mathcal S_{\max}$ half the largest
number of open shells in the space. The spectral projector onto spin
$\mathcal S$ is the product of the factors below for $\mathcal S'\in\Sigma\setminus\{\mathcal S\}$.
Apply the factors with $\mathcal S'>\mathcal S$ in decreasing $\mathcal S'$.
On a component of spin $\mathcal S''$ still present when the factor for
$\mathcal S'$ is applied ($\mathcal S\le\mathcal S''<\mathcal S'$, larger values
having been removed earlier) the factor multiplies by $m$:

<a id="spn-eq-105"></a>
**Equation `SPN-EQ-105`**

$$
\mathcal P_{\mathcal S}=\prod_{\mathcal S'\in\Sigma\setminus\{\mathcal S\}}\frac{\hat{\mathcal S}^2-\mathcal S'(\mathcal S'+1)}{\mathcal S(\mathcal S+1)-\mathcal S'(\mathcal S'+1)},\qquad
m=\frac{\mathcal S'(\mathcal S'+1)-\mathcal S''(\mathcal S''+1)}{\mathcal S'(\mathcal S'+1)-\mathcal S(\mathcal S+1)}\in(0,1].
$$

The target component is multiplied by exactly one and every other surviving
component by a number in $(0,1)$, so no intermediate stage grows a vector.
When $\mathcal M_S=\mathcal S$ there is no spin below $\mathcal S$ and this
ordering covers the whole product. For $|\mathcal M_S|<\mathcal S$ an upper
factor multiplies a component of spin $\mathcal S''<\mathcal S$ by the same
expression $m$, which then exceeds one; the growth is bounded by the product
of these factors at the smallest spin of $\Sigma$.
The factors with $\mathcal S'<\mathcal S$ are applied afterwards in increasing
$\mathcal S'$, when no component above $\mathcal S$ remains, and are then
contractions on the surviving components by the mirror argument. This is a
numerical ordering, not a change of the projector. The product form is the
spectral projector of a diagonalizable operator. [Löwdin (1955)](../../references/bibliography.md#lowdin-1955),
p. 1509, (3)–(6), gives this product for a general operator with a finite
set of eigenvalues and shows idempotence, and p. 1510, (7), the spin case
with the product over every spin $k\ne l$ from $0$ or $\tfrac12$ to $N/2$.
Factors for spins absent from the space do not change the operator, so the
product over $\Sigma$ is the same projector; the stage ordering and its
bound are MahoQC's and are not in that paper. [Roos (1972)](../../references/bibliography.md#roos-1972),
p. 154, (4), uses the singlet case of the same product.

For $N_{\alpha}=N_{\beta}=n$ and a space mapped onto itself by exchanging
the alpha and beta strings, define the flip $\hat U$ by
$\hat Ua_{p\alpha}^{\dagger}\hat U^{-1}=a_{p\beta}^{\dagger}$,
$\hat Ua_{p\beta}^{\dagger}\hat U^{-1}=a_{p\alpha}^{\dagger}$, $\hat U|\mathrm{vac}\rangle=|\mathrm{vac}\rangle$.
Reordering the flipped product gives $\hat U|I_{\alpha}J_{\beta}\rangle=(-1)^{n^2}|J_{\alpha}I_{\beta}\rangle$.
For one electron the flip is $-\mathrm i\exp(\mathrm i\pi\hat s_x)$, so on $N=2n$
electrons $\hat U=(-1)^n\exp(\mathrm i\pi\hat{\mathcal S}_x)$. A rotation by
$\pi$ about $x$ maps a state with $\mathcal M=0$ to itself times the Wigner
element $d^{\mathcal S}_{00}(\pi)=(-1)^{\mathcal S}$, where $\mathrm i$ is the
imaginary unit. Comparing coefficients of $\hat U\Psi=(-1)^{n+\mathcal S}\Psi$,

<a id="spn-eq-106"></a>
**Equation `SPN-EQ-106`**

$$
c_{J_{\alpha}I_{\beta}}=(-1)^{\mathcal S}c_{I_{\alpha}J_{\beta}}\qquad(N_{\alpha}=N_{\beta},\ \mathcal M_S=0).
$$

This agrees with [MEST](../../references/bibliography.md#helgaker-jorgensen-olsen-mest)
(11.8.59)–(11.8.65), where the spin-flip operator is introduced and the
relation itself is (11.8.65), for the same string order, and with
[Olsen et al. (1988)](../../references/bibliography.md#olsen-1988), p. 2187,
(10)–(13), whose flip operator carries a factor $\mathrm i$ per electron and
gives the same coefficient relation. It is used only as a check; MahoQC
does not reduce the coefficient set by it.

## Inactive orbitals

Partition the orbitals into an inactive set $\mathcal I$, always doubly
occupied, the active set $\mathcal A$ and the secondary orbitals, always
empty. Every determinant of the space contains all inactive spin orbitals.
In [`DET-EQ-103`](#det-eq-103) split each sum over occupied spin orbitals
$T$ into inactive and active ones. Inactive–inactive terms are the same for
every determinant; the inactive–active part of the diagonal and of the
single replacement adds, for each inactive spatial orbital $i$ and either
spin, a Coulomb term and for equal spin an exchange term. Double
replacements between two allowed determinants never touch an inactive
orbital. Spin integration as before gives, for any orbitals $p,q$,

<a id="ci-eq-101"></a>
**Equation `CI-EQ-101`**

$$
F^{\mathcal I}_{pq}=h_{pq}+\sum_{i\in\mathcal I}\left[2(pq|ii)-(pi|iq)\right],\qquad
E_{\mathcal I}=\sum_{i\in\mathcal I}\left(h_{ii}+F^{\mathcal I}_{ii}\right),
$$

so the Hamiltonian projected onto the space is [`DET-EQ-102`](#det-eq-102)
over active indices with $h$ replaced by $F^{\mathcal I}$ plus the constant
$E_{\mathcal I}$. Adding the nuclear repulsion gives $E_{\mathrm{core}}$.
These are the inactive Fock matrix of
[MEST](../../references/bibliography.md#helgaker-jorgensen-olsen-mest) (10.8.28),
repeated as (12.5.12) on p. 622, and the inactive energy of MEST (12.5.16)
on p. 623. [Knowles and Handy (1989)](../../references/bibliography.md#knowles-1989),
p. 81, illustrate core Fock replacement and document a scalar separately.
Its decomposition and nuclear contribution here come from
[`CI-EQ-101`](#ci-eq-101) and [`CI-EQ-002`](../../formulation/ci/ci.md#ci-eq-002). A frozen core in CIS, CISD or full CI is
exactly such an inactive set. [Roos et al. (1980)](../../references/bibliography.md#roos-taylor-siegbahn-1980),
p. 163, (21a), give the same inactive Fock matrix, and pp. 158 and 160
define the complete active space: inactive orbitals doubly occupied in
every configuration and all distributions of the active electrons over
the active orbitals, with the energy invariant under rotations within the
inactive and within the active orbitals. Their expansion uses
spin-adapted functions of one total spin; MahoQC uses all determinants of
one projection and selects the spin afterwards. Freezing is a restriction of the determinant
space, not a change of orbitals.

Clarified in implementation (M7 part A): the folded operator acts on the
active determinants of [`DET-EQ-001`](../../formulation/ci/ci.md#det-eq-001)
with the inactive creation operators standing to their left in one fixed
order for all determinants. If instead every determinant is written in the
global order of [`DET-EQ-101`](#det-eq-101) over all orbitals, its phase
relative to that convention depends on how many active electrons precede
each inactive orbital, so when inactive and active orbitals interleave the
matrix elements agree with the folded operator only up to a diagonal change
of sign; the spectrum is the same. CI-TR-001 checks the stated convention.

## Classes, sectors and excitation level

For a truncated model, split the active orbitals of a restricted reference
into closed $\mathcal A_{\mathrm c}$ (doubly occupied), open
$\mathcal A_{\mathrm o}$ (singly occupied, alpha in the reference) and
virtual $\mathcal A_{\mathrm v}$. A rotation $U$ that mixes orbitals only
within one class $X$ defines new operators
$b_{p\sigma}^{\dagger}=\sum_{q\in X}a_{q\sigma}^{\dagger}U_{qp}$. Orthogonality of
$U$ leaves each class number operator unchanged:

<a id="ci-eq-102"></a>
**Equation `CI-EQ-102`**

$$
\hat N_X^{\sigma}\equiv\sum_{p\in X}a_{p\sigma}^{\dagger}a_{p\sigma}=\sum_{p\in X}b_{p\sigma}^{\dagger}b_{p\sigma},\qquad
X\in\{\mathcal A_{\mathrm c},\mathcal A_{\mathrm o},\mathcal A_{\mathrm v}\}.
$$

A **sector** is a joint eigenspace of the six operators $\hat N_X^{\sigma}$.
Sectors are therefore invariant under class rotations. The Hamiltonian is
one operator whatever orbital basis expresses it, and its restriction to an
invariant subspace does not depend on the determinants chosen to span that
subspace; CI energies in a union of sectors are therefore unchanged by class
rotations. The same argument covers rotations within the inactive and within
the active orbitals for CASCI and full CI. This argument concerns the
unblocked space; within a label block take symmetry-compatible rotations.

A single sector need not be spin complete. At $\mathcal M_S=0$, exchange
opposite spins on two singly occupied orbitals in different classes. This
changes the spin-resolved class counts but not the configuration or its
label. The unions selected by $\hat N_X\equiv\hat N_X^{\alpha}+\hat N_X^{\beta}$
and global $\hat N^{\sigma}$ retain every such assignment. They are spin
complete: $\hat{\mathcal S}^2$ acts within each configuration at fixed
projection. By contrast a count of doubly
occupied open orbitals, $\sum_{p\in\mathcal A_{\mathrm o}}n_{p\alpha}n_{p\beta}$,
is spin complete but is not invariant under rotations among open orbitals;
the [drafting checks](../../notes/ci/m7-ci-notes.md#checks-made-while-drafting)
show a spectrum change when such a space is used.

With $h_{\mathrm c}=2|\mathcal A_{\mathrm c}|-n_{\mathrm c}$ holes in the closed
class and $n_{\mathrm o}$, $n_{\mathrm v}$ electrons in the open and virtual
classes, conservation of the active electron number gives the first
relation. The number of electrons above their reference class, summed over
classes, is the excitation level $L$:

<a id="ci-eq-103"></a>
**Equation `CI-EQ-103`**

$$
h_{\mathrm c}-n_{\mathrm v}=n_{\mathrm o}-|\mathcal A_{\mathrm o}|,\qquad
L\equiv n_{\mathrm v}+\max\!\left(0,n_{\mathrm o}-|\mathcal A_{\mathrm o}|\right)=\max\!\left(h_{\mathrm c},n_{\mathrm v}\right).
$$

For a closed-shell reference ($\mathcal A_{\mathrm o}$ empty) $L=h_{\mathrm c}=n_{\mathrm v}$
is the number of electrons in virtual orbitals, which equals the number of
replaced spin orbitals of every determinant; truncation by $L$ is then the
ordinary determinant truncation. For a high-spin open-shell reference,
$L$ never exceeds the spin-orbital replacement rank of a determinant and can
be lower: in a doublet, one closed hole, one virtual electron and a flipped
open electron is a spin-orbital double with $L=1$. The condition
$L\le k$ means at most $k$ holes in $\mathcal A_{\mathrm c}$ and at most $k$
electrons in $\mathcal A_{\mathrm v}$, with free occupation of
$\mathcal A_{\mathrm o}$; this is the restricted active space construction of
[MEST](../../references/bibliography.md#helgaker-jorgensen-olsen-mest),
section 11.1.3, applied with the reference classes, and of
[Olsen et al. (1988)](../../references/bibliography.md#olsen-1988), pp. 2185
and 2189, with their subspaces I, II and III taken as the closed, open and
virtual classes (a minimum of $2|\mathcal A_{\mathrm c}|-k$ electrons in I and a
maximum of $k$ in III). In [`CI-EQ-004`](../../formulation/ci/ci.md#ci-eq-004) only
reference-spin CIS excludes $L=0$ and thus differs from this capped space;
other CIS targets admit both levels zero and one ([`CI-EQ-109`](#ci-eq-109)).

**Sector without excitation.** Let $k=|\mathcal A_{\mathrm o}|$, so that
$\mathcal S_{\mathrm{ref}}=k/2$ for a high-spin ROHF reference and $k=0$ for
RHF. $L=0$ means $h_{\mathrm c}=n_{\mathrm v}=0$, and then
$n_{\mathrm o}=k$ by [`CI-EQ-103`](#ci-eq-103): the closed orbitals are doubly
occupied, the virtual ones empty, and the $k$ open-shell electrons occupy
the $k$ open orbitals in any way. A configuration of this sector has $j$
doubly occupied, $j$ empty and $k-2j$ singly occupied open orbitals, and
there are $k!/((j!)^2(k-2j)!)$ such configurations. By
[`SPN-EQ-103`](#spn-eq-103) each contributes $f(k-2j,\mathcal S)$ states of
spin $\mathcal S$, summed here over all labels:

<a id="ci-eq-109"></a>
**Equation `CI-EQ-109`**

$$
d_{\mathcal S}(\mathcal D_{L=0})=\sum_{j=0}^{\lfloor k/2\rfloor}\frac{k!}{(j!)^2(k-2j)!}f(k-2j,\mathcal S),\qquad
d_{\mathcal S_{\mathrm{ref}}}(\mathcal D_{L=0})=1 .
$$

The second relation holds because $f(k-2j,k/2)$ vanishes unless $j=0$ and
$f(k,k/2)=1$; the one spin-$\mathcal S_{\mathrm{ref}}$ state is the reference
multiplet, whose component at the reference projection is the reference
determinant and whose other components lie in the same configuration by
[`SPN-EQ-102`](#spn-eq-102). For RHF ($k=0$) the sector is the closed-shell
reference alone, a singlet. For ROHF it also holds every lower-spin
rearrangement of the open shell: for $k=2$ at $\mathcal M_S=0$ three
singlets (the open-shell singlet and the two closed-shell occupations) and
the triplet component of the reference; for $k=3$ at $2\mathcal M_S=1$ eight
doublets (two from the singly occupied configuration, one from each of the
six configurations with one doubly occupied and one empty open orbital) and
the quartet component. Consequently the span of the sectors with $L\le1$
with the reference multiplet removed has, for $\mathcal S=\mathcal S_{\mathrm{ref}}$,
the spin-$\mathcal S$ states of the sector $L=1$, and for
$\mathcal S\ne\mathcal S_{\mathrm{ref}}$ those of $L\le1$; this is the CIS rule
of [`CI-EQ-004`](../../formulation/ci/ci.md#ci-eq-004). For RHF and every
$\mathcal S$ it gives the ordinary determinant CIS, because $L$ equals the
replacement rank and the only extra state of $L\le1$ is the singlet
reference.

**ROHF sector of level one.** Take $\mathcal M_S=\mathcal S_{\mathrm{ref}}=k/2$
and the default projection of the open shells (all alpha). The sector
pairs with $L=1$ are $(h_{\mathrm c},n_{\mathrm v})=(1,0)$, $(0,1)$ and
$(1,1)$, with $n_{\mathrm o}=k+1$, $k-1$ and $k$. A configuration with $u$
singly occupied orbitals has a determinant of projection $k/2$ only if
$u\ge k$, and then $(u+k)/2$ of its unpaired electrons are alpha. For
$(1,0)$ the closed hole and $k-1$ open singles give $u=k$, all alpha: the
replacement $c_{\beta}\to o_{\beta}$. For $(0,1)$ only the configuration with
one empty open orbital reaches $u=k$: $o_{\alpha}\to v_{\alpha}$. For $(1,1)$
with all open orbitals singly occupied $u=k+2$ and exactly one unpaired
electron is beta; placing it on $c$, $v$ or one open orbital gives
$c_{\alpha}\to v_{\alpha}$, $c_{\beta}\to v_{\beta}$ or the rank-two determinant
$c_{\beta}\to o_{\beta}$, $o_{\alpha}\to v_{\alpha}$ for the same $o$. With one
open orbital doubly occupied and one empty, $u=k$ and every unpaired
electron is alpha: $c_{\beta}\to o_{1\beta}$, $o_{2\alpha}\to v_{\alpha}$ with
$o_1\ne o_2$ the two open orbitals concerned. Fewer singly occupied orbitals
give no determinant of this projection. With
$n_{\mathrm C}=|\mathcal A_{\mathrm c}|$ and $n_{\mathrm V}=|\mathcal A_{\mathrm v}|$ orbitals
in the closed and virtual classes:

<a id="ci-eq-110"></a>
**Equation `CI-EQ-110`**

$$
\begin{aligned}
\mathcal D_{L=1}\big|_{\mathcal M_S=k/2}={}&\{c_{\beta}\to o_{\beta}\}\cup\{o_{\alpha}\to v_{\alpha}\}\cup\{c_{\sigma}\to v_{\sigma}\}
\cup\{c_{\beta}\to o_{\beta},\ o_{\alpha}\to v_{\alpha}\}\cup\{c_{\beta}\to o_{1\beta},\ o_{2\alpha}\to v_{\alpha}\}_{o_1\ne o_2},\\
\left|\mathcal D_{L=1}\big|_{\mathcal M_S=k/2}\right|={}&n_{\mathrm C}k+kn_{\mathrm V}+2n_{\mathrm C}n_{\mathrm V}+n_{\mathrm C}n_{\mathrm V}k+n_{\mathrm C}n_{\mathrm V}k(k-1).
\end{aligned}
$$

The first three sets are all rank-one replacements of the reference (an
alpha electron cannot enter an open orbital and the closed orbitals are
full); the fourth set completes the configurations of the closed to
virtual singles; the fifth exists only for $k\ge2$. For one open orbital the
sector is therefore the configuration-level spin completion of the singles.
For $(n_{\mathrm C},k,n_{\mathrm V})=(1,2,2)$ the counts are 10 rank-one and 18 in
all; for $(1,3,2)$ they are 13 and 31; for $(2,1,2)$ they are 12 and 16.
These agree with the independent enumerations recorded in the review of
2026-12-19.

**Comparison with open-shell CIS of the literature.** The restricted
open-shell CIS of [Maurice and Head-Gordon (1995)](../../references/bibliography.md#maurice-head-gordon-1995),
p. 364, uses one spin-adapted function per closed-to-virtual pair (the
equal-weight sum of the alpha and beta replacements), the open-to-virtual
alpha replacements and the closed-to-open beta replacements, and targets
only states of the reference multiplicity; it is smaller than the
determinant ROHF-CIS space, whose rank-one determinants it combines. Its
span lies inside the sector $L=1$, so by interlacing each MahoQC root of
spin $\mathcal S_{\mathrm{ref}}$ lies at or below the corresponding root of that
method. The sector holds, per closed-to-virtual pair, $k+1$ states of spin
$\mathcal S_{\mathrm{ref}}$ from the configuration with every open orbital
singly occupied and $k(k-1)$ from the configurations of the fifth set,
against one there: already for one open orbital the sector has one more
doublet per pair, which needs the rank-two determinant of the fourth set.
The paper calls such determinants higher substitutions and excludes them
(p. 368), states the three Brillouin conditions of [`CI-EQ-104`](#ci-eq-104)
(p. 364), and does not treat states of other multiplicity (p. 366). Its
unrestricted variant uses UHF orbitals, which are out of scope here.

## Brillouin conditions

Let $\Theta_0$ be the restricted reference with closed $\mathcal A_{\mathrm c}$
and open alpha $\mathcal A_{\mathrm o}$ (inactive orbitals folded). For
spin $\sigma$ define $F^{\sigma}_{pq}=h_{pq}+\sum_{T}\langle p\sigma\,T\Vert q\sigma\,T\rangle$,
the sum running over the occupied spin orbitals of $\Theta_0$; for RHF the
two spins coincide. The energy of
$\exp(\hat\kappa)\Theta_0$ with $\hat\kappa=\sum_{p>q}\kappa_{pq}(\hat E_{pq}-\hat E_{qp})$
has first derivative $2\langle\Theta_0|\hat H\hat E_{pq}-\hat H\hat E_{qp}|\Theta_0\rangle$
for real orbitals. Only replacements into empty spin orbitals survive. By
the second line of [`DET-EQ-103`](#det-eq-103), stationarity of the
restricted energy is equivalent to

<a id="ci-eq-104"></a>
**Equation `CI-EQ-104`**

$$
F^{\alpha}_{ia}+F^{\beta}_{ia}=0\quad(i\in\mathcal A_{\mathrm c},a\in\mathcal A_{\mathrm v}),\qquad
F^{\beta}_{io}=0\quad(o\in\mathcal A_{\mathrm o}),\qquad
F^{\alpha}_{oa}=0 .
$$

For RHF the first condition is $F_{ia}=0$, so the reference has no coupling
to any single replacement (Brillouin's theorem, [Loos (2026)](../../references/bibliography.md#loos-2026)
(1.233)–(1.236)). For ROHF only the sum of the two closed-to-virtual
couplings must vanish; individual singles can couple to the reference.
[`CI-EQ-104`](#ci-eq-104) specializes the spin-summed stationarity of
[MEST](../../references/bibliography.md#helgaker-jorgensen-olsen-mest)
(10.2.19)–(10.2.22) to high spin: reverse transfers are blocked, and only
beta survives for closed-to-open and alpha for open-to-virtual. It explains why an ROHF singles space must be defined
explicitly; see [CIS](../../formulation/ci/ci.md#ci-eq-004).
[Maurice and Head-Gordon (1995)](../../references/bibliography.md#maurice-head-gordon-1995),
p. 364, state the same three conditions for converged ROHF orbitals in
spin-orbital Fock elements.

## Closed-shell singles

For an RHF reference with $\mathcal A_{\mathrm o}$ empty, combine the two
spin replacements $i\to a$ into the singlet and the zero-projection
triplet. By [`DET-EQ-103`](#det-eq-103), equal-spin replacements couple
through the Fock difference plus $(ai|jb)-(ab|ji)$, opposite-spin ones
through $(ai|jb)$ only. The sum and the difference of these couplings are

<a id="ci-eq-105"></a>
**Equation `CI-EQ-105`**

$$
\begin{aligned}
A^{(1)}_{ia,jb}&=\delta_{ij}F_{ab}-\delta_{ab}F_{ij}+2(ia|jb)-(ij|ab),\\
A^{(3)}_{ia,jb}&=\delta_{ij}F_{ab}-\delta_{ab}F_{ij}-(ij|ab).
\end{aligned}
$$

The singlet and triplet CIS energies minus $E_{\mathrm{RHF}}$ are the
eigenvalues of $A^{(1)}$ and $A^{(3)}$. The same matrices form the
occupied–virtual block of the linear-response (Tamm–Dancoff) problem; the
[verification plan](../../verification/ci.md#analytic-cases) uses them as an
oracle that never forms a determinant. For canonical orbitals the Fock
terms reduce to $\delta_{ij}\delta_{ab}(\epsilon_a-\epsilon_i)$; the identity
does not require canonical orbitals. For comparison,
[Foresman et al. (1992)](../../references/bibliography.md#foresman-1992),
p. 138, (2.13), and [Maurice and Head-Gordon (1995)](../../references/bibliography.md#maurice-head-gordon-1995),
pp. 363–364, (4), (5) and (11), give the spin-orbital singles matrix,
canonical and noncanonical, whose two-electron term equals the couplings
above; Foresman et al. state that the sum and difference of the alpha and
beta replacements give pure singlets and triplets (p. 138, remark 3) but do
not print the two matrices. [Roos (1972)](../../references/bibliography.md#roos-1972),
p. 156, (24), gives the singlet two-electron coupling $2(ai|bj)-(ab|ij)$,
equal to that of $A^{(1)}$ for real orbitals.

## Minimal-basis two-electron cases

Take one gerade orbital $g$ and one ungerade orbital $u$ with
$J_{pq}=(pp|qq)$ and $K_{gu}=(gu|ug)$. In the totally symmetric block the
only determinants are $g^2$ and $u^2$, coupled by the third line of
[`DET-EQ-103`](#det-eq-103). The singly excited configuration gives one
singlet and one triplet. With $\Delta\epsilon=\epsilon_u-\epsilon_g$ for RHF
orbital energies $\epsilon_g=h_{gg}+J_{gg}$ and $\epsilon_u=h_{uu}+2J_{gu}-K_{gu}$,

<a id="ci-eq-106"></a>
**Equation `CI-EQ-106`**

$$
\begin{aligned}
E_{\pm}&=\tfrac12(H_{11}+H_{22})\pm\sqrt{\tfrac14(H_{11}-H_{22})^2+K_{gu}^2},\quad
H_{11}=2h_{gg}+J_{gg},\ H_{22}=2h_{uu}+J_{uu},\\
E^{(1)}_{\mathrm{CIS}}&=E_{\mathrm{RHF}}+\Delta\epsilon-J_{gu}+2K_{gu},\qquad
E^{(3)}_{\mathrm{CIS}}=E_{\mathrm{RHF}}+\Delta\epsilon-J_{gu}.
\end{aligned}
$$

The electronic energies here omit the nuclear constant. Two-electron full
CI equals CISD because $L\le2$ admits every configuration of two electrons,
and CASCI with every orbital active and no inactive orbital is full CI by
definition. [MEST](../../references/bibliography.md#helgaker-jorgensen-olsen-mest)
(11.3.6)–(11.3.10) gives the same two-by-two block.

## Size consistency of truncated CI

Take $m$ copies of the two-orbital system with every integral that mixes
two copies set to zero, and $2\delta=H_{22}-H_{11}$ from
[`CI-EQ-106`](#ci-eq-106). In the closed-shell CISD space of the combined
system, consider only the reference-connected branch. Each fragment's
particle number is conserved, excluding charge transfers, and its local
parity is conserved, excluding singles and products of singles on distinct
copies. Local doubles on different copies differ by four spin orbitals
and do not couple directly. They have identical diagonals and identical
couplings to the reference, so only their normalized symmetric sum couples
to it, with matrix element $\sqrt m\,K_{gu}$:

<a id="ci-eq-107"></a>
**Equation `CI-EQ-107`**

$$
E^{\mathrm{CISD}}_{\mathrm{corr}}(m)=\delta-\sqrt{\delta^2+mK_{gu}^2},\qquad
E^{\mathrm{FCI}}_{\mathrm{corr}}(m)=m\left(\delta-\sqrt{\delta^2+K_{gu}^2}\right).
$$

The antisymmetrized product of separated neutral fragment eigenstates
belongs to combined full CI. The Hamiltonian is a sum of fragment
operators, so this state has additive energy. It need not span the whole
fixed-total space, which can include other fragment charges and projections.
The product argument also applies to compatible CASCI partitions with a
direct sum of fragment active spaces. For $m>1$ and $K_{gu}\ne0$ the CISD
lowering in [`CI-EQ-107`](#ci-eq-107) is not additive: rationalizing the
square root gives a lowering per copy of
$K_{gu}^2/(\sqrt{\delta^2+mK_{gu}^2}+\delta)$, strictly decreasing with $m$.
[MEST](../../references/bibliography.md#helgaker-jorgensen-olsen-mest)
(11.3.13) is the CID result and (11.3.15) the additive full-CI result.
The parity and fragment-number argument above extends the former to this
CISD branch only.

CIS is not covered by [`CI-EQ-107`](#ci-eq-107): its roots are excited states,
not the ground state. [Foresman et al. (1992)](../../references/bibliography.md#foresman-1992),
p. 138, remark 5, and [Maurice and Head-Gordon (1995)](../../references/bibliography.md#maurice-head-gordon-1995),
pp. 361–362, call CIS size consistent in the sense that the excitation
spectrum of noninteracting molecules contains every excitation of the
separate molecules. An earlier draft of this section said that CIS total
energies are not size consistent; that statement had no derivation and was
withdrawn after the second reading of 2026-12-19. MahoQC has not derived the
property for its class-sector spaces; it is an open item for review.

## Unique integral records

For real orbitals $(pq|rs)=(qp|rs)=(pq|sr)=(rs|pq)$ and their products: eight
index orders share one value. With one-based orbital numbers and the
compound pair index below, every value is represented once by

<a id="ci-eq-108"></a>
**Equation `CI-EQ-108`**

$$
\pi(p,q)=\frac{p(p-1)}{2}+q\quad(p\ge q),\qquad
\mathcal U=\{(p,q,r,s):p\ge q,\ r\ge s,\ \pi(p,q)\ge\pi(r,s)\}.
$$

Each orbit of the eight permutations meets $\mathcal U$ exactly once: the
first two inequalities fix the order inside each pair, the third the order
of the pairs. Complex orbitals keep only the two pair exchanges combined
with conjugation, and $\mathcal U$ would not suffice.

## Iterative eigensolver

For a real symmetric $H$ and unit vector $x$, let
$\theta=x^THx$ and $r=Hx-\theta x$, so $x^Tr=0$. Expand $x$ in eigenvectors
with weights $w_k\ge0$ summing to one. Then $\sum_k(\lambda_k-\theta)w_k=0$
and $\sum_k(\lambda_k-\theta)^2w_k=\|r\|^2$. The second sum is at least the
square of the smallest distance; and since $\sum_k(\lambda_k-\lambda_1)(\lambda_k-\lambda_2)w_k\ge0$
for the two lowest eigenvalues, expanding with $\|Hx\|^2=\|r\|^2+\theta^2$ gives

<a id="dav-eq-101"></a>
**Equation `DAV-EQ-101`**

$$
\min_k|\lambda_k-\theta|\le\|r\|,\qquad
(\theta-\lambda_1)(\lambda_2-\theta)\le\|r\|^2 .
$$

When $\theta<\lambda_2$ the second bound gives
$0\le\theta-\lambda_1\le\|r\|^2/(\lambda_2-\theta)$: the energy error is
quadratic in the residual for a separated lowest root. For a higher root
apply the same argument on the orthogonal complement of the lower converged
eigenvectors. These are statements about the matrix, not about rounding.

[MEST](../../references/bibliography.md#helgaker-jorgensen-olsen-mest) (11.5.24)–(11.5.25)
derives the correction of [Davidson (1975)](../../references/bibliography.md#davidson-1975)
as a quasi-Newton step with a diagonal model $H_0$ of $H$, and recommends
collecting all corrections in a subspace, p. 548. Davidson (1975), p. 91,
steps A–I with (18)–(24) on p. 90, forms each new vector from the residual
divided componentwise by the Ritz value minus the exact diagonal element,
which is the first relation below with $H_0$ the diagonal of $H$ and the
same sign, and tests convergence by the residual bound of Weinstein, the
first relation of [`DAV-EQ-101`](#dav-eq-101). The paper has no spin
projection, averaged diagonal, guard or shift; those are MahoQC's. Let $\mathcal P_{\mathcal S}$
be the projector of [`SPN-EQ-105`](#spn-eq-105). If $H_0$ is diagonal and
constant on every configuration, then $H_0$ acts as a scalar on each
$\mathcal F_{\Phi}(\mathcal M)$ and commutes with $\hat{\mathcal S}^2$ by
[`SPN-EQ-102`](#spn-eq-102). With $H$ also commuting,

<a id="dav-eq-102"></a>
**Equation `DAV-EQ-102`**

$$
t=-\left(H_0-\theta\right)^{-1}r,\qquad
\mathcal P_{\mathcal S}r=r\ \Rightarrow\ \mathcal P_{\mathcal S}t=t .
$$

A subspace started from spin-$\mathcal S$ vectors stays in that spin in exact
arithmetic, and Rayleigh–Ritz in it returns spin-$\mathcal S$ Ritz vectors.
Rounding and a diagonal that differs within one configuration break this.
The true diagonal [`DET-EQ-106`](#det-eq-106) differs between determinants
of one configuration through the open-shell exchange. Average it: among the
$\binom{k}{a}$ spin assignments with $a$ alpha and $b=k-a$ beta open shells,
two given open shells have equal spin with probability
$[a(a-1)+b(b-1)]/[k(k-1)]$ for $k\ge2$. Hence

<a id="dav-eq-103"></a>
**Equation `DAV-EQ-103`**

$$
\begin{aligned}
\bar H_{\Phi}={}&E_0+\sum_{p}n_ph_{pp}+\sum_{p}^{n_p=2}(pp|pp)+\frac12\sum_{p\ne q}n_pn_q(pp|qq)\\
&-\sum_{p\ne q}^{n_p=n_q=2}(pq|qp)-\sum_{p}^{n_p=2}\sum_{q}^{n_q=1}(pq|qp)
-\frac{a(a-1)+b(b-1)}{k(k-1)}\sum_{p<q}^{n_p=n_q=1}(pq|qp).
\end{aligned}
$$

The same-orbital terms of [`DET-EQ-106`](#det-eq-106) give $(pp|pp)$ for a
doubly and zero for a singly occupied orbital; for $k\le1$ the last term is
absent. Only that last term depends on the spin assignment, so
$\bar H_{\Phi}$ is the exact average of the diagonal over $\mathcal F_{\Phi}(\mathcal M)$.
Rearranged, this is the averaged exchange of
[Knowles and Handy (1989)](../../references/bibliography.md#knowles-1989),
p. 79, (25)–(26), at their maximal projection $\mathcal M_S=\mathcal S$,
where $a-b=2\mathcal S$. General fixed projection and omission of the
open-pair term for $k<2$ are local to [`DAV-EQ-103`](#dav-eq-103). [Knowles and Handy (1984)](../../references/bibliography.md#knowles-handy-1984),
p. 317, (8)–(10), state the same requirement (one diagonal value for all
determinants with the same singly occupied orbitals) but replace the
spin-dependent exchange integrals by the largest exchange integral, an
approximation, not the exact average above.

## Joint resolution of a cluster

Let $\hat H$ and $\hat O$ be commuting real symmetric operators ($\hat O$ is
$\hat{\mathcal S}^2$ or the angular-momentum operator of [`CI-EQ-117`](#ci-eq-117))
and let $\mathcal Y$ be a sum of whole eigenspaces of $\hat H$, spanned by the
orthonormal columns of $Y$. Because $\hat O$ commutes with $\hat H$ it maps
every eigenspace of $\hat H$ into itself, hence $\mathcal Y$ into itself, and
$Y^T\hat OY$ is the matrix of $\hat O$ restricted to $\mathcal Y$. Its
eigenvectors with eigenvalue $\nu$ span

<a id="ci-eq-111"></a>
**Equation `CI-EQ-111`**

$$
\mathcal Y=\bigoplus_{\nu}\mathcal Y_{\nu},\qquad
\mathcal Y_{\nu}=\mathcal Y\cap\ker(\hat O-\nu),\qquad
\hat H\mathcal Y_{\nu}\subseteq\mathcal Y_{\nu}.
$$

The last relation follows from the commutation again. $\mathcal Y_{\nu}$ is
determined by $\nu$ alone, whatever orthonormal basis of it the
eigensolver returns when several columns share the value $\nu$, and the
Rayleigh–Ritz matrix of $\hat H$ on an invariant subspace has exactly the
eigenvalues of $\hat H$ there. Hence the energies of
[`CI-EQ-006`](../../formulation/ci/ci.md#ci-eq-006) and
[`CI-EQ-013`](../../formulation/ci/ci.md#ci-eq-013) are exact for an exact
cluster subspace. Taking only the diagonal of $X^T\hat HX$ after the
$\hat O$ rotation is exact only when every value $\nu$ occurs once in the cluster;
for two roots of equal spin split by $\Delta$ it can be wrong by up to
$\Delta/2$. For approximate vectors the errors are those of Rayleigh–Ritz on
a nearly invariant subspace. A cluster that is too large is harmless,
because it is still a sum of eigenspaces. A cluster that is too small is
not: two roots of different spin separated by a gap $\gamma$ are mixed by a
dense eigensolver through an angle of order $e\|H\|/\gamma$, which changes
the spin expectation by at least about $2(e\|H\|/\gamma)^2$; this exceeds the
spin tolerance $8\sqrt e$ of the design for $\gamma$ below about
$e^{3/4}\|H\|/2$. A cluster tolerance of order $e\|H\|$ would leave such
pairs unresolved, which is why the design keeps a tolerance of order
$\sqrt e\|H\|$.

## Rotation generators and angular-momentum labels

This section applies when the final M4 working group $\mathcal G$ is C∞v,
D∞h or O(3). Then every nucleus lies on the axis (linear) or at the origin
(atom), the rotations $R_k(\theta)$ of [`CI-EQ-008`](../../formulation/ci/ci.md#ci-eq-008)
belong to $\mathcal G$ and map every shell to itself, and the AO action
$T_{\theta}\equiv T_{R_k(\theta)}$ of [`SYM-EQ-006`](../../formulation/symmetry/point-groups.md#sym-eq-006)
is block diagonal over shells with polynomial entries in $\cos\theta$ and
$\sin\theta$. A representation satisfies $T_{\theta+\theta'}=T_{\theta}T_{\theta'}$.

**Antisymmetry.** [`SYM-EQ-009`](../../formulation/symmetry/point-groups.md#sym-eq-009)
gives $T_{\theta}^TST_{\theta}=S$ for every $\theta$. Differentiating at
$\theta=0$, where $T_0=I$, and using the closure $T_{\theta}C=CA_{\theta}$ of
the retained MOs with $C^TSC=I$ and $A_{\theta}=C^TST_{\theta}C$:

<a id="ci-eq-112"></a>
**Equation `CI-EQ-112`**

$$
\dot T_k^TS+S\dot T_k=0,\qquad
A_k=C_{\mathcal A}^TS\dot T_kC_{\mathcal A}=-A_k^T,\qquad
A_k=\frac{\mathrm d}{\mathrm d\theta}\left(C_{\mathcal A}^TST_{\theta}C_{\mathcal A}\right)\Big|_{\theta=0}.
$$

So $S\dot T_k$ is antisymmetric and $A_k$ is real antisymmetric. By the
group law $A_{\theta}=\exp(\theta A)$ for the generator $A$ over all retained
MOs, of which $A_k$ is the active block.

**Shell derivative.** Let $Q_{\theta}$ be the frame matrix of the rotation by
$\theta$ about axis $k$ (counterclockwise seen from the positive axis). The
Cartesian entries of [`SYM-EQ-006`](../../formulation/symmetry/point-groups.md#sym-eq-006)
are coefficients of $(Q_{\theta}^T\mathbf y)^{\mathbf a}$, a product of powers of
the three components. With $\mathbf e_j$ the unit multi-index of component
$j$, the chain rule at $\theta=0$ gives

<a id="ci-eq-113"></a>
**Equation `CI-EQ-113`**

$$
\begin{aligned}
(\dot T_k^{\mathrm{cart}})_{\mathbf b\mathbf a}&=\frac{\mathcal C_{\mathbf a}}{\mathcal C_{\mathbf b}}[\mathbf y^{\mathbf b}]\sum_{j\in\{x,y,z\}}a_j\mathbf y^{\mathbf a-\mathbf e_j}(\dot Q_k^T\mathbf y)_j,\qquad
\mathsf U^{(\ell)}\dot T_k^{\mathrm{sph}}=\dot T_k^{\mathrm{cart}}\mathsf U^{(\ell)},\\
\dot Q_z^T\mathbf y&=(y,-x,0),\qquad \dot Q_x^T\mathbf y=(0,z,-y),\qquad \dot Q_y^T\mathbf y=(-z,0,x).
\end{aligned}
$$

For $k=z$ the monomial $x^{a_x}y^{a_y}z^{a_z}$ goes to
$a_xx^{a_x-1}y^{a_y+1}z^{a_z}-a_yx^{a_x+1}y^{a_y-1}z^{a_z}$; the other axes
follow by the cyclic permutation $x\to y\to z\to x$. The coefficients are
integers before the normalization ratio, the result stays within degree
$\ell$, and the spherical relation is the derivative of the second relation
of [`SYM-EQ-006`](../../formulation/symmetry/point-groups.md#sym-eq-006), solved
with the full-column-rank $\mathsf U^{(\ell)}$ already used by M4. The
opposite sense of rotation changes the sign of every $A_k$ together and no
quantity below.

**Level structure.** An M4 level $\mathrm l$ (one copy of a species of
$\mathcal G$) spans a subspace mapped into itself by every operation of
$\mathcal G$, so every $A_{\theta}$ is block diagonal over levels, and so is its
derivative. In the cosine and sine rows of an axial level of frequency
$a_{\mathrm l}>0$ the action is $D^{[a]}(R_{\theta})$ of
[`SYM-EQ-008`](../../formulation/symmetry/point-groups.md#sym-eq-008), whose
derivative is $a_{\mathrm l}$ times the quarter turn; a $\sigma$ level gives zero.
For an atomic level of degree $\ell_{\mathrm l}$ the operator $\sum_kA_k^2$
commutes with the irreducible action of the rotations on the level (it is
invariant when the three axes are rotated), so by Schur's lemma it is a
multiple of the identity; acting on functions, $\sum_k$ of the squared
generators is the angular part of the Laplacian, whose eigenvalue on real
harmonics of degree $\ell$ is $-\ell(\ell+1)$, and radial factors are not
affected. A re-adaptation $W$ inside a level changes the columns to
$C_{\mathrm l}W$ and the block to $W^TA_kW$:

<a id="ci-eq-114"></a>
**Equation `CI-EQ-114`**

$$
(A_k)_{\mathrm l\mathrm l'}=0\ \ (\mathrm l\ne\mathrm l'),\qquad
A_z\big|_{\mathrm l}=\epsilon_{\mathrm l}a_{\mathrm l}\begin{pmatrix}0&-1\\1&0\end{pmatrix},\ \ \epsilon_{\mathrm l}=\pm1,\qquad
W^T\begin{pmatrix}0&-1\\1&0\end{pmatrix}W=\det(W)\begin{pmatrix}0&-1\\1&0\end{pmatrix},\qquad
\sum_kA_k^2\Big|_{\mathrm l}=-\ell_{\mathrm l}(\ell_{\mathrm l}+1)I .
$$

Hence $A_z^2=-a_{\mathrm l}^2I$ on every axial level whatever $W$ is. The sign
$\epsilon_{\mathrm l}$ depends on the orientation of the M4 rows and on $W$, and
the relative signs of different levels matter: for one electron in each of
two $\pi$ levels, $\hat A_z=\epsilon_1\hat A^{(1)}+\epsilon_2\hat A^{(2)}$, and
reversing $\epsilon_2$ alone would exchange the states with $\Lambda=2$ and
$\Lambda=0$. A per-level formula built from the M4 labels would have to fix
every $\epsilon_{\mathrm l}$ relative to one rotation. The AO form
[`CI-EQ-112`](#ci-eq-112) obtains all levels from one $\dot T_k$, one rotation
applied to every shell, so the relative signs are right automatically and
the common sign is irrelevant. Since inactive, open, closed, virtual and
secondary sets and the CASCI cuts are unions of whole levels when
$\mathcal G$ is kept, the generator never couples two of these sets.

**Many-electron generators.** With $\hat A(B)=\sum_{pq}B_{pq}\hat E_{pq}$ for a
matrix $B$ over the active orbitals, the anticommutators give the first two
relations below. $\hat E_{pq}$ is summed over both spins, and a direct
computation of $[a_{p\sigma}^{\dagger}a_{q\sigma},a_{r\alpha}^{\dagger}a_{r\beta}]$,
summed over $\sigma$ and $r$, gives two cancelling terms; the same holds for
$\hat{\mathcal S}_-$ and $\hat{\mathcal S}_z$. With $[p\in X]$ the indicator of a
class $X$ and $\hat N_X=\sum_{r\in X}\hat E_{rr}$:

<a id="ci-eq-115"></a>
**Equation `CI-EQ-115`**

$$
\begin{aligned}
[\hat E_{pq},\hat E_{rs}]&=\delta_{qr}\hat E_{ps}-\delta_{ps}\hat E_{rq},\qquad
[\hat A(B),\hat A(B')]=\hat A(BB'-B'B),\qquad
[\hat A(B),a_{p\sigma}^{\dagger}]=\sum_rB_{rp}a_{r\sigma}^{\dagger},\\
[\hat E_{pq},\hat{\mathcal S}_{\pm}]&=[\hat E_{pq},\hat{\mathcal S}_z]=0,\qquad
[\hat A_k,\hat N_X]=\sum_{p,q}(A_k)_{pq}\left([q\in X]-[p\in X]\right)\hat E_{pq}=0,\qquad
\hat A_k^{\dagger}=-\hat A_k .
\end{aligned}
$$

The class commutator vanishes because $A_k$ couples only orbitals of the
same level, hence of the same class. Anti-Hermiticity follows from
$\hat E_{pq}^{\dagger}=\hat E_{qp}$ and $A_k^T=-A_k$. By the third relation
$\exp(\theta\hat A_k)$ transforms every creation operator by the orbital
rotation $\exp(\theta A_k)$, so it is the many-electron action of
$R_k(\theta)$ on the active space. The integrals $F^{\mathcal I}_{pq}$,
$(pq|rs)$ and $E_{\mathrm{core}}$ of [`CI-EQ-003`](../../formulation/ci/ci.md#ci-eq-003)
are invariant under this orbital rotation, because the AO Hamiltonian is
invariant under $\mathcal G$ ([`SYM-EQ-010`](../../formulation/symmetry/point-groups.md#sym-eq-010))
and the inactive set is a union of levels. Hence
$\exp(\theta\hat A_k)\hat H_{\mathcal A}\exp(-\theta\hat A_k)=\hat H_{\mathcal A}$, and
differentiation gives $[\hat A_k,\hat H_{\mathcal A}]=0$. A model space of
[`CI-EQ-004`](../../formulation/ci/ci.md#ci-eq-004) is a joint eigenspace of the
class and spin number operators, so its projector $P$ commutes with
$\hat A_k$; then $[P\hat H_{\mathcal A}P,P\hat A_kP]=P[\hat H_{\mathcal A},\hat A_k]P=0$,
and $\hat A_k$ commutes with the spin projector by the second line.

**Image labels.** An operation $R$ of $\mathcal H$ is
$\operatorname{diag}(s_x,s_y,s_z)$ in the frame. Conjugating a rotation in the
plane of the axes $i,j$ by $\operatorname{diag}(s_i,s_j)$ multiplies its angle
by $s_is_j$, and the sign on axis $k$ leaves it unchanged, so
$RR_k(\theta)R^{-1}=R_k(s_is_j\theta)$. The same holds for the AO, MO and
many-electron actions because they are representations; differentiation
gives the first relation, and applying it to a state of label
$\Gamma_{\mathrm t}$ the second:

<a id="ci-eq-116"></a>
**Equation `CI-EQ-116`**

$$
\hat R\hat A_k\hat R^{-1}=s_i(R)s_j(R)\hat A_k,\qquad
\hat R\Psi=\chi^{[\Gamma_{\mathrm t}]}(R)\Psi\ \Rightarrow\ \hat R\hat A_k\Psi=s_i(R)s_j(R)\chi^{[\Gamma_{\mathrm t}]}(R)\hat A_k\Psi .
$$

So $\hat A_k\Psi$ lies in the block of $\Gamma_{\mathrm t}\otimes\Gamma(R_k)$, with
$\chi^{[\Gamma(R_k)]}(R)=s_is_j$. In D2h this gives the characters of B3g,
B2g and B1g for $k=x,y,z$ (the inversion has all signs negative and
character one), and in the C2v subgroup of C∞v, which keeps $s_z=1$, the
characters of A2 for $k=z$. The generators are even under inversion.

**Values.** For a real normalized state $\Psi$ and anti-Hermitian $\hat A_k$,
$\|\hat A_k\Psi\|^2=-\langle\Psi|\hat A_k^2|\Psi\rangle$. The operator
$\exp(2\pi\hat A_z)$ is the action of the full turn, the identity, so the
eigenvalues $\pm\mathrm i\lambda$ of the real antisymmetric $\hat A_z$ have
integer $\lambda$ ($\mathrm i$ the imaginary unit). For O(3) the three
$\hat A_k$ satisfy the commutation relations of the one-electron generators
by the second relation of [`CI-EQ-115`](#ci-eq-115); their exponentials
define a finite-dimensional representation of the rotation group on the CI
space, which splits into irreducible parts, each equivalent to the action
on harmonics of one integer degree $\mathcal L$, on which the basis-independent
operator $-\sum_k\hat A_k^2$ equals $\mathcal L(\mathcal L+1)$ by the
one-electron argument above:

<a id="ci-eq-117"></a>
**Equation `CI-EQ-117`**

$$
\left\|\hat A_k\Psi\right\|^2=-\langle\Psi|\hat A_k^2|\Psi\rangle,\qquad
\operatorname{spec}\left(-\hat A_z^2\right)\subseteq\{\Lambda^2:\Lambda\in\mathbb Z_{\ge0}\},\qquad
\operatorname{spec}\Big(-\sum_k\hat A_k^2\Big)\subseteq\{\mathcal L(\mathcal L+1):\mathcal L\in\mathbb Z_{\ge0}\}.
$$

A real eigenvector of $-\hat A_z^2$ with $\Lambda>0$ is a real combination of
the two components $\pm\Lambda$; it still has the value $\Lambda^2$. These
operators commute with $\hat H_{\mathcal A}$, $\hat{\mathcal S}^2$ and the
operations of $\mathcal H$ (the squares are even by [`CI-EQ-116`](#ci-eq-116)),
so they are measured inside one block and one spin.

**Error of a measured value.** Let $x^{\circ}$ be an exact normalized
eigenvector, $\hat Ox^{\circ}=\nu x^{\circ}$, of a symmetric $\hat O$ that
commutes with $\hat H_{\mathcal A}$, and let the computed root be
$x=\cos\phi\,x^{\circ}+\sin\phi\,u$ with $u\perp x^{\circ}$ normalized. The cross
terms contain $(\hat O-\nu)x^{\circ}=0$:

<a id="ci-eq-118"></a>
**Equation `CI-EQ-118`**

$$
x^T\hat Ox-\nu=\sin^2\phi\left(u^T\hat Ou-\nu\right),\qquad
\left|x^T\hat Ox-\nu\right|\le\sin^2\phi\left\|\hat O-\nu\right\| .
$$

The eigenvector error enters at second order, as for
$\langle\hat{\mathcal S}^2\rangle$, while rounding in forming
$\|\hat A_kx\|^2$ scales with $\|A_k\|^2$, the square of the largest frequency
or $\ell(\ell+1)$ of the active levels. This motivates the design tolerance
$\tau_{\mathrm{ang}}$; the inequality is about the matrix, not a rounding
bound.

**Restriction to the blocking group.** The character of the rotation by
$\pi$ about any axis on harmonics of degree $\mathcal L$ is $\sum_{m=-\mathcal L}^{\mathcal L}(-1)^m=(-1)^{\mathcal L}$
(the three twofold axes are conjugate in the rotation group). The
rotations of D2h form D2 with labels $A$ and $B_k$ (character one on $C_2^k$
and minus one on the other two), so the multiplicities follow from the
character inner product. For a linear molecule the components of frequency
$\Lambda$ behave like $\cos\Lambda\varphi$ and $\sin\Lambda\varphi$ under rotations
about the axis; a mirror containing the axis reverses $\varphi$ and swaps
$+\Lambda$ with $-\Lambda$, so for $\Lambda>0$ it has trace zero on the pair and
eigenvalues $+1$ and $-1$:

<a id="ci-eq-119"></a>
**Equation `CI-EQ-119`**

$$
n_A(\mathcal L)=\tfrac14\left(2\mathcal L+1+3(-1)^{\mathcal L}\right),\qquad
n_{B_k}(\mathcal L)=\tfrac14\left(2\mathcal L+1-(-1)^{\mathcal L}\right),\qquad
\chi_{\Lambda}(C_2^z)=(-1)^{\Lambda}\ \text{on each component},\qquad
\chi_{\Lambda}(\sigma)\in\{+1,-1\}\ (\Lambda>0).
$$

For $\mathcal L=0,1,2,3$ the counts $(n_A,n_{B_k})$ are $(1,0)$, $(0,1)$,
$(2,1)$, $(1,2)$, so an atomic value is inconsistent with a root label only
for $\mathcal L=0$ with a $B$ label or $\mathcal L=1$ with an $A$ label. The
central inversion commutes with all rotations and acts as one sign on the
whole species, which gives the parity; for $\Lambda=0$ the state is a single
component and its mirror character is the + or − of the label. The two
components of a state with $\Lambda>0$ have opposite mirror characters, hence
different labels of $\mathcal H$; $\hat A_z$ maps one onto the other, so they
have equal energies and equal values $\Lambda^2$.
