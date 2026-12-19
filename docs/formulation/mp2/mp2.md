# Conventional second-order Møller–Plesset energy

M6 normative specification, accepted by the owner on 2026-12-19. See [notation](../notation.md#mp2-notation),
[derivation](../../derivations/mp2/mp2.md), [design](../../design/mp2.md)
and [verification](../../verification/mp2.md). All energies are in hartree.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`MP2-EQ-001`](#mp2-eq-001) | Electronic Fock partition | [`MP2-EQ-001`](#mp2-eq-001) |
| [`MP2-EQ-002`](#mp2-eq-002) | Transition-pair integral and denominator | [`MP2-EQ-002`](#mp2-eq-002) |
| [`MP2-EQ-003`](#mp2-eq-003) | Ordered spin-orbital sum | [`MP2-EQ-003`](#mp2-eq-003) |
| [`MP2-EQ-004`](#mp2-eq-004) | Opposite-spin energy | [`MP2-EQ-004`](#mp2-eq-004) |
| [`MP2-EQ-005`](#mp2-eq-005) | Same-spin energies | [`MP2-EQ-005`](#mp2-eq-005) |
| [`MP2-EQ-006`](#mp2-eq-006) | Real closed-shell reduction | [`MP2-EQ-006`](#mp2-eq-006) |
| [`MP2-EQ-007`](#mp2-eq-007) | Correlation and total energies | [`MP2-EQ-007`](#mp2-eq-007) |
| [`MP2-EQ-008`](#mp2-eq-008) | Working-group block selection | [`MP2-EQ-008`](#mp2-eq-008) |

## Reference and active spaces

Use real canonical orbitals of a stationary closed-shell RHF
([`RHF-EQ-002`](../scf/hartree-fock.md#rhf-eq-002)) or collinear UHF
([`UHF-EQ-002`](../scf/hartree-fock.md#uhf-eq-002)) determinant $|0\rangle$.
Only the [retained span](../scf/hartree-fock.md#scf-eq-002) contributes.
ROHF-MP2 is unspecified. With fixed spin populations and electronic
Hamiltonian $\hat H$, the sum here runs over all retained spin orbitals:

<a id="mp2-eq-001"></a>
**Equation `MP2-EQ-001`**

$$
\hat H_0=\sum_P\epsilon_P a_P^\dagger a_P,\qquad
\hat W=\hat H-\hat H_0,\qquad
\hat H(z)=\hat H_0+z\hat W.
$$

$E^{(2)}$ is the coefficient of $z^2$ on the nondegenerate reference branch.
Default $\mathcal O_{\sigma}$ and $\mathcal V_{\sigma}$ contain all occupied
and all retained unoccupied columns of spin $\sigma$. An explicit frozen
core removes only holes from $\mathcal O_{\sigma}$. A frozen virtual would
remove only particles from $\mathcal V_{\sigma}$; the M6 interface
excludes this option (owner decision of 2026-12-17). Equivalently restrict the branch to determinants respecting
these occupations. Never change the SCF orbitals, Focks or HF energy to
implement a freeze. Require complete partner spaces in symmetry mode and
identical spin selections for RHF. Require positive within-spin occupied to
virtual gaps across the reference (owner decision of 2026-12-17), sufficient for isolation
in this sector. Numerical resolution is a [design decision](../../design/mp2.md#gates).

For $i,a$ from the active occupied and virtual sets of $\sigma$, and $j,b$
from those of $\tau$, define in [chemist's order](../notation.md#not-eq-007)

<a id="mp2-eq-002"></a>
**Equation `MP2-EQ-002`**

$$
\begin{aligned}
G_{iajb}^{\sigma\tau}&\equiv(i^{\sigma}a^{\sigma}|j^{\tau}b^{\tau})
=\sum_{\mu\nu\lambda\kappa}C^{\sigma}_{\mu i} C^{\sigma}_{\nu a}
C^{\tau}_{\lambda j} C^{\tau}_{\kappa b}(\mu\nu|\lambda\kappa),\\
\Delta_{ijab}^{\sigma\tau}&\equiv\epsilon_i^{\sigma}+\epsilon_j^{\tau}-\epsilon_a^{\sigma}-\epsilon_b^{\tau}.
\end{aligned}
$$

## Spin energies

Let $P,Q$ be distinct active occupied spin orbitals, $R,S$ distinct active
virtual spin orbitals. Sum all ordered tuples preserving the multiset of
spins, with [antisymmetrization](../notation.md#not-eq-015):

<a id="mp2-eq-003"></a>
**Equation `MP2-EQ-003`**

$$
E^{(2)}=\tfrac14\sum_{PQRS}^{\mathrm{active,spin}}
\frac{|\langle PQ\Vert RS\rangle|^2}{\epsilon_P+\epsilon_Q-\epsilon_R-\epsilon_S}.
$$

Equivalently use the spatial domains of [`MP2-EQ-002`](#mp2-eq-002), ordered
and unrestricted within each indicated spin set. An empty sum is zero.

<a id="mp2-eq-004"></a>
**Equation `MP2-EQ-004`**

$$
E_{\mathrm{OS}}=\sum_{ijab}^{\alpha\beta}
\frac{(G_{iajb}^{\alpha\beta})^2}{\Delta_{ijab}^{\alpha\beta}}.
$$

<a id="mp2-eq-005"></a>
**Equation `MP2-EQ-005`**

$$
E_{\sigma\sigma}=\tfrac14\sum_{ijab}^{\sigma\sigma}
\frac{(G_{iajb}^{\sigma\sigma}-G_{ibja}^{\sigma\sigma})^2}{\Delta_{ijab}^{\sigma\sigma}},\qquad
E_{\mathrm{SS}}=E_{\alpha\alpha}+E_{\beta\beta}.
$$

RHF uses the same expressions with both spin sets identical. Suppressing
spin superscripts, the equivalent closed-shell form is

<a id="mp2-eq-006"></a>
**Equation `MP2-EQ-006`**

$$
E_{\mathrm{OS}}=\sum_{ijab}\frac{G_{iajb}^2}{\Delta_{ijab}},\qquad
E_{\mathrm{SS}}=\sum_{ijab}\frac{G_{iajb}(G_{iajb}-G_{ibja})}{\Delta_{ijab}},\qquad
E^{(2)}=\sum_{ijab}\frac{G_{iajb}(2G_{iajb}-G_{ibja})}{\Delta_{ijab}}.
$$

Use unscaled components. $E_{\mathrm{HF}}$ is the M3 **total** from
[`RHF-EQ-001`](../scf/hartree-fock.md#rhf-eq-001) or
[`UHF-EQ-003`](../scf/hartree-fock.md#uhf-eq-003).

<a id="mp2-eq-007"></a>
**Equation `MP2-EQ-007`**

$$
E_{\mathrm{corr}}=E_{\mathrm{OS}}+E_{\mathrm{SS}}=E^{(2)},\qquad
E_{\mathrm{MP2}}=E_{\mathrm{HF}}+E_{\mathrm{corr}}.
$$

## Symmetry

Use the final working group, geometry and [invariant spin spaces](../symmetry/point-groups.md#sym-eq-010)
of M4. In its orthonormal adapted frame $B$, orbitals have $C^{\sigma}=B L^{\sigma}$
as functions, with $L^{\sigma}$ block diagonal by real species. Include both
members of [real pairs](../symmetry/point-groups.md#sym-eq-005). For the
species in integral order and normalized group average define

<a id="mp2-eq-008"></a>
**Equation `MP2-EQ-008`**

$$
M(t_1,t_2,t_3,t_4)\equiv\left\langle\prod_{h=1}^4\xi_{t_h}(g)\right\rangle_g,\qquad
M=0\ \Longrightarrow\ (B_{t_1} B_{t_2}|B_{t_3} B_{t_4})=0,\quad G_{iajb}^{\sigma\tau}=0\ \text{in that block}.
$$

Here $B_t$ stands for any column in species $t$. For both the transformation
and energy omit forbidden quartets. For allowed quartets include every
copy and partner, with direct and exchanged entries in a common frame;
$M$ is the invariant rank in the unrestricted tensor product, **not** an
energy weight or the count of independent ERIs after permutation and
other additional symmetries.
Use [the full continuous averages](../../derivations/mp2/mp2.md#mp2-eq-110)
for linear molecules and atoms. With symmetry disabled use the identity
group and no spatial exclusions. A determinant sign under an operation
cancels between bra and ket; invariance of each spin projector, not a
positive determinant character, is required for blocking.
