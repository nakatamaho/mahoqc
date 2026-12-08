# Derivation: electron count and spin occupation numbers

Status: derivation for milestone M1. The normative results are
[`GEO-EQ-005`](../../formulation/system/molecular-system.md#geo-eq-005) to
[`GEO-EQ-012`](../../formulation/system/molecular-system.md#geo-eq-012) in
[`molecular-system.md`](../../formulation/system/molecular-system.md). Notation
follows [`notation.md`](../../formulation/notation.md#molecular-system).

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`GEO-EQ-151`](#geo-eq-151) | Total charge from nuclear charges and electron count | [`GEO-EQ-151`](#geo-eq-151) |
| [`GEO-EQ-152`](#geo-eq-152) | Electron count | [`GEO-EQ-005`](../../formulation/system/molecular-system.md#geo-eq-005) |
| [`GEO-EQ-153`](#geo-eq-153) | Electron count as the sum of the spin counts | [`GEO-EQ-008`](../../formulation/system/molecular-system.md#geo-eq-008) |
| [`GEO-EQ-154`](#geo-eq-154) | Spin projection of a collinear determinant | [`GEO-EQ-154`](#geo-eq-154) |
| [`GEO-EQ-155`](#geo-eq-155) | Multiplicity and total spin | [`GEO-EQ-006`](../../formulation/system/molecular-system.md#geo-eq-006) |
| [`GEO-EQ-156`](#geo-eq-156) | Spin projections of a multiplet | [`GEO-EQ-156`](#geo-eq-156) |
| [`GEO-EQ-157`](#geo-eq-157) | High-spin convention | [`GEO-EQ-157`](#geo-eq-157) |
| [`GEO-EQ-158`](#geo-eq-158) | Difference of the spin counts | [`GEO-EQ-007`](../../formulation/system/molecular-system.md#geo-eq-007) |
| [`GEO-EQ-159`](#geo-eq-159) | Solution for the alpha count | [`GEO-EQ-009`](../../formulation/system/molecular-system.md#geo-eq-009) |
| [`GEO-EQ-160`](#geo-eq-160) | Solution for the beta count | [`GEO-EQ-010`](../../formulation/system/molecular-system.md#geo-eq-010) |
| [`GEO-EQ-161`](#geo-eq-161) | Integrality condition | [`GEO-EQ-161`](#geo-eq-161) |
| [`GEO-EQ-162`](#geo-eq-162) | Nonnegativity condition | [`GEO-EQ-162`](#geo-eq-162) |
| [`GEO-EQ-163`](#geo-eq-163) | Ordering of the spin counts | [`GEO-EQ-012`](../../formulation/system/molecular-system.md#geo-eq-012) |
| [`GEO-EQ-164`](#geo-eq-164) | Spin projections reachable with $N$ electrons | [`GEO-EQ-164`](#geo-eq-164) |
| [`GEO-EQ-165`](#geo-eq-165) | Total spins reachable with $N$ electrons | [`GEO-EQ-165`](#geo-eq-165) |
| [`GEO-EQ-166`](#geo-eq-166) | Expectation value of $\hat{\mathcal S}^2$ for a collinear determinant | [`GEO-EQ-166`](#geo-eq-166) |
| [`GEO-EQ-167`](#geo-eq-167) | Orbitals of the high-spin restricted determinant | [`GEO-EQ-167`](#geo-eq-167) |
| [`GEO-EQ-168`](#geo-eq-168) | Overlap sum of the high-spin restricted determinant | [`GEO-EQ-168`](#geo-eq-168) |
| [`GEO-EQ-169`](#geo-eq-169) | Expectation value of $\hat{\mathcal S}^2$ for that determinant | [`GEO-EQ-169`](#geo-eq-169) |
| [`GEO-EQ-170`](#geo-eq-170) | Expansion in total-spin components with fixed projection | [`GEO-EQ-170`](#geo-eq-170) |
| [`GEO-EQ-171`](#geo-eq-171) | Lower bound of the expectation value | [`GEO-EQ-171`](#geo-eq-171) |

## Sources

- [Loos (2026)](../../references/bibliography.md#loos-2026), Sections 1.6.1
  and 1.6.2: the eigenvalue equations of the total spin and its projection
  (Eq. (1.238)), the multiplicity $2\mathcal S + 1$ (text between Eqs. (1.238)
  and (1.239)), the range of $\mathcal M_S$ for a given $\mathcal S$
  (Eq. (1.240)), $\mathcal M_S = (N_{\alpha} - N_{\beta})/2$ for a collinear
  determinant (Eq. (1.241)), and, for $N_{\alpha} \ge N_{\beta}$ (text before
  Eq. (1.245)), the expectation value of $\hat{\mathcal S}^2$ for a collinear
  determinant (Eq. (1.245)). The high-spin target $\mathcal S = \mathcal M_S$
  is named in the text that introduces Eq. (1.246). Eq. (1.243), a closed-shell
  determinant is a singlet, is used as a consistency check.

External equation numbers in parentheses are those of the source and are not
MahoQC IDs. Loos (2026) writes $S$, $M_S$, $\hat S^2$, and $\hat S_z$ for the
quantities MahoQC writes $\mathcal S$, $\mathcal M_S$, $\hat{\mathcal S}^2$,
and $\hat{\mathcal S}_z$
([`notation.md`](../../formulation/notation.md#relation-to-the-source-notation)).

## Assumptions

The assumptions are stated normatively in
[`molecular-system.md`](../../formulation/system/molecular-system.md#assumptions)
and restated here briefly.

- [`GEO-AS-001`](../../formulation/system/molecular-system.md#geo-as-001):
  nucleus $A$ is a point charge $Z_A$ (in units of $e$).
- [`GEO-AS-004`](../../formulation/system/molecular-system.md#geo-as-004):
  each electron carries the charge $-1$ (in units of $e$) and spin $1/2$; the
  system consists of the nuclei and $N$ electrons and nothing else (owner
  decision 3: no ghost atoms, no external charges).
- [`GEO-AS-005`](../../formulation/system/molecular-system.md#geo-as-005):
  the total charge $\mathcal Q$ is an integer and the multiplicity
  $\mathcal M$ is an integer with $\mathcal M \ge 1$; the `io` module enforces
  both.
- [`GEO-AS-006`](../../formulation/system/molecular-system.md#geo-as-006):
  the spin counts describe the component $\mathcal M_S = \mathcal S$ of the
  multiplet; the justification follows [`GEO-EQ-157`](#geo-eq-157).

## Electron count

The total charge is the sum of the nuclear charges and the electron charges,
by [`GEO-AS-001`](../../formulation/system/molecular-system.md#geo-as-001) and
[`GEO-AS-004`](../../formulation/system/molecular-system.md#geo-as-004):

<a id="geo-eq-151"></a>
**Equation `GEO-EQ-151`**

$$
\mathcal Q = \sum_{A=1}^{N_{\mathrm{nuc}}} Z_A - N.
$$

Solving for $N$:

<a id="geo-eq-152"></a>
**Equation `GEO-EQ-152`**

$$
N = \sum_{A=1}^{N_{\mathrm{nuc}}} Z_A - \mathcal Q.
$$

Since the $Z_A$ and $\mathcal Q$ are integers, $N$ is an integer. It counts
electrons, so a request with $N < 0$ describes no system. $N = 0$, a bare set
of nuclei such as $\mathrm H^{+}$, is a valid system.

## Spin counts

In a collinear description every electron has spin $\alpha$ or $\beta$ with
respect to one quantization axis, so

<a id="geo-eq-153"></a>
**Equation `GEO-EQ-153`**

$$
N_{\alpha} + N_{\beta} = N, \qquad N_{\alpha} \ge 0, \quad N_{\beta} \ge 0 .
$$

Each $\alpha$ electron contributes $+1/2$ and each $\beta$ electron $-1/2$ to
the spin projection, so a determinant with these counts is an eigenfunction of
$\hat{\mathcal S}_z$ with eigenvalue (Loos (2026), Eq. (1.241))

<a id="geo-eq-154"></a>
**Equation `GEO-EQ-154`**

$$
\mathcal M_S = \frac{N_{\alpha} - N_{\beta}}{2}.
$$

The multiplicity determines the total spin quantum number (Loos (2026),
Eqs. (1.238)–(1.239)):

<a id="geo-eq-155"></a>
**Equation `GEO-EQ-155`**

$$
\mathcal M = 2\mathcal S + 1, \qquad \mathcal S = \frac{\mathcal M - 1}{2}.
$$

A multiplet with total spin $\mathcal S$ has the components (Loos (2026), Eq. (1.240))

<a id="geo-eq-156"></a>
**Equation `GEO-EQ-156`**

$$
\mathcal M_S \in \{-\mathcal S, -\mathcal S + 1, \ldots, \mathcal S - 1, \mathcal S\}.
$$

MahoQC chooses the component

<a id="geo-eq-157"></a>
**Equation `GEO-EQ-157`**

$$
\mathcal M_S = \mathcal S .
$$

**Justification of [`GEO-AS-006`](../../formulation/system/molecular-system.md#geo-as-006).** The input gives only
$\mathcal M$, which fixes $\mathcal S$ but not $\mathcal M_S$; a convention is needed to obtain
definite counts. In the nonrelativistic spin-free setting the Hamiltonian
commutes with $\hat{\mathcal S}^2$ and $\hat{\mathcal S}_z$ (Loos (2026), Eq. (1.237)), so the
components of a multiplet are degenerate and the choice does not change any
energy. $\mathcal M_S = \mathcal S$ is the only component that exists for every admissible pair
$(N, \mathcal M)$ and yields $N_{\alpha} \ge N_{\beta}$
([`GEO-EQ-163`](#geo-eq-163)); $\mathcal M_S = -\mathcal S$ would exchange the two counts. It is
also the case that Loos (2026) treats in Eqs. (1.245)–(1.246): $N_{\alpha} \ge N_{\beta}$
before Eq. (1.245), and the high-spin target $\mathcal S = \mathcal M_S$ at
Eq. (1.246). The counts fix $\mathcal M_S$
only: a determinant with these counts need not be an eigenfunction of
$\hat{\mathcal S}^2$ (Loos (2026), Eq. (1.244)), and spin purity is a matter for the
method that builds the wave function.

Combining [`GEO-EQ-154`](#geo-eq-154), [`GEO-EQ-155`](#geo-eq-155), and
[`GEO-EQ-157`](#geo-eq-157):

<a id="geo-eq-158"></a>
**Equation `GEO-EQ-158`**

$$
N_{\alpha} - N_{\beta} = 2 \mathcal M_S = 2\mathcal S = \mathcal M - 1 .
$$

Adding and subtracting [`GEO-EQ-153`](#geo-eq-153) and
[`GEO-EQ-158`](#geo-eq-158) gives the unique solution of the linear system:

<a id="geo-eq-159"></a>
**Equation `GEO-EQ-159`**

$$
N_{\alpha} = \frac{N + \mathcal M - 1}{2},
$$

<a id="geo-eq-160"></a>
**Equation `GEO-EQ-160`**

$$
N_{\beta} = \frac{N - \mathcal M + 1}{2}.
$$

```text
GEO-TR-003
From: GEO-EQ-153, GEO-EQ-154, GEO-EQ-155, GEO-EQ-157
To: GEO-EQ-159, GEO-EQ-160
Using: GEO-EQ-158
Assumptions: GEO-AS-004, GEO-AS-005, GEO-AS-006
Verification: by inspection; symbolic check planned (docs/verification/system.md)
```

## Admissibility

The counts of [`GEO-EQ-159`](#geo-eq-159) and [`GEO-EQ-160`](#geo-eq-160) must
be nonnegative integers.

**Integrality.** $N_{\alpha}$ and $N_{\beta}$ are integers exactly when
$N + \mathcal M - 1$ is even; then $N - \mathcal M + 1$, which differs from it
by $2(\mathcal M - 1)$, is even as well. For integers $a$ and $b$, $a + b$ is
even exactly when $a$ and $b$ have the same parity. Hence

<a id="geo-eq-161"></a>
**Equation `GEO-EQ-161`**

$$
N_{\alpha}, N_{\beta} \in \mathbb Z \iff N \equiv \mathcal M - 1 \pmod 2 .
$$

**Nonnegativity.** By [`GEO-EQ-160`](#geo-eq-160), $N_{\beta} \ge 0$ exactly
when $\mathcal M - 1 \le N$. By [`GEO-EQ-158`](#geo-eq-158) and
$\mathcal M \ge 1$ ([`GEO-AS-005`](../../formulation/system/molecular-system.md#geo-as-005)), $N_{\alpha} = N_{\beta} + \mathcal M - 1 \ge N_{\beta}$,
so $N_{\alpha} \ge 0$ follows. Together with $N \ge 0$:

<a id="geo-eq-162"></a>
**Equation `GEO-EQ-162`**

$$
N_{\alpha} \ge 0 \ \text{and} \ N_{\beta} \ge 0 \iff 0 \le \mathcal M - 1 \le N .
$$

The first inequality holds by [`GEO-AS-005`](../../formulation/system/molecular-system.md#geo-as-005). The ordering of the
two counts is

<a id="geo-eq-163"></a>
**Equation `GEO-EQ-163`**

$$
N_{\alpha} - N_{\beta} = \mathcal M - 1 \ge 0 .
$$

```text
GEO-TR-004
From: GEO-EQ-159, GEO-EQ-160
To: GEO-EQ-161, GEO-EQ-162, GEO-EQ-163
Using: GEO-EQ-158, parity of integer sums
Assumptions: GEO-AS-005
Verification: by inspection; exhaustive integer check planned (docs/verification/system.md)
```

For $N = 0$, [`GEO-EQ-162`](#geo-eq-162) forces $\mathcal M = 1$, and
$N_{\alpha} = N_{\beta} = 0$.

## The conditions reject only impossible requests

The conditions of [`GEO-EQ-161`](#geo-eq-161) and [`GEO-EQ-162`](#geo-eq-162)
are exactly the conditions under which a state of $N$ electrons with total
spin $\mathcal S$ exists; they do not depend on the choice
[`GEO-EQ-157`](#geo-eq-157). The proof has two directions: the conditions are
necessary, and when they hold an explicit state of total spin $\mathcal S$ is
constructed.

### Necessity

By [`GEO-EQ-153`](#geo-eq-153) and [`GEO-EQ-154`](#geo-eq-154), the
eigenvalues of $\hat{\mathcal S}_z$ in the space of $N$ electrons are reached with
$N_{\alpha} = 0, 1, \ldots, N$ and $N_{\beta} = N - N_{\alpha}$:

<a id="geo-eq-164"></a>
**Equation `GEO-EQ-164`**

$$
\mathcal M_S = N_{\alpha} - \frac{N}{2} \in \left\{ -\frac{N}{2}, -\frac{N}{2} + 1, \ldots, \frac{N}{2} \right\}.
$$

A state of total spin $\mathcal S$ has a component with $\mathcal M_S = \mathcal S$ by
[`GEO-EQ-156`](#geo-eq-156), and that value must be one of the values of
[`GEO-EQ-164`](#geo-eq-164). With $\mathcal S \ge 0$ this requires

<a id="geo-eq-165"></a>
**Equation `GEO-EQ-165`**

$$
\mathcal S \le \frac{N}{2} \quad \text{and} \quad \frac{N}{2} - \mathcal S \in \mathbb Z .
$$

With $\mathcal S = (\mathcal M - 1)/2$, the first condition is $\mathcal M - 1 \le N$
and the second is $N - (\mathcal M - 1)$ even, which are
[`GEO-EQ-162`](#geo-eq-162) and [`GEO-EQ-161`](#geo-eq-161).

<a id="sufficiency"></a>
### Sufficiency

Assume that both conditions hold. Then [`GEO-EQ-159`](#geo-eq-159) and
[`GEO-EQ-160`](#geo-eq-160) give nonnegative integers $N_{\alpha}$ and
$N_{\beta}$ with $N_{\alpha} + N_{\beta} = N$ and
$N_{\alpha} - N_{\beta} = 2\mathcal S \ge 0$. A state of $N$ electrons with
total spin $\mathcal S$ is constructed as follows. The argument uses
[`GEO-AS-004`](../../formulation/system/molecular-system.md#geo-as-004) and
[`GEO-AS-007`](../../formulation/system/molecular-system.md#geo-as-007).

**No electrons.** If $N = 0$, then $\mathcal M = 1$ and $\mathcal S = 0$. The
total-spin operators of zero electrons are empty sums, hence zero, and the
state without electrons is an eigenfunction of $\hat{\mathcal S}^2$ with
eigenvalue $0 = \mathcal S(\mathcal S + 1)$.

**The high-spin restricted determinant.** If $N \ge 1$, then
$N_{\alpha} \ge 1$. Choose $N_{\alpha}$ orthonormal spatial orbitals
$\psi_{1}, \ldots, \psi_{N_{\alpha}}$; they exist because the space of
one-electron spatial functions is infinite-dimensional. Let $\Phi$ be the
determinant in which the spin orbitals $\chi_{i\alpha}$ for
$i = 1, \ldots, N_{\alpha}$ and $\chi_{j\beta}$ for $j = 1, \ldots, N_{\beta}$
are occupied ([`NOT-EQ-006`](../../formulation/notation.md#not-eq-006)): the
first $N_{\beta}$ spatial orbitals are doubly occupied, and the remaining
$2\mathcal S$ are singly occupied by $\alpha$ electrons. These $N$ spin
orbitals are orthonormal, so $\Phi$ is normalized, and by
[`GEO-EQ-154`](#geo-eq-154) it is an eigenfunction of $\hat{\mathcal S}_z$
with $\mathcal M_S = (N_{\alpha} - N_{\beta})/2 = \mathcal S$.

For a normalized collinear determinant with $N_{\alpha} \ge N_{\beta}$ whose
$\alpha$ electrons occupy the orthonormal spatial orbitals
$\psi^{\alpha}_{i}$, $i = 1, \ldots, N_{\alpha}$, and whose $\beta$ electrons
occupy the orthonormal spatial orbitals $\psi^{\beta}_{j}$,
$j = 1, \ldots, N_{\beta}$, Loos (2026), Eq. (1.245), gives the expectation
value

<a id="geo-eq-166"></a>
**Equation `GEO-EQ-166`**

$$
\langle \hat{\mathcal S}^2 \rangle = \mathcal M_S (\mathcal M_S + 1) + N_{\beta} - \sum_{i=1}^{N_{\alpha}} \sum_{j=1}^{N_{\beta}} \left\lvert \langle \psi^{\alpha}_{i} \vert \psi^{\beta}_{j} \rangle \right\rvert^{2},
$$

where $\langle \psi \vert \psi' \rangle = \int \psi^{\ast}(\mathbf r) \psi'(\mathbf r) \mathrm{d}\mathbf r$
and $\mathcal M_S = (N_{\alpha} - N_{\beta})/2$. The superscripts $\alpha$ and
$\beta$ on spatial orbitals are local to this section. For $\Phi$,

<a id="geo-eq-167"></a>
**Equation `GEO-EQ-167`**

$$
\psi^{\alpha}_{i} = \psi_{i} \quad (i = 1, \ldots, N_{\alpha}), \qquad \psi^{\beta}_{j} = \psi_{j} \quad (j = 1, \ldots, N_{\beta}).
$$

By orthonormality $\langle \psi_{i} \vert \psi_{j} \rangle = \delta_{ij}$, and
because $N_{\beta} \le N_{\alpha}$ every $j$ has exactly one $i = j$ in the
range of the first sum:

<a id="geo-eq-168"></a>
**Equation `GEO-EQ-168`**

$$
\sum_{i=1}^{N_{\alpha}} \sum_{j=1}^{N_{\beta}} \left\lvert \langle \psi_{i} \vert \psi_{j} \rangle \right\rvert^{2} = \sum_{j=1}^{N_{\beta}} 1 = N_{\beta}.
$$

Substituting [`GEO-EQ-167`](#geo-eq-167), [`GEO-EQ-168`](#geo-eq-168), and
$\mathcal M_S = \mathcal S$ into [`GEO-EQ-166`](#geo-eq-166):

<a id="geo-eq-169"></a>
**Equation `GEO-EQ-169`**

$$
\langle \Phi \vert \hat{\mathcal S}^2 \vert \Phi \rangle = \mathcal S (\mathcal S + 1).
$$

**The expectation value forces an eigenfunction.** Let $V$ be the
finite-dimensional space spanned by the $N$-electron determinants built from
the $2N_{\alpha}$ spin orbitals $\chi_{i\alpha}$, $\chi_{i\beta}$,
$i = 1, \ldots, N_{\alpha}$. By
[`GEO-AS-007`](../../formulation/system/molecular-system.md#geo-as-007) the
spin operators act on the spin coordinates only and leave the spatial factors
of the spin orbitals unchanged, so $\hat{\mathcal S}^2$ and
$\hat{\mathcal S}_z$ map $V$ into itself; they are Hermitian and commute.
$V$ therefore has an orthonormal basis $\Phi_{1}, \ldots, \Phi_{d}$ of
simultaneous eigenfunctions, with $\hat{\mathcal S}^2 \Phi_{k} = \mathcal S_{k}(\mathcal S_{k} + 1) \Phi_{k}$
and $\hat{\mathcal S}_z \Phi_{k} = m_{k} \Phi_{k}$ (Loos (2026),
Eq. (1.238)), where $\mathcal S_{k} \ge 0$ and, by
[`GEO-EQ-156`](#geo-eq-156), $\lvert m_{k} \rvert \le \mathcal S_{k}$.
Eigenfunctions of the Hermitian operator $\hat{\mathcal S}_z$ with different
eigenvalues are orthogonal, so $\langle \Phi_{k} \vert \Phi \rangle = 0$
whenever $m_{k} \neq \mathcal S$, and

<a id="geo-eq-170"></a>
**Equation `GEO-EQ-170`**

$$
\Phi = \sum_{k : m_{k} = \mathcal S} c_{k} \Phi_{k}, \qquad \sum_{k : m_{k} = \mathcal S} \lvert c_{k} \rvert^{2} = 1 .
$$

Every $k$ in this sum has $\mathcal S_{k} \ge m_{k} = \mathcal S \ge 0$, and
$x \mapsto x(x + 1)$ is strictly increasing for $x \ge 0$. Hence

<a id="geo-eq-171"></a>
**Equation `GEO-EQ-171`**

$$
\langle \Phi \vert \hat{\mathcal S}^2 \vert \Phi \rangle = \sum_{k : m_{k} = \mathcal S} \lvert c_{k} \rvert^{2} \mathcal S_{k}(\mathcal S_{k} + 1) \ge \mathcal S (\mathcal S + 1),
$$

with equality exactly when $c_{k} = 0$ for every $k$ with
$\mathcal S_{k} > \mathcal S$. By [`GEO-EQ-169`](#geo-eq-169) equality holds.
$\Phi$ is then a combination of eigenfunctions of $\hat{\mathcal S}^2$ that
all have the eigenvalue $\mathcal S(\mathcal S + 1)$, so
$\hat{\mathcal S}^2 \Phi = \mathcal S(\mathcal S + 1) \Phi$: $\Phi$ is a state
of $N$ electrons with total spin $\mathcal S$ and projection
$\mathcal M_S = \mathcal S$. For $\mathcal S = 0$ this is the closed-shell
determinant, and the result agrees with Loos (2026), Eq. (1.243), which states
that such a determinant is a singlet.

```text
GEO-TR-005
From: GEO-EQ-166
To: GEO-EQ-171 (with equality), hence an eigenfunction of the square of the total spin
Using: GEO-EQ-154, GEO-EQ-156, GEO-EQ-159, GEO-EQ-160, GEO-EQ-167, GEO-EQ-168, GEO-EQ-169, GEO-EQ-170
Assumptions: GEO-AS-004, GEO-AS-005, GEO-AS-007
Verification: by inspection; exact matrix check planned (docs/verification/system.md)
```

### Consequence

A request that violates the conditions describes no state of $N$ electrons
and is rejected; a request that satisfies them describes at least the state
$\Phi$ above and is accepted. Whether a particular basis has enough orbitals
for $N_{\alpha}$ electrons is decided by the method module, not here.
