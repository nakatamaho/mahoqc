# G2 design: product basis and Hamiltonian in `gausslet_product`

2026-12-26, accepted by the owner the same day ([owner decisions](../notes/gausslet/g2-product-basis-notes.md#owner-decisions)); nothing of it is implemented yet. [Notes](../notes/gausslet/g2-product-basis-notes.md),
[formulation](../formulation/gausslet/product-basis.md),
[derivations](../derivations/gausslet/product-basis.md),
[verification](../verification/gausslet-product.md). It uses the [G1 module](gausslet-integrals.md) through its public headers.

<a id="module-and-layering"></a>
## Module and layering

A new module `gausslet_product` in **layer 2**, library only. It may depend on `core`, `linalg`, `system` and `gausslet` (layer 1). None of them depends on it, and it does
not depend on `basis`, `integrals` or `scf`.

| Owner | Content |
| --- | --- |
| `gausslet` | Everything on one axis: line, map, sites, weights, $T$, $I$, $P$, their records, the Gaussian sum. No element, charge or molecule |
| `system` | Elements, charges, positions in bohr, nuclear repulsion [`GEO-EQ-004`](../formulation/system/molecular-system.md#geo-eq-004) |
| `gausslet_product` | Centers and core sizes of the three axes from a molecule, product order, operators as factors, checks of weights, error bounds, dense matrices on request, content of the export |
| G3 | Orbitals, Fock operator, self-consistency |
| G4 | Executable, input keys, file format |

The pair densities of [`GPB-EQ-010`](../formulation/gausslet/product-basis.md#gpb-eq-010) are a reference for tests. They live in the tests and not in the library.
G2 needs no change of a G1 header.

## Interfaces

All in `mahoqc::gausslet_product`. The implementation may still adjust names; `Work` is the [preparation type](gausslet-integrals.md#accuracy-goals) of G1.

| Header | Content | Part |
| --- | --- | --- |
| `plan.hpp` | `ProductRequest<Real>`; `plan(molecule, request)` returning `ProductPlan<Real, Work>` with three axes, the Gaussian sum and all sizes, without any integral | A |
| `factors.hpp` | `ProductFactors<Real, Work>`: immutable, owns the factors, weights and records of three axes; `prepare_one_body(plan, line)` (A), `add_interaction(factors)` (B) | A, B |
| `operators.hpp` | `OneBody`, `KineticInverse` (A), `Interaction` (B): views on the factors with `apply(in, out, workspace)` | A, B |
| `errors.hpp` | [`GPB-EQ-103`](../derivations/gausslet/product-basis.md#gpb-eq-103), [`GPB-EQ-114`](../derivations/gausslet/product-basis.md#gpb-eq-114), [`GPB-EQ-107`](../derivations/gausslet/product-basis.md#gpb-eq-107) and [`GPB-EQ-111`](../derivations/gausslet/product-basis.md#gpb-eq-111), each source apart, for vectors of the caller | A, B |
| `dense.hpp` | $h$, $V$ and $\mathcal V$ as `linalg::Matrix` on request | A, B |
| `hamiltonian.hpp` | `HamiltonianData<Real, Work>`, the [content of the export](#export) | D |

**Request.** $\gamma_0$, a factor $f_{\rm c}$ with $c_A=f_{\rm c}\gamma_0/Z_A$, $\ell$, the box as a margin $B$ or as an explicit site range for each axis (small sets, tests), the accuracy of the integrals, the request of the Gaussian sum, and for each axis `both` or `first` ([alignment](#centers)). Nothing has a default. The line is a separate
argument, so bank, width and stages stay explicit. The factors keep a copy of it (some hundred numbers), so $P$ and $w$ always belong to the functions of $T$ and $I$.

**Plan.** For each axis: the map, first and last site, the center of each nucleus, and the distance of each projected nucleus from its nearest site. The plan builds the Gaussian sum itself and keeps it, so that $K$, $R_{\max}$ and the factors cannot belong to different sums. In addition $N$, the memory of the factors, of one application and of dense matrices, and the operations of one application. A caller can
refuse a plan before any cost arises.

**Vectors and order.** A vector is a contiguous `linalg` view of length $N$ with the order [`GPB-EQ-001`](../formulation/gausslet/product-basis.md#gpb-eq-001): $x$ runs fastest. The site label of position $i$ is $j^\nu_0+i$. $T$, $I$ and $P$ are complete symmetric
column-major matrices. G1 stores several centers one after the other, with the exponent running faster than the center. The builder calls it for one projection at a time, so here the exponent is the last index of every array. The merged term of the sum is the first. Input and output may not overlap. Matrices are real; a complex vector is applied as two real ones.

<a id="centers"></a>
## Centers, core sizes, alignment

1. Core sizes come from the charges. Nuclei are taken in the order of [`GPB-EQ-003`](../formulation/gausslet/product-basis.md#gpb-eq-003), so the first center of each axis is that of the smallest core.
2. On each axis apply [`GPB-EQ-003`](../formulation/gausslet/product-basis.md#gpb-eq-003). Merging changes the map only. The comparison uses the stored numbers of `Real`; a rounding there selects another valid map and not a wrong operator.
3. *One center:* on site zero. *Two centers:* with `both`, `align` of G1 puts both on sites or refuses; with `first`, only the first is put on a site and $\gamma=\gamma_0$. There is no silent change from one to the other. *More than two:* `first` is required.
4. For `first` with two centers the builder forms the map with $u_0=0$, evaluates $u$ at the first center and stores this value as $u_0$. No new function of G1 is needed.

A nucleus that is not on a site is accepted and reported. The cusp error is then larger, and no row of the promotion table is claimed for it.
A linear molecule should lie along a coordinate axis. The module does not rotate it.

## Preparation

- Axes with bitwise equal maps, sites and projections share one set of factors. For an atom this is one set, for a linear molecule along an axis two.
- $I$ is computed once for each distinct projection of a **nucleus**, not of a center. Nuclei with two bitwise equal projections form a group; their factors on the third axis are multiplied by $Z_A$ and added.
  Among the three choices of that axis the one with the fewest groups is taken, $z$ before $y$ before $x$ on a tie. With $K$ terms the attraction has $KN_{\rm g}$ products for $N_{\rm g}$ groups; a linear molecule along an axis has one.
- `prepare_one_body` needs neither $P$ nor any condition on the weights. A refusal in `add_interaction` leaves the one-body part usable.
- $P$ is computed once for each distinct axis and stored undivided, as G1 returns it. The interaction divides the vector before and after, which costs $2N$ divisions and keeps one meaning for the array.
- $R_{\max}$ must be at least the diagonal of the box spanned by the kept sites and all nuclei. The builder tests this and does not enlarge the request.
- Small sets of sites may need `more_sites` for $P$ ([decision P5 of G1](gausslet-integrals.md#pair-decisions-1226)); the refusal of G1 is passed on with the name of the axis.

*Scalar types.* All four. Factors are prepared in `Work` and rounded once to `Real` by G1; actions run in `Real`. Records and error fields stay in `Work`. binary32 tests the path and is not meant for energies at 1 mEh. High precision is tested on small sets only.

## Actions

For each term, in the order of increasing exponent, $x$, then $y$ in slices of constant $i_z$, then $z$; every stage is a product of `linalg`. The third stage adds to the result with the weight as factor. The kinetic terms follow the attraction, each as **one** stage and not
as a product with identities. `KineticInverse` has two such passes with the eigenvectors of the three $T$.

- *Workspace.* Two vectors of length $N$, given by the caller through a type that is made for one plan. The module allocates nothing in an action; the back end and the numbers of multiple precision may.
- *Threads.* The module is serial. The back end may use threads, by the [run-time model](runtime-model.md#threads). With one thread results repeat bit for bit. A parallel loop over terms would need one more vector for each block and a fixed order of the partial sums; it is not needed at the measured cost and not part of G2.
- <a id="rounding"></a>*Rounding.* [`GPB-EQ-111`](../derivations/gausslet/product-basis.md#gpb-eq-111) with the count of the complete action in place of $\nu_{\rm a}$. For $h$, with the stored factors of single nuclei as given arrays, it is $2(n_x+n_y)+(KN_{\rm g}+1)n_z+N_{\rm nuc}+2$: the terms of all $N_{\rm g}$ groups, the kinetic part, and the
  charge and sum in a group of at most $N_{\rm nuc}$ nuclei. For $\mathcal V$ it is $n_x+n_y+Kn_z+8$: on each side two products for the weight and one division. The positive sum is computed on request by the same code with absolute factors. Absolute values are taken **before** groups are formed, and kinetic and attraction parts are added as positive numbers.
  The field needs $\nu\epsilon<\frac12$ for the complete count and is refused otherwise; its last operations round up. Overflow is refused. The weight products of the interaction must stay finite and normal at every step, for the smallest and the largest weights of the axes in the order of evaluation; otherwise `add_interaction` is refused, because an underflow in a denominator can cost any relative accuracy.
  Underflow in the contractions, the groups and the numerators is covered by an allowance $a$: $8K(n_x+n_y+n_z)(N_{\rm nuc}+1)$ times the smallest normal number times the product of the largest $\omega_q$, charge $Z_A$, row sum of absolute elements of each axis, $|c|$ and, for $\mathcal V$, $1/w$ of each side, each taken as at least 1. As the positive sum can lose as much, $a$ is added to it **before** the inflation and once more to the result.
  The largest counts below are about 7500, thus $10^{-12}$ relative to the sum of absolute terms in binary64.

**Dense matrices.** `dense.hpp` takes a limit in bytes from the caller, tests $N^2$ against it with checked products before allocation, and refuses above it. Elements are formed from the factors directly and not by actions on unit vectors, so that both ways check each other.

## Errors

<a id="cross-terms"></a>
**One convention for cross terms (closes P8 of G1).** Every product of computed factors has a fixed order of its factors. The charge of factor $k$ is $e_k$ times the magnitudes of the earlier factors and the magnitudes **plus errors** of the later ones, as in
[`GPB-EQ-101`](../derivations/gausslet/product-basis.md#gpb-eq-101). So each cross term is counted once, in the field of the earlier factor, and the total does not depend on the order. This is what G1 already does for $XJ$; no number of G1 changes.
The order in G2 is: the weights $w$, then $x$, $y$, $z$. The term of the weights therefore contains the factors with their errors, and the terms of the factors only the computed weights, as in [`GPB-EQ-107`](../derivations/gausslet/product-basis.md#gpb-eq-107).

**Fields.** The record of a Hamiltonian names where an error comes from. Its fields are never merged into one number without the list:

| Field | Bound or estimate |
| --- | --- |
| `kinetic` | $ne$ for each axis, in [`GPB-EQ-114`](../derivations/gausslet/product-basis.md#gpb-eq-114) |
| `metric` | $\delta_{\mathcal S}$ of [`GPB-EQ-114`](../derivations/gausslet/product-basis.md#gpb-eq-114) from the measured overlaps, with their estimates added |
| `attraction` | [`GPB-EQ-103`](../derivations/gausslet/product-basis.md#gpb-eq-103), as operator norm. Grouping of nuclei is arithmetic and belongs to `rounding` |
| `interaction` | second term of [`GPB-EQ-107`](../derivations/gausslet/product-basis.md#gpb-eq-107) for given charges |
| `weights` | first term of [`GPB-EQ-107`](../derivations/gausslet/product-basis.md#gpb-eq-107) for given charges |
| `sum` | the numbers $\varepsilon_a$, $\varepsilon_l$, $\pi/\tau_+^2$, $\omega_\ast$ and the estimate of the stored weights and exponents. The library does **not** turn them into an energy: [`GPB-EQ-104`](../derivations/gausslet/product-basis.md#gpb-eq-104) and [`GPB-EQ-108`](../derivations/gausslet/product-basis.md#gpb-eq-108) need suprema and absolute integrals. The caller compares with a finer sum |
| `rounding` | [`GPB-EQ-111`](../derivations/gausslet/product-basis.md#gpb-eq-111) with the counts [above](#rounding) |

All of them inherit the word *estimate* from the records of G1. The error of the diagonal rule is not among them, because it is a property of the model and is [measured](../verification/gausslet-product.md#diagonal-share).

**Refusals.** Before allocation: a request that is not positive and finite; `both` with more than two centers; a count or product of sizes that is not representable; a dense matrix above the limit; $R_{\max}$ too small; a shift $\tau_0$ that is not positive and finite, or for which a computed denominator of [`GPB-EQ-008`](../formulation/gausslet/product-basis.md#gpb-eq-008) is not positive.
After the integrals of an axis: [`GPB-EQ-007`](../formulation/gausslet/product-basis.md#gpb-eq-007) not met, with axis, site, weight and ratio in the message; or a product of weights outside the normal [range](#rounding). This refuses `add_interaction` only.
For `rounding`: $\nu\epsilon\ge\frac12$. In an action: wrong length, overlap of input and output, a result that is not finite. Refusals of G1 and of `system` pass through unchanged, except that the axis is named.

<a id="export"></a>
## Content of the export

G2 defines what is exported as one value type, `HamiltonianData<Real, Work>`. File format, keys, checksums and versions belong to G4. The content must be enough to rebuild every operator without the line or the map:

| Group | Members |
| --- | --- |
| System | $Z_A$, $\mathbf R_A$ in bohr, charge, electron counts, $E_{\rm nuc}$ |
| Basis | bank, width, stages and transfer data that name the line; for each axis the stored map, site range, positions with radii, signed weights with record |
| Metric | the statement that it is the identity, and the measured defects |
| Sum | request, step, node range, exponents and weights, the merged term first, the three bounds |
| One-body | $T$ for each axis; $I$ for each axis and distinct projection, with the nuclei of each projection; groups and charges |
| Interaction | $P$ for each axis, **not** divided by the weights; the rule $(\mathbf i\mathbf i\vert\mathbf k\mathbf k)=\mathcal V_{\mathbf i\mathbf k}$ and that all other integrals are zero. If the interaction was refused or not prepared, the group is absent, and a status with the reason stands in its place |
| Conventions | order [`GPB-EQ-001`](../formulation/gausslet/product-basis.md#gpb-eq-001), chemists' order, hartree and bohr, scalar types and precisions of the arrays and of the records |
| Errors | all records and the fields that belong to no vector: `kinetic`, `metric`, `attraction`, `sum`, and, only if $P$ is present, the relative errors of the weights and the norms $p_q$, $\epsilon_q$ of each term. Without $P$ the weights have absolute errors only, because a refused weight may be zero. A reader can form [`GPB-EQ-107`](../derivations/gausslet/product-basis.md#gpb-eq-107) for its own charges |
| Dense | $h$ and $\mathcal V$ only if requested |

*Self-interaction.* The rule is meant for the operator $\frac12\sum\mathcal V_{\mathbf i\mathbf k}a^\dagger_{\mathbf i\sigma}a^\dagger_{\mathbf k\sigma'}a_{\mathbf k\sigma'}a_{\mathbf i\sigma}$. Written with site charges it has the additional one-body term $-\frac12\sum_{\mathbf i}\mathcal V_{\mathbf i\mathbf i}n_{\mathbf i}$
(also in [White (2026)](../references/bibliography.md#white-2026), Eq. (6)). The export says so, because a reader that forms $\frac12n\cdot\mathcal Vn$ alone would be wrong. The diagonal of $\mathcal V$ is available from the factors with $3K$ multiplications for each function.

<a id="costs"></a>
## Costs

$K=95$ for $\varepsilon=10^{-10}$, $R_{\max}=75$ and $\tau_{\max}=4\times10^4$ (the smaller $R_{\max}=55$ of the G1 pilot needs 94), W652, $\gamma_0=0.28$, $\ell=B=10$ bohr. One application counts $KN(n_x+n_y+n_z)$ multiply-adds; the kinetic part adds one term.
The factors are the distinct $I$ and $P$ that are exported; for two nuclei the actions need one further array with the grouped $I^z$.

| System | $n_x,n_y,n_z$ | $N$ | One vector | $I$ and $P$ | Grouped $I^z$ | $h$ or $\mathcal V$, one application | Measured, one thread, $h$ and $\mathcal V$ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| He | 37, 37, 37 | 50653 | 0.41 MB | 2.1 MB | – | $5.3\times10^8$ | 0.03 s, 0.04 s |
| H2, 1.4 bohr | 33, 33, 66 | 71874 | 0.57 MB | 11.6 MB | 3.3 MB | $9.0\times10^8$ | 0.05 s, 0.06 s |
| Be | 43, 43, 43 | 79507 | 0.64 MB | 2.8 MB | – | $9.7\times10^8$ | 0.06 s, 0.06 s |
| LiH, 3.015 bohr | 41, 41, 76 | 127756 | 1.0 MB | 15.7 MB | 4.4 MB | $1.9\times10^9$ | 0.10 s, 0.10 s |

The times are planning data from a [prototype](../notes/gausslet/g2-product-basis-notes.md#prototype) on a loaded host. Preparation is dominated by the pair factors, 16 to 40 s for each distinct axis. Dense $h$ and $\mathcal V$ need $8N^2$ bytes each: 4.3 MB for $9^3$ functions, 20 to 131 GB for the systems above.
