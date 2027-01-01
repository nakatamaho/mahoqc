# G2 design: product basis and Hamiltonian in `gausslet_product`

2026-12-26, accepted by the owner the same day ([owner decisions](../notes/gausslet/g2-product-basis-notes.md#owner-decisions)). Parts A and B are implemented in the
module [`gausslet_product`](../../modules/gausslet_product), see the records of [A](../verification/gausslet-product.md#part-a-record) and [B](../verification/gausslet-product.md#part-b-record) and what the implementation decided for [A](#implementation-a) and [B](#implementation-b). Part C adds [test code](#implementation-c) and nothing to the library. Part D, the [content of the export](#export) and the rebuild from it, is implemented; a review and a second look were judged and corrected, and a last check on 2026-12-27 accepted the corrections, see its [record](../verification/gausslet-product.md#part-d-record) and [what was decided](#implementation-d). [Notes](../notes/gausslet/g2-product-basis-notes.md),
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

All in `mahoqc::gausslet_product`. `Work` is the [preparation type](gausslet-integrals.md#accuracy-goals) of G1.

| Header | Content | Part |
| --- | --- | --- |
| [`plan.hpp`](../../modules/gausslet_product/include/mahoqc/gausslet_product/plan.hpp) | `ProductRequest<Real>`; `plan<Work>(molecule, request)` returning `ProductPlan<Real, Work>` with three axes, the Gaussian sum and all sizes, without any integral | A |
| [`factors.hpp`](../../modules/gausslet_product/include/mahoqc/gausslet_product/factors.hpp) | `ProductFactors<Real, Work>`: immutable, owns the factors, weights and records of three axes; `prepare_one_body(plan, line)` (A), `add_interaction(factors)` (B) | A, B |
| [`operators.hpp`](../../modules/gausslet_product/include/mahoqc/gausslet_product/operators.hpp) | `Workspace<Real>`; `OneBody`, `KineticInverse` (A), `Interaction` (B): views on the factors with `apply(in, out, workspace)`, for the inverse with the shift as first argument | A, B |
| [`errors.hpp`](../../modules/gausslet_product/include/mahoqc/gausslet_product/errors.hpp) | [`GPB-EQ-103`](../derivations/gausslet/product-basis.md#gpb-eq-103), [`GPB-EQ-114`](../derivations/gausslet/product-basis.md#gpb-eq-114), [`GPB-EQ-107`](../derivations/gausslet/product-basis.md#gpb-eq-107) and [`GPB-EQ-111`](../derivations/gausslet/product-basis.md#gpb-eq-111), each source apart, for vectors of the caller; [`GPB-EQ-106`](../derivations/gausslet/product-basis.md#gpb-eq-106) is the second term of the third | A, B |
| [`dense.hpp`](../../modules/gausslet_product/include/mahoqc/gausslet_product/dense.hpp) | $h$ (A), the attraction $V$ and the interaction $\mathcal V$ (B) as `linalg::Matrix` on request | A, B |
| [`hamiltonian.hpp`](../../modules/gausslet_product/include/mahoqc/gausslet_product/hamiltonian.hpp) | `HamiltonianData<Real, Work>`, the [content of the export](#export); `export_hamiltonian(molecule, factors, request)`; `rebuild_factors(data)`, which returns `ProductFactors` | D |

**Request.** $\gamma_0$, a factor $f_{\rm c}$ with $c_A=f_{\rm c}\gamma_0/Z_A$, $\ell$, the box as a margin $B$ or as an explicit site range for each axis (small sets, tests), the accuracy of the integrals, the request of the Gaussian sum, and for each axis `both` or `first` ([alignment](#centers)). Nothing has a default. The line is a separate
argument, so bank, width and stages stay explicit. The factors keep a copy of it (some hundred numbers), so $P$ and $w$ always belong to the functions of $T$ and $I$.

**Plan.** For each axis: the map, first and last site, the center of each nucleus, and the distance of each projected nucleus from its nearest site. The plan builds the Gaussian sum itself and keeps it, so that $K$, $R_{\max}$ and the factors cannot belong to different sums. In addition $N$, the memory of the factors, of one application and of dense matrices, and the operations of one application. A caller can
refuse a plan before any cost arises.

**Vectors and order.** A vector is a contiguous `linalg` view of length $N$ with the order [`GPB-EQ-001`](../formulation/gausslet/product-basis.md#gpb-eq-001): $x$ runs fastest. The site label of position $i$ is $j^\nu_0+i$. $T$, $I$ and $P$ are complete symmetric
column-major matrices. G1 stores several centers one after the other, with the exponent running faster than the center. The builder calls it for one projection at a time, so here the exponent is the last index of every array. The merged term of the sum is the first. Input, output and workspace may not overlap. Matrices are real; a complex vector is applied as two real ones.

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
- $P$ is computed once for each distinct axis and stored undivided, as G1 returns it. The interaction divides the vector before and after, which keeps one meaning for the array. The divided input stands in a buffer that every term overwrites, so it is formed again for each term: $(K+1)N$ divisions in place of $2N$, and no third vector.
- $R_{\max}$ must be at least the diagonal of the box spanned by the kept sites and all nuclei. The builder tests this and does not enlarge the request.
- Small sets of sites may need `more_sites` for $P$ ([decision P5 of G1](gausslet-integrals.md#pair-decisions-1226)); the refusal of G1 is passed on with the name of the axis. The accuracy in the request has this number, one for all axes.

*Scalar types.* All four. Factors are prepared in `Work` and rounded once to `Real` by G1; actions run in `Real`. Records and error fields stay in `Work`. binary32 tests the path and is not meant for energies at 1 mEh. High precision is tested on small sets only.

## Actions

For each term, in the order of increasing exponent, $x$, then $y$ in slices of constant $i_z$, then $z$; every stage is a product of `linalg`. The third stage adds to the result with the weight as factor. The kinetic terms follow the attraction, each as **one** stage and not
as a product with identities. `KineticInverse` has two such passes with the eigenvectors of the three $T$.

- *Workspace.* Two vectors of length $N$, given by the caller through a type that is made for one plan and does not show them. The module allocates nothing in an action; the back end and the numbers of multiple precision may.
- *Threads.* The module is serial. The back end may use threads, by the [run-time model](runtime-model.md#threads). With one thread results repeat bit for bit. A parallel loop over terms would need one more vector for each block and a fixed order of the partial sums; it is not needed at the measured cost and not part of G2.
- <a id="rounding"></a>*Rounding.* [`GPB-EQ-111`](../derivations/gausslet/product-basis.md#gpb-eq-111) with the count of the complete action in place of $\nu_{\rm a}$. For $h$, with the stored factors of single nuclei as given arrays, it is $2(n_x+n_y)+(KN_{\rm g}+1)n_z+N_{\rm nuc}+2$: the terms of all $N_{\rm g}$ groups, the kinetic part, and the
  charge and sum in a group of at most $N_{\rm nuc}$ nuclei. For $\mathcal V$ it is $n_x+n_y+Kn_z+8$: on each side two products for the weight and one division. The positive sum is computed on request by the same code with absolute factors. Absolute values are taken **before** groups are formed, and kinetic and attraction parts are added as positive numbers.
  The field needs $\nu\epsilon<\frac12$ for the complete count and is refused otherwise; its last operations round up. Overflow is refused. The weight products of the interaction must be finite and in the normal range at every step, for the smallest and the largest weights of the axes in the order of evaluation, $(w^yw^z)w^x$; otherwise `add_interaction` is refused, because an underflow in a denominator can cost any relative accuracy. <a id="smallest-normal"></a>The smallest normal number itself is accepted where it is the exact or the correctly rounded result. With gradual underflow it always is. MPFR has no subnormal numbers and rounds up to it from everything just above half of it, so there the operation is repeated with four times its first operand, which is out of reach of the end of the range, and must give four times that number. The core sizes obey the same rule, for their product and for the quotient.
  Underflow in the contractions, the groups and the numerators is covered by an allowance $a$: $8K(n_x+n_y+n_z)(N_{\rm nuc}+1)$ times the smallest normal number times the product of the largest $\omega_q$, charge $Z_A$, row sum of absolute elements of each axis, $|c|$ and, for $\mathcal V$, $1/w$ of each side, each taken as at least 1. As the positive sum can lose as much, $a$ is added to it **before** the inflation and once more to the result.
  The largest counts below are about 7500, thus $10^{-12}$ relative to the sum of absolute terms in binary64.

**Dense matrices.** `dense.hpp` takes a limit in bytes from the caller, tests $N^2$ against it with checked products before allocation, and refuses above it. Elements are formed from the factors directly and not by actions on unit vectors, so that both ways check each other.
<a id="dense-range"></a>*Range.* A dense element has no error field, so its range is kept by the evaluation. Each factor of an axis, each weight of a site and the coefficient of each term ($\omega_q$ for $\mathcal V$, $-Z_A\omega_q$ for the attraction) is split once into a value between $\frac12$ and 2 and a power of two. The product $Z_A\omega_q$ is formed before that in the working type, and its overflow is refused. Products add the exponents, the terms are added one by one in the order of the plain sum, the weights divide after that, and the power is applied last. So no intermediate number is lost or overflows after the splitting. After each addition the running sum is again a value between $\frac12$ and 2 and a power of two, and a sum that vanishes takes over the next term as it is. An addition brings only its two operands to the larger exponent, so a term counts however small it is against terms that have cancelled before.
**Rule for leaving out.** With $p$ bits, the operand with the lower exponent is left out if its exponent is lower by $p+2$ or more.
*This changes no sum.* Let the operands be $a=x2^e$ and $b=y2^f$ with $\frac12<|x|,|y|<2$ and $e-f\ge p+2$, so that $|b|<2^{f+1}\le2^{e-p-1}$. If $|x|<1$, then $|a|$ lies strictly between $2^{e-1}$ and $2^e$, and both neighbors of $a$ with $p$ bits are $2^{e-p}$ away. If $|x|=1$, the neighbor of smaller magnitude is $2^{e-p}$ away and the other one twice that; if $|x|>1$, both are $2^{e-p+1}$ away.
So $|b|$ is less than half the distance to either neighbor, whatever the signs are. The exact sum is nearer to $a$ than to any other number, a tie is impossible, and every rounding to nearest gives $a$. This uses $p$ and nothing else of a type; MPFR rounds to nearest like the others. If the exponents differ by less, bringing $b$ to the exponent $e$ is exact, because $|y|2^{f-e}>2^{-p-2}$ is far inside the normal range of every type. The one rounding of the addition is then that of the plain sum.
When every intermediate number that is not zero, rounded to $p$ bits with exponents of any size, is in the normal range, the result is therefore that of the plain sequence of operations, bit for bit, cancellation included: a power of two changes no rounding, and each operation has the operands of the plain one. Outside it is what the plain sequence would give with exponents of any size. What remains is the end of the range itself: the last conversion of an element below the normal range adds an error of at most its last unit there (MPFR: the smallest number), and an element above the range is refused. The [tests](../verification/gausslet-product.md#b-recheck) compare with integers, bit by bit.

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

**Refusals.** Before allocation: a request that is not positive and finite; a core size $c_A$, or its product before the division by $Z_A$, outside the [normal range](#smallest-normal), because it could have lost bits; `both` with more than two centers; a count or product of sizes that is not representable; a dense matrix above the limit; $R_{\max}$ too small; a shift $\tau_0$ that is not positive and finite, or for which a computed denominator of [`GPB-EQ-008`](../formulation/gausslet/product-basis.md#gpb-eq-008) is not positive and finite.
After the integrals of an axis: [`GPB-EQ-007`](../formulation/gausslet/product-basis.md#gpb-eq-007) not met, with axis, site, weight and ratio in the message; or a product of weights outside the [range](#rounding). This refuses `add_interaction` only.
For `rounding`: $\nu\epsilon\ge\frac12$. In an action: wrong length, overlap of any two of input, output and workspace, a result that is not finite. For given arrays: a wrong number of arrays; a matrix element, site or weight that is not finite; an error of a site or a part of an error record that is negative or not finite, for pair factors every error part of `PairRecord` and not only those of its sum. For an accessor: an axis, nucleus, term or group that does not exist. Refusals of G1 and of `system` pass through unchanged, except that the axis is named.

<a id="implementation-a"></a>
## Clarified in implementation (G2 part A)

- *Module.* Templates only, so the library is an interface target without a source file.
- *Plan.* `ProductPlan` is immutable: it has read access to charges, positions, three `AxisPlan`, the sum, the shared sets, the groups and `ProductSizes`, and only `plan()` makes one. Sets, groups and sizes follow from the nuclei and the axes in the one internal function that forms the object, so they cannot become stale, and the later steps rely on them without another check. A move of a plan or of the factors is a copy, and neither can be assigned, so that none is left incomplete, not even when an allocation fails. A holder replaces the whole object, for example with `std::optional::emplace`. Plan and factors exist only for the pairs of types that G1 prepares. The kind of alignment is `OnSites::both` or `OnSites::first`, the box a `std::variant` of the margin and three ranges of labels.
  Projections are compared as numbers, so that $-0$ equals $0$.
- *Sizes.* `factor_bytes` counts $T$, $I$ and the measured overlap of the distinct axes, `grouped_bytes` the added arrays of groups with more than one nucleus, `operations` the attraction and the kinetic part. A plan is refused if any of the sizes is not representable, also the bytes of a dense matrix that nobody has asked for. This is the conservative reading of "a count or product of sizes".
- *Range of the sum.* The box is spanned by the computed positions of the first and the last site, each moved outward by its radius, and by all nuclei; the diagonal is rounded up. The test comes after the sizes.
- *Refusals of other modules.* The axis stands in front of the message, for example "Axis y: Alignment lowers the strength below three quarters". For axes that share one set it is the first of them. A molecule without a nucleus is refused by `system` before the plan.
- *One nucleus in a group.* No array is added; the charge multiplies the weight of the term. This is the one product that the [count](#rounding) has for it.
- *Construction from given arrays.* `ProductFactors` has a public constructor that takes a plan, a line and the arrays by constant reference, copies them, checks the copies and forms the groups. So no reference that the caller keeps reaches the factors or the line. The transfer without a copy is private and only for arrays that `prepare_one_body` or the positive sum has just made; `prepare_one_body` copies the line as well.
  The checks cover the number and sizes of the arrays, the values of all matrices, sites and weights, and the errors of the sites and of all records, that of the weights included. The sign and the size of the weights are the condition of `add_interaction`. Not checked: the symmetry of the matrices, the contents of the line, and that both belong to the maps.
- *Access.* All accessors are constant. The matrices of a temporary object of factors are refused at compile time, as for `linalg::Matrix`; other references follow the lifetime of their object, and the factors must outlive a `OneBody`. A workspace that was moved from is empty and refused.
- *Shifted inverse.* The object diagonalizes the three $T$ once, and the shift is an argument of each action, because an eigensolver changes it with its energy. The refusals of the shift are therefore made in the action. The shift is taken by value, because it may be an element of the output. The object cannot be copied or moved. It has no error field, neither for its rounding nor for underflow: it is a preconditioner, and no result may be taken from it without a residual formed by `OneBody`.
- *Kinetic part.* `OneBody::kinetic` applies $T$ alone. [`GPB-EQ-114`](../derivations/gausslet/product-basis.md#gpb-eq-114) needs $c\cdot\hat Tc$.
- *Fields.* `one_body_errors` returns `kinetic`, `metric` and `attraction`; `form` combines them for a unit vector by [`GPB-EQ-114`](../derivations/gausslet/product-basis.md#gpb-eq-114). $\delta^\nu_{\mathcal S}$ is the largest row sum of $\lvert\hat S^\nu-1\rvert$ plus $n_\nu$ times the estimate of an element. Each result is multiplied by $1+2^{-20}$ for the roundings of its own evaluation in `Work`; this is enough for fewer than $2^{30}$ summands, and more are refused.
  A product of two positive numbers that falls below the normal range of `Work` is replaced by the smallest normal number, also in the conversion of a record. So underflow never makes a field smaller than its formula.
  The numbers of `sum` are those of the `GaussianSum` in the plan and are not copied.
- *Overlap.* The two vectors of `Workspace` are private. Every action and `one_body_rounding` compare input and output with both and refuse a common element before anything is written. A reason of a refusal is copied only if it is needed, so an action in binary32 or binary64 allocates nothing.
- *Rounding.* `one_body_rounding` returns the bound of every element in `Work`. It copies the factors with absolute elements and allocates; it is no part of an action. The factor $\nu\epsilon/(1-2\nu\epsilon)$ is a function of its own, because no basis of a test reaches its refusal.

<a id="implementation-b"></a>
## Clarified in implementation (G2 part B)

- *A new object.* `add_interaction(factors)` returns new `ProductFactors` with the pair factors and leaves the given ones as they are, also after a refusal. An object has pair factors for its whole life or never; `has_interaction()` tells which. A second call is refused. `Interaction`, `interaction_matrix`, `interaction_errors` and `interaction_rounding` refuse factors without an interaction.
- *The mapped basis is kept.* `prepare_one_body` keeps the `MappedBasis` of each distinct axis as a shared constant object, and copies of the factors share it. A second construction would cost about 5 s in binary128 and 39 s in MPFR-256 for each axis. No reference to it leaves the module. Factors from given arrays have none; for them `add_interaction` builds it from the line and the map.
- *Condition on the weights.* It is tested before any pair factor is computed, and again in the constructor, so factors from given arrays obey it too. `weight_ratio()` of G1 gives only the smallest ratio, and no header of G1 changes; the module therefore forms $w\sqrt\kappa/\bar w$ for each site from the density of the map and the integral of the line. The message has the axis, the label of the site, the weight, the ratio and the estimated error.
  The condition and the range of the products are internal functions of arrays, because weights exactly at a limit do not come from G1. The single weights must be in the same range. An axis without weights is refused.
- *Divided charges.* `Workspace` keeps its two vectors. The divided input is formed again for each term, because the last stage has overwritten it; this takes about a tenth of the time of an action ([measured](../verification/gausslet-product.md#part-b-record)). The count of the [roundings](#rounding) is the same. The divided charges must be finite.
- *Allowance for underflow.* For $\mathcal V$ there are no nuclei, so the factor $N_{\rm nuc}+1$ and the charge are one. $1/w$ of a side is that of the product of the smallest weights.
- *Fields.* `interaction_errors(factors, q, q')` returns the two terms of [`GPB-EQ-107`](../derivations/gausslet/product-basis.md#gpb-eq-107), `weights` and `interaction`; the second is [`GPB-EQ-106`](../derivations/gausslet/product-basis.md#gpb-eq-106). The positive form is one more action in `Work`, with its own allowance for products below the normal range. The norms of [`GPB-EQ-102`](../derivations/gausslet/product-basis.md#gpb-eq-102) carry $1+\delta^\nu_{\mathcal S}$. The form with absolute elements belongs to single elements and stays in the tests, as
  [`GPB-EQ-108`](../derivations/gausslet/product-basis.md#gpb-eq-108) does.
- *Sizes.* `ProductSizes` has two more numbers, `pair_bytes` and `interaction_operations`. Neither can be too large if the older ones are not, so no plan is refused that was accepted before.
- *More sites.* The accuracy of the request already has `more_sites`. One number for all axes is enough, so the request is unchanged. More sites also enlarge the halo of $w$, $T$ and $I$.
- *Sum of a test.* The internal function that forms a plan from its parts is the entry; the public request has no such member.

<a id="implementation-c"></a>
## Clarified in implementation (G2 part C)

Test code only; no header of the library changed. Mathematics: [`GPB-EQ-009`](../formulation/gausslet/product-basis.md#gpb-eq-009), [`GPB-EQ-010`](../formulation/gausslet/product-basis.md#gpb-eq-010), [`GPB-EQ-110`](../derivations/gausslet/product-basis.md#gpb-eq-110), [`GPB-EQ-113`](../derivations/gausslet/product-basis.md#gpb-eq-113).

| File | Content |
| --- | --- |
| [`complete.hpp`](../../modules/gausslet_product/tests/complete.hpp) | primitives of an axis, both rules for $\hat P$, amplitudes $F$, pair densities $D$, the contraction, the [independent evaluation](../verification/gausslet-product.md#c-samples) from samples of the density, the norms of the cuts |
| [`test_complete.cpp`](../../modules/gausslet_product/tests/test_complete.cpp) | probe: reads commands, prints numbers only |
| [`solver.hpp`](../../modules/gausslet_product/tests/solver.hpp) | the solver for the lowest roots of $h$, taken out of the probe of parts A and B and shared by both |
| [`complete_gausslet.py`](../../tools/symbolic/complete_gausslet.py) | checker: expected values, limits, gate, the rule for quoting a value, *unresolved* and *error*; the last sum over the terms with own weights; the [records](../verification/gausslet-product.md#c-records) |

- *Types.* The code is templated over the type of the large arrays and a wide type for amplitudes, positions, norms and last sums. The measurements use binary64 with binary128. Builds without binary128 use binary64 for both and run the default tests only.
- *Two rules.* Both rules take a node, an exponent and the primitives, and return a complete symmetric matrix over all products of an axis. They share the map, the table of primitives and the contraction, and nothing of the quadrature. What they share after the factors is tested by the independent evaluation, which uses the map, the amplitudes and the matrix product only. Differences of positions are formed from numbers in two parts, so that the leading parts cancel without an error.
- *Density.* One array for all orbitals of a sum. For orbitals even in $x$ and $y$ only $a_x,a_y\ge0$ are stored, and the factors are folded once for each term. The evenness holds in every bit, because the solver of the tests averages a vector with its mirror image.
- *Contraction.* Twelve blocks of slices of $z$, at least 8 slices each. Every block reads the density once, and with small blocks the speed of the memory limits 16 tests that run together. Ranges of zeros in the factors of sharp Gaussians are skipped. If both densities are one object only the blocks with $z\ge z'$ are formed. Two different densities use all blocks. They occur in small tests only: a density cut on one leg, and [`GPB-EQ-009`](../formulation/gausslet/product-basis.md#gpb-eq-009) from its definition.
- *Records.* One for each test, with its data, if any, and its completion, written after all checks. There is no other way for data to reach another test.
- *Orbitals.* Each process computes the orbitals again and prints a digest of all their bits. The records of one system must agree in it, so that all integrals belong to the same numbers. This needs one thread of the back end, which the tests set.
- *Pointers.* The loop over pairs of amplitudes tests that the elements it uses lie in their rows before it forms a pointer, in every build. A row without a value is left before its pointer.
- *Terms.* The probe prints each term without its weight. So the checker owns the sum over the terms and can compare each of them.
- *Kinetic form.* That of the bound of the cuts is computed in the wide type from the stored matrices, because the roundings of an action in binary64 are in no part of $U$. The action allowance contains the last inner product.
- *Refusals.* A charge $c_{\mathbf i}c'_{\mathbf i}$ below the normal range is refused, since no part of $U$ contains the loss. A refusal makes the integral *unresolved*. Places outside a factor, samples without a node and every use of orbitals that were not given for the present plan are refused as well; a new plan removes the old orbitals.
- *Kept factors.* The probe can keep the factors of small sets between commands. A measurement never does, because the factors of a complete run need several GiB.

<a id="implementation-d"></a>
## Clarified in implementation (G2 part D)

- *Members.* The groups of the [table](#export) are `system`; `line`, `axes` and `sets` for the basis; `metric`; `sum`; `one_body`; `status`, `reason` and `interaction`; `conventions`; `errors`; `dense`. The arrays stand once for each distinct set in `sets`, with their records: positions, weights, overlap, $T$ and $I$. `axes[i].set` tells which set belongs to an axis; `interaction->pairs` has the same order. Nothing beyond the table is exported. So `center`, `distances` and the accuracy of the request are missing in a rebuilt plan; no operator needs them, and their type says so.
- *A value.* `HamiltonianData` owns all its numbers and text. A move is a copy, so no source is left empty. An assignment copies first and then exchanges members without an exception, so a failed one leaves the old value. The members are public, because G4 must fill them from a file; therefore nothing is believed later: `rebuild_factors` checks everything each time. It copies too, so data and factors never share a number.
- *Rebuild.* The result is an ordinary `ProductFactors`, and all operators, matrices and fields of parts A and B work on it without a change. It has no line: `line()` refuses, and so does a new export or `add_interaction`. The bank, the numbers of the line and the parameters of the maps are only names of the functions. No function of the line and no map is evaluated at a site or node; their numbers are [compared with each other](#checks).
- *Request of the sum.* A plan now keeps it, since the export contains it. Only a sum that a test gives has none; then the bounds of the sum are absent as well.
- *Interaction.* `status` is `present`, `not_prepared` or `refused`. The caller passes the text of the refusal by `add_interaction`; the factors do not remember it. Without an interaction neither $P$ nor the norms nor a dense $\mathcal V$ exist, and the weights may have any sign.
- *Norms.* `errors.interaction` has $\rho_\nu$, $p_q$ and $\epsilon_q$ for each axis, without the reserve $1+2^{-20}$ of the fields, because the reader still has to form products and sums.
- *Text.* The conventions, the rule and the statement on the self-interaction are fixed sentences. The rebuild accepts these sentences, types and precisions only.
- *Order of the checks.* (1) conventions; (2) status; (3) **all lengths** against each other, before anything is copied: a refusal of a length allocates nothing but short texts (the row of the metric and the terms have the lengths that follow from the stages, the fine overlaps and the labels of the nodes); (4) nuclei, electrons, repulsion; (5) line; (6) projections, centers, strengths; (7) sum; (8) plan, that is shared sets and groups by the code of part A; (9) values, records, symmetry, grid, sites, weights, box; then the arrays are copied; (10) range of the products of weights and of the charges times the factors; (11) numbers that follow from others: error fields, norms and dense matrices.
  The comparison of a dense matrix forms its elements one by one and needs no second matrix.
- *Contradictions.* The data are refused if they contradict themselves; the relations are in [the next section](#checks). `export_hamiltonian` makes the factors again from its own result and drops them. So it never returns data that the reader would refuse. Every limit but one of [resources](#windows) is meant to be one that the integrals of G1 keep for each accepted request; where only a wide bound is certain, the wide one is used. A [sweep](../verification/gausslet-product.md#part-d-record) looks for exceptions; it is no proof. Arrays that a caller made by hand need records that G1 could have written.
- *Cost of the export.* With $A$ the storage of all arrays of the factors, the original, the data and the factors made again exist together: $3A$, and in addition the plan, the sums over the groups and the norms twice. The arithmetic is that of the fields twice and of the requested matrices twice, because the trial forms their elements again. It also forms the row of the metric again and passes once over all terms, values and records. `rebuild_factors` alone holds the data and one copy, $2A$.
  A matrix is formed first and then copied into the data. So with $D$ bytes for one matrix the export holds up to $2D$ for one and $3D$ for both. The latter needs that the compiler returns the data without a copy, which C++ permits but does not demand; else the copy at the end makes it $4D$. `dense_limit` limits $D$ only. The trial needs no further matrix.
- *Failure.* Only errors of MahoQC inside the rebuild are translated, see *Kinds*; a refusal by the export itself or by the dense matrices keeps its kind and text. A failed allocation (`std::bad_alloc`) passes through both functions. In each case nothing is returned, and the factors or data that were given are as before.
- *Exact comparison.* The numbers of step 11 and the repulsion must agree in every bit. They come from sums, products, quotients and roots, which are correctly rounded, and no build allows fused operations. The sign of a zero counts, and infinite numbers never agree. The row of the metric of the line is compared in the same way. The numbers of the **sum** are compared to 128 units of the array type, because another library may round an exponential or a logarithm in another way. The fine overlaps, the offset of a map and the places of the sites have tolerances of their own, below. ([Owner decision](../verification/gausslet-product.md#d-plan) of 2026-12-27.)
- *Kinds.* A refusal of the data, whatever its kind inside, is `invalid_input` and begins with "Hamiltonian data:".
- *Not seen by a rebuild:* a changed element that keeps the largest one of its matrix and all fields, if no dense matrix is there; the ratio of the weights in [`GPB-EQ-007`](../formulation/gausslet/product-basis.md#gpb-eq-007), which needs the map; whether weights and the name of the bank belong to the line; the exact place of a site between the two limits below. Consistency is not integrity; checksums belong to G4.
- *Changes of older headers.* The checks of given arrays, the norms of one term and the loop over dense elements became functions of their own, so that both ways use the same code; the line of the factors is optional. No result [changed](../verification/gausslet-product.md#part-d-record).

<a id="checks"></a>
## Checks of exported data

Each relation is one that G1 or parts A and B enforce or use when they form the numbers. "Exact" means every bit. Every member is in the table; the last column says what stays open and why. No relation needs the map, a function of the line or an integral.

| Members | Relation | Set by | Not tested |
| --- | --- | --- | --- |
| Charges, positions, charge, electrons, repulsion | elements 1 to 118, finite, count and multiplicity, [`GEO-EQ-004`](../formulation/system/molecular-system.md#geo-eq-004) exact | `system` | nothing |
| Spacing, width, stages, domain of the line | spacing 1 without error, equal widths up to 1024, one bank name for each stage, domain at most 4096 | `assemble`, `MappedBasis` | the name of the bank (text of the caller) |
| Amplitudes, their radii, preparation, weighted bounds | centered, symmetric, bounds nonnegative and not decreasing, the first equal to the preparation | `gram_row`, `assemble` | the amplitudes themselves: only their row of the metric is known |
| Fine overlaps, radii, tail | $S_n=\exp(-n^2/4\rho^2)$ of [`GLT-EQ-101`](../derivations/gausslet/gausslet.md#glt-eq-101) to its rounding, first omitted one at most $\epsilon^2$, tail at least twice this | `receive_fine` | an upper limit of the tail; it is a bound and may be generous |
| Row of the metric and its four bounds; budget of the metric | $1+\lfloor(n_{\rm taps}-1+n_{\rm fine}-1)/3^{\rm stages}\rfloor$ numbers; made again by `gram_row`, exact | `assemble` | the other budgets: requests of the caller |
| Projections, nuclei, sets, groups, charged axis | from the positions and maps, exact | `Planner` | nothing |
| Centers, cores | [`GPB-EQ-003`](../formulation/gausslet/product-basis.md#gpb-eq-003) again; the cores are in the ratio of the charges | `choose_centers` | $f_{\rm c}$ (not exported) |
| Strength, outer spacing, offset | one spacing; one strength, lowered by a quarter at most for two centers; first center on site zero, [`GCM-EQ-003`](../formulation/gausslet/mapped-integrals.md#gcm-eq-003) | `plan`, `align` | whether two centers were asked to be on sites (not exported) |
| Labels, positions, radii | within the domain; $1/\ell\le\rho\le1/\ell+\sum1/(\gamma c)$ limits each distance from the first center and from the neighbor; radius within the limit for nodes | [map](../derivations/gausslet/mapped-integrals.md), `MappedBasis` | the exact place (needs the map) |
| Request, step, nodes, terms and bounds of the sum | formulas of [`CGS-EQ-001`](../formulation/gausslet/mapped-integrals.md#cgs-eq-001) and [`CGS-EQ-002`](../formulation/gausslet/mapped-integrals.md#cgs-eq-002) for the stored step; step, first and last node follow from the request; at most $2^{20}$ terms, but **no such limit for the labels** of the nodes, only that of the integer arithmetic; box within the range | `coulomb_sum`, `plan` | nothing with a request; without one only the form |
| Values of all matrices | finite, symmetric with the sign of zero; the largest one is that of the record, exact; overlap within the goal of the identity | `attempt`, `PairSum`, `MappedBasis` | the values (need line and map); a dense matrix shows them |
| Weights | largest one as in the record; with an interaction positive, error at most $2^{-10}$ of each, products normal | `weigh`, part B | ratio to the regular weights (needs the map) |
| Records: step, nodes, halo, window, halved | one grid for all arrays, one halo for each axis, numbers of nodes from them; one step for the exponents of a center, rule V from one exponent on; both steps and the window [possible](#windows) | `MappedBasis`, `gaussian_factors` | which exponent begins rule V (needs the density); whether both steps belong to this line |
| Records: largest, scale, seven error parts | scale is the largest element or the floor; conditions of an accepted array with the weakest goal that the grid allows; the rounding contains that of the array type; no position error of $S$ and $T$, no observed change where none is made | `attempt`, `power`, `kinetic` | the size of the parts below the goal (need the integrals); the goal itself is not exported |
| Pair records: further 14 numbers | maxima of the parts, exact; uniform and local nodes add up; the local ones do not get fewer with the exponent, except from a halved rule to one that is not; `compared`, `row`, `column`, asymmetry and `before` in their ranges; window and `unresolved` [possible](#windows), also where the record has no window | `PairSum::attempt`, `acceptable` | their values within these ranges |
| Status, reason, rule, flags, conventions, precisions | fixed texts; they belong together | this module | the text of a refusal |
| Error fields, norms, dense matrices | formed again, exact | parts A and B | nothing |

<a id="windows"></a>
*Steps and windows.* Let $s$ be the steps for each site of rule U, $h$ the first step of rule V, $b$ the bits of the goal and $y$ the inverse square of the width of a primitive in sites. G1 takes $s=8$, $h=1/2$ up to $b=16$ and $s=12$, $h=0.35$ up to $b=48$. Beyond, with $N=(b+4)\ln2\ge53\ln2$,
$s$ is the first even number with $s\ge r=\sqrt{N(y+625/32)}/\pi$, and $h=\pi/\sqrt{N(1+y/8)}$. Here $rh$ falls from $\sqrt{625/32}$ to $\sqrt8$ as $y$ grows. So for every line $sh\ge\sqrt8$, $(s-2)h\le\sqrt{625/32}$ and $h^2\le\pi^2/(53\ln2)$; $s=12$, $h=0.35$ obeys this too. The reader tests these three with a reserve of $2^{-10}$, and $h=1/2$ for $s=8$.
These bounds are necessary and not sufficient: not every pair within them belongs to a line. The reader does not ask whether $s$ and $h$ belong to the width of this very line, and with $s=12$ it takes the weaker goal of 17 bits.
A window $W$ is the first one that reaches $Wh\ge1$ and leaves out little enough, plus up to 4096 nodes by request.

- *One-body.* What is left out is a multiple of $\exp(-v^2)$, which is zero in the type of the records at the latest beyond $v^2=-2\ln m$ with the smallest normal number $m$. So $(W-4097)h\le\sqrt{-2\ln m}$. This is wide, and certain.
- *Pair factors.* G1 demands $v^2\le600$ before the additional nodes, and fewer than $2^{20}$ terms in all, of which $4n's$ belong to rule U, with $n'$ the sites with the enlarged halo on both sides, and $8(W+4)+1$ to rule V. So $W\le W_{\max}=\min\{4097+25/h,\ (2^{20}-2-4n's)/8-4\}$.
- *Intervals.* `unresolved` counts intervals of rule V at the nodes of the enlarged halo, $2W$ for each node with the first step and $4W$ with half of it. The record has no window if no node within the halo uses rule V. Nodes in the enlargement may still use it; then $W_{\max}$ stands for the window. No count is left without a limit because another one is zero.
- *Nodes of the weights.* At most $2^{40}$, asked of the first set of arrays, from which the steps of all others follow. This is a limit of resources and does not follow from G1: the tables of so many nodes would need about 79 TB. It keeps the counts within the integer type.

*Rounding.* A relation that holds for exact numbers only is tested with the rounding that the export has. Two sites may have equal positions: at $2^{21}$ bohr binary32 cannot tell sites apart that are 0.04 bohr from each other, and their radii say so. The cores are known to a few roundings; if the distance of a nucleus from a center is a quarter of its core to this accuracy, both choices are accepted.
*Finite results.* The rebuild adds factors of a group with their charges and multiplies weights of the sum by charges. Finite data can give an infinite number there, so both are tested. Nothing can be lost below the normal range, because the charges are at least one. The products of the weights are tested as in part B, and every field is finite or refused.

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

The times are planning data from a [prototype](../notes/gausslet/g2-product-basis-notes.md#prototype) on a loaded host. The module needs the same times for $h$ ([part A record](../verification/gausslet-product.md#part-a-record)). Preparation is dominated by the pair factors, 16 to 40 s for each distinct axis. Dense $h$ and $\mathcal V$ need $8N^2$ bytes each: 4.3 MB for $9^3$ functions, 20 to 131 GB for the systems above.
