# Larger bases and faster Hartree–Fock (M23)

Proposed on 2027-01-02, [reviewed and judged](../verification/larger-bases.md#review-documents) on the same day by AI agents; acceptance by the owner open. Nothing is implemented.

Parts 1 and 2 are implemented and reviewed one after the other. Neither needs screening or the sets of part 4. The mathematics is in the formulations of the [atomic densities](../formulation/scf/atomic-densities.md), the [matrices from unique quartets](../formulation/scf/hartree-fock.md#unique-quartets) and the [range test](../formulation/integrals/molecular-integrals.md#pair-data); this page defines none. Tests and limits are in the [verification plan](../verification/larger-bases.md), the scope in the [owner decisions](../notes/scf/m23-larger-bases-notes.md#owner-decisions-2027-01-02).

**What must not change.** Without a new key every program gives the same output and side-car bytes as before, but for [the members that name build and time](../verification/larger-bases.md#same-output). The default start, the sums over the stored tensor and the schema version stay.

## Modules

| Module | Part | New | Must not |
| --- | :---: | --- | --- |
| `basis` | 1 | The shells of one atom as a basis of its own | Know occupations |
| `system` | 1 | A neutral one-nucleus molecule | |
| `scf` | 1, 2 | A density as a start; an empty retained space on request; a two-electron builder in place of the tensor | Depend on more than `core` and `linalg` |
| `atomic_density` | 1 | New library in layer 3, without a program: averaged atoms and $P_0$. Depends on `core`, `linalg`, `system`, `basis`, `integrals`, `scf` | Read charge, spin counts or method of the molecule |
| `integrals` | 2 | One-electron matrices alone, shell quartets, Coulomb and exchange matrices, workers. Dependencies as today | Know a method, the iteration or a symmetry group |
| `core`, `io` | 2 | Context of a worker; the key for the number of workers | |
| `apps/common` | 1, 2 | Connects the modules; JSON, warnings, error locations | Repeat mathematics |

Dependencies go one way and through public headers only. All interfaces are templates over `RealScalar R`, instantiated for every enabled real type as in the existing modules. Matrices are column-major. Names below are proposals; what they do is the contract. The commit of part 1 also enters `atomic_density` in [`architecture.md`](architecture.md#modules) and [`modules/README.md`](../../modules/README.md).

<a id="part-1-atomic-densities-and-the-start"></a>
## Part 1: atomic densities and the start

### Interfaces

```cpp
// basis, basis_set.hpp
template <RealScalar R> struct AtomicBasis {
    BasisSet<R> basis;          // spherical; center zero, atom_index 0
    std::vector<Index> shells;  // number of each shell in the basis it was taken from
};
template <RealScalar R>
AtomicBasis<R> atomic_basis(const BasisSet<R>& basis, Index atom, int max_ell);

// system, molecule.hpp
template <RealScalar R> Molecule<R> neutral_atom(int atomic_number);

// scf, scf.hpp
template <RealScalar R>
Orthogonalization<R> reduce_overlap(linalg::ConstMatrixView<R> overlap, const R& cutoff,
                                    Index occupied = 0,
                                    std::optional<Index> reference_rank = std::nullopt,
                                    bool allow_empty = false);               // last argument new
template <RealScalar R>
ScfResult<R> solve_from_density(const ScfProblem<R>& problem, const ScfOptions<R>& options,
                                const std::function<linalg::Matrix<R>()>& density);

// atomic_density, atomic_density.hpp
template <RealScalar R> struct AtomReport {
    int atomic_number;
    std::vector<Index> nuclei;                // that use this atom, from 0, ascending
    std::array<Index, 4> placed, unplaced;    // electrons by l = 0..3
    Index steps;                              // Fock matrices evaluated
    R residual, threshold;                    // both sides of the criterion, hartree
};
template <RealScalar R> struct AtomicStart {
    linalg::Matrix<R> density;                // P_0 in the functions of the molecule
    std::vector<AtomReport<R>> atoms;         // in the order of their first nucleus
};
template <RealScalar R>
AtomicStart<R> make_start(const system::Molecule<R>& molecule, const basis::BasisSet<R>& basis,
                          const R& overlap_cutoff);
```

| Function | Contract |
| --- | --- |
| `atomic_basis` | Takes the shells of `atom` with $\ell\le$ `max_ell` in their order and copies their numbers; nothing is normalized or read again. `location` stays, both offset vectors are new. No such shell: an empty basis. Negative `atom`, or `max_ell` outside 0 to 6: `internal_error` |
| `neutral_atom` | One nucleus at the origin through `make_molecule`, charge 0, multiplicity 1 for even and 2 for odd $Z$. The multiplicity only satisfies that interface and has no influence. $Z$ outside 1 to 118: `internal_error` |
| `reduce_overlap` | As now for `allow_empty = false`. With `true`, rank zero returns the spectrum and matrices without columns; the tests of the metric then have nothing to test. All other refusals stay |
| `solve_from_density` | As `solve`, but with [the step zero below](#molecular-step-zero). The function is called once, during the call. An empty function is `internal_error`. Both overloads of `solve` stay as they are |
| `make_start` | `basis.requested()` is one kind, else `internal_error`. Throws the [errors of an atom](#errors-of-part-1). No JSON, no energy |

For the tests `atomic_density` has an internal header `detail/atom.hpp` with the solution of one atom at the last evaluation: $X^\ell$, $\varrho^\ell$, $F$, $\widetilde F^\ell$ and the value [`ATD-EQ-006`](../formulation/scf/atomic-densities.md#atd-eq-006). No program sees it.

### One atom

1. *Distinct atoms.* Two nuclei share one calculation if the element and the whole ordered list of their shells agree: $\ell$, exponents and coefficients as equal values of the type. Position, location text and name of the basis set do not count, and there is no tolerance. All nuclei of a class get the same numbers.
2. *Electrons.* $N_\ell$ of [`ATD-EQ-001`](../formulation/scf/atomic-densities.md#atd-eq-001) for $\ell=0,\ldots,3$, which is enough for $Z\le118$; `max_ell` is the largest $\ell$ with $N_\ell>0$.
3. *Integrals.* `compute_integrals(neutral_atom(Z), atomic_basis(...))` once, spherical, stored. For an empty basis this is left out. The setting of workers of part 2 is passed on here; `direct` has no influence on the atom.
4. *Retained space.* $S^\ell$, $h^\ell$ by [`ATD-EQ-004`](../formulation/scf/atomic-densities.md#atd-eq-004): sum over $m$ ascending, then the division, for one triangle that is copied. `reduce_overlap(S^l, cutoff, 0, nullopt, true)` with the cutoff of the run gives $X^\ell$ and $k_\ell$, zero for an $\ell$ without shells, hence `placed` and `unplaced` by [`ATD-EQ-002`](../formulation/scf/atomic-densities.md#atd-eq-002).
5. *Start.* Eigenvectors of $X^{\ell T}h^\ell X^\ell$, filled in ascending order; equal levels in the order of the eigensolver. Electrons never change their $\ell$.
6. *Step* $t=1,\ldots,200$:
   - $P^A$ by [`ATD-EQ-003`](../formulation/scf/atomic-densities.md#atd-eq-003);
   - $F$ = `spin_fock(problem, Method::rhf, P/2, P/2, false).alpha`, with **plain sums**, always, whatever the molecule uses. Its tests of the small tensor in every step are accepted;
   - $F^\ell$ by the mean, $\widetilde F^\ell$, $e^\ell$, and the criterion [`ATD-EQ-007`](../formulation/scf/atomic-densities.md#atd-eq-007). If it is met, this $P^A$ is the result;
   - otherwise the pair $(\widetilde F,e)$ of all $\ell$ is kept, at most **8** pairs, and the next density comes from the extrapolated $\widetilde F$.
7. *Extrapolation.* As in the molecule: divide all $e$ by their common largest magnitude, Gram matrix with the product of [`ATD-EQ-007`](../formulation/scf/atomic-densities.md#atd-eq-007), [`scf::extrapolate`](../../modules/scf/include/mahoqc/scf/extrapolation.hpp) with the limits $64e$ and $8\sqrt e$, $e$ = `epsilon()`. If it is not accepted or the result is not finite, the oldest pair is dropped; with one pair left its $\widetilde F$ is used.
8. *Into the molecule.* $P^A$ goes to the shells of each nucleus of the class by their numbers, for Cartesian functions by [`ATD-EQ-008`](../formulation/scf/atomic-densities.md#atd-eq-008) with $\sum_m\mathsf U_{\mathbf am}\mathsf U_{\mathbf bm}$ made once for each $\ell$, one triangle copied. $P_0$ is exactly symmetric. It is not scaled.

An atom without a place for any electron has zero steps, zero residual and the limit for $\widetilde F=0$.

<a id="molecular-step-zero"></a>
### Step zero of the molecule

`solve_from_density` does, in this order:

| Step | What |
| --- | --- |
| 1 | Validation, `reduce_overlap`, `prepare` with the tests of frame and blocks, as `solve`. A rank that is too small is refused **before** an atom is calculated |
| 2 | Calls `density()`. Tests shape $K\times K$, finite, exactly symmetric, and nothing else: not trace, occupations, commutator or span |
| 3 | $h$ as now. With symmetry its blocks are tested as for a restart, with the stage `atoms core` |
| 4 | $F_0$ by [`ATD-EQ-009`](../formulation/scf/atomic-densities.md#atd-eq-009) with the closed-shell form **also for UHF and ROHF**. Part 1 uses the loops of `solve` over the tensor with their usual choice: compensated with symmetry, plain without |
| 5 | The projected $F_0$ takes the place of the projected $h$ in the existing step zero: same filling, ties, fixed occupations and descent. The stage is called `atoms` where it is `core` now |
| 6 | $P_0$ and $F_0$ are released. Iteration 1 evaluates the determinant with the physical $h$; its energy change is null, and the history of DIIS begins with it |

`blocked_step` in [`blocked.hpp`](../../modules/scf/src/blocked.hpp) and `descend` in [`scf_symmetry.hpp`](../../apps/common/scf_symmetry.hpp) deduce `core` from step zero today; both get the name of the stage. Texts and records of the two other starts stay.

<a id="errors-of-part-1"></a>
### Errors and warnings of part 1

| Case | Kind | Location | Text |
| --- | --- | --- | --- |
| Another key beside `kind: "atoms"` | `invalid_input` | `method.guess.<key>` | As now for an unknown key |
| An atom misses the criterion in step 200 | `not_converged` | `method.guess.kind` | `The averaged atom of <element> did not converge after 200 steps: residual <r> hartree, limit <l> hartree` |
| `numerical_failure` in an atom, in an integral or later | `numerical_failure` | `method.guess.kind` | `The averaged atom of <element>: ` and the original text, whose shell numbers count the selected shells of the atom |
| $P_0$ fails its test | `internal_error` | none | `SCF density start: the density must be a finite symmetric matrix over the basis functions` |
| The molecule does not converge | `not_converged` | as now | As now |

- There is no return to the core Hamiltonian. The driver passes the errors of an atom on unchanged: without `wrap_scf_error`, which is for the SCF of the molecule, and without a selector of a restart.
- Warning, one for each distinct atom and $\ell$ with unplaced electrons, in the order of the reports: `The atomic start leaves <n> <s, p, d or f> electrons of <element> without a function`.

### Program side of part 1

The driver [`scf_calculate.hpp`](../../apps/common/scf_calculate.hpp) serves all nine programs, so the key is read at one place, `read_guess`. The provider calls `make_start` with the geometry and the basis **of the calculation**, which is the symmetrized geometry if symmetry is on. Later geometries of `mahoqc-optimize` and `mahoqc-frequencies` start from carried orbitals as now; their [evaluator](../../modules/scf_gradient/src/optimization_provider.cpp) does not change in part 1.

*Restart from a result that started with atoms.* A descent at step zero is recorded with the stage of its start. Two places accept only `core` today:

| Place | Rule |
| --- | --- |
| `source_symmetry`, [`scf_symmetry.hpp`](../../apps/common/scf_symmetry.hpp) | A descent at step 0 that is not inherited needs a source guess `core` or `atoms` **equal to its stage**. An inherited one still needs `restart` |
| `restart`, [`scf_symmetry_restart.hpp`](../../apps/common/scf_symmetry_restart.hpp) | The saved stage, `core` or `atoms` at step 0 and `trial` later, is taken over when the event is made again, since the comparison that follows is exact |

Keys and members are in the [table below](#application-contract).

<a id="part-2-direct-and-stored-integrals"></a>
## Part 2: direct and stored integrals

<a id="public-integral-interfaces"></a>
### Public integral interfaces

```cpp
// integrals, integrals.hpp
template <RealScalar R> struct OneElectronResult {
    OneElectronIntegrals<R> cartesian, spherical;   // empty for a kind not requested
};
template <RealScalar R>
OneElectronResult<R> compute_one_electron(const system::Molecule<R>&, const basis::BasisSet<R>&);

template <RealScalar R>
IntegralResult<R> compute_integrals(const system::Molecule<R>&, const basis::BasisSet<R>&,
                                    Index workers = 1);                      // last argument new

// integrals, quartets.hpp
template <RealScalar R> class QuartetWorkspace;     // memory of one worker
template <RealScalar R> struct QuartetBlock {
    std::array<Index, 4> shell, first, count;       // shells, offsets and sizes of the block
    std::span<const R> values;                      // first index fastest; empty if not requested
};
template <RealScalar R> struct QuartetBlocks { QuartetBlock<R> cartesian, spherical; };
template <RealScalar R> class ShellQuartets {
  public:
    explicit ShellQuartets(const basis::BasisSet<R>& basis);   // basis must outlive it
    Index count() const;                                       // canonical quartets
    std::array<Index, 4> shells(Index quartet) const;
    std::span<const Index> group_ends() const;                 // ascending; the last is count()
    QuartetBlocks<R> evaluate(Index quartet, QuartetWorkspace<R>& workspace) const;
};

// integrals, coulomb_exchange.hpp
template <RealScalar R> struct CoulombExchangeRequest {
    linalg::ConstMatrixView<R> coulomb;
    std::vector<linalg::ConstMatrixView<R>> exchange;
};
template <RealScalar R> struct CoulombExchange {
    linalg::Matrix<R> coulomb;
    std::vector<linalg::Matrix<R>> exchange;        // in the order of the request
    Index evaluated;                                // canonical quartets
};
template <RealScalar R>
CoulombExchange<R> build_coulomb_exchange(const ShellQuartets<R>& quartets, basis::FunctionKind kind,
                                          const CoulombExchangeRequest<R>& request, Index workers);
```

| Function | Contract |
| --- | --- |
| `compute_one_electron` | The elements, order and range messages of `compute_integrals`, by the same loop. No fourth power is tested. `overlap` stays |
| `compute_integrals` | Result, layout and errors as now, in this order: fourth power, allocation with NaN, one-electron blocks, quartets, test that every element was written |
| `ShellQuartets` | Made by the calling thread; not changed afterwards, so that any number of workers may read it. Numbers are those of the [canonical order](integrals.md#evaluation-order), from 0. No list of quartets is stored |
| `evaluate` | Views are valid until the next use of the workspace. A range failure is the `numerical_failure` of `compute_integrals`, text and location included. A quartet number outside the range is `internal_error` |
| `build_coulomb_exchange` | The matrices of [`SCF-EQ-007`](../formulation/scf/hartree-fock.md#scf-eq-007) to [`SCF-EQ-010`](../formulation/scf/hartree-fock.md#scf-eq-010). Densities are finite, exactly symmetric, of the size of `kind`, and `kind` was requested; otherwise `internal_error`. A result that is not finite: `numerical_failure`, `Direct Fock build: a Coulomb or exchange matrix is not finite`, no location |

<a id="one-quartet-evaluator"></a>
### One quartet evaluator

`ShellQuartets` keeps what [`form_repulsion_pairs`](../../modules/integrals/src/mcmurchie_davidson.hpp) forms for each shell pair, with its factors apart as in [`ERI-EQ-006`](../formulation/integrals/molecular-integrals.md#eri-eq-006). `evaluate` makes every number by the same operations in the same order as the [reference](integrals.md#evaluation-order); only the layout and the order among independent numbers differ. No sum is reordered, no operation fused; the Boys function, normalization and harmonics stay.

**Who decides.** `detail::repulsion_block` stays unchanged as the **reference**. It evaluates a quartet, and its result or its refusal counts, whenever one of these holds:

- forming one of the two pairs had failed; the constructor only marks such a pair and reports nothing;
- one of the tests of the next table fails, or a number is not finite, NaN included.

So a failed test is never a refusal by itself, and refusals come in the order of the quartets.

| Products | Tables of [`ERI-EQ-007`](../formulation/integrals/molecular-integrals.md#eri-eq-007) |
| --- | --- |
| Recurrence for $\mathcal R^{(n)}$ | Coordinates with $\min(1,\mathsf m(\mathbf X))$, and **all** $\mathcal R^{(n+1)}$ of degree up to $L-n-1$, because a step uses the two preceding degrees |
| Inner sums | Hermite products of all ket components of the primitive pair; $\mathcal R^{(0)}$ |
| Outer sums | Hermite products of all bra components; inner sums |
| $W$ and $Y$ | Outer sums and the constant; $W$ and the product of the contraction factors |

One test serves the whole pair of tables. A table of zeros only passes. Pair and quartet quantities, Boys argument and values, powers of $-2\varpi$, $\mathcal R^{(n)}_{000}$, the limit $2^p$ of $Y$ and finiteness are tested as in the [design of M2](integrals.md#range-of-the-scalar-type).

<a id="zero-terms"></a>
**Zero terms.** The reference makes every addition. The evaluator makes them too, with **one** exception: in the inner and the outer sums, which start from $+0$, it may leave out a term whose Hermite product is exactly zero, after the test of these two tables has passed. Then [`ERI-EQ-110`](../derivations/integrals/electron-repulsion.md#eri-eq-110) holds in every type, MPFR included, and a quartet that fails the test goes to the reference in any case. In the recurrences and the contraction nothing is left out: their sums may begin with $-0$ or hold terms below the range. This costs nothing against the [measured speed](../notes/scf/m23-larger-bases-notes.md#measurements), which was obtained in this way.

**Equal shells.** After normalization and harmonics each requested block gets the [one representative](integrals.md#evaluation-order) of elements that are equal by symmetry, also in blocks with equal shells or pairs. It then holds the bits of the stored tensor at its places. `compute_integrals` writes the block to its eight places; each place belongs to one quartet. Molecular symmetry saves no quartet. Derivative integrals and the primitive integrals for tests are not changed.

<a id="builder-at-the-scf-boundary"></a>
### Builder at the SCF boundary

```cpp
// scf, scf.hpp
template <RealScalar R> struct TwoElectronRequest {
    linalg::ConstMatrixView<R> coulomb;
    std::vector<linalg::ConstMatrixView<R>> exchange;
};
template <RealScalar R> struct TwoElectronMatrices {
    linalg::Matrix<R> coulomb;
    std::vector<linalg::Matrix<R>> exchange;
};
template <RealScalar R>
using TwoElectronBuilder = std::function<TwoElectronMatrices<R>(const TwoElectronRequest<R>&)>;
template <RealScalar R> struct DirectScfProblem {
    linalg::ConstMatrixView<R> overlap, kinetic, attraction;
    TwoElectronBuilder<R> build;
    Index n_alpha, n_beta;
    R nuclear_repulsion;
};
// overloads of solve (both) and solve_from_density with DirectScfProblem in place of ScfProblem
```

- `ScfProblem` and everything that uses it stay: `spin_fock`, `two_electron_part`, gradients, response, post-Hartree–Fock. There is no dummy tensor. Inside, the solver has one iteration for both problems and two ways to get the matrices; the loops over the tensor are not shared with the direct sums and keep their bits.
- Requests are those of the [table of methods](../formulation/scf/hartree-fock.md#unique-quartets), with $P_0$ for $F_0$. For ROHF without open shells the open density is a zero matrix, and the request stays the same.
- The solver forms $F$, the energies, the projection and the coupling of ROHF, for which it takes $\mathcal K[P_{\mathrm o}]$ itself as in [`ROH-EQ-003`](../formulation/scf/hartree-fock.md#roh-eq-003). It tests number and shape of the matrices (`internal_error`) and that they are finite (`numerical_failure`, text as now for a Fock matrix).
- An empty `build` is `internal_error`. The other tests of the problem are those of `solve` without the tensor.
- The application copies request and result between the two modules and counts calls and quartets for the output. Nobody keeps a view of a density after the call.

<a id="groups-sums-memory-and-errors"></a>
### Groups, sums, memory and errors

**Groups.** They depend on the basis alone. The cost of a quartet is the integer $\prod_a N_{\mathrm{prim},a}(1+\ell_a)$ over its four shells, equal shells counted each time. It is a product of one number for each pair, so that sums over quartets need the pairs only. With $Q$ quartets, total cost $C$, and $B=\min(1024,Q)$ groups, group $b=0,\ldots,B-1$ ends **after** the first quartet at which the running cost, this quartet included, reaches

$$c_b=(b+1)\lfloor C/B\rfloor+\lceil(b+1)(C\bmod B)/B\rceil .$$

The last group ends with the last quartet by this rule. An expensive quartet can make later groups empty. $C$ beyond the range of `Index` is `invalid_input` at `basis`: `The basis has <K> functions; the work of its shell quartets cannot be counted`.

**Order of the sums.** In a group the quartets in ascending number, in a quartet the elements in ascending offset, for each element the two additions of [`SCF-EQ-007`](../formulation/scf/hartree-fock.md#scf-eq-007), then for each exchange matrix the four of [`SCF-EQ-008`](../formulation/scf/hartree-fock.md#scf-eq-008), as written there. Every product is a term of its own, so that $r=1$ in [`SCF-EQ-011`](../formulation/scf/hartree-fock.md#scf-eq-011); additions that fall on the same element are not joined. $q$ of [`SCF-EQ-010`](../formulation/scf/hartree-fock.md#scf-eq-010) comes from an error-free sum that does not ask which number is larger. Groups are joined in ascending number, then $s+c$ is rounded and the transpose added. There is one version, with and without symmetry. The stored tensor has no sum across groups. The cuts and the joining of two pairs are functions of an internal header, `detail/ordered_sums.hpp`, which the builder itself uses, so that the tests reach the real code.

**Workers.** Threads of the C++ library take the next group from a common counter; with one worker the calling thread does the work. At most `min(workers, groups that are not empty)` are started.

| Rule | |
| --- | --- |
| Constants | Those formed once per run are formed by the caller before a worker starts |
| Context | Every worker establishes the [numerical context](runtime-model.md#numerical-context), with the precision of the process, before its first number. For the IEEE types a new function of `core` sets the rounding direction only: `establish_numerical_context` also sets the defaults of MPFR, which an MPFR library that is not thread-safe shares between threads |
| MPFR | More than one worker needs `mpfr_buildopt_tls_p()`; otherwise `unsupported` at `numerics.integral_threads`, `This MPFR library is not thread-safe; use one integral thread` |
| Not in a worker | BLAS, LAPACK, input and output |

**Memory.** A group may start only while fewer than $2n_{\mathrm w}$ groups are running or waiting to be joined. For a direct build they hold at most $4n_{\mathrm w}(1+n_{\mathrm x})K^2$ numbers for $n_{\mathrm x}$ exchange matrices: 176 MB for RHF and 263 MB for UHF and ROHF with $K=414$, 16 workers and binary64. Pair data grow with the number of shell pairs; estimates for benzene are 29 MB (aug-cc-pVTZ) and 0.12 GB (aug-cc-pVQZ). `direct` never allocates a molecular tensor, and no path replaces the other when memory is short.

**Errors.** A group keeps its first error and stops. After an error no new group starts; those already started have lower numbers or end by themselves. The error is thrown when its group is due, after all workers have ended, so that it is the one of the serial run. An error when a thread is started or memory is allocated is reported as the [runtime model](runtime-model.md#errors) says, without another try with fewer workers.

<a id="application-contract"></a>
## Application contract

**Keys.** A program that interprets `method` refuses a key of `method` that it does not know; this is unchanged. `mahoqc-system` and `mahoqc-integrals` pass `method` through unread and keep doing so, whatever it contains, and `mahoqc-symmetry` refuses the section as now. `mahoqc-fcidump` keeps its three keys; it reads an archive of `mahoqc-ci` that contains `atoms` or `integral_threads` without a change of its own.

| Key | Part | Values, default | Accepted by |
| --- | :---: | --- | --- |
| `method.guess.kind` | 1 | `core` (default), `restart`, new `atoms` without other keys | `mahoqc-scf`, `-scf-gradient`, `-optimize`, `-frequencies`, `-mp2`, `-mp2-gradient`, `-ci`, `-cc`, `-cc-gradient` |
| `method.integrals` | 2 | `stored` (default), `direct` | `mahoqc-scf` |
| `numerics.integral_threads` | 2 | Integer, at least 1; default 1 | Every program with the common `numerics` section. Without effect where no repulsion integrals are evaluated |
| `method.screening`, `numerics.thresholds.integral_omission` | 3 | Reserved | Unknown keys in parts 1 and 2; `mahoqc-integrals` keeps its own text for thresholds |

- New keys are checked with the keys beside them, before any integral. The order of errors of a document without new keys does not change. Wrong values are `invalid_input` at the key: `Unknown integral mode`, `The number of integral threads must be at least 1`.
- [`input.cpp`](../../modules/io/src/input.cpp) reads the number of workers and remembers whether the key was there. It goes to `compute_integrals` in the driver, in `mahoqc-integrals` and, through the settings of the evaluator, at later geometries, and to the direct builder.
- `direct` exists in the driver only for the program without an extension, `mahoqc-scf`.

**Output.** New members appear only with the option that needs them.

| Member | With | Content |
| --- | --- | --- |
| `input.method.guess` | `atoms` | `{"kind": "atoms"}`. A replay calculates the start again; no side-car |
| `results.start` | `atoms` | At the end of `results`, also where a program replaces the SCF results. `kind`: `"atoms"`; `atoms`: array in the order of the reports with `element`, `nuclei`, `placed` and `unplaced` (objects with the integers `s`, `p`, `d`, `f`), `steps`, `residual` and `threshold` (quantities in hartree). It describes the first SCF. No atomic energy |
| `input.method.integrals`, `input.numerics.integral_threads` | the key | As given. No default is added |
| `results.two_electron` | `direct` | `complete_builds`: calls of the builder, $F_0$ included and atoms not; `evaluated_quartets`: canonical quartets in all of them. An integer each. Stands after `results.start` |
| `provenance.threads.integrals` | `integral_threads`, in programs that evaluate repulsion integrals | The configured number, even if fewer were started |

<a id="basis-data-in-part-1"></a>
## Basis data in part 1

`cc-pvtz` and `aug-cc-pvdz` are imported whole, with all their elements, by [`import-basis-set.py`](../../tools/import-basis-set.py) and the [existing procedure](basis.md#import-procedure): bytes of the Basis Set Exchange unchanged, with version, license, references and hashes; normalization on loading as for the present sets; nothing edited by hand. For each element angular momenta, contraction columns and numbers of primitives and functions are counted. The parameters that the publications print are compared on page images:

| Set | Comparison |
| --- | --- |
| cc-pVTZ | [Dunning (1989)](../references/bibliography.md#dunning-1989), pp. 1017–1020: polarization exponents of B–Ne in table IX, for the triple-zeta set and not for an intermediate optimization, and of H in table XI; numbers of functions. The $s$ and $p$ exponents and contractions, notably of C and the $s$ set of H, are recorded as not printed there, as is a printed value that fits no imported column |
| aug-cc-pVDZ | [Kendall et al. (1992)](../references/bibliography.md#kendall-dunning-harrison-1992), pp. 6797–6798: numbers of functions and diffuse exponents of H and B–Ne in table II, O also in table I; the other shells against the cc-pVDZ already imported. The notes to table II give other values for N, which are kept apart. The printed diffuse $p$ exponent of H is [not settled](../references/misprints.md#mis-kendall1992-1): the difference is recorded for the owner, the data stay |

The record lists agreement at the printed precision, every difference with element, shell and place, and what could not be compared. Where parameters are not printed, published energies are the main evidence ([plan](../verification/larger-bases.md#part-1)); an energy does not prove every coefficient.

<a id="later-parts-and-manual-hand-over"></a>
## Manual and later parts

**Manual,** with the code of each part:

| Part | Pages in `docs/manual/` |
| --- | --- |
| 1 | `input-document.md`, `outputs.md`, `mahoqc-scf.md` and the pages of the eight other programs of the [table of keys](#application-contract): option, first point of a path, failure, warning, replay; the two sets where basis sets are listed, also in `getting-started.md` if its choice changes |
| 2 | `input-document.md`, `outputs.md`, `mahoqc-integrals.md`, `mahoqc-scf.md`, `precision.md`; a link from pages that speak of threads or of the size of the tensor |

**Part 3** adds optional screening; its equations, design and tests are written before its code. Fixed by the owner: a screened run ends with a phase without screening, in which the unchanged criterion holds for two complete evaluations. Proposed: one set of omitted quartets for each request, chosen from trace bounds of the shell pairs; the application supplies classes of equivalent shell pairs, so that the set has the symmetry of the molecule; $F_0$ belongs to the screened phase; the history of DIIS is emptied at the change, and the same density is evaluated again with a null energy change; both phases count against `max_iterations`; a range failure of an omitted quartet appears in the complete phase. The result contains estimates of the omitted part and no bounds. Default threshold $\max(2^{-12}\tau_g,2^{-p})$ hartree. Request, result and `results.two_electron` get the members for it then.

**Part 4** imports aug-cc-pVTZ and aug-cc-pVQZ and compares published energies. No 5Z, no direct gradients, no screening of derivatives, no differences of densities, no joint evaluation of contracted functions with the same exponents, no table for the Boys function, no packed tensor. Defaults for diffuse functions and the overlap cutoff do not change.
