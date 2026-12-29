# G4 notes: executable and export

Non-normative notes, 2026-12-29, accepted by the owner the same day, not reviewed by a second agent. AI assistance: Pi, Claude Opus 5.6. They follow the [G3 notes](g3-gausslet-rhf-notes.md). Results are in the [design](../../design/gausslet-executable.md) and the [verification plan](../../verification/gausslet-executable.md).

## Scope

One program that solves the closed-shell problem of G3 for a molecule from an input document, and the export of one-body and interaction matrices, nuclear repulsion and orbitals for a later coupled cluster ([ROADMAP](../../../ROADMAP.md#gausslet-line)). No correlation, gradient, open shell or added Gaussians. New is the owner item of 2026-12-29: He in full size in binary32, binary64 and binary128.

<a id="sources-read"></a>
## Sources

The documents of [G2](../../design/gausslet-product.md#export) and [G3](../../design/gausslet-rhf.md#for-g4) with what they hand over, the [schema](../../design/input-output-schema.md), the [side-car format](../../design/side-car-format.md), the [run-time model](../../design/runtime-model.md) and the public headers. No paper was opened for G4: it has no new mathematics, and the self-interaction term of [White (2026)](../../references/bibliography.md#white-2026), Eq. (6), is used as G2 states it. No other quantum chemistry program and no format of one was consulted.

## Taken over and closed

| Open since | Item | Answer |
| --- | --- | --- |
| [G1](g1-mapped-integrals-notes.md), decision 5 | Checked bundle of line data | [Line data](../../design/gausslet-executable.md#line-data) in the repository and in the program |
| [G2](../../verification/gausslet-product.md#exit-criteria), closure | Whether a reader tests $u(x_j)=j$ | Yes, and also the line and the ratio of the weights ([reader](../../design/gausslet-executable.md#reader)) |
| G2 | File format, checksums, versions | [Format](../../design/gausslet-executable.md#format) |
| G2, G3 | Nuclei off the sites, molecules off the axes | Admitted, with a warning if a nucleus is more than $2^{-10}$ sites from the nearest site; energies [measured](../../verification/gausslet-executable.md#other-measurements) without a limit |
| G3 | Which choices get a default | None of the model; [question 2](#owner-questions) |

## Choices and rejected alternatives

| Choice | Rejected, and why |
| --- | --- |
| One program | A second one for the Hamiltonian alone: the same input, preparation and refusals twice. The export without a solution can become an option when somebody needs it |
| Export inside the output document with files | A container format such as HDF5: a new dependency. FCIDUMP: made for four-index integrals over few orbitals; here $N\approx10^5$ |
| Occupied orbitals only | Virtual ones: the solver never has them, see the [design](../../design/gausslet-executable.md#for-cc) |
| Orbitals as the solver returns them | Rotation to canonical ones afterwards: residual and error fields would belong to other numbers. $\epsilon_{ab}$ is exported, so the reader can rotate |
| Version of its own for the format | The version of the output schema: the reader compares numbers in every bit, so a changed formula must change the version although no member changes |
| Line data built into the program | A data directory as for basis sets: a search path, an environment variable and an installed directory for three files that nobody exchanges |
| No sum of all errors in the output | One number "error of the energy": the largest part, the basis, is not estimated by a run |
| The same request for all types in the [chain](../../verification/gausslet-executable.md#precision-chain) | The default goal of each type: basis, sum and steps would change together with the arithmetic, and the difference would show their errors |

<a id="pilot"></a>
## Pilot

Private programs by the drafter, **not** in the repository and **no** verification evidence, 2026-12-29. Headers and libraries of commit `e66b70b`, GCC with `-O2`, one thread for each run, W652 with one stage from the line data of the tests, on a shared host (load average 20 to 30). They read the line, make plan and factors, solve, export and rebuild, without an executable's input and files.

**He in three types**, $\gamma_0=0.28$, $\ell=B=10$, 50653 functions, the **same** request: goal $2^{-20}$, sum ($10^{-6}$, 75, $4\times10^4$) with 54 terms; starts 2 and 1; hartree.

| | binary32 | binary64 | binary128 |
| --- | --- | --- | --- |
| $\tau_{\mathcal R}$; reached | $2\times10^{-3}$; $1.8\times10^{-4}$ | $10^{-8}$; $1.5\times10^{-9}$ | $10^{-10}$; $4.9\times10^{-12}$ |
| Energy | −2.8615763 | −2.8616374306003127 | −2.86163743060027794845720… |
| Typical rounding $s$ | $1.7\times10^{-4}$ | $3.2\times10^{-13}$ | $2.8\times10^{-31}$ |
| Difference from the next type | $6.1\times10^{-5}$ | $-3.5\times10^{-14}$ | – |
| the same in units of $2^{-p}\lvert E\rvert$ | 358 | 109 | – |
| Cautious estimate of the rounding | 18 | $3.3\times10^{-8}$ | $2.8\times10^{-26}$ |
| Preparation, s | 7 | 7 | 230 |
| Solution, s; actions of $h$ and $\mathcal V$ | 0.5; 9 and 19 | 1.7; 17 and 53 | 1142; 21 and 76 |
| Largest memory, MB | 29 | 35 | 62 |

So the difference falls from binary32 to binary64 as the precision does, and both differences are below the limits of the [plan](../../verification/gausslet-executable.md#precision-chain). With the production settings (goal $2^{-40}$, 95 terms) binary64 needs 22 s for the preparation and 3 s for the solution, and binary128 746 s and 2071 s (101 actions, those for the rounding included), 47 minutes in all, with one thread and 63 MB. The energies are −2.8616374298959584 and −2.86163742989613718859…, a difference of $1.8\times10^{-13}$ hartree, again below $s$ ($3.3\times10^{-13}$).
*MPFR with 256 bits:* 51 s for one action by the time of one matrix product, 16 to 50 s for one term of $P$. That is about two hours for He at the production settings.

**Small set**, He, $\gamma_0=0.6$, $B=4$, 1331 functions, 18 terms:

| | binary32 | binary64 | binary128 | MPFR, 256 bits |
| --- | --- | --- | --- | --- |
| Energy, goal $2^{-20}$ | −2.8563213 (goal $2^{-12}$) | −2.8563255237712104 | −2.856325523771190952179… | −2.856325523771190999759… |
| Whole run, s | 0.6 | 1.4 | 30 | 120 |

<a id="ties"></a>
**The wide types differ by more than their rounding:** $4.8\times10^{-17}$ hartree between binary128 and MPFR, although $s$ is $5\times10^{-32}$. Compared array by array, sites, weights, $T$, $I$ and the pair factors of rule U agree to about $10^{-32}$; those with rule V differ by up to $6\times10^{-16}$.

- *Cause.* Rule V adds the $2K+1$ primitives around the nearest one ([evaluation](../../design/gausslet-integrals.md#pair-factors), steps 2 and 3). The middle node of the inner sum lies at a multiple of a quarter of the primitive spacing, so often exactly between two primitives. Then the rounding of $u$ decides which one is the nearest, and the window of kept primitives moves by one.
- *Test.* With a margin of $2^{-40}$ in this decision, in a private copy of the header, all 18 terms agree to $10^{-32}$. Without it, but with the goal $2^{-44}$, the largest difference falls from $6\times10^{-16}$ to $3\times10^{-23}$, by $2^{-24}$ as the goal does.
- *Meaning.* No fault of a result: what is dropped is at most the share $2^{-(b+17)}$ and is charged in the field `amplitude`, $10^{-12}$ here. But results in two types agree only to a level that the **goal** sets, not the type. It does not matter for binary32 and 64.
- *Consequence.* The [plan](../../verification/gausslet-executable.md#precision-chain) tests the arithmetic of the wide types on given arrays. Whether G1 gets the margin is [question 9](#owner-questions).

**Off the sites and off the axes**, binary64, production settings, for the feasibility of the plan. $E_{\rm ref}$ from [part C of G3](../../verification/gausslet-rhf.md#c-reference):

| | Functions | Distances from the nearest site | Energy, hartree | Less $E_{\rm ref}$, mEh | Time, s |
| --- | --- | --- | --- | --- | --- |
| H2 along $z$, `both` | 71874 | 0 | −1.133612253947 | 0.0173 | 62 |
| H2 at 45° between $x$ and $z$, `both` | 152592 | 0 | −1.133617226471 | 0.0123 | 70 |
| the same, `first` | 130977 | 0.21 for the second nucleus on $x$ and $z$ | −1.133609801078 | 0.0198 | 66 |
| LiH along $z$, `first` | 122713 | 0.16 for H | −7.987237038004 | 0.1152 | 97 |

LiH with both nuclei on sites has 0.1088 mEh. So a light nucleus off the sites costs little here. H is the lightest case; nothing follows for a heavier nucleus off the sites.

<a id="owner-questions"></a>
## Questions to the owner

**Decided on 2026-12-29: all nine as recommended.** Each with the recommendation, which the documents follow.

1. **Name of the program:** `mahoqc-gausslet-scf`. *Otherwise* `mahoqc-gausslet`, shorter, but against the rule that a program has the name of its module.
2. **Defaults.** None for line, strength, core factor, spacing, box, alignment, goal, sum and start, although the candidate passed all twelve shares: these are four systems with charges up to 4. The samples show its settings. Defaults only for the threshold ($e^{3/8}$ hartree) and for limits. *Clarified 2026-12-30:* the accepted [table of the design](../../design/gausslet-executable.md#input) counts among them the reserves of the integrals (zero), the smallest shift of the preconditioner and the switches of the export; none of these is a choice of the model. *Consequence:* longer inputs. *Otherwise* the candidate becomes the default for charges up to 4 and is refused above, which is a promotion and needs a decision of its own.
3. **G numbers in regressions, samples and manual:** directories `G000004`; a G milestone needs the cases of lower G and of all M milestones in the tree, an M milestone none of G; pages say `Verified at M<n>` as before and G4 beside it; closing G4 changes neither the version text nor a tag. *Consequence:* small changes in the tools, `AGENTS.md`, ROADMAP and the two READMEs. *Otherwise* the cases go into `M000010`, whose milestone does not need them.
4. **Line data in the executable** and not in a data directory. *Consequence:* another bank needs a new build.
5. **Nuclei off the sites:** accepted with a warning. *Otherwise* refused, and with them most molecules with more than two nuclei.
6. **Not converged:** an error, nothing is written. *Consequence:* the preparation, about a minute for LiH, is lost.
7. **He in full size:** binary32, 64 and 128 with one common request; MPFR on the small set only, because a full run takes about two hours.
8. **The export is no input** of this program in G4. *Consequence:* a solution cannot be started from an earlier preparation. The reader exists for later programs and is tested.
9. **Ties in rule V** ([above](#ties)): leave G1 as it is. *Consequence:* binary128 and MPFR agree to the level of the goal only, which the plan takes into account. *Otherwise* one line of G1 changes; the last digits of $P$ can change in every type, and all long records of G2 and G3, which are bound to their programs, would have to be made again.
