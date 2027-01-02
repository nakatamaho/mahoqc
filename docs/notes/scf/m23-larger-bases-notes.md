# M23 working notes: larger basis sets and faster Hartree–Fock

Non-normative; proposed on 2027-01-02 by an AI agent, [reviewed and judged](../../verification/larger-bases.md#review-documents) by AI agents; acceptance by the owner open. Nothing is implemented. These notes hold the scope, the sources, the comparison with them, and what was measured before the documents were written.
The mathematics of parts 1 and 2 is in the derivations of the [atomic densities](../../derivations/scf/atomic-densities.md), of the [matrices from unique quartets](../../derivations/scf/hartree-fock.md#unique-quartets-derivation) and of the [range test](../../derivations/integrals/electron-repulsion.md#pair-data-derivation), and in the formulations they lead to. The parts are in the [roadmap](../../../ROADMAP.md#m23-parts).

<a id="scope"></a>
## Scope: owner decisions of 2027-01-01

1. M23 is made after M11 and **before M12**. The numbers of the other milestones stay.
2. Order of the work: a start from atomic densities with cc-pVTZ and aug-cc-pVDZ; then a Fock matrix from integrals that are not stored, screening with a derived bound, and parallel integrals; then aug-cc-pVTZ and larger sets, with benzene against published energies.
3. The start from atoms is an **option**. The default start stays.
4. Screening is an **option and off** by default.

*Reason.* The repulsion tensor is stored in full today. For benzene in aug-cc-pVTZ it would take about 235 GB.

**Proposed for parts 1 and 2,** open until the owner accepts the documents:

| Subject | Proposal |
| --- | --- |
| Atoms | Neutral, spherical, one Fock matrix with [fractional occupations](../../formulation/scf/atomic-densities.md), filled by a [rule of our own](../../formulation/scf/atomic-densities.md#filling-rule). What does not fit is left out with a warning |
| Integrals of the atom | Those of the library. The [radial form](../../derivations/scf/atomic-densities.md#radial-form) is for the independent check only |
| Solver of the atom | At most 8 pairs for the extrapolation and 200 steps; an atom that does not converge ends the run |
| Where it can be used | Every program that now starts from the core Hamiltonian, at the first geometry only. The name of the option is `atoms` |
| Integrals | Kept pair data and the same operations in tight loops, for **all** programs, with every bit and every refusal unchanged. No table for the Boys function and no other order of the sums |
| Matrices without a stored tensor | One pass over the unique quartets with [weights](../../formulation/scf/hartree-fock.md#scf-eq-007), only in `mahoqc-scf`, chosen by the input. No automatic choice |
| Workers | Their own number, apart from the threads of BLAS. Results do not depend on it, for a fixed number of BLAS threads, because groups and [order of the sums](../../formulation/scf/hartree-fock.md#ordered-sums) are fixed. At most 1024 groups |

*Not in M23:* gradients, MP2, CI and CC without stored integrals; packed storage of the tensor; Fock matrices from differences of densities; one evaluation for several contracted functions with the same exponents; atoms with a charge or a spin; integrals left out by symmetry.

Packed storage was considered: 29.5 GB for benzene in aug-cc-pVTZ would fit many machines, but aug-cc-pVQZ would take 327 GB, so that the other way is needed in any case. The groups of the sums could keep their blocks later, with the same bits.

<a id="owner-decisions-2027-01-02"></a>
## Owner decisions of 2027-01-02

The owner accepted all four recommendations put to them, in addition to the
[decisions of 2027-01-01](#scope):

1. Without stored integrals, only energies in `mahoqc-scf`. No direct gradients,
   optimization or frequencies in M23.
2. Screening is used on the way to convergence, not in the returned evaluation:
   finish with complete Fock matrices and apply the full convergence test to two
   complete evaluations. This removes the omission error at the returned density;
   it does not make different iteration paths select the same state in general.
3. Import through aug-cc-pVQZ. Reproduce the printed aug-cc-pVTZ energy of
   benzene; compute aug-cc-pVQZ once. No 5Z set.
4. Allow sets whose publications do not print every parameter. Compare what is
   printed, use published energies as the main independent evidence, and record
   what could not be compared.

The owner was informed of the four parts, bit-preserving integral evaluation
and direct SCF with workers. The detailed technical choices and the
[design](../../design/larger-bases.md) and [verification limits](../../verification/larger-bases.md)
are proposed, not separate decisions accepted on this date.

<a id="parts"></a>
## Parts

| Part | Content | Independent check |
| --- | --- | --- |
| 1 | Start from atomic densities; import of cc-pVTZ and aug-cc-pVDZ | A program with the radial form that shares no integral with the library; published energies of atoms |
| 2 | Faster integrals with the same bits; workers; matrices from unique quartets in `mahoqc-scf` | Full sums of [`SCF-EQ-001`](../../formulation/scf/hartree-fock.md#scf-eq-001) in another language for random symmetric densities; outputs of all programs identical to those before |
| 3 | Screening as an option, with a complete final phase | Its formulation and detailed tests are not yet written |
| 4 | aug-cc-pVTZ, aug-cc-pVQZ and benzene | Published energies and the import check |

<a id="sources"></a>
## Sources read

The preparation was done on 2027-01-01 by AI sessions: three authors, one each for the start, the matrices and the scope (Pi, Claude Opus 5.6), a reviewer with calculations of its own (Pi, GPT 6.3 Astra) and a judge who corrected the results (Pi, Claude Opus 5.6). These documents and the exact programs were written from that material on 2027-01-02 in a further session (Pi, Claude Opus 5.6), called "writer" below. "Read" means page images. **No human has read the sources or the derivations.** The papers were opened before or while the derivations were written, so that these are independent in their steps and tests and not blind.

| Source | Pages | Read by | For |
| --- | --- | --- | --- |
| [Almlöf, Faegri and Korsell (1982)](../../references/bibliography.md#almlof-faegri-korsell-1982) | 385–396, 398, 399 | Authors, 393–396 of them only for what concerns the start or the misprints; 387, 388, 391–395, 398, 399 by the reviewer; 387, 391–395, 398, 399 by the judge; 388, 391, 394 by the writer | Start, matrices |
| [Van Lenthe et al. (2006)](../../references/bibliography.md#van-lenthe-2006) | 926–932 | Author, all; 927–929, 931, 932 by the reviewer; 927, 931, 932 by the judge; 927, 928 by the writer | Start |
| [Häser and Ahlrichs (1989)](../../references/bibliography.md#haser-ahlrichs-1989) | 104–111 | Author, all; 105, 106, 109, 110 by the reviewer; 106, 107 by the judge | Part 3 |
| [Gill, Johnson and Pople (1994)](../../references/bibliography.md#gill-johnson-pople-1994) | 65–68 | Author, all; 67, 68 by the reviewer and the judge | Part 3 |
| [Whitten (1973)](../../references/bibliography.md#whitten-1973) | 4496, 4497 | Author, reviewer | Part 3 |
| [Yanai et al. (2004)](../../references/bibliography.md#yanai-2004) | 6684–6686, 6688 | Author; 6684–6686 by the reviewer; 6685, 6686 by the judge | Part 4 |
| [Dunning (1989)](../../references/bibliography.md#dunning-1989) | 1008, 1017–1023 | 1017–1022 by an author; 1008, 1019, 1020, 1022, 1023 by the reviewer; 1019, 1020, 1023 by the judge | Energies of atoms; basis sets |
| [Kendall, Dunning and Harrison (1992)](../../references/bibliography.md#kendall-dunning-harrison-1992) | 6797, 6798 | Author; 6798 by the reviewer and the judge | Basis sets |
| [Head-Gordon and Pople (1988)](../../references/bibliography.md#head-gordon-pople-1988) | 5779–5781, 5783 | Author; 5781 by the reviewer | Cost of integrals; not used |

The writer saw in addition the first and last pages of the seven papers that are new in the bibliography. Places that do not fit are in the [list of misprints](../../references/misprints.md); none has an influence on MahoQC.
No table of ground configurations was found in the papers at hand. Dunning (1989) cites tables of Moore, which are not at hand.

<a id="atoms-comparison"></a>
## Comparison: start from atoms

| Point | Almlöf, Faegri and Korsell | Van Lenthe et al. | MahoQC |
| --- | --- | --- | --- |
| Density | Sum of atomic density matrices in the basis of the molecule, p. 391, (c) | The same, p. 927 | [`ATD-EQ-009`](../../formulation/scf/atomic-densities.md#atd-eq-009) |
| Atom | Average of states of the lowest configuration, neutral, set automatically, p. 394 | Restricted open shell, averaged over spin by default; real ground states possible, p. 927 | Fractional occupations in the closed-shell expression. The same density for closed shells |
| First orbitals | Where the lack of idempotency is a problem: eigenvectors of the density with the largest eigenvalues, p. 391 | Fock matrix of the closed-shell form from the sum, diagonalized and filled, also for open shells, pp. 927, 928 | As Van Lenthe et al. |
| Energy of the sum | No upper bound, usually somewhat below the converged one, p. 391 | Not variational, p. 927 | No bound in either direction |
| Charged atoms | Change of the number of valence electrons, p. 391 | Possible by input, p. 927 | Not proposed |
| Convergence | – | Level shift, damping, then DIIS, p. 928 | DIIS alone, unchanged |

- The eigenvectors of the density need the transformation inverse to that of the Fock matrix, as Almlöf et al. say: in retained coordinates $-X^TSP_0SX$ and not $-X^TP_0X$. Tried in the preparation: the same states for water and N2, a worse first energy, no step less.
- Van Lenthe et al. report for Hartree–Fock that the core Hamiltonian needs 36 % more steps on average than the atoms and fails in 12 of 200 cases, the atoms in 2 (table 1, p. 929). Our small set gives 17 % with other methods of convergence.
- Almlöf et al. speak of an average of states, Van Lenthe et al. of an open-shell exchange that is left out. Which expression is meant is not clear to us ([entry](../../references/misprints.md#mis-vanlenthe2006-2)). Our [mean energy](../../derivations/scf/atomic-densities.md#atd-eq-116) is derived and was checked by enumeration.
- Van Lenthe et al. say that diagonalizing the sum gives back the atomic orbitals with their occupations, without naming a metric. It holds for each atom in its own metric and not in that of the molecule, where two equal occupied functions with overlap $S_{12}$ have the occupations $n(1\pm S_{12})$. A question of reading and not an error.

## Comparison: matrices from unique quartets

Almlöf et al., (4) and (5), p. 388, are the additions of [`SCF-EQ-007`](../../formulation/scf/hartree-fock.md#scf-eq-007) and [`SCF-EQ-008`](../../formulation/scf/hartree-fock.md#scf-eq-008) for one integral with four different functions and a closed shell: their $D$ is half of our $P$, and their factors 4 and 1 are then $2\cdot2$ and $\tfrac12\cdot2$. They do not write the factors for equal functions. Nothing is left out in part 2, so that their criteria (6) and (7) belong to part 3.

<a id="functional-choice"></a>
## Why fractional occupations

Two functionals were tried for the atom: the closed-shell expression with fractional occupations, and the [mean energy of the configuration](../../derivations/scf/atomic-densities.md#average-of-configuration). The first contains a repulsion of an open-shell electron with itself. H in 6-31G gets -0.348852 hartree in place of -0.498233, and the density is somewhat too wide: $\langle r^2\rangle$ is 3.32 in place of 2.87 bohr² for H, 14.35 in place of 13.27 for C. The second needs one Fock matrix more for each open shell and a coupling.
As a start both are equally good: 416 and 417 iterations over the 34 cases below. So the simpler one is proposed. Energies that can be compared with papers come from the second, in the check program only.

*3d and 4s.* Which of $4s^23d^{n}$ and $4s^13d^{n+1}$ is lower depends on the basis and the functional; in cc-pVDZ with the mean energy the sign changes at Ni, in 6-31G it does not. So no configuration is searched by energy, and the rule $n+\ell$ is a definition. For CrH it gave the lower of two states, for TiO (triplet, UHF) and FeH (quartet, UHF) the other configuration or the core Hamiltonian did better.

*Elements.* With the rule and some exceptions entered from memory both functionals converged for every element in the data of STO-3G, 6-31G, 6-31G\* and cc-pVDZ, in at most 14 steps, with enough functions in every case. The rule alone, as now proposed, has not been run over all elements. In STO-3G Zn has its 3d level above an empty 4p level, and its first determinant in a molecule lacks 3d electrons. That is a property of this basis.

<a id="n2-case"></a>
## The N2 case

N2, 6-31G, RHF, symmetry off. Energies in hartree, distances in bohr, steps in brackets for the first two rows; an own program with DIIS. At 2.6 bohr its energy for the core Hamiltonian agrees with that of `mahoqc-scf`, which needs 16 steps in place of 15.

| Distance | Core Hamiltonian | Atoms |
| ---: | ---: | ---: |
| 2.07 | -108.867875 (14) | -108.867875 (11) |
| 2.6 | **-108.313037** (15) | **-108.717865** (11) |
| 2.8 | -108.3260 | -108.6378 |
| 3.0 | -108.3301 | -108.5604 |
| 3.5 | -108.4390 | -108.3900 |
| 4.0 | -108.1810 | -108.2532 |
| 5.0 | -108.2158 | -108.0637 |

At 2.6 bohr both $\pi_g$ functions, which have the same level in the core Hamiltonian, lie below the third $\sigma_g$ function there; one of the two is filled in place of $3\sigma_g$, and the run ends on an [excited determinant](../../verification/cc-gradients.md#n2-determinant) that an earlier milestone met in an optimization. From the atoms the occupied valence functions are $2\sigma_g$, $2\sigma_u$, both $\pi_u$ and $3\sigma_g$. Two separate runs of `mahoqc-scf` confirm this energy: with symmetry on and these occupations fixed it gives -108.717865036, and with symmetry off it needs 11 steps from the orbitals of $F_0$ as a restart.

**The atoms are no guarantee.** They follow one smooth curve, the configuration of the equilibrium. At 3.5 and 5.0 bohr the core Hamiltonian ends **lower**, on determinants that fill the $\pi$ functions of one plane more than those of the other; RHF is a poor model of N2 there.

*43 cases* (26 RHF, 17 UHF or ROHF, twelve with ions; 6-31G or STO-3G, up to 36 functions):

- 34 end at the same energy from both starts, with 485 steps from the core Hamiltonian and 416 from the atoms. The atoms cost one Fock matrix more in each run.
- 6 end lower from the atoms: CuH and CrH in STO-3G by 0.013 and 0.009, OH (UHF) by 0.16, H2O⁺ (UHF and ROHF) by 0.07, N2⁺ (UHF) by 0.35.
- 3 do worse: N2⁺ (ROHF) ends 0.0094 higher, ZnO in STO-3G 0.048 higher, CN (UHF) does not converge in 200 steps.

So two starts that agree are no proof, and the manual must not promise a ground state.

<a id="measurements"></a>
## Measurements

Made on 2027-01-01 with programs outside the repository; no verification evidence. AMD Threadripper 3970X with 32 cores, shared with other work, binary64, flags of the Release build. **Only STO-3G, 6-31G, 6-31G\* and cc-pVDZ were real sets. cc-pVTZ, aug-cc-pVTZ, aug-cc-pVQZ and aug-cc-pV5Z were models** with the published numbers of shells and primitives and other exponents. What is said about the sets that M23 imports, up to aug-cc-pVQZ, must be repeated with the real data as far as the [plan](../../verification/larger-bases.md) asks for it; 5Z is not part of M23.

*One worker, all repulsion integrals of benzene,* from the time of 5 to 8 random quartets of each class times their number. Every row has the checks of the range.

| Evaluation | cc-pVDZ | Gain | aug-cc-pVTZ, model | Gain | Same bits |
| --- | ---: | ---: | ---: | ---: | --- |
| Present | 128 s | 1 | 3790 s | 1 | |
| Pair data kept | 109 s | 1.18 | 3256 s | 1.16 | yes |
| **Pair data kept, same operations in tight loops** | **47 s** | **2.7** | **649 s** | **5.8** | **yes** |
| Contraction and harmonics moved as well | 44 s | 2.9 | 605 s | 6.3 | no |
| The proposal with a table for the Boys function | 27 s | 4.8 | 488 s | 7.8 | no |

Equal bits: 194 830 elements in binary64. In binary32 204 484 quartets were tried, among them random shells with $\ell\le6$ and exponents from $10^{-3}$ to $10^7$: 18 662 were refused by both ways, no decision differed and no accepted element had other bits. Random pairs of shells that were refused when the pair was formed are not in these numbers. The quick test failed without need in 2106 cases, which costs time only.
The trial left out terms with an exactly zero coefficient, in the inner and the outer sums only and after a passed range test, which is the [rule of the design](../../design/larger-bases.md#zero-terms). The same program with these terms kept, run by the judge on 2027-01-02: 2.7 in place of 2.7 for cc-pVDZ and 5.3 in place of 5.9 for the aug-cc-pVTZ model, equal bits in both. This was a trial program for two scalar types; the gain in the library can be smaller.

*Estimated times and sizes for benzene,* without screening:

| Set | Functions | One worker, present | One worker, proposal | 16 workers | Full tensor | Packed |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| cc-pVDZ | 114 | 128 s | 47 s | 3 s | 1.4 GB | 0.17 GB |
| cc-pVTZ, model | 264 | 1110 s | 240 s | 17 s | 39 GB | 4.9 GB |
| aug-cc-pVTZ, model | 414 | 3790 s | 650 s | 47 s | 235 GB | 29.5 GB |
| aug-cc-pVQZ, model | 756 | 12 h | 1.6 h | 6.4 min | 2.6 TB | 327 GB |
| aug-cc-pV5Z, model | 1242 | 121 h | 13 h | 52 min | 19 TB | 2.4 TB |

*Workers.* Random quartets on threads of the C++ library: efficiency 0.96 to 0.97 with 8 and 0.94 to 0.95 with 16 workers at a load of 3 to 4 by others. The ordered sums were not part of this. The additions to the matrices alone take 18 s on one worker for the aug-cc-pVTZ model.

*Unique quartets against full sums,* integrals of `mahoqc-integrals` for water in cc-pVDZ: at most $2\cdot10^{-14}$ in $\mathcal J$ and $3\cdot10^{-14}$ in $\mathcal K$ for random symmetric matrices, solid harmonics and Cartesian; RHF energy within $7\cdot10^{-14}$ hartree of `mahoqc-scf`, UHF and ROHF cations within $3\cdot10^{-14}$. With the factor of eight images for every quartet the errors are 90 and 67. Order of the sums, a trial in Python with the stored tensor of four waters in STO-3G and 32 groups, not a direct calculation in C++: 1 to 4 threads with shuffled starts gave one and the same $G$; six sums in the order of arrival gave six different ones, up to $7\cdot10^{-15}$ apart.

*Atom with the integrals of the library against the radial form:* Zn in 6-31G -1777.48109826, Xe in STO-3G -7162.10420964, Br in cc-pVDZ -2572.19323487 hartree, equal in all digits printed; 8, 1 and 7 steps. Binary32 converges for all three.

*Published atoms with the mean energy:* Dunning (1989), table X, p. 1019, cc-pVDZ: B, C, N, O, F and Ne agree within $5\cdot10^{-7}$ hartree, C, N and O with the corrections of [`ATD-EQ-118`](../../derivations/scf/atomic-densities.md#atd-eq-118).

<a id="open"></a>
## What is not settled

- **The state.** No start can promise the lowest one. "Lower" above means lower than the other starts that were tried.
- **Diffuse functions.** Acetylene in the aug-cc-pVTZ model did not converge in 200 steps with the default thresholds: last residual $5\cdot10^{-11}$, threshold $1.5\cdot10^{-11}$. With $10^{-9}$ for both thresholds it took 14. The smallest overlap eigenvalue of benzene in the model is $2\cdot10^{-7}$. Whether the defaults can be reached with the real sets is open.
- **Not run:** the start with symmetry on, with its ties, descent and fixed occupations; atoms in binary128 and MPFR; an occupied f shell; cc-pVTZ and aug-cc-pVDZ; any molecule above 36 functions with the start.
- **Ground configurations** were entered from memory for the trials and are not used.
- **No complete Fock matrix from unique quartets** exists in C++. The time of the ordered sums and the rule that cuts the groups are not tested.
- **The bound** [`SCF-EQ-012`](../../formulation/scf/hartree-fock.md#scf-eq-012) holds for plain stored sums. For the stored sums with compensation, used with symmetry on, no bound was derived.
- The square of the 3j symbol [`ATD-EQ-112`](../../derivations/scf/atomic-densities.md#atd-eq-112) was checked for $\ell\le6$ and not proved in general. It enters the independent check only.
