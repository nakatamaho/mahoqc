# Misprints found in papers and books

For a reader who has the source open. The page lists the places found so far during the development of MahoQC at which, in our reading, a printed formula, number, label, sign or citation is wrong, and those that do not agree with our derivation or calculation or with another paper without a known reason, or that can be read in two ways.

**No confirmation by the authors is known to us except the published corrections named in class C. No human has checked this list.** The readers are AI agents, who can misread small print. An entry speaks about the print, not about the results or programs of the authors; the one exception, [`MIS-Noga1987-1`](#mis-noga1987-1), repeats what the authors say themselves.

<a id="classes"></a>
## Classes

| Class | Meaning | Entries |
| --- | --- | ---: |
| **A**, misprint | The print contradicts itself, a definition beside it, a symmetry or a free label, or our independent derivation with a numerical or symbolic test, and a plain reading leaves no other meaning. At least two readers have looked at the page image | 127 |
| **B**, not settled | **No claim of an error.** The print differs from our result or from another paper, but another convention, another reading, a change that involves several equations, or an error of ours is not excluded | 46 |
| **C**, corrected | The authors or the publisher have printed a correction for this place | 4 |
| All | 49 papers, no book | 177 |

*Normally not listed,* though an unresolved reading may be recorded in class B: differences of convention or notation, omissions that the text announces, rounding, faults of text recognition, and wrong statements of ours about a source. Except for the errata of class C, which we have, no errata were searched for.

*Books.* No misprint is recorded for the [textbook of Helgaker, Jørgensen and Olsen](bibliography.md#helgaker-jorgensen-olsen-mest), of which many sections were compared, nor for [Higham](bibliography.md#higham-2002), [Parlett](bibliography.md#parlett-1998) and [Serre](bibliography.md#serre-1977), of which a few pages were read. This says nothing about the pages not read.

<a id="use"></a>
## How to read and to add an entry

- **A proposal on this page is no formulation.** The formulas of MahoQC are in [`docs/formulation/`](../formulation/README.md) and are derived independently. They never cite this page as authority.
- *Influence on MahoQC* means a changed formula, code or reference value. One set of printed values is read differently: the singlet energies of CH2 in table I of Watts, Gauss and Bartlett, [`MIS-Watts1993-4`](#mis-watts1993-4). No other influence is known to us.
- *Proposed reading* is a change with which the formula agrees, all else as printed unless another change is named. Another repair may exist. "Our value", "comparison" and "comparison value" name a difference and do not say which side is right.
- *Evidence.* Most entries can be checked on the page. Where a calculation is named, its program is **not in the repository**, so that a reader cannot repeat it from here; the equations of MahoQC that are linked have their own tests. Numbers such as "$1.7\cdot10^{-3}$, then $2\cdot10^{-32}$" are the error with the print and with the change. [What the list tests were](#list-tests) is said below.
- *Readers.* The cell names the milestone, who found the place, and after the semicolon who saw the same print on the page image. Whether the proposal is right is said by the class, not by this column:

| Code | Reader |
| --- | --- |
| D | The AI agent that wrote or judged the documents of the milestone (Claude models); without a milestone, an earlier reading of a paper not used so far |
| R | The second AI reader of the milestone: Claude Opus 5.5 for M2 and M7, GPT 6.3 Astra for M6, M8 to M11, M23 and the metric step |
| L | The first reading for this list: Pi, Claude Opus 5.6, 2027-01-01, every entry on the page image |
| S | The second reading of this list: Pi, GPT 6.3 Astra, 2027-01-01, every entry on the page image |
| Pr | No reader: the correction printed by the authors |

D and L are often the same model; S is another one. Every entry has L and S, except those of M14: they have D and S, and S read them for the review of M14 on the same day. [`MIS-Dewar1985-9`](#mis-dewar1985-9) was added after that and has one reader. Those of M23 have D and R, where D stands for several sessions of one model and counts as one reader.

*To add an entry:* take the next free number of the source, give page, place (equation, table, reference or text), evidence and class, and adjust the counts above. The class is C for a published correction of that place and otherwise B, until the evidence and a second reader of the page image meet the definition of A. The evidence is an independent derivation or the source itself, never another program. IDs are never renumbered or used again; an entry that turns out wrong stays, is marked as withdrawn and is counted in a row of its own. The rule is in [`AGENTS.md`](../../AGENTS.md).

<a id="list-tests"></a>
### List tests

Calculations in binary64 with random numbers, written by reader L for this page. With the change both sides agreed to rounding. The print disagreed wherever it can be evaluated; some printed labels prevent that, as in (35) of the first paper.

| Paper | What was compared | Also in force |
| --- | --- | --- |
| Gauss, Stanton and Bartlett (1991), (32) to (35) | Two-particle density from operators on determinants, three electrons in six spin orbitals, divided by 4 and symmetrized as in the paper | (36) to (38) as printed, (26) with the sum over $n$ |
| Scheiner et al., (A21), (A25), (A28) | Spin-summed densities in the same way, two occupied and two virtual orbitals | (A21) changed in (A25) |
| Rendell and Lee, (49), (58) | (49) as above; (58) against the full sum | In (49) both changes, and $[\tau Z]$ as the full sum |
| Lee and Rendell, (11), (15), (17), (18), (21) | Derivative of their own energy (1), three occupied and three virtual orbitals; (11) through (8) to (10), the last three as coefficients in (28) | (11) changed in (21) |
| Scuseria, (13), (19), text after (6) | The same derivative; restricted against full sum | (14) and (18) as printed |
| Watts et al. (1993), (25) | Operators on determinants, sign of the hole term | Nothing |

Reader S made small calculations of its own, without these programs, for (32) to (35) of the first paper, (49) of Rendell and Lee, (15) of Lee and Rendell, and for the unsettled [`MIS-Koch1996-4`](#mis-koch1996-4) and [`MIS-Watts1993-8`](#mis-watts1993-8).

<a id="papers"></a>
## Papers

<a id="moller1934"></a>
### Møller and Plesset (1934)

[Bibliography](bibliography.md#moller-plesset-1934)

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-moller1934-1"></a>`MIS-Moller1934-1` | p. 619, (21) | Two terms on the right side without a sign between them | A plus sign | A | Orders collected from (17) to (20) of the paper; [`MP2-EQ-102`](../derivations/mp2/mp2.md#mp2-eq-102); [notes](../notes/mp2/m6-mp2-notes.md#mp1934-reading) | M6: R; L, S |
| <a id="mis-moller1934-2"></a>`MIS-Moller1934-2` | p. 620, text after (26) | The reference energy in the condition of no degeneracy has no mark of its order | The energy of order zero, as in (28), (29) | A | (28) and (29) of the paper; [notes](../notes/mp2/m6-mp2-notes.md#mp1934-reading) | M6: R; L, S |
| <a id="mis-moller1934-3"></a>`MIS-Moller1934-3` | p. 621, (33) | The subtracted diagonal term without a factor | Factor $\tfrac12$ | A | The compensating term in (34) has it, and only then do both cancel in (35); [notes](../notes/mp2/m6-mp2-notes.md#mp1934-reading) | M6: R; L, S |
| <a id="mis-moller1934-4"></a>`MIS-Moller1934-4` | p. 622, (40) | A sum over four labels without a restriction of the pairs | Each determinant once, or a factor $\tfrac14$ | B | The text after (30) allows independent labels; a restricted reading is not excluded; [`MP2-EQ-106`](../derivations/mp2/mp2.md#mp2-eq-106); [notes](../notes/mp2/m6-mp2-notes.md#mp1934-reading) | M6: R; L, S |

<a id="garrod1964"></a>
### Garrod and Percus (1964)

[Bibliography](bibliography.md#garrod-percus-1964)

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-garrod1964-1"></a>`MIS-Garrod1964-1` | p. 1765, (5.8) | $-\delta(r_2-r_2')\gamma(r_1\mid r_1')$ | $-\delta(r_2-r_2')\gamma(r_1'\mid r_1)$ | A | The other three terms with $\gamma$ have the primed label first; $Q$ must keep its value if 1 and 2 are exchanged on both sides; [`RDM-EQ-017`](../formulation/rdm/rdm.md#rdm-eq-017); [notes](../notes/rdm/m8-rdm-notes.md#operator-comparisons). No effect for real matrices | M8: R; L, S |
| <a id="mis-garrod1964-2"></a>`MIS-Garrod1964-2` | p. 1766, (5.15) | $-\delta(n_2,m_2)\gamma(n_1\mid m_1)$ | $-\delta(n_2,m_2)\gamma(m_1\mid n_1)$ | A | As for the entry above | M8: R; L, S |
| <a id="mis-garrod1964-3"></a>`MIS-Garrod1964-3` | p. 1765, (5.8), first term | $\Gamma(r_1',r_2'\mid r_2,r_2)$ | $\Gamma(r_1',r_2'\mid r_1,r_2)$ | A | With equal labels the term is zero by the antisymmetry (5.1); (5.15) has different ones | L; S |

<a id="bjorck1971"></a>
### Björck and Bowie (1971)

[Bibliography](bibliography.md#bjorck-bowie-1971)

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-bjorck1971-1"></a>`MIS-Bjorck1971-1` | p. 360, last display | $2(-1)^p$ in front of the binomial coefficient | $2(-1)^{p+1}$ | A | For $p=1$ the print gives $-\tfrac34Q^2$, (5) and (6) of the paper give $+\tfrac34Q^2$; [`SCF-EQ-006`](../formulation/scf/hartree-fock.md#scf-eq-006); [notes](../notes/scf/m3-scf-notes.md#metric-comparison) | Metric step: D; R, L, S |
| <a id="mis-bjorck1971-2"></a>`MIS-Bjorck1971-2` | p. 360, display before it | $+(-1)^{p+1}$ in front of the first term left out | A minus sign: the finite sum is the full series minus the rest | A | Expansion of $(I-Q)^{-1/2}$, for $p=1$ the rest begins with $+\tfrac38Q^2$; the sign of the entry above follows from it | L; S |

<a id="almlof1982"></a>
### Almlöf, Faegri and Korsell (1982)

[Bibliography](bibliography.md#almlof-faegri-korsell-1982)

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-almlof1982-1"></a>`MIS-Almlof1982-1` | p. 387, right column | The original approach of Wilhite and Euwema is cited as 12, 13 | 16, 17 | A | The same column cites these authors as 16, 17; in the list, pp. 398–399, these are their papers, and 12 and 13 are by others | M23: D; R |
| <a id="mis-almlof1982-2"></a>`MIS-Almlof1982-2` | p. 392, footnote | $2^{-1/2}(d_{x^2}-d_{y^2})$ has the norm $2/\sqrt3$ | $\sqrt{2/3}$ | A | For normalized functions $\langle d_{x^2}\vert d_{y^2}\rangle=1/3$, so the integral of the square is $2/3$. The remedy named next, to normalize to $3/2$, agrees with $2/3$ if it means the integral of the square | M23: D; R |
| <a id="mis-almlof1982-3"></a>`MIS-Almlof1982-3` | p. 393, text after (29) | The functions $i=1,\ldots,l$ span a one-dimensional representation | An $l$-dimensional one | A | For the identity (29) gives the character $l$; the next sentence speaks of degenerate sets | M23: D; R |
| <a id="mis-almlof1982-4"></a>`MIS-Almlof1982-4` | p. 387, (2) | $T_{ijkl}$ with the factor $\alpha_{ij}\alpha_{kl}/[\pi(\alpha_{ij}+\alpha_{kl})]$ | Its square root, if $f_m$ in (1) has no dimension | B | By [`ERI-EQ-004`](../formulation/integrals/molecular-integrals.md#eri-eq-004) an integral over four normalized s functions scales with the root of the exponent; four equal ones with exponent $a$ on one center give $2\sqrt{a/\pi}$, the factor gives $a/\pi$. Not settled because $f_m$ is not defined and the factor is later used as an estimate only | M23: D; R |
| <a id="mis-almlof1982-5"></a>`MIS-Almlof1982-5` | p. 395, caption of table I | Criterion (7) was used for contributions to the Fock matrix | Perhaps (6) | B | By p. 388 (6) belongs to the Fock matrix and (7) to the energy, and (7) caused trouble with convergence. That (7) was used to select the contributions is possible | M23: D; R |

<a id="knowles1984"></a>
### Knowles and Handy (1984)

[Bibliography](bibliography.md#knowles-handy-1984)

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-knowles1984-1"></a>`MIS-Knowles1984-1` | p. 317, (9) | $\tfrac12$ in front of the Coulomb sum of opposite spins | Factor 1 | A | The sums are not restricted and the sums of equal spin have their $\tfrac12$ already; (10) of the paper; [`DET-EQ-106`](../derivations/ci/ci.md#det-eq-106); [notes](../notes/ci/m7-ci-notes.md#second-reading) | M7: R; L, S |
| <a id="mis-knowles1984-2"></a>`MIS-Knowles1984-2` | p. 317, text on the strings | "Ascending" order explained by an inequality that decreases | The inequality the other way round | A | The example on p. 318 ascends; [notes](../notes/ci/m7-ci-notes.md#second-reading) | M7: R; L, S |

<a id="lee1984"></a>
### Lee, Kucharski and Bartlett (1984)

[Bibliography](bibliography.md#lee-kucharski-bartlett-1984). The paper is not used by MahoQC so far. The corrections were not tested by us.

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-lee1984-1"></a>`MIS-Lee1984-1` | p. 5909, table I, line 4, first term | Minus sign | Plus sign | C | Erratum, J. Chem. Phys. 82, 5761 (1985), read | Pr; L, S |
| <a id="mis-lee1984-2"></a>`MIS-Lee1984-2` | p. 5909, table I, line 12, first two terms, and the last two terms of the table | No factor | Factor $\tfrac12$ for each of the four | C | The same erratum, read | Pr; L, S |

<a id="handy1985"></a>
### Handy et al. (1985)

[Bibliography](bibliography.md#handy-1985)

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-handy1985-1"></a>`MIS-Handy1985-1` | p. 153, (11); p. 154, (17) follows from it | The two terms with $V$ of (12) once | Twice | A | Gradient against differences of the energy, 40 digits: error $1.7\cdot10^{-3}$, then $2\cdot10^{-32}$; [`MPG-EQ-009`](../formulation/mp2/mp2-densities.md#mpg-eq-009); [notes](../notes/mp2/m10-mp2-gradients-notes.md#gradient-misprints). The copy read is partly reset by text recognition; (11) and (12) are images of the print | M10: D; R, L, S |

<a id="rice1986"></a>
### Rice et al. (1986)

[Bibliography](bibliography.md#rice-1986)

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-rice1986-1"></a>`MIS-Rice1986-1` | p. 964, (2.9) | Derivative with respect to $U_{qp}$ multiplied by $U^a_{pq}$ | The same order of labels in both factors | A | (2.5) of the paper defines $U^a_{qp}$ as the coefficient; [notes](../notes/mp2/m10-mp2-gradients-notes.md#gradient-misprints) | M10: D; R, L, S |
| <a id="mis-rice1986-2"></a>`MIS-Rice1986-2` | p. 966, text | Reference to an equation (2.33) | (2.28) | A | The paper has no (2.33); the subject named is that of (2.28) | M10: D; L, S |

<a id="salter1987"></a>
### Salter et al. (1987)

[Bibliography](bibliography.md#salter-1987)

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-salter1987-1"></a>`MIS-Salter1987-1` | p. 66, (11), last term | $\langle ij\Vert b\rangle$ | $\langle ij\Vert cb\rangle$ | A | An integral has four labels; with it the gradient agrees with differences of the energy; [notes](../notes/mp2/m10-mp2-gradients-notes.md#gradient-misprints) | M10: D; R, L, S |

<a id="simandiras1987"></a>
### Simandiras, Amos and Handy (1987)

[Bibliography](bibliography.md#simandiras-1987)

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-simandiras1987-1"></a>`MIS-Simandiras1987-1` | p. 10, (2) | $-4$ in front of both terms with amplitudes | $-4$ for the term with $t_{ij}^{cb}$ and $+4$ for that with $t_{kj}^{ab}$, together with the next entry | A | Gradient against differences of the energy: $5.5\cdot10^{-3}$ as printed, $7\cdot10^{-34}$ with this entry and the next, neither alone suffices; (17) of [Handy et al.](bibliography.md#handy-1985); [`MPG-EQ-009`](../formulation/mp2/mp2-densities.md#mpg-eq-009); [notes](../notes/mp2/m10-mp2-gradients-notes.md#gradient-misprints), which name the assumption on the sign of $b^x$ | M10: D; R, L, S |
| <a id="mis-simandiras1987-2"></a>`MIS-Simandiras1987-2` | p. 10, (3) | $V_{kj}$ and $V_{bc}$ without a factor | Factor 2 in both definitions, together with the entry above. (2) and (8) contain $V$ and then need no factor of their own | A | As for the entry above; the same factor as in [`MIS-Handy1985-1`](#mis-handy1985-1) | M10: D; R, L, S |

<a id="noga1987"></a>
### Noga and Bartlett (1987)

[Bibliography](bibliography.md#noga-bartlett-1987). The paper is not used by MahoQC so far. The corrections were not tested by us.

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-noga1987-1"></a>`MIS-Noga1987-1` | pp. 7046–7048, tables III to V, VII, VIII, energies of full CCSDT | The values that table I of the erratum gives in parentheses, not every value of the tables | The values of table I of the erratum | C | Erratum, J. Chem. Phys. 89, 3401 (1988), read. The cause is stated there by the authors: a factor of 2 in a nonlinear term of the singles in their program, in full CCSDT only. This is no observation of ours | Pr; L, S |
| <a id="mis-noga1987-2"></a>`MIS-Noga1987-2` | p. 7045, table II, (II.2) to (II.6), (II.13), (II.14) | Labels exchanged, in (II.2) also the sign; in (II.3) and (II.4) a term with the Fock matrix missing | Table II of the erratum | C | The same erratum, read. According to it the missing term matters only for orbitals that are not Hartree–Fock orbitals | Pr; L, S |

<a id="scheiner1987"></a>
### Scheiner et al. (1987)

[Bibliography](bibliography.md#scheiner-1987)

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-scheiner1987-1"></a>`MIS-Scheiner1987-1` | p. 5371, (A25) | No term with $\delta_{ij}$ | $+2\delta_{ij}Q_{ab}$ inside the braces | A | (48) of [Rendell and Lee](bibliography.md#rendell-lee-1991) has it; list test; [`CCG-EQ-032`](../formulation/cc/ccsd-multipliers.md#ccg-eq-032); [notes](../notes/cc/m11-cc-gradients-notes.md#print) | M11: D; R, L, S |
| <a id="mis-scheiner1987-2"></a>`MIS-Scheiner1987-2` | p. 5371, (A28), first term | $2(\tau_{ij}^{ab}-\tau_{ji}^{ab})$ | $2\tau_{ij}^{ab}-\tau_{ji}^{ab}$ | A | The direct term cannot vanish for equal holes; list test; [notes](../notes/cc/m11-cc-gradients-notes.md#print) | M11: D; R, L, S |
| <a id="mis-scheiner1987-3"></a>`MIS-Scheiner1987-3` | p. 5371, (A21), term with singles | $Z_i^at_j^a$, summed over $i$ | $Z_i^at_i^b$ | A | The left side has $a,b$ and no $j$; list test. $Z_i^bt_i^a$ gives the same after the symmetrization | L; S |

<a id="trucks1988"></a>
### Trucks et al. (1988)

[Bibliography](bibliography.md#trucks-1988)

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-trucks1988-1"></a>`MIS-Trucks1988-1` | p. 361, definition of $A$ | Denominator $\epsilon_a-\epsilon_b$ | $\epsilon_a-\epsilon_i$ | A | The print is zero or undefined for $a=b$; p. 62 of [Salter et al.](bibliography.md#salter-1987); [notes](../notes/mp2/m10-mp2-gradients-notes.md#gradient-misprints) | M10: D; R, L, S |
| <a id="mis-trucks1988-2"></a>`MIS-Trucks1988-2` | p. 362, (11b), last term | Inside the bracket with $-\tfrac12$ | $+\tfrac12$ for this term, together with the next entry | A | (12b) of the paper; (11) of Salter et al.; gradient against differences of the energy, $9\cdot10^{-4}$, then $3\cdot10^{-33}$; [notes](../notes/mp2/m10-mp2-gradients-notes.md#gradient-misprints) | M10: D; R, L, S |
| <a id="mis-trucks1988-3"></a>`MIS-Trucks1988-3` | p. 362, (11b), the same term | Under a sum over $j,k,b$, which leaves $c$ free and $k$ without use | A sum over $j,b,c$ | A | Free labels; [notes](../notes/mp2/m10-mp2-gradients-notes.md#gradient-misprints) | M10: D; R, L, S |

<a id="dunning1989"></a>
### Dunning (1989)

[Bibliography](bibliography.md#dunning-1989)

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-dunning1989-1"></a>`MIS-Dunning1989-1` | p. 1017, text | The primitive set of cc-pVDZ is $(9s5p1d)$ | $(9s4p1d)$ | A | Table X, p. 1019, p. 1022 and the recommendation of the $(4p)$ set on p. 1017; [record](../verification/basis.md#source-fidelity-of-imported-data) | M2: R; L, S |
| <a id="mis-dunning1989-2"></a>`MIS-Dunning1989-2` | p. 1014, table VII | Most diffuse $p$ exponent of the $(4p)$ set of oxygen 0.2754 | Comparison value: 0.2753, in the data of the Basis Set Exchange | B | Cause not known, and not known which value was meant; [record](../verification/basis.md#cc-pvdz-oxygen-p-exponent). MahoQC uses the data as they are (owner decision) | M2: R; L, S |
| <a id="mis-dunning1989-3"></a>`MIS-Dunning1989-3` | p. 1019, table X, note a | Reference 32 for the accurate Hartree–Fock energies | Reference 33 | A | The caption of the table names 33 for the same energies, as does the text on p. 1017 | L; S |
| <a id="mis-dunning1989-4"></a>`MIS-Dunning1989-4` | p. 1023, note 26 | The initial exponents were taken from Duijneveldt, Ref. 26 | Ref. 27 | A | The note cites itself; 27 is the report of van Duijneveldt, and p. 1020 cites it as 27 | M23: D; R |

<a id="haser1989"></a>
### Häser and Ahlrichs (1989)

[Bibliography](bibliography.md#haser-ahlrichs-1989)

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-haser1989-1"></a>`MIS-Haser1989-1` | p. 106, (16) | The factor $\alpha_{\mathrm{NM}}\alpha_{\mathrm{KL}}/[\pi(\alpha_{\mathrm{NM}}+\alpha_{\mathrm{KL}})]$ as an estimate of the largest integral | Its square root | B | As for [`MIS-Almlof1982-4`](#mis-almlof1982-4), from which it is taken. (17) and (18) follow from the print as it stands, so a slip at this place is not shown | M23: D; R |

<a id="koch1990"></a>
### Koch et al. (1990)

[Bibliography](bibliography.md#koch-1990)

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-koch1990-1"></a>`MIS-Koch1990-1` | p. 4930, (79), last term | $T_{kk'}^{cq}L_{kck'p}$ | $T_{kk'}^{cp}L_{kck'q}$ | A | (105) on p. 4932 uses the matrix with the labels in this place; numerical comparison; [notes](../notes/cc/m11-cc-gradients-notes.md#print) | M11: D; R, L, S |

<a id="frisch1990"></a>
### Frisch, Head-Gordon and Pople (1990)

[Bibliography](bibliography.md#frisch-1990)

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-frisch1990-1"></a>`MIS-Frisch1990-1` | p. 277, (11) | Plus signs on both terms with a density | Minus signs, with (10) unchanged | A | Gradient against differences of the energy, $1.0\cdot10^{-3}$, then $3\cdot10^{-33}$; [`RSP-EQ-004`](../formulation/gradients/orbital-response.md#rsp-eq-004); [notes](../notes/mp2/m10-mp2-gradients-notes.md#gradient-misprints) | M10: D; R, L, S |

<a id="gauss1991a"></a>
### Gauss, Stanton and Bartlett (1991)

[Bibliography](bibliography.md#gauss-stanton-bartlett-1991)

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-gauss1991a-1"></a>`MIS-Gauss1991a-1` | p. 2625, (14) | $f_{ii}-f_{jj}$ | $f_{ii}+f_{jj}$ | A | Exchange of the holes; [notes](../notes/cc/m11-cc-gradients-notes.md#print) | M11: D; R, L, S |
| <a id="mis-gauss1991a-2"></a>`MIS-Gauss1991a-2` | p. 2626, (15) | $\widetilde{\mathcal W}_{mnie}$ | $\widetilde{\mathcal W}_{iemn}$ | A | The block defined in (22); numerical comparison; [`CCG-EQ-009`](../formulation/cc/ccsd-multipliers.md#ccg-eq-009); [notes](../notes/cc/m11-cc-gradients-notes.md#print) | M11: D; R, L, S |
| <a id="mis-gauss1991a-3"></a>`MIS-Gauss1991a-3` | p. 2626, (18) | $-\tfrac12$ | $+\tfrac12$ | A | With (5) and (6) of the paper; numerical comparison; [notes](../notes/cc/m11-cc-gradients-notes.md#print). Vanishes without singles | M11: D; R, L, S |
| <a id="mis-gauss1991a-4"></a>`MIS-Gauss1991a-4` | p. 2627, (26) | Sum over $m$ | Sum over $n$ | A | $m$ is a free label; [notes](../notes/cc/m11-cc-gradients-notes.md#print) | M11: D; R, L, S |
| <a id="mis-gauss1991a-5"></a>`MIS-Gauss1991a-5` | p. 2627, (32), first term | $+\tfrac14$ | $-\tfrac14$, with (38) as printed | A | List test; [`CCG-EQ-012`](../formulation/cc/ccsd-multipliers.md#ccg-eq-012); [notes](../notes/cc/m11-cc-gradients-notes.md#print) | M11: D; R, L, S |
| <a id="mis-gauss1991a-6"></a>`MIS-Gauss1991a-6` | p. 2627, (33), last bracket | $\sum_{nf}\mathcal V_{jfnb}\lambda_{ef}^{mn}$ | $\mathcal V_{jemb}$ of (38) alone | A | The quantity is linear in the multipliers; list test with entries 4 and 7 in force; [notes](../notes/cc/m11-cc-gradients-notes.md#print) | M11: D; R, L, S |
| <a id="mis-gauss1991a-7"></a>`MIS-Gauss1991a-7` | p. 2627, (33), last term | $\tfrac32$ | $\tfrac38$ | A | List test with entries 4 and 6 in force; [notes](../notes/cc/m11-cc-gradients-notes.md#print) | M11: D; R, L, S |
| <a id="mis-gauss1991a-8"></a>`MIS-Gauss1991a-8` | p. 2627, (34) | $\mathcal V_{kfia}$ | $\mathcal V_{ifka}$, with (38) as printed | A | List test; [notes](../notes/cc/m11-cc-gradients-notes.md#print). An exchange of labels in (38) would repair this one and not (32) | M11: D; R, L, S |
| <a id="mis-gauss1991a-9"></a>`MIS-Gauss1991a-9` | p. 2627, (35) | $\mathcal V_{meia}$ | $\mathcal V_{icmb}$, with (38) as printed | A | The print loses the label $c$ and leaves $e$ free; list test; [notes](../notes/cc/m11-cc-gradients-notes.md#print) | M11: D; R, L, S |
| <a id="mis-gauss1991a-10"></a>`MIS-Gauss1991a-10` | p. 2628, (51) | $D_{ai}$ under a sum over $e,m$ | $D_{em}$ | A | The equation is to be solved for the response density, which must run over the columns $e,m$ of the matrix in the bracket; as printed it stands outside the sum; (56) of the paper; [notes](../notes/cc/m11-cc-gradients-notes.md#response-comparison) | M11: D; R, L, S |

<a id="gauss1991b"></a>
### Gauss et al. (1991)

[Bibliography](bibliography.md#gauss-1991)

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-gauss1991b-1"></a>`MIS-Gauss1991b-1` | p. 211, (8), second line | $A_{2MAI}^{\beta\beta\alpha\beta}$ | $A_{2MAI}^{\beta\beta\alpha\alpha}$ | A | (13) defines no such case; (35) of [Lauderdale et al. (1992)](bibliography.md#lauderdale-1992); [`RSP-EQ-016`](../formulation/gradients/rohf-response.md#rsp-eq-016); [notes](../notes/mp2/m10-mp2-gradients-notes.md#rohf-gradient-comparison) | M10: D; R, L, S |
| <a id="mis-gauss1991b-2"></a>`MIS-Gauss1991b-2` | p. 210, text after (3) | Reference to (2) | (3) | A | The subject named is that of (3); [notes](../notes/mp2/m10-mp2-gradients-notes.md#rohf-gradient-comparison) | M10: D; R, L, S |
| <a id="mis-gauss1991b-3"></a>`MIS-Gauss1991b-3` | p. 211, (10) | The first bracket is not closed | Closed before the next sum | A | The sums of (8) and (9) | L; S |

<a id="knowles1991"></a>
### Knowles et al. (1991)

[Bibliography](bibliography.md#knowles-1991)

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-knowles1991-1"></a>`MIS-Knowles1991-1` | p. 135, tables 1 to 3, labels of the rows from the second on | $E_0+E_2$, $E_0+E_3$ and so on | $E_2$, $E_3$ and so on: single orders | A | Size of the numbers; (16) of the paper; [plan](../verification/mp2.md#rohf-published) | M10: R; L, S |
| <a id="mis-knowles1991-2"></a>`MIS-Knowles1991-2` | p. 135, table 4, RMP, third order | $-01.14799$ | $-91.14799$ | A | The neighbours in the column and in the row | M10: D; L, S |
| <a id="mis-knowles1991-3"></a>`MIS-Knowles1991-3` | p. 135, table 2, RMP, second order | $-0.122238$ | Our value: $-0.122237$ | B | Differs by $7.4\cdot10^{-7}$ hartree; cause not known; [result](../verification/mp2.md#rohf-step-2-published) | M10: D; R, L, S |
| <a id="mis-knowles1991-4"></a>`MIS-Knowles1991-4` | p. 135, table 3, RMP, second order | $-0.176024$ | Our value: $-0.176022$ | B | Differs by $2.2\cdot10^{-6}$ hartree; as above | M10: D; R, L, S |

<a id="kucharski1991"></a>
### Kucharski and Bartlett (1991)

[Bibliography](bibliography.md#kucharski-bartlett-1991). Note 18 of the [paper of 1992](bibliography.md#kucharski-bartlett-1992) says that several misprints in the tables and figures of this one are corrected there, but **not which**. The entries are our comparison of the two papers and no statement of the authors. Not used by MahoQC so far and not tested by us.

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-kucharski1991-1"></a>`MIS-Kucharski1991-1` | p. 395, table 1, $T_1$, last term | No factor | $\tfrac14$ | A | The last term of $T_2$ in the same table has the same integral with $\tfrac14$, and the sums over one pair have $\tfrac12$: two pairs of equivalent labels. Comparison with table I of [the paper of 1992](bibliography.md#kucharski-bartlett-1992), which has $\tfrac14$ | D; L, S |
| <a id="mis-kucharski1991-2"></a>`MIS-Kucharski1991-2` | p. 395, table 1, $T_4$, second line, first term | An amplitude with the labels $m,n$ and no factor that carries them | An intermediate $\chi$ with the labels $i,j,m,n$ in front of it | A | $m,n$ are not summed against anything and $i,j$ are lost; $T_3$ in the same table has the factor. Comparison with the paper of 1992, which has it | L; S |
| <a id="mis-kucharski1991-3"></a>`MIS-Kucharski1991-3` | p. 395, table 1, $T_4$, last line, term with $\chi'^{kcld}_{me}$ | Minus sign | Comparison: plus sign in 1992, **with another definition** of $\chi^{\prime}$ | B | (13) of table II of 1992 has another sign, factor and order of labels than (13) of table 2 here. The sign must not be changed alone; which of the two places was corrected is not said | L; S |
| <a id="mis-kucharski1991-4"></a>`MIS-Kucharski1991-4` | p. 398, table 2, (6a), (8) to (8b), (9), (11) to (14) | (6a): $+P(ab)$. The others: signs, factors or labels that differ from those of 1992 | Comparison: table II of 1992, in (6a) $-P(ab)$ | B | The paper of 1992, p. 4284. It divides some intermediates in another way, with a new (8c), so that the tables can be compared only as a whole, and a difference need not be a misprint | D; L, S |

<a id="lauderdale1991"></a>
### Lauderdale et al. (1991)

[Bibliography](bibliography.md#lauderdale-1991)

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-lauderdale1991-1"></a>`MIS-Lauderdale1991-1` | p. 22, (4) | Sums over $i<j$ and $a<b$ only | Both orders of each pair | A | (3) of the paper sums over all pairs, and $f$ is Hermitian; [notes](../notes/mp2/m10-mp2-gradients-notes.md#rohf-comparison) | M10: R; L, S |
| <a id="mis-lauderdale1991-2"></a>`MIS-Lauderdale1991-2` | p. 23, (6), third line | $Q_2$ on the right side | $Q_1$ | A | The left side and the equation are those of the singles | M10: D; L, S |
| <a id="mis-lauderdale1991-3"></a>`MIS-Lauderdale1991-3` | p. 23, (6), fourth line | $+P$ at the end | A closing bracket and $P$ | A | The bracket is open, and the other lines end in this way | M10: D; L, S |
| <a id="mis-lauderdale1991-4"></a>`MIS-Lauderdale1991-4` | p. 23, (11a) | No sign between the terms $f_{\mathrm{ov}}T_3$ and $WT_3$ | A plus sign | A | (1b) and (11b) of the paper | M10: D; L, S |
| <a id="mis-lauderdale1991-5"></a>`MIS-Lauderdale1991-5` | p. 23, (6), second line | No $Q_2$ on the right side | $Q_2$ | A | The left side has it, as the other lines; $WT_2$ also has parts outside the doubles | L; S |

<a id="lee1991"></a>
### Lee and Rendell (1991)

[Bibliography](bibliography.md#lee-rendell-1991)

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-lee1991-1"></a>`MIS-Lee1991-1` | p. 6230, (11) | Coefficient 1 of $W_{kij}^{abc}$ and $W_{jki}^{abc}$ | 2 | A | Derivative of (1) of the paper (list test); the coefficients of $W$ then add to zero; [`CCG-EQ-055`](../formulation/cc/triples-gradient.md#ccg-eq-055); [notes](../notes/cc/m11-cc-gradients-notes.md#triples-comparison) | M11: D; R, L, S |
| <a id="mis-lee1991-2"></a>`MIS-Lee1991-2` | p. 6230, (15), second $K$ | $K_{jik}^{abc}$ | $K_{jik}^{bac}$ | A | Derivative of (1) (list test), for a symmetric integral in (6); [notes](../notes/cc/m11-cc-gradients-notes.md#triples-comparison) | M11: D; R, L, S |
| <a id="mis-lee1991-3"></a>`MIS-Lee1991-3` | p. 6230, (17), (18), (20) to (22) | No common factor | $\tfrac13$, as in (6) | A | (6) agrees with the derivative of (1), and (28) defines the matrices as its coefficients (list test for (17), (18), (21), algebra for (20), (22)); [notes](../notes/cc/m11-cc-gradients-notes.md#triples-comparison) | M11: D; R, L, S |
| <a id="mis-lee1991-4"></a>`MIS-Lee1991-4` | p. 6230, (18), (21) | Plus signs of $\epsilon_a$ and $\kappa$ | Minus signs, as in (6), together with the entry above | A | As for the entry above | M11: D; R, L, S |

<a id="rendell1991"></a>
### Rendell and Lee (1991)

[Bibliography](bibliography.md#rendell-lee-1991)

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-rendell1991-1"></a>`MIS-Rendell1991-1` | p. 6221, (15); p. 6222, (31), (32); p. 6223, (58), (59) | Sums of products of the combinations $(+)(+)$ and $(-)(-)$ | Twice these sums, the even ones with the diagonal and the odd ones without it, with the definitions as printed | A | The definitions (33) to (42), (66) to (71): off the diagonal both factors of a product contain $\tfrac12$, on it only one of them; (A16), (A17), (A36), (A37) of [Scheiner et al.](bibliography.md#scheiner-1987); list test for (58), with the next entry in force; [notes](../notes/cc/m11-cc-gradients-notes.md#print) | M11: D; R, L, S |
| <a id="mis-rendell1991-2"></a>`MIS-Rendell1991-2` | p. 6223, (58), (59) | No sign between the two sums | A plus sign | A | As for the entry above; [notes](../notes/cc/m11-cc-gradients-notes.md#print) | M11: D; R, L, S |
| <a id="mis-rendell1991-3"></a>`MIS-Rendell1991-3` | p. 6223, (58), (59), left side | $[tZ]$ | $[\tau Z]$ | A | The name in (46), (47) and (49) to (51); [notes](../notes/cc/m11-cc-gradients-notes.md#print) | M11: D; R, L, S |
| <a id="mis-rendell1991-4"></a>`MIS-Rendell1991-4` | p. 6222, (22), first two terms | $2v_{au}^{\beta i}-v_{ua}^{\beta i}$ | $v_{au}^{\beta i}-2v_{ua}^{\beta i}$ | A | The quantity is $r-2q$ of Scheiner et al., (A8), (A9), as (14) against (A1) shows; [notes](../notes/cc/m11-cc-gradients-notes.md#print) | M11: D; R, L, S |
| <a id="mis-rendell1991-5"></a>`MIS-Rendell1991-5` | p. 6222, (22), last bracket | $\tau_{ji}^{ab}-2\tau_{ij}^{ab}$ | $\tau_{ji}^{ab}-2t_{ij}^{ab}$, together with the entry above | A | As for the entry above | M11: D; R, L, S |
| <a id="mis-rendell1991-6"></a>`MIS-Rendell1991-6` | p. 6223, (49) | $2[\Omega_1]_{ij}^{ab}$ | $[\Omega_1]_{ij}^{ab}$ | A | List test; (A26) of Scheiner et al.; [notes](../notes/cc/m11-cc-gradients-notes.md#print). $[\Omega_1]$ of (60) contains the factor already; tested with the next entry in force | M11: D; R, L, S |
| <a id="mis-rendell1991-7"></a>`MIS-Rendell1991-7` | p. 6223, (49), term with $t_i^b$ | $-2([\omega_1]_j^a-[\omega_2]_j^a)$ | $-(2[\omega_1]_j^a-[\omega_2]_j^a)$ | A | List test; (A26) of Scheiner et al.; [notes](../notes/cc/m11-cc-gradients-notes.md#print). Tested with the entry above in force | M11: D; R, L, S |
| <a id="mis-rendell1991-8"></a>`MIS-Rendell1991-8` | p. 6223, (51), first term | $2(\tau_{ij}^{ab}-\tau_{ji}^{ab})$ | $2\tau_{ij}^{ab}-\tau_{ji}^{ab}$ | A | As [`MIS-Scheiner1987-2`](#mis-scheiner1987-2); (50) of the paper; [notes](../notes/cc/m11-cc-gradients-notes.md#print) | M11: D; R, L, S |
| <a id="mis-rendell1991-9"></a>`MIS-Rendell1991-9` | p. 6224, (76) | $G_{akbk}-Q_{ab}$, no equality sign | $G_{akbk}=-Q_{ab}$ | A | (74) and the other lines around it; [notes](../notes/cc/m11-cc-gradients-notes.md#print) | M11: D; R, L, S |
| <a id="mis-rendell1991-10"></a>`MIS-Rendell1991-10` | p. 6222, text on the cost of Scheiner et al. | $\tfrac72n_{\mathrm o}^4n_{\mathrm v}^2$ and $\tfrac{11}2n_{\mathrm o}^2n_{\mathrm v}^4$ | Comparison: $\tfrac{11}2$ and $\tfrac72$, as in (45) of Scheiner et al. | B | p. 5369 of [Scheiner et al.](bibliography.md#scheiner-1987). Which of the two papers has the right cost was not examined | L; S |

<a id="scuseria1991"></a>
### Scuseria (1991)

[Bibliography](bibliography.md#scuseria-1991)

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-scuseria1991-1"></a>`MIS-Scuseria1991-1` | p. 443, (13) | Plus sign | Minus sign, with (14) as printed | A | Derivative of (1) of the paper with (2) (list test); the operator $\mathcal P$ is a sum with plus signs, (A39) of [Scheiner et al.](bibliography.md#scheiner-1987); [notes](../notes/cc/m11-cc-gradients-notes.md#triples-comparison) | M11: D; R, L, S |
| <a id="mis-scuseria1991-2"></a>`MIS-Scuseria1991-2` | p. 443, (19) | Plus sign | Minus sign, with (18) as printed | A | The same test; [`CCG-EQ-058`](../formulation/cc/triples-gradient.md#ccg-eq-058); [notes](../notes/cc/m11-cc-gradients-notes.md#triples-comparison) | M11: D; R, L, S |
| <a id="mis-scuseria1991-3"></a>`MIS-Scuseria1991-3` | p. 443, (14), left side | $G^E_{iabf}$ | $G^F_{iabf}$ | A | (13) uses $E$ for the block with three occupied labels; the text on the same page and p. 5370 of Scheiner et al. call this block $F$ | L; S |
| <a id="mis-scuseria1991-4"></a>`MIS-Scuseria1991-4` | p. 443, text after (6) | Terms of (1) with $a=b$ or $b=c$ divided by 3 | By 2, if (1) is summed over $a\ge b\ge c$ | A | Two equal labels have three different orders in place of six; the restricted sum then equals the full one and (1) of [Lee and Rendell](bibliography.md#lee-rendell-1991) (list test). Terms with $a=b=c$ vanish | L; S |

<a id="gauss1992"></a>
### Gauss, Stanton and Bartlett (1992)

[Bibliography](bibliography.md#gauss-1992)

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-gauss1992-1"></a>`MIS-Gauss1992-1` | p. 7826, (6), second term | $\partial f_{mi}$ | $\partial f_{mj}$ | A | Derivative of (3) of the paper | M10: D; L, S |
| <a id="mis-gauss1992-2"></a>`MIS-Gauss1992-2` | p. 7826, text after (6) | Iterative solution of (1) and (2) | (2) and (3) | A | (1) is the energy | M10: D; L, S |
| <a id="mis-gauss1992-3"></a>`MIS-Gauss1992-3` | p. 7826, (4), first term in the bracket | A denominator $\lambda$ without $\partial$ | $\partial\lambda$ | A | The numerator has $\partial$, and so have all other derivatives of the equation | L; S |

<a id="kendall1992"></a>
### Kendall, Dunning and Harrison (1992)

[Bibliography](bibliography.md#kendall-dunning-harrison-1992)

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-kendall1992-1"></a>`MIS-Kendall1992-1` | p. 6798, table II, hydrogen, cc-pVDZ, $\zeta(p)$ | 0.727 | A smaller exponent; its value is open | B | 0.727 is the polarization exponent of cc-pVDZ itself ([Dunning (1989)](bibliography.md#dunning-1989), table XI, p. 1020), so the added function would be a copy. The next rows have 0.102 and 0.0848 | M23: D; R |

<a id="watts1992"></a>
### Watts, Gauss and Bartlett (1992)

[Bibliography](bibliography.md#watts-1992)

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-watts1992-1"></a>`MIS-Watts1992-1` | p. 2, (11), disconnected triple | Particles $b,c,d$ | $a,b,d$ | A | The free label $a$ is lost; (38) of [the paper of 1993](bibliography.md#watts-1993); [`CCG-EQ-045`](../formulation/cc/triples-gradient.md#ccg-eq-045); [notes](../notes/cc/m11-cc-gradients-notes.md#triples-comparison) | M11: D; R, L, S |

<a id="watts1993"></a>
### Watts, Gauss and Bartlett (1993)

[Bibliography](bibliography.md#watts-1993)

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-watts1993-1"></a>`MIS-Watts1993-1` | p. 8721, (19), (25), hole term | Minus sign with $t_{mi}^{bc}$ | Plus sign, or $t_{im}^{bc}$ | A | (2) of [the paper of 1992](bibliography.md#watts-1992); operators applied to determinants, in the list test and in M9; [`CC-EQ-028`](../formulation/cc/cc.md#cc-eq-028), [`CC-EQ-110`](../derivations/cc/cc.md#cc-eq-110) | M9: D; R, L, S |
| <a id="mis-watts1993-2"></a>`MIS-Watts1993-2` | p. 8723, (38), connected triple | Holes $i,j,l$ | $i,j,k$ | A | $l$ is not summed; (11) of the paper of 1992; [`CCG-EQ-045`](../formulation/cc/triples-gradient.md#ccg-eq-045); [notes](../notes/cc/m11-cc-gradients-notes.md#triples-comparison) | M11: D; R, L, S |
| <a id="mis-watts1993-3"></a>`MIS-Watts1993-3` | p. 8725, (65), lines for $a,b$ | $\epsilon_i-\epsilon_j$ and $\langle im\Vert je\rangle$ | $\epsilon_a-\epsilon_b$ and $\langle am\Vert be\rangle$ | A | (67) of the paper has the integral; free labels; [notes](../notes/mp2/m10-mp2-gradients-notes.md#rohf-gradient-comparison) | M10: D; R, L, S |
| <a id="mis-watts1993-4"></a>`MIS-Watts1993-4` | p. 8727, table I, all energies of the ${}^1A_1$ state | Integer part $-38$ | $-39$ | A | The energy differences in the same table; the full CI energy in [Bauschlicher and Taylor](bibliography.md#bauschlicher-taylor-1986); [record](../verification/cc.md#published-ch2). The reference values of MahoQC are read with $-39$ | M9: D; R, L, S |
| <a id="mis-watts1993-5"></a>`MIS-Watts1993-5` | p. 8725, (65) | No terms with $f_{ie}$ and $f_{ma}$ | Terms that vanish only for $f_{ia}=0$ | B | By algebra, not tested. Semicanonical orbitals do not make $f_{ia}$ vanish, but the terms may have been moved to another equation; [notes](../notes/mp2/m10-mp2-gradients-notes.md#rohf-gradient-comparison) | M10: D; L, S |
| <a id="mis-watts1993-6"></a>`MIS-Watts1993-6` | p. 8725, (65), last term of each of the four equations | Superscript $\alpha$ or $\beta$ at the right of $S_{ij}$, $S_{ab}$ | $\chi$, the perturbation, at the right; the spin stands at the left | A | The other derivatives of the equation, and the same terms in (67) | L; S |
| <a id="mis-watts1993-7"></a>`MIS-Watts1993-7` | p. 8725, (66), $D_{ab}$ | $-X_{ba}$ over $\epsilon_a-\epsilon_b$ | $-X_{ab}$, in the form of $D_{ij}$ | B | By algebra, if $X$ is antisymmetric; not tested, since this part vanishes at second order. To be read with the next entry | M10: D; L, S |
| <a id="mis-watts1993-8"></a>`MIS-Watts1993-8` | p. 8726, (67), last term of each equation | $+S_{ij}^{\chi}\epsilon_i$, $+S_{ab}^{\chi}\epsilon_a$ | Minus signs of these two terms; the sums with $S_{mn}$ as printed | B | (65) and (70) of the paper have minus signs. This alone does not make (65) to (67) agree: for one pair of levels the other terms of (67) also come out of (65) and (66) with the opposite sign. The signs of these equations hold together and are not settled | L; S |
| <a id="mis-watts1993-9"></a>`MIS-Watts1993-9` | p. 8726, (68) | Half of $\sum D_{mn}A_{mnai}$, its Fock part included | The Fock part once | B | Numerical test with multipliers of ours put in; no effect for $f_{ia}=0$; [`RSP-EQ-014`](../formulation/gradients/rohf-response.md#rsp-eq-014); [notes](../notes/mp2/m10-mp2-gradients-notes.md#rohf-gradient-comparison) | M10: D; R, L, S |
| <a id="mis-watts1993-10"></a>`MIS-Watts1993-10` | p. 8726, (70), $I_{ij}$ | No term with $f_{ie}D_{ej}$ | $-2\sum_ef_{ie}D_{ej}$ with the response part of $D$ | B | (15) of [Gauss et al. (1991)](bibliography.md#gauss-1991); gradient at second order, $3.7\cdot10^{-6}$, then $2\cdot10^{-33}$; not tested with triples; [notes](../notes/mp2/m10-mp2-gradients-notes.md#rohf-gradient-comparison) | M10: D; R, L, S |
| <a id="mis-watts1993-11"></a>`MIS-Watts1993-11` | p. 8727, table II, note a | State $2\,{}^1A_1$ | $2\,{}^2A_1$ | A | The head of the column; $\mathrm{CH}_2^+$ has an odd number of electrons | L; S |
| <a id="mis-watts1993-12"></a>`MIS-Watts1993-12` | p. 8730, table VI | UHF-CCSD(T) energy $-150.612353$; O–O distance 1.3434 Å with ROHF-CCSD(T) | Our values: energy $1.03\cdot10^{-6}$ hartree higher, distance 1.1 units of the last digit longer | B | Just outside the limits of our plan; cause not known, the exponents used are not certain; [result](../verification/cc-gradients.md#part-f-published) | M11: D; R, L, S |

<a id="gill1994"></a>
### Gill, Johnson and Pople (1994)

[Bibliography](bibliography.md#gill-johnson-pople-1994)

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-gill1994-1"></a>`MIS-Gill1994-1` | p. 68, text on table 1 | With a largest exponent 1000 times the smallest, $\langle P_1\rangle$ is greater than 0.9 | About 0.75; greater than 0.9 up to a ratio of about 35 | A | $N$ is the range of $\ln\zeta$ (p. 68), so a ratio of 1000 is $N=6.9$. The table itself has 0.751 for $N=7$ and 0.924 for $N=3$; integration of (21) gives 0.754 and 0.924 | M23: D; R |

<a id="koch1996"></a>
### Koch et al. (1996)

[Bibliography](bibliography.md#koch-1996)

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-koch1996-1"></a>`MIS-Koch1996-1` | p. 4159, (23), outer amplitudes | $2t_{jk}^{cb}-t_{kj}^{cb}$ | $2t_{jk}^{bc}-t_{kj}^{bc}$ | A | (13.7.104) of [the textbook](bibliography.md#helgaker-jorgensen-olsen-mest); determinants (M9); [`CC-EQ-020`](../formulation/cc/cc.md#cc-eq-020), [`CC-EQ-107`](../derivations/cc/cc.md#cc-eq-107) | M9: D; R, L, S |
| <a id="mis-koch1996-2"></a>`MIS-Koch1996-2` | p. 4159, (23), inner sum | $-\tfrac12$ | $+\tfrac12$ | A | (62) of the paper and the textbook; determinants (M9); [`CC-EQ-021`](../formulation/cc/cc.md#cc-eq-021), [`CC-EQ-107`](../derivations/cc/cc.md#cc-eq-107) | M9: D; R, L, S |
| <a id="mis-koch1996-3"></a>`MIS-Koch1996-3` | p. 4160, (44), last term | $\Lambda^{\mathrm p}_{\gamma i}\Lambda^{\mathrm p}_{\delta j}$ | $\Lambda^{\mathrm h}_{\gamma i}\Lambda^{\mathrm h}_{\delta j}$ | A | (60) on p. 4162 has the same product with $\Lambda^{\mathrm h}$; the term must give (25), where $i,j$ are annihilation labels; [`CC-EQ-005`](../formulation/cc/cc.md#cc-eq-005) | M9: R; L, S |
| <a id="mis-koch1996-4"></a>`MIS-Koch1996-4` | p. 4160, (45) | No factor | $\tfrac12$, **only** if $\Omega^{\mathrm B}$ is taken from (38) | B | (38) has a factor 2 that (37) does not have. But (42) and (60) give $\Omega$ in another normalization, and (60) is used with (45) as printed: the definitions of $\Omega$ differ, and no single change follows | L; S |

<a id="halkier1997"></a>
### Halkier et al. (1997)

[Bibliography](bibliography.md#halkier-1997)

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-halkier1997-1"></a>`MIS-Halkier1997-1` | p. 865, (A18), last term | $\hat L_{meif}$ | $\hat L_{mejf}$ | A | The free label $j$ is lost; numerical comparison; [`CCG-EQ-030`](../formulation/cc/ccsd-multipliers.md#ccg-eq-030); [notes](../notes/cc/m11-cc-gradients-notes.md#print) | M11: D; R, L, S |

<a id="nakata2001"></a>
### Nakata et al. (2001)

[Bibliography](bibliography.md#nakata-2001)

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-nakata2001-1"></a>`MIS-Nakata2001-1` | p. 8283, (2.5) | $2/(N-1)$ | $(N-1)/2$ | A | (2.2) of the paper; the paper of 2008 prints it so; integer arithmetic on a state; [`RDM-EQ-007`](../formulation/rdm/rdm.md#rdm-eq-007); [notes](../notes/rdm/m8-rdm-notes.md#operator-comparisons) | M8: D; R, L, S |
| <a id="mis-nakata2001-2"></a>`MIS-Nakata2001-2` | p. 8283, (2.15), last term | $-2\Gamma$ | $+2\Gamma$ | A | (2.13) of the paper; the paper of 2008 has the plus sign; the same arithmetic; [`RDM-EQ-017`](../formulation/rdm/rdm.md#rdm-eq-017); [notes](../notes/rdm/m8-rdm-notes.md#operator-comparisons) | M8: D; R, L, S |

<a id="hald2003"></a>
### Hald et al. (2003)

[Bibliography](bibliography.md#hald-2003). The copy read is a version that says "publisher error corrected 30 April 2003" on p. 2985; its cover names a [publisher's note](bibliography.md#hald-2003) that is **not at hand**. What was corrected is not known to us, and the first print may differ. If the note names one of these places, its class changes to C.

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-hald2003-1"></a>`MIS-Hald2003-1` | p. 2992, table II, $d_{iajb}$, first form, second term | Two multipliers $\bar t$ in one product | An amplitude $\tilde t_{mi}^{ea}$ in the first factor | A | The second form in the same table; (66) is linear in the multipliers; [`CCG-EQ-028`](../formulation/cc/ccsd-multipliers.md#ccg-eq-028); [notes](../notes/cc/m11-cc-gradients-notes.md#print) | M11: D; R, L, S |
| <a id="mis-hald2003-2"></a>`MIS-Hald2003-2` | p. 2992, table II, $d_{iajb}$, second form, term with $t_{kj}^{ca}$ | $\bar t_{mk}^{ce}$ | $\bar t_{km}^{ce}$ | A | The two forms in the table differ; the numerical comparison decides for the first; [notes](../notes/cc/m11-cc-gradients-notes.md#print) | M11: D; R, L, S |
| <a id="mis-hald2003-3"></a>`MIS-Hald2003-3` | p. 2991, (53), last two sums | Sum over $h$ | Sum over $a$ | A | The summand has $a$ and no $h$; (52); [notes](../notes/cc/m11-cc-gradients-notes.md#triples-comparison) | M11: D; R, L, S |
| <a id="mis-hald2003-4"></a>`MIS-Hald2003-4` | p. 2992, (68); p. 2993, table IV, $d_{abci}$ | Minus sign | Plus sign | A | (57) of the paper has plus for the integral with three virtual labels and minus for the one with three occupied, as in (67); numerical comparison; [`CCG-EQ-056`](../formulation/cc/triples-gradient.md#ccg-eq-056); [notes](../notes/cc/m11-cc-gradients-notes.md#triples-comparison) | M11: D; R, L, S |
| <a id="mis-hald2003-5"></a>`MIS-Hald2003-5` | p. 2997, reference 4 | J. Chem. Phys. 87, 3539 (1987) | Page 5361 | A | First page of [the paper](bibliography.md#scheiner-1987) | M11: D; L, S |
| <a id="mis-hald2003-6"></a>`MIS-Hald2003-6` | p. 2997, reference 11 | Year 1993 | 1992 | A | First page of [the paper](bibliography.md#watts-1992) | M11: D; L, S |
| <a id="mis-hald2003-7"></a>`MIS-Hald2003-7` | p. 2998, reference 41 | J. Chem. Phys. 10, 5185 (1993) | Probably 108, 5185 (1998) | B | Volume and year of the print exclude each other; open is the right citation. The list of related articles on the cover of our copy of [Jørgensen and Helgaker](bibliography.md#jorgensen-helgaker-1988) has an article with a fitting title, this page and no authors; the article was not seen | M11: D; L, S |
| <a id="mis-hald2003-8"></a>`MIS-Hald2003-8` | p. 2992, (65); p. 2991, table I; p. 2993, table IV, terms with $t^{\ast}$ of $d_{iajk}$, $d_{abic}$ | Twice our derivative | Half, if (13) and sums without restriction are used | B | The reason is not known, another reading of the sum in (64) is possible; [`CCG-EQ-056`](../formulation/cc/triples-gradient.md#ccg-eq-056); [notes](../notes/cc/m11-cc-gradients-notes.md#triples-comparison) | M11: D; R, L, S |
| <a id="mis-hald2003-9"></a>`MIS-Hald2003-9` | p. 2992, (68), second and third line | The second sum, over the second and third line, runs over $d,l,e$ | Over $d,l,m$ | A | The summand has $m$ and no $e$; the first sum | L; S |
| <a id="mis-hald2003-10"></a>`MIS-Hald2003-10` | p. 2998, reference 42 | J. Chem. Phys. 1901, 719 (1984) | 81, 1901 (1984) | A | Volume and page are misplaced; [Koch et al. (1990)](bibliography.md#koch-1990), reference 32, cites the same authors, journal and year so. The article itself was not seen | L; S |

<a id="yanai2004"></a>
### Yanai et al. (2004)

[Bibliography](bibliography.md#yanai-2004)

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-yanai2004-1"></a>`MIS-Yanai2004-1` | p. 6685, text, H2, value of reference 26 | $-1.113\ldots$ | $-1.133\ldots$ | A | The sentence calls it close to $-1.133\,629\,593$, and all values for H2 in table II begin with $-1.133$ | M23: D; R |
| <a id="mis-yanai2004-2"></a>`MIS-Yanai2004-2` | p. 6685, table II, H2, "Numerical" | $-1.133\,626\,57$ | $-1.133\,629\,57$, if the later digits of the text are right | B | The text gives the digits $629\,5717$ for the same reference 26, which was not seen | M23: D; R |

<a id="zhao2004"></a>
### Zhao et al. (2004)

[Bibliography](bibliography.md#zhao-2004)

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-zhao2004-1"></a>`MIS-Zhao2004-1` | p. 2098, (15) | Equal to (14) | The transpose of (14), for complex matrices only | B | **No effect in the paper**, which takes its matrices as real (p. 2099). It matters only to a reader who extends (15) to complex ones; integer arithmetic on a state; [`RDM-EQ-019`](../formulation/rdm/rdm.md#rdm-eq-019); [notes](../notes/rdm/m8-rdm-notes.md#operator-comparisons) | M8: D; R, L, S |

<a id="van-lenthe2006"></a>
### Van Lenthe et al. (2006)

[Bibliography](bibliography.md#van-lenthe-2006)

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-vanlenthe2006-1"></a>`MIS-VanLenthe2006-1` | p. 931, reference 8 | "Jørgen, H.; Jensen, A." as two authors | One author, H. J. Aa. Jensen | B | The form of the name; the cited paper was not seen | M23: D; R |
| <a id="mis-vanlenthe2006-2"></a>`MIS-VanLenthe2006-2` | p. 927, right column, reference 24 | The original code ignores the exchange part of the open shell, which amounts to an average over spin functions | – | B | The paper of 1982 to which the statement belongs (Almlöf, Faegri and Korsell, p. 394, item 2) speaks of an average of states and not of ignored exchange. Which energy expression is meant is not clear; our average of a configuration scales Coulomb and exchange of the open shell together | M23: D; R |

<a id="nakata2008"></a>
### Nakata et al. (2008)

[Bibliography](bibliography.md#nakata-2008). The two entries on $T2^{\prime}$ hold together.

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-nakata2008-1"></a>`MIS-Nakata2008-1` | p. 164113-4, $T2$, first product of operators | $a_{i_1}^{\dagger}a_{i_2}^{\dagger}a_{i_3}a_{j_3}^{\dagger}a_{j_2}a_{j_1}$, which singles out the third label | $a_{j_2}^{\dagger}a_{j_3}^{\dagger}a_{j_1}a_{i_1}^{\dagger}a_{i_3}a_{i_2}$, the partner of the second product | A | With the print the operators do not give the expansion below them, for a real state either; with the change they do, for real and complex states (random states of three particles, 2027-01-01); [`RDM-EQ-020`](../formulation/rdm/rdm.md#rdm-eq-020); [notes](../notes/rdm/m8-rdm-notes.md#operator-comparisons) | M8: D; R, L, S |
| <a id="mis-nakata2008-2"></a>`MIS-Nakata2008-2` | p. 164113-4, $T2'$, operators $A$ and $B$ | $A$ adds an electron, $B$ removes one | The adjoint of $A$ in its place, labels renamed so that the creator comes first; $B$ as printed. Both then remove one electron, and $B^{\dagger}B$ gives $\gamma$ | A | With the print their mixed term is zero for a state with a fixed number, and the block $X$ would vanish; [`RDM-EQ-116`](../derivations/rdm/rdm.md#rdm-eq-116); [notes](../notes/rdm/m8-rdm-notes.md#operator-comparisons) | M8: R; L, S |
| <a id="mis-nakata2008-3"></a>`MIS-Nakata2008-3` | p. 164113-4, $T2'$, block $X$ | $\Gamma$ once | $2\Gamma$, up to a sign of the block, with the operators of the entry above | A | $\Gamma$ of the paper contains $\tfrac12$, $\gamma$ does not. This concerns the matrix of these operators; it is not said that the printed condition is false; integer arithmetic on a state; [`RDM-EQ-021`](../formulation/rdm/rdm.md#rdm-eq-021); [notes](../notes/rdm/m8-rdm-notes.md#operator-comparisons) | M8: D; R, L, S |
| <a id="mis-nakata2008-4"></a>`MIS-Nakata2008-4` | p. 164113-4, $T1$, second product of operators | The triples $i$ and $j$ in the same order as in the first product | Exchanged | B | No effect for real matrices, and the parameters of the paper are real; [`RDM-EQ-019`](../formulation/rdm/rdm.md#rdm-eq-019); [notes](../notes/rdm/m8-rdm-notes.md#operator-comparisons) | M8: D; R, L, S |
| <a id="mis-nakata2008-5"></a>`MIS-Nakata2008-5` | p. 164113-4, $T2$, expansion | Upper triple $i$, lower triple $j$; the block layout of $T2^{\prime}$ suggests $j$ as the row, which the text does not say | $j$ as the row, as in ours | B | A question of reading and **not** of the formula: with the change of entry 1 alone the operators give this expansion for complex states too. No effect for real matrices; [notes](../notes/rdm/m8-rdm-notes.md#operator-comparisons) | M8: R; L, S |
| <a id="mis-nakata2008-6"></a>`MIS-Nakata2008-6` | p. 164113-4, definition of the antisymmetrizer | $(k,i,j)$ | $f(k,i,j)$ | A | The other five terms | L; S |

<a id="pritchard2019"></a>
### Pritchard et al. (2019)

[Bibliography](bibliography.md#pritchard-2019)

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-pritchard2019-1"></a>`MIS-Pritchard2019-1` | p. 4820, reference 9 | Volume 43 | 243 | A | First page of [the paper](bibliography.md#hashimoto-1995) and its Crossref record | M2: D; L, S |

<a id="dewar1977a"></a>
### Dewar and Thiel (1977), the MNDO method

[Bibliography](bibliography.md#dewar-thiel-1977a).

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-dewar1977a-1"></a>`MIS-Dewar1977a-1` | p. 4905, table III, $U_{\mathrm{ss}}$ of O | $-99.643.09$, two points and five decimals | $-99.644309$, one digit 4 lost | A | The printed energy of the atom (table IV) with the one-center integrals of Bingham, Dewar and Lo (1975), table I. The same calculation returns the printed $U_{\mathrm{ss}}$ of B, C, N and F with every digit | M14: D, second look by two other agents; S |
| <a id="mis-dewar1977a-2"></a>`MIS-Dewar1977a-2` | p. 4901, (10) | Sum over pairs of charges without their signs | With the signs | A | Figure 1 and (15) of the same page have both signs; with the print a dipole would have a net charge; [`NDI-EQ-004`](../formulation/nddo/two-center-integrals.md#ndi-eq-004). The same in [`MIS-Dewar1977b-2`](#mis-dewar1977b-2) | M14: S; D |

<a id="dewar1977b"></a>
### Dewar and Thiel (1977), two-center integrals

[Bibliography](bibliography.md#dewar-thiel-1977b).

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-dewar1977b-1"></a>`MIS-Dewar1977b-1` | p. 92, (10) | Two of four factors under the root without a factorial sign | Four factorials | A | (12) of the paper; [notes](../notes/nddo/m14-pm6-notes.md#misprints) | M14: D; S |
| <a id="mis-dewar1977b-2"></a>`MIS-Dewar1977b-2` | p. 95, (17) | Sum over pairs of charges without their signs | With the signs | A | (25) of the paper; [notes](../notes/nddo/m14-pm6-notes.md#misprints) | M14: D; S |
| <a id="mis-dewar1977b-3"></a>`MIS-Dewar1977b-3` | p. 96, formula after (22), without a number | $(D_2^A)^2$ | $(D_2^A)^4$ | A | Dimension; [`NDI-EQ-008`](../formulation/nddo/two-center-integrals.md#ndi-eq-008); [notes](../notes/nddo/m14-pm6-notes.md#misprints) | M14: D; S |
| <a id="mis-dewar1977b-4"></a>`MIS-Dewar1977b-4` | p. 102, (57), last term | $(R-D_1^A+a_{11}^2]$ | $(R-D_1^A+D_1^B)^2+a_{11}^2]$ | A | (25) of the paper; [`NDI-EQ-103`](../derivations/nddo/two-center-integrals.md#ndi-eq-103); [notes](../notes/nddo/m14-pm6-notes.md#misprints) | M14: D; S |
| <a id="mis-dewar1977b-5"></a>`MIS-Dewar1977b-5` | p. 103, (65), last term | $-(-e^2/8)$ and $a_{zz}$ | $-e^2/8$ and $a_{22}$ | A | The charges must add up to zero; [`NDI-EQ-103`](../derivations/nddo/two-center-integrals.md#ndi-eq-103); [notes](../notes/nddo/m14-pm6-notes.md#misprints) | M14: D; S |

<a id="dewar1985"></a>
### Dewar et al. (1985)

[Bibliography](bibliography.md#dewar-1985).

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-dewar1985-1"></a>`MIS-Dewar1985-1` | p. 3903, $F(A)$ and $F(B)$ | $\exp[L(R-M)^2]$ with positive $L$ | Negative exponent | A | (4) of Stewart (1989); printed heats of five molecules are reproduced only so; [experiments](../notes/nddo/m14-pm6-notes.md#open-4); [notes](../notes/nddo/m14-pm6-notes.md#misprints) | M14: D; S |
| <a id="mis-dewar1985-2"></a>`MIS-Dewar1985-2` | p. 3903, (1) | Gaussian terms multiplied by the integral | By $1/R$ with $R$ in Å, as a number of eV | B | As for the entry above; [notes](../notes/nddo/m14-pm6-notes.md#misprints) | M14: D; S |
| <a id="mis-dewar1985-3"></a>`MIS-Dewar1985-3` | p. 3906, table VI, rows of C2H5O$^-$ and HCOO$^-$ | Errors $-1.7$ and $3.4$ | $1.7$ and $-3.4$ | A | The other rows are calculated minus observed; $-45.8$ against $-47.5$ and $-110.0$ against $-106.6$ in the same rows | M14: D, second look by another agent; S |
| <a id="mis-dewar1985-4"></a>`MIS-Dewar1985-4` | p. 3906, table VI, label NCCH2 | No charge | NCCH2$^-$ | A | The table is for anions, and every other label has the sign | M14: D; S |
| <a id="mis-dewar1985-5"></a>`MIS-Dewar1985-5` | p. 3908, table XII, row labelled HC≡CCH3 | Angles H8C3H9 and C2C3H8H9 under this label | The end of the row above, propene | A | The labels need nine atoms, propyne has seven; propyne has the next row, CH3C≡CH | M14: D, second look by another agent; S |
| <a id="mis-dewar1985-6"></a>`MIS-Dewar1985-6` | p. 3905, text on the parameters | One-center integrals as assigned by Oleari (1966) | As printed by Bingham, Dewar and Lo (1975) | B | The paper of 1966 has no exchange integrals and other values; the printed heats need those of 1975; [comparison](../derivations/nddo/mndo-am1-pm3.md#bingham) | M14: D; S |
| <a id="mis-dewar1985-7"></a>`MIS-Dewar1985-7` | p. 3905, table V, AM1 values of OH, CH3O, HCO, NO, NO2 and C2H5 | 1.07, −3.54, −0.72, 1.38, −14.68, 15.48 | Our values 0.92, −3.69, −0.95, 1.19, −14.96, 18.15 | B | Part II of Stewart (1989) has our values after rounding; the other radicals of the table agree with ours within 0.01. 15.48 is near our UHF value, 15.50, which does not prove how it was made; [notes](../notes/nddo/m14-pm6-notes.md#open-12) | M14: D; S |
| <a id="mis-dewar1985-8"></a>`MIS-Dewar1985-8` | p. 3904, table II, error of MNDO for ethylene | 3.1 | Our value 2.9 | B | Part II of Stewart (1989), p. 224, has 2.9; [notes](../notes/nddo/m14-pm6-notes.md#chno-experiments) | M14: D; S |
| <a id="mis-dewar1985-9"></a>`MIS-Dewar1985-9` | p. 3904, table II, error of MNDO for formamide | 5.1 | Our value 4.3 | B | Part II of Stewart (1989), p. 227, has 4.3 with the same experimental value; another structure is not excluded; [notes](../notes/nddo/m14-pm6-notes.md#chno-experiments) | M14: D |
| <a id="mis-dewar1985-10"></a>`MIS-Dewar1985-10` | p. 3904, table II, AM1 error of cyclobutane | $-7.8$ | $-6.6$, or another heat | B | The same row has 0.2 calculated and 6.8 observed | M14: another agent than D |
| <a id="mis-dewar1985-11"></a>`MIS-Dewar1985-11` | p. 3904, table II, AM1 error of propionic acid | $-0.4$ | $0.4$ | B | The same row has $-108.0$ calculated and $-108.4$ observed | M14: another agent than D |
| <a id="mis-dewar1985-12"></a>`MIS-Dewar1985-12` | p. 3904, table II, name "norborane" | norborane | norbornane | B | The next row is norbornadiene; table XII on p. 3908 has norbornane | M14: another agent than D |
| <a id="mis-dewar1985-13"></a>`MIS-Dewar1985-13` | p. 3904, table II, acetic anhydride | AM1 heat $-142.8$ with error $-6.7$; MNDO error 3.7, hence $-132.4$ | $-131.7$; $-132.6$ | B | The [second part of PM3](bibliography.md#stewart-1989-ii), p. 226, gives $-131.7$ and $-132.6$ as experiment plus error, and our reference program $-131.67$ and $-132.60$. Another structure is not excluded | M14: another agent than D |

<a id="stewart1989"></a>
### Stewart (1989)

[Bibliography](bibliography.md#stewart-1989).

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-stewart1989-1"></a>`MIS-Stewart1989-1` | p. 211, (6), (7) | Exchange terms without a factor | Factor $\tfrac12$ with the full density | A | (4), (6) of Dewar and Thiel (1977a); [`NDO-EQ-006`](../formulation/nddo/nddo.md#ndo-eq-006); [notes](../notes/nddo/m14-pm6-notes.md#misprints) | M14: D; S |
| <a id="mis-stewart1989-2"></a>`MIS-Stewart1989-2` | p. 211, (9) | $1/R$ under the root | $R^2$ | A | Dimension; with the print the integral does not vanish for large $R$; [`NDI-EQ-004`](../formulation/nddo/two-center-integrals.md#ndi-eq-004); [notes](../notes/nddo/m14-pm6-notes.md#misprints) | M14: D; S |
| <a id="mis-stewart1989-3"></a>`MIS-Stewart1989-3` | p. 214, (15) | $\langle\psi\vert H+F\vert\psi\rangle$ | $\langle\psi\vert F\vert\psi\rangle$ | A | [`NDO-EQ-002`](../formulation/nddo/nddo.md#ndo-eq-002); [notes](../notes/nddo/m14-pm6-notes.md#misprints) | M14: D; S |
| <a id="mis-stewart1989-4"></a>`MIS-Stewart1989-4` | p. 214, (17) and the text below it | $\delta(\lambda,s_k)$ in the formula, $\phi(\lambda,s_k)$ where it is explained | The same symbol | A | The text explains the factor of (17); [notes](../notes/nddo/m14-pm6-notes.md#misprints) | M14: D; S |
| <a id="mis-stewart1989-5"></a>`MIS-Stewart1989-5` | p. 218, range of the widths $b$ | Å | Å$^{-2}$ | A | (4) of the paper: $b(R-c)^2$ is an exponent; [notes](../notes/nddo/m14-pm6-notes.md#misprints) | M14: D; S |

<a id="stewart1989ii"></a>
### Stewart (1989), part II

[Bibliography](bibliography.md#stewart-1989-ii).

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-stewart1989b-1"></a>`MIS-Stewart1989b-1` | p. 228, table I, formula of the row with 33.3 and 38.2 | HS$^-$, named hydrogen sulfide | HS, neutral | B | The row above is the ion HS$^-$ with $-17.1$ and $-15.9$ | M14: D, second look by two other agents; S |
| <a id="mis-stewart1989b-2"></a>`MIS-Stewart1989b-2` | p. 229, table I, CH3F with 233.3 | Trifluoromethane (+) | Fluoromethane (+) | A | The formula; CHF3 has its own rows | M14: D, second look by another agent; S |
| <a id="mis-stewart1989b-3"></a>`MIS-Stewart1989b-3` | p. 232, table I, second row AlFCl, 66.0 and 74.9 | No charge | Perhaps the cation | B | The row before has the neutral molecule with $-117.0$ | M14: D, second look by two other agents; S |
| <a id="mis-stewart1989b-4"></a>`MIS-Stewart1989b-4` | p. 226, table I, row HCCOH | PM3 heat 23.2; errors $-12.8$, $-16.7$ (MNDO) and $-11.5$ (AM1) with the observed 36.0 | None. **A difference, not a proved error** | B | Our reference program gives 14.0, 12.5 and 18.9, against 23.2, 19.3 and 24.5; heat and error of the print agree with each other. Other isomers that were tried do not fit ([results](../verification/nddo.md#holdouts-b1), [U-28](../../UNDECIDABLES.md)) | M14: D, second look by another agent |

<a id="thiel1992"></a>
### Thiel and Voityuk (1992)

[Bibliography](bibliography.md#thiel-voityuk-1992).

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-thiel1992-1"></a>`MIS-Thiel1992-1` | p. 393, (9) | Exponent $1/2$ of the bracket | $-1/2$ | A | (12) of Dewar and Thiel (1977b); [`NDI-EQ-105`](../derivations/nddo/two-center-integrals.md#ndi-eq-105); [notes](../notes/nddo/m14-pm6-notes.md#misprints) | M14: D; S |
| <a id="mis-thiel1992-2"></a>`MIS-Thiel1992-2` | p. 397, (22) to (26) | Exponents $1/2$ of the brackets | $-1/2$ | A | Dimension; (18) of the paper; [notes](../notes/nddo/m14-pm6-notes.md#misprints) | M14: D; S |
| <a id="mis-thiel1992-3"></a>`MIS-Thiel1992-3` | p. 397, (24) to (26) | $D^2/2$ and $D^2$ in the brackets | $D^2$ and $2D^2$ | A | [`NDI-EQ-007`](../formulation/nddo/two-center-integrals.md#ndi-eq-007); for carbon, with the exponents of the entry above changed in both, 0.620 eV, with these separations as printed 0.267, given is 0.62; [notes](../notes/nddo/m14-pm6-notes.md#misprints) | M14: D; S |
| <a id="mis-thiel1992-4"></a>`MIS-Thiel1992-4` | p. 397, (24) | $8h_{\mathrm{pp}}=4F^2/25$ | $24F^2/25$ | A | $h_{\mathrm{pp}}=3F^2/25$ for real p functions; [notes](../notes/nddo/m14-pm6-notes.md#misprints) | M14: D; S |
| <a id="mis-thiel1992-5"></a>`MIS-Thiel1992-5` | p. 396, (18) | Sum over pairs of charges without their signs | With the signs | A | P. 393 speaks of repulsions and attractions between the charges; the factors $c$ of table 2 are the same for all charges of a set; [`NDI-EQ-004`](../formulation/nddo/two-center-integrals.md#ndi-eq-004) | M14: S; D |

<a id="stewart2007"></a>
### Stewart (2007)

[Bibliography](bibliography.md#stewart-2007).

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-stewart2007-1"></a>`MIS-Stewart2007-1` | p. 1178, sentence before (7) | Size grows with the "third power" of the atomic number | Power 1/3 | A | (7) of the paper; [notes](../notes/nddo/m14-pm6-notes.md#misprints) | M14: D; S |
| <a id="mis-stewart2007-2"></a>`MIS-Stewart2007-2` | p. 1178, (8) | Factor $R$ at both exponentials | At the one of N or O only | A | (22) of Dewar and Thiel (1977a), which it describes; [notes](../notes/nddo/m14-pm6-notes.md#misprints) | M14: D; S |
| <a id="mis-stewart2007-3"></a>`MIS-Stewart2007-3` | pp. 1182–1189, table 3 | Unit bohr$^{-1}$ of $\rho(\mathrm{core})$ | bohr | B | (33) of Thiel and Voityuk (1992); [notes](../notes/nddo/m14-pm6-notes.md#misprints) | M14: D; S |
| <a id="mis-stewart2007-4"></a>`MIS-Stewart2007-4` | pp. 1177–1178, (5), (6), (9), (10) | $x_{AB}$ without a factor | $2x_{AB}$ | B | Of six heats of the supplement five have 2 in their range for 0.1 kcal/mol and CO2 stops at 1.9999; more than 100 agree with 2 within 0.15; with the print the six are missed by 50 to 500 kcal/mol; [notes](../notes/nddo/m14-pm6-notes.md#factor-two) | M14: D; S |
| <a id="mis-stewart2007-5"></a>`MIS-Stewart2007-5` | p. 1178, heading and text before (9) | O–H and N–H | Also C–H | B | Heats of hydrocarbons in the supplement; [notes](../notes/nddo/m14-pm6-notes.md#open-2) | M14: D; S |
| <a id="mis-stewart2007-6"></a>`MIS-Stewart2007-6` | Supplement, table S1, PM6 errors of molecules with C≡C, and C3, C3O2 | For C2H2 2.4 | Our value −9.4, and 11.7 to 11.9 lower for each C≡C | B | The equations of the paper with the two changes above; no term for it is stated; [notes](../notes/nddo/m14-pm6-notes.md#alkynes) | M14: D, as converted text; S |
| <a id="mis-stewart2007-7"></a>`MIS-Stewart2007-7` | Supplement, tables S1 and S2, Na2 in PM6 | 34.0 with the error 0.7, and 3.08 Å with the error −0.03 | Two structures: their sum 34.7 belongs to 1.22 Å, 3.05 Å to 62.8 | B | Our energies; [notes](../notes/nddo/m14-pm6-notes.md#leftover) | M14: D, as converted text; S |
| <a id="mis-stewart2007-8"></a>`MIS-Stewart2007-8` | p. 1191, table 4, $\alpha$ of O–H and N–H | Unit Å$^{-1}$ for all pairs | Å$^{-2}$ for the pairs with (9) | B | $\alpha R^2$ is an exponent in (9). One unit for a whole column may be meant as a label of numbers for $R$ in Å | M14: S; D |

<a id="stewart2013"></a>
### Stewart (2013)

[Bibliography](bibliography.md#stewart-2013)

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-stewart2013-1"></a>`MIS-Stewart2013-1` | p. 11, (10) | $x_{AB}$ without a factor | Perhaps $2x_{AB}$ | B | The expression of [`MIS-Stewart2007-4`](#mis-stewart2007-4) again. Not tested with PM7 | M14: D; S |

<a id="bingham1975"></a>
### Bingham, Dewar and Lo (1975)

[Bibliography](bibliography.md#bingham-1975).

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-bingham1975-1"></a>`MIS-Bingham1975-1` | p. 1290, table I, $g_{\mathrm{pp}'}$ of O | 12.98 | Comparison value 12.34 | B | $g^{\ast}+\tfrac12K^{\ast}$ of Oleari et al. (1966), which gives the table for eight other elements. 12.98 agrees with $g_{\mathrm{pp}}-2h_{\mathrm{pp}}$ and is the value that MNDO uses; [comparison](../derivations/nddo/mndo-am1-pm3.md#bingham) | M14: D; S |

<a id="frisch2009"></a>
### Frisch, Scalmani, Vreven, and Zheng (2009)

[Bibliography](bibliography.md#frisch-2009).

| ID | Place | In the print | Proposed reading | Class | Evidence | Readers |
| --- | --- | --- | --- | :---: | --- | --- |
| <a id="mis-frisch2009-1"></a>`MIS-Frisch2009-1` | p. 883, (12), second formula | $F^{(y)}=h^y+G^x(P)$ | $G^y(P)$ | A | (14) of the paper has $h^x+G^x(P)=F^{(x)}$; the left side of (12) has only the label $y$ | M14: D; S |
| <a id="mis-frisch2009-2"></a>`MIS-Frisch2009-2` | p. 887, reference 4 | Three authors: Dewar, Zoebisch, Healy | Stewart as the fourth | A | First page of [the paper](bibliography.md#dewar-1985) and its Crossref record | M14: D; S |
| <a id="mis-frisch2009-3"></a>`MIS-Frisch2009-3` | p. 887, reference 18 | Page 129 | S129 | A | First page of [the paper](bibliography.md#pople-santry-segal-1965) and its Crossref record | M14: D; S |
