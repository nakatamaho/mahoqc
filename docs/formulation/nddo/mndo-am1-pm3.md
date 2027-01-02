# MNDO, AM1 and PM3

M14, part A, proposed on 2027-01-01 by an AI agent, reviewed and judged by AI agents and accepted by the owner on that day. What these three methods add to the [equations common to all four](nddo.md), to the [two-center integrals](two-center-integrals.md) and to the [overlap integrals](slater-overlap.md): repulsion between cores, and which numbers define a method. Sources: [Dewar and Thiel (1977a)](../../references/bibliography.md#dewar-thiel-1977a), [Dewar et al. (1985)](../../references/bibliography.md#dewar-1985), [Stewart (1989)](../../references/bibliography.md#stewart-1989). See the [derivation](../../derivations/nddo/mndo-am1-pm3.md) and the [notes](../../notes/nddo/m14-pm6-notes.md#three-methods). The fourth method is in [`pm6.md`](pm6.md).

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`MND-EQ-001`](#mnd-eq-001) | Energy of a pair of cores | [`MND-EQ-001`](#mnd-eq-001) |
| [`MND-EQ-002`](#mnd-eq-002) | Factor for N–H and O–H | [`MND-EQ-002`](#mnd-eq-002) |
| [`MND-EQ-003`](#mnd-eq-003) | Lower limit in the quadrupole condition, PM3 and PM6 (inferred) | [`MND-EQ-003`](#mnd-eq-003) |

<a id="shared"></a>
## Shared and different

| | MNDO | AM1 | PM3 | PM6 |
| --- | --- | --- | --- | --- |
| Fock matrices, energies, free atoms | [`NDO-EQ-001`](nddo.md#ndo-eq-001) to [`NDO-EQ-013`](nddo.md#ndo-eq-013) | the same | the same | the same |
| Two-center integrals, overlap | [`NDI-EQ-001`](two-center-integrals.md#ndi-eq-001) to [`NDI-EQ-011`](two-center-integrals.md#ndi-eq-011), [`STO-EQ-001`](slater-overlap.md#sto-eq-001) to [`STO-EQ-009`](slater-overlap.md#sto-eq-009) | the same | the same | the same |
| Constants and units | [`PM6-EQ-001`](pm6.md#pm6-eq-001), [`PM6-EQ-002`](pm6.md#pm6-eq-002) | the same | the same | the same |
| Exponents | $\zeta_{\mathrm s}=\zeta_{\mathrm p}$ | Different | Different | Different, for some elements also $n$ |
| One-center two-electron integrals | [Fixed](#one-center), from atomic spectra | Those of MNDO | Five fitted numbers | Five fitted numbers |
| Limit [`MND-EQ-003`](#mnd-eq-003) | Without effect | Without effect | Changes Cl | Changes 16 elements |
| Short-range factor | $\alpha$ of each element, [`MND-EQ-001`](#mnd-eq-001) | the same form | the same form | $\alpha$ and $x$ of each pair, [`PM6-EQ-005`](pm6.md#pm6-eq-005) to [`PM6-EQ-007`](pm6.md#pm6-eq-007) |
| Gaussian terms of an element | None | H 3, C 4, N 3, O 2 | 2 | At most 1 |
| Free numbers of a Gaussian | – | $a$, $c$; the widths $b$ were chosen | $a$, $b$, $c$, with $b$ held between about 2 and 6 Å$^{-2}$ | $a$, $b$, $c$ |
| Inner shells, nitrogen term | – | – | – | [`PM6-EQ-008`](pm6.md#pm6-eq-008), [`PM6-EQ-009`](pm6.md#pm6-eq-009) |

The numbers of parameters that were fitted do not matter for a calculation. They say what a parameter set has to contain and which printed numbers are inputs.

AM1 uses for N and O the one-electron energies $U_{\mathrm s}$ of the atomic data and for O $\beta_{\mathrm s}=\beta_{\mathrm p}$; MNDO has $\beta_{\mathrm s}=\beta_{\mathrm p}$ for B, N and O. These are properties of the numbers, not of the equations.

## Repulsion between cores

With $G_{AB}$ of [`PM6-EQ-004`](pm6.md#pm6-eq-004), $\hat R=R/\text{Å}$ and $\alpha$ in Å$^{-1}$, that is $\hat\alpha=\alpha\,\text{Å}$:

<a id="mnd-eq-001"></a>
**Equation `MND-EQ-001`**

$$
E_{AB}^{\mathrm{core}}=\mathcal Z_A\mathcal Z_BG_{AB}\bigl[1+w_{AB}e^{-\hat\alpha_A\hat R}+w_{BA}e^{-\hat\alpha_B\hat R}\bigr]+\frac{\mathcal Z_A\mathcal Z_B}{\hat R}\sum_{X\in\{A,B\}}\sum_{k=1}^{K_X}a_{Xk}e^{-b_{Xk}(\hat R-c_{Xk})^2}\ \mathrm{eV} .
$$

<a id="mnd-eq-002"></a>
**Equation `MND-EQ-002`**

$$
w_{XY}=\hat R\ \text{ if }X\in\{\mathrm N,\mathrm O\}\text{ and }Y=\mathrm H,\qquad w_{XY}=1\ \text{ otherwise} .
$$

- **MNDO:** $K_X=0$; only the first term.
- **AM1:** $K_X$ of the table above, $a,b,c$ printed as $K,L,M$. The paper prints the Gaussian terms inside the bracket, multiplied by $G_{AB}$, and with a positive exponent. Both are excluded by its own results ([evidence](../../notes/nddo/m14-pm6-notes.md#open-4)).
- **PM3:** $K_X=2$ for every element, as printed but for the unit: $1/\hat R$ is a number of electron volts. The paper prints 27.21 eV in its (9) and no length; the bohr of MNDO is an assumption.
- The factor $w$ stands at the exponential of N or O only, not at that of H. It is stated for MNDO, and for the expression that includes the Gaussian terms by reference to MNDO in the PM3 paper. Printed results [confirm it](../../notes/nddo/m14-pm6-notes.md#nh-oh) for all three methods.

In the limits $K_X=0$ or $K_X\le1$ the Gaussian part is that of MNDO or of [`PM6-EQ-003`](pm6.md#pm6-eq-003).

<a id="limit"></a>
## Lower limit in the quadrupole condition

**Accepted by the owner for PM3 on 2027-01-01 on the condition of an [independent repetition](../../notes/nddo/m14-pm6-notes.md#repetition), which was made on that day ([U-01](../../../UNDECIDABLES.md)); accepted for PM6 on the same day (U-08).** In the condition [`NDI-EQ-007`](two-center-integrals.md#ndi-eq-007) for $\rho_2$, and only there, PM3 and PM6 use

<a id="mnd-eq-003"></a>
**Equation `MND-EQ-003`**

$$
h_{\mathrm{pp}}\ \to\ \max(h_{\mathrm{pp}},0.1\ \mathrm{eV}) .
$$

No paper read states it. Printed heats of [chlorine compounds in PM3](../../notes/nddo/m14-pm6-notes.md#chlorine) and of [PM6](../../notes/nddo/m14-pm6-notes.md#open-1) single out this simple value among the alternatives tried. They do not prove an exact constant, and some last digits are not met. The form of a maximum is a choice: the data have $h_{\mathrm{pp}}=0.009$ eV and negative values, and nothing in between. In PM3 it changes chlorine only ($h_{\mathrm{pp}}=0.009$ eV), in PM6 the 16 elements with $g_{\mathrm{pp}}<g_{\mathrm p2}$. No other element of this part has $h_{\mathrm{pp}}$ below 0.1 eV; barium in PM6 has 0.1012. The one-center integral in the Fock matrix keeps its value [`NDO-EQ-008`](nddo.md#ndo-eq-008), with its sign.

<a id="elements"></a>
## Elements

A method is defined for the elements whose parameters are printed in its paper:

| Method | Printed | Complete |
| --- | --- | --- |
| MNDO | H, B, C, N, O, F | All, with the [integrals](#one-center) of 1975. Printed heats test H, C, N, O, F; none at hand tests B |
| AM1 | H, C, N, O | All, with the same integrals |
| PM3 | H, C, N, O, F, Al, Si, P, S, Cl, Br, I | All; Cl with [`MND-EQ-003`](#mnd-eq-003) |

All of them have s and p functions only, with the principal quantum number of the valence shell: 1 for H, 2 for B to F, 3 for Al to Cl, 4 for Br, 5 for I. $\mathcal Z_A$ is the number of valence electrons. The papers do not list the quantum numbers of Al to I; the printed results of PM3 confirm them. Which energies are possible for which element is in [one table](../../notes/nddo/m14-pm6-notes.md#result).

<a id="one-center"></a>
## One-center integrals of MNDO and AM1

Printed by [Bingham, Dewar and Lo (1975)](../../references/bibliography.md#bingham-1975), table I, in eV. Their names: $g_{\mathrm{pp}'}$ is $g_{\mathrm p2}$ and $h_{\mathrm{pp}'}$ is $h_{\mathrm{pp}}$. That these are the numbers of MNDO follows from MNDO itself: they agree with everything that its printed additive terms and energies of atoms [determine](../../derivations/nddo/mndo-am1-pm3.md#bingham), for five elements, with every digit.

- $U_{\mathrm s}$ and $U_{\mathrm p}$ of that table belong to MINDO/3 and are not used.
- **Oxygen.** $U_{\mathrm s}=-99.644309$ eV in MNDO, from [`MND-EQ-106`](../../derivations/nddo/mndo-am1-pm3.md#mnd-eq-106). The MNDO paper has a digit missing.
- **Nitrogen.** 1975 and 1977 have $h_{\mathrm{pp}}=0.70$ eV, which is $\tfrac12(g_{\mathrm{pp}}-g_{\mathrm p2})=0.695$ rounded. [`NDO-EQ-008`](nddo.md#ndo-eq-008) requires 0.695, and so MahoQC takes it everywhere, in $E_{\mathrm{at}}$ and $\rho_2$ too. [Stewart (1989 II)](../../references/bibliography.md#stewart-1989-ii), p. 223, says that this condition and [`NDI-EQ-009`](two-center-integrals.md#ndi-eq-009) were not imposed at first and have been since 1983. The heats printed in 1985 and 1989 [agree with 0.695](../../notes/nddo/m14-pm6-notes.md#chno-experiments) and not with 0.70. So the energy of the N atom and its $\rho_2$ differ from the table of 1977, by 0.015 eV and 0.0007 Å. The comparison with that table is a historical check with 0.70 and no test of these values ([M7](../../verification/nddo.md#older-methods)).
- The values of [Oleari et al. (1966)](../../references/bibliography.md#oleari-1966), which the AM1 paper names, are other quantities and are not used ([difference](../../derivations/nddo/mndo-am1-pm3.md#bingham)).

## Heat of formation

[`NDO-EQ-012`](nddo.md#ndo-eq-012). The parameter files take the atomic values for H, B, C, N, O and F from the MNDO paper, with its printed digits. PM3 uses F 18.86 kcal/mol from there; [part II of PM3](../../references/bibliography.md#stewart-1989-ii), p. 238, prints 18.9, the same value to one decimal. PM3 uses P 75.57, S 66.40, Cl 28.99, Br 26.74 and I 25.52 kcal/mol, with two decimals from Table S5 of the supplement to [Stewart (2007)](../../references/bibliography.md#stewart-2007); part II of PM3, p. 238, prints Cl 29.0, Br 26.7 and I 25.5. Al 79.5 and Si 108.4 have one decimal from Table S1 of that supplement. The owner first accepted one decimal on 2027-01-01; after a missed holdout the two-decimal values were found and the owner decided to use them the same day ([U-05](../../../UNDECIDABLES.md)). That the 1989 calculations used these digits is not shown. The standard state of phosphorus in PM3 is the white form (part II, p. 223) ([state](../../notes/nddo/m14-pm6-notes.md#atomic-heats)).
