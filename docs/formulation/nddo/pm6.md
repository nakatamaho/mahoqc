# PM6 for elements without d orbitals

M14, part A, proposed on 2027-01-01 by an AI agent, reviewed and judged by AI agents and accepted by the owner on that day. What PM6 ([Stewart 2007](../../references/bibliography.md#stewart-2007)) adds to the [equations common to the methods](nddo.md), to the [two-center integrals](two-center-integrals.md) and to the [overlap integrals](slater-overlap.md), which it shares with [MNDO, AM1 and PM3](mndo-am1-pm3.md): units, repulsion between cores, heat of formation. The paper leaves several places open. For most of them its own printed results single out one reading among those tried, as the [notes](../../notes/nddo/m14-pm6-notes.md#open) show; what is inferred and not printed is marked here and listed in [`UNDECIDABLES.md`](../../../UNDECIDABLES.md).

**Elements.** Table 1 of the paper gives no d function to H, He, Li, Be, B, C, N, O, F, Ne, Na, Mg, Ar, K, Ca, Zn, Ga, Ge, Kr, Rb, Sr, Cd, In, Sn, Xe, Cs, Ba, Hg, Tl, Pb and Bi: 31 elements. A molecule with another element is outside this part. The 16 elements with $g_{\mathrm{pp}}<g_{\mathrm p2}$ (He, Be, F, Ne, Na, Mg, Ar, K, Ca, Ga, Kr, Sr, In, Xe, Hg, Tl) need the limit [`MND-EQ-003`](mndo-am1-pm3.md#mnd-eq-003).

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`PM6-EQ-001`](#pm6-eq-001) | Constants of the method | [`PM6-EQ-001`](#pm6-eq-001) |
| [`PM6-EQ-002`](#pm6-eq-002) | Units of the results | [`PM6-EQ-002`](#pm6-eq-002) |
| [`PM6-EQ-003`](#pm6-eq-003) | Energy of a pair of cores | [`PM6-EQ-003`](#pm6-eq-003) |
| [`PM6-EQ-004`](#pm6-eq-004) | Integral between the cores | [`PM6-EQ-004`](#pm6-eq-004) |
| [`PM6-EQ-005`](#pm6-eq-005) | Short-range factor, general | [`PM6-EQ-005`](#pm6-eq-005) |
| [`PM6-EQ-006`](#pm6-eq-006) | Short-range factor of O–H, N–H and C–H | [`PM6-EQ-006`](#pm6-eq-006) |
| [`PM6-EQ-007`](#pm6-eq-007) | Short-range factor of C–C | [`PM6-EQ-007`](#pm6-eq-007) |
| [`PM6-EQ-008`](#pm6-eq-008) | Inner shells | [`PM6-EQ-008`](#pm6-eq-008) |
| [`PM6-EQ-009`](#pm6-eq-009) | Term of nitrogen | [`PM6-EQ-009`](#pm6-eq-009) |

<a id="units"></a>
## Units

The parameters are printed in electron volts, in angstrom and in inverse bohr. $\hat R=R/\text{Å}$ is the number of angstroms of a distance. Lengths and energies in the integrals are in the method's own bohr and hartree:

<a id="pm6-eq-001"></a>
**Equation `PM6-EQ-001`**

$$
a_{\mathrm M}=0.529167\ \text{Å},\qquad E_{\mathrm M}=27.21\ \mathrm{eV} .
$$

So $R/a_{\mathrm M}$ and $g/E_{\mathrm M}$ enter [`NDI-EQ-004`](two-center-integrals.md#ndi-eq-004) to [`NDI-EQ-008`](two-center-integrals.md#ndi-eq-008), and $\zeta R$ is $\zeta a_{\mathrm M}\cdot R/a_{\mathrm M}$. The numbers are those of the MNDO papers, where they can be [recovered from printed values](../../notes/nddo/m14-pm6-notes.md#open-3); that PM6 uses the same is an assumption ([open point 3](../../notes/nddo/m14-pm6-notes.md#open-3)).

Results, orbital energies included, are numbers of electron volts. They become hartree and kilocalories per mole with the general constants set:

<a id="pm6-eq-002"></a>
**Equation `PM6-EQ-002`**

$$
E[\mathrm{hartree}]=\frac{E[\mathrm{eV}]}{E_{\mathrm h}/\mathrm{eV}},\qquad \Delta H_{\mathrm f}[\mathrm{kcal/mol}]=E[\mathrm{eV}]\frac{N_{\mathrm A}e}{4184\ \mathrm{C/mol}} .
$$

Here $E_{\mathrm h}/\mathrm{eV}$ is the CODATA 2022 value and not $E_{\mathrm M}$, and the second factor is $23.0605\ldots$, with exact $N_{\mathrm A}$ and $e$.

## Repulsion between cores

<a id="pm6-eq-003"></a>
**Equation `PM6-EQ-003`**

$$
E_{AB}^{\mathrm{core}}=\mathcal Z_A\mathcal Z_BG_{AB}(1+\chi_{AB})+\frac{\mathcal Z_A\mathcal Z_B}{\hat R}\sum_{X\in\{A,B\}}a_Xe^{-b_X(\hat R-c_X)^2}\ \mathrm{eV}+f_{AB} .
$$

<a id="pm6-eq-004"></a>
**Equation `PM6-EQ-004`**

$$
G_{AB}=(\mathrm s_A\mathrm s_A|\mathrm s_B\mathrm s_B)=E_{\mathrm M}\Bigl[\Bigl(\frac R{a_{\mathrm M}}\Bigr)^2+\Bigl(\frac{\rho_0^A+\rho_0^B}{a_{\mathrm M}}\Bigr)^2\Bigr]^{-1/2} .
$$

It is an energy. In the consistent units of [`NDI-EQ-004`](two-center-integrals.md#ndi-eq-004) both constants are 1.

$a_X$, $b_X$, $c_X$ are the numbers of table 3, one Gaussian for an element at most; no entry means no term. The prefactor of the second term is the number $\mathcal Z_A\mathcal Z_B/\hat R$ in electron volts, without the constant $e^2/4\pi\epsilon_0$ ([open point 4](../../notes/nddo/m14-pm6-notes.md#open-4), settled by the printed results of AM1).

For a pair in general, with the numbers $\alpha_{AB}$, $x_{AB}$ of table 4,

<a id="pm6-eq-005"></a>
**Equation `PM6-EQ-005`**

$$
\chi_{AB}=2x_{AB}\exp\bigl[-\alpha_{AB}(\hat R+0.0003\hat R^6)\bigr] .
$$

For O–H, N–H and C–H

<a id="pm6-eq-006"></a>
**Equation `PM6-EQ-006`**

$$
\chi_{AB}=2x_{AB}\exp(-\alpha_{AB}\hat R^2) .
$$

For C–C

<a id="pm6-eq-007"></a>
**Equation `PM6-EQ-007`**

$$
\chi_{\mathrm{CC}}=2x_{\mathrm{CC}}\exp\bigl[-\alpha_{\mathrm{CC}}(\hat R+0.0003\hat R^6)\bigr]+9.28\exp(-5.98\hat R) .
$$

**The factor 2 is not in the print** of (5), (6), (9) and (10). Without it the printed heats are missed by 50 to 500 kcal/mol. With it those of H2, N2, CO, H2O and NH3 are met with two decimals, and O2 and CO2 are not met in the last digit ([point 17](../../notes/nddo/m14-pm6-notes.md#factor-two), [repetition](../../notes/nddo/m14-pm6-notes.md#repetition)). The term $9.28\exp(-5.98\hat R)$ has no such factor. **C–H** is not named in the text beside O–H and N–H; printed heats [exclude](../../notes/nddo/m14-pm6-notes.md#open-2) the general form.

A pair without numbers in table 4 has no energy ([open point 5](../../notes/nddo/m14-pm6-notes.md#open-5)).

The term for the inner shells is

<a id="pm6-eq-008"></a>
**Equation `PM6-EQ-008`**

$$
f_{AB}=10^{-8}\Bigl(\frac{Z_A^{1/3}+Z_B^{1/3}}{\hat R}\Bigr)^{12}\ \mathrm{eV},
$$

with the **atomic numbers** $Z_A,Z_B$, as the sentence before the printed formula says. The units are not printed; heats of 11 molecules [single out](../../notes/nddo/m14-pm6-notes.md#open-6) Å and eV among those tried.

## Energies

$E_{\mathrm{tot}}$ is [`NDO-EQ-011`](nddo.md#ndo-eq-011) with [`PM6-EQ-003`](#pm6-eq-003), and $\Delta H_{\mathrm f}$ is [`NDO-EQ-012`](nddo.md#ndo-eq-012). The paper adds to the heat of formation, but not to an orbital or a Fock matrix, a term for nitrogen atoms:

<a id="pm6-eq-009"></a>
**Equation `PM6-EQ-009`**

$$
\Delta H_{\mathrm f}'=\Delta H_{\mathrm f}-\tfrac12\sum_{A}e^{-10\varphi_A}\ \mathrm{kcal/mol},\qquad \varphi_A=2\pi-(\theta_{12}+\theta_{13}+\theta_{23}) ,
$$

with the three angles between the bonds of $A$, in radians. The sum runs over the nitrogen atoms with **three neighbours of which at most one is hydrogen**. This is inferred, and accepted by the owner on 2027-01-01, from [printed heats](../../notes/nddo/m14-pm6-notes.md#open-7) of planar atoms with C, N, O and H as neighbours: amides with NH$_2$ do not have the term; rings with N–H, nitro compounds and nitrates do. Three things are choices that are proposed and not accepted yet: the same rule for other neighbours and for atoms that are not planar; what counts as a neighbour, which is not printed; and that the term, which the paper adds to the heat, is no part of $E_{\mathrm{tot}}$.

<a id="alkynes"></a>
**Short bonds between carbon atoms.** With all equations of this page, the second term of [`PM6-EQ-007`](#pm6-eq-007) included, the printed heats of molecules with a triple bond C–C are missed by 11.7 to 11.9 kcal/mol for each such bond, ours being lower, and those of some cumulated double bonds by 6 or 18. The paper presents that term as the remedy for triple bonds (p. 1178) and states no further one. What is missing is unknown and [open](../../notes/nddo/m14-pm6-notes.md#alkynes). What MahoQC does is decided (owner, 2027-01-01): $E_{\mathrm{tot}}$ is defined by the equations, and no heat of formation is given for such molecules. How they are recognized is a proposal of the [design](../../design/nddo.md#heat-pm6).
