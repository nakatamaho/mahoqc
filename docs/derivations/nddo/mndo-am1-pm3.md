# One-center integrals and core terms of MNDO, AM1 and PM3

M14, part A, proposed on 2027-01-01 by an AI agent, reviewed and judged by AI agents and accepted by the owner on that day. Two subjects: which one-center integrals of MNDO follow from its printed numbers, and what the core terms do between neutral atoms. Target: [formulation](../../formulation/nddo/mndo-am1-pm3.md). Sources: [Dewar and Thiel (1977a)](../../references/bibliography.md#dewar-thiel-1977a), p. 4905, tables III and IV; for carbon [(1977b)](../../references/bibliography.md#dewar-thiel-1977b), table 6. Exact program: [`verify_nddo_one_center.py`](../../../tools/symbolic/verify_nddo_one_center.py).

Assumptions: [NDO-AS-003](../../formulation/nddo/nddo.md#ndo-as-003), the constants [`PM6-EQ-001`](../../formulation/nddo/pm6.md#pm6-eq-001), and

<a id="mnd-as-001"></a>**MND-AS-001.** The one-center integrals $g$ and $h_{\mathrm{sp}}$ of B to F in MNDO are numbers of electron volts with two decimals, and so is $h_{\mathrm{pp}}$. The printed integrals of carbon are such numbers. For the other elements it is an assumption, which the results below support.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`MND-EQ-101`](#mnd-eq-101) | Energy of an atom $\mathrm s^2\mathrm p^b$ | [`NDO-EQ-010`](../../formulation/nddo/nddo.md#ndo-eq-010) |
| [`MND-EQ-102`](#mnd-eq-102) | Integrals from additive terms | [`NDI-EQ-005`](../../formulation/nddo/two-center-integrals.md#ndi-eq-005) |
| [`MND-EQ-103`](#mnd-eq-103) | Remaining relations of B, N, O, F | [`MND-EQ-103`](#mnd-eq-103) |
| [`MND-EQ-104`](#mnd-eq-104) | One-center energy of oxygen | [`MND-EQ-104`](#mnd-eq-104) |
| [`MND-EQ-106`](#mnd-eq-106) | One-center energy of oxygen with the integrals of 1975 | [`MND-EQ-106`](#mnd-eq-106) |
| [`MND-EQ-105`](#mnd-eq-105) | Interaction of two neutral atoms with s electrons | [`MND-EQ-001`](../../formulation/nddo/mndo-am1-pm3.md#mnd-eq-001) |

## Energy of an atom

Put $a=2$ and $g_{\mathrm{pp}}=g_{\mathrm p2}+2h_{\mathrm{pp}}$ into [`NDO-EQ-010`](../../formulation/nddo/nddo.md#ndo-eq-010). Then $t=b_{\alpha}+b_{\beta}=b$ and

<a id="mnd-eq-101"></a>
**Equation `MND-EQ-101`**

$$
\begin{aligned}
E_{\mathrm{at}}&=2U_{\mathrm s}+bU_{\mathrm p}+g_{\mathrm{ss}}-bh_{\mathrm{sp}}+\kappa_bh_{\mathrm{pp}}+2b\,g_{\mathrm{sp}}+\tfrac12b(b-1)g_{\mathrm p2},\\
\kappa_b&=2b_{\beta}-\tfrac12\bigl[b_{\alpha}(b_{\alpha}-1)+b_{\beta}(b_{\beta}-1)\bigr] .
\end{aligned}
$$

$\kappa_b$ is a number of this document and no function. For $b=1,\dots,5$ $\kappa_b=0,-1,-3,-1,0$ (MND-TR-001, for every $b$ from the sum over pairs of electrons).

## Integrals from the additive terms

Solve the conditions of the model for the integrals. With $\mathcal K=E_{\mathrm M}a_{\mathrm M}$:

<a id="mnd-eq-102"></a>
**Equation `MND-EQ-102`**

$$
\begin{aligned}
g_{\mathrm{ss}}&=\frac{\mathcal K}{2\rho_0},\qquad h_{\mathrm{sp}}=\frac{\mathcal K}4\Bigl(\frac1{\rho_1}-\frac1{\sqrt{\rho_1^2+D_1^2}}\Bigr),\\
h_{\mathrm{pp}}&=\frac{\mathcal K}8\Bigl(\frac1{\rho_2}-\frac2{\sqrt{\rho_2^2+D_2^2}}+\frac1{\sqrt{\rho_2^2+2D_2^2}}\Bigr) .
\end{aligned}
$$

$D_1$ and $D_2$ come from the printed exponents. All three fall with $\rho$, so that the rounding of the last printed digit gives an interval. For B, C, N, O and F the 15 intervals are between $4\cdot10^{-6}$ and $5\cdot10^{-5}$ eV wide, and **each contains exactly one multiple of 0.01 eV** (MND-TR-002). This agrees with MND-AS-001 and the constants together. For carbon they are the printed 12.23, 2.43 and $\tfrac12(11.08-9.84)=0.62$. The interval of H is 12.84799 to 12.84803, with the multiple 12.848 of 0.001.

## What remains

The left side of [`MND-EQ-101`](#mnd-eq-101) is printed. Everything but the last two terms is known:

<a id="mnd-eq-103"></a>
**Equation `MND-EQ-103`**

$$
2b\,g_{\mathrm{sp}}+\tfrac12b(b-1)g_{\mathrm p2}=
\begin{cases}
19.12\ \mathrm{eV}&\mathrm B,\ b=1,\\
55.72\ \mathrm{eV}&\mathrm C,\ b=2,\\
110.73\ \mathrm{eV}&\mathrm N,\ b=3,\\
321.60\ \mathrm{eV}&\mathrm F,\ b=5 .
\end{cases}
$$

The six decimals of $U_{\mathrm s}$, $U_{\mathrm p}$ and $E_{\mathrm{at}}$ cancel exactly in all four (MND-TR-003). So

- **B:** $g_{\mathrm{sp}}=9.56$ eV. $g_{\mathrm p2}$ does not occur, since the atom has one p electron. It is not determined.
- **C:** the relation agrees with the printed integrals.
- **N, O, F:** one relation for two unknowns. Two decimals do not help: $g_{\mathrm{sp}}$ can move by 0.01 eV in N and F and by 0.03 eV in O, and $g_{\mathrm p2}$ follows with two decimals.

Nothing else in the three papers contains these integrals except calculated properties of molecules. A value fitted to those would not be a transcription, and is not made.

<a id="oxygen"></a>
## One-center energy of oxygen

The print has five decimals and a second point, $-99.643.09$. With $U_{\mathrm s}=-99.64309$ eV the remainder of oxygen is 193.717562 eV, which no integrals with two decimals have. By MND-AS-001 $8g_{\mathrm{sp}}+6g_{\mathrm p2}$ is a multiple of 0.02 eV, so that

<a id="mnd-eq-104"></a>
**Equation `MND-EQ-104`**

$$
U_{\mathrm s}^{\mathrm O}=-(99.604309+0.01j)\ \mathrm{eV}\ \text{ with an integer }j,\qquad 8g_{\mathrm{sp}}+6g_{\mathrm p2}=193.64\ \mathrm{eV}+0.02j\ \mathrm{eV} .
$$

(MND-TR-004, for $0\le j\le9$ by trial of all numbers with six decimals between 99.60 and 99.70.) So the value is $-99.6x4309$ with one unknown digit $x=j$. The print has the same digits without $x$: **one digit was lost**, and a second point was set. Each of the ten values gives the printed digits in this way; $-99.644309$ is the nearest to the print, which proves nothing. Neighbouring values differ by 0.01 eV.

No other number printed in the three papers gives $x$. The next section does.

<a id="bingham"></a>
## Comparison with the integrals of 1975 and 1966

The sections above use the MNDO papers only. [Bingham, Dewar and Lo](../../references/bibliography.md#bingham-1975), table I, print all the integrals with two decimals, $g_{\mathrm{ss}}$ of H with three. They agree with every relation (MND-TR-005):

- $g_{\mathrm{ss}}$, $h_{\mathrm{sp}}$ and $h_{\mathrm{pp}}$ are the 15 numbers found from the additive terms;
- with their $g_{\mathrm{sp}}$ and $g_{\mathrm p2}$ [`MND-EQ-103`](#mnd-eq-103) holds exactly. Solved for $U_{\mathrm s}$, it returns the printed value of B, C, N and F with all six decimals;
- for oxygen $8\cdot14.48+6\cdot12.98=193.72$, which is $j=4$ in [`MND-EQ-104`](#mnd-eq-104):

<a id="mnd-eq-106"></a>
**Equation `MND-EQ-106`**

$$
U_{\mathrm s}^{\mathrm O}=-99.644309\ \mathrm{eV} .
$$

So MNDO has these integrals, and the lost digit is a 4.

*Nitrogen.* $h_{\mathrm{pp}}=0.70$ is printed and was used in 1977, while $\tfrac12(12.98-11.59)=0.695$. With 0.695 the printed $U_{\mathrm s}$ and $\rho_2$ would not be obtained.

*Oleari et al.* [print](../../references/bibliography.md#oleari-1966) starred quantities, defined by an expansion of the energy of valence states in the occupation numbers. Their footnote on p. 99 gives $J^{\ast}=g^{\ast}+\tfrac12K^{\ast}$. With $K=h_{\mathrm{sp}}$ or $h_{\mathrm{pp}}$ of 1975, $J^{\ast}$ is $g_{\mathrm{sp}}$ or $g_{\mathrm p2}$ of 1975 within rounding for B, C, N, F, Si, P, S and Cl (MND-TR-005); $g_{\mathrm{ss}}$ and $g_{\mathrm{pp}}$ are equal. The exception is $g_{\mathrm p2}$ of oxygen, 12.335 from 1966 against 12.98. The value of 1966, $g^{\ast}=11.95$, agrees with its own table 2, and that of 1975 with $g_{\mathrm{pp}}-2h_{\mathrm{pp}}$. The energies $U$ differ for all elements. The 1966 table has neither H nor exchange integrals. So the starred numbers must not be put into the equations of MNDO.

## Neutral atoms

For two neutral atoms with s electrons only and nothing between them, [`NDO-EQ-104`](nddo.md#ndo-eq-104) cancels the leading part of [`MND-EQ-001`](../../formulation/nddo/mndo-am1-pm3.md#mnd-eq-001). What is left is

<a id="mnd-eq-105"></a>
**Equation `MND-EQ-105`**

$$
\Delta E_{AB}=\mathcal Z_A\mathcal Z_B\Bigl[G_{AB}\bigl(w_{AB}e^{-\hat\alpha_A\hat R}+w_{BA}e^{-\hat\alpha_B\hat R}\bigr)+\frac{\mathrm{eV}}{\hat R}\sum_{Xk}a_{Xk}e^{-b_{Xk}(\hat R-c_{Xk})^2}\Bigr] .
$$

For $\hat\alpha,b>0$ it vanishes for large $R$ faster than any power. With the positive exponent printed in the AM1 paper it would grow without limit. The factor $\hat R$ in $w$ makes the term of N or O larger than in the general form for $\hat R>1$ and smaller for $\hat R<1$; both forms agree at 1 Å.

The two readings of the prefactor of the Gaussian terms, $1/\hat R$ in electron volts and $G_{AB}$, differ by $G_{AB}\hat R/\mathrm{eV}$, which goes to $\mathcal K/(\mathrm{eV}\,\text{Å})=14.40$. So they are no small variants of each other. This is why printed results decide between them [at once](../../notes/nddo/m14-pm6-notes.md#open-4).
