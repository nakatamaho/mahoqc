#!/usr/bin/env python3
"""Verification of docs/derivations/nddo/mndo-am1-pm3.md, MND-TR-001 to MND-TR-005.

Kinds of evidence:

  proof    exact, for every case of a finite list that is complete.
  finite   exact, for the cases run only.
  bound    intervals: the printed digits with their rounding, 40 decimal digits, widened by 1e-30 eV on both sides, far more
           than the error of this arithmetic.
  control  a comparison that must NOT hold.

Printed numbers: M. J. S. Dewar and W. Thiel, J. Am. Chem. Soc. 99, 4899 (1977), p. 4905, tables III and IV (one-center
energies, exponents, energies of the atoms, additive terms), read on the page image; the integrals of carbon from
M. J. S. Dewar and W. Thiel, Theor. Chim. Acta 46, 89 (1977), table 6; all one-center integrals from R. C. Bingham,
M. J. S. Dewar and D. H. Lo, J. Am. Chem. Soc. 97, 1285 (1975), table I, p. 1290; starred quantities from L. Oleari,
L. Di Sipio and G. De Michelis, Mol. Phys. 10, 97 (1966), table 3, p. 105, with the footnote of p. 99.

Assumptions: NDO-AS-003, MND-AS-001 (two decimals), constants PM6-EQ-001.

Transformations (source -> target):
MND-TR-001  NDO-EQ-010 -> MND-EQ-101: energy of an atom s^2 p^b in the integrals that have no printed equivalent.
MND-TR-002  NDI-EQ-005, 006, 007 -> MND-EQ-102: integrals from the printed additive terms.
MND-TR-003  MND-EQ-101 -> MND-EQ-103: what is left for B, N, O and F.
MND-TR-004  MND-EQ-103 -> MND-EQ-104: last digits of the one-center energy of oxygen.
MND-TR-005  MND-EQ-101, 104 -> MND-EQ-106: the integrals printed in 1975 in all relations above.

Usage: verify_nddo_one_center.py
Exit status: 0 if every check holds, 1 otherwise. Standard library only.
"""

import itertools
import random
import sys
from decimal import Decimal, getcontext
from fractions import Fraction as F

getcontext().prec = 40
FAILURES = []


def check(name, ok, kind):
    print(f"{'PASS' if ok else 'FAIL'} [{kind}] {name}", flush=True)
    if not ok:
        FAILURES.append(name)


def split(b):
    up = min(b, 3)
    return up, b - up


def kappa(b):
    """MND-EQ-101: factor of h_pp after g_pp = g_p2 + 2 h_pp."""
    up, down = split(b)
    return 2 * down - F(up * (up - 1) + down * (down - 1), 2)


def known_part(u_s, u_p, b, g_ss, h_sp, h_pp):
    return 2 * u_s + b * u_p + g_ss - b * h_sp + kappa(b) * h_pp


# ---- MND-TR-001: the energy as a sum over pairs of spin orbitals ---------------------------------
def pair_sum(b, u_s, u_p, g_ss, g_sp, g_p2, h_sp, h_pp):
    up, down = split(b)
    orbitals = [(0, 0), (0, 1)] + [(k, 0) for k in range(1, up + 1)] + [(k, 1) for k in range(1, down + 1)]
    total = sum(u_s if k == 0 else u_p for k, _ in orbitals)
    for (i, s), (j, t) in itertools.combinations(orbitals, 2):
        if i == 0 and j == 0:
            total += g_ss
        elif i == 0 or j == 0:
            total += g_sp - (h_sp if s == t else 0)
        elif i == j:
            total += g_p2 + 2 * h_pp
        else:
            total += g_p2 - (h_pp if s == t else 0)
    return total


# The expression is linear in the seven numbers, so that unit vectors prove it.
ok = True
for b in range(7):
    for k in range(7):
        v = [F(int(i == k)) for i in range(7)]
        u_s, u_p, g_ss, g_sp, g_p2, h_sp, h_pp = v
        ok &= pair_sum(b, *v) == known_part(u_s, u_p, b, g_ss, h_sp, h_pp) + 2 * b * g_sp + F(b * (b - 1), 2) * g_p2
check("atoms s^2 p^b, b from 0 to 6: all seven coefficients", ok, "proof")

# ---- MND-TR-002 --------------------------------------------------------------------------------
E2 = Decimal("27.21") * Decimal("0.529167")       # eV angstrom
HALF = Decimal("0.0000005")
OUT = Decimal("1e-30")
# symbol: p electrons, U_s, U_p, zeta, E_at, D1, D2, rho0, rho1, rho2
PRINT = {
    "B": (1, "-34.547130", "-23.121690", "1.506801", "-64.315950", "0.506893", "0.430113", "0.679822", "0.539446", "0.476128"),
    "C": (2, "-52.279745", "-39.205558", "1.787537", "-120.500606", "0.427284", "0.362563", "0.588660", "0.430254", "0.395734"),
    "N": (3, "-71.932122", "-57.172319", "2.255614", "-202.581201", "0.338616", "0.287325", "0.529751", "0.337322", "0.324853"),
    "O": (4, "-99.64309", "-77.797472", "2.699905", "-317.868506", "0.282894", "0.240043", "0.466882", "0.275822", "0.278628"),
    "F": (5, "-131.071548", "-105.782137", "2.848487", "-476.683781", "0.268138", "0.227522", "0.425492", "0.243849", "0.255793")}
EXPECTED = {"B": ("10.59", "1.81", "0.50"), "C": ("12.23", "2.43", "0.62"), "N": ("13.59", "3.14", "0.70"),
            "O": ("15.42", "3.94", "0.77"), "F": ("16.92", "4.83", "0.90")}


def h_sp_of(rho, d):
    return E2 / 4 * (1 / rho - 1 / (rho * rho + d * d).sqrt())


def h_pp_of(rho, d):
    return E2 / 8 * (1 / rho - 2 / (rho * rho + d * d).sqrt() + 1 / (rho * rho + 2 * d * d).sqrt())


def hundredths(low, high):
    """The multiples of 0.01 in [low, high]."""
    first = int((low * 100).to_integral_value(rounding="ROUND_CEILING"))
    last = int((high * 100).to_integral_value(rounding="ROUND_FLOOR"))
    return [F(k, 100) for k in range(first, last + 1)]


print("     printed digits allow only these intervals, in eV")
integrals = {}
ok_d = ok_unique = ok_value = ok_width = True
for symbol, (b, *text) in PRINT.items():
    zeta, d1, d2, r0, r1, r2 = (Decimal(text[k]) for k in (2, 4, 5, 6, 7, 8))
    exact = [(Decimal("0.529167") ** 2 * c).sqrt() / zeta for c in (Decimal(25) / 12, Decimal(3) / 2)]
    ok_d &= all(abs(x - y) <= HALF for x, y in zip(exact, (d1, d2)))
    # Every integral falls with its rho and grows with its separation; zeta is rounded to half a unit of the sixth decimal.
    spread = HALF / zeta * 2
    parts = []
    for low, high in ((E2 / (2 * (r0 + HALF)), E2 / (2 * (r0 - HALF))),
                      (h_sp_of(r1 + HALF, exact[0] * (1 - spread)), h_sp_of(r1 - HALF, exact[0] * (1 + spread))),
                      (h_pp_of(r2 + HALF, exact[1] * (1 - spread)), h_pp_of(r2 - HALF, exact[1] * (1 + spread)))):
        low, high = low - OUT, high + OUT
        ok_width &= high - low < Decimal("0.00005")
        parts.append((low, high, hundredths(low, high)))
    print(f"     {symbol}: " + ", ".join(f"{low:.6f} to {high:.6f}" for low, high, _ in parts))
    ok_unique &= all(len(p[2]) == 1 for p in parts)
    integrals[symbol] = [p[2][0] if p[2] else None for p in parts]
    ok_value &= integrals[symbol] == [F(x) for x in EXPECTED[symbol]]
check("separations of five elements from the printed exponents, half a unit of the last digit", ok_d, "bound")
check("every interval is narrower than 0.00005 eV", ok_width, "bound")
check("each of the 15 intervals contains exactly one multiple of 0.01 eV", ok_unique, "bound")
check("these are the values of the derivation; carbon as printed", ok_value, "bound")
low, high = E2 / (2 * (Decimal("0.560345") + HALF)), E2 / (2 * (Decimal("0.560345") - HALF))
check("hydrogen: g_ss between 12.84799 and 12.84803 eV, no multiple of 0.01",
      Decimal("12.84799") < low and high < Decimal("12.84803") and not hundredths(low, high), "bound")

# ---- MND-TR-003 --------------------------------------------------------------------------------
rest = {}
for symbol, (b, *text) in PRINT.items():
    rest[symbol] = F(text[3]) - known_part(F(text[0]), F(text[1]), b, *integrals[symbol])
check("boron: 2 g_sp = 19.12 eV", rest["B"] == F("19.12"), "finite")
check("carbon: 4 g_sp + g_p2 = 55.72 eV, also with the printed integrals",
      rest["C"] == F("55.72") == 4 * F("11.47") + F("9.84"), "finite")
check("nitrogen: 6 g_sp + 3 g_p2 = 110.73 eV", rest["N"] == F("110.73"), "finite")
check("fluorine: 10 g_sp + 10 g_p2 = 321.60 eV", rest["F"] == F("321.60"), "finite")
check("control: nitrogen with one p electron too many does not leave a multiple of 0.01 eV",
      (F(PRINT["N"][4]) - 2 * F(PRINT["N"][1]) - 3 * F(PRINT["N"][2])) % F(1, 100) == 0
      and (F(PRINT["N"][4]) - 2 * F(PRINT["N"][1]) - 4 * F(PRINT["N"][2])) % F(1, 100) != 0, "control")
# one integral stays free: another pair with the same energy of the atom
rng = random.Random(20270101)
ok = True
for symbol in "NOF":
    b = PRINT[symbol][0]
    for _ in range(5):
        x = F(rng.randint(500, 2000), 100)
        y = (rest[symbol] - 2 * b * x) / F(b * (b - 1), 2)
        ok &= 2 * b * x + F(b * (b - 1), 2) * y == rest[symbol]
check("N, O, F: any g_sp has a g_p2 with the same energy of the atom", ok, "finite")

# ---- MND-TR-004 --------------------------------------------------------------------------------
STEP = F(1, 50)                                     # 8 g_sp + 6 g_p2 with two decimals each
check("control: oxygen as printed leaves a rest that no integrals of two decimals have", rest["O"] % STEP != 0, "control")


def oxygen(u_s):
    b, *text = PRINT["O"]
    return F(text[3]) - known_part(u_s, F(text[1]), b, *integrals["O"])


allowed = [F(-k, 10**6) for k in range(99_600_000, 99_700_000) if oxygen(F(-k, 10**6)) % STEP == 0]
check("between -99.60 and -99.70 eV six decimals are possible only as -99.6x4309", len(allowed) == 10
      and all(int(-u * 10**6) % 10_000 == 4309 for u in allowed), "proof")
dropped = [{t[:k] + t[k + 1:] for k in range(8)} for t in (str(int(-u * 10**6)) for u in allowed)]
check("each of the ten gives the printed digits 9964309 if one digit is lost", all("9964309" in d for d in dropped), "proof")
check("they leave 8 g_sp + 6 g_p2 = 193.64 to 193.82 eV in steps of 0.02",
      sorted(oxygen(u) for u in allowed) == [F("193.64") + STEP * j for j in range(10)], "finite")

# ---- MND-TR-005 --------------------------------------------------------------------------------
# symbol: g_ss, g_pp, g_sp, g_pp', h_sp, h_pp'
BINGHAM = {"B": ("10.59", "8.86", "9.56", "7.86", "1.81", "0.50"), "C": ("12.23", "11.08", "11.47", "9.84", "2.43", "0.62"),
           "N": ("13.59", "12.98", "12.66", "11.59", "3.14", "0.70"), "O": ("15.42", "14.52", "14.48", "12.98", "3.94", "0.77"),
           "F": ("16.92", "16.71", "17.25", "14.91", "4.83", "0.90"), "Si": ("9.82", "7.31", "8.36", "6.54", "1.32", "0.38"),
           "P": ("11.56", "8.64", "10.08", "7.68", "1.92", "0.48"), "S": ("12.88", "9.90", "11.26", "8.83", "2.26", "0.54"),
           "Cl": ("15.03", "11.30", "13.16", "9.97", "2.42", "0.67")}
ok_same = ok_half = True
u_s = {}
for symbol, (b, *text) in PRINT.items():
    g_ss, g_pp, g_sp, g_p2, h_sp, h_pp = (F(x) for x in BINGHAM[symbol])
    ok_same &= integrals[symbol] == [g_ss, h_sp, h_pp]
    ok_half &= h_pp == (g_pp - g_p2) / 2 or symbol == "N"
    # N has no doubly occupied p function and the others have g_pp = g_p2 + 2 h_pp, so that MND-EQ-101 holds with these numbers.
    others = known_part(F(0), F(text[1]), b, g_ss, h_sp, h_pp) + 2 * b * g_sp + F(b * (b - 1), 2) * g_p2
    u_s[symbol] = (F(text[3]) - others) / 2
check("g_ss, h_sp, h_pp of 1975 are those of the additive terms of 1977, five elements", ok_same, "bound")
check("h_pp = (g_pp - g_pp')/2 for B, C, O, F", ok_half, "finite")
check("N: 0.70 is printed and used in 1977, half the difference is 0.695",
      (F(BINGHAM["N"][1]) - F(BINGHAM["N"][3])) / 2 == F("0.695"), "finite")
check("U_s of B, C, N, F from the energies of the atoms: every printed digit",
      all(u_s[x] == F(PRINT[x][1]) for x in "BCNF"), "finite")
check("U_s of O is -99.644309 eV, one of the ten values allowed", u_s["O"] == F("-99.644309") and u_s["O"] in allowed, "finite")
g_ss, g_pp, g_sp, g_p2, h_sp, h_pp = (F(x) for x in BINGHAM["N"])
check("control: h_pp = 0.695 does not give the printed U_s of N",
      u_s["N"] + F(3, 2) * (F("0.695") - h_pp) != F(PRINT["N"][1]), "control")
# Oleari et al. (1966), table 3: g* and the relation J* = g* + K*/2 of p. 99
OLEARI = {"B": ("8.66", "7.61"), "C": ("10.26", "9.53"), "N": ("11.09", "11.24"), "O": ("12.51", "11.95"), "F": ("14.83", "14.46"),
          "Si": ("7.70", "6.35"), "P": ("9.12", "7.44"), "S": ("10.13", "8.56"), "Cl": ("11.95", "9.63")}
off = {(x, k) for x, (sp, p2) in OLEARI.items() for k, (star, g, h) in
       enumerate(((sp, BINGHAM[x][2], BINGHAM[x][4]), (p2, BINGHAM[x][3], BINGHAM[x][5])))
       if abs(F(star) + F(h) / 2 - F(g)) > F("0.005")}
check("1966 plus half of the exchange integral is 1975 within rounding, nine elements, except for g_pp' of O",
      off == {("O", 1)}, "finite")

print(f"{len(FAILURES)} failures")
sys.exit(1 if FAILURES else 0)
