#!/usr/bin/env python3
"""Run the printed values of docs/verification/nddo-cases.tsv for MNDO, AM1 and PM3 with nddo_reference.py.

Start structures have standard bond lengths and angles, several for a molecule with conformers. Most were written without looking at
results; the exception is glyoxal, below. Rules of a search, for every species:

  start       each start structure is moved at random by about 0.02 angstrom, so that no symmetry holds it at a saddle point. Not moved:
              the second solutions of Al, and a start with an entry in ISOMERS. There the structure stays at the stationary point that
              the case names, which need not be a minimum
  end         largest derivative below 4e-4 eV per angstrom, with the two exceptions in the head of nddo_reference.py; the value
              reached is in "largest_derivative_electronvolt_per_angstrom"
  electrons   starts "core" and "atoms" in the first step, then the solution is followed. At the end both starts are made again; if one
              is lower by more than 1e-5 eV, the search goes on from it, at most three times
  choice      the lowest energy among the start structures that end without an error and, for a case in ISOMERS, still are that isomer
              at the end. The heats of all start structures are kept

An entry has "occupied_orbitals", one list for each orbital (s, x, y, z of atom after atom), only if the two starts do not lead to its
solution at its geometry: a second solution, or one that was found on the way from the start structure.

Glyoxal: the first run moved the flat trans form, ended in the turned minimum of MNDO and missed the print. The case names the trans form,
and Stewart (1989), part II, p. 226, calls the same row, with the same numbers, trans. So it is now started exactly flat, and the torsion
O-C-C-O at the end must be that of trans.

Results go to modules/nddo/tests/data/nddo-reference.json, one entry for a species in a method, state and solution: geometry, energies,
orbital energies; and the derived parameters of the elements. The C++ tests read it. "parameter_sha256" of the document holds for every
number in it but the geometries: "geometry_parameter_sha256" of an entry names the parameter file with which its geometry was searched.
Positions are printed with all digits and every quantity is calculated at the printed positions. HOST ONLY, needs numpy.

Usage: nddo_cases.py [--status required|diagnostic|holdout ...] [--only ID ...] [--at-stored-geometries] [--jobs N] [--output FILE] [--print]
  --at-stored-geometries  no search: every quantity again at the positions of FILE, for all entries or those selected. An energy that
                          differs from the stored one by more than 1e-6 eV belongs to another solution and is an error
  --print                 shows the table of FILE and calculates nothing but M7 (replay, not the frozen holdout result)
  --fixed-densities FILE  reads nddo-reference.json without changing it. Writes nddo-fixed-densities.json for the half-electron entries:
                          spin densities and Fock matrices as lower triangles by row, with equal spins stored once, and electronic,
                          core and half-electron correction energies in eV. The file records both input hashes and uses the stored geometries.
  Entries that are not run stay as they are. If a parameter file has changed since, a run that would leave entries of its method behind
  is refused, so that no file has numbers from two sets.
  OPENBLAS_NUM_THREADS=1 is set here. Exit status: 0 if every required case that was run is met, 1 otherwise, 2 usage.
"""

from __future__ import annotations

import os

os.environ["OPENBLAS_NUM_THREADS"] = os.environ["OMP_NUM_THREADS"] = "1"

import argparse
import csv
import datetime
import hashlib
import json
import math
import re
import sys
from decimal import Decimal
from multiprocessing import Pool
from pathlib import Path

import numpy as np

import nddo_reference as nddo

ROOT = Path(__file__).resolve().parents[2]
CASES = ROOT / "docs/verification/nddo-cases.tsv"
FIXTURE = ROOT / "modules/nddo/tests/data/nddo-reference.json"
METHODS = ("mndo", "am1", "pm3")


# ---- Start structures ------------------------------------------------------------------------------------------------------------
def methyl(a, b, c, turn, r=1.11):
    """Three H on atom a, bonded to b, turned against c."""
    return "".join(f"; H {a} {r} {b} 110 {c} {turn + t}" for t in (0, 120, -120))


def chain(symbols, *lengths):
    """A nearly straight chain."""
    names = symbols.split()
    words = [names[0], f"{names[1]} 1 {lengths[0]}", *(f"{s} {k} {r} {k - 1} 177" + (f" {k - 2} 180" if k > 2 else "")
                                                       for k, (s, r) in enumerate(zip(names[2:], lengths[1:]), 2))]
    return "; ".join(words)


def star(center, *ligands, angle=109.5):
    """One to four neighbours of a center, (symbol, length)."""
    turns = ["", f" 2 {angle}", f" 2 {angle} 3 {120 if angle < 119 else 180}", f" 2 {angle} 3 -120"]
    return "; ".join([center] + [f"{s} 1 {r}{t}" for (s, r), t in zip(ligands, turns)])


def polygon(*rings):
    """Flat molecule: rings of atoms (symbols, radius), all with the same number of places; "-" is an empty one."""
    out = []
    for symbols, radius in rings:
        names = symbols.split()
        out += [(s, radius * math.sin(2 * math.pi * k / len(names)), radius * math.cos(2 * math.pi * k / len(names)), 0.0)
                for k, s in enumerate(names) if s != "-"]
    return out


def four(center, other, axial, equatorial):
    a, b = equatorial * math.sin(math.radians(50)), equatorial * math.cos(math.radians(50))
    return {"see-saw": [(center, 0, 0, 0), (other, 0, -0.1, axial), (other, 0, -0.1, -axial), (other, a, b, 0), (other, -a, b, 0)],
            "tetrahedron": star(center, *[(other, equatorial)] * 4),
            "square": [(center, 0, 0, 0)] + [(other, axial * x, axial * y, 0.1) for x, y in ((1, 0), (-1, 0), (0, 1), (0, -1))]}


DIATOMIC = dict(H2=0.74, N2=1.10, O2=1.21, CO=1.13, HF=0.92, F2=1.41, HCl=1.27, Cl2=1.99, FCl=1.63, HBr=1.41, Br2=2.28, HI=1.61, BrI=2.47,
                ClBr=2.14, ClI=2.32, I2=2.67, SiO=1.51, P2=1.89, PN=1.49, CS=1.53, AlN=1.79, AlF=1.65, AlCl=2.13, HAl=1.65, AlI=2.54,
                HO=0.97, NO=1.15, CN=1.17)
ANHYDRIDE = "O; C 1 1.39; C 1 1.39 2 118; O 2 1.20 1 121 3 {0}; C 2 1.50 1 112 3 {1}; O 3 1.20 1 121 2 {2}; C 3 1.50 1 112 2 {3}"
SPIRO = [("C", 0, 0, 0)] + [("C", *v) for v in ((0.76, 0, 1.27), (-0.76, 0, 1.27), (0, 0.76, -1.27), (0, -0.76, -1.27))] + [
    ("H", *v) for s in (1, -1) for t in (1, -1) for v in ((1.27 * s, 0.92 * t, 1.57), (0.92 * t, 1.27 * s, -1.57))]
# species, by formula and the first word of the isomer if the formula has several: {name of the start: structure}
STRUCTURES = {
    "CH4": star("C", *[("H", 1.09)] * 4), "C2H2": chain("H C C H", 1.06, 1.20, 1.06), "C4H2": chain("H C C C C H", 1.06, 1.20, 1.38, 1.20, 1.06),
    "NH3": star("N", *[("H", 1.01)] * 3, angle=107), "CHN": chain("H C N", 1.07, 1.15), "C2N2": chain("N C C N", 1.16, 1.38, 1.16),
    "N2H4": {name: f"N; N 1 1.45; H 1 1.02 2 109; H 1 1.02 2 109 3 115; H 2 1.02 1 109 3 {t}; H 2 1.02 1 109 3 {t + 115}"
             for name, t in (("gauche", 90), ("gauche, other side", -30), ("anti", 180), ("eclipsed", 0))},
    "N2H2": "N; N 1 1.25; H 1 1.03 2 112; H 2 1.03 1 112 3 0",
    "CH2N2 diazomethane": "C; N 1 1.30; N 2 1.14 1 177; H 1 1.08 2 117 3 0; H 1 1.08 2 117 4 180",
    "CH2N2 diazirene": "C; N 1 1.48; N 1 1.48 2 49; H 1 1.09 2 120 3 107; H 1 1.09 2 120 3 -107",
    "HN3": "N; N 1 1.24; N 2 1.13 1 172; H 1 1.01 2 110 3 180", "O3": star("O", ("O", 1.28), ("O", 1.28), angle=117),
    "H2O": star("O", ("H", 0.96), ("H", 0.96), angle=104.5), "CH4O": "C; O 1 1.42; H 2 0.96 1 108" + methyl(1, 2, 3, 60),
    "H2O2": {name: f"O; O 1 1.45; H 1 0.97 2 100; H 2 0.97 1 100 3 {t}" for name, t in (("gauche", 115), ("trans", 180), ("cis", 0))},
    "CO2": chain("O C O", 1.16, 1.16), "C3O2": chain("O C C C O", 1.16, 1.28, 1.28, 1.16),
    "CH2O": "C; O 1 1.21; H 1 1.11 2 122; H 1 1.11 2 122 3 180", "C2H2O ketene": "C; C 1 1.31; O 2 1.16 1 177; H 1 1.08 2 120; H 1 1.08 2 120 4 180",
    "C2H2O ethynol": "C; C 1 1.20; O 1 1.31 2 177; H 2 1.06 1 177 3 180; H 3 0.97 1 109 2 180",
    "C2H2O2": {name: f"C; C 1 1.52; O 1 1.21 2 121; O 2 1.21 1 121 3 {t}; H 1 1.11 2 115 3 180; H 2 1.11 1 115 4 180"
               for name, t in (("flat, trans", 180), ("turned", 110))},
    "CH2O2": {name: f"C; O 1 1.21; O 1 1.34 2 124; H 1 1.10 2 125 3 180; H 3 0.97 1 106 2 {t}" for name, t in (("syn", 0), ("anti", 180))},
    "N2O": chain("N N O", 1.13, 1.19), "HNO2": "N; O 1 1.18; O 1 1.43 2 111; H 3 0.96 1 102 2 180",
    "C2H6": "C; C 1 1.53; H 2 1.11 1 110; H 2 1.11 1 110 3 120; H 2 1.11 1 110 3 -120" + methyl(1, 2, 3, 60),
    "C2H4": "C; C 1 1.33; H 1 1.09 2 121; H 1 1.09 2 121 3 180; H 2 1.09 1 121 3 0; H 2 1.09 1 121 3 180",
    "C2H3N acetonitrile": "C; C 1 1.46; N 2 1.16 1 177" + methyl(1, 2, 3, 0), "C2H3N methyl": "C; N 1 1.43; C 2 1.17 1 177" + methyl(1, 2, 3, 0),
    "HNO3": "N; O 1 1.40; O 1 1.21 2 115; O 1 1.21 2 115 3 180; H 2 0.97 1 102 3 0", "CHNO": "N; C 1 1.21; O 2 1.17 1 172; H 1 1.00 2 125 3 180",
    "CH3NO": {name: f"C; O 1 1.22; N 1 1.37 2 124; H 1 1.10 2 122 3 180; H 3 1.00 1 {a} 2 {t}; H 3 1.00 1 {a} 2 {180 - t}"
              for name, a, t in (("nearly flat", 120, 3), ("pyramid at N", 113, 25))},
    "CH3F": star("C", ("F", 1.38), *[("H", 1.10)] * 3), "CH2F2": star("C", ("F", 1.36), ("F", 1.36), ("H", 1.10), ("H", 1.10)),
    "CHF3": star("C", ("H", 1.10), *[("F", 1.33)] * 3), "CF4": star("C", *[("F", 1.32)] * 4), "OF2": star("O", ("F", 1.41), ("F", 1.41), angle=103),
    "NF3": star("N", *[("F", 1.37)] * 3, angle=102), "COF2": "C; O 1 1.17; F 1 1.31 2 126; F 1 1.31 2 126 3 180", "CNF": chain("F C N", 1.26, 1.16),
    "C2HF": chain("H C C F", 1.06, 1.20, 1.28), "C2F2": chain("F C C F", 1.28, 1.19, 1.28),
    "CH3": {"flat": star("C", *[("H", 1.08)] * 3, angle=119.5), "pyramid": star("C", *[("H", 1.08)] * 3, angle=112)},
    "C2H3": {name: f"C; C 1 1.31; H 1 1.08 2 122; H 1 1.08 2 122 3 180; H 2 1.07 1 {a} 3 0" for name, a in (("bent", 136), ("nearly straight", 170))},
    "C2H5": {name: "C; C 1 1.49; H 2 1.08 1 120; H 2 1.08 1 120 3 172" + methyl(1, 2, 3, t) for name, t in (("staggered", 90), ("eclipsed", 0))},
    "NH2": star("N", ("H", 1.02), ("H", 1.02), angle=103), "CH4N": {name: "C; N 1 1.43; H 2 1.01 1 108" + methyl(1, 2, 3, t)
                                                                     for name, t in (("staggered", 60), ("eclipsed", 0))},
    "CH3O": {name: f"C; O 1 1.37; H 1 1.11 2 {a}; H 1 1.11 2 {b} 3 {t}; H 1 1.11 2 {b} 3 -{t}"
             for name, a, b, t in (("one short angle", 104, 112, 118), ("one wide angle", 114, 107, 122))},
    "CHO": star("C", ("O", 1.18), ("H", 1.11), angle=125), "NO2": star("N", ("O", 1.20), ("O", 1.20), angle=134), "N3": chain("N N N", 1.18, 1.18),
    "CH2": star("C", ("H", 1.08), ("H", 1.08), angle=134),
    "CCl4": star("C", *[("Cl", 1.77)] * 4), "CH3Cl": star("C", ("Cl", 1.78), *[("H", 1.10)] * 3), "HOCl": star("O", ("Cl", 1.69), ("H", 0.96), angle=103),
    "CNCl": chain("Cl C N", 1.63, 1.16), "COCl2": "C; O 1 1.18; Cl 1 1.74 2 124; Cl 1 1.74 2 124 3 180", "OCl2": star("O", ("Cl", 1.70), ("Cl", 1.70), angle=111),
    "SCl2": star("S", ("Cl", 2.01), ("Cl", 2.01), angle=103), "PCl3": star("P", *[("Cl", 2.04)] * 3, angle=100), "SiCl4": star("Si", *[("Cl", 2.02)] * 4),
    "H3SiCl": star("Si", ("Cl", 2.05), *[("H", 1.48)] * 3), "SO2": star("S", ("O", 1.43), ("O", 1.43), angle=119), "SO3": star("S", *[("O", 1.42)] * 3, angle=119.5),
    "COS": chain("O C S", 1.16, 1.56), "SO2F2": "S; O 1 1.41; O 1 1.41 2 124; F 1 1.53 2 108 3 120; F 1 1.53 2 108 3 -120",
    "PF3": star("P", *[("F", 1.57)] * 3, angle=98), "POF3": star("P", ("O", 1.44), *[("F", 1.52)] * 3, angle=117), "SF4": four("S", "F", 1.65, 1.55),
    "CH3Br": star("C", ("Br", 1.94), *[("H", 1.10)] * 3), "CH3I": star("C", ("I", 2.14), *[("H", 1.10)] * 3), "SiH4": star("Si", *[("H", 1.48)] * 4),
    "SiF4": star("Si", *[("F", 1.55)] * 4), "PH3": star("P", *[("H", 1.42)] * 3, angle=93.5), "CS2": chain("S C S", 1.55, 1.55),
    "AlF3": star("Al", *[("F", 1.63)] * 3, angle=119.5), "AlCl3": star("Al", *[("Cl", 2.06)] * 3, angle=119.5), "AlBr3": star("Al", *[("Br", 2.22)] * 3, angle=119.5),
    "AlI3": star("Al", *[("I", 2.45)] * 3, angle=119.5), "H2S": star("S", ("H", 1.34), ("H", 1.34), angle=92),
    # holdouts
    "C4H10": {name: f"C; C 1 1.53; C 2 1.53 1 112; C 3 1.53 2 112 1 {t}; H 2 1.11 1 109 3 121; H 2 1.11 1 109 3 -121; H 3 1.11 2 109 4 121; "
              "H 3 1.11 2 109 4 -121" + methyl(1, 2, 3, 60) + methyl(4, 3, 2, 60) for name, t in (("anti", 180), ("gauche", 65))},
    "C4H4": "C; C 1 1.34; C 2 1.44 1 123; C 3 1.20 2 177 1 180; H 4 1.06 3 177 2 180; H 1 1.09 2 121 3 0; H 1 1.09 2 121 3 180; H 2 1.09 1 120 3 180",
    "C4H6": {name: "C; C 1 1.30; C 1 1.51 2 64.5; C 1 1.48 2 152 3 180; H 2 1.08 1 150 3 180; H 3 1.10 1 118 2 110; H 3 1.10 1 118 2 -110" + methyl(4, 1, 2, t)
             for name, t in (("H over the double bond", 0), ("H away from it", 60))},
    "C6H6": polygon(("C C C C C", 1.22), ("C - - - -", 2.57), ("- H H H H", 2.30)) + [("H", 0.93, 3.12, 0), ("H", -0.93, 3.12, 0)],
    "C5H8": SPIRO, "CH5N": "C; N 1 1.47; H 2 1.01 1 110; H 2 1.01 1 110 3 118" + methyl(1, 2, 3, 60), "C5H5N": polygon(("N C C C C C", 1.39), ("- H H H H H", 2.48)),
    "C4N2": chain("N C C C C N", 1.16, 1.38, 1.20, 1.38, 1.16),
    "C2H6O": {name: f"C; C 1 1.53; O 2 1.42 1 109; H 3 0.96 2 107 1 {t}; H 2 1.11 1 110 3 120; H 2 1.11 1 110 3 -120" + methyl(1, 2, 3, 60)
              for name, t in (("anti", 180), ("gauche", 60))},
    "C4H10O": "C; O 1 1.43; C 1 1.53 2 108; C 1 1.53 2 108 3 120; C 1 1.53 2 108 3 -120; H 2 0.96 1 107 3 180" + "".join(methyl(k, 1, 2, 60) for k in (3, 4, 5)),
    "C2H4O": {name: "C; C 1 1.51; O 2 1.21 1 124; H 2 1.11 1 115 3 180" + methyl(1, 2, 3, t) for name, t in (("H next to O", 0), ("H away from O", 60))},
    "C6H4O2": polygon(("C C C C C C", 1.43), ("O - - O - -", 2.66), ("- H H - H H", 2.52)),
    "C4H6O3": {f"O=C-O-C {a} and {b}, methyl {t}": ANHYDRIDE.format(a, a + 180, b, b + 180) + methyl(5, 2, 4, t) + methyl(7, 3, 6, t)
               for a, b in ((5, 5), (40, 40), (40, -40), (10, 170), (40, 140), (110, 110), (80, -80)) for t in (0, 60)},
    "HOF": star("O", ("F", 1.44), ("H", 0.97), angle=98), "N2F2": "N; N 1 1.22; F 1 1.38 2 106; F 2 1.38 1 106 3 180",
    "CH2FCl": star("C", ("F", 1.37), ("Cl", 1.77), ("H", 1.10), ("H", 1.10)), "HOBr": star("O", ("Br", 1.83), ("H", 0.96), angle=102), "CNI": chain("I C N", 1.99, 1.16),
    "H2Si": star("Si", ("H", 1.52), ("H", 1.52), angle=93), "SiO2": {"straight": chain("O Si O", 1.50, 1.50), "bent": star("Si", ("O", 1.50), ("O", 1.50), angle=110)},
    "HSiF3": star("Si", ("H", 1.46), *[("F", 1.56)] * 3), "SiBr4": star("Si", *[("Br", 2.18)] * 4), "POF": star("P", ("O", 1.45), ("F", 1.58), angle=110),
    "NO3F": {name: f"N; O 1 1.50; O 1 1.19 2 113; O 1 1.19 2 113 3 180; F 2 1.42 1 107 3 {t}" for name, t in (("flat", 0), ("F out of the plane", 90))},
    "SCl4": four("S", "Cl", 2.25, 2.03), "POCl3": star("P", ("O", 1.45), *[("Cl", 1.99)] * 3, angle=114),
}


def trans_glyoxal(x):
    """Torsion O-C-C-O within one degree of 180. Atoms: C, C, O at the first C, O at the second."""
    axis = x[1] - x[0]
    a, b = np.cross(x[2] - x[0], axis), np.cross(x[3] - x[1], axis)
    return np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b)) < -math.cos(math.radians(1))


# Cases that name a structure which is no minimum in every method: the start that is not moved, and the test of the final positions.
ISOMERS = {"glyoxal, trans": ("flat, trans", trans_glyoxal)}
# Solutions that are not the lowest: the start, and the largest 3s population of Al that identifies them
SECOND = {"AlF": ({"configurations": [[0, 3], [2, 5]]}, 0.3), "AlCl": ({"configurations": [[0, 3], [2, 5]]}, 0.3),
          "HAl": ({"configurations": [[1, 0], [0, 3]]}, 0.3), "Al": ({"orbitals": [[1]]}, 0.3)}


def structures(row):
    """{name: (symbols, positions)}"""
    formula = row["formula"]
    if formula in DIATOMIC:
        symbols = []
        rest = formula
        while rest:
            size = 2 if rest[1:2].islower() else 1
            symbols.append(rest[:size])
            rest = rest[size:]
            if rest == "2":
                symbols.append(symbols[0])
                rest = ""
        return {"only": (symbols, np.array([[0, 0, 0], [0, 0, DIATOMIC[formula]]], dtype=float))}
    if formula == "Al":
        return {"only": (["Al"], np.zeros((1, 3)))}
    entry = STRUCTURES.get(formula) or STRUCTURES[f"{formula} {row['isomer'].split(',')[0].split(' ')[0]}"]
    out = {}
    for name, item in (entry if isinstance(entry, dict) else {"only": entry}).items():
        out[name] = nddo.zmatrix(item) if isinstance(item, str) else ([a[0] for a in item], np.array([a[1:] for a in item], dtype=float))
    return out


# ---- Calculation -----------------------------------------------------------------------------------------------------------------
def key_of(row):
    return " | ".join(row[k] for k in ("method", "formula", "isomer", "charge", "multiplicity", "reference", "solution"))


def occupied(molecule, solution, reference):
    return [c[molecule.keep][:, numbers > 0].T.tolist() for c, numbers in zip(solution.orbitals, nddo.occupations(molecule, reference))]


def is_named(row, out):
    """Whether the positions are those of the isomer of the case, where that is tested."""
    return row["isomer"] not in ISOMERS or bool(ISOMERS[row["isomer"]][1](np.array(out["positions_angstrom"])))


def calculate(task):
    row, name, symbols, x = task
    method, reference = row["method"].lower(), row["reference"].lower()
    molecule = nddo.Molecule(method, symbols, int(row["charge"]), int(row["multiplicity"]))
    second = SECOND.get(row["formula"]) if row["solution"].startswith(("second", "3p2")) else None
    try:
        if second:
            starts = (second[0],)
        else:
            starts = ("core", "atoms")
            if row["isomer"] not in ISOMERS or ISOMERS[row["isomer"]][0] != name:
                x = x + np.random.default_rng(len(name) + 100 * len(symbols)).normal(scale=0.02, size=x.shape)
        left = 0.0
        if len(symbols) == 1:
            system = nddo.System(molecule, x)
            solution = nddo.lowest(system, reference, starts, bool(second))[0]
        else:
            system, solution, left = nddo.optimize(molecule, x, reference, starts, bool(second))
        log = {}
        for _ in range(0 if second else 3):
            best, log = nddo.lowest(system, reference)
            if best.total > solution.total - 1e-5:
                break
            system, solution, left = nddo.optimize(molecule, system.x, reference)
        out = nddo.report(system, solution, reference)
        out["largest_derivative_electronvolt_per_angstrom"] = left
        out["start"] = starts[0] if second else "both"
        out["starts_at_the_minimum_electronvolt"] = log
        if second or min((e for e in log.values() if not isinstance(e, str)), default=math.inf) > solution.total + 1e-5:
            out["occupied_orbitals"] = occupied(molecule, solution, reference)
        if second and out["s_populations"][symbols.index("Al")] > second[1]:
            return key_of(row), name, "the solution was lost"
        return key_of(row), name, out
    except (nddo.NotConverged, FloatingPointError, np.linalg.LinAlgError) as error:
        return key_of(row), name, f"failed: {error}"


def at_stored_solution(entry, *, report_starts=False):
    """Use stored orbitals if present, otherwise use the lower of two starts."""
    molecule = nddo.Molecule(entry["method"], entry["symbols"], entry["charge"], entry["multiplicity"])
    reference = entry["reference"]
    second = entry["start"] != "both"
    system = nddo.System(molecule, entry["positions_angstrom"])
    if "occupied_orbitals" in entry:
        start = []
        for orbitals in entry["occupied_orbitals"]:
            c = np.array(orbitals).T
            empty = np.linalg.svd(c, full_matrices=True)[0][:, c.shape[1]:]
            start.append(nddo.spread(molecule, np.hstack([c, empty])))
        log = nddo.lowest(system, reference)[1] if report_starts and not second else {}
        solution = nddo.scf(system, reference, start, second)
    else:
        solution, log = nddo.lowest(system, reference)
        if second:
            log = {}
    change = solution.total - entry["energy_electronvolt"]["total"]
    if not abs(change) <= 1e-6:
        raise nddo.NotConverged(f"another solution, {change:+.3e} eV")
    return system, solution, log


def again(task):
    """Everything at the stored positions, in the stored solution."""
    row, entry = task
    reference = entry["reference"]
    try:
        system, solution, log = at_stored_solution(entry, report_starts=True)
        out = nddo.report(system, solution, reference)
        out["starts_at_the_minimum_electronvolt"] = log
        if "occupied_orbitals" in entry:
            out["occupied_orbitals"] = occupied(system.m, solution, reference)
        return key_of(row), out
    except (nddo.NotConverged, FloatingPointError, np.linalg.LinAlgError) as error:
        return key_of(row), f"failed: {error}"


def fixed_density_entry(task):
    key, entry = task
    try:
        system, solution, _ = at_stored_solution(entry)
        m = system.m
        na, nb = m.occupied
        c = solution.orbitals[0][m.keep]
        closed = c[:, :nb] @ c[:, :nb].T
        opened = c[:, nb:na] @ c[:, nb:na].T
        half = closed + 0.5 * opened
        cut = np.ix_(m.keep, m.keep)

        def triangle(matrix):
            return [row[:i + 1].tolist() for i, row in enumerate(matrix)]

        def pack(a, b):
            return {"alpha": triangle(a)} if np.array_equal(a, b) else {"alpha": triangle(a), "beta": triangle(b)}

        def evaluate(a, b, counts):
            a, b = (a + a.T) * 0.5, (b + b.T) * 0.5
            pa, pb = (np.zeros_like(system.h) for _ in range(2))
            pa[cut], pb[cut] = a, b
            # Orthogonal orbitals and at most K diagonal terms, allowing for both products and the trace.
            trace_limit = 100 * np.finfo(c.dtype).eps * len(m.keep)
            for density, count in zip((pa, pb), counts):
                if not abs(np.trace(density) - count) <= trace_limit:
                    raise ValueError(f"density trace {np.trace(density)} != {count}")
            fa, fb = [system.h + g for g in system.two_electron(pa, pb)]
            return {"density": pack(a, b), "fock_electronvolt": pack(fa[cut], fb[cut]),
                    "electronic_energy_electronvolt": system.electronic(pa, pb)}

        count = (na + nb) / 2
        he = evaluate(half, half, (count, count))
        determinant = evaluate(closed + opened, closed, (na, nb))
        correction = nddo.half_electron_correction(system, nddo.spread(m, c[:, nb:na]))
        total = he["electronic_energy_electronvolt"] + correction + system.repulsion
        if not abs(total - solution.total) <= 1e-8:
            raise ValueError(f"half-electron total {total} != {solution.total} eV")
        return key, {"half_electron": he, "determinant": determinant, "core_repulsion_electronvolt": system.repulsion,
                     "half_electron_correction_electronvolt": correction}
    except (nddo.NotConverged, FloatingPointError, np.linalg.LinAlgError, ValueError) as error:
        return key, str(error)


def write_fixed_densities(path, jobs, hashes):
    raw = FIXTURE.read_bytes()
    fixture = json.loads(raw)
    if fixture["parameter_sha256"] != hashes:
        raise SystemExit("fixed-density inputs use different parameter files; nothing is written")
    tasks = [(key, entry) for key, entry in fixture["species"].items() if entry["reference"] == "half-electron"]
    if len(tasks) != 42:
        raise SystemExit(f"expected 42 half-electron entries, found {len(tasks)}; nothing is written")
    with Pool(jobs) as pool:
        results = dict(pool.map(fixed_density_entry, tasks))
    bad = [f"{key}: {out}" for key, out in results.items() if isinstance(out, str)]
    if bad:
        raise SystemExit("\n".join(bad) + "\nnothing is written")
    document = {"schema": {"name": "mahoqc-nddo-fixed-densities", "version": 1},
                "program": "tools/reference/nddo_cases.py with nddo_reference.py", "date": datetime.date.today().isoformat(),
                "parameter_sha256": hashes, "fixture_sha256": hashlib.sha256(raw).hexdigest(), "species": results}
    text = re.sub(r"\[[^\[\]{}]*\]", lambda m: re.sub(r"\s+", " ", m[0]), json.dumps(document, indent=1, allow_nan=False))
    with path.open("x") as output:
        output.write(text + "\n")
    return 0


def derived(row):
    """M7, with h_pp = 0.70 eV for N."""
    e = nddo.historical()[row["formula"]]
    what = row["observable"]
    if what == "u_s":
        return e.u[0] + (nddo.TABLE_IV[row["formula"]][0] - e.energy) / 2
    return e.rho[int(what[-1])]


def observed(row, entry):
    if row["observable"] == "heat_of_formation":
        return entry["heat_of_formation_kilocalorie_per_mole"]
    x = np.array(entry["positions_angstrom"])
    return float(np.linalg.norm(x[1] - x[0]))


def table(rows, species):
    """Rows of text, and {(method, status): [met, all]}."""
    counts, lines, good = {}, [], True
    for row in rows:
        if row["test"] == "M7":
            value = derived(row)
        elif key_of(row) in species:
            value = observed(row, species[key_of(row)])
        else:
            continue
        digits = len(row["printed"].split(".")[1]) + (0 if row["test"] == "M7" else 1)
        if row["test"] != "M7" and not is_named(row, species[key_of(row)]):
            raise SystemExit(f"{row['id']}: the stored geometry is not that of {row['isomer']}")
        met = abs(Decimal(repr(value)) - Decimal(row["printed"])) <= Decimal(row["limit"])
        count = counts.setdefault((row["method"], row["status"]), [0, 0])
        count[0] += met
        count[1] += 1
        good &= met or row["status"] != "required"
        lines.append(f"{row['id']}  {row['status']:10}  {row['formula']:8} {row['isomer']:32} {row['reference']:13} {value:12.{digits + 1}f} "
                     f"{row['printed']:>11}  {value - float(row['printed']):+9.4f}  {'met' if met else 'MISSED'}")
    return lines, counts, good


def main(arguments):
    parser = argparse.ArgumentParser(prog="nddo_cases", description=__doc__.split("\n", 1)[0])
    parser.add_argument("--status", nargs="+", default=[], choices=("required", "diagnostic", "holdout"))
    parser.add_argument("--only", nargs="+", default=[])
    parser.add_argument("--at-stored-geometries", action="store_true")
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--output", type=Path, default=FIXTURE)
    parser.add_argument("--print", action="store_true")
    parser.add_argument("--fixed-densities", type=Path, metavar="FILE")
    options = parser.parse_args(arguments)
    hashes = {m: nddo.parameters(m)[1] for m in METHODS}
    if options.fixed_densities is not None:
        if options.status or options.only or options.at_stored_geometries or options.print or options.output != FIXTURE:
            parser.error("--fixed-densities is a separate mode (only --jobs applies)")
        if options.fixed_densities.exists():
            parser.error("--fixed-densities requires a new output file")
        return write_fixed_densities(options.fixed_densities, options.jobs, hashes)
    lines = [line for line in CASES.read_text(encoding="ascii").splitlines() if not line.startswith("#")]
    rows = [row for row in csv.DictReader(lines, delimiter="\t") if row["method"].lower() in METHODS]
    wanted = [r for r in rows if r["status"] in options.status or r["id"] in options.only]
    stored = options.at_stored_geometries
    if stored and not wanted:
        wanted = rows
    if not wanted and not options.print:
        parser.error("nothing to do")
    old = json.loads(options.output.read_text()) if options.output.exists() else {"species": {}}
    species = old["species"]
    by_key = {key_of(row): row for row in rows if row["test"] != "M7"}
    chosen_keys = {key_of(row) for row in wanted if row["test"] != "M7"}
    if chosen_keys:
        left = [key for key in species if key not in chosen_keys and old["parameter_sha256"][key.split(" | ")[0].lower()] != hashes[key.split(" | ")[0].lower()]]
        if left:
            parser.error(f"a parameter file has changed and {len(left)} entries of its method are not selected; use --at-stored-geometries for all")
    done = 0
    if stored:
        with Pool(options.jobs) as pool:
            tasks = [(by_key[key], species[key]) for key in sorted(chosen_keys & species.keys(), key=lambda k: -len(species[k]["symbols"]))]
            results = dict(pool.imap_unordered(again, tasks))
        bad = [f"{key}: {out}" for key, out in results.items() if isinstance(out, str)]
        if bad:
            print("\n".join(bad), "\nnothing is written")
            return 1
        name = "heat_of_formation_kilocalorie_per_mole"
        for key, out in results.items():
            entry = species[key]
            shift = out[name] - entry[name]                        # other atomic heats, the same for every start structure
            entry.setdefault("geometry_parameter_sha256", old["parameter_sha256"][entry["method"]])
            entry.update(out)
            entry["heats_of_all_start_structures"] = {start: heat if isinstance(heat, str) else round(heat + shift, 4)
                                                      for start, heat in entry["heats_of_all_start_structures"].items()}
            done += 1
    elif chosen_keys:
        tasks = {(key_of(row), name): (row, name, *structure) for row in wanted if row["test"] != "M7" for name, structure in structures(row).items()}
        results = {}
        with Pool(options.jobs) as pool:
            for key, name, out in pool.imap_unordered(calculate, sorted(tasks.values(), key=lambda t: -len(t[2]))):
                results.setdefault(key, {})[name] = out
                if isinstance(out, str):
                    print(f"{key}: {name}: {out}", flush=True)
        for key, found in results.items():
            done += 1
            good = {name: out for name, out in found.items() if not isinstance(out, str) and is_named(by_key[key], out)}
            if not good:
                species.pop(key, None)
                continue
            best = min(good, key=lambda name: good[name]["energy_electronvolt"]["total"])
            species[key] = {"cases": [row["id"] for row in rows if key_of(row) == key], "start_structure": best, **good[best],
                            "heats_of_all_start_structures": {name: out if isinstance(out, str) else round(out["heat_of_formation_kilocalorie_per_mole"], 4)
                                                              for name, out in found.items()},
                            "geometry_parameter_sha256": hashes[by_key[key]["method"].lower()]}
    if done:
        document = {"schema": {"name": "mahoqc-nddo-reference", "version": 1},
                    "program": "tools/reference/nddo_cases.py with nddo_reference.py", "date": datetime.date.today().isoformat(),
                    "parameter_sha256": hashes,
                    "constants": {"bohr_angstrom": "0.529167", "hartree_electronvolt": "27.21", "electronvolt_per_hartree_of_results": "27.211386245981",
                                  "kilocalorie_per_mole_per_electronvolt": "N_A e / 4184, exact SI"},
                    "derived_parameters": {m: {e.symbol: {"h_pp_electronvolt": e.h_pp, "d1_d2_angstrom": [e.d1, e.d2],
                                                          "rho_angstrom": e.rho[:1] if e.s_only else e.rho, "atom_energy_electronvolt": e.energy}
                                               for e in nddo.parameters(m)[0].values()} for m in METHODS},
                    "species": {key_of(r): species[key_of(r)] for r in rows if key_of(r) in species}}
        options.output.parent.mkdir(parents=True, exist_ok=True)
        text = re.sub(r"\[[^\[\]{}]*\]", lambda m: re.sub(r"\s+", " ", m[0]), json.dumps(document, indent=1))  # innermost lists on one line
        options.output.write_text(text + "\n")
    chosen = rows if options.print else wanted
    lines, counts, good = table(chosen, species)
    replay = options.print or stored
    replay_note = "Replay with the present parameter files, not a holdout result (frozen: 36 of 41 in docs/verification/nddo.md)."
    if replay:
        print(replay_note)
    print("\n".join(lines))
    for (method, status), (met, number) in sorted(counts.items()):
        print(f"{method} {status}: {met} of {number} met" + (" (replay)" if replay else ""))
    if replay:
        print(replay_note)
    missing = [r["id"] for r in chosen if r["test"] != "M7" and key_of(r) not in species]
    print("no result:", *(missing or ["none"]))
    return 0 if good and not missing else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
