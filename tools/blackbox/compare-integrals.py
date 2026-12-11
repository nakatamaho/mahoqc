#!/usr/bin/env python3
"""Black-box comparison of the MahoQC M2 integrals with PySCF.

Plan: docs/verification/integrals.md, "Black-box comparison". Rules:
SOURCE_INDEPENDENCE.md, "Black-Box Numerical Validation", and AGENTS.md,
"Black-box external validation".

PySCF is used only as an executable black box, through its documented user
interface: the user-guide page "Molecular structure"
(https://pyscf.org/user/gto.html) and the generated API reference of
pyscf.gto (https://pyscf.org/pyscf_api_docs/pyscf.gto.html), read for
statements about the interface only. Its source code, package internals,
and the "[source]" links of the API pages are not read.

Inputs. For each regression case of regressions/M000002 the tool runs
mahoqc-integrals in binary64 and PySCF with

- the geometry read by this tool from regressions/molecules/<file>.xyz
  (angstrom), compared with the geometry echoed by MahoQC, converted to bohr
  with the CODATA 2022 Bohr radius and given to PySCF with unit='Bohr';
- the same exponents and contraction coefficients: for an imported set, the
  BSE file of the repository (modules/basis/data/bse/), whose SHA-256 must
  equal the value pinned in its <stem>.provenance.json and the value in the
  MahoQC output; for an inline basis, the shells of the input. They are
  expanded into one shell per coefficient column as in docs/design/basis.md,
  "Shells from basis-set data", and passed to PySCF as NWChem text through
  gto.basis.parse();
- Cartesian functions (Mole attribute cart=True) for MahoQC's "cartesian"
  arrays and spherical functions (cart=False) for "spherical"; the function
  counts are checked.

Cartesian normalization. The API reference (Mole.cart2sph_coeff) states
that PySCF's Cartesian functions are normalized only for s and p shells;
MahoQC normalizes every function (GBS-EQ-008, GBS-EQ-018). The Cartesian
PySCF arrays are rescaled by their own overlap diagonal D,
A -> D^{-1/2} A D^{-1/2}; the effect of the rescaling on the thresholds is
included below.

Checks (all in binary64; eps = 2^-52, which is 2 varepsilon_53 in the
notation of docs/formulation/notation.md):

1. Symmetry. max |A - A^T| of S, T, V and the largest deviation from the
   8-fold permutation symmetry of the repulsion tensor, on both sides.
2. Elementwise. One signed permutation of the PySCF functions is
   established (below), applied to all four arrays, and every element is
   compared with MahoQC's.
3. Per-array spectral invariants: sorted eigenvalues, trace and Frobenius
   norm of S, T, V and of the K^2 x K^2 matrix M[(mu nu),(lambda kappa)].
4. Joint invariants: the generalized eigenvalues of the pencils (T, S),
   (V, S), (T + V, S), and (M, S (x) S). They are invariant under any
   nonsingular change of basis C, applied as C^T A C to the one-electron
   matrices and as (C (x) C)^T M (C (x) C) to the repulsion matrix, so they
   tie all arrays to one common basis and are also unchanged by a change of
   the contraction that spans the same space.

Signed permutation. PySCF's user guide ("Ordering of basis functions")
states the order: atoms, then angular momentum, then shells, then
components; Cartesian components in the order xx, xy, xz, yy, yz, zz (code
given there); spherical components m = -l, ..., l, except p, which is
px, py, pz. The shell order (atom, then l, then input order) is taken from
this statement. The component permutation and the phases within a shell
are not read from documentation: they are determined by matching, with the
overlap and kinetic-energy matrices only, on a calibration system run by
both programs (three atoms at a generic, symmetry-free geometry, one s shell
and one shell of angular momentum l on each). The tool reports whether the
matched order equals the documented order. In each case the overall sign
of each shell is then fixed with S and T where they determine it, and each
shell is verified: if its rows of S and T do not agree within the elementwise
threshold, the shell is reported and its functions are left out of the
elementwise comparison.

Thresholds (pass/fail). b is the binary64 element tolerance of the array in
the case's comparison.json (the bound of docs/verification/integrals.md,
"Tolerances", for the largest element). Assumptions: (i) b bounds every
element of MahoQC's array; (ii) PySCF's element error is at most b for
normalized functions, and at most b in its raw (unrescaled) Cartesian array
- the larger of the two readings is used, since PySCF's accuracy is not
documented. Then the threshold of a PySCF-rescaled element with factors
f_i = D_ii^{-1/2} is

    tau_ij = b + b max(1, f_i f_j) + |A_ij| sum_k (b_S max(1, f_k^2) / 2 + 2 eps)

(sum over the two indices; four for the repulsion tensor; b_S the overlap
tolerance; the first-order effect of the error of D and a rounding model of
the rescaling). For spherical arrays tau = 2b. The norm-wise checks use
||dA||_F <= ||tau||_F (Weyl for the sorted eigenvalues and the Frobenius
norm), the trace sum_i tau_ii, and the pencils the first-order bound
|d lambda| <= (||dA||_2 + |lambda| ||dS||_2) / lambda_min(S) (for the
repulsion pencil, lambda_min(S)^2 and ||d(S (x) S)||_2 <= 2 ||S||_2 ||dS||_2
+ ||dS||_2^2). To each, a rounding model for the eigensolvers and sums is
added: (2n + 4) eps times the scale of the quantity. This is a model of
order of magnitude (LAPACK's backward error has an unspecified modest
constant), not a proven bound.

Agreement level (reported separately from pass/fail). Each difference is
also given in units of eps times a scale: elementwise, max |A^M|; spectral,
||A^M||_F; pencils, (||A||_2 + |lambda|_max ||S||_2) / lambda_min(S). A level
of at most ROUNDING_LEVEL = 100 (fixed before the elementwise comparison was
first run, and not adjusted) is flagged "rounding"; a result above that but
within the threshold is flagged "unexplained"; a result above the threshold
is a disagreement.

PySCF's own basis library (sto-3g, 6-31g, cc-pvdz) is used as an additional
check through the pencil eigenvalues only (they do not depend on the
contraction within the same span); it is reported, not part of pass/fail.

--oracle-check compares both programs, for the s-only cases, with the exact
s-type oracle of tools/reference/integral_oracles/exact.py (oracle 1 of
docs/verification/integrals.md), run by a separate Python with SymPy and
mpmath through tools/blackbox/s-type-oracle.py; MahoQC must be within b of
it. --sensitivity adds a single-element error to MahoQC's arrays and reports
the smallest error that fails a check and the smallest that leaves the
rounding level.

BLAS and OpenMP run with one thread unless OMP_NUM_THREADS,
OPENBLAS_NUM_THREADS, or MKL_NUM_THREADS is set.

This tool is not part of ctest: PySCF is not a dependency of MahoQC. Run it
with a Python that has PySCF and NumPy, for example

    <pyscf-venv>/bin/python -I tools/blackbox/compare-integrals.py \\
        --mahoqc build/dev/bin/mahoqc-integrals

Exit status: 0 if every check agrees within its threshold, 1 if a check
does not, 2 on a tool error.
"""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
import os
import platform
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


class ToolError(Exception):
    pass


class NotPositiveDefinite(Exception):
    pass


# The arrays are small; on a loaded host multithreaded BLAS and OpenMP are
# slower by orders of magnitude (eigvalsh of order 576: 3 s instead of 0.03 s).
# One thread unless the caller sets these variables.
for _variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_variable, "1")

try:
    import numpy
except ImportError as error:  # guarded: exit 2 with a message, not a traceback
    print(f"compare-integrals: NumPy is required ({error})", file=sys.stderr)
    sys.exit(2)

REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
CASE_DIRECTORY = REPOSITORY_ROOT / "regressions" / "M000002"
BSE_DIRECTORY = REPOSITORY_ROOT / "modules" / "basis" / "data" / "bse"
DEFAULT_EXECUTABLE = REPOSITORY_ROOT / "build" / "dev" / "bin" / "mahoqc-integrals"
ORACLE_HELPER = Path(__file__).resolve().parent / "s-type-oracle.py"

# The cases of regressions/M000002 that this tool runs by default, in table
# order of docs/verification/integrals.md, "Regression cases and samples".
DEFAULT_CASES = [
    "integrals-h2-sto3g",
    "integrals-water-sto3g",
    "integrals-water-631g",
    "integrals-water-ccpvdz",
    "integrals-h-s-analytic",
    "integrals-h2-inline-d",
    "integrals-h2-inline-f",
    "integrals-h-inline-l6",
    "integrals-znh-sto3g",
]
DEFAULT_SENSITIVITY_CASES = [
    "integrals-water-sto3g",
    "integrals-water-ccpvdz",
    "integrals-h2-inline-f",
    "integrals-h-inline-l6",
]

# CODATA 2022 Bohr radius in angstrom: bohr_radius = 5.29177210544e-11 m of
# docs/design/units-and-constants.md divided by 1e-10 m. This value must match
# that document; it is repeated here because this tool is outside MahoQC.
BOHR_RADIUS_IN_ANGSTROM = 0.529177210544

QUANTITIES = ["overlap", "kinetic_energy", "nuclear_attraction", "electron_repulsion"]
SHORT = {"overlap": "S", "kinetic_energy": "T", "nuclear_attraction": "V", "electron_repulsion": "ERI"}
SHELL_LETTERS = "SPDFGHIK"
EPS = 2.0 ** -52  # = 2 varepsilon_53 (docs/formulation/notation.md)
ROUNDING_LEVEL = 100.0  # fixed in advance; see the module docstring

ELEMENT_SYMBOLS = [
    None, "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne",
    "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca",
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr",
    "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn",
    "Sb", "Te", "I", "Xe",
]

# Calibration system (bohr): generic positions without symmetry.
CALIBRATION_POSITIONS = [(0.0, 0.0, 0.0), (1.1, 0.6, 0.35), (-0.45, 0.95, 0.8)]
CALIBRATION_S_EXPONENT = "0.5"
CALIBRATION_L_EXPONENT = "0.8"
# Identification tolerances of the calibration (relative to the largest
# feature): a match must reproduce the features to IDENTIFY_MATCH, and the
# second-best candidate must be worse than IDENTIFY_SEPARATION. They separate
# "equal up to rounding" from "a different function" and are not accuracy
# claims.
IDENTIFY_MATCH = 1e-10
IDENTIFY_SEPARATION = 1e-4


def sha256_of(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_json(path: Path, what: str):
    try:
        return json.loads(path.read_text())
    except OSError as error:
        raise ToolError(f"cannot read {what} {path}: {error}") from error
    except json.JSONDecodeError as error:
        raise ToolError(f"{what} {path} is not JSON: {error}") from error


def element_number(symbol: str) -> int:
    if symbol not in ELEMENT_SYMBOLS[1:]:
        raise ToolError(f"element {symbol!r} is not in the tool's table (Z <= {len(ELEMENT_SYMBOLS) - 1})")
    return ELEMENT_SYMBOLS.index(symbol)


def components(kind: str, l: int) -> int:
    return (l + 1) * (l + 2) // 2 if kind == "cartesian" else 2 * l + 1


# ---------------------------------------------------------------------------
# MahoQC side


def run_mahoqc_document(executable: Path, document: dict, run_dir: Path, label: str) -> dict:
    document = json.loads(json.dumps(document))
    document.setdefault("numerics", {})["scalar_type"] = "binary64"
    document["output"] = {"prefix": "run", "inline_limit": 0}
    input_path = run_dir / "input.json"
    input_path.write_text(json.dumps(document, indent=2) + "\n")
    try:
        completed = subprocess.run([str(executable), str(input_path)], capture_output=True, text=True, check=False)
    except OSError as error:
        raise ToolError(f"{label}: cannot run {executable}: {error}") from error
    if completed.returncode != 0:
        raise ToolError(f"{label}: mahoqc-integrals failed ({completed.returncode}): {completed.stderr.strip()}")
    try:
        output = json.loads(completed.stdout)
    except json.JSONDecodeError as error:
        raise ToolError(f"{label}: mahoqc-integrals wrote no JSON on standard output: {error}") from error
    if output.get("status") != "success":
        raise ToolError(f"{label}: mahoqc-integrals status {output.get('status')}: {output.get('error')}")
    return output


def read_side_car(description: dict, run_dir: Path) -> numpy.ndarray:
    if description.get("element_type") != "binary64" or description.get("complex"):
        raise ToolError(f"unexpected element type in {description}")
    path = run_dir / description["file"]
    if sha256_of(path) != description["sha256"]:
        raise ToolError(f"checksum mismatch: {path}")
    shape = tuple(description["shape"])
    data = numpy.fromfile(path, dtype="<f8")
    if data.size != math.prod(shape):
        raise ToolError(f"size mismatch: {path}")
    # docs/design/side-car-format.md: first index varies fastest.
    return data.reshape(shape, order="F")


def mahoqc_arrays(output: dict, kind: str, run_dir: Path) -> dict:
    return {q: read_side_car(output["results"][kind][q], run_dir) for q in QUANTITIES}


def read_xyz(path: Path) -> list[tuple[str, tuple[str, str, str]]]:
    """Atoms of an XYZ file: count, comment, then 'symbol x y z' (angstrom)."""
    try:
        lines = path.read_text().splitlines()
    except OSError as error:
        raise ToolError(f"cannot read {path}: {error}") from error
    try:
        count = int(lines[0].split()[0])
        atoms = []
        for line in lines[2:2 + count]:
            fields = line.split()
            atoms.append((fields[0], (fields[1], fields[2], fields[3])))
    except (IndexError, ValueError) as error:
        raise ToolError(f"malformed XYZ file {path}") from error
    if len(atoms) != count:
        raise ToolError(f"{path}: {count} atoms announced, {len(atoms)} found")
    return atoms


def case_geometry(case: str, output: dict, case_directory: Path = CASE_DIRECTORY) -> tuple[list, dict]:
    """Atoms in bohr, read independently from the XYZ file, checked against the echo."""
    case_input = read_json(case_directory / case / "input.json", "case input")
    geometry = case_input["system"]["geometry"]
    echo = output["input"]["system"]["geometry"]
    record = {}
    if "file" in geometry:
        path = (case_directory / case / geometry["file"]).resolve()
        xyz = read_xyz(path)
        record["source"] = str(path.relative_to(REPOSITORY_ROOT))
        if echo.get("unit") != "angstrom" or len(echo["atoms"]) != len(xyz):
            record["echo_matches"] = False
        else:
            record["echo_matches"] = all(
                a["element"] == symbol and all(float(p) == float(t) for p, t in zip(a["position"], text))
                for a, (symbol, text) in zip(echo["atoms"], xyz))
        atoms = [(symbol, tuple(float(t) / BOHR_RADIUS_IN_ANGSTROM for t in text)) for symbol, text in xyz]
    else:
        unit = geometry.get("unit", "angstrom")
        if unit not in ("angstrom", "bohr"):
            raise ToolError(f"{case}: unknown geometry unit {unit}")
        factor = 1.0 / BOHR_RADIUS_IN_ANGSTROM if unit == "angstrom" else 1.0
        record["source"] = "inline geometry of the case input"
        record["echo_matches"] = geometry["atoms"] == echo["atoms"]
        atoms = [(a["element"], tuple(float(c) * factor for c in a["position"])) for a in geometry["atoms"]]
    for symbol, _ in atoms:
        element_number(symbol)
    return atoms, record


def is_zero_text(text: str) -> bool:
    return float(text) == 0.0


def shells_from_bse(output: dict, atoms) -> tuple[list[dict], dict]:
    """Shells of a named basis from the repository's BSE file.

    The file's SHA-256 must equal the pinned value of <stem>.provenance.json
    and the value in the MahoQC output. Expansion as docs/design/basis.md,
    "Shells from basis-set data": one shell per coefficient column; an entry
    with several angular momenta pairs them with its columns; primitives with
    a zero coefficient are omitted.
    """
    records = [r for r in output["provenance"]["data_files"] if r["kind"] == "basis_set"]
    if len(records) != 1:
        raise ToolError("expected exactly one basis-set data file in the provenance")
    record = records[0]
    path = BSE_DIRECTORY / record["file"]
    stem = record["file"][:-len(".json")] if record["file"].endswith(".json") else record["file"]
    pinned = read_json(BSE_DIRECTORY / f"{stem}.provenance.json", "basis provenance record")["sha256"]
    actual = sha256_of(path)
    used = Path(output["run"]["data_directory"]["path"]) / record["file"]
    checks = {"repository_file": str(path.relative_to(REPOSITORY_ROOT)), "pinned_sha256": pinned,
              "repository_file_matches_pinned": actual == pinned,
              "mahoqc_output_matches_pinned": record["sha256"] == pinned,
              "file_read_by_mahoqc_matches_pinned": used.is_file() and sha256_of(used) == pinned}
    if not all(v for k, v in checks.items() if k.endswith("pinned")):
        raise ToolError(f"basis data SHA-256 check failed: {checks}")
    data = read_json(path, "basis data")
    shells = []
    for index, (element, _) in enumerate(atoms):
        z = str(element_number(element))
        if z not in data["elements"]:
            raise ToolError(f"element {element} is missing from {path.name}")
        for entry in data["elements"][z]["electron_shells"]:
            momenta = entry["angular_momentum"]
            columns = entry["coefficients"]
            if len(momenta) == 1:
                pairs = [(momenta[0], column) for column in columns]
            elif len(momenta) == len(columns):
                pairs = list(zip(momenta, columns))
            else:
                raise ToolError("malformed basis entry")
            for l, column in pairs:
                primitives = [(e, c) for e, c in zip(entry["exponents"], column) if not is_zero_text(c)]
                shells.append({"atom": index, "angular_momentum": l, "primitives": primitives})
    checks.update({"file": record["file"], "bse_name": record.get("bse_name"), "bse_version": record.get("bse_version")})
    return shells, checks


def shells_from_input(output: dict) -> list[dict]:
    shells = []
    for shell in output["input"]["basis"]["shells"]:
        primitives = [(str(e), str(c)) for e, c in zip(shell["exponents"], shell["coefficients"])
                      if not is_zero_text(str(c))]
        shells.append({"atom": shell["atom"], "angular_momentum": shell["angular_momentum"],
                       "primitives": primitives})
    return shells


def check_shells(shells: list[dict], output: dict) -> None:
    expected = [(s["atom"], s["angular_momentum"], s["primitive_count"]) for s in output["results"]["basis"]["shells"]]
    given = [(s["atom"], s["angular_momentum"], len(s["primitives"])) for s in shells]
    if expected != given:
        raise ToolError(f"shell list differs from results.basis.shells: {given} vs {expected}")


# ---------------------------------------------------------------------------
# PySCF side (documented user interface only)


def pyscf_molecule(atoms, basis, cartesian: bool, charge: int, multiplicity: int):
    from pyscf import gto

    labelled = [[f"{element}{index + 1}", position] for index, (element, position) in enumerate(atoms)]
    molecule = gto.M(atom=labelled, unit="Bohr", basis=basis, cart=cartesian, charge=charge,
                     spin=multiplicity - 1, verbose=0)
    for index, (element, _) in enumerate(atoms):
        if molecule.atom_pure_symbol(index) != element:
            raise ToolError("PySCF did not recognize the atom labels")
    return molecule


def nwchem_basis(atoms, shells) -> dict:
    """Per-atom basis dictionary from MahoQC shells, through gto.basis.parse."""
    from pyscf import gto

    basis = {}
    for index, (element, _) in enumerate(atoms):
        lines = []
        for shell in shells:
            if shell["atom"] != index:
                continue
            lines.append(f"{element}    {SHELL_LETTERS[shell['angular_momentum']]}")
            for exponent, coefficient in shell["primitives"]:
                lines.append(f"      {exponent}    {coefficient}")
        if lines:
            basis[f"{element}{index + 1}"] = gto.basis.parse("\n".join(lines) + "\n")
    return basis


def pyscf_raw_arrays(molecule) -> dict:
    k = molecule.nao_nr()
    return {
        "overlap": molecule.intor("int1e_ovlp"),
        "kinetic_energy": molecule.intor("int1e_kin"),
        "nuclear_attraction": molecule.intor("int1e_nuc"),
        "electron_repulsion": molecule.intor("int2e").reshape(k, k, k, k),
    }


def rescale(arrays: dict) -> tuple[dict, numpy.ndarray]:
    """D^{-1/2} A D^{-1/2} with D the diagonal of the overlap matrix; returns f = D^{-1/2}."""
    diagonal = numpy.diag(arrays["overlap"]).copy()
    if numpy.any(diagonal <= 0):
        raise ToolError("PySCF overlap diagonal is not positive")
    f = 1.0 / numpy.sqrt(diagonal)
    out = {}
    for name in ("overlap", "kinetic_energy", "nuclear_attraction"):
        out[name] = arrays[name] * f[:, None] * f[None, :]
    out["electron_repulsion"] = numpy.einsum("ijkl,i,j,k,l->ijkl", arrays["electron_repulsion"], f, f, f, f)
    return out, f


def pyscf_case_arrays(atoms, basis, kind, system, expected_count):
    molecule = pyscf_molecule(atoms, basis, kind == "cartesian", system["charge"], system["multiplicity"])
    if molecule.nao_nr() != expected_count:
        raise ToolError(f"{kind}: PySCF has {molecule.nao_nr()} functions, MahoQC {expected_count}")
    raw = pyscf_raw_arrays(molecule)
    if kind == "cartesian":
        arrays, f = rescale(raw)
    else:
        arrays, f = raw, numpy.ones(expected_count)
    return raw, arrays, f


# ---------------------------------------------------------------------------
# Signed permutation


def pyscf_shell_offsets(shells: list[dict], kind: str) -> list[int]:
    """First PySCF function of each shell: atoms, then l, then input order (user guide)."""
    offsets = [0] * len(shells)
    position = 0
    for atom in sorted({s["atom"] for s in shells}):
        indices = [i for i, s in enumerate(shells) if s["atom"] == atom]
        for i in sorted(indices, key=lambda i: (shells[i]["angular_momentum"], i)):
            offsets[i] = position
            position += components(kind, shells[i]["angular_momentum"])
    return offsets


def documented_component_order(kind: str, l: int) -> list[int]:
    """PySCF component index of each MahoQC component, from the two documented orders.

    MahoQC: Cartesian GBS-EQ-003 (decreasing a_x, then a_y); spherical m = l, ..., -l
    (docs/formulation/basis/gaussian-basis.md). PySCF (user guide): Cartesian
    xx, xy, xz, yy, yz, zz order (the same rule); spherical m = -l, ..., l, p as x, y, z.
    """
    n = components(kind, l)
    if kind == "cartesian":
        return list(range(n))
    if l == 1:
        return [0, 2, 1]  # MahoQC x, z, y -> PySCF x, y, z
    return [2 * l - k for k in range(n)]  # MahoQC component k has m = l - k; PySCF index m + l


def calibrate(executable: Path, kind: str, l: int, work: Path) -> dict:
    """Signed permutation of one shell of angular momentum l, matched with S and T only."""
    n = components(kind, l)
    atoms = [("H", p) for p in CALIBRATION_POSITIONS]
    shells = []
    for index in range(len(atoms)):
        shells.append({"atom": index, "angular_momentum": 0, "primitives": [(CALIBRATION_S_EXPONENT, "1")]})
        shells.append({"atom": index, "angular_momentum": l, "primitives": [(CALIBRATION_L_EXPONENT, "1")]})
    document = {
        "schema": {"name": "mahoqc-input", "version": 1},
        "system": {"geometry": {"unit": "bohr", "atoms": [{"element": e, "position": list(p)} for e, p in atoms]},
                   "charge": 0, "multiplicity": 2},
        "basis": {"shells": [{"atom": s["atom"], "angular_momentum": s["angular_momentum"],
                              "exponents": [s["primitives"][0][0]], "coefficients": [s["primitives"][0][1]]}
                             for s in shells], "functions": kind},
    }
    run_dir = work / f"calibration-{kind}-l{l}"
    run_dir.mkdir(parents=True)
    output = run_mahoqc_document(executable, document, run_dir, f"calibration {kind} l={l}")
    mahoqc = mahoqc_arrays(output, kind, run_dir)
    _, pyscf, _ = pyscf_case_arrays(atoms, nwchem_basis(atoms, shells), kind,
                                    {"charge": 0, "multiplicity": 2}, len(atoms) * (1 + n))
    # MahoQC: atom blocks [s, l]; PySCF: atoms, then l -> the same block order here.
    block = 1 + n
    s_functions = [a * block for a in range(len(atoms))]
    for a in s_functions:
        for b in s_functions:
            if numpy.sign(mahoqc["overlap"][a, b]) != numpy.sign(pyscf["overlap"][a, b]):
                raise ToolError(f"calibration {kind} l={l}: s functions differ in sign")
    order, signs = None, None
    for atom in range(len(atoms)):
        others = [s for s in s_functions if s != atom * block]

        def features(arrays, i):
            return numpy.array([arrays[q][i, s] for q in ("overlap", "kinetic_energy") for s in others])

        m_features = [features(mahoqc, atom * block + 1 + i) for i in range(n)]
        p_features = [features(pyscf, atom * block + 1 + j) for j in range(n)]
        scale = max(float(numpy.max(numpy.abs(v))) for v in m_features)
        atom_order, atom_signs = [], []
        for i in range(n):
            candidates = sorted((float(numpy.max(numpy.abs(m_features[i] - s * p_features[j]))), j, s)
                                for j in range(n) for s in (1, -1))
            best, second = candidates[0], candidates[1]
            if best[0] > IDENTIFY_MATCH * scale or second[0] < IDENTIFY_SEPARATION * scale:
                raise ToolError(f"calibration {kind} l={l}: component {i} not identified "
                                f"(best {best[0]:.2e}, second {second[0]:.2e}, scale {scale:.2e})")
            atom_order.append(best[1])
            atom_signs.append(best[2])
        if sorted(atom_order) != list(range(n)):
            raise ToolError(f"calibration {kind} l={l}: matching is not a permutation")
        if order is None:
            order, signs = atom_order, atom_signs
        elif (order, signs) != (atom_order, atom_signs):
            raise ToolError(f"calibration {kind} l={l}: the atoms give different permutations")
    # Verify the whole S and T of the calibration system under the map.
    perm, sign = [], []
    for atom in range(len(atoms)):
        perm.append(atom * block)
        sign.append(1)
        perm.extend(atom * block + 1 + j for j in order)
        sign.extend(signs)
    perm, sign = numpy.array(perm), numpy.array(sign, dtype=float)
    for q in ("overlap", "kinetic_energy"):
        mapped = sign[:, None] * sign[None, :] * pyscf[q][numpy.ix_(perm, perm)]
        if numpy.max(numpy.abs(mapped - mahoqc[q])) > IDENTIFY_MATCH * numpy.max(numpy.abs(mahoqc[q])):
            raise ToolError(f"calibration {kind} l={l}: {SHORT[q]} does not agree under the matched map")
    return {"order": order, "signs": signs,
            "documented_order_agrees": order == documented_component_order(kind, l)}


def signed_permutation(shells, kind, mahoqc_first, calibration):
    offsets = pyscf_shell_offsets(shells, kind)
    k = sum(components(kind, s["angular_momentum"]) for s in shells)
    perm = numpy.full(k, -1)
    sign = numpy.ones(k)
    for shell, first, offset in zip(shells, mahoqc_first, offsets):
        c = calibration[(kind, shell["angular_momentum"])]
        for i, (j, s) in enumerate(zip(c["order"], c["signs"])):
            perm[first + i] = offset + j
            sign[first + i] = s
    if sorted(perm.tolist()) != list(range(k)):
        raise ToolError("the signed permutation is not a permutation")
    return perm, sign


def apply_map(arrays: dict, perm, sign) -> dict:
    out = {}
    for q in ("overlap", "kinetic_energy", "nuclear_attraction"):
        out[q] = sign[:, None] * sign[None, :] * arrays[q][numpy.ix_(perm, perm)]
    e = arrays["electron_repulsion"][numpy.ix_(perm, perm, perm, perm)]
    out["electron_repulsion"] = numpy.einsum("ijkl,i,j,k,l->ijkl", e, sign, sign, sign, sign)
    return out


# ---------------------------------------------------------------------------
# Thresholds


def element_bounds(case: str, kind: str) -> dict:
    data = read_json(CASE_DIRECTORY / case / "comparison.json", "comparison file")
    bounds = {}
    for q in QUANTITIES:
        for entry in data.get("quantities", []):
            if entry.get("path") == f"results.{kind}.{q}":
                try:
                    bounds[q] = float(entry["tolerance"]["absolute"]["binary64"])
                except (KeyError, TypeError, ValueError) as error:
                    raise ToolError(f"{case}: no binary64 tolerance for results.{kind}.{q}") from error
        if q not in bounds:
            raise ToolError(f"{case}: comparison.json has no tolerance for results.{kind}.{q}")
    return bounds


def element_thresholds(arrays: dict, f, bounds: dict, rescaled: bool) -> dict:
    """tau of the module docstring for every element."""
    out = {}
    for q in QUANTITIES:
        b = bounds[q]
        a = numpy.abs(arrays[q])
        if not rescaled:
            out[q] = numpy.full(a.shape, 2.0 * b)
            continue
        rel = 0.5 * bounds["overlap"] * numpy.maximum(1.0, f * f) + 2.0 * EPS
        if a.ndim == 2:
            ff = f[:, None] * f[None, :]
            relsum = rel[:, None] + rel[None, :]
        else:
            ff = f[:, None, None, None] * f[None, :, None, None] * f[None, None, :, None] * f[None, None, None, :]
            relsum = (rel[:, None, None, None] + rel[None, :, None, None]
                      + rel[None, None, :, None] + rel[None, None, None, :])
        out[q] = b + b * numpy.maximum(1.0, ff) + a * relsum
    return out


def flag(level: float, difference: float, threshold: float) -> str:
    if not difference <= threshold:
        return "DISAGREE"
    return "rounding" if level <= ROUNDING_LEVEL else "unexplained"


def row(check: str, difference: float, threshold: float, scale: float, note: str = "") -> dict:
    level = difference / (EPS * scale) if scale > 0 else (0.0 if difference == 0 else math.inf)
    return {"check": check, "difference": float(difference), "threshold": float(threshold),
            "level": float(level), "flag": flag(level, difference, threshold), "note": note}


# ---------------------------------------------------------------------------
# Checks


def as_matrix(array: numpy.ndarray) -> numpy.ndarray:
    if array.ndim == 2:
        return array
    k = array.shape[0]
    return array.reshape(k * k, k * k)  # rows (mu nu), columns (lambda kappa)


ERI_PERMUTATIONS = [(1, 0, 2, 3), (0, 1, 3, 2), (1, 0, 3, 2), (2, 3, 0, 1), (3, 2, 0, 1), (2, 3, 1, 0), (3, 2, 1, 0)]


def symmetry_deviation(array: numpy.ndarray) -> float:
    if array.ndim == 2:
        return float(numpy.max(numpy.abs(array - array.T)))
    return max(float(numpy.max(numpy.abs(array - array.transpose(p)))) for p in ERI_PERMUTATIONS)


def inverse_sqrt(s: numpy.ndarray):
    values, vectors = numpy.linalg.eigh(0.5 * (s + s.T))
    if values[0] <= 0:
        raise NotPositiveDefinite("overlap matrix is not positive definite")
    return (vectors / numpy.sqrt(values)) @ vectors.T, float(values[0]), float(values[-1])


def pencil_eigenvalues(arrays: dict) -> tuple[dict, dict]:
    """Generalized eigenvalues of (T,S), (V,S), (T+V,S), (M, S (x) S) and their scales."""
    x, smin, smax = inverse_sqrt(arrays["overlap"])
    out, info = {}, {"lambda_min_S": smin, "norm2_S": smax}
    one = {"T,S": arrays["kinetic_energy"], "V,S": arrays["nuclear_attraction"],
           "T+V,S": arrays["kinetic_energy"] + arrays["nuclear_attraction"]}
    for name, a in one.items():
        b = x @ a @ x
        out[name] = numpy.linalg.eigvalsh(0.5 * (b + b.T))
        info[name] = {"norm2": float(numpy.linalg.norm(a, 2)), "n": a.shape[0]}
    xx = numpy.kron(x, x)
    m = as_matrix(arrays["electron_repulsion"])
    b = xx @ m @ xx
    out["ERI,SxS"] = numpy.linalg.eigvalsh(0.5 * (b + b.T))
    info["ERI,SxS"] = {"norm2": float(numpy.linalg.norm(m, 2)), "n": m.shape[0]}
    return out, info


def evaluate(mahoqc: dict, pyscf: dict, tau: dict, include: set, keep: numpy.ndarray,
             pyscf_pencils=None, pyscf_spectra=None) -> list[dict]:
    """All pass/fail checks; ``include`` restricts to checks touching those arrays.

    ``keep`` marks the MahoQC functions that take part in the elementwise
    comparison (shells that failed the signed-permutation check are left out).
    """
    rows = []
    for q in QUANTITIES:
        if q not in include:
            continue
        m, p, t = mahoqc[q], pyscf[q], tau[q]
        b2 = float(numpy.min(t))  # 2b, the smallest element threshold
        rows.append(row(f"{SHORT[q]} symmetry MahoQC", symmetry_deviation(m), b2, float(numpy.max(numpy.abs(m)))))
        rows.append(row(f"{SHORT[q]} symmetry PySCF", symmetry_deviation(p), b2, float(numpy.max(numpy.abs(p)))))
        idx = numpy.flatnonzero(keep)
        sel = numpy.ix_(*([idx] * m.ndim))
        d = numpy.abs(m[sel] - p[sel])
        excess = d - t[sel]
        worst = numpy.unravel_index(int(numpy.argmax(excess)), d.shape) if d.size else ()
        rows.append(row(f"{SHORT[q]} elementwise", float(numpy.max(d)) if d.size else 0.0,
                        float(numpy.max(t[sel])) if d.size else 0.0, float(numpy.max(numpy.abs(m))),
                        note=f"largest |d| at {tuple(int(idx[w]) for w in numpy.unravel_index(int(numpy.argmax(d)), d.shape))}; "
                             f"smallest margin at {tuple(int(idx[w]) for w in worst)}: "
                             f"|d| = {float(d[worst]):.2e}, tau = {float(t[sel][worst]):.2e}" if d.size else ""))
        if d.size and float(numpy.max(excess)) > 0:
            rows[-1]["flag"] = "DISAGREE"
            rows[-1]["threshold"] = float(t[sel][worst])
            rows[-1]["difference"] = float(d[worst])
        # Spectral invariants of the array alone.
        mm, n = as_matrix(m), as_matrix(m).shape[0]
        norm_tau = float(numpy.linalg.norm(as_matrix(t)))
        fro = float(numpy.linalg.norm(mm))
        model = (2 * n + 4) * EPS * fro
        em = numpy.linalg.eigvalsh(0.5 * (mm + mm.T))
        if pyscf_spectra is not None and q in pyscf_spectra:
            ep, trp, frp = pyscf_spectra[q]
        else:
            mp = as_matrix(p)
            ep, trp, frp = numpy.linalg.eigvalsh(0.5 * (mp + mp.T)), float(numpy.trace(mp)), float(numpy.linalg.norm(mp))
        rows.append(row(f"{SHORT[q]} eigenvalues", float(numpy.max(numpy.abs(em - ep))), norm_tau + model, fro))
        rows.append(row(f"{SHORT[q]} trace", abs(float(numpy.trace(mm)) - trp),
                        float(numpy.sum(numpy.diag(as_matrix(t)))) + 2 * n * EPS * float(numpy.sum(numpy.abs(numpy.diag(mm)))),
                        fro))
        rows.append(row(f"{SHORT[q]} Frobenius", abs(fro - frp), norm_tau + model, fro))
    # Joint invariants (pencils).
    pencil_inputs = {"T,S": {"kinetic_energy"}, "V,S": {"nuclear_attraction"},
                     "T+V,S": {"kinetic_energy", "nuclear_attraction"}, "ERI,SxS": {"electron_repulsion"}}
    if any((needed | {"overlap"}) & include for needed in pencil_inputs.values()):
        try:
            pm, info = pencil_eigenvalues(mahoqc)
            pp = pyscf_pencils if pyscf_pencils is not None else pencil_eigenvalues(pyscf)[0]
        except NotPositiveDefinite as error:
            rows.append({"check": "pencils", "difference": math.inf, "threshold": 0.0, "level": math.inf,
                         "flag": "DISAGREE", "note": str(error)})
            return rows
        smin, s2 = info["lambda_min_S"], info["norm2_S"]
        ds = float(numpy.linalg.norm(tau["overlap"]))
        for name, needed in pencil_inputs.items():
            if not ((needed | {"overlap"}) & include):
                continue
            da = sum(float(numpy.linalg.norm(as_matrix(tau[q]))) for q in needed)
            lam = float(numpy.max(numpy.abs(pm[name])))
            n = info[name]["n"]
            if name == "ERI,SxS":
                metric_min, metric_norm, dmetric = smin * smin, s2 * s2, 2 * s2 * ds + ds * ds
            else:
                metric_min, metric_norm, dmetric = smin, s2, ds
            scale = (info[name]["norm2"] + lam * metric_norm) / metric_min
            threshold = (da + lam * dmetric) / metric_min + (2 * n + 4) * EPS * scale
            rows.append(row(f"pencil ({name})", float(numpy.max(numpy.abs(pm[name] - pp[name]))), threshold, scale))
    return rows


def shell_sign_and_check(shells, mahoqc_first, kind, mahoqc, mapped, tau, sign):
    """Overall shell signs from S and T where they determine them, then the per-shell check."""
    k = mahoqc["overlap"].shape[0]
    ranges = [range(first, first + components(kind, s["angular_momentum"])) for s, first in zip(shells, mahoqc_first)]
    shell_records = []
    flips = numpy.ones(k)
    for index, r in enumerate(ranges):
        inside = numpy.zeros(k, dtype=bool)
        inside[list(r)] = True
        dot, weight, noise = 0.0, 0.0, 0.0
        for q in ("overlap", "kinetic_energy"):
            m = mahoqc[q][inside][:, ~inside]
            p = mapped[q][inside][:, ~inside]
            dot += float(numpy.sum(m * p))
            weight += float(numpy.sum(m * m))
            noise = max(noise, float(numpy.max(tau[q][inside][:, ~inside])) if m.size else 0.0)
        determined = math.sqrt(weight) > 1e3 * noise if weight > 0 else False
        s = -1.0 if (determined and dot < 0) else 1.0
        flips[list(r)] = s
        shell_records.append({"shell": index, "atom": shells[index]["atom"],
                              "angular_momentum": shells[index]["angular_momentum"],
                              "sign_determined_by_S_T": determined, "shell_sign": int(s)})
    remapped = apply_map(mapped, numpy.arange(k), flips)
    keep = numpy.ones(k, dtype=bool)
    for record, r in zip(shell_records, ranges):
        rows = list(r)
        worst = 0.0
        for q in ("overlap", "kinetic_energy"):
            excess = numpy.abs(mahoqc[q][rows] - remapped[q][rows]) - tau[q][rows]
            worst = max(worst, float(numpy.max(excess)))
        record["matches"] = worst <= 0.0
        if not record["matches"]:
            record["max_excess_over_tau"] = worst
            keep[rows] = False
    return remapped, keep, shell_records, sign * flips


# ---------------------------------------------------------------------------
# Library basis, oracle, sensitivity


def library_check(atoms, name, kind, system, mahoqc_pencils, count) -> dict:
    try:
        molecule = pyscf_molecule(atoms, name, kind == "cartesian", system["charge"], system["multiplicity"])
    except ToolError:
        raise
    except Exception as error:  # noqa: BLE001  # PySCF raises various exceptions for an unknown basis name
        return {"available": False, "reason": f"{type(error).__name__}: {error}"}
    if molecule.nao_nr() != count:
        return {"available": True, "functions": molecule.nao_nr(), "reason": "function count differs"}
    raw = pyscf_raw_arrays(molecule)
    arrays = rescale(raw)[0] if kind == "cartesian" else raw
    pp, _ = pencil_eigenvalues(arrays)
    return {"available": True, "functions": count,
            "max_pencil_difference": {k: float(numpy.max(numpy.abs(mahoqc_pencils[k] - pp[k]))) for k in pp}}


def ulp_difference(value: float, reference_text: str) -> tuple[float, float]:
    """(value - reference, the same in units of ulp(reference)) using exact decimal arithmetic."""
    from decimal import Decimal, getcontext

    getcontext().prec = 60
    reference = Decimal(reference_text)
    difference = Decimal(value) - reference
    unit = math.ulp(float(reference))
    return float(difference), float(difference / Decimal(unit))


def run_oracle(atoms, shells, mahoqc, mapped, bounds, python) -> dict:
    if any(s["angular_momentum"] != 0 for s in shells):
        return {"applicable": False}
    request = {"atoms": [{"Z": element_number(e), "position_hex": [float(c).hex() for c in p]} for e, p in atoms],
               "shells": [{"atom": s["atom"], "primitives": [list(x) for x in s["primitives"]]} for s in shells],
               "digits": 30}
    with tempfile.TemporaryDirectory(prefix="mahoqc-oracle-") as directory:
        path = Path(directory) / "request.json"
        path.write_text(json.dumps(request))
        try:
            completed = subprocess.run([python, "-I", str(ORACLE_HELPER), str(path)],
                                       capture_output=True, text=True, check=False)
        except OSError as error:
            raise ToolError(f"cannot run the oracle Python {python}: {error}") from error
    if completed.returncode != 0:
        raise ToolError(f"oracle helper failed ({completed.returncode}): {completed.stderr.strip()}")
    try:
        oracle = json.loads(completed.stdout)
    except json.JSONDecodeError as error:
        raise ToolError(f"oracle helper wrote no JSON: {error}") from error
    result = {"applicable": True, "quantities": {}}
    for q in QUANTITIES:
        values = oracle[q]
        k = mahoqc[q].shape[0]
        worst = {"mahoqc": (0.0, 0.0, None), "pyscf": (0.0, 0.0, None)}
        for index in itertools.product(range(k), repeat=mahoqc[q].ndim):
            text = values["_".join(map(str, index))]
            for side, array in (("mahoqc", mahoqc), ("pyscf", mapped)):
                d, u = ulp_difference(float(array[q][index]), text)
                if abs(d) > abs(worst[side][0]):
                    worst[side] = (d, u, index)
        first = "_".join(["0"] * mahoqc[q].ndim)
        d00m = ulp_difference(float(mahoqc[q][(0,) * mahoqc[q].ndim]), values[first])
        d00p = ulp_difference(float(mapped[q][(0,) * mahoqc[q].ndim]), values[first])
        result["quantities"][q] = {
            "element_bound": bounds[q],
            "oracle_first_element": values[first],
            "first_element": {"mahoqc_minus_oracle": d00m[0], "mahoqc_ulp": d00m[1],
                              "pyscf_minus_oracle": d00p[0], "pyscf_ulp": d00p[1]},
            "largest": {side: {"difference": w[0], "ulp": w[1], "index": w[2]} for side, w in worst.items()},
            "mahoqc_within_bound": abs(worst["mahoqc"][0]) <= bounds[q],
        }
    return result


def injection_positions(array: numpy.ndarray, rng) -> dict:
    a = numpy.abs(array)
    k = array.shape[0]
    largest = numpy.unravel_index(int(numpy.argmax(a)), a.shape)
    smallest = numpy.unravel_index(int(numpy.argmin(a)), a.shape)  # zero by symmetry if any
    random = tuple(int(i) for i in rng.integers(0, k, size=array.ndim))
    return {"largest": tuple(int(i) for i in largest), "smallest": tuple(int(i) for i in smallest), "random": random}


def equivalent_positions(index: tuple) -> set:
    if len(index) == 2:
        i, j = index
        return {(i, j), (j, i)}
    i, j, k, l = index
    return {(i, j, k, l), (j, i, k, l), (i, j, l, k), (j, i, l, k),
            (k, l, i, j), (l, k, i, j), (k, l, j, i), (l, k, j, i)}


def probe(mahoqc, mapped, tau, keep, q, modify, pyscf_pencils, pyscf_spectra) -> tuple[bool, bool]:
    """(detected by pass/fail, flagged above rounding) for a modified MahoQC array q."""
    modified = dict(mahoqc)
    modified[q] = modify(mahoqc[q].copy())
    rows = evaluate(modified, mapped, tau, {q}, keep, pyscf_pencils, pyscf_spectra)
    return (any(r["flag"] == "DISAGREE" for r in rows),
            any(r["flag"] != "rounding" for r in rows))


def smallest_detected(predicate, low=1e-17, high=1e1, steps=10) -> float:
    """Bisection in log10 for the smallest delta with predicate(delta) true.

    With the default arguments the result is resolved to a factor of
    10^(18/2^10), about 1.04.
    """
    if predicate(0.0):
        return 0.0  # already true without an injected error
    if not predicate(high):
        return math.inf
    lo, hi = math.log10(low), math.log10(high)
    for _ in range(steps):
        mid = 0.5 * (lo + hi)
        if predicate(10.0 ** mid):
            hi = mid
        else:
            lo = mid
    return 10.0 ** hi


def sensitivity(mahoqc, mapped, tau, keep, seed) -> dict:
    """Single-element error injection (the reviewer's probe), and three fixed probes.

    A delta is added to one element of MahoQC's array (to all elements equal
    to it by permutation symmetry), at the largest element, at the smallest
    (zero by symmetry if one is), and at one random position. For each, the
    smallest delta that makes a pass/fail check fail and the smallest that
    leaves the rounding level are found by bisection.
    """
    rng = numpy.random.default_rng(seed)
    pyscf_pencils = pencil_eigenvalues(mapped)[0]
    pyscf_spectra = {}
    for q in QUANTITIES:
        mp = as_matrix(mapped[q])
        pyscf_spectra[q] = (numpy.linalg.eigvalsh(0.5 * (mp + mp.T)), float(numpy.trace(mp)), float(numpy.linalg.norm(mp)))
    out = {}
    for q in QUANTITIES:
        positions = injection_positions(mahoqc[q], rng)
        per = {}
        for label, index in positions.items():
            cache = {}

            def outcome(delta, index=index, cache=cache):
                if delta not in cache:
                    def modify(a):
                        for p in equivalent_positions(index):
                            a[p] += delta
                        return a
                    cache[delta] = probe(mahoqc, mapped, tau, keep, q, modify, pyscf_pencils, pyscf_spectra)
                return cache[delta]
            per[label] = {"index": index, "value": float(mahoqc[q][index]),
                          "smallest_failing_delta": smallest_detected(lambda d: outcome(d)[0]),
                          "smallest_flagged_delta": smallest_detected(lambda d: outcome(d)[1])}
        out[q] = per
    k = mahoqc["overlap"].shape[0]
    fixed = {}
    if k >= 2:
        def flip(a):
            a[1, :] *= -1
            a[:, 1] *= -1
            return a

        def swap(a):
            order = numpy.arange(k)
            order[[0, 1]] = order[[1, 0]]
            return a[numpy.ix_(order, order)]

        def antisymmetric(a):
            a[0, 1] += 1e-6
            a[1, 0] -= 1e-6
            return a
        for label, modify in (("V sign of function 1 flipped", flip), ("V functions 0 and 1 swapped", swap),
                              ("V antisymmetric +-1e-6 at (0,1)", antisymmetric)):
            changed = bool(numpy.any(modify(mahoqc["nuclear_attraction"].copy()) != mahoqc["nuclear_attraction"]))
            fixed[label] = (probe(mahoqc, mapped, tau, keep, "nuclear_attraction", modify, pyscf_pencils, pyscf_spectra)[0]
                            if changed else "array unchanged by this probe")
    out["fixed_probes_detected"] = fixed
    return out


def run_case(executable: Path, case: str, work: Path, calibration: dict, options) -> dict:
    case_dir = CASE_DIRECTORY / case
    if not (case_dir / "input.json").is_file():
        raise ToolError(f"no regression case {case} in {CASE_DIRECTORY.relative_to(REPOSITORY_ROOT)}")
    document = read_json(case_dir / "input.json", "case input")
    run_dir = work / case
    run_dir.mkdir(parents=True)
    geometry = document["system"]["geometry"]
    if "file" in geometry:
        source = (case_dir / geometry["file"]).resolve()
        if not source.is_file():
            raise ToolError(f"{case}: geometry file {source} not found")
        shutil.copyfile(source, run_dir / source.name)
        geometry["file"] = source.name
    output = run_mahoqc_document(executable, document, run_dir, case)
    atoms, geometry_record = case_geometry(case, output)
    basis_input = output["input"]["basis"]
    record = {"case": case, "geometry": geometry_record, "atoms_bohr": atoms, "kinds": {}}
    if "name" in basis_input:
        shells, data_record = shells_from_bse(output, atoms)
        record["basis"] = {"name": basis_input["name"], "data": data_record}
    else:
        shells = shells_from_input(output)
        record["basis"] = {"inline_shells": len(shells)}
    check_shells(shells, output)
    basis = nwchem_basis(atoms, shells)
    system = output["input"]["system"]
    for kind in ("cartesian", "spherical"):
        if kind not in output["results"]:
            continue
        count = output["results"]["basis"][f"{kind}_function_count"]
        first_key = "first_cartesian_function" if kind == "cartesian" else "first_spherical_function"
        mahoqc_first = [s[first_key] for s in output["results"]["basis"]["shells"]]
        for l in sorted({s["angular_momentum"] for s in shells}):
            if (kind, l) not in calibration:
                calibration[(kind, l)] = calibrate(executable, kind, l, work) if l > 0 else \
                    {"order": [0], "signs": [1], "documented_order_agrees": True}
        mahoqc = mahoqc_arrays(output, kind, run_dir)
        raw, arrays, f = pyscf_case_arrays(atoms, basis, kind, system, count)
        perm, sign = signed_permutation(shells, kind, mahoqc_first, calibration)
        mapped = apply_map(arrays, perm, sign)
        f_mapped = f[perm]
        bounds = element_bounds(case, kind)
        tau = element_thresholds(mapped, f_mapped, bounds, kind == "cartesian")
        mapped, keep, shell_records, sign = shell_sign_and_check(shells, mahoqc_first, kind, mahoqc, mapped, tau, sign)
        rows = evaluate(mahoqc, mapped, tau, set(QUANTITIES), keep)
        for r in shell_records:
            if not r["matches"]:
                rows.append({"check": f"shell {r['shell']} signed permutation", "difference": r["max_excess_over_tau"],
                             "threshold": 0.0, "level": math.inf, "flag": "DISAGREE",
                             "note": "S/T rows of this shell are not related by the signed permutation; excluded"})
        kind_record = {"functions": count, "element_bounds": bounds, "rescaled": kind == "cartesian",
                       "pyscf_overlap_diagonal_deviation": float(numpy.max(numpy.abs(numpy.diag(raw["overlap"]) - 1.0))),
                       "max_rescaling_factor_product": float(numpy.max(f) ** 2),
                       "max_rescaling_factor_product_eri": float(numpy.max(f) ** 4),
                       "shells": shell_records, "rows": rows}
        if "name" in basis_input and not options.no_pyscf_library:
            kind_record["pyscf_library_basis"] = library_check(atoms, basis_input["name"], kind, system,
                                                               pencil_eigenvalues(mahoqc)[0], count)
        if options.oracle_check:
            kind_record["oracle"] = run_oracle(atoms, shells, mahoqc, mapped, bounds, options.oracle_python)
        if options.sensitivity and case in options.sensitivity_cases:
            kind_record["sensitivity"] = sensitivity(mahoqc, mapped, tau, keep, options.seed)
        record["kinds"][kind] = kind_record
    record["mahoqc_provenance"] = output["provenance"]
    return record


def format_report(records: list[dict]) -> str:
    lines = [f"{'case':24s} {'kind':9s} {'check':26s} {'|diff|':>9s} {'threshold':>9s} {'level/eps':>10s}  flag"]
    for record in records:
        for kind, k in record["kinds"].items():
            for r in k["rows"]:
                lines.append(f"{record['case']:24s} {kind:9s} {r['check']:26s} {r['difference']:9.2e} "
                             f"{r['threshold']:9.2e} {r['level']:10.2f}  {r['flag']}")
    return "\n".join(lines)


def format_details(records: list[dict], calibration: dict) -> str:
    lines = ["calibration (signed permutation per kind and l, matched with S and T):"]
    for (kind, l), c in sorted(calibration.items()):
        lines.append(f"  {kind:9s} l={l}: PySCF index {c['order']}, signs {c['signs']}, "
                     f"documented order {'agrees' if c['documented_order_agrees'] else 'DIFFERS'}")
    for record in records:
        g = record["geometry"]
        lines.append(f"{record['case']}: geometry from {g['source']}, echo {'matches' if g['echo_matches'] else 'DIFFERS'}")
        if "data" in record["basis"]:
            d = record["basis"]["data"]
            lines.append(f"  basis {d['file']}: pinned SHA-256 {d['pinned_sha256'][:16]}..., repository file, "
                         f"MahoQC output and the file MahoQC read all match")
        for kind, k in record["kinds"].items():
            undetermined = [s["shell"] for s in k["shells"] if not s["sign_determined_by_S_T"]]
            flipped = [s["shell"] for s in k["shells"] if s["shell_sign"] < 0]
            lines.append(f"  {kind}: K = {k['functions']}, max |diag S_PySCF - 1| = {k['pyscf_overlap_diagonal_deviation']:.3e}"
                         f"{', rescaled, max f_i f_j = %.3g, max f^4 = %.3g' % (k['max_rescaling_factor_product'], k['max_rescaling_factor_product_eri']) if k['rescaled'] else ''}"
                         f"; shells with sign not determined by S,T: {undetermined or 'none'}; flipped: {flipped or 'none'}")
            if "pyscf_library_basis" in k:
                lines.append(f"    PySCF library basis: {json.dumps(k['pyscf_library_basis'])}")
            if "oracle" in k and k["oracle"].get("applicable"):
                for q, o in k["oracle"]["quantities"].items():
                    lines.append(f"    oracle {SHORT[q]:3s} first element {o['oracle_first_element'][:22]}: "
                                 f"MahoQC {o['first_element']['mahoqc_minus_oracle']:+.2e} ({o['first_element']['mahoqc_ulp']:+.1f} ulp), "
                                 f"PySCF {o['first_element']['pyscf_minus_oracle']:+.2e} ({o['first_element']['pyscf_ulp']:+.1f} ulp); "
                                 f"largest: MahoQC {o['largest']['mahoqc']['difference']:+.2e} ({o['largest']['mahoqc']['ulp']:+.1f} ulp), "
                                 f"PySCF {o['largest']['pyscf']['difference']:+.2e} ({o['largest']['pyscf']['ulp']:+.1f} ulp); "
                                 f"MahoQC within b: {o['mahoqc_within_bound']}")
            if "sensitivity" in k:
                for q in QUANTITIES:
                    for label, p in k["sensitivity"][q].items():
                        flagged = ("already above the rounding level" if p["smallest_flagged_delta"] == 0.0
                                   else f"flagged from {p['smallest_flagged_delta']:.2e}")
                        lines.append(f"    sensitivity {SHORT[q]:3s} {label:8s} at {p['index']} (value {p['value']:+.2e}): "
                                     f"fails from delta {p['smallest_failing_delta']:.2e}, {flagged}")
                lines.append(f"    fixed probes detected: {k['sensitivity']['fixed_probes_detected']}")
    return "\n".join(lines)


def parse_arguments():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--mahoqc", type=Path, default=DEFAULT_EXECUTABLE,
                        help="mahoqc-integrals executable (default: build/dev/bin/mahoqc-integrals)")
    parser.add_argument("--cases", nargs="+", default=DEFAULT_CASES, help="regression cases of regressions/M000002")
    parser.add_argument("--no-pyscf-library", action="store_true",
                        help="skip the additional pencil check with PySCF's own basis library")
    parser.add_argument("--oracle-check", action="store_true",
                        help="for s-only cases, compare both programs with the exact s-type oracle "
                             "(tools/reference/integral_oracles/exact.py, needs SymPy and mpmath)")
    parser.add_argument("--oracle-python", default="python3",
                        help="Python with SymPy and mpmath for --oracle-check (default: python3 on PATH)")
    parser.add_argument("--sensitivity", action="store_true",
                        help="inject single-element errors into MahoQC's arrays and report the smallest detected")
    parser.add_argument("--sensitivity-cases", nargs="+", default=DEFAULT_SENSITIVITY_CASES)
    parser.add_argument("--seed", type=int, default=20261210, help="seed of the random injection positions")
    parser.add_argument("--json", type=Path, help="write the full record as JSON to this file")
    parser.add_argument("--keep", type=Path, help="keep the MahoQC runs in this new directory")
    return parser.parse_args()


def main() -> int:
    options = parse_arguments()
    try:
        try:
            import pyscf
            from pyscf import gto  # noqa: F401
        except ImportError as error:
            raise ToolError(f"PySCF is required ({error}); run with a Python that has PySCF") from error
        if not options.cases:
            raise ToolError("empty case list")
        executable = options.mahoqc.resolve()
        if not executable.is_file() or not os.access(executable, os.X_OK):
            raise ToolError(f"{options.mahoqc} is not an executable file")
        if options.oracle_check:
            found = shutil.which(options.oracle_python)
            if found is None:
                raise ToolError(f"oracle Python {options.oracle_python} not found")
            options.oracle_python = found
        for case in options.cases:
            if not (CASE_DIRECTORY / case / "input.json").is_file():
                raise ToolError(f"no regression case {case}")
        environment = {"pyscf": pyscf.__version__, "numpy": numpy.__version__,
                       "python": platform.python_version(), "mahoqc_executable": str(executable),
                       "bohr_radius_in_angstrom": BOHR_RADIUS_IN_ANGSTROM, "eps": EPS,
                       "rounding_level": ROUNDING_LEVEL}
        records, calibration = [], {}
        if options.keep:
            try:
                options.keep.mkdir(parents=True)
            except OSError as error:
                raise ToolError(f"--keep {options.keep}: {error}") from error
            for case in options.cases:
                records.append(run_case(executable, case, options.keep, calibration, options))
        else:
            with tempfile.TemporaryDirectory(prefix="mahoqc-blackbox-") as directory:
                for case in options.cases:
                    records.append(run_case(executable, case, Path(directory), calibration, options))
    except ToolError as error:
        print(f"compare-integrals: {error}", file=sys.stderr)
        return 2
    except NotPositiveDefinite as error:
        print(f"compare-integrals: DISAGREEMENT: {error}", file=sys.stderr)
        return 1
    except (OSError, KeyError, ValueError, TypeError) as error:
        print(f"compare-integrals: {type(error).__name__}: {error}", file=sys.stderr)
        return 2

    print(json.dumps(environment, indent=2))
    print(format_report(records))
    print(format_details(records, calibration))
    if options.json:
        try:
            options.json.write_text(json.dumps(
                {"environment": environment, "records": records,
                 "calibration": {f"{k}-l{l}": v for (k, l), v in calibration.items()}},
                indent=1, default=lambda x: x.tolist() if hasattr(x, "tolist") else str(x)) + "\n")
        except OSError as error:
            print(f"compare-integrals: --json {options.json}: {error}", file=sys.stderr)
            return 2
    rows = [r for rec in records for k in rec["kinds"].values() for r in k["rows"]]
    oracle_ok = all(o["mahoqc_within_bound"] for rec in records for k in rec["kinds"].values()
                    if k.get("oracle", {}).get("applicable") for o in k["oracle"]["quantities"].values())
    geometry_ok = all(rec["geometry"]["echo_matches"] for rec in records)
    unexplained = sum(r["flag"] == "unexplained" for r in rows)
    agrees = all(r["flag"] != "DISAGREE" for r in rows) and oracle_ok and geometry_ok
    print(f"checks: {len(rows)}; rounding level: {sum(r['flag'] == 'rounding' for r in rows)}; "
          f"unexplained (above {ROUNDING_LEVEL:g} eps, within threshold): {unexplained}; "
          f"disagreements: {sum(r['flag'] == 'DISAGREE' for r in rows)}")
    print("all checks agree within their thresholds" if agrees else "DISAGREEMENT beyond the thresholds")
    return 0 if agrees else 1


if __name__ == "__main__":
    sys.exit(main())
