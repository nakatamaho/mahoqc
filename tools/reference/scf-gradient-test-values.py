#!/usr/bin/env python3
"""Reference values for the tests of the Hartree-Fock gradients (M5 part B).

Writes apps/scf_gradient/tests/gradient-references.json, read by
apps/scf_gradient/tests/test_mahoqc_scf_gradient.py
(docs/verification/gradients.md, "B. Gradients" and the implementation record
of part B; the gradient is GRD-EQ-005 of
docs/formulation/gradients/hartree-fock-gradients.md).

Oracle B1 (the plan's "energy differences at high precision"): every
component of every case is the fourth-order central difference
    D(h) = [8 (E(+h) - E(-h)) - (E(+2h) - E(-2h))] / (12 h)
of total energies of the production SCF (mahoqc-scf, verified in M3) in mpfr
at 512 bits with h = 1e-12 bohr, with the estimate |D(h) - D(h/2)| written
beside it (h/2 = 5e-13 bohr). The truncation error of D(h) is about
h^4 f^(5) / 30, near 1e-48 hartree/bohr, and the rounding error about
1e-150 / h; D(h) therefore resolves the binary128 gradient errors. The
Richardson value R(h) = (16 D(h/2) - D(h)) / 15, whose h^4 term cancels, is
written as well ("extrapolated"), with the estimate |R(h) - R(h/2)| (one more
pair of energies at +-h/4); it resolves the mpfr-256 gradient errors. The
SCF thresholds are tightened to e^(9/10)
for the energy change and e^(4/5) for the orbital gradient (e = 2^-511), so
that the energies carry no convergence error at the resolution of the
difference. Symmetry is disabled in every energy run (a displacement breaks
the group). The retained overlap count and the overlap eigenvalue gap are
checked to be the same at every displaced point. This route uses the energy,
not the gradient formula.

The analytic gradient of mahoqc-scf-gradient at the same geometry, in mpfr at
512 bits with the same tightened thresholds and symmetry disabled, is
written as well ("analytic_512"); the generator stops unless it agrees with
D(h) and with R(h) within 4 times the respective estimate plus a floor of
1e-100 hartree/bohr: far below the estimates of every component that does
not vanish by symmetry (at least 6e-53 for D(h) and 3e-78 for R(h)), and far
above the rounding level (about 1e-139) of the differences of components
that vanish by symmetry. The tests compare the gradients of every scalar
type with analytic_512 and check analytic_512 against D(h) and R(h) again.

Oracle B2 (the plan's "independent Python energies", H2 only): the energy of
the paired determinant of H2 in STO-3G is evaluated directly from the M2
integrals of mahoqc-integrals (mpfr at 512 bits) as in
tools/reference/scf-paired-oracle.py: by the exchange symmetry of the two
centers the occupied orbital is (phi_1 + phi_2) / sqrt(2 (1 + S_12)) without
any SCF, E = 2 c^T h c + (cc|cc) + 1/R. Its derivative along the bond is the
same fourth-order difference at h = 1e-12 bohr (estimate from h/2). It uses
neither the SCF nor the gradient code.

Geometries are in bohr. Every coordinate is a dyadic rational with at most 24
significant bits, so that every scalar type stores it exactly. They were
constructed for these tests (construction in CASES below); none is taken from
another program.

Requires mpmath (imported only by the generator functions, so that the tests
can import document() and CASES without it). Usage (a Release build with
mpfr; about forty minutes with three processes):

    python3 tools/reference/scf-gradient-test-values.py BUILD/bin > apps/scf_gradient/tests/gradient-references.json
"""

from __future__ import annotations

import argparse
import concurrent.futures
import copy
import json
import subprocess
import sys
import tempfile
from decimal import Decimal, getcontext
from pathlib import Path

getcontext().prec = 200
BITS = 512
STEP = Decimal("1e-12")
FLOOR = Decimal("1e-100")
H2_STEP = Decimal("1e-12")
DIGITS = 110

# Construction (bohr; dyadic with 12 fractional bits where rounded):
#   water-sto3g: C2v water, O-H 1.825 bohr, angle 103.9 degrees, yz plane.
#   water-distorted: O-H 0.98 and 0.94 angstrom, angle 101 degrees, in the
#     xy plane (bohr = 0.529177210544 angstrom), rounded to multiples of
#     2^-12 bohr; Cs, every z component of the gradient vanishes (GRD-EQ-007).
#   ammonia-distorted: N at (1/16, -1/32, 1/8); H at lengths 1.00, 1.02 and
#     1.04 angstrom, polar angles 68, 67.5, 67.5 degrees from -z and azimuths
#     0, 119, 241 degrees, rounded to 2^-12 bohr: H-N-H angles 105.78, 105.78
#     and 107.81 degrees, lengths 1.00006, 1.02001, 1.04008 angstrom; C1.
#   oh-tilted: O at the origin, H at (5/8, 3/4, 13/8), 1.896 bohr, axis off
#     the coordinate axes.
#   h4-diffuse: four collinear H with spacings 1.5, 1.125 and 1.875 bohr (the
#     plan's 0.5, 0.4, 0.6 made dyadic and scaled by 3, so that the smallest
#     retained overlap eigenvalue, 2.4e-2, keeps the retained space well
#     conditioned in binary32), one s function of exponent 0.05 each
#     (inline), overlap cutoff 2.5e-3 between the eigenvalues 2.6e-4 and
#     2.4e-2: exactly one overlap mode is dropped, and the dropped
#     eigenvector rotates with the geometry because the spacings are unequal.
#   h4-diffuse-cation-rohf: the same nuclei, basis and cutoff with charge +1
#     and multiplicity 2 (ROHF): the open-shell complement term, whose spin
#     sum F^alpha P^alpha + F^beta P^beta has unequal spin parts.
WATER_D = [("O", ("0", "0", "0")), ("H", ("1.85205078125", "0", "0")),
           ("H", ("-0.3388671875", "1.74365234375", "0"))]
CASES = {
    "h2-sto3g": dict(method="rhf", basis={"name": "sto-3g"}, multiplicity=1,
                     atoms=[("H", ("0", "0", "0")), ("H", ("0", "0", "1.375"))]),
    "water-sto3g": dict(method="rhf", basis={"name": "sto-3g"}, multiplicity=1,
                        atoms=[("O", ("0", "0", "-0.125")), ("H", ("0", "1.4375", "1")),
                               ("H", ("0", "-1.4375", "1"))]),
    "water-distorted-631g": dict(method="rhf", basis={"name": "6-31g"}, multiplicity=1, atoms=WATER_D),
    "water-distorted-631gs-cartesian": dict(method="rhf", multiplicity=1, atoms=WATER_D,
                                            basis={"name": "6-31g*", "functions": "cartesian"}),
    "ammonia-distorted-631g": dict(method="rhf", basis={"name": "6-31g"}, multiplicity=1, atoms=[
        ("N", ("0.0625", "-0.03125", "0.125")),
        ("H", ("1.814697265625", "-0.03125", "-0.5830078125")),
        ("H", ("-0.80078125", "1.5263671875", "-0.612548828125")),
        ("H", ("-0.81787109375", "-1.619384765625", "-0.627197265625"))]),
    "oh-tilted-uhf": dict(method="uhf", basis={"name": "sto-3g"}, multiplicity=2,
                          atoms=[("O", ("0", "0", "0")), ("H", ("0.625", "0.75", "1.625"))]),
    "oh-tilted-rohf": dict(method="rohf", basis={"name": "sto-3g"}, multiplicity=2,
                           atoms=[("O", ("0", "0", "0")), ("H", ("0.625", "0.75", "1.625"))]),
    "li-atom-uhf": dict(method="uhf", basis={"name": "sto-3g"}, multiplicity=2,
                        atoms=[("Li", ("0.5", "-0.25", "0.125"))]),
    "h4-diffuse": dict(method="rhf", multiplicity=1, cutoff="2.5e-3",
                       basis={"shells": [{"atom": i, "angular_momentum": 0, "exponents": ["0.05"],
                                          "coefficients": ["1"]} for i in range(4)]},
                       atoms=[("H", ("0", "0", "0")), ("H", ("0", "0", "1.5")),
                              ("H", ("0", "0", "2.625")), ("H", ("0", "0", "4.5"))]),
}
CASES["h4-diffuse-cation-rohf"] = dict(CASES["h4-diffuse"], method="rohf", charge=1, multiplicity=2)


def document(case, kind="mpfr", bits=BITS, thresholds=None, displacement=None, symmetry=False,
             directory="out"):
    """The mahoqc-input document of a case (shared with the tests)."""
    spec = CASES[case]
    atoms = []
    for index, (element, position) in enumerate(spec["atoms"]):
        coordinates = [Decimal(x) for x in position]
        if displacement is not None and displacement[0] == index:
            coordinates[displacement[1]] += displacement[2]
        atoms.append({"element": element, "position": [str(x) for x in coordinates]})
    numerics = {"scalar_type": kind, "threads": 1}
    if kind == "mpfr":
        numerics["precision_bits"] = bits
    limits = dict(thresholds or {})
    if "cutoff" in spec:
        limits["overlap_eigenvalue"] = spec["cutoff"]
    if limits:
        numerics["thresholds"] = limits
    result = {
        "schema": {"name": "mahoqc-input", "version": 2},
        "system": {"geometry": {"unit": "bohr", "atoms": atoms}, "charge": spec.get("charge", 0),
                   "multiplicity": spec["multiplicity"]},
        "basis": copy.deepcopy(spec["basis"]),
        "method": {"name": spec["method"]},
        "numerics": numerics,
        "output": {"directory": directory, "prefix": case},
    }
    if not symmetry:
        result["symmetry"] = {"enabled": False}
    return result


def tight_thresholds():
    import mpmath

    with mpmath.workprec(256):
        e = mpmath.ldexp(1, 1 - BITS)
        return {"energy_change": mpmath.nstr(e ** mpmath.mpf("0.9"), 20, min_fixed=1, max_fixed=0),
                "orbital_gradient": mpmath.nstr(e ** mpmath.mpf("0.8"), 20, min_fixed=1, max_fixed=0)}


def run(program, request):
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "input.json"
        request = copy.deepcopy(request)
        (Path(folder) / "out").mkdir()
        path.write_text(json.dumps(request), encoding="utf-8")
        process = subprocess.run(["nice", "-n", "19", str(program), str(path)], capture_output=True,
                                 text=True, check=False)
        output = json.loads(process.stdout, parse_float=Decimal)
    if output["status"] != "success":
        raise SystemExit(f"{program}: {output['error']}")
    return output["results"]


def energy_record(results):
    ortho = results["orthogonalization"]
    values = [Decimal(x) for x in ortho["overlap_eigenvalues"]]
    dropped = ortho["dropped_count"]
    gap = values[dropped] - values[dropped - 1] if dropped else None
    return Decimal(results["energy"]["total"]["value"]), ortho["retained_count"], gap


def fmt(x):
    return format(+x.normalize() if x != 0 else Decimal(0), f".{DIGITS}g") if isinstance(x, Decimal) else x


def case_values(binaries, case, pool):
    scf, gradient = binaries / "mahoqc-scf", binaries / "mahoqc-scf-gradient"
    tight = tight_thresholds()
    atoms = len(CASES[case]["atoms"])
    reference = pool.submit(run, gradient, document(case, thresholds=tight))
    offsets = [Decimal(n) * STEP / 4 for n in (-8, -4, -2, -1, 1, 2, 4, 8)]
    jobs = {(a, d, s): pool.submit(run, scf, document(case, thresholds=tight, displacement=(a, d, s)))
            for a in range(atoms) for d in range(3) for s in offsets}
    analytic = reference.result()
    e0, rank0, gap0 = energy_record(analytic)
    fd, estimate, extrapolated, extrapolated_estimate = [], [], [], []
    for a in range(atoms):
        for d in range(3):
            e = {}
            for s in offsets:
                energy, rank, gap = energy_record(jobs[a, d, s].result())
                if rank != rank0 or (gap0 is None) != (gap is None):
                    raise SystemExit(f"{case}: retained count changed at {a, d, s}")
                e[s] = energy
            def difference(step):
                return (8 * (e[step] - e[-step]) - (e[2 * step] - e[-2 * step])) / (12 * step)

            full, halved, quartered = difference(STEP), difference(STEP / 2), difference(STEP / 4)
            fd.append(full)
            estimate.append(abs(full - halved))
            richardson, richardson_half = (16 * halved - full) / 15, (16 * quartered - halved) / 15
            extrapolated.append(richardson)
            extrapolated_estimate.append(abs(richardson - richardson_half))
    values = [Decimal(x) for x in analytic["gradient"]["values"]]
    for i, (g, f, s, r, t) in enumerate(zip(values, fd, estimate, extrapolated, extrapolated_estimate)):
        if abs(g - f) > 4 * s + FLOOR:
            raise SystemExit(f"{case}: component {i}: analytic {g} differs from D(h) {f} (estimate {s})")
        if abs(g - r) > 4 * t + FLOOR:
            raise SystemExit(f"{case}: component {i}: analytic {g} differs from R(h) {r} (estimate {t})")
    record = {
        "atoms": atoms,
        "energy_512": fmt(e0),
        "dropped_overlap_modes": analytic["orthogonalization"]["dropped_count"],
        "overlap_gap_512": fmt(gap0) if gap0 is not None else None,
        "analytic_512": [fmt(x) for x in values],
        "difference": [fmt(x) for x in fd],
        "difference_estimate": [fmt(x) for x in estimate],
        "max_analytic_minus_difference": fmt(max(abs(g - f) for g, f in zip(values, fd))),
        "extrapolated": [fmt(x) for x in extrapolated],
        "extrapolated_estimate": [fmt(x) for x in extrapolated_estimate],
        "max_analytic_minus_extrapolated": fmt(max(abs(g - r) for g, r in zip(values, extrapolated))),
    }
    if record["dropped_overlap_modes"]:
        record["truncation_512"] = [fmt(Decimal(x)) for x in analytic["gradient_terms"]["truncation"]["values"]]
    return record


def h2_paired_oracle(binaries):
    """Oracle B2: d E / d z_2 of the paired H2 determinant in STO-3G."""
    import mpmath

    integrals = binaries / "mahoqc-integrals"
    mpmath.mp.prec = BITS + 64

    def energy(z):
        request = document("h2-sto3g", displacement=(1, 2, z))
        request["basis"]["functions"] = "spherical"
        del request["method"], request["symmetry"]
        request["output"]["inline_limit"] = 4096
        with tempfile.TemporaryDirectory() as folder:
            (Path(folder) / "out").mkdir()
            path = Path(folder) / "input.json"
            path.write_text(json.dumps(request), encoding="utf-8")
            output = json.loads(subprocess.check_output(["nice", "-n", "19", str(integrals), str(path)],
                                                        text=True))
        arrays = output["results"]["spherical"]
        m = {key: [mpmath.mpf(v) for v in value["values"]] for key, value in arrays.items()}
        s = m["overlap"]
        h = [t + v for t, v in zip(m["kinetic_energy"], m["nuclear_attraction"])]
        eri = m["electron_repulsion"]
        c = [1 / mpmath.sqrt(2 * (s[0] + s[1]))] * 2
        one = 2 * mpmath.fsum(c[i] * c[j] * h[i + 2 * j] for i in range(2) for j in range(2))
        two = mpmath.fsum(c[i] * c[j] * c[k] * c[l] * eri[i + 2 * j + 4 * k + 8 * l]
                          for i in range(2) for j in range(2) for k in range(2) for l in range(2))
        r = mpmath.mpf(CASES["h2-sto3g"]["atoms"][1][1][2]) + mpmath.mpf(str(z))
        return one + two + 1 / r

    h = H2_STEP
    e = {n: energy(Decimal(n) * h / 2) for n in (-4, -2, -1, 1, 2, 4)}
    full = (8 * (e[2] - e[-2]) - (e[4] - e[-4])) / (12 * mpmath.mpf(str(h)))
    halved = (8 * (e[1] - e[-1]) - (e[2] - e[-2])) / (6 * mpmath.mpf(str(h)))
    return {"component": [1, 2], "step": str(h),
            "difference": mpmath.nstr(full, 60, min_fixed=1, max_fixed=0),
            "estimate": mpmath.nstr(abs(full - halved), 5, min_fixed=1, max_fixed=0)}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("binaries", type=Path, help="directory of a Release build's executables (mpfr)")
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--cases", nargs="*", default=list(CASES))
    args = parser.parse_args()
    binaries = args.binaries.resolve()
    result = {"generator": "tools/reference/scf-gradient-test-values.py", "bits": BITS, "step": str(STEP),
              "half_step": str(STEP / 2), "quarter_step": str(STEP / 4), "floor": str(FLOOR), "thresholds": tight_thresholds(), "cases": {}}
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        for case in args.cases:
            print(f"case {case}", file=sys.stderr, flush=True)
            result["cases"][case] = case_values(binaries, case, pool)
    result["h2_paired_oracle"] = h2_paired_oracle(binaries)
    json.dump(result, sys.stdout, indent=1)
    sys.stdout.write("\n")


if __name__ == "__main__":
    main()
