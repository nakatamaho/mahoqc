#!/usr/bin/env python3
"""Open-shell UHF/ROHF companion to scf-paired-oracle.py, using M2 integrals only.

SCF-EQ-101: evaluate occupied spin pairs by deleting holes from a fixed
reference determinant. Search independently over the normalized sigma holes,
not by diagonalizing a Fock operator or following the SCF trajectory.
"""

import argparse
from itertools import product
import json
from pathlib import Path
import subprocess
import tempfile

import mpmath as mp


def integral_input(case, bits, bond="1.85"):
    atoms = [{"element": {"h": "H", "li": "Li", "oh": "O"}[case], "position": [0, 0, 0]}]
    if case == "oh":
        atoms.append({"element": "H", "position": [0, 0, bond]})
    return {"schema": {"name": "mahoqc-input", "version": 2},
            "system": {"geometry": {"unit": "bohr", "atoms": atoms}, "charge": 0, "multiplicity": 2},
            "basis": {"name": "sto-3g"}, "output": {"inline_limit": 4096},
            "numerics": {"scalar_type": "mpfr", "precision_bits": bits, "threads": 1}}


def expectation(h, eri, full, dimensions, nuclear, step, signs=(-1, -1), pivots=(-1, -1),
                shared_hole=False):
    """Direct spin-pair expectation in a common orthonormal orbital basis."""
    k = h.rows
    one_full = sum(h[i, i] for spin in full for i in spin)
    states = [(s, i) for s, spin in enumerate(full) for i in spin]
    two_full = sum(eri[i, i, j, j] - (eri[i, j, j, i] if s == t else 0)
                   for n, (s, i) in enumerate(states) for t, j in states[:n])
    # Deleting a hole subtracts its interaction with the full determinant.
    # Same-spin self terms vanish, and an opposite-spin deleted pair must
    # be added back once because it was deleted twice.
    interactions = [mp.matrix([[sum(eri[i, j, l, l] - (eri[i, l, l, j] if s == t else 0)
                                     for t, l in states) for j in range(d)] for i in range(d)]) if d else None
                    for s, d in enumerate(dimensions)]
    pairs = list(product(range(dimensions[0]), repeat=2))
    pairs_b = list(product(range(dimensions[1]), repeat=2))
    cross = [[eri[i, j, l, m] for l, m in pairs_b] for i, j in pairs]

    def evaluate(*x):
        offset = 0
        holes = []
        one, two = one_full, two_full
        for d, interaction, sign, pivot in zip(dimensions, interactions, signs, pivots):
            if not d:
                holes.append(mp.matrix(0, 1))
                continue
            coordinates = list(x[offset:offset+d-1])
            coordinates.insert(pivot % d, 1)
            v = mp.matrix(coordinates)
            if not shared_hole:
                offset += d - 1
            v /= mp.norm(v)
            holes.append(v)
            one += sign * (v.T * h[:d, :d] * v)[0]
            two += sign * (v.T * interaction * v)[0]
        a, b = holes
        if pairs and pairs_b:
            q = [b[l]*b[m] for l, m in pairs_b]
            two += signs[0]*signs[1]*sum(a[i]*a[j]*sum(w*v for w, v in zip(row, q))
                                         for (i, j), row in zip(pairs, cross))
        # In the doublet models beta lies in the full alpha reference
        # space. Only the alpha hole contributes to the spin-raising norm.
        spin = mp.mpf(3)/4
        if pairs and not shared_hole:
            projection = (a.T * b)[0]**2
            spin += 1 - projection if signs[1] < 0 else projection
        return one, two, nuclear, spin

    def energy(*x):
        return sum(evaluate(*x)[:3])

    n = max(dimensions)-1 if shared_hole else sum(max(0, d-1) for d in dimensions)
    if not n:
        return evaluate()

    def gradient(*x):
        return [(energy(*x[:j], x[j]+step, *x[j+1:]) - energy(*x[:j], x[j]-step, *x[j+1:]))/(2*step)
                for j in range(n)]

    tolerance = mp.sqrt(mp.eps) * 16
    def hessian_at(x):
        def partial(i, j):
            return mp.diff(energy, tuple(x), tuple(int(l == i) + int(l == j) for l in range(n)))
        result = mp.matrix(n)
        for i in range(n):
            for j in range(i+1):
                result[i, j] = result[j, i] = partial(i, j)
        return result

    roots = []
    for shift in (0, mp.mpf("0.04"), mp.mpf("-0.04")):
        # Enter the basin of a minimum before refining the stationary root.
        # Take descent steps on the direct expectation at modest precision.
        with mp.workprec(64):
            x = mp.matrix([shift * (-1)**i for i in range(n)])
            for _ in range(40):
                g = mp.matrix([mp.diff(energy, tuple(x), tuple(int(i == j) for j in range(n)))
                               for i in range(n)])
                if mp.norm(g) < mp.mpf("1e-7"):
                    break
                values, u = mp.eigsy(hessian_at(x))
                direction = u * mp.matrix([a/max(abs(v), mp.mpf("0.01"))
                                           for a, v in zip(u.T * g, values)])
                delta = direction / max(1, mp.norm(direction))
                e = energy(*x)
                while energy(*(x-delta)) >= e:
                    delta /= 2
                    assert mp.norm(delta) > mp.eps
                x -= delta
        root = tuple(mp.findroot(gradient, tuple(x), tol=tolerance**2, maxsteps=20))
        assert max(map(abs, gradient(*root))) < tolerance
        assert min(mp.eigsy(hessian_at(root), eigvals_only=True)) > 0
        roots.append(root)
    root = min(roots, key=lambda x: energy(*x))
    assert all(abs(energy(*x) - energy(*root)) < tolerance for x in roots)
    return evaluate(*root)


def oracle(program, case, bits, step, rohf=False, bond="1.85"):
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "input.json"
        path.write_text(json.dumps(integral_input(case, bits, bond)), encoding="utf-8")
        arrays = json.loads(subprocess.check_output([program, path], text=True))["results"]["spherical"]
    k = arrays["overlap"]["shape"][0]
    def matrix(key):
        data = list(map(mp.mpf, arrays[key]["values"]))
        return mp.matrix([[data[i+k*j] for j in range(k)] for i in range(k)])

    s = matrix("overlap")
    h = matrix("kinetic_energy") + matrix("nuclear_attraction")
    # OH: m = -1,+1 are the degenerate transverse O functions; choose
    # one fixed azimuth for beta. Li: restrict to the two radial s AOs.
    indices = {"h": [0], "li": [0, 1], "oh": [0, 1, 3, 5, 2, 4]}[case]
    m = len(indices)
    ns = m-2 if case == "oh" else m
    radial_s = mp.matrix([[s[i, j] for j in indices[:ns]] for i in indices[:ns]])
    radial_h = mp.matrix([[h[i, j] for j in indices[:ns]] for i in indices[:ns]])
    y = mp.inverse(mp.cholesky(radial_s).T)
    _, u = mp.eigsy(y.T * radial_h * y)
    radial = y * u
    c = mp.matrix(k, m)
    for i, index in enumerate(indices):
        if i < ns:
            for j in range(ns):
                c[index, j] = radial[i, j]
        else:
            c[index, i] = 1/mp.sqrt(s[index, index])
    flat = list(map(mp.mpf, arrays["electron_repulsion"]["values"]))
    tensor = {index: flat[sum(i*k**axis for axis, i in enumerate(index))]
              for index in product(range(k), repeat=4)}
    for axis in range(4):
        tensor = {index: sum(c[i, index[axis]]*tensor[index[:axis]+(i,)+index[axis+1:]] for i in range(k))
                  for index in product(*(range(m if j <= axis else k) for j in range(4)))}
    full, dims = {"h": ((range(1), range(0)), (0, 0)),
                  "li": ((range(2), range(2)), (0, 2)),
                  "oh": ((range(6), range(5)), (4, 4))}[case]
    nuclear = 8/mp.mpf(bond) if case == "oh" else mp.mpf(0)
    # ROH-EQ-001: OH's occupied sigma space is shared. Deleting the
    # same normalized sigma orbital from each reference enforces nesting;
    # the remaining open orbital is the transverse pi orbital absent from beta.
    # H and Li already have nested occupied spaces in these symmetry branches.
    one, two, nuclear, spin = expectation(c.T*h*c, tensor, full, dims, nuclear, step,
                                        shared_hole=rohf and case == "oh")
    return {key: mp.nstr(value, 135) for key, value in zip(
        ("one_electron", "two_electron", "nuclear_repulsion", "total", "spin_squared"),
        (one, two, nuclear, one+two+nuclear, spin))}


def toy_model(step):
    # One alpha hole and one beta particle independently rotate in three
    # dimensions. For zero ERIs the Rayleigh bounds are sharp at the
    # lowest core filling. Also check the same branch with on-site repulsion.
    h = mp.diag([3, -1, -2])
    for repulsion in (0, mp.mpf(1)/4):
        eri = dict.fromkeys(product(range(3), repeat=4), 0)
        eri[2, 2, 2, 2] = repulsion
        one, two, nuclear, spin = expectation(h, eri, (range(3), ()), (3, 3), 0, step,
                                             signs=(-1, 1), pivots=(0, 2))
        assert abs(one+5) < mp.sqrt(mp.eps) and abs(two-repulsion) < mp.sqrt(mp.eps)
        assert nuclear == 0 and abs(spin-mp.mpf(3)/4) < mp.sqrt(mp.eps)


def rohf_toy_model(step):
    # SCF-EQ-101 on a three-orbital shared orthogonal frame. Separate the
    # classes energetically; also check a nonzero on-site interaction.
    h = mp.diag([-2, -1, 3])
    for repulsion in (0, mp.mpf(1)/4):
        def energy(*angles):
            c = mp.eye(3)
            for (i, j), t in zip(((0, 1), (0, 2), (1, 2)), angles):
                g = mp.eye(3)
                g[i, i] = g[j, j] = mp.cos(t)
                g[j, i], g[i, j] = mp.sin(t), -mp.sin(t)
                c *= g
            # Alpha occupies columns 0 and 1; beta occupies 0. At one
            # site the same-spin direct and exchange terms cancel exactly.
            return (2*(c[:, 0].T*h*c[:, 0])[0] + (c[:, 1].T*h*c[:, 1])[0] +
                    repulsion*c[0, 0]**2*(c[0, 0]**2+c[0, 1]**2))

        def gradient(*angles):
            return [(energy(*angles[:j], angles[j]+step, *angles[j+1:]) -
                     energy(*angles[:j], angles[j]-step, *angles[j+1:]))/(2*step) for j in range(3)]

        tolerance = mp.sqrt(mp.eps)*16
        for start in ((0, 0, 0), ("0.08", "-0.07", "0.09"), ("-0.12", "0.04", "0.11")):
            root = tuple(mp.findroot(gradient, tuple(map(mp.mpf, start)), tol=tolerance**2, maxsteps=40))
            hessian = mp.matrix([[mp.diff(energy, root, tuple(int(k == i)+int(k == j) for k in range(3)))
                                  for j in range(3)] for i in range(3)])
            assert min(mp.eigsy(hessian, eigvals_only=True)) > 0
            assert max(map(abs, gradient(*root))) < tolerance
            assert abs(energy(*root) - (-5+repulsion)) < tolerance


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("integrals", type=Path)
    parser.add_argument("--bits", type=int, default=768)
    parser.add_argument("--method", choices=("uhf", "rohf"), default="uhf")
    parser.add_argument("--oh-slopes", action="store_true",
                        help="M5: difference minimized OH energies along the bond at 1.85 bohr")
    args = parser.parse_args()
    with mp.workprec(args.bits + 64):
        step = mp.ldexp(1, -args.bits//2)
        if args.oh_slopes:
            # GRD-EQ-005: H z derivative, independently of the SCF solver.
            def energy(offset):
                bond = mp.nstr(mp.mpf("1.85") + offset, 20)
                return mp.mpf(oracle(args.integrals.resolve(), "oh", args.bits, step,
                                     rohf=args.method == "rohf", bond=bond)["total"])

            for h in map(mp.mpf, ("1e-5", "5e-6")):
                print(args.method, h, mp.nstr((energy(h) - energy(-h)) / (2*h), 24))
            return
        if args.method == "rohf":
            rohf_toy_model(step)
        else:
            toy_model(step)
        print(json.dumps({case: oracle(args.integrals.resolve(), case, args.bits, step,
                                       rohf=args.method == "rohf")
                          for case in ("h", "li", "oh")}, indent=2))


if __name__ == "__main__":
    main()
