"""SCF density alignment for regressions and offline branch diagnostics."""

from fractions import Fraction
from math import isqrt
from pathlib import Path

from .exact import parse_scalar_tag
from .quantities import Quantity, read_quantity

ROOT = Path(__file__).resolve().parents[2]
OH_ALIGNMENT = "oh_sto3g_azimuth"
OH_DENSITIES = tuple(f"results.densities.{name}" for name in ("total", "alpha", "beta"))
# Zero-based O transverse p indices in the spherical STO-3G OH fixtures.
OH_TRANSVERSE = (2, 4)
OH_SIZE = 6


class CheckError(Exception):
    """An offline check was unable to obtain usable data."""


def align_oh_regression(output, reference):
    """Rotate all three output densities into the reference beta azimuth."""
    for quantities in (output, reference):
        if any(q.shape != (OH_SIZE, OH_SIZE) or q.is_complex for q in quantities.values()):
            raise CheckError("OH azimuth alignment requires real 6-by-6 densities")

    a, b = OH_TRANSVERSE

    def line(quantities):
        beta = quantities[OH_DENSITIES[-1]].values
        pivot = max(OH_TRANSVERSE, key=lambda i: beta[i + OH_SIZE * i])
        x, y = (beta[i + OH_SIZE * pivot] for i in OH_TRANSVERSE)
        scale = max(abs(x), abs(y))
        if not scale:
            raise CheckError("OH azimuth alignment found no occupied transverse beta line")
        return x / scale, y / scale

    x, y = line(output)
    u, v = line(reference)
    dot, cross = x * u + y * v, x * v - y * u
    if not dot or not cross:
        norm = abs(dot or cross)  # Identity and quarter turns remain exact.
    else:
        square = dot * dot + cross * cross
        # The scaled directions have norms >= 1. Truncating their product norm
        # at 320 fractional bits leaves ample guard bits for all fixture types.
        scale = 1 << 320
        norm = Fraction(isqrt((square.numerator * scale**2) // square.denominator), scale)
    c, s = dot / norm, cross / norm

    def rotate(c, s):
        rows = [((i, 1),) for i in range(OH_SIZE)]
        rows[a], rows[b] = ((a, c), (b, -s)), ((a, s), (b, c))
        return {path: Quantity(q.unit, q.shape, False, [
            sum(ri * q.values[i + OH_SIZE * j] * rj for i, ri in row for j, rj in col)
            for col in rows for row in rows]) for path, q in output.items()}

    def error(candidate):
        return sum((out - ref)**2 for path in OH_DENSITIES
                   for out, ref in zip(candidate[path].values, reference[path].values))

    return min((rotate(c, s), rotate(-c, -s)), key=error)


def successful_cases(tree):
    names = dict(tree.milestones()).get("M3", ())
    return [case for name in names if (case := tree.load_case(name)).comparison.quantities]


def run(tree, case, tag, executable, work):
    from .tree import run_case

    result = run_case(tree, case, parse_scalar_tag(tag), executable, work)
    if result.problems:
        raise CheckError(f"{case.name} ({tag}, {executable.name}): {'; '.join(result.problems)}")
    return result


def array(value, run):
    import numpy as np

    quantity = read_quantity(value, "SCF verification array", run.side_car_directory)
    data = np.array([float(x) for x in quantity.values]).reshape(quantity.shape, order="F")
    if not np.isfinite(data).all():
        raise CheckError("nonfinite verification array")
    return data


def spin_densities(run):
    import numpy as np

    d = run.document["results"]["densities"]
    if "alpha" not in d:
        paired = array(d["total"], run) / 2
        return np.stack((paired, paired))
    return np.stack([array(d[spin], run) for spin in ("alpha", "beta")])


def occupations(results):
    o = results["orthogonalization"]
    c = results["electron_counts"]
    return tuple(int(x.text) for x in (o["ao_count"], o["retained_count"], c["n_alpha"], c["n_beta"]))


def align_oh(densities):
    import numpy as np

    # The occupied beta transverse line fixes an azimuth; rotate both spins.
    a, b = OH_TRANSVERSE
    beta = densities[1]
    pivot = max((a, b), key=lambda i: beta[i, i])
    xy = beta[[a, b], pivot]
    length = np.linalg.norm(xy)
    if not length:
        return densities  # no line: the full projector comparison will expose a different branch
    x, y = xy / length
    rotation = np.eye(beta.shape[0])
    rotation[np.ix_([a, b], [a, b])] = [[x, y], [-y, x]]
    return rotation @ densities @ rotation.T


def projector_distances(left, right, overlap, oh=False):
    import numpy as np

    if oh:
        left, right = align_oh(left), align_oh(right)
    eigenvalues, vectors = np.linalg.eigh(overlap)
    if np.any(eigenvalues <= 0):
        raise CheckError("common overlap is not positive definite")
    root = (vectors * np.sqrt(eigenvalues)) @ vectors.T
    return np.linalg.norm(root @ (left - right) @ root, axis=(1, 2))
