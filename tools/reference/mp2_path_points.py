"""What mp2-path-checks.py and mp2-path-calibration.py need: molecules, runs of the programs kept in a directory, exact
numbers of their outputs, and the electronic state of a determinant, compared with that of another one. Standard library
only; tests/test_mp2_path_tools.py plants faults in what is read.

A state is compared in binary64, which is enough to tell states apart; energies and gradients are exact fractions.
"""
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal, getcontext
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import mkdtemp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mahoqc_regression import exact  # noqa: E402

getcontext().prec = 400
BITS = {'binary32': 24, 'binary64': 53, 'binary128': 113}
CHARGES = {'H': 1, 'C': 6, 'N': 7, 'O': 8}
LIMIT = math.sqrt(0.5)  # of c and mu, that of the programs
# Of an eigenvalue of the unrelaxed density in the occupied space from one: at most for a frozen orbital, at least for an
# active one. Found over all runs: 1.7e-8 and 4.2e-3.
FROZEN, ACTIVE = 1e-6, 1e-3

WATER = [['0.0625', '-0.03125', '0.125'], ['0.25', '1.4375', '-0.875'], ['-0.125', '-1.375', '-0.9375']]
NH2 = [['0.02', '0.05', '0'], ['1.55', '0', '1.20'], ['-1.45', '0', '1.15']]
OH = [['0', '0.125', '0'], ['0.3125', '0', '1.875']]
# OH in 2Pi. On its axis or near the optimized distance the default start ends in 2Sigma+, 0.15 hartree higher.
PI = {'held': {'enabled': True, 'subgroup': 'C2v', 'occupations': [
    {'species': 'R1.2', 'alpha': 1, 'beta': 1}, {'species': 'R1.3', 'alpha': 1, 'beta': 0},
    {'species': 'R1.4', 'alpha': 3, 'beta': 3}]}}


def case(elements, places, basis, method, multiplicity=1, core=0, **more):
    return {'elements': elements, 'places': [[Fraction(x) for x in p] for p in places], 'basis': basis, 'method': method,
            'multiplicity': multiplicity, 'core': core} | more


def text(x):
    """The decimal text of a fraction, exact if its denominator has the factors 2 and 5 alone."""
    return str(Decimal(x.numerator) / Decimal(x.denominator))


def power(e, exponent):
    return text(Fraction(Decimal(e.numerator) / Decimal(e.denominator)) if exponent == 1 else
                Fraction((Decimal(e.numerator) / Decimal(e.denominator)) ** Decimal(exponent)))


def document(case, positions, scalar='binary64', bits=None, tight=False, core=None, limits=None, **sections):
    """An input for one geometry. `tight`: the thresholds of the energy differences, e^(9/10) and e^(4/5). Symmetry is
    off, unless the case is `held` in its state by fixed occupations."""
    numerics = {'scalar_type': scalar} | ({'precision_bits': bits} if bits else {})
    limits = dict(limits or {}) | ({'overlap_eigenvalue': case['cutoff']} if 'cutoff' in case else {})
    if tight:
        e = Fraction(2) ** (1 - bits)
        limits |= {'energy_change': power(e, '0.9'), 'orbital_gradient': power(e, '0.8')}
    return {'schema': {'name': 'mahoqc-input', 'version': 2},
            'system': {'charge': 0, 'multiplicity': case.get('multiplicity', 1), 'geometry': {'unit': 'bohr', 'atoms': [
                {'element': e, 'position': [text(x) for x in p]} for e, p in zip(case['elements'], positions)]}},
            'basis': {'name': case['basis']}, 'method': {'name': case['method']},
            'mp2': {'frozen_core': case['core'] if core is None else core}, 'symmetry': case.get('held', {'enabled': False}),
            'numerics': numerics | ({'thresholds': limits} if limits else {}), 'output': {'prefix': 'run'}} | sections


def one_gradient(doc, orbitals=False):
    """The same for mahoqc-mp2-gradient, whose response gets the threshold of the orbital gradient."""
    limits = dict(doc['numerics'].get('thresholds', {}))
    if 'orbital_gradient' in limits:
        limits.setdefault('mp2_response', limits['orbital_gradient'])
    doc = doc | {'numerics': doc['numerics'] | ({'thresholds': limits} if limits else {})}
    return doc | ({'mp2_gradient': {'density': {'write': ['unrelaxed_mo']}}} if orbitals else {})


def path(case, scalar='binary64', bits=None, limits=None, places=None, core=None, **sections):
    """An input for mahoqc-optimize or mahoqc-frequencies with MP2, symmetry off."""
    return document(case, places or case['places'], scalar, bits, core=core, limits=limits, symmetry={'enabled': False},
                    method={'name': case['method'], 'correlation': 'mp2'}, **sections)


class Output:
    def __init__(self, folder):
        self.folder = folder
        self.document = json.loads((folder / 'out.json').read_text(encoding='utf-8'), parse_float=str)
        if self.document['status'] != 'success':
            raise RuntimeError(f'{folder}: an output without success')
        self.results = self.document['results']
        self.scalar = self.document['input']['numerics']['scalar_type']

    def number(self, node):
        """The number of the type that was printed: the text rounded to the type, exactly."""
        x = Fraction(node['value'] if isinstance(node, dict) else node)
        return exact.round_to_binary(x, self.scalar) if self.scalar in BITS else x

    def numbers(self, node):
        """All elements of an array, inline or in a file, column after column."""
        if 'values' in node:
            out = [self.number(x) for x in node['values']]
        else:
            data = (self.folder / node['file']).read_bytes()
            if hashlib.sha256(data).hexdigest() != node['sha256']:
                raise RuntimeError(f'{node["file"]}: another checksum than in the output')
            if self.scalar == 'mpfr':
                out = [Fraction(x.decode()) for x in data.split(b'\n')[:-1]]
            else:
                size = {'binary32': 4, 'binary64': 8, 'binary128': 16}[self.scalar]
                out = [exact.decode_binary(data[i:i + size], self.scalar) for i in range(0, len(data), size)]
        if len(out) != math.prod(node['shape']):
            raise RuntimeError(f'an array of {len(out)} numbers with the shape {node["shape"]}')
        return out

    def limit(self, name):
        return self.number(self.document['thresholds'][name])

    def positions(self, geometry='geometry'):
        return [[self.number(x) for x in a['position']] for a in self.results[geometry]['atoms']]


def checksum(*files):
    """Of the contents of files, in this order."""
    total = hashlib.sha256()
    for file in files:
        total.update(hashlib.sha256(Path(file).read_bytes()).digest())
    return total.hexdigest()


class Runs:
    """Outputs in a directory, each under the checksum of its program and its input, so that an interrupted command can
    be given again. A failed run is not kept. `keep` is false for a directory that is removed: nothing is hashed then."""

    def __init__(self, bins, work, jobs, keep=True):
        self.bins, self.work, self.pool = Path(bins).resolve(), Path(work).resolve(), ThreadPoolExecutor(jobs)
        self.work.mkdir(parents=True, exist_ok=True)
        self.keep, self.sums, self.futures = keep, {}, {}

    def submit(self, program, doc):
        """From one thread alone."""
        key = program + json.dumps(doc, sort_keys=True)
        if key not in self.futures:  # one input can belong to two comparisons
            if program not in self.sums:
                self.sums[program] = (hashlib.sha256((self.bins / f'mahoqc-{program}').read_bytes()).hexdigest()
                                      if self.keep else program)
            self.futures[key] = self.pool.submit(self._run, program, doc)
        return self.futures[key]

    def _run(self, program, doc):
        def calculate(part):
            done = subprocess.run([self.bins / f'mahoqc-{program}', 'input.json'], cwd=part, capture_output=True, text=True,
                                  check=False)
            finished(f'mahoqc-{program}', done, part)
        return Output(self.kept(self.sums[program] + json.dumps(doc, sort_keys=True), doc, calculate))

    def kept(self, key, doc, calculate):
        """The directory of a finished calculation, which gets all its files at once."""
        folder = self.work / hashlib.sha256(key.encode()).hexdigest()[:32]
        if not folder.exists():
            part = Path(mkdtemp(suffix='.part', dir=self.work))  # another command can do the same run
            (part / 'input.json').write_text(json.dumps(doc), encoding='utf-8')
            try:
                calculate(part)
                part.rename(folder)
            except OSError:  # it was faster
                shutil.rmtree(part)
                if not folder.exists():
                    raise
            except RuntimeError:
                shutil.rmtree(part)
                raise
        if json.loads((folder / 'input.json').read_text(encoding='utf-8')) != doc:
            raise RuntimeError(f'{folder.name}: a kept run with another input')
        return folder


def finished(what, done, part):
    """Keeps the output of a program that has ended with success."""
    try:
        out = json.loads(done.stdout)
    except ValueError:
        raise RuntimeError(f'{what}: no output, exit status {done.returncode}') from None
    if done.returncode or out['status'] != 'success':
        raise RuntimeError(f'{what}: {out.get("error")}')
    (part / 'out.json').write_text(done.stdout, encoding='utf-8')


# ---- small matrices, lists of columns -------------------------------------------------------------


def dot(a, b):
    return math.fsum(x * y for x, y in zip(a, b, strict=True))


def times(a, b):
    """a^T b."""
    return [[dot(p, q) for p in a] for q in b]


def combine(a, m):
    """a m."""
    return [[math.fsum(a[k][i] * column[k] for k in range(len(a))) for i in range(len(a[0]))] for column in m]


def eigen(matrix):
    """Eigenvalues, ascending, and vectors of a symmetric matrix by plane rotations."""
    n = len(matrix)
    a, v = [list(x) for x in matrix], [[float(i == j) for i in range(n)] for j in range(n)]
    for _ in range(60):
        if max((abs(a[p][q]) for p in range(n) for q in range(p)), default=0) < 1e-17 * (max(abs(a[i][i]) for i in range(n)) or 1):
            break
        for p in range(n):
            for q in range(p):
                if a[p][q] == 0:
                    continue
                angle = 0.5 * math.atan2(2 * a[p][q], a[q][q] - a[p][p])
                c, s = math.cos(angle), math.sin(angle)
                for x in (a, v):
                    x[p], x[q] = ([c * y - s * z for y, z in zip(x[p], x[q])], [s * y + c * z for y, z in zip(x[p], x[q])])
                for x in a:
                    x[p], x[q] = c * x[p] - s * x[q], s * x[p] + c * x[q]
    order = sorted(range(n), key=lambda i: a[i][i])
    return [a[i][i] for i in order], [v[i] for i in order]


def singular_values(m):
    """Ascending; m is a list of columns."""
    if not m or not m[0]:
        return []
    m = m if len(m) <= len(m[0]) else [list(x) for x in zip(*m)]
    return [math.sqrt(max(0.0, x)) for x in eigen(times(m, m))[0]]


# ---- the state of a determinant -------------------------------------------------------------------


class State:
    """Occupied, frozen and active orbitals of each spin, in binary64. For ROHF the semicanonical frozen orbitals are
    no columns of a file: they span the space in which the unrelaxed density has the eigenvalue one, since no excitation
    leaves a frozen orbital."""

    def __init__(self, out, overlap):
        r = out.results
        if 'final_scf' in r:  # of an optimization
            r = r['final_scf'] | {'mp2': r['final_mp2'], 'mp2_gradient': r['final_mp2_gradient']}
        self.out, self.overlap = out, overlap
        self.rank = r['orthogonalization']['retained_count']
        self.counts = tuple(r['electron_counts'][k] for k in ('n_alpha', 'n_beta'))
        k = r['orthogonalization']['ao_count']
        self.places = []  # of the p functions, three for each shell in the order x, z, y
        for shell in r['basis']['shells']:
            if shell['angular_momentum'] > 1:
                self.places = None
                break
            if shell['angular_momentum'] == 1:
                self.places.append(shell['first_spherical_function'])
        given = out.document['input']
        self.method, core = given['method']['name'], given['mp2']['frozen_core']
        electrons = sum(CHARGES[x['element']] for x in given['system']['geometry']['atoms']) - given['system']['charge']
        open_shells = given['system']['multiplicity'] - 1
        if self.counts != ((electrons + open_shells) // 2, (electrons - open_shells) // 2):
            raise RuntimeError(f'{self.counts} electrons, not those of the input')
        self.spins, self.gaps = [], []
        for s, spin in enumerate(('alpha', 'beta')):
            orbitals = r['orbitals']['spatial' if self.method != 'uhf' else spin]
            c = [float(x) for x in out.numbers(orbitals['coefficients'])]
            own = r['mp2'][spin]
            # With symmetry the occupied and the frozen orbitals need not be the first ones; here they are.
            occupied = [i for i, x in enumerate(orbitals['occupations']) if x > (s if self.method == 'rohf' else 0)]
            order = occupied if self.method == 'rohf' else own['frozen'] + [i for i in occupied if i not in own['frozen']]
            columns = [c[k * i:k * (i + 1)] for i in order]
            if len(columns) != self.counts[s] or len(own['frozen']) != core:
                raise RuntimeError(f'{spin}: {len(columns)} occupied and {len(own["frozen"])} frozen orbitals')
            for key, needed in (('gap', 0 < self.counts[s] < self.rank), ('freeze_gap', 0 < core < self.counts[s])):
                gap = None if own[key] is None else float(out.number(own[key]))
                if needed and (gap is None or not gap > 0):
                    raise RuntimeError(f'{spin}: {key} {gap}')
                self.gaps += [gap] if needed else []
            frozen = list(range(core))
            if self.method == 'rohf' and 0 < len(frozen) < len(columns):
                file = r['mp2_gradient']['density']['side_cars']['unrelaxed_mo']
                n, g = file['packing']['orbitals'], out.numbers(file)
                g = g[n * (n + 1) // 2:] if spin == 'alpha' else g
                density = [[float(g[min(i, j) + max(i, j) * (max(i, j) + 1) // 2] - (i == j)) for i in range(len(columns))]
                           for j in range(len(columns))]
                values, vectors = eigen(density)
                order = sorted(range(len(values)), key=lambda i: abs(values[i]))
                last, first = (abs(values[order[i]]) for i in (core - 1, core))
                if last > FROZEN or first < ACTIVE:
                    raise RuntimeError(f'{spin}: frozen orbitals {last:.2g}, active ones {first:.2g} from the occupation one')
                columns = combine(columns, [vectors[i] for i in order])
            self.spins.append((columns, frozen))

    def metric(self, columns):
        return [[dot(row, x) for row in self.overlap] for x in columns]

    def odd(self, positions):
        """Occupied orbitals of each spin that are odd under the reflection in the plane of three nuclei, or that have a
        node along the axis of two: for functions s and p, by the projector on the p functions."""
        at = [[float(x) for x in p] for p in positions]
        a = [x - y for x, y in zip(at[1], at[0])]
        if len(at) > 2:
            b = [x - y for x, y in zip(at[2], at[0])]
            a = [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
        square = dot(a, a)
        out = []
        for columns, _ in self.spins:
            total = 0
            for x, sx in zip(columns, self.metric(columns)):
                for first in self.places:
                    v, w = ([y[first], y[first + 2], y[first + 1]] for y in (x, sx))
                    along = dot(a, v) * dot(a, w) / square
                    total += along if len(at) > 2 else dot(v, w) - along
            out.append(total)
        return out

    def turned(self, other, axis):
        """The orbitals of `other` turned about the axis of a linear molecule so that they come nearest to these: an
        electron missing in a pi level costs no energy to turn."""
        length = math.sqrt(dot(axis, axis))
        u = [x / length for x in axis]

        def turn(columns, part):
            result = []
            for x in columns:
                y = [0.0] * len(x) if part else list(x)
                for first in self.places:
                    v = [x[first], x[first + 2], x[first + 1]]
                    along = dot(u, v)
                    new = ([along * a for a in u], [b - along * a for a, b in zip(u, v)],
                           [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]])[part]
                    y[first], y[first + 2], y[first + 1] = new
                result.append(y)
            return result
        form = [[0.0, 0.0], [0.0, 0.0]]
        for (mine, _), (theirs, _) in zip(self.spins, other.spins):
            sc = self.metric(mine)
            m = [[x for column in times(sc, turn(theirs, part)) for x in column] for part in (1, 2)]
            for i in range(2):
                for j in range(2):
                    form[i][j] += dot(m[i], m[j])
        c, s = eigen(form)[1][1]
        return [([[a + c * b + s * d for a, b, d in zip(*three)] for three in zip(*(turn(x, part) for part in range(3)))], f)
                for x, f in other.spins]

    def against(self, other, axis=None):
        """Smallest c and largest mu (PTH-EQ-002) of the orbitals of `other`, carried to this geometry, over the spins."""
        smallest, largest = 1.0, 0.0
        for (mine, frozen), (theirs, theirs_frozen) in zip(self.spins, self.turned(other, axis) if axis else other.spins):
            if not mine:
                continue
            if frozen != theirs_frozen or len(mine) != len(theirs):
                raise RuntimeError('other numbers of orbitals')
            values, vectors = eigen(times(theirs, self.metric(theirs)))
            root = [[math.fsum(v[i] * v[j] / math.sqrt(x) for x, v in zip(values, vectors)) for i in range(len(values))]
                    for j in range(len(values))]
            m = times(self.metric(mine), combine(theirs, root))
            smallest = min(smallest, singular_values(m)[0])
            n = len(frozen)
            for block in ([x[:n] for x in m[n:]], [x[n:] for x in m[:n]]):
                largest = max(largest, *singular_values(block), 0.0)
        return smallest, largest

    def same(self, other, what, axis=None):
        """The conditions of the plan; an exception makes the comparison invalid."""
        if (self.rank, self.counts) != (other.rank, other.counts):
            raise RuntimeError(f'{what}: another rank or other numbers of electrons')
        c, mu = self.against(other, axis)
        if not c >= LIMIT or not mu <= LIMIT:
            raise RuntimeError(f'{what}: another state, c {c:.6f}, mu {mu:.6f}')
        return c, mu


def overlap_of(runs, doc):
    """A future with the overlap matrix as rows."""
    keep = {k: doc[k] for k in ('schema', 'system', 'output')}
    future = runs.submit('integrals', keep | {'basis': doc['basis'] | {'functions': 'spherical'},
                                              'numerics': {'scalar_type': 'binary64'}})

    def read():
        out = future.result()
        s = [float(x) for x in out.numbers(out.results['spherical']['overlap'])]
        n = math.isqrt(len(s))
        return [s[n * i:n * (i + 1)] for i in range(n)]
    return read
