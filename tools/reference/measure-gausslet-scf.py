#!/usr/bin/env python3
"""Measurements of G4, part C, through mahoqc-gausslet-scf.

Plan and limits: docs/verification/gausslet-executable.md, "Precision of a whole calculation" and
"Other measurements"; the limits are not changed here. Equations: GRH-EQ-002 and GRH-EQ-009 of
docs/formulation/gausslet/gausslet-rhf.md, GPB-EQ-004 and GPB-EQ-006 of
docs/formulation/gausslet/product-basis.md. This is numerics, not symbolic proof.

  list    the runs with their estimated times
  run     starts the program for each run that has no result yet, and the probe of the export
          (test_gausslet_data) on its files. A result belongs to the digests of program and input
          and is not computed again while they stay
  judge   reads the results and compares them with the limits of the plan. Needs NumPy with an
          80-bit long double. Exit status 1 unless every limit is met
  rules   the judgement on made-up numbers just inside and just outside of each limit

--small puts small sets in place of the full systems, to try the whole way in minutes. Its numbers
have no physical meaning, and the smallest curvature is that of the full systems.

Independent of the program in the judgement: tools/symbolic/read_gausslet.py with exact fractions
for the small sets, and for all others the energy of the exported orbitals formed here from the
exported arrays with 64 bits.
"""
import argparse
import contextlib
import hashlib
import io
import json
import math
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from pathlib import Path
from types import SimpleNamespace

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT/'tools'), str(ROOT/'tools/symbolic')]
import read_gausslet  # noqa: E402
from mahoqc_regression import jsontext  # noqa: E402
from read_gausslet import nearest  # noqa: E402

BITS = {'binary32': 24, 'binary64': 53, 'binary128': 113, 'mpfr': 256}
TYPES = {p: name for name, p in BITS.items()}
SAMPLE = ROOT/'samples/G000004/gausslet-he/input.json'  # the candidate settings

# Record of G3 (docs/verification/gausslet-rhf.md, "The four systems" and "Proposed reference
# energies"), gamma = 0.28, start S1: the smallest curvature lambda_1; energy, residual and typical
# rounding with all bits, from the stored results of its tests; reference energy. Hartree.
CURVATURE = {'He': '0.78921', 'H2': '0.48481', 'Be': '0.22088', 'LiH': '0.15839'}
G3 = {'He': ('-0x1.6e4a22a334cb4p+1', 1.7557540724002553e-08, 3.284382064848232e-13),
      'H2': ('-0x1.223469a50bfa4p+0', 1.8944455976807345e-08, 2.3148337076751645e-13),
      'Be': ('-0x1.d2543d9477e46p+3', 3.7887001811697794e-08, 1.8652551665832593e-12),
      'LiH': ('-0x1.ff2eff321dd9ap+2', 5.1427780374735024e-08, 1.5199840390283152e-12)}
REFERENCE = {'H2': '-1.1336295714684', 'LiH': '-7.9873522372211'}
# For --small, He only: exact energy of S1 in binary64 in the record of part A, whose threshold was
# 1.3e-6 hartree; the residual is replaced by this threshold.
SMALL_G3 = {'He': ((-2.856325523771209).hex(), 1.3e-06, 2.8e-13)}

# Terms of the Gaussian sum of the full helium runs, by the plan.
HELIUM = {'common-24': 54, 'common-53': 54, 'common-113': 54,
          'production-53': 95, 'production-113': 95}

DIAGONAL = '0.98994949366116653416118210694678865500'  # 1.4/sqrt(2) bohr
ATOMS = {'He': [('He', 0, 0, 0)], 'Be': [('Be', 0, 0, 0)],
         'H2': [('H', 0, 0, 0), ('H', 0, 0, '1.4')],
         'H2-45': [('H', 0, 0, 0), ('H', DIAGONAL, 0, DIAGONAL)],
         'LiH': [('Li', 0, 0, 0), ('H', 0, 0, '3.015')]}
STARTS = {'He': [(0, 2), (0, 1)], 'H2': [(0, 1), (1, 1)], 'H2-45': [(0, 1), (1, 1)],
          'Be': [(0, 4), (0, 2), (0, 1)], 'LiH': [(0, 3), (0, 1), (1, 1)]}
COMMON = {'integral_bits': 20,
          'coulomb_sum': {'tolerance': '1e-6', 'range': 75, 'last_node': 40000}}
S1 = {'strength': '0.6', 'box': {'margin': 4}, 'integral_bits': 20,
      'coulomb_sum': {'tolerance': '1e-3', 'range': 40, 'last_node': 200}}
S3 = S1 | {'box': {'sites': [[-2, 2]]*3}, 'more_sites': 6,
           'coulomb_sum': {'tolerance': '0.5', 'range': 12, 'last_node': 100}}


def runs(small):
    """Name: (system, bits, threshold or None for the default, settings, estimated seconds)."""
    result = {}
    for p, threshold, seconds in (24, None, 10), (53, '1e-9', 12), (113, '1e-10', 1500):
        result[f'common-{p}'] = 'He', p, threshold, COMMON, seconds
    for p, threshold, seconds in (53, '1e-9', 30), (113, '1e-10', 3000):
        result[f'production-{p}'] = 'He', p, threshold, {}, seconds
    for system, seconds in ('He', 25), ('H2', 65), ('Be', 45), ('LiH', 100):
        result[f'point-{system}'] = system, 53, '1e-6', {}, seconds
    first = {'on_sites': 'first'}
    result['off-H2-45-both'] = 'H2-45', 53, '1e-6', {}, 75
    result['off-H2-45-first'] = 'H2-45', 53, '1e-6', first, 70
    result['off-LiH-first'] = 'LiH', 53, '1e-6', first, 100
    if small:
        shrink = S1 | {'integral_bits': 40, 'more_sites': 12}
        result = {name: (system, p, threshold,
                         shrink | {k: v for k, v in more.items() if k != 'coulomb_sum'}, 60)
                  for name, (system, p, threshold, more, _) in result.items()}
    for p, seconds in (24, 1), (53, 1), (113, 5), (256, 40):
        result[f'S3-{p}'] = 'He', p, None, S3 | {'integral_bits': 12 if p == 24 else 20}, seconds
    for p, seconds in (113, 30), (256, 120):
        result[f'S1-goal20-{p}'] = 'He', p, '2e-17', S1, seconds
        result[f'S1-goal44-{p}'] = 'He', p, '2e-17', S1 | {
            'integral_bits': 44, 'more_sites': 12}, 3*seconds
    return result


def document(system, bits, threshold, settings):
    """The input: the sample of helium with these changes."""
    value = json.loads(SAMPLE.read_text(), parse_float=str)
    value['system']['geometry']['atoms'] = [
        {'element': e, 'position': position} for e, *position in ATOMS[system]]
    value['gausslet'] |= settings | {
        'start': [{'atom': a, 'exponent': x} for a, x in STARTS[system]]}
    value['numerics'] = {'scalar_type': TYPES[bits]}
    if threshold is not None:
        value['numerics']['thresholds'] = {'gausslet_residual': threshold}
    return json.dumps(value, indent=1)+'\n'


def digest(data):
    return hashlib.sha256(data).hexdigest()


def load(path):
    return json.loads(path.read_text()) if path.exists() else {}


# Computation ------------------------------------------------------------------------------------

def compute(name, run, args):
    """One run of the program, then one of the probe, each only if its record does not fit."""
    *what, seconds = run
    folder, text = args.results/name, document(*what)
    folder.mkdir(parents=True, exist_ok=True)
    key = {'program': digest(args.program.read_bytes()), 'input': digest(text.encode())}
    record, output = load(folder/'record.json'), folder/'output.json'
    if not (record.items() >= key.items() and output.exists() and
            record['output'] == digest(output.read_bytes())):
        for old in folder.iterdir():
            old.unlink()
        (folder/'input.json').write_text(text)
        start = time.monotonic()
        with open(output, 'wb') as file:
            child = subprocess.Popen([args.program, 'input.json'], cwd=folder, stdout=file)
        memory = 0  # KiB; the usage of wait4 would contain the memory of this process at the fork
        while True:  # three times the estimate, by the stop rule of the plan
            with contextlib.suppress(OSError, StopIteration):
                memory = next(int(line.split()[1]) for line in open(f'/proc/{child.pid}/status')
                              if line.startswith('VmHWM'))
            if child.poll() is not None:
                break
            if time.monotonic()-start > max(300, 3*seconds):
                child.kill()
            time.sleep(0.05)
        record = key | {'seconds': round(time.monotonic()-start, 1), 'status': child.returncode,
                        'MiB': memory//1024, 'output': digest(output.read_bytes())}
        (folder/'record.json').write_text(json.dumps(record, indent=1)+'\n')
        print(f'{name}: status {record["status"]}, {record["seconds"]} s, {record["MiB"]} MiB',
              flush=True)
    if record['status'] == 0:
        key = {'probe': digest(args.probe.read_bytes()), 'output': record['output']}
        if not load(folder/'export.json').items() >= key.items():
            results = jsontext.loads(output.read_bytes())['results']
            (folder/'form.json').write_text(jsontext.dumps({
                'hamiltonian': results['hamiltonian'],
                'orbitals': results['orbitals']['spatial']['coefficients']}))
            done = subprocess.run([args.probe, str(what[1]), 'energy'], cwd=folder,
                                  input='form.json\n', capture_output=True, text=True)
            answer = {'status': done.returncode, 'answer': (done.stdout+done.stderr).strip()}
            (folder/'export.json').write_text(json.dumps(key | answer, indent=1)+'\n')
    return record['status'] == 0


def compute_all(args):
    chosen = {k: v for k, v in runs(args.small).items() if not args.only or k in args.only}
    if len(chosen) != len(args.only or chosen):
        raise SystemExit('measure-gausslet-scf: unknown run')
    longest = sorted(chosen, key=lambda k: -chosen[k][-1])
    with ThreadPoolExecutor(args.jobs) as pool:
        good = list(pool.map(lambda name: compute(name, chosen[name], args), longest))
    return all(good)


# Results ----------------------------------------------------------------------------------------

class Result:
    """The numbers of one output document as the exact numbers of its type."""

    def __init__(self, folder, text):
        record, output = load(folder/'record.json'), (folder/'output.json')
        good = record and record['status'] == 0 and record['input'] == digest(text.encode()) and \
            record['output'] == digest(output.read_bytes())
        if not good:
            raise LookupError(f'no result of {folder.name} for this input')
        self.folder, self.record, self.export = folder, record, load(folder/'export.json')
        self.document = json.loads(output.read_bytes(), parse_float=str)
        r = self.results = self.document['results']
        self.p = self.document['provenance']['scalar_type']['precision_bits']
        self.parts = {key: self.number(x['value']) for key, x in r['energy'].items()}
        self.energy = self.parts['total']
        self.levels = [self.number(x) for x in r['orbitals']['spatial']['energies']['values']]
        self.residual = self.number(r['solver']['residual']['value'])
        self.typical = self.number(r['error_estimates']['rounding']['typical']['value'])
        # Error estimates have the type of the records, binary64 for a run in binary32.
        self.arrays = nearest(str(r['error_estimates']['arrays']['total']['value']),
                              r['hamiltonian']['conventions']['record_precision'])

    def number(self, x):
        return nearest(str(x), self.p)

    def form(self):
        """The file that read_gausslet.py reads."""
        r = self.results
        block = r['orbitals']['spatial']
        path = self.folder/'reader.json'
        path.write_text(json.dumps({
            'hamiltonian': r['hamiltonian'], 'orbitals': block['coefficients'],
            'energy': {key: r['energy'][key]['value'] for key in (
                'total', 'nuclear_repulsion', 'one_electron', 'kinetic', 'coulomb', 'exchange')},
            'fock': block['fock'], 'residual': r['solver']['residual']['value'],
            'rounding': r['error_estimates']['rounding']['energy']['value']}))
        return path

    def model(self):
        """What must be the same in all types: sites, terms, line."""
        h = self.results['hamiltonian']
        return ([axis['sites'] for axis in h['axes']], h['sum']['first'], h['sum']['last'],
                len(h['sum']['exponents']['values']), self.results['basis']['line'])

    def counts(self):
        """All integers of the records of the arrays: nodes, halos, windows, rules."""
        h = self.results['hamiltonian']
        found = []
        for x in h['sets']+h['interaction']['operator']['pairs']:
            for key, column in x['records'].items():
                # row and column name the element with the largest estimate, no setting
                if isinstance(column, list) and key not in ('fields', 'row', 'column'):
                    found += column
        return found


def long_numbers(description, folder):
    """A file of an export as numbers with 64 bits, rounded only if its type has more."""
    import numpy as np
    data = (folder/description['file']).read_bytes()
    if digest(data) != description['sha256']:
        raise ValueError(f'checksum of {description["file"]}')
    kind = description['element_type']
    if kind == 'mpfr':
        values = np.array([np.longdouble(line) for line in data.split()])
    elif kind == 'binary128':
        low, high = np.frombuffer(data, '<u8').reshape(-1, 2).T
        field = (high >> np.uint64(48) & np.uint64(0x7fff)).astype(int)
        top = (high & np.uint64(2**48-1)).astype(np.longdouble)+np.where(field > 0, 2.0**48, 0)
        values = np.ldexp(np.ldexp(top, 64)+low.astype(np.longdouble),
                          np.maximum(field, 1)-16383-112)
        values = np.where(high >> np.uint64(63), -values, values)
    else:
        values = np.frombuffer(data, {'binary32': '<f4', 'binary64': '<f8'}[kind])
    return values.astype(np.longdouble).reshape(description['shape'], order='F')


def exported_energy(result):
    """GRH-EQ-002 for the exported orbitals from the exported arrays, with 64 bits."""
    import numpy as np
    if np.finfo(np.longdouble).nmant != 63:
        raise SystemExit('measure-gausslet-scf: no long double with 64 bits')
    h, folder = result.results['hamiltonian'], result.folder

    def numbers(values):
        return np.array([np.longdouble(float(result.number(x)) if result.p <= 53 else str(x))
                         for x in values])

    sets = [axis['set'] for axis in h['axes']]
    kinetic = [long_numbers(s['kinetic'], folder) for s in h['sets']]
    gaussian = [long_numbers(s['gaussian'], folder) for s in h['sets']]
    pair = [long_numbers(s['factors'], folder) for s in h['interaction']['operator']['pairs']]
    omega = numbers(h['sum']['weights']['values'])
    wx, wy, wz = (numbers(h['sets'][s]['weights']['values']) for s in sets)
    weight = wz[:, None, None]*wy[None, :, None]*wx[None, None, :]

    def act(x, y, z, v):  # v has the indices z, y, x
        return np.tensordot(z, np.matmul(y, np.matmul(v, x.T)), axes=(1, 0))

    one = [np.eye(len(w), dtype=np.longdouble) for w in (wx, wy, wz)]

    def one_body(v):
        t = [kinetic[s] for s in sets]
        out = act(t[0], one[1], one[2], v)+act(one[0], t[1], one[2], v)+act(one[0], one[1], t[2], v)
        for a, charge in enumerate(h['system']['charges']):
            place = [next(k for k, group in enumerate(axis['nuclei']) if a in group)
                     for axis in h['axes']]
            for q, factor in enumerate(omega):
                out -= charge*factor*act(*(gaussian[s][:, :, q, k] for s, k in zip(sets, place)), v)
        return out

    def interaction(v):
        y = v/weight
        return sum(w*act(*(pair[s][:, :, q] for s in sets), y) for q, w in enumerate(omega))/weight

    c = long_numbers(result.results['orbitals']['spatial']['coefficients'], folder)
    c = [c[:, a].reshape(weight.shape) for a in range(c.shape[1])]
    energy = numbers([h['system']['nuclear_repulsion']['value']])[0]
    energy += 2*sum(np.sum(x*one_body(x)) for x in c)
    density = 2*sum(x*x for x in c)
    energy += np.sum(density*interaction(density))/2
    for a, x in enumerate(c):
        for b in range(a+1):
            energy -= (1 if a == b else 2)*np.sum(x*c[b]*interaction(x*c[b]))
    return Fraction(*energy.as_integer_ratio())


# Judgement --------------------------------------------------------------------------------------

def number_of(x):
    return f'{float(x):.3g}'


class Table:
    def __init__(self):
        self.outcomes = []

    def row(self, name, value, limit, outcome):
        self.outcomes.append(outcome)
        print(f'| {name} | {value} | {limit} | {outcome} |', flush=True)

    def judged(self, name, value, limit, doubt=None):
        """`doubt`: a failure below this number is unresolved, by the rule for limit 2."""
        outcome = 'passed' if value <= limit else \
            'unresolved' if doubt is not None and value < doubt else 'FAILED'
        self.row(name, number_of(value), number_of(limit), outcome)

    def missing(self, name, reason):
        self.row(name, '–', reason, 'NOT FORMED')

    def told(self, name, value):
        self.row(name, value, '–', 'reported')

    def good(self):
        return bool(self.outcomes) and set(self.outcomes) <= {'passed', 'reported'}


def allowance(x, curvature):
    """s + c, with c = 2 |R|^2/lambda_1 of GRH-EQ-009."""
    return x.typical+2*x.residual**2/Fraction(curvature)


def model_of_plan(table, name, result, terms):
    """Two types compare only what is equal in both, so the numbers of the plan are tested too."""
    found = result.results['basis']['functions'], result.model()[3]
    table.row(f'{name}: functions, terms', '{}, {}'.format(*found), f'50653, {terms}',
              'passed' if found == (50653, terms) else 'FAILED')


def two_types(table, name, a, b, curvature, doubt=None):
    """Limits 1 and 2: `a` has fewer bits."""
    table.judged(f'{name}: difference of the energies', abs(a.energy-b.energy),
                 allowance(a, curvature)+allowance(b, curvature), doubt)


def quotient(a, b):
    return abs(a.energy-b.energy)/(abs(b.energy)/2**a.p)


def fall(table, coarse, fine):
    """Limit 5, first half: differences of the energies at the goals 2^-20 and 2^-44."""
    if coarse == 0:
        table.missing('5: fall of the difference', 'no difference at the coarse goal')
    else:
        table.judged('5: difference with the goal 2^-44', fine, coarse/2**16)


def equal_arrays(table, name, a, b):
    """Limit 5, second half. `a`, `b`: lists of (group, numbers), one for each matrix; the unit is
    the largest element of the same matrix."""
    worst = {}
    for (group, x), (other, y) in zip(a, b, strict=True):
        if group != other or len(x) != len(y):
            raise ValueError(f'{group} against {other}')
        largest = max(map(abs, x))
        share = max(abs(u-v) for u, v in zip(x, y))/largest
        worst[group] = max(worst.get(group, 0), share)
    for group in 'sites', 'weights', 'T', 'I', 'P by rule U':
        if group in worst:
            table.judged(f'{name}: {group}', worst[group], Fraction(1, 2**100))
        else:
            table.missing(f'{name}: {group}', 'no such array')
    if 'P with rule V' in worst:
        table.told(f'{name}: P with rule V', number_of(worst['P with rule V']))


def arrays_of(result, other):
    """All arrays as exact numbers. A pair factor counts as rule U if neither run used rule V."""
    x = read_gausslet.Export(result.form())
    h = result.results['hamiltonian']

    def parts(array, size):
        values = [Fraction(v, array.scale) for v in array.values]
        return [values[k:k+size] for k in range(0, len(values), size)]

    found = []
    for s, given in enumerate(h['sets']):
        n = len(x.weights[s].values)
        found.append(('sites', parts(x.inline(given['positions'], 'bohr'), n)[0]))
        found.append(('weights', parts(x.weights[s], n)[0]))
        found.append(('T', parts(x.kinetic[s], n*n)[0]))
        found += [('I', part) for part in parts(x.gaussian[s], n*n)]
        local = [r.results['hamiltonian']['interaction']['operator']['pairs'][s]['records']['local']
                 for r in (result, other)]
        found += [('P by rule U' if one == two == 0 else 'P with rule V', part)
                  for part, one, two in zip(parts(x.pair[s], n*n), *local, strict=True)]
    return found


def same_as_g3(table, name, result, record, curvature):
    energy, residual, typical = record
    old = SimpleNamespace(energy=Fraction(float.fromhex(energy)), residual=Fraction(residual),
                          typical=Fraction(typical))
    two_types(table, f'{name} against G3', result, old, curvature)
    table.told(f'{name}: all bits of G3', 'equal' if result.energy == old.energy else 'different')


def same_export(table, name, result, energy):
    """The export read and rebuilt by MahoQC, and the energy of its orbitals again."""
    export, label = result.export, f'{name}: energy from the rebuilt factors'
    if export.get('output') != result.record['output']:
        table.missing(label, 'no answer of the probe for this output')
        return
    try:
        word, value = export['answer'].split()
        if export['status'] != 0 or word != 'ok':
            raise ValueError
        again = result.number(value)
    except ValueError:
        table.row(label, f'status {export["status"]}: {export["answer"]}', 'ok', 'FAILED')
        return
    table.judged(label, abs(again-result.energy), Fraction(0))
    same_by_reader(table, name, result, energy)


def same_by_reader(table, name, result, energy):
    """Limit 4 for a full system, added to the plan before the runs, which had it for S3 only.
    For binary32 and binary64, since 64 bits are too few for the others."""
    table.judged(f'{name}: energy of the exported orbitals by the independent reader',
                 abs(energy(result)-result.energy), result.typical)


def on_given_arrays(table, name, result):
    """Limit 4, by read_gausslet.py."""
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            _, exact, _ = read_gausslet.verify(result.form())
    except SystemExit as error:
        table.row(name, str(error), '–', 'FAILED')
        return
    table.judged(name, abs(exact['total']-result.energy), result.typical)


def judge(args):
    all_runs, results, table = runs(args.small), {}, Table()
    for name, (*what, _) in all_runs.items():
        try:
            results[name] = Result(args.results/name, document(*what))
        except LookupError as error:
            print(error)
    programs = {x.record['program'] for x in results.values()}
    if len(programs) != 1:
        raise SystemExit(f'measure-gausslet-scf: results of {len(programs)} programs')
    probes = {x.export['probe'] for x in results.values() if x.export}
    if len(probes) > 1:
        raise SystemExit(f'measure-gausslet-scf: answers of {len(probes)} probes')
    print(f'Program {programs.pop()}{", small sets" if args.small else ""}\n'
          f'Probe {"".join(probes) or "none"}\n')
    print('| Run | Bits | Functions | Threshold | Residual | Energy, hartree | s | u_E | s of time '
          '| MiB |\n| --- '+'| --- '*9+'|')
    for name, x in results.items():
        r = x.results
        print(f'| {name} | {x.p} | {r["basis"]["functions"]} | '
              f'{number_of(x.number(x.document["thresholds"]["gausslet_residual"]))} | '
              f'{number_of(x.residual)} | {r["energy"]["total"]["value"]} | {number_of(x.typical)} '
              f'| {number_of(x.arrays)} | {x.record["seconds"]} | {x.record["MiB"]} |')
    print('\n| Measurement | Value | Limit | Outcome |\n| --- | --- | --- | --- |')

    def have(label, *names):
        lost = [name for name in names if name not in results]
        if lost:
            table.missing(label, f'no {", ".join(lost)}')
        return not lost

    for name in () if args.small else HELIUM:
        if name in results:
            model_of_plan(table, name, results[name], HELIUM[name])
    for label, low, high in (('1', 'common-24', 'common-53'), ('2', 'common-53', 'common-113'),
                             ('production, limit 2', 'production-53', 'production-113')):
        if not have(label, low, high):
            continue
        a, b = results[low], results[high]
        if a.model() != b.model():
            table.row(f'{label}: sites, terms and line', 'different', 'equal', 'FAILED')
        two_types(table, label, a, b, CURVATURE['He'], None if label == '1' else a.arrays)
        for x in {'1': (a, b), '2': ()}.get(label, (a,)):  # for 2 it is binary64 of 1 again
            same_by_reader(table, f'{label}, {TYPES[x.p]}', x, exported_energy)
        table.told(f'{label}: quotient by 2^-p E', number_of(quotient(a, b)))
        # A longer list in one type would be another model, which the first test finds.
        table.told(f'{label}: different integers of the records', sum(
            u != v for u, v in zip(a.counts(), b.counts())))
        table.told(f'{label}: parts of the energy', ', '.join(
            f'{key} {number_of(a.parts[key]-b.parts[key])}' for key in a.parts if key != 'total'))
        table.told(f'{label}: orbital energy', number_of(a.levels[0]-b.levels[0]))
    for p in TYPES:
        if have(f'4: {TYPES[p]}', f'S3-{p}'):
            on_given_arrays(table, f'4: {TYPES[p]}, exact energy of the exported orbitals',
                            results[f'S3-{p}'])
    names = [f'S1-goal{goal}-{p}' for goal in (20, 44) for p in (113, 256)]
    if have('5', *names):
        a, b, c, d = (results[name] for name in names)
        table.told('5: difference with the goal 2^-20', number_of(abs(a.energy-b.energy)))
        fall(table, abs(a.energy-b.energy), abs(c.energy-d.energy))
        equal_arrays(table, '5, goal 2^-20', arrays_of(a, b), arrays_of(b, a))
        equal_arrays(table, '5, goal 2^-44', arrays_of(c, d), arrays_of(d, c))
    for system, curvature in CURVATURE.items():
        name = f'point-{system}'
        if have(system, name):
            old = (SMALL_G3 if args.small else G3).get(system)
            if old is None:
                table.told(f'{system} against G3', 'no energy for the small set')
            else:
                same_as_g3(table, system, results[name], old, curvature)
            same_export(table, system, results[name], exported_energy)
    for name in ('off-H2-45-both', 'off-H2-45-first', 'off-LiH-first'):
        if have(name, name):
            x = results[name]
            same_by_reader(table, name, x, exported_energy)
            above = x.energy-Fraction(REFERENCE['LiH' if 'LiH' in name else 'H2'])
            sites = [[f'{float(u):.2g}' for u in axis['nearest_site']]
                     for axis in x.results['basis']['axes']]
            table.told(f'{name}: energy above the reference, mEh', f'{float(1000*above):.4f}')
            table.told(f'{name}: distances from the sites, x; y; z',
                       '; '.join(', '.join(axis) for axis in sites))
    return table.good()


# Made-up numbers --------------------------------------------------------------------------------

def rules():
    """Each expected limit is a number formed by hand, not by the functions above."""
    tiny, checks = Fraction(1, 10**60), 0

    def outcome(use, *arguments, place=0):
        table = Table()
        with contextlib.redirect_stdout(io.StringIO()):
            use(table, *arguments)
        return table.outcomes[place], table.good()

    def expect(found, wanted, what):
        nonlocal checks
        checks += 1
        if found != (wanted, wanted == 'passed'):
            raise SystemExit(f'measure-gausslet-scf: rules: {what}: {found}')

    def made(energy, residual='0', typical='0', p=53, **more):
        return SimpleNamespace(energy=Fraction(energy), residual=Fraction(residual), p=p,
                               typical=Fraction(typical), **more,
                               number=lambda x: nearest(str(x), p))

    # s 3 and 0.5, c 2*0.1^2/0.5 = 0.04 and 2*0.2^2/0.5 = 0.16, together 3.7, both ways.
    for sign in 1, -1:
        for more, doubt, wanted in ((0, None, 'passed'), (tiny, None, 'FAILED'),
                                    (tiny, Fraction(4), 'unresolved'), (0, Fraction(4), 'passed'),
                                    (tiny, Fraction('3.7'), 'FAILED')):
            a = made(sign*(Fraction('3.7')+more)-7, '0.1', '3')
            expect(outcome(two_types, 'made', a, made(-7, '0.2', '0.5'), '0.5', doubt), wanted,
                   f'two types {sign} {more} {doubt}')
    if quotient(made(-4+Fraction(3, 2**22), p=24), made(-4)) != 3:
        raise SystemExit('measure-gausslet-scf: rules: quotient')
    for coarse, fine, wanted in ((1, Fraction(1, 65536), 'passed'), (0, 0, 'NOT FORMED'),
                                 (1, Fraction(1, 65536)+tiny, 'FAILED')):
        expect(outcome(fall, Fraction(coarse), Fraction(fine)), wanted, f'fall {coarse} {fine}')
    groups = 'sites', 'weights', 'T', 'I', 'P by rule U'
    share = Fraction(4, 2**100)  # of the largest element 4
    for k, group in enumerate(groups):
        for more, wanted in (0, 'passed'), (tiny, 'FAILED'):
            a = [(g, [Fraction(-4), Fraction(1)]) for g in groups]
            a.append(('I', [Fraction(9), Fraction(0)]))
            b = [(g, [x[0], x[1]+(share+more)*(g == group and j == k)])
                 for j, (g, x) in enumerate(a)]
            expect(outcome(equal_arrays, 'made', a, b, place=k), wanted, f'{group} {more}')
    a = [(g, [Fraction(1)]) for g in groups[:-1]]
    expect(outcome(equal_arrays, 'made', a, a, place=4), 'NOT FORMED', 'no array by rule U')
    # An old energy -1, s 0.25 and 0.25, c 2*0.5^2/1 for each: 1.5.
    for more, wanted in (0, 'passed'), (tiny, 'FAILED'):
        new = made(Fraction('0.5')+more, '0.5', '0.25')
        found = outcome(same_as_g3, 'made', new, ((-1.0).hex(), 0.5, 0.25), '1')
        expect(found, wanted, f'G3 {more}')
    x = made(-1.5, typical='1')
    x.record = {'output': 'a'}
    for output, status, answer, wanted in (
            ('a', 0, 'ok -1.5', 'passed'), ('a', 0, 'ok -1.5000000000000002', 'FAILED'),
            ('b', 0, 'ok -1.5', 'NOT FORMED'), ('a', 1, 'ok -1.5', 'FAILED'),
            ('a', 0, 'ok', 'FAILED'), ('a', 0, 'ok x', 'FAILED'), ('a', 0, '', 'FAILED'),
            ('a', 0, 'invalid_input | a | b', 'FAILED')):
        x.export = {'output': output, 'status': status, 'answer': answer}
        expect(outcome(same_export, 'made', x, lambda _: Fraction(-1)), wanted, f'export {answer}')
    x.export = {}
    expect(outcome(same_export, 'made', x, lambda _: Fraction(-1)), 'NOT FORMED', 'no export')
    for functions, terms, wanted in ((50653, 54, 'passed'), (50652, 54, 'FAILED'),
                                     (50653, 53, 'FAILED')):
        x.results = {'basis': {'functions': functions}}
        x.model = lambda k=terms: ([], 0, 0, k, {})
        expect(outcome(model_of_plan, 'made', x, 54), wanted, f'model {functions} {terms}')
    for energy, wanted in ('-0.5', 'passed'), (Fraction('-0.5')+tiny, 'FAILED'):
        expect(outcome(same_by_reader, 'made', x, lambda _, e=energy: Fraction(e)), wanted,
               f'independent reader {energy}')
    expect(outcome(lambda t: t.missing('made', 'made')), 'NOT FORMED', 'a missing number')
    helium_on_few_sites(expect, outcome)
    print(f'{checks} judgements on made-up numbers as expected')
    return True


def helium_on_few_sites(expect, outcome):
    """Limit 4, and the energy with 64 bits, on an export of two sites for each axis that is
    written here: all matrices 1, 2 or 3 times the identity, one term."""
    import numpy as np
    with tempfile.TemporaryDirectory() as directory:
        folder = Path(directory)

        def file(name, values, unit):
            data = np.array(values, '<f8').tobytes('F')
            (folder/name).write_bytes(data)
            return {'unit': unit, 'shape': list(np.shape(values)), 'file': name,
                    'element_type': 'binary64', 'complex': False, 'symmetry': 'none',
                    'sha256': digest(data)}

        def inline(values, unit):
            return {'unit': unit, 'shape': [len(values)], 'values': values}

        unit = np.eye(2)
        c = np.zeros((8, 1))
        c[3] = 1  # one function: T = 3, attraction -2*5*2^3, V = 5*3^3/(4^3)^2
        attraction, repulsion = -80, 5*27/4096
        parts = {'nuclear_repulsion': 0, 'one_electron': 2*(3+attraction), 'kinetic': 6,
                 'coulomb': 2*repulsion, 'exchange': -repulsion}
        level = 3+attraction+repulsion
        axis = {'set': 0, 'sites': {'first': 0, 'last': 1}, 'nuclei': [[0]]}
        h = {key: {} for key in read_gausslet.GROUPS} | {
            'format': {'name': 'mahoqc-gausslet-hamiltonian', 'version': 1},
            'conventions': {'array_type': 'binary64', 'array_precision': 53},
            'system': {'charges': [2], 'charge': 0,
                       'electrons': {'total': 2, 'alpha': 1, 'beta': 1},
                       'nuclear_repulsion': {'value': 0, 'unit': 'hartree'}},
            'axes': [axis]*3, 'one_body': {'groups': [[0]]},
            'sum': {'weights': inline([5], 'reciprocal_bohr'),
                    'exponents': inline([1], 'reciprocal_bohr_squared')},
            'sets': [{'weights': inline([4, 4], 'square_root_bohr'),
                      'kinetic': file('t.bin', unit, 'hartree'),
                      'gaussian': file('g.bin', 2*unit[:, :, None, None], 'dimensionless')}],
            'interaction': {'status': 'present', 'operator': {'pairs': [
                {'factors': file('p.bin', 3*unit[:, :, None], 'bohr')}]}}}
        total = Fraction(sum(parts.values())-parts['kinetic'])  # a part of one_electron
        x = Result.__new__(Result)
        x.p, x.folder = 53, folder
        x.results = {
            'hamiltonian': h, 'solver': {'residual': {'value': 0}},
            'energy': {k: {'value': v} for k, v in (parts | {'total': float(total)}).items()},
            'error_estimates': {'rounding': {'energy': {'value': None}}},
            'orbitals': {'spatial': {'coefficients': file('c.bin', c, 'dimensionless'),
                                     'fock': {'shape': [1, 1], 'values': [level]}}}}
        x.typical = Fraction(1, 2**40)
        if exported_energy(x) != total:
            raise SystemExit('measure-gausslet-scf: rules: energy with 64 bits')
        for error, wanted in ((0, 'passed'), (Fraction(1, 2**40), 'passed'),
                              (Fraction(-1, 2**40), 'passed'), (Fraction(1025, 2**50), 'FAILED')):
            x.energy = total+error  # the document stays, so the test with counted roundings passes
            expect(outcome(on_given_arrays, 'made', x), wanted, f'given arrays {error}')


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('mode', choices=('list', 'run', 'judge', 'rules'))
    parser.add_argument('--results', type=Path, help='folder of the results, outside of the tree')
    parser.add_argument('--program', type=Path, help='mahoqc-gausslet-scf')
    parser.add_argument('--probe', type=Path, help='test_gausslet_data')
    parser.add_argument('--jobs', type=int, default=8, help='processes at once')
    parser.add_argument('--small', action='store_true')
    parser.add_argument('--only', nargs='+', help='names of runs')
    args = parser.parse_args()
    if args.mode == 'list':
        for name, (system, p, threshold, _, seconds) in runs(args.small).items():
            print(f'{name}: {system}, {TYPES[p]}, threshold {threshold or "default"}, {seconds} s')
        return True
    if args.mode == 'rules':
        return rules()
    if args.results is None or args.mode == 'run' and not (args.program and args.probe):
        parser.error('--results is required, and for run --program and --probe')
    if args.mode == 'judge':
        return judge(args)
    args.program, args.probe = args.program.resolve(), args.probe.resolve()
    return compute_all(args)


if __name__ == '__main__':
    raise SystemExit(0 if main() else 1)
