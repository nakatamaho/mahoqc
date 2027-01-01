#!/usr/bin/env python3
"""Measurements of G5, part D: second-order energies with gausslets, their references and their shares.

Plan, settings, limits and rules: docs/verification/gausslet-mp2.md, "Measurements on full systems" and
"Settings". They are not changed here. Equations: GMP-EQ-007, GMP-EQ-013 and GMP-EQ-014 of
docs/formulation/gausslet/gausslet-mp2.md, GMP-EQ-107, GMP-EQ-108 and GMP-EQ-110 to GMP-EQ-113 of
docs/derivations/gausslet/gausslet-mp2.md. This is numerics, not symbolic proof.

  list    the runs with their threads, memory and estimated times
  run     starts each run that has no result yet, as many at once as --threads and --memory allow. The
          digests of the three programs and the two computing scripts are taken once at the start. A
          result belongs to them, to its input and to the results it reads, and is not computed again
          while they stay. The stop rule of the plan holds: after a run that took three times its
          estimate, a failed check 3 or twice the time of the whole list nothing more is started, also
          not by another start; exit status 3
  judge   reads the results only, forms every share, check and gate and compares them with the limits.
          Refused if a program or computing script is not the one of the list any more. A result of
          other settings, inputs or programs is a missing one. Exit status 1 unless all runs have a
          result and all rows are met
  rules   the same judgement on made-up numbers, one for each outcome
  small   both reference programs for Be in small sets: Hartree-Fock energies against G3, each pair energy
          of one program against the other. Exit status 77 without NumPy

--small takes helium in coarser bases and short series, to try the whole way in minutes. Its numbers have
no meaning, and the other systems are missing in its judgement.

`run` needs the three programs mahoqc-gausslet-scf, mahoqc-gausslet-mp2 and mahoqc-mp2 in --programs, and
NumPy for the others. --launcher is a command put before the MahoQC programs, for a container.
"""
import argparse
import hashlib
import json
import math
import os
import resource
import shlex
import signal
import subprocess
import sys
import tempfile
import time
from fractions import Fraction
from pathlib import Path
from types import SimpleNamespace

ROOT = Path(__file__).resolve().parents[2]
BLOCKS = ROOT/'tools/symbolic/mp2_gausslet_blocks.py'
REFERENCE = ROOT/'tools/reference/gausslet-mp2-reference.py'

# Settings ---------------------------------------------------------------------------------------

ATOMS = {'He': [('He', '0')], 'H2': [('H', '0'), ('H', '1.4')], 'Be': [('Be', '0')],
         'LiH': [('Li', '0'), ('H', '3.015')]}  # on the z axis, bohr
STARTS = {'He': [(0, 2), (0, 1)], 'H2': [(0, 1), (1, 1)], 'Be': [(0, 4), (0, 2), (0, 1)],
          'LiH': [(0, 3), (0, 1), (1, 1)]}
VARIANTS = {'': {}, 'box': {'box': {'margin': 20}}, 'outer': {'spacing': 3},
            'sum': {'coulomb_sum': {'tolerance': 1e-12, 'range': 150, 'last_node': 1.6e5}}}
# Functions of the space: exponents a (1 + l/2) b^k with k < max(3, K - l//2), five digits.
SERIES = {'H': (0.06, 2.6, 6), 'He': (0.15, 2.6, 6), 'Li': (0.04, 2.7, 9), 'Be': (0.05, 2.7, 9)}
SPACES = {'He': (5, 160), 'H2': (4, 200), 'Be': (5, 220), 'LiH': (4, 250)}  # largest l, M
VECTORS, SECOND_VECTORS, SEED = 128, 8, 1
NEW_VECTORS = 4*SECOND_VECTORS  # of the repetition of check 2; the seed and so theta stay
# Gaussians of the row "same functions": for each l the exponents a b^k, k < K.
GAUSSIANS = {'He': [(0.12, 2.4, 11), (0.3, 2.3, 8), (0.6, 2.4, 7), (1.0, 2.5, 6)],
             'H': [(0.04, 2.4, 11), (0.10, 2.4, 6), (0.22, 2.4, 5), (0.38, 2.4, 4)],
             'Li': [(0.025, 2.6, 13), (0.05, 2.5, 9), (0.10, 2.6, 7), (0.17, 2.7, 6)],
             'H of LiH': [(0.04, 2.4, 10), (0.08, 2.5, 5), (0.2, 2.6, 4), (0.35, 2.6, 3)]}
# References: elements, first element, extent of the orbitals; atoms r, two nuclei xi-1 and bohr.
ATOM_REFERENCES = {'He': (2, 30, 0.01, 40), 'Be': (4, 30, 0.005, 60)}
NUCLEI_REFERENCES = {'H2': ((1, 1), 1.4, 9, 0.05, 25), 'LiH': ((3, 1), 3.015, 11, 0.015, 28),
                     'He': ((2, 0), 1.0, 10, 0.02, 25), 'Be': ((4, 0), 0.5, 12, 0.04, 40)}
CHANGES = ('order', 'elements', 'extent', 'potential')
# Record of G3, docs/verification/gausslet-rhf.md, "Proposed reference energies"; hartree.
HARTREE_FOCK = {'He': '-2.8616799956122', 'Be': '-14.5730231678030', 'H2': '-1.1336295714684',
                'LiH': '-7.9873522372211'}

FULL = SimpleNamespace(systems=('He', 'H2', 'Be', 'LiH'), point='0.28', middle='0.35', coarse='0.5',
                       fine='0.2', space=SPACES, waves=30, lasts=(16, 18, 20, 22, 24, 26),
                       whole_at={'He': '0.28', 'H2': '0.28', 'Be': '0.28', 'LiH': '0.35'},
                       falls=('He', 'Be'), remainders=('LiH', 'Be'), same=('He', 'H2', 'LiH'),
                       mixed=('He', 'Be'))
SMALL = SimpleNamespace(systems=('He',), point='0.5', middle='0.6', coarse='0.7', fine='0.4',
                        space={'He': (3, 40)}, waves=10, lasts=(4, 6, 8, 10, 12, 14),
                        whole_at={'He': '0.5'}, falls=('He',), remainders=('He',), same=('He',),
                        mixed=('He',))

# Limits, mEh.
LIMITS = {'rule': Fraction('0.4'), 'rest': Fraction('0.2'), 'basis': Fraction('0.4')}
DEVIATION, MAGNITUDE, SAME = Fraction('0.02'), Fraction('0.05'), Fraction('0.02')
UNCERTAINTY = {'He': Fraction('0.01'), 'Be': Fraction('0.01'), 'H2': Fraction('0.05'),
               'LiH': Fraction('0.05')}
GATES = {'He': Fraction('0.01'), 'Be': Fraction('0.05')}
LIST_SECONDS = 65*60  # plan, "Parts, order and time": the long runs together


def molecule(system):
    return {'charge': 0, 'multiplicity': 1, 'geometry': {'unit': 'bohr', 'atoms': [
        {'element': e, 'position': [0, 0, float(z)]} for e, z in ATOMS[system]]}}


def document(system, **sections):
    return json.dumps({'schema': {'name': 'mahoqc-input', 'version': 2}, 'system': molecule(system)} |
                      sections, indent=1)+'\n'


def hartree_fock_input(system, strength, variant):
    settings = {'line': 'w652-1', 'strength': float(strength), 'core_factor': 1, 'spacing': 10,
                'box': {'margin': 10}, 'on_sites': 'both', 'integral_bits': 40,
                'coulomb_sum': {'tolerance': 1e-10, 'range': 75, 'last_node': 40000},
                'memory_mib': 8192} | VARIANTS[variant]
    settings['start'] = [{'atom': a, 'exponent': x} for a, x in STARTS[system]]
    return document(system, method={'name': 'rhf'}, gausslet=settings, numerics={
        'scalar_type': 'binary64', 'thresholds': {'gausslet_residual': 1e-7}}, output={'prefix': 'export'})


def shells(system, plan):
    return [{'atom': atom, 'angular_momentum': l, 'exponents': [
        float(f'{a*(1+l/2)*b**k:.5g}') for k in range(max(3, count-l//2))]}
        for atom, (element, _) in enumerate(ATOMS[system]) for a, b, count in [SERIES[element]]
        for l in range(plan.space[system][0]+1)]


def gaussian_shells(system):
    return [{'atom': atom, 'angular_momentum': l, 'exponents': [
        float(f'{a*b**k:.6g}') for k in range(count)]}
        for atom, (element, _) in enumerate(ATOMS[system])
        for l, (a, b, count) in enumerate(GAUSSIANS['H of LiH' if (system, atom) == ('LiH', 1) else element])]


def second_order_input(system, reference, functions, vectors, **more):
    return document(system, gausslet_mp2={
        'reference': f'../{reference}/output.json', 'functions': functions, 'random_vectors': vectors,
        'memory_mib': 8192} | more, numerics={'scalar_type': 'binary64'})


def gaussian_input(system):
    basis = [{'atom': s['atom'], 'angular_momentum': s['angular_momentum'], 'exponents': [str(x)],
              'coefficients': ['1']} for s in gaussian_shells(system) for x in s['exponents']]
    return document(system, method={'name': 'rhf'}, basis={'shells': basis, 'functions': 'spherical'},
                    mp2={'memory_mib': 20000}, output={'prefix': 'gaussian'}, numerics={
                        'scalar_type': 'binary64', 'thresholds': {'overlap_eigenvalue': 1e-7}})


# Runs -------------------------------------------------------------------------------------------

class Run:
    """One process. `needs` are runs whose output.json it reads, `text` its input document."""

    def __init__(self, program, arguments, needs=(), text='', threads=1, memory=1, seconds=60):
        self.program, self.arguments, self.needs, self.text = program, arguments, needs, text
        self.threads, self.memory, self.seconds = threads, memory, seconds


def exported(system, strength, variant=''):
    return '-'.join(filter(None, ('export', system, strength, variant)))


def export_runs(plan):
    wanted = {(s, g, '') for s in plan.systems for g in (plan.point, plan.middle, plan.coarse)}
    wanted |= {(s, plan.fine, '') for s in plan.falls}
    wanted |= {(s, plan.coarse, v) for s in plan.systems for v in ('box', 'sum')}
    wanted |= {(s, plan.middle, 'outer') for s in plan.systems}
    size = {'He': 25, 'H2': 60, 'Be': 40, 'LiH': 110}
    return {exported(*key): Run('mahoqc-gausslet-scf', ['input.json'], text=hartree_fock_input(*key),
                                seconds=size[key[0]]*(3 if key[1] == plan.fine else 1))
            for key in sorted(wanted)}


def second_order_runs(plan):
    result = {}
    cost = {'He': 260, 'H2': 420, 'Be': 1000, 'LiH': 1650}
    for system in plan.systems:
        settings = shells(system, plan), VECTORS
        for strength in {plan.point, plan.whole_at[system]}:
            name = f'mp2-{system}-{strength}'
            seconds = cost[system]//(1 if strength == plan.point else 2)
            more = {'space': plan.space[system][1]}
            result[name] = Run(
                'mahoqc-gausslet-mp2', ['input.json'], [exported(system, strength)], second_order_input(
                    system, exported(system, strength), *settings, seed=SEED,
                    second_step_vectors=SECOND_VECTORS, **more),
                seconds=seconds, memory=2)
            result[f'again-{system}-{strength}'] = Run(
                'mahoqc-gausslet-mp2', ['input.json'], [exported(system, strength)], second_order_input(
                    system, exported(system, strength), settings[0], 16, seed=SEED,
                    second_step_vectors=SECOND_VECTORS+NEW_VECTORS, **more), seconds=3*seconds, memory=2)
    # The integrals of n functions are one tensor of 8 n^4 bytes: 1.3, 5.8 and 9.0 GB.
    tensor = {'He': 3, 'H2': 8, 'LiH': 12}
    for system in plan.same:
        result[f'same-{system}'] = Run(
            'mahoqc-gausslet-mp2', ['input.json'], [exported(system, plan.point)], second_order_input(
                system, exported(system, plan.point), gaussian_shells(system), 0), memory=2,
            seconds=120)
        result[f'gaussian-{system}'] = Run('mahoqc-mp2', ['input.json'], text=gaussian_input(system),
                                           memory=tensor[system], seconds=300)
    return result


# Threads, GB and seconds of the larger blocks, from the pilot, the small cases and the third power of the
# largest block. All others get four threads, 3 GB and a minute.
BLOCK_COST = {'whole-LiH-0.35': (8, 14, 400), 'whole-LiH-0.35-outer': (8, 28, 1200),
              'whole-Be-0.28': (8, 8, 180), 'whole-H2-0.28': (4, 6, 180),
              'whole-H2-0.35-outer': (4, 5, 120), 'whole-Be-0.35-outer': (4, 5, 120),
              'complete-LiH-0.5-0.28': (8, 24, 420), 'complete-LiH-0.5-0.35': (4, 6, 200),
              'complete-Be-0.35-0.2': (8, 22, 500), 'complete-He-0.35-0.2': (4, 12, 300),
              'complete-Be-0.5-0.28': (4, 5, 90), 'complete-H2-0.5-0.28': (4, 5, 90),
              'remainder-LiH': (4, 12, 200)}


def block_runs(plan):
    def one(name, mode, needs, *more, text=''):
        threads, memory, seconds = BLOCK_COST.get(name, (4, 3, 60))
        documents = [f'../{x}/output.json' for x in needs]
        result[name] = Run(BLOCKS, [mode, *documents, *more, '--output', 'output.json'], needs, text,
                           threads, memory, seconds)
    result = {}
    for system in plan.systems:
        wanted = {(plan.coarse, ''), (plan.middle, ''), (plan.whole_at[system], ''), (plan.coarse, 'box'),
                  (plan.coarse, 'sum'), (plan.middle, 'outer')}
        for strength, variant in sorted(wanted):
            name = exported(system, strength, variant)
            one(name.replace('export', 'whole'), 'whole', [name])
        pairs = [(plan.coarse, plan.middle), (plan.coarse, plan.point)]
        pairs += [(plan.middle, plan.fine)] if system in plan.falls else []
        for strength, finer in pairs:
            one(f'complete-{system}-{strength}-{finer}', 'complete',
                [exported(system, strength), exported(system, finer)])
    for system in plan.remainders:
        text = json.dumps({'gausslet_mp2': {'functions': shells(system, plan)}}, indent=1)+'\n'
        one(f'remainder-{system}', 'remainder', [exported(system, plan.coarse)], '--functions', 'input.json',
            '--space', str(plan.space[system][1]), text=text)
    one('integrals-He', 'integrals', [exported('He', plan.coarse), exported('He', plan.point)])
    return result


def changed(change, elements, extent, far, outer):
    """One change of the settings of a reference. A longer domain gets one more element."""
    options = {'order': 10, 'elements': elements, 'extent': extent}
    if change == 'order':
        options['order'] = 11
    elif change == 'elements':
        options['elements'] = math.ceil(1.4*elements)
    elif change == 'extent':
        options |= {'elements': elements+1, 'extent': round(1.4*extent, 6)}
    elif change == 'potential':
        options |= {'split': 2, 'far': far} | ({'outer': outer} if outer else {})
    return [word for key, value in options.items() for word in (f'--{key}', str(value))]


def reference_runs(plan):
    result = {}
    for system in set(plan.systems) & set(ATOM_REFERENCES):
        charge, elements, first, extent = ATOM_REFERENCES[system]
        for change in ('',)+CHANGES:
            result['-'.join(filter(None, ('atom', system, change)))] = Run(REFERENCE, [
                'atom', '--charge', str(charge), '--waves', str(plan.waves), '--first', str(first),
                *changed(change, elements, extent, 2*extent, 0), '--output', 'output.json'],
                threads=2, seconds=10)
    for system, (charges, distance, elements, first, extent) in NUCLEI_REFERENCES.items():
        if system not in plan.systems:
            continue
        cases = [(last, '') for last in plan.lasts]
        if system not in plan.mixed:
            cases += [(plan.lasts[-1], change) for change in CHANGES]
        for last, change in cases:
            seconds = 25*(elements/11)**2.5*(last/16)**3.2*(2.4 if change else 1)
            result['-'.join(filter(None, ('nuclei', system, str(last), change)))] = Run(REFERENCE, [
                'nuclei', '--charges', *map(str, charges), '--distance', str(distance), '--last', str(last),
                '--first', str(first), *changed(change, elements, extent, 1e10, 58), '--output',
                'output.json'], threads=4, memory=6 if change else 4,
                seconds=round(seconds))
    return result


def all_runs(plan):
    return export_runs(plan) | second_order_runs(plan) | block_runs(plan) | reference_runs(plan)


# Computation ------------------------------------------------------------------------------------

def digest(data):
    return hashlib.sha256(data).hexdigest()


def load(path):
    return json.loads(path.read_text()) if path.exists() else {}


def files_of(folder):
    """Digests of all that a run has computed."""
    own = 'record.json', 'child.json', 'input.json', 'log.txt', 'output.txt'
    return {x.name: digest(x.read_bytes()) for x in sorted(folder.iterdir()) if x.name not in own}


def digests_of(folder):
    """The programs and scripts that compute."""
    paths = [folder/x for x in ('mahoqc-gausslet-scf', 'mahoqc-gausslet-mp2', 'mahoqc-mp2')]
    return {x.name: digest(x.read_bytes()) for x in (*paths, BLOCKS, REFERENCE)}


class Results:
    """The results in a folder that belong to these runs and to the programs of these digests."""

    def __init__(self, folder, runs, programs):
        self.folder, self.runs, self.programs, self.known = folder, runs, programs, {}

    def record(self, name):
        return load(self.folder/name/'record.json')

    def key(self, name):
        """What a result depends on."""
        run = self.runs[name]
        return {'program': self.programs[getattr(run.program, 'name', run.program)],
                'input': digest((shlex.join(run.arguments)+'\n'+run.text).encode()),
                'read': {x: self.record(x).get('files') for x in run.needs}}

    def fits(self, name):
        return name in self.runs and self.record(name).items() >= self.key(name).items()

    def good(self, name):
        if name not in self.known:
            record = self.record(name)
            self.known[name] = record.get('status') == 0 and self.fits(name) and \
                all(map(self.good, self.runs[name].needs)) and \
                record.get('files') == files_of(self.folder/name)
        return self.known[name]

    def changed(self, name):
        self.known = {k: v for k, v in self.known.items() if k != name and name not in self.runs[k].needs}

    def output(self, name):
        return exact(self.folder/name/'output.json') if self.good(name) else None

    def needed_again(self, name):
        """Check 2: the repetition runs only if the first magnitude is above its limit."""
        first = self.output(name.replace('again', 'mp2', 1))
        return bool(first) and magnitude(second_order_numbers(first)) > MAGNITUDE

    def stop(self, name):
        """Stop rule of the plan for one run: the reason, or None."""
        if self.fits(name) and self.record(name).get('late'):
            return f'{name} took three times its expected time'
        if name.startswith('remainder') and self.good(name):
            found = self.output(name)
            if found['left'] > Fraction(3, 2)*found['shown']:
                return f'check 3 has failed in {name}'
        return None


def child(folder, limit, command):
    """One run inside of a container or outside: output, log, status, time and memory in files."""
    os.chdir(folder)
    start = time.monotonic()
    with open('output.txt', 'wb') as output, open('log.txt', 'wb') as log:
        process = subprocess.Popen(command, stdout=output, stderr=log)

        def stop(*_):
            process.kill()
        signal.signal(signal.SIGTERM, stop)
        signal.signal(signal.SIGINT, stop)
        try:
            status, late = process.wait(limit), False
        except subprocess.TimeoutExpired:
            stop()
            status, late = process.wait(), True
            log.write(b'stopped at the limit of its time\n')
    usage = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    Path('child.json').write_text(json.dumps({'status': status, 'late': late, 'MiB': usage//1024,
                                              'seconds': round(time.monotonic()-start, 1)}))


def limit_of(run):
    """Seconds. Three times the estimate; five minutes for a run that is expected to be short."""
    return max(300, 3*run.seconds)


def compute(args, plan):
    runs = all_runs(plan)
    results = Results(args.results, runs, digests_of(args.programs))
    if args.only:
        if set(args.only)-set(runs):
            raise SystemExit('measure-gausslet-mp2: unknown run')
        runs = {k: v for k, v in runs.items() if k in args.only}
    for run in runs.values():
        if run.threads > args.threads or run.memory > args.memory:
            raise SystemExit('measure-gausslet-mp2: a run needs more threads or memory than allowed')
    pinned = args.results/'programs.json'
    before, begin = load(pinned), time.monotonic()
    for name, value in results.programs.items():
        if before and before['digests'].get(name) != value:
            print(f'{name} has changed: what it computed is computed again', flush=True)

    def used():
        return before.get('seconds', 0)+time.monotonic()-begin

    def pin():
        args.results.mkdir(parents=True, exist_ok=True)
        pinned.write_text(json.dumps({'folder': str(args.programs), 'digests': results.programs,
                                      'seconds': round(used(), 1)}, indent=1)+'\n')
    pin()
    # Check 3 first, because the rest depends on it; then the long runs.
    first = {x for name, run in runs.items() if name.startswith('remainder') for x in (name, *run.needs)}
    waiting = sorted(runs, key=lambda k: (k not in first, -runs[k].seconds*(4 if 'mp2-' in k else 1)))
    active, good, bad = {}, set(), set()
    halt = next(filter(None, map(results.stop, runs)), None)

    def stop(*_):
        for process, *_ in active.values():
            process.terminate()
        for process, *_ in active.values():
            process.wait()
        raise SystemExit('measure-gausslet-mp2: stopped')
    signal.signal(signal.SIGTERM, stop)
    signal.signal(signal.SIGINT, stop)

    def start(name):
        run, folder = runs[name], args.results/name
        folder.mkdir(parents=True, exist_ok=True)
        for old in folder.iterdir():
            old.unlink()
        if run.text:
            (folder/'input.json').write_text(run.text)
        native = not isinstance(run.program, Path)
        command = ([str(args.programs/run.program)] if native else [sys.executable, str(run.program)])
        environment = os.environ | {'OPENBLAS_NUM_THREADS': str(run.threads), 'OMP_NUM_THREADS': str(
            run.threads)}
        process = subprocess.Popen(
            (args.launcher if native else [])+['python3' if native else sys.executable, str(
                Path(__file__).resolve()), 'child', str(folder), str(limit_of(run)), *command,
                *run.arguments], env=environment, stdin=subprocess.DEVNULL)
        active[name] = process, results.key(name), native

    def finish(name):
        process, key, native = active.pop(name)
        folder = args.results/name
        record = key | (load(folder/'child.json') or {'status': process.returncode or 1})
        if native and (folder/'output.txt').exists():
            (folder/'output.txt').rename(folder/'output.json')
        if record['status'] == 0 and not (folder/'output.json').exists():
            record['status'] = 1
        record['files'] = files_of(folder)
        (folder/'record.json').write_text(json.dumps(record, indent=1)+'\n')
        results.changed(name)
        (good if record['status'] == 0 else bad).add(name)
        print(f'{time.strftime("%H:%M:%S")} {name}: status {record["status"]}, {record.get("seconds")} s of '
              f'{runs[name].seconds}, {record.get("MiB")} MiB', flush=True)
        pin()

    while active or waiting and not halt:
        if waiting and used() > 2*LIST_SECONDS:
            halt = halt or 'the list has taken twice its expected time'
        for name in list(waiting):
            run = runs[name]
            before_it = [x for x in run.needs if x in runs]
            if name.startswith('again') and name.replace('again', 'mp2', 1) in runs:
                before_it.append(name.replace('again', 'mp2', 1))
            if halt or any(x in waiting or x in active for x in before_it):
                continue
            if any(x in bad for x in before_it) or not all(map(results.good, run.needs)):
                print(f'{name}: not started, without a result that it needs', flush=True)
                waiting.remove(name)
                bad.add(name)
            elif name.startswith('again') and not results.needed_again(name):
                waiting.remove(name)
            elif results.good(name):
                waiting.remove(name)
                good.add(name)
            elif sum(runs[x].threads for x in active)+run.threads <= args.threads and \
                    sum(runs[x].memory for x in active)+run.memory <= args.memory:
                waiting.remove(name)
                start(name)
        for name in [x for x, (process, *_) in active.items() if process.poll() is not None]:
            finish(name)
            halt = halt or results.stop(name)
        time.sleep(0.2)
    pin()
    print(f'{len(good)} runs with a result, {len(bad)} without: {" ".join(sorted(bad)) or "none"}; '
          f'{len(waiting)} not started; {(time.monotonic()-begin)/60:.1f} minutes')
    if halt:
        print(f'STOPPED by the stop rule of the plan: {halt}. The owner decides. Another start stops here '
              'too, until the folder of that run, or for the time programs.json, is removed')
        raise SystemExit(3)
    return not bad


# Tail of the references -------------------------------------------------------------------------

def solved(matrix, right):
    """Linear equations with exact fractions."""
    rows = [list(row)+[x] for row, x in zip(matrix, right, strict=True)]
    for k in range(len(rows)):
        pivot = next(i for i in range(k, len(rows)) if rows[i][k])
        rows[k], rows[pivot] = rows[pivot], rows[k]
        rows[k] = [x/rows[k][k] for x in rows[k]]
        for i in range(len(rows)):
            if i != k:
                rows[i] = [x-rows[i][k]*y for x, y in zip(rows[i], rows[k])]
    return [row[-1] for row in rows]


def power_sum(first, power):
    """Sum of l^-power over l = first, first+1, ...: 40 terms, then Euler and Maclaurin."""
    n = first+40
    p = power
    rest = n**(1-p)/(p-1)+n**-p/2+p*n**(-p-1)/12-p*(p+1)*(p+2)*n**(-p-3)/720
    return sum((first+k)**-p for k in range(40))+rest


def limits_of_waves(terms):
    """GMP-EQ-113, first form: six limits from the terms l = 0..L."""
    found = []
    for values in terms, terms[:-1]:
        last = len(values)-1
        for n in 2, 3, 4:
            at = [last-k+Fraction(1, 2) for k in range(n)]
            a = solved([[x**(-4-k) for k in range(n)] for x in at], [values[last-k] for k in range(n)])
            found.append(sum(values)+sum(c*power_sum(last+Fraction(3, 2), 4+k) for k, c in enumerate(a)))
    return found


def limits_of_series(energies):
    """Second form: six limits from {L: energy}."""
    found = []
    order = sorted(energies)
    for lasts in order, order[:-1]:
        for n in 2, 3, 4:
            chosen = lasts[-n-1:]
            found.append(solved([[Fraction(1)]+[Fraction(x+1)**(-3-k) for k in range(n)] for x in chosen],
                                [energies[x] for x in chosen])[0])
    return found


def mean(values):
    return sum(values)/len(values)


def spread(values):
    return (max(values)-min(values))/2


# Numbers from the files --------------------------------------------------------------------------

def exact(path):
    return json.loads(path.read_text(), parse_float=Fraction)


def second_order_numbers(output):
    """mEh. The numbers of the output are floats or fractions."""
    results = output['results']
    step = results['step']

    def value(x):
        return 1000*Fraction(x['value'])
    return {'energy': value(results['energy']['correlation']), 'space': value(results['energy']['space']),
            'hartree_fock': value(results['energy']['hartree_fock']),
            'sigma': value(step['standard_deviation']), 'lowering': value(step['left']['lowering']),
            'left_sigma': value(step['left']['standard_deviation']), 'theta': Fraction(step['length'])}


def parts(pairs):
    """Contributions of each pair and spin to the energy, mEh."""
    return {(i, j, spin): 1000*g*Fraction(x) for i, j, s, t in pairs for spin, g, x in (
        ('S', 1, s), ('T', 3, t)) if spin == 'S' or i != j}


def up_to_the_largest(found):
    """Result of a reference, all terms up to the largest l or L, mEh."""
    return sum(sum(parts(pairs).values()) for pairs in found.get('waves') or [found['pairs']])


def new_vectors(first, both, seen=SECOND_VECTORS, new=NEW_VECTORS):
    """Mean and deviation of the vectors of the second step after the first `seen` ones. The run of the
    repetition begins with these; they are taken out of its mean and of its sum of squares."""
    if first['theta'] != both['theta']:
        raise SystemExit('measure-gausslet-mp2: the repetition belongs to another step')
    every = seen+new
    mean_of_new = (every*both['lowering']-seen*first['lowering'])/new
    squares = every*(every-1)*both['left_sigma']**2-seen*(seen-1)*first['left_sigma']**2 - \
        Fraction(seen*new, every)*(first['lowering']-mean_of_new)**2
    return {'lowering': mean_of_new, 'left_sigma': Fraction(math.sqrt(max(0, squares)/(new*(new-1))))}


def collected(results, plan):
    """All numbers of the judgement in mEh; what is missing is missing here."""
    read = results.output

    def energy(name):
        found = read(name)
        return found and 1000*Fraction(found['energy'])

    def total(name):
        found = read(name)
        return found and up_to_the_largest(found)
    n = {key: {} for key in ('point', 'again', 'whole_run', 'whole', 'rule', 'box', 'sum', 'outer',
                             'remainder', 'atoms', 'nuclei', 'atom_changes', 'nuclei_changes', 'gaussian',
                             'same', 'hartree_fock_reference')}
    for s in plan.systems:
        for key, strength in ('point', plan.point), ('whole_run', plan.whole_at[s]):
            found = read(f'mp2-{s}-{strength}')
            if found:
                n[key][s] = second_order_numbers(found)
                again = read(f'again-{s}-{strength}')
                if again:
                    n['again'][s, key] = new_vectors(n[key][s], second_order_numbers(again))
        n['whole'][s] = energy(f'whole-{s}-{plan.whole_at[s]}')
        coarse, middle = energy(f'whole-{s}-{plan.coarse}'), energy(f'whole-{s}-{plan.middle}')
        for key, name, base, other in (
                ('rule', 'finest', coarse, f'complete-{s}-{plan.coarse}-{plan.point}'),
                ('rule', 'finer', coarse, f'complete-{s}-{plan.coarse}-{plan.middle}'),
                ('rule', 'fall', middle, f'complete-{s}-{plan.middle}-{plan.fine}')):
            value = energy(other)
            if None not in (base, value):
                n[key][s, name] = base-value
        for key, base, strength in (('box', coarse, plan.coarse), ('sum', coarse, plan.coarse),
                                    ('outer', middle, plan.middle)):
            value = energy(f'whole-{s}-{strength}-{key}')
            if None not in (base, value):
                n[key][s] = value-base
        found = read(f'remainder-{s}')
        if found:
            n['remainder'][s] = 1000*Fraction(found['left']), 1000*Fraction(found['shown'])
        found = read(f'atom-{s}')
        if found:
            n['atoms'][s] = [parts(wave) for wave in found['waves']]
            n['hartree_fock_reference'][s] = 1000*Fraction(found['hartree_fock'])
        series = {last: read(f'nuclei-{s}-{last}') for last in plan.lasts}
        if all(series.values()):
            n['nuclei'][s] = {last: parts(x['pairs']) for last, x in series.items()}
            if s not in ATOM_REFERENCES:
                n['hartree_fock_reference'][s] = 1000*Fraction(series[plan.lasts[-1]]['hartree_fock'])
        for key, name in ('atom_changes', f'atom-{s}'), ('nuclei_changes', f'nuclei-{s}-{plan.lasts[-1]}'):
            base, others = total(name), [total(f'{name}-{change}') for change in CHANGES]
            if None not in (base, *others):
                n[key][s] = [x-base for x in others]
        found, other = read(f'gaussian-{s}'), read(f'same-{s}')
        if found and other:
            n['gaussian'][s] = 1000*Fraction(found['results']['mp2']['correlation']['value'])
            n['same'][s] = 1000*Fraction(other['results']['energy']['space']['value'])
    for key in n:
        n[key] = {k: v for k, v in n[key].items() if v is not None}
    return n


# Judgement --------------------------------------------------------------------------------------

def magnitude(run):
    """What one step leaves, 1.5 (L + 3 sigma)."""
    return Fraction(3, 2)*(run['lowering']+3*run['left_sigma'])


def added(values):
    """Sum of dictionaries with the same keys."""
    return {key: sum(x[key] for x in values) for key in values[0]}


class Judgement:
    def __init__(self, n, plan):
        self.n, self.plan, self.rows, self.told = n, plan, {}, []
        self.references()
        self.method()
        for s in FULL.systems:
            self.shares(s)
        for s in FULL.same:
            both = [n[key].get(s) for key in ('same', 'gaussian')]
            self.judged(f'{s}: same functions as mahoqc-mp2', None if None in both else abs(
                both[0]-both[1]), SAME)

    def outcome(self, name):
        return self.rows[name][2]

    def all_met(self, beginning):
        return all(row[2] == 'met' for name, row in self.rows.items() if name.startswith(beginning))

    def judged(self, name, value, limit, good=True):
        """met or failed; unresolved without a number or if what it rests on is not met."""
        outcome = 'unresolved' if value is None or not good else 'met' if value <= limit else 'failed'
        self.rows[name] = value, limit, outcome

    def reference_of(self, s):
        """Limit and uncertainty of a system from the program that belongs to it."""
        if s in ATOM_REFERENCES:
            limits, changes = self.atom_limits(s), self.n['atom_changes'].get(s)
        else:
            limits, changes = self.nuclei_limits(s), self.n['nuclei_changes'].get(s)
        if not limits or changes is None:
            return None, None
        limits = [sum(x.values()) for x in limits]
        self.told.append((f'{s}: reference, half range of the tail and changes by {", ".join(CHANGES)}',
                          ', '.join(shown(x) for x in [spread(limits), *changes])))
        return mean(limits), spread(limits)+sum(map(abs, changes))

    def atom_limits(self, s):
        waves = self.n['atoms'].get(s)
        return waves and self.by_pair({k: limits_of_waves([w[k] for w in waves]) for k in waves[0]})

    def nuclei_limits(self, s):
        series = self.n['nuclei'].get(s)
        return series and self.by_pair({k: limits_of_series({x: e[k] for x, e in series.items()})
                                        for k in next(iter(series.values()))})

    @staticmethod
    def by_pair(limits):
        """From six limits of each pair six dictionaries. The fits are linear, so sums over pairs are the
        limits of the sums."""
        return [{k: v[i] for k, v in limits.items()} for i in range(6)]

    def references(self):
        for s in 'He', 'Be':
            one, two = self.atom_limits(s), self.nuclei_limits(s)
            name = f'gate {s}: two nuclei against the partial waves'
            if not (one and two):
                self.judged(name, None, GATES[s])
                continue
            one, two = ({k: v/6 for k, v in added(x).items()} for x in (one, two))
            for key in one if s == 'Be' else ():
                self.told.append((f'gate Be, pair {key[0]}{key[1]} {key[2]}',
                                  f'{shown(one[key])} and {shown(two[key])}'))
            self.judged(name, max(abs(two[k]-one[k]) for k in one), GATES[s])
        gates = all(self.outcome(f'gate {s}: two nuclei against the partial waves') == 'met'
                    for s in ('He', 'Be'))
        self.reference = {}
        for s in FULL.systems:
            value, doubt = self.reference_of(s)
            self.reference[s] = value, doubt
            self.judged(f'{s}: uncertainty of the reference', doubt, UNCERTAINTY[s],
                        gates or s in ATOM_REFERENCES)

    def method(self):
        n, exact_rows = self.n, []
        for s in 'LiH', 'Be':
            left, seen = n['remainder'].get(s, (None, 0))
            exact_rows.append(f'check 3, {s}: exact remainder against 1.5 L')
            self.judged(exact_rows[-1], left, Fraction(3, 2)*seen)
        measure = all(self.outcome(name) == 'met' for name in exact_rows)
        self.left = {}
        for s in FULL.systems:
            for key in 'point', 'whole_run':
                run = n[key].get(s)
                size = run and magnitude(run)
                if run and size > MAGNITUDE:  # one repetition decides
                    again = n['again'].get((s, key))
                    self.told.append((f'check 2, {s}, {key}: first magnitude; with new vectors',
                                      f'{shown(size)}; {shown(again and magnitude(again))}'))
                    size = again and magnitude(again)
                self.left[s, key] = size if measure else None
                if key == 'point' or s == 'LiH':
                    self.judged(f'check 2, {s}: what one step leaves'+(
                        '' if key == 'point' else ' at 0.35'), self.left[s, key], MAGNITUDE)
        for s in FULL.systems:
            run, whole, name = n['whole_run'].get(s), n['whole'].get(s), f'check 1, {s}: '
            for key in dict.fromkeys(('point', 'whole_run')) if s == 'LiH' else ('point',):
                sigma = n[key].get(s, {}).get('sigma')
                label = 'standard deviation'+(' at 0.35' if key == 'whole_run' else '')
                self.judged(name+label, sigma, DEVIATION)
            name += 'energy less that of the whole basis'
            if not run or whole is None:
                self.judged(name, None, None)
                continue
            above, limit = run['energy']-whole, 4*run['sigma']
            if above > limit:
                left = self.left[s, 'whole_run']
                self.judged(name, above, None if left is None else limit+left, left is not None)
            else:  # below it by more than the limit is a failure
                self.rows[name] = above, limit, 'met' if above >= -limit else 'failed'
        for s in 'He', 'Be':
            small, large = (n['rule'].get((s, key)) for key in ('fall', 'finest'))
            self.judged(f'diagonal rule, {s}: size at 0.35 against 0.5',
                        None if None in (small, large) else abs(small), large and abs(large))
        self.rule_falls = all(self.outcome(f'diagonal rule, {s}: size at 0.35 against 0.5') == 'met'
                              for s in ('He', 'Be'))

    def shares(self, s):
        n, run, left = self.n, self.n['point'].get(s), self.left[s, 'point']
        finest, finer = n['rule'].get((s, 'finest')), n['rule'].get((s, 'finer'))
        rule = None if None in (finest, finer) else abs(finest)+abs(finest-finer)
        self.judged(f'share, {s}: diagonal rule', rule, LIMITS['rule'], self.rule_falls)
        counted = self.all_met(f'check 1, {s}: ')
        change = {key: n[key].get(s) for key in ('sum', 'box', 'outer')}
        step = None if None in (run, left) else 3*run['sigma']+left
        self.judged(f'share, {s}: rest', None if None in (step, change['sum']) else step+abs(change['sum']),
                    LIMITS['rest'], counted)
        value, doubt = self.reference[s]
        total = None
        if None not in (step, rule, value, change['box'], change['outer']):
            total = abs(run['energy']-value)+rule+step+doubt+abs(change['box'])+abs(change['outer'])
        self.judged(f'share, {s}: basis and box', total, LIMITS['basis'], counted and self.rule_falls and
                    self.outcome(f'{s}: uncertainty of the reference') == 'met')
        if run and value is not None:
            self.told.append((f'{s}: energy; reference; less this', '; '.join(
                shown(x) for x in (run['energy'], value, run['energy']-value))))
            limit = 1000*Fraction(HARTREE_FOCK[s])
            self.told.append((f'{s}: Hartree-Fock less reference; total less reference', '; '.join(
                shown(x) for x in (run['hartree_fock']-limit,
                                   run['hartree_fock']+run['energy']-limit-value))))
        if s in n['hartree_fock_reference']:
            self.told.append((f'{s}: Hartree-Fock of the reference program less that of G3',
                              f'{float(n["hartree_fock_reference"][s]-1000*Fraction(HARTREE_FOCK[s])):.2g}'))

    def claim(self, s):
        """The rules of the plan, "What may be claimed", for one system."""
        if s not in self.n['point']:
            return ['none, there is no energy']
        outcome = {key: self.outcome(f'share, {s}: {key}') for key in ('diagonal rule', 'rest',
                                                                       'basis and box')}
        found, statistics = [], self.all_met(f'check 1, {s}: ')
        whole = self.all_met(f'check 2, {s}: ')
        if set(outcome.values()) == {'met'} and whole:
            return ['second-order energy with the stated settings, within its shares']
        reference = self.outcome(f'{s}: uncertainty of the reference') == 'met'
        if not reference:
            found.append('no limit of the basis')
        if not whole:
            found.append('an upper value on average, not of the whole basis' if statistics else
                         'the energy with the step is no upper value, check 1 is not met')
        if not (reference and whole):
            same = self.rows.get(f'{s}: same functions as mahoqc-mp2', (0, 0, 'not planned'))[2]
            found.append('the energy of the space, with the agreement in the same functions' if same == 'met'
                         else f'no agreement in the same functions to rest on: {same}')
        found += [f'share {key}: {x}' for key, x in outcome.items() if x != 'met']
        return found

    def good(self):
        return all(row[2] == 'met' for row in self.rows.values())

    def show(self):
        print('| Row | mEh | Limit | Outcome |\n| --- | --- | --- | --- |')
        for name, (value, limit, outcome) in self.rows.items():
            print(f'| {name} | {shown(value)} | {shown(limit)} | {outcome} |')
        print('\n| Reported | mEh |\n| --- | --- |')
        for name, value in self.told:
            print(f'| {name} | {value} |')
        print()
        for s in FULL.systems:
            print(f'Claim for {s}: {"; ".join(self.claim(s))}')


def shown(x):
    return '–' if x is None else f'{float(x):.6f}'


def judge(args, plan):
    pinned, runs = load(args.results/'programs.json'), all_runs(plan)
    if not pinned:
        raise SystemExit('measure-gausslet-mp2: no list was started here')
    for name, value in digests_of(Path(pinned['folder'])).items():
        if value != pinned['digests'].get(name):
            raise SystemExit(f'measure-gausslet-mp2: {name} is not the one of the list any more')
        print(f'{name}: SHA-256 {value}')
    results = Results(args.results, runs, pinned['digests'])
    n = collected(results, plan)
    missing = [x for x in runs if not results.good(x) and (
        not x.startswith('again') or results.needed_again(x))]
    print(f'\nRuns without a result of these settings and programs: {" ".join(missing) or "none"}')
    print()
    for key in 'point', 'whole_run':
        for s, x in n[key].items():
            print(f'{s}, {key}: ' + ', '.join(f'{k} {shown(v)}' for k, v in x.items()))
    for key in 'whole', 'rule', 'box', 'sum', 'outer', 'same', 'gaussian':
        for s, x in n[key].items():
            print(f'{key} {" ".join(s) if isinstance(s, tuple) else s}: {shown(x)}')
    print()
    judgement = Judgement(n, plan)
    single = results.output('integrals-He')
    if single:
        judgement.told.append(('He: single integrals, largest difference of finer sites and quadrature',
                               shown(1000*single['largest'])))
    judgement.show()
    return judgement.good() and not missing


# Made-up numbers --------------------------------------------------------------------------------

def made_up():
    """Every row is met; each number is written here from the plan and not taken from the functions
    above. Energies in mEh."""
    n = {key: {} for key in ('point', 'again', 'whole_run', 'whole', 'rule', 'box', 'sum', 'outer',
                             'remainder', 'atoms', 'nuclei', 'atom_changes', 'nuclei_changes', 'gaussian',
                             'same', 'hartree_fock_reference')}
    f = Fraction
    for s, pairs in (('He', 1), ('H2', 1), ('Be', 2), ('LiH', 2)):
        run = {'energy': f(-40), 'space': f(-39), 'hartree_fock': f(-3000), 'sigma': f('0.01'),
               'lowering': f('0.001'), 'left_sigma': f('0.001')}  # leaves 0.006
        n['point'][s], n['whole_run'][s], n['whole'][s] = dict(run), dict(run), f(-40)
        n['rule'][s, 'finest'], n['rule'][s, 'finer'] = f('-0.05'), f('-0.04')  # 0.06
        n['box'][s], n['sum'][s], n['outer'][s] = f('0.001'), f('-0.002'), f('-0.01')
        n['gaussian'][s], n['same'][s] = f(-39), f('-38.99')
        keys = [(0, 0, 'S'), (0, 1, 'S'), (0, 1, 'T'), (1, 1, 'S')][:1 if pairs == 1 else 4]
        # Terms 3 (l+1/2)^-4 and energies a + 5 (L+1)^-3 - 7 (L+1)^-4, whose limit is -40.03 in all.
        if s in ('He', 'Be'):
            rest = f('-40.03')-3*len(keys)*power_sum(f(1, 2), 4)
            n['atoms'][s] = [{k: 3*(l+f(1, 2))**-4+(rest/len(keys) if l == 0 else 0) for k in keys}
                             for l in range(31)]
            n['atom_changes'][s] = [f('0.001'), f('-0.001'), f(0), f('0.002')]  # 0.004
        n['nuclei'][s] = {last: {k: f('-40.03')/len(keys)+f(5, (last+1)**3)-f(7, (last+1)**4) for k in keys}
                          for last in (16, 18, 20, 22, 24, 26)}
        n['nuclei_changes'][s] = [f('0.001'), f('-0.001'), f(0), f('0.002')]
    for s in 'He', 'Be':
        n['rule'][s, 'fall'] = f('-0.02')
    for s in 'LiH', 'Be':
        n['remainder'][s] = f('0.0015'), f('0.001')
    return n


def rules():
    f, tiny, checks = Fraction, Fraction(1, 10**12), 0

    def expect(what, change, wanted, claims=()):
        """`wanted`: the rows that are not met, with their outcomes; no other row may change."""
        nonlocal checks
        checks += 1
        n = made_up()
        change(n)
        found = Judgement(n, FULL)
        rows = {k: v[2] for k, v in found.rows.items() if v[2] != 'met'}
        if rows != wanted or found.good() != (not wanted):
            raise SystemExit(f'measure-gausslet-mp2: rules: {what}: {rows}')
        for s, text in claims:
            if not any(text in x for x in found.claim(s)):
                raise SystemExit(f'measure-gausslet-mp2: rules: {what}: {found.claim(s)}')

    def put(key, name, value, field=None):
        def change(n):
            if value is None:
                del n[key][name]
            elif field:
                n[key][name][field] = f(value)
            else:
                n[key][name] = value if isinstance(value, (tuple, list)) else f(value)
        return change

    def both(*changes):
        return lambda n: [change(n) for change in changes]
    systems = 'He', 'H2', 'Be', 'LiH'

    def share(s, *names, outcome='unresolved'):
        return {f'share, {s}: {name}': outcome for name in names}
    rule, rest, basis = 'diagonal rule', 'rest', 'basis and box'
    energy = 'energy less that of the whole basis'
    at_035 = 'check 2, LiH: what one step leaves at 0.35'
    no_magnitude = {f'check 2, {s}: what one step leaves': 'unresolved' for s in systems} | {
        at_035: 'unresolved'} | {k: v for s in systems for k, v in share(s, rest, basis).items()}
    expect('all met', lambda n: None, {}, [(s, 'within its shares') for s in systems])
    base = Judgement(made_up(), FULL)
    # 0.03 + 0.06 + 0.03 + 0.006 + 0.004 + 0.001 + 0.01, and 0.03 + 0.006 + 0.002
    for s in systems:
        for name, value in (basis, '0.141'), (rest, '0.038'), (rule, '0.06'):
            if abs(base.rows[f'share, {s}: {name}'][0]-f(value)) > tiny:
                raise SystemExit(f'measure-gausslet-mp2: rules: size of {name} for {s}')
    # Limits from both sides.
    for more in f(0), tiny:
        bad = more > 0
        expect('rule', both(put('rule', ('H2', 'finest'), '-0.21'), put('rule', ('H2', 'finer'), f(
            '-0.02')+more)), share('H2', *[rule]*bad, basis, outcome='failed'),
            [('H2', 'share basis and box: failed')])
        expect('rest', put('sum', 'He', f('0.164')+more),
               share('He', rest, outcome='failed') if bad else {})
        expect('basis', put('outer', 'LiH', -f('0.269')-more),
               share('LiH', basis, outcome='failed') if bad else {})
        expect('same functions', put('same', 'H2', f('-39.02')-more),
               {'H2: same functions as mahoqc-mp2': 'failed'} if bad else {})
        expect('deviation', put('point', 'H2', f('0.02')+more, 'sigma'),
               {'check 1, H2: standard deviation': 'failed'} | share('H2', rest, basis) if bad else {})
        for key, label in ('point', ''), ('whole_run', ' at 0.35'):
            expect('deviation of LiH', put(key, 'LiH', f('0.02')+more, 'sigma'), {
                f'check 1, LiH: standard deviation{label}': 'failed'} | share(
                    'LiH', rest, basis) if bad else {})
        expect('check 3', put('remainder', 'Be', (f('0.0015')+more, f('0.001'))),
               {'check 3, Be: exact remainder against 1.5 L': 'failed'} | no_magnitude if bad else {},
               [(s, 'an upper value on average') for s in systems] if bad else [])
        # Below the whole basis by 4 sigma, above it by 4 sigma + 0.006.
        whole = {f'check 1, LiH: {energy}': 'failed'} | share('LiH', rest, basis)
        expect('below', put('whole_run', 'LiH', f('-40.04')-more, 'energy'), whole if bad else {})
        expect('above', put('whole_run', 'LiH', f('-39.954')+more, 'energy'), whole if bad else {})
        expect('fall', put('rule', ('Be', 'fall'), f('0.05')+more),
               {'diagonal rule, Be: size at 0.35 against 0.5': 'failed'} | {
                   k: v for s in systems for k, v in share(s, rule, basis).items()} if bad else {})
        expect('uncertainty', put('nuclei_changes', 'H2', [f('0.02'), f('-0.01'), f('0.015'),
                                                           f('-0.005')-more]),
               {'H2: uncertainty of the reference': 'failed'} | share('H2', basis) if bad else {},
               [('H2', 'no limit of the basis')] if bad else [])

    def moved(s, by, key=None):
        def change(n):
            for energies in n['nuclei'][s].values():
                energies[key or (0, 0, 'S')] += f(by)
        return change
    lost = {k: v for s in ('H2', 'LiH') for k, v in ({
        f'{s}: uncertainty of the reference': 'unresolved'} | share(s, basis)).items()}
    for s, near, far, key in (('He', '0.0095', '0.0105', None), ('Be', '-0.0495', '-0.0505', (0, 1, 'T'))):
        expect('gate', moved(s, near, key), {})
        expect('gate', moved(s, far, key), {f'gate {s}: two nuclei against the partial waves': 'failed'} |
               lost, [('LiH', 'no limit of the basis')])
    # What one step leaves: the first value above its limit, then the repetition.
    poor = put('point', 'Be', '0.04', 'lowering')  # 0.0645
    again = {'lowering': f('0.03'), 'left_sigma': f('0.001')}  # 0.0495
    check_2 = 'check 2, Be: what one step leaves'
    expect('no repetition', poor, {check_2: 'unresolved'} | share('Be', rest, basis),
           [('Be', 'an upper value on average')])
    expect('repetition', both(poor, lambda n: n['again'].update({('Be', 'point'): again})), {})
    expect('second failure', both(poor, lambda n: n['again'].update({('Be', 'point'): again | {
        'lowering': f('0.031')}})), {check_2: 'failed'}, [('Be', 'an upper value on average')])
    # The same for LiH at 0.35, whose magnitude belongs to check 1 and to the claim, not to the shares.
    poor = put('whole_run', 'LiH', '0.04', 'lowering')
    expect('no repetition at 0.35', poor, {at_035: 'unresolved'}, [('LiH', 'an upper value on average')])
    expect('repetition at 0.35', both(poor, lambda n: n['again'].update({('LiH', 'whole_run'): again})), {})
    expect('second failure at 0.35', both(poor, lambda n: n['again'].update({('LiH', 'whole_run'): again | {
        'lowering': f('0.031')}})), {at_035: 'failed'}, [('LiH', 'an upper value on average')])
    # A claim names only what is there.
    expect('claims', both(put('atom_changes', 'Be', None), put('same', 'LiH', '-38'),
                          put('point', 'LiH', '0.04', 'lowering'), put('point', 'H2', None)), {
        'Be: uncertainty of the reference': 'unresolved', 'LiH: same functions as mahoqc-mp2': 'failed',
        check_2.replace('Be', 'LiH'): 'unresolved', check_2.replace('Be', 'H2'): 'unresolved',
        'check 1, H2: standard deviation': 'unresolved'} | share('Be', basis) | share('LiH', rest, basis) |
           share('H2', rest, basis), [
               ('H2', 'none, there is no energy'), ('Be', 'functions to rest on: not planned'),
               ('LiH', 'functions to rest on: failed')])
    # Without a number for what one step leaves check 1 is met inside of the statistical error only.
    unknown = both(put('remainder', 'LiH', None), put('whole_run', 'He', f('-39.959'), 'energy'))
    expect('unknown remainder', unknown, {
        'check 3, LiH: exact remainder against 1.5 L': 'unresolved',
        f'check 1, He: {energy}': 'unresolved'} | no_magnitude)
    # A missing number leaves its rows unresolved and no other.
    for key, name, rows in (
            ('sum', 'He', share('He', rest)), ('box', 'He', share('He', basis)),
            ('outer', 'He', share('He', basis)), ('rule', ('He', 'finer'), share('He', rule, basis)),
            ('whole', 'He', {f'check 1, He: {energy}': 'unresolved'} | share('He', rest, basis)),
            ('gaussian', 'He', {'He: same functions as mahoqc-mp2': 'unresolved'}),
            ('atom_changes', 'Be', {'Be: uncertainty of the reference': 'unresolved'} | share('Be', basis)),
            ('nuclei', 'He', {'gate He: two nuclei against the partial waves': 'unresolved'} | lost),
            ('nuclei', 'LiH', {'LiH: uncertainty of the reference': 'unresolved'} | share('LiH', basis))):
        expect(f'no {key} {name}', put(key, name, None), rows)
    if parts([[0, 0, -0.5, 0.0], [0, 1, -0.25, -0.125]]) != {(0, 0, 'S'): -500, (0, 1, 'S'): -250,
                                                             (0, 1, 'T'): -375}:
        raise SystemExit('measure-gausslet-mp2: rules: parts of the energy')
    checks += 1+tails()+files()
    print(f'{checks} judgements on made-up numbers as expected')
    return True


def files():
    """What is formed from results before the judgement."""
    f = Fraction
    # A reference whose first term alone changes, by 0.001 of S and 0.002 of T.
    waves = [[[0, 0, f(-1), f(0)], [0, 1, f(-2), f(-1)]], [[0, 0, f(-3), f(0)], [0, 1, f(-1), f(-1)]]]
    other = [[[0, 0, f(-1), f(0)], [0, 1, f('-2.001'), f('-1.002')]], waves[1]]
    if up_to_the_largest({'waves': waves}) != -13000 or up_to_the_largest({'waves': other}) != -13007 or \
            up_to_the_largest({'pairs': waves[0]}) != -6000:
        raise SystemExit('measure-gausslet-mp2: rules: sum over the terms of a reference')
    # Mean and deviation of 32 numbers from those of 8 and of all 40, in the digits of a result.
    numbers = [f(k*k*7919 % 1009, 10**9) for k in range(40)]

    def printed(x):
        m = mean(x)
        return {'lowering': f(repr(float(m))), 'theta': f(1), 'left_sigma': f(repr(math.sqrt(
            sum((y-m)**2 for y in x)/(len(x)*(len(x)-1)))))}
    found, wanted = new_vectors(printed(numbers[:8]), printed(numbers)), printed(numbers[8:])
    if any(abs(found[k]-wanted[k]) > f(1, 10**12)*wanted[k] for k in found):
        raise SystemExit('measure-gausslet-mp2: rules: vectors of the repetition')
    # A result is good only with its input, its program and unchanged files, those of its export too.
    with tempfile.TemporaryDirectory() as directory:
        folder, texts, programs = Path(directory), {'a': 'x', 'b': 'y'}, {'one': '1', 'two': '2'}

        def results():
            return Results(folder, {'a': Run('one', [], text=texts['a']), 'b': Run(
                'two', [], ['a'], texts['b'])}, programs)
        for name in 'a', 'b':
            (folder/name).mkdir()
            for file in 'output.json', 'array.bin':
                (folder/name/file).write_text(name)
            (folder/name/'record.json').write_text(json.dumps(results().key(name) | {
                'status': 0, 'files': files_of(folder/name)}))
        good = [results().good('b')]
        for place, key in (texts, 'a'), (texts, 'b'), (programs, 'one'), (programs, 'two'):
            old, place[key] = place[key], 'new'
            good.append(results().good('b'))
            place[key] = old
        good.append(results().good('b'))
        (folder/'a/array.bin').write_text('other')
        good.append(results().good('b'))
        if good != [True, False, False, False, False, True, False]:
            raise SystemExit(f'measure-gausslet-mp2: rules: old results {good}')
    return 3


def tails():
    """Series that follow the law with two terms have one limit for all six fits, in fractions. With four
    terms the fits with four agree; changing the last point leaves the fits without it."""
    f = Fraction
    if abs(power_sum(f(1, 2), 4)-f(math.pi**4/6)) > f(1, 10**12) or \
            abs(power_sum(f(1), 6)-f(math.pi**6/945)) > f(1, 10**12):
        raise SystemExit('measure-gausslet-mp2: rules: sums of powers')
    for n, equal in (2, (0, 1, 2, 3, 4, 5)), (4, (2, 5)):
        a = [f(7), f(-3), f(2), f(5)][:n]
        waves = [sum(c*(l+f(1, 2))**(-4-k) for k, c in enumerate(a)) for l in range(31)]
        whole = sum(c*power_sum(f(1, 2), 4+k) for k, c in enumerate(a))
        series = {x: 9+sum(c*f(x+1)**(-3-k) for k, c in enumerate(a)) for x in (16, 18, 20, 22, 24, 26)}
        for limits, wanted, last in ((limits_of_waves, whole, 30), (limits_of_series, f(9), 26)):
            given = waves if last == 30 else series
            found = limits(given)
            near = tuple(i for i, x in enumerate(found) if abs(x-wanted) < f(1, 10**12))
            if near != equal:
                raise SystemExit(f'measure-gausslet-mp2: rules: tail with {n} terms: {near}')
            other = given[:30]+[given[30]+1] if last == 30 else given | {26: given[26]+1}
            again = limits(other)
            if again[3:] != found[3:] or any(x == y for x, y in zip(again[:3], found)):
                raise SystemExit('measure-gausslet-mp2: rules: the last point')
    if mean([f(1), f(5), f(3)]) != 3 or spread([f(1), f(5), f(3)]) != 2:
        raise SystemExit('measure-gausslet-mp2: rules: mean and half range')
    return 6


def small():
    """Be by both programs: l up to 30 against L = 4, 6, 8 with 8 elements and a tail of two terms. The
    limit for each pair and spin is a fifth of the gate of the plan."""
    try:
        import numpy  # noqa: F401
    except ModuleNotFoundError:
        print('no NumPy')
        raise SystemExit(77) from None

    def solve(*words):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/'result.json'
            subprocess.run([sys.executable, str(REFERENCE), *words, '--output', str(path)], check=True)
            return exact(path)
    atom = solve('atom', '--charge', '4', '--elements', '30', '--first', '0.005', '--extent', '60')
    series = {last: solve('nuclei', '--charges', '4', '0', '--distance', '0.5', '--last', str(last),
                          '--elements', '8', '--first', '0.04', '--extent', '25') for last in (4, 6, 8)}
    good = True
    for name, found in ('atom', atom), ('two nuclei', series[8]):
        difference = abs(found['hartree_fock']-Fraction(HARTREE_FOCK['Be']))
        print(f'{name}: Hartree-Fock energy from that of G3 {float(difference):.1e} hartree')
        good &= difference <= Fraction(1, 10**8)
    waves, energies = [parts(x) for x in atom['waves']], {k: parts(x['pairs']) for k, x in series.items()}
    for key in waves[0]:
        one = mean(limits_of_waves([x[key] for x in waves]))
        two = solved([[Fraction(1), Fraction(k+1)**-3, Fraction(k+1)**-4] for k in energies],
                     [x[key] for x in energies.values()])[0]
        print(f'pair {key}: {shown(one)} and {shown(two)} mEh')
        good &= abs(one-two) <= GATES['Be']/5
    return good


def main():
    if sys.argv[1:2] == ['child']:
        child(sys.argv[2], int(sys.argv[3]), sys.argv[4:])
        return True
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('mode', choices=('list', 'run', 'judge', 'rules', 'small'))
    parser.add_argument('--results', type=Path, help='folder of the results, outside of the tree')
    parser.add_argument('--programs', type=Path, help='folder of the MahoQC programs')
    parser.add_argument('--launcher', type=shlex.split, default=[], help='command before these programs')
    parser.add_argument('--threads', type=int, default=16)
    parser.add_argument('--memory', type=int, default=48, help='GB for all runs at once')
    parser.add_argument('--small', action='store_true')
    parser.add_argument('--only', nargs='+', help='names of runs; what they read has to be there')
    args = parser.parse_args()
    plan = SMALL if args.small else FULL
    if args.mode in ('rules', 'small'):
        return {'rules': rules, 'small': small}[args.mode]()
    if args.mode == 'list':
        for name, run in all_runs(plan).items():
            print(f'{name}: {run.threads} threads, {run.memory} GB, {run.seconds} s'
                  f'{", only if check 2 asks for it" if name.startswith("again") else ""}')
        return True
    if args.results is None or args.mode == 'run' and not args.programs:
        parser.error('--results is required, and for run --programs')
    args.results = args.results.resolve()
    if args.mode == 'judge':
        return judge(args, plan)
    args.programs = args.programs.resolve()
    return compute(args, plan)


if __name__ == '__main__':
    raise SystemExit(0 if main() else 1)
