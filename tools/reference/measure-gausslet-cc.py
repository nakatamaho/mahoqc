#!/usr/bin/env python3
"""Measurements of G6, part C: coupled cluster with gausslets, its references, checks and shares.

Plan, settings, limits and rules: docs/verification/gausslet-cc.md, "Measurements on full systems" and
"Settings of part C". They are not changed here. Equations: GCL-EQ-008 to GCL-EQ-011 of
docs/formulation/gausslet/gausslet-cc.md. Numerics, no symbolic proof. It uses the inputs, records and the
judgement of G5 by measure-gausslet-mp2.py.

  list    the runs with their threads, memory and estimated times
  run     starts each run that has no result yet, as many at once as --threads and --memory allow, the
          longest chain first. A result belongs to its program or script, its input and the results it
          reads, and is not computed again while they stay. After a run that took three times its estimate,
          or twice the time of the whole list, nothing more is started; exit status 3
  judge   reads files only, forms every check, share and claim: met, failed, unresolved or estimated. Exit
          status 1 unless all runs have a result and no row is failed or unresolved
  rules   the same judgement on made-up numbers, one for each outcome

--exports is the folder of the long runs of G5. It is only read: its exports are used again, and the shares,
references and checks of G5 are formed from it. --small tries the whole way with He in coarser settings; its
numbers have no meaning.
"""
import argparse
import copy
import importlib.util
import json
import os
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
spec = importlib.util.spec_from_file_location('measure_g5', ROOT/'tools/reference/measure-gausslet-mp2.py')
g5 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(g5)
BLOCKS = ROOT/'tools/symbolic/cc_gausslet_blocks.py'
SITES = ROOT/'tools/symbolic/mp2_gausslet_blocks.py'  # its classes are used by BLOCKS
ELECTRONS = ROOT/'tools/reference/two-electron-reference.py'
PROGRAMS = 'mahoqc-gausslet-mp2', 'mahoqc-gausslet-cc', 'mahoqc-cc'
# Programs of the long runs of G5, beginning of the SHA-256 in docs/verification/gausslet-mp2.md.
G5_PROGRAMS = {'mahoqc-gausslet-scf': '525b56a13d0a55e2', 'mahoqc-gausslet-mp2': '66947fd0a458a327',
               'mahoqc-mp2': '9515e23c9541b502', 'mp2_gausslet_blocks.py': '26038007ccc1858b',
               'gausslet-mp2-reference.py': 'c8910e8365009742'}

# Settings ---------------------------------------------------------------------------------------

SYSTEMS = 'He', 'H2', 'Be', 'LiH'
# Gaussians of the row "same functions": for each nucleus and l the exponents a b^k, k < K, six digits.
GAUSSIANS = {'He': [[(0.12, 2.4, 11), (0.3, 2.3, 6), (0.6, 2.4, 5), (1, 2.5, 3)]],
             'Be': [[(0.02, 2.6, 13), (0.04, 2.6, 8), (0.1, 2.7, 5), (0.2, 2.8, 2)]],
             'LiH': [[(0.025, 2.6, 13), (0.05, 2.5, 8), (0.1, 2.6, 4)],
                     [(0.04, 2.4, 9), (0.08, 2.5, 4), (0.2, 2.6, 2)]]}
FULL = SimpleNamespace(
    systems=SYSTEMS, point='0.28', coarse='0.5', middle='0.35', space=g5.SPACES,
    active={'He': 100, 'H2': 100, 'Be': 150, 'LiH': 100}, vectors={'He': 16, 'H2': 32, 'Be': 16, 'LiH': 16},
    whole=[(s, '0.5') for s in SYSTEMS]+[('He', '0.35')], same=('He', 'Be', 'LiH'),
    triples={'Be': (60, 100, 200), 'LiH': (60, 100, 200)}, step_vectors=g5.VECTORS, orders=(6, 8, 10),
    sizes={'He': (60, 90, 135), 'H2': (100, 150, 225)}, limits=(180, 540, 1200))
SMALL = SimpleNamespace(
    systems=('He',), point='0.35', coarse='0.5', middle='0.5', space={'He': (3, 60)}, active={'He': 30},
    vectors={'He': 8}, whole=[('He', '0.5')], same=('He',), triples={'He': (20,)}, step_vectors=16,
    orders=(3, 4, 5), sizes={'He': (10, 15, 20)}, limits=(5, 10, 15))

# Limits, mEh.
SHARES = {'virtual space': Fraction('0.2'), 'diagonal rule': Fraction('0.4'),
          'basis and box': Fraction('0.4')}
LEFT = Fraction('0.06')  # GCL-EQ-010, fixed before part C
CHANGE, RESIDUAL = Fraction('0.0005'), Fraction('2e-3')  # check 1a; the second one is 2e-6 hartree
SAME_SPACE, DEVIATION = Fraction('0.001'), Fraction('0.03')
SAME, SAME_TRIPLES = Fraction('0.02'), Fraction('0.005')
GATE, UNCERTAINTY = Fraction('0.005'), Fraction('0.01')
AGAIN = Fraction('1e-6')  # readings: the energies of G5 come out again
HARTREE_FOCK_DOUBT = {'He': Fraction('1.6e-8'), 'H2': Fraction('3e-9')}  # G3, rounded up
# Shares of the Hartree-Fock energy at 0.28, G3: basis and box, diagonal rule, rest. Reported only.
HARTREE_FOCK_SHARES = {'He': '0.0470; 0.0000186; 0.00052', 'H2': '0.0195; 0.00000839; 0.00032',
                       'Be': '0.2541; 0.0000446; 0.0041', 'LiH': '0.1157; 0.0000382; 0.0041'}
LIST_SECONDS = 2*3600  # plan, "Parts, order and time"


# Runs -------------------------------------------------------------------------------------------

def gaussian_shells(system):
    return [{'atom': atom, 'angular_momentum': l, 'exponents': [float(f'{a*b**k:.6g}') for k in range(count)]}
            for atom, sets in enumerate(GAUSSIANS[system]) for l, (a, b, count) in enumerate(sets)]


def model(system):
    return 'ccsd' if system in ('He', 'H2') else 'ccsd(t)'


def all_runs(plan):
    result = {}

    def add(name, program, arguments, needs=(), **more):
        result[name] = g5.Run(program, arguments, list(needs), **more)

    def native(name, program, needs, text, **more):
        add(name, program, ['input.json'], needs, text=text, **more)

    def script(name, program, mode, needs, *words, **more):
        add(name, program, [mode, *(f'../{x}/output.json' for x in needs), *words, '--output', 'output.json'],
            needs, **more)
    exports = g5.export_runs(g5.FULL)
    wanted = {(s, g) for s in plan.systems for g in (plan.point, plan.coarse)} | set(plan.whole)
    for s, g in sorted(wanted):
        result[g5.exported(s, g)] = exports[g5.exported(s, g)]

    def space(name, s, g, functions, vectors, active, mib=8192, **more):
        native(name, 'mahoqc-gausslet-mp2', [g5.exported(s, g)], g5.document(s, gausslet_mp2={
            'reference': f'../{g5.exported(s, g)}/output.json', 'functions': functions,
            'random_vectors': vectors, 'memory_mib': mib, 'active': {
                'orbitals': active, 'integrals': True}} | more.pop('step', {}),
            numerics={'scalar_type': 'binary64'}), **more)

    def coupled(name, needs, s, vectors, mib=16384, **more):
        native(name, 'mahoqc-gausslet-cc', [needs], g5.document(s, gausslet_cc={
            'space': f'../{needs}/output.json', 'model': model(s), 'random_vectors': vectors, 'seed': g5.SEED,
            'memory_mib': mib}, numerics={'scalar_type': 'binary64'}), **more)
    # Minutes at 0.28 by the plan; a tenth at 0.5 and half at 0.35.
    minutes = {'He': (6, 17), 'H2': (9, 43), 'Be': (36, 46), 'LiH': (37, 51)}
    for s, g in sorted(wanted):
        part = {plan.point: 60, '0.35': 30}.get(g, 6)
        functions, first = g5.shells(s, plan), plan.space[s][1]
        space(f'space-{s}-{g}', s, g, functions, plan.step_vectors, plan.active[s], step={
            'space': first, 'seed': g5.SEED, 'second_step_vectors': g5.SECOND_VECTORS},
            seconds=max(60, minutes[s][0]*part), memory=2)
        coupled(f'cc-{s}-{g}', f'space-{s}-{g}', s, plan.vectors[s], seconds=max(60, minutes[s][1]*part),
                memory=6 if plan.active[s] > 100 else 2)
    # Threads, GB and seconds of the scripts, from the small cases and the third power of the blocks.
    whole = {'He-0.5': (4, 2, 15), 'He-0.35': (6, 6, 240), 'H2-0.5': (4, 2, 60), 'Be-0.5': (6, 5, 240),
             'LiH-0.5': (8, 20, 1700)}
    once = {'He-0.5': (4, 2, 15), 'He-0.35': (6, 6, 90), 'H2-0.5': (4, 2, 30), 'Be-0.5': (6, 5, 90),
            'LiH-0.5': (6, 14, 600)}
    for s, g in plan.whole:
        for kind, words, cost in ('whole', [], whole), ('method', [
                '--functions', 'input.json', '--space', str(plan.space[s][1]), '--active',
                str(plan.active[s])], once):
            threads, memory, seconds = cost[f'{s}-{g}']
            text = json.dumps({'gausslet_mp2': {'functions': g5.shells(s, plan)}}, indent=1)+'\n'
            script(f'{kind}-{s}-{g}', BLOCKS, kind, [g5.exported(s, g)], *words, threads=threads,
                   memory=memory, seconds=seconds, text=text if words else '')
    for s in plan.systems:
        script(f'complete-{s}', BLOCKS, 'complete', [f'space-{s}-{plan.coarse}', g5.exported(s, plan.point)],
               threads=4, memory=10 if plan.active[s] > 100 else 4,
               seconds={'He': 200, 'H2': 400, 'Be': 1000, 'LiH': 800}[s])
    for s in plan.same:
        space(f'same-space-{s}', s, plan.point, gaussian_shells(s), 0, 1000,
              seconds={'He': 180, 'Be': 300, 'LiH': 600}[s], memory=2)
        coupled(f'same-{s}', f'same-space-{s}', s, 0, seconds=60, memory=2)
        basis = [{'atom': x['atom'], 'angular_momentum': x['angular_momentum'], 'exponents': [str(y)],
                  'coefficients': ['1']} for x in gaussian_shells(s) for y in x['exponents']]
        native(f'gaussian-{s}', 'mahoqc-cc', [], g5.document(
            s, method={'name': 'rhf'}, basis={'shells': basis, 'functions': 'spherical'},
            cc={'model': model(s), 'memory_mib': 20000}, output={'prefix': 'gaussian'}, numerics={
                'scalar_type': 'binary64', 'thresholds': {'overlap_eigenvalue': 1e-7}}), memory=3)
    for s, spaces in plan.triples.items():
        for m in spaces:
            large = m > 150
            space(f'triples-space-{s}-{m}', s, plan.coarse, g5.shells(s, plan), 0, m, 6144 if large else 8192,
                  step={'space': plan.space[s][1]}, seconds=600 if large else 180, memory=7 if large else 2)
            coupled(f'triples-{s}-{m}', f'triples-space-{s}-{m}', s, 0, 24576 if large else 16384,
                    seconds=600 if large else 60, memory=26 if large else 3)
    for order in plan.orders if 'He' in plan.systems else ():
        script(f'distances-{order}', ELECTRONS, 'distances', [], '--order', str(order),
               seconds={10: 30}.get(order, 10))
    for s in set(plan.sizes) & set(plan.systems):
        for seed in 1, 2:
            script(f'gaussians-{s}-{seed}', ELECTRONS, 'gaussians', [], '--system', s, '--seed', str(seed),
                   '--sizes', *map(str, plan.sizes[s]), '--limits', *map(str, plan.limits), '--state',
                   'state.json', seconds=plan.limits[-1]+300)
    return result


# Computation ------------------------------------------------------------------------------------

def digests_of(folder):
    paths = [folder/x for x in PROGRAMS]+[ELECTRONS]
    result = {x.name: g5.digest(x.read_bytes()) for x in paths}
    # The blocks depend on the classes of G5.
    result[BLOCKS.name] = g5.digest(BLOCKS.read_bytes()+SITES.read_bytes())
    return result


def g5_results(folder):
    """The results of G5 with the programs of its record."""
    digests = g5.load(folder/'programs.json').get('digests', {})
    for name, value in G5_PROGRAMS.items():
        if not digests.get(name, '').startswith(value):
            raise SystemExit(f'measure-gausslet-cc: {name} of the runs of G5 is not that of its record')
    return g5.Results(folder, g5.all_runs(g5.FULL), digests)


class Results(g5.Results):
    """As in G5; the exports are those of G5 through links in the folder."""

    def key(self, name):
        run = self.runs[name]
        return {'program': self.programs[getattr(run.program, 'name', run.program)],
                'input': g5.digest((shlex.join(run.arguments)+'\n'+run.text).encode()),
                'read': {x: self.record(x).get('files') for x in run.needs}}

    def stop(self, name):
        if self.fits(name) and self.record(name).get('late'):
            return f'{name} took three times its expected time'
        return None


def opened(args, plan, digests):
    runs = all_runs(plan)
    given = g5_results(args.exports)
    results = Results(args.results, runs, digests | {
        'mahoqc-gausslet-scf': given.programs['mahoqc-gausslet-scf']})
    return runs, results, given


def compute(args, plan):
    digests = digests_of(args.programs)
    runs, results, _ = opened(args, plan, digests)
    args.results.mkdir(parents=True, exist_ok=True)
    for name in [x for x in runs if x.startswith('export-')]:
        link = args.results/name
        if not link.is_symlink():
            link.symlink_to(os.path.relpath(args.exports/name, args.results))
        if not results.good(name):
            raise SystemExit(f'measure-gausslet-cc: {name} is not the export of the record of G5')
    if args.only:
        if set(args.only)-set(runs):
            raise SystemExit('measure-gausslet-cc: unknown run')
    chosen = {k: v for k, v in runs.items() if not k.startswith('export-') and (
        not args.only or k in args.only)}
    for run in chosen.values():
        if run.threads > args.threads or run.memory > args.memory:
            raise SystemExit('measure-gausslet-cc: a run needs more threads or memory than allowed')
    pinned, begin = args.results/'programs.json', time.monotonic()
    before = g5.load(pinned)
    for name, value in digests.items():
        if before and before['digests'].get(name) != value:
            print(f'{name} has changed: what it computed is computed again', flush=True)

    def used():
        return before.get('seconds', 0)+time.monotonic()-begin

    def pin():
        pinned.write_text(json.dumps({'folder': str(args.programs), 'exports': str(args.exports),
                                      'digests': digests, 'seconds': round(used(), 1)}, indent=1)+'\n')
    pin()

    def chain(name):
        """Seconds from the start of a run to the end of the longest chain that waits for it."""
        return chosen[name].seconds+max([chain(x) for x in chosen if name in chosen[x].needs], default=0)
    waiting = sorted(chosen, key=lambda x: -chain(x))
    active, good, bad = {}, set(), set()
    halt = next(filter(None, map(results.stop, chosen)), None)

    def stop(*_):
        for process, *_ in active.values():
            process.terminate()
        for process, *_ in active.values():
            process.wait()
        raise SystemExit('measure-gausslet-cc: stopped')
    signal.signal(signal.SIGTERM, stop)
    signal.signal(signal.SIGINT, stop)

    def start(name):
        run, folder, key = chosen[name], args.results/name, results.key(name)
        folder.mkdir(parents=True, exist_ok=True)
        goes_on = g5.load(folder/'key.json') == key
        for old in folder.iterdir():
            if not (goes_on and old.name == 'state.json'):
                old.unlink()
        (folder/'key.json').write_text(json.dumps(key))
        if run.text:
            (folder/'input.json').write_text(run.text)
        native = not isinstance(run.program, Path)
        command = [str(args.programs/run.program)] if native else [sys.executable, str(run.program)]
        environment = os.environ | {'OPENBLAS_NUM_THREADS': str(run.threads), 'OMP_NUM_THREADS': str(
            run.threads)}
        process = subprocess.Popen(
            (args.launcher if native else [])+['python3' if native else sys.executable, str(
                ROOT/'tools/reference/measure-gausslet-mp2.py'), 'child', str(folder), str(g5.limit_of(run)),
                *command, *run.arguments], env=environment, stdin=subprocess.DEVNULL)
        active[name] = process, key, native

    def finish(name):
        process, key, native = active.pop(name)
        folder = args.results/name
        record = key | (g5.load(folder/'child.json') or {'status': process.returncode or 1})
        if native and (folder/'output.txt').exists():
            (folder/'output.txt').rename(folder/'output.json')
        if record['status'] == 0 and not (folder/'output.json').exists():
            record['status'] = 1
        if record['status'] == 0:
            (folder/'key.json').unlink(missing_ok=True)  # state.json stays, with the functions found
            if native:
                record['source_revision'] = g5.load(folder/'output.json')['provenance']['source_revision']
        record['files'] = g5.files_of(folder)
        (folder/'record.json').write_text(json.dumps(record, indent=1)+'\n')
        results.changed(name)
        (good if record['status'] == 0 else bad).add(name)
        print(f'{time.strftime("%H:%M:%S")} {name}: status {record["status"]}, {record.get("seconds")} s of '
              f'{chosen[name].seconds}, {record.get("MiB")} MiB', flush=True)
        pin()

    while active or waiting and not halt:
        if waiting and used() > 2*LIST_SECONDS:
            halt = halt or 'the list has taken twice its expected time'
        for name in list(waiting):
            run = chosen[name]
            if halt or any(x in waiting or x in active for x in run.needs):
                continue
            if results.good(name):
                waiting.remove(name)
                good.add(name)
            elif not all(map(results.good, run.needs)):
                print(f'{name}: not started, without a result that it needs', flush=True)
                waiting.remove(name)
                bad.add(name)
            elif sum(chosen[x].threads for x in active)+run.threads <= args.threads and \
                    sum(chosen[x].memory for x in active)+run.memory <= args.memory:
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


# Numbers from the files --------------------------------------------------------------------------

def of_g5(given):
    """What the plan takes from G5, by its own judgement."""
    n = g5.collected(given, g5.FULL)
    judgement, result = g5.Judgement(n, g5.FULL), {}
    for s in SYSTEMS:
        value, doubt = judgement.reference[s]
        rule = judgement.rows[f'share, {s}: diagonal rule']
        result[s] = {
            'point': n['point'].get(s), 'rule': rule[0] if rule[2] == 'met' else None,
            'box': n['box'].get(s), 'outer': n['outer'].get(s), 'checks': judgement.all_met(
                f'check 1, {s}: ') and judgement.all_met(f'check 2, {s}: '),
            'reference': value if judgement.outcome(f'{s}: uncertainty of the reference') == 'met' else None,
            'doubt': doubt}
    return result


def collected(results, given, plan):
    """All numbers of the judgement, energies in mEh; what is missing is missing here."""
    read = results.output
    n = {key: {} for key in ('program', 'whole', 'method', 'complete', 'same', 'gaussian', 'triples',
                             'distances', 'electrons')} | {'g5': of_g5(given)}

    def value(x):
        return None if x is None else 1000*Fraction(x['value'])
    for name in results.runs:
        if name.startswith('export-') or not read(name):
            continue
        kind, *rest = name.split('-')
        found, key = read(name), tuple(rest)
        if kind == 'cc':
            space, r = read('-'.join(['space', *rest])), found['results']
            second = g5.second_order_numbers(space)
            n['program'][key] = {
                'energy': value(r['energy']['correlation']), 'active': value(r['energy']['active_space']),
                'singles': value(r['energy']['singles_outside']), 'sigma': value(r['standard_deviation']),
                'ratio': Fraction(r['ratio']['value']), 'second_active': value(
                    r['second_order']['active_space']), 'left_second': g5.magnitude(second),
                'second': second, 'hartree_fock': value(r['energy']['reference']),
                'orbitals': r['active_space']['active'], 'first_space': space['results']['space']['kept'],
                'resolved': r['energy']['outside_resolved'],
                'triples': value(r['triples'] and r['triples']['correction'])}
        elif kind in ('whole', 'method'):
            n[kind][key] = {k: 1000*Fraction(v) for k, v in found.items() if k in (
                'energy', 'change', 'residual', 'active_space', 'second_order_active', 'second_order')}
            if kind == 'method':
                n[kind][key] |= {'ratio': Fraction(found['ratio']), 'orbitals': found['active'],
                                 'first_space': found['first_space']}
        elif kind == 'complete':
            n[kind][rest[0]] = {(a, b): 1000*Fraction(found[a][b]) for a in ('rule', 'complete')
                                for b in ('energy', 'second_order')} | {'orbitals': found['active']}
        elif kind == 'gaussian':
            r = found['results']['cc']
            n[kind][rest[0]] = value(r['ccsd']['correlation']), value(
                r['triples'] and r['triples']['correction']), r['alpha']['active_virtual']
        elif kind in ('same', 'triples') and rest[0] != 'space':
            r = found['results']
            numbers = (value(r['energy']['active_space']), value(r['triples'] and r['triples']['correction']),
                       r['active_space']['active'])
            n[kind][rest[0] if kind == 'same' else (rest[0], int(rest[1]))] = numbers
        elif kind == 'distances':
            n[kind][int(rest[0])] = 1000*Fraction(found['energy']), found['functions'], found['condition']
        elif kind == 'gaussians':
            if not found['reached']:  # the last set was not begun in its time: no result
                continue
            sets = [1000*Fraction(x['energy']) for x in found['sets']]
            n['electrons'][rest[0], int(rest[1])] = {
                'energy': 1000*Fraction(found['energy']), 'lowering': sets[-2]-sets[-1],
                'ended': found['sets'][-1]['ended'], 'condition': found['sets'][-1]['condition']}
    return n


# Judgement --------------------------------------------------------------------------------------

class Judgement:
    """Rows (value, limit, outcome), reported numbers and claims by the rules of the plan."""

    def __init__(self, n, plan=FULL):
        self.n, self.plan, self.rows, self.told = n, plan, {}, []
        self.whole_basis()
        self.functions()
        self.two_electrons()
        for s in SYSTEMS:
            self.shares(s)

    def outcome(self, name):
        return self.rows[name][2]

    def met(self, *names):
        return all(self.outcome(x) == 'met' for x in names)

    def resolved(self, name):
        return self.outcome(name) in ('met', 'failed')

    def judged(self, name, value, limit, good=True):
        """met or failed; unresolved without a number or if what it rests on is missing."""
        outcome = 'unresolved' if value is None or not good else 'met' if value <= limit else 'failed'
        self.rows[name] = value, limit, outcome

    def whole_basis(self):
        """Checks 1a and 1b."""
        self.first, self.second = {}, {}
        for s, g in self.plan.whole:
            whole, method, program = (self.n[k].get((s, g)) for k in ('whole', 'method', 'program'))
            where = f'{s} at {g}'
            ends = whole and max(abs(whole['change'])/CHANGE, whole['residual']/RESIDUAL)
            name = f'check 1a, {where}: method less whole basis'
            left = added = None
            if whole and method:
                left, added = method['energy']-whole['energy'], method['energy']-method['active_space']
                self.told.append((f'{where}: whole basis; without noise; f; error over added', '; '.join((
                    shown(whole['energy']), shown(method['energy']), shown(method['ratio']),
                    f'{float(left/added):.4f}'))))
            self.judged(name, None if left is None else abs(left), added and LEFT*abs(added),
                        ends is not None and ends <= 1)
            self.first[s, g] = name
            space = f'check 1b, {where}: same active space'
            apart = method and program and max(abs(method['active_space']-program['active']), abs(
                method['second_order_active']-program['second_active']))
            if method and program:
                self.told.append((f'{where}: first space and active orbitals, program; without noise',
                                  '; '.join(f'{x["first_space"]}, {x["orbitals"]}' for x in (
                                      program, method))))
            self.judged(space, apart, SAME_SPACE, bool(apart is not None and all(
                program[k] == method[k] for k in ('first_space', 'orbitals'))))
            name = f'check 1b, {where}: program less method'
            both = method and program
            self.judged(name, both and abs(program['energy']-method['energy']), both and (
                4*program['sigma']+program['ratio']*program['left_second']), bool(
                    both and program['resolved']) and self.met(space))
            self.second[s, g] = name

    def functions(self):
        """Check 3."""
        for s in self.plan.same:
            one, two = self.n['same'].get(s), self.n['gaussian'].get(s)
            if one and two:
                self.told.append((f'{s}: active orbitals of the same functions, gausslets; Gaussians',
                                  f'{one[2]}; {two[2]}'))
            for k, what, limit in (0, 'CCSD', SAME), (1, 'triples', SAME_TRIPLES):
                if k and s == 'He':
                    continue
                self.judged(f'check 3, {s}: same functions as mahoqc-cc, {what}', None if not (
                    one and two) or None in (one[k], two[k]) else abs(one[k]-two[k]), limit)

    def two_electrons(self):
        """Check 4. All energies are upper values, so the lowest one of a system is the reference."""
        distances, runs = self.n['distances'], self.n['electrons']
        every = [distances.get(k) for k in self.plan.orders]
        last = [x and x[0] for x in every[-2:]]
        if None not in every:
            self.told.append(('He: functions of three distances: number, energy, condition of the overlap',
                              '; '.join(f'{k}, {float(x):.7f}, {c:.1e}' for x, k, c in every)))
        starts = {s: [runs.get((s, seed)) for seed in (1, 2)] for s in ('He', 'H2')}
        gate = 'check 4, He: functions of three distances against correlated Gaussians'
        complete = None not in (*every, *starts['He'])
        self.judged(gate, abs(last[1]-min(x['energy'] for x in starts['He'])) if complete else None, GATE)
        self.reference = {}
        for s, both in starts.items():
            name, doubt, energy = f'check 4, {s}: uncertainty of the exact energy', None, None
            if None not in both and (s != 'He' or complete):
                energies, lowerings = [x['energy'] for x in both], [x['lowering'] for x in both]
                doubt = max(lowerings+([last[0]-last[1]] if s == 'He' else [])) + \
                    abs(energies[0]-energies[1])+HARTREE_FOCK_DOUBT[s]
                energy = min(energies+(last[1:] if s == 'He' else []))
                self.told.append((
                    f'{s}: two starts; last lowerings; end of the variation; condition of the overlap',
                    '; '.join((*(f'{float(x):.7f}' for x in energies), *map(shown, lowerings), ', '.join(
                        x['ended'] for x in both), ', '.join(f'{float(x["condition"]):.1e}' for x in both)))))
            self.judged(name, doubt, UNCERTAINTY, self.met(gate))
            self.reference[s] = energy and energy-1000*Fraction(g5.HARTREE_FOCK[s]), doubt

    def shares(self, s):
        n, old, run = self.n, self.n['g5'].get(s) or {}, self.n['program'].get((s, self.plan.point))
        # The energies of G5 with the same seed.
        name = f'{s}: second-order energy of G5 again'
        both = run and old.get('point')
        self.judged(name, both and max(abs(run['second'][k]-old['point'][k]) for k in (
            'energy', 'sigma', 'lowering', 'left_sigma')), AGAIN)
        deviation = f'check 2, {s}: standard deviation'
        self.judged(deviation, run and run['sigma'], DEVIATION)
        step = run and run['ratio']*run['left_second']
        noise = run and 3*run['sigma']+LEFT*abs(run['energy']-run['active'])+step
        virtual, rule, basis = (f'share, {s}: {x}' for x in SHARES)
        self.judged(virtual, noise, SHARES['virtual space'], bool(
            old.get('checks') and run and run['resolved']) and self.met(
            name, deviation, *self.first.values(), *(x for (t, _), x in self.second.items() if t == s)))
        # Diagonal rule: GCL-EQ-011 and the table of the plan.
        given, coarse, size = n['complete'].get(s), n['program'].get((s, self.plan.coarse)), None
        same = f'{s}: complete integrals in the space of the program'
        self.judged(same, given and coarse and max(
            abs(given['rule', 'energy']-coarse['active']),
            abs(given['rule', 'second_order']-coarse['second_active'])), SAME_SPACE, bool(
                given and coarse and given['orbitals'] == coarse['orbitals']))
        if given:
            change, second = (given['rule', k]-given['complete', k] for k in ('energy', 'second_order'))
            self.told.append((f'{s}: rule less complete integrals in the active space, CCSD; second order',
                              f'{shown(change)}; {shown(second)}'))
            if old.get('rule') is not None:
                size = old['rule']+(0 if abs(change) <= abs(second) else abs(change))
        self.judged(rule, size, SHARES['diagonal rule'], self.met(same))
        more = None if None in (noise, size, old.get('box'), old.get('outer')) else \
            noise+size+abs(old['box'])+abs(old['outer'])
        if s in self.reference:
            value, doubt = self.reference[s]
            total = None if None in (more, value, doubt) else abs(run['energy']-value)+more+doubt
            self.judged(basis, total, SHARES['basis and box'], self.resolved(virtual) and self.resolved(
                rule) and self.met(f'check 4, {s}: uncertainty of the exact energy'))
            if run and value is not None:
                limit = 1000*Fraction(g5.HARTREE_FOCK[s])
                self.told += [(f'{s}: energy; exact; less this', '; '.join(map(shown, (
                    run['energy'], value, run['energy']-value)))), (
                        f'{s}: total energy less exact total energy',
                        shown(run['hartree_fock']+run['energy']-limit-value))]
        else:
            value, doubt = old.get('reference'), old.get('doubt')
            total = None if None in (more, value, doubt) or not both else more+doubt+abs(
                run['second']['energy']-value)+3*run['second']['sigma']+run['left_second']
            good = total is not None and self.resolved(virtual) and self.resolved(rule)
            self.rows[basis] = total, SHARES['basis and box'], 'estimated' if good else 'unresolved'
        for m in self.plan.triples.get(s, ()):
            found = n['triples'].get((s, m))
            self.told.append((f'{s}: triples of the active space at {self.plan.coarse}, {m} orbitals asked, '
                              f'{found[2] if found else "–"} active', shown(found and found[1])))
        if run:
            self.told.append((f'{s} at {self.plan.point}: orbitals asked, active; first space asked, kept',
                              f'{self.plan.active[s]}, {run["orbitals"]}; {self.plan.space[s][1]}, '
                              f'{run["first_space"]}'))
            self.told.append((f'{s}: total energy with CCSD, hartree; Hartree-Fock less its limit',
                              f'{float(run["hartree_fock"]+run["energy"])/1000:.7f}; '+shown(
                                  run['hartree_fock']-1000*Fraction(g5.HARTREE_FOCK[s]))))
            self.told.append((f'{s}: shares of Hartree-Fock at 0.28 from G3: basis and box; rule; rest',
                              HARTREE_FOCK_SHARES[s]))
            self.told.append((f'{s}: energy, deviation; active space; f; singles outside; triples of the '
                              'active space', '; '.join(shown(run[k]) for k in (
                                  'energy', 'sigma', 'active', 'ratio', 'singles', 'triples'))))
            self.told.append((f'{s}: virtual share, 3 sigma; 6 %; f times what G5 leaves', '; '.join(
                map(shown, (3*run['sigma'], LEFT*abs(run['energy']-run['active']), step)))))

    def claim(self, s):
        """The table "What may be claimed"."""
        if (s, self.plan.point) not in self.n['program']:
            return ['none, there is no energy']
        found = ['energy of the active space with the diagonal rule']
        third = [x for x in self.rows if x.startswith(f'check 3, {s}: ')]
        if third:
            found.append('in agreement with mahoqc-cc in the same functions' if self.met(*third) else
                         'no agreement with mahoqc-cc is claimed')
        virtual, rule, basis = (self.outcome(f'share, {s}: {x}') for x in SHARES)
        shares = [f'share {x}: {y}' for x, y in zip(SHARES, (virtual, rule, basis)) if y not in (
            'met', 'estimated')]
        if virtual == 'met':
            found.append('CCSD of the whole gausslet basis within the share of the virtual space')
        elif virtual == 'unresolved':
            found.append('the energy with the part outside is a number without a share')
        if (virtual, rule) == ('met', 'met'):
            if basis == 'met':
                found.append('the exact nonrelativistic correlation energy with fixed nuclei, up to the '
                             'shares')
            else:
                found.append('the CCSD correlation energy of the gausslet basis up to the first two shares')
                if basis == 'estimated':
                    found.append('an estimate of its distance from the limit')
        return found+shares

    def good(self):
        return all(row[2] in ('met', 'estimated') for row in self.rows.values())

    def show(self):
        print('| Row | mEh | Limit | Outcome |\n| --- | --- | --- | --- |')
        for name, (value, limit, outcome) in self.rows.items():
            print(f'| {name} | {shown(value)} | {shown(limit)} | {outcome} |')
        print('\n| Reported | |\n| --- | --- |')
        for name, value in self.told:
            print(f'| {name} | {value} |')
        print()
        for s in SYSTEMS:
            print(f'Claim for {s}: {"; ".join(self.claim(s))}')


def shown(x):
    return '–' if x is None else f'{float(x):.6f}'


def judge(args, plan):
    pinned = g5.load(args.results/'programs.json')
    if not pinned:
        raise SystemExit('measure-gausslet-cc: no list was started here')
    for name, value in digests_of(Path(pinned['folder'])).items():
        if value != pinned['digests'].get(name):
            raise SystemExit(f'measure-gausslet-cc: {name} is not the one of the list any more')
        print(f'{name}: SHA-256 {value}')
    args.exports = args.exports or Path(pinned['exports'])
    runs, results, given = opened(args, plan, pinned['digests'])
    missing = [x for x in runs if not results.good(x)]
    revisions = {(run.program, results.record(x).get('source_revision')) for x, run in runs.items()
                 if run.program in PROGRAMS and x not in missing}
    for name, revision in sorted(revisions, key=str):
        print(f'{name}: printed revision {revision}')
    print(f'\nRuns without a result of these settings and programs: {" ".join(missing) or "none"}\n')
    judgement = Judgement(collected(results, given, plan), plan)
    judgement.show()
    return judgement.good() and not missing


# Made-up numbers --------------------------------------------------------------------------------

def made_up():
    """Every row is met. Each number is written here from the plan, not taken from the functions above."""
    f = Fraction
    second = {'energy': f(-35), 'sigma': f('0.003'), 'lowering': f('0.001'), 'left_sigma': f('0.001'),
              'space': f(-34), 'hartree_fock': f(-3000), 'theta': f(1)}
    run = {'energy': f(-42), 'active': f(-41), 'singles': f('-0.001'), 'sigma': f('0.01'), 'ratio': f('0.5'),
           'second_active': f(-33), 'left_second': f('0.006'), 'second': second, 'hartree_fock': f(-3000),
           'triples': f('-0.5'), 'orbitals': 99, 'first_space': 158, 'resolved': True}
    n = {'program': {(s, g): dict(run) for s, g in [(s, '0.28') for s in SYSTEMS]+FULL.whole}}
    n['whole'] = {k: {'energy': f('-41.98'), 'change': f('0.0001'), 'residual': f('0.001')}
                  for k in FULL.whole}
    n['method'] = {k: {'energy': f('-41.99'), 'active_space': f('-41.0005'), 'ratio': f('0.5'),
                       'second_order_active': f('-33.0005'), 'orbitals': 99, 'first_space': 158}
                   for k in FULL.whole}
    n['complete'] = {s: {('rule', 'energy'): f(-41), ('complete', 'energy'): f('-40.98'), (
        'rule', 'second_order'): f(-33), ('complete', 'second_order'): f('-32.97'),
        'orbitals': 99} for s in SYSTEMS}
    n['same'] = {s: (f(-41), f('-0.5'), 75) for s in FULL.same}
    n['gaussian'] = {s: (f('-41.01'), f('-0.501'), 74) for s in FULL.same}
    n['triples'] = {(s, m): (f(-41), f('-0.5'), m-1) for s, x in FULL.triples.items() for m in x}
    limit = {s: 1000*f(g5.HARTREE_FOCK[s])-f('42.01') for s in ('He', 'H2')}
    n['distances'] = {k: (limit['He']+x, m, 1e10) for k, m, x in (
        (6, 50, f(1)), (8, 95, f('0.001')), (10, 161, f(0)))}
    n['electrons'] = {(s, k): {'energy': x+f('0.001')*k, 'lowering': f('0.002'), 'ended': 'quiet',
                               'condition': 1e6} for s, x in limit.items() for k in (1, 2)}
    n['g5'] = {s: {'point': dict(second), 'rule': f('0.05'), 'box': f('-0.001'), 'outer': f('-0.01'),
                   'checks': True, 'reference': f('-35.05'), 'doubt': f('0.0004')} for s in SYSTEMS}
    return n


def rules():
    f, tiny, count = Fraction, Fraction(1, 10**12), 0
    virtual, rule, basis = SHARES
    exact = 'the exact nonrelativistic'

    def share(outcome, names, systems=SYSTEMS):
        return {f'share, {s}: {x}': outcome for s in systems for x in names}

    def expect(what, change, wanted, claims=()):
        """`wanted`: the rows that are not as in the base, with their outcomes; no other row changes."""
        nonlocal count
        count += 1
        n = copy.deepcopy(made_up())
        change(n)
        found = Judgement(n)
        rows = {k: v[2] for k, v in found.rows.items() if v[2] != ('estimated' if k in (
            'share, Be: basis and box', 'share, LiH: basis and box') else 'met')}
        if rows != wanted or found.good() != (not wanted):
            raise SystemExit(f'measure-gausslet-cc: rules: {what}: {rows}')
        for s, text, there in claims:
            if any(text in x for x in found.claim(s)) != there:
                raise SystemExit(f'measure-gausslet-cc: rules: {what}: {found.claim(s)}')

    def put(*path, value):
        def change(n):
            for key in path[:-1]:
                n = n[key]
            if value is None:
                del n[path[-1]]
            else:
                n[path[-1]] = value if isinstance(value, (tuple, bool, int)) else f(value)
        return change

    def both(*changes):
        return lambda n: [change(n) for change in changes]
    expect('all met', lambda n: None, {}, [('He', exact, True), ('H2', exact, True), ('Be', exact, False), (
        'Be', 'an estimate of its distance', True), ('LiH', 'in agreement with mahoqc-cc', True)])
    base = Judgement(made_up())
    # 0.03 + 0.06 + 0.003; 0.05; 0.01 + 0.093 + 0.05 + 0.011 + 0.003 or 0.05 + 0.009 + 0.006 + ... + 0.0004;
    # the doubt of He: lowering 0.002, starts 0.001, Hartree-Fock.
    sizes = {'He': f('0.167')+f('1.6e-8'), 'H2': f('0.168')+f('3e-9'), 'Be': f('0.2194')}
    for s, size in sizes.items():
        for name, value in (virtual, f('0.093')), (rule, f('0.05')), (basis, size):
            # H2 has no functions of three distances: its reference is the first start, higher by 0.001.
            found = base.rows[f'share, {s}: {name}'][0]
            if abs(found-value) > (f('0.0021') if s == 'H2' and name == basis else tiny):
                raise SystemExit(f'measure-gausslet-cc: rules: {name} of {s}: {shown(found)}')
    everything = share('unresolved', (virtual, basis))
    for more in f(0), tiny:
        bad = more > 0

        def only(rows, bad=bad):
            return rows if bad else {}
        # 6 % of what is added: with x = method less active, |x + 0.9795| = 0.06 |x|.
        for sign in 1, -1:
            x = f('-0.9795')/(1+sign*LEFT*-1)
            expect('check 1a', both(put(
                'method', ('LiH', '0.5'), 'energy', value=f('-41.0005')+x-sign*more), put(
                'program', ('LiH', '0.5'), 'energy', value=f('-41.0005')+x)), only(
                    {'check 1a, LiH at 0.5: method less whole basis': 'failed'} | everything), [
                        ('He', 'a number without a share', bad), ('He', exact, not bad)])
        for key, limit in ('change', '-0.0005'), ('residual', '0.002'):
            expect('converged', put('whole', ('He', '0.35'), key, value=f(limit)+(
                more if key == 'residual' else -more)), only(
                    {'check 1a, He at 0.35: method less whole basis': 'unresolved'} | everything))
        for sign in 1, -1:  # 4 sigma + f Lambda_1 = 0.043
            expect('check 1b', put('program', ('Be', '0.5'), 'energy', value=f('-41.99')+sign*(
                f('0.043')+more)), only({'check 1b, Be at 0.5: program less method': 'failed'} | share(
                    'unresolved', (virtual, basis), ('Be',))))
        expect('check 1b, He', put('program', ('He', '0.35'), 'energy', value=f('-41.947')+more), only(
            {'check 1b, He at 0.35: program less method': 'failed'} | share(
                'unresolved', (virtual, basis), ('He',))))
        for key in 'active_space', 'second_order_active':
            old = made_up()['method']['H2', '0.5'][key]
            expect('same space', put('method', ('H2', '0.5'), key, value=old-f('0.0005')-more), only({
                'check 1b, H2 at 0.5: same active space': 'failed',
                'check 1b, H2 at 0.5: program less method': 'unresolved'} | share(
                    'unresolved', (virtual, basis), ('H2',))))
        expect('check 2', put('program', ('H2', '0.28'), 'sigma', value=f('0.03')+more), only(
            {'check 2, H2: standard deviation': 'failed'} | share('unresolved', (virtual, basis), ('H2',))))
        # 0.093 - 0.03 + 3 sigma = 0.2 would need more than check 2 allows; the active space decides.
        expect('virtual share', put(
            'program', ('Be', '0.28'), 'active', value=f(-42)+f('0.167')/LEFT+more/LEFT),
               only(share('failed', (virtual,), ('Be',))),
               [('Be', 'CCSD of the whole gausslet basis', not bad), ('Be', 'estimate of its', not bad)])
        expect('check 3', put('same', 'Be', value=(f('-40.99')+more, f('-0.496')+more, 75)), only({
            f'check 3, Be: same functions as mahoqc-cc, {x}': 'failed' for x in ('CCSD', 'triples')}),
            [('Be', 'no agreement with mahoqc-cc', bad), ('Be', 'an estimate of its distance', True)])
        # Diagonal rule: the error in CCSD counts only if it is larger than that of the second order.
        expect('larger in CCSD', both(put(
            'complete', 'He', ('complete', 'energy'), value=f('-40.97')+more), put(
            'g5', 'He', 'rule', value='0.375')), only(share('failed', (rule, basis), ('He',))) or share(
                'failed', (basis,), ('He',)), [('He', exact, False), ('He', 'up to the first two', not bad)])
        expect('diagonal share', put('g5', 'LiH', 'rule', value=f('0.4')+more), only(share(
            'failed', (rule,), ('LiH',))), [('LiH', 'estimate of its', not bad)])
        for key, old in ('energy', -41), ('second_order', -33):
            expect('space of the rule', put('complete', 'H2', ('rule', key), value=old+f('0.001')+more), only(
                {'H2: complete integrals in the space of the program': 'failed'} | share(
                    'unresolved', (rule, basis), ('H2',))))
        expect('basis', put('g5', 'He', 'outer', value=-f('0.243')+f('1.6e-8')-more), only(share(
            'failed', (basis,), ('He',))), [('He', exact, not bad), ('He', 'up to the first two', bad)])
        # Check 4: the gate for He, then the doubt of each.
        expect('gate', lambda n, more=more: [n['electrons']['He', k].update(energy=n['distances'][10][0]+f(
            '0.005')+more) for k in (1, 2)], only({
                'check 4, He: functions of three distances against correlated Gaussians': 'failed'} | {
                    f'check 4, {s}: uncertainty of the exact energy': 'unresolved' for s in (
                        'He', 'H2')} | share('unresolved', (basis,), ('He', 'H2'))), [
                            ('H2', 'up to the first two', bad)])
        expect('doubt', put('electrons', ('H2', 2), 'lowering', value=f('0.009')-f('3e-9')+more), only(
            {'check 4, H2: uncertainty of the exact energy': 'failed'} | share(
                'unresolved', (basis,), ('H2',))))
        expect('doubt of the distances', put('distances', 8, value=(made_up()['distances'][10][0]+f('0.009')-f(
            '1.6e-8')+more, 95, 1e10)), only({'check 4, He: uncertainty of the exact energy': 'failed'} | share(
                'unresolved', (basis,), ('He',))))
        for key, old in ('energy', '-35'), ('sigma', '0.003'), ('lowering', '0.001'):
            expect('G5 again', put('g5', 'Be', 'point', key, value=f(old)+f('1e-6')+more), only(
                {'Be: second-order energy of G5 again': 'failed'} | share(
                    'unresolved', (virtual, basis), ('Be',))))
    # The estimated row has no limit, and is never met.
    expect('estimate', put('g5', 'Be', 'reference', value=-36), {}, [('Be', 'estimate of its', True)])
    # The smaller error in CCSD does not count, whatever its sign.
    expect('smaller in CCSD', put('complete', 'He', ('complete', 'energy'), value='-41.03'), {})
    # Other spaces with equal energies, and a part outside that is lost in the noise.
    for key in 'orbitals', 'first_space':
        expect('other space', put('method', ('H2', '0.5'), key, value=1), {
            f'check 1b, H2 at 0.5: {x}': 'unresolved' for x in (
                'same active space', 'program less method')} | share('unresolved', (virtual, basis), ('H2',)))
    expect('other space of the rule', put('complete', 'LiH', 'orbitals', value=1), {
        'LiH: complete integrals in the space of the program': 'unresolved'} | share(
            'unresolved', (rule, basis), ('LiH',)))
    expect('lost in the noise', put('program', ('Be', '0.28'), 'resolved', value=False), share(
        'unresolved', (virtual, basis), ('Be',)), [('Be', 'a number without a share', True)])
    expect('lost in the noise at 0.5', put('program', ('Be', '0.5'), 'resolved', value=False), {
        'check 1b, Be at 0.5: program less method': 'unresolved'} | share(
            'unresolved', (virtual, basis), ('Be',)))
    told = dict(base.told)
    if told.get('Be: triples of the active space at 0.5, 100 orbitals asked, 99 active') != '-0.500000':
        raise SystemExit('measure-gausslet-cc: rules: active orbitals of the triples')
    # A missing number leaves its rows unresolved and no other.
    gone = {
        ('whole', ('Be', '0.5')): {'check 1a, Be at 0.5: method less whole basis': 'unresolved'} | everything,
        ('method', ('H2', '0.5')): {f'check 1b, H2 at 0.5: {x}': 'unresolved' for x in (
            'same active space', 'program less method')} | {
                'check 1a, H2 at 0.5: method less whole basis': 'unresolved'} | everything,
        ('same', 'He'): {'check 3, He: same functions as mahoqc-cc, CCSD': 'unresolved'},
        ('complete', 'LiH'): {'LiH: complete integrals in the space of the program': 'unresolved'} | share(
            'unresolved', (rule, basis), ('LiH',)),
        **{('distances', k): {f'check 4, {x}': 'unresolved' for x in (
            'He: functions of three distances against correlated Gaussians',
            'He: uncertainty of the exact energy', 'H2: uncertainty of the exact energy')} | share(
                'unresolved', (basis,), ('He', 'H2')) for k in FULL.orders},
        ('electrons', ('H2', 2)): {'check 4, H2: uncertainty of the exact energy': 'unresolved'} | share(
            'unresolved', (basis,), ('H2',)),
        ('program', ('LiH', '0.28')): {
            'LiH: second-order energy of G5 again': 'unresolved',
            'check 2, LiH: standard deviation': 'unresolved'} | share(
                'unresolved', (virtual, basis), ('LiH',))}
    for path, rows in gone.items():
        expect(f'no {path}', put(*path, value=None), rows, [('LiH', 'there is no energy', True)] if path[
            0] == 'program' else [])
    for key, rows in (('rule', (rule, basis)), ('box', (basis,)), ('reference', (basis,))):
        expect(f'no {key} of G5', put('g5', 'Be', key, value=None), share('unresolved', rows, ('Be',)))
    expect('checks of G5', put('g5', 'He', 'checks', value=False), share(
        'unresolved', (virtual, basis), ('He',)), [('He', 'a number without a share', True)])
    count += resumed()
    print(f'{count} judgements on made-up numbers as expected')
    return True


def resumed():
    """A result is good only with its input, its program and the files that it reads."""
    with tempfile.TemporaryDirectory() as directory:
        folder, programs, texts = Path(directory), {'one': '1', 'two': '2'}, {'a': 'x', 'b': 'y'}

        def results():
            return Results(folder, {'a': g5.Run('one', [], text=texts['a']), 'b': g5.Run(
                'two', [], ['a'], texts['b'])}, programs)
        for name in 'a', 'b':
            (folder/name).mkdir()
            (folder/name/'output.json').write_text(name)
            (folder/name/'record.json').write_text(json.dumps(results().key(name) | {
                'status': 0, 'files': g5.files_of(folder/name)}))
        good = [results().good('b')]
        for place, key in (texts, 'a'), (programs, 'two'):
            old, place[key] = place[key], 'new'
            good.append(results().good('b'))
            place[key] = old
        (folder/'a/output.json').write_text('other')
        good.append(results().good('b'))
        if good != [True, False, False, False]:
            raise SystemExit(f'measure-gausslet-cc: rules: old results {good}')
    return 1


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('mode', choices=('list', 'run', 'judge', 'rules'))
    parser.add_argument('--results', type=Path, help='folder of the results, outside of the tree')
    parser.add_argument('--exports', type=Path, help='folder of the long runs of G5, only read')
    parser.add_argument('--programs', type=Path, help='folder of the MahoQC programs')
    parser.add_argument('--launcher', type=shlex.split, default=[], help='command before these programs')
    parser.add_argument('--threads', type=int, default=16)
    parser.add_argument('--memory', type=int, default=48, help='GB for all runs at once')
    parser.add_argument('--small', action='store_true')
    parser.add_argument('--only', nargs='+', help='names of runs; what they read has to be there')
    args = parser.parse_args()
    plan = SMALL if args.small else FULL
    if args.mode == 'rules':
        return rules()
    if args.mode == 'list':
        for name, run in all_runs(plan).items():
            if not name.startswith('export-'):
                print(f'{name}: {run.threads} threads, {run.memory} GB, {run.seconds} s')
        return True
    if args.results is None or args.mode == 'run' and not (args.programs and args.exports):
        parser.error('--results is required, and for run --programs and --exports')
    args.results = args.results.resolve()
    args.exports = args.exports and args.exports.resolve()
    if args.mode == 'judge':
        return judge(args, plan)
    args.programs = args.programs.resolve()
    return compute(args, plan)


if __name__ == '__main__':
    raise SystemExit(0 if main() else 1)
