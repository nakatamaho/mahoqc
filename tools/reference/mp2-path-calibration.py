#!/usr/bin/env python3
"""The open calibrations of part E, docs/verification/mp2-gradients.md, over every point of one optimization and of one
stencil at its end: noise of the gradient, error of the energy, ratios of the gates, mixing and overlap.

    python3 tools/reference/mp2-path-calibration.py BUILD WORK [CASE ...] [--jobs N] [--time]

BUILD has all types, the test programs, whose log gives every evaluation, and measure_mp2_gradient. That program makes at
each point the runs of part C, mode `noise`: the residuals of the SCF and of the response apart and together, accepted
runs with thresholds from the default downwards and determinants and multipliers below the gates, in binary64 against the
gradient with 512 bits. gradient-calibration.py reads them and forms the ratios. Finished calculations stay in WORK.
--time measures the stencils alone, one after the other. Recorded are numbers without a limit; exit status 1 for a point
in another state, a run that failed, a log or an output that is not complete.
"""
import argparse
from collections import Counter
from fractions import Fraction
from importlib import import_module
import json
import os
from pathlib import Path
import subprocess
import sys
import time

from mp2_path_points import BITS, NH2, OH, PI, WATER, Runs, case, checksum, document, finished, one_gradient, path, text

part_c = import_module('gradient-calibration')
F = Fraction
E64 = F(2) ** (1 - BITS['binary64'])
C_S, C_R = 2, 5  # those of the programs
# Occupied orbitals of alpha and beta that are odd, as measure_mp2_gradient counts them: the state of the path.
ODD = {'water': (1, 1), 'nh2': (1, 1), 'oh': (2, 1)}

CASES = {}
for _name, _molecule in (('water', ('OHH', WATER, '6-31g', 'rhf', 1)), ('nh2-uhf', ('NHH', NH2, '6-31g', 'uhf', 2)),
                         ('nh2-rohf', ('NHH', NH2, '6-31g', 'rohf', 2))):
    # One mode of water and two of NH2 lie below the cutoff along the whole path.
    CASES |= {f'{_name}-0': case(*_molecule, 0), f'{_name}-1': case(*_molecule, 1),
              f'{_name}-dropped': case(*_molecule, 1, cutoff='0.1')}
CASES['oh-1'] = case('OH', OH, '6-31g', 'uhf', 2, 1, **PI)  # apart: its response has a null vector


def largest(a, b):
    return max(abs(F(x) - F(y)) for x, y in zip(a, b, strict=True))


def number(node):
    return float(node['value'])


class Paths:
    """The runs of all cases, side by side."""

    def __init__(self, build, work, jobs):
        self.build, self.runs = build, Runs(build / 'bin', work, jobs)
        self.data = build / 'share/mahoqc'
        self.library = checksum(*sorted(x for x in self.data.rglob('*') if x.is_file()))
        self.sums = {}

    def kept(self, program, doc, calculate):
        """A calculation under the checksum of its program, the data of basis sets and masses and its input."""
        if program not in self.sums:
            self.sums[program] = checksum(program)
        key = f'{program.name} {self.sums[program]} {self.library} {json.dumps(doc, sort_keys=True)}'
        return self.runs.pool.submit(lambda: self.runs.kept(key, doc, calculate))

    def logged(self, program, doc):
        """A run of the test version of a program with its log, which has a line for every evaluation."""
        binary = next(self.build.glob(f'apps/**/test_{program}_faults'))

        def calculate(part):
            environment = os.environ | {'MAHOQC_TEST_LOG': str(part / 'log'), 'MAHOQC_BASIS_DATA_DIR': str(self.data / 'basis/bse'),
                                        'MAHOQC_ISOTOPE_DATA_DIR': str(self.data / 'isotopes')}
            finished(program, subprocess.run([binary, 'input.json'], cwd=part, text=True, capture_output=True, env=environment,
                                             check=False), part)
        return self.kept(binary, doc, calculate)

    def noise(self, c, line, wide):
        """The runs of part C at one point."""
        x = line['position']
        point = [f'method {c["method"]}', f'open {c["multiplicity"] - 1}', f'basis {c["basis"]}',
                 *([f'cutoff {c["cutoff"]}'] if 'cutoff' in c else []),
                 # The state of OH from that of the default start; from a state that is right it leads to an equal one.
                 f'exchange {int("held" in c)}', 'odd {} {}'.format(*c['odd']),
                 *(f'atom {e} {" ".join(x[3 * i:3 * i + 3])}' for i, e in enumerate(c['elements'])),
                 f'energy {wide["energy"]["total"]["value"]}', f'gradient {" ".join(wide["gradient"]["values"])}']
        binary = self.build / 'apps/measure_mp2_gradient'

        def calculate(part):
            (part / 'point').write_text('\n'.join(point) + '\n', encoding='utf-8')
            done = subprocess.run([binary, self.data / 'basis/bse', 'noise', f'path:{part / "point"}', str(c['core'])], text=True,
                                  capture_output=True, check=False)
            if done.returncode or not done.stdout.endswith('\nend\n'):
                raise RuntimeError(f'measure_mp2_gradient: {done.stderr.strip()[-200:] or "incomplete output"}')
            (part / 'runs').write_text(done.stdout, encoding='utf-8')
        return self.kept(binary, point + [c['core']], calculate)


def lines_of(folder, evaluations, atoms):
    """The log of a run, which must have every evaluation once and complete."""
    lines = [json.loads(x) for x in (folder / 'log').read_text(encoding='utf-8').splitlines()]
    if [x['number'] for x in lines] != list(range(1, evaluations + 1)):
        raise RuntimeError(f'a log of {len(lines)} evaluations in place of {evaluations}')
    if any(len(x[k]) != 3 * atoms for x in lines for k in ('position', 'gradient')):
        raise RuntimeError('a log without every component')
    return lines


def path_of(folders, atoms):
    """The outputs of an optimization and of the stencil at its end, and the lines of both."""
    out, stencil = (json.loads((x / 'out.json').read_text(encoding='utf-8')) for x in folders)
    count = stencil['results']['displacements']['count']
    if count != 6 * atoms:
        raise RuntimeError(f'{count} displaced points in place of {6 * atoms}')
    steps, points = lines_of(folders[0], len(out['results']['iterations']), atoms), lines_of(folders[1], count + 1, atoms)
    final = [F(x) for a in out['results']['final_geometry']['atoms'] for x in map(str, a['position'])]
    center, step = [F(x) for x in points[0]['position']], F(str(stencil['thresholds']['finite_difference_step']))
    if largest(final, center) > F(1, 10 ** 12):
        raise RuntimeError('a stencil that is not at the end of the optimization')
    for i, x in enumerate(points[1:]):
        wanted = [y + (step * (-1) ** i if k == i // 2 else 0) for k, y in enumerate(center)]
        if largest(x['position'], wanted) > F(1, 10 ** 12):
            raise RuntimeError(f'evaluation {x["number"]} of the stencil is at another point')
    return out, stencil, steps, points


def still_falling(runs):
    """Whether the error of a component fell by more than a half with the last quartering of the thresholds."""
    return len(runs) < 2 or runs[-1].error < runs[-2].error / 2


def ratios(name, noise, found):
    """The largest ratios of part C over the points, into `found`; what has no ratio is told apart."""
    zero, refused, falling, away = [], Counter(), [], Counter()
    for where, folder in noise.items():
        x = part_c.Case(name, 0, folder / 'runs')
        if sorted(x.floor) != ['accepted', 'below'] or len(x.of('below', 'scf')) != 32 * 6 + 6:
            raise RuntimeError(f'{where}: runs are missing')
        for row in x.refused:
            words = ' '.join(row[4:])
            kind = 'SCF' if words.startswith('SCF did not converge') else 'response' if 'response' in words.lower() else words
            refused[f'{row[2]}, {kind}'] += 1
        for source in ('scf', 'response', 'both'):
            accepted = x.of('accepted', source)
            falling += [f'{where} {source}'] if still_falling(accepted) else []
            for series in part_c.SERIES:
                def scale(y, source=source):
                    return {'scf': y.r, 'response': y.s_z, 'both': C_S * y.r + C_R * y.s_z}[source]
                most, count, _, none, run = x.ratio(series, source, scale)
                zero += [(where, source, y.kind, y.error) for y in none]
                away[series, source, 'ratios'] += count
                away[series, source, 'runs over 2r + 5s'] += sum(
                    y.error > max(C_S * y.r + C_R * y.s_z, 10 * x.floor[series]) for y in x.of(series, source))
                if most is not None and most > found.get((series, source), (0,))[0]:
                    found[series, source] = most, name, where, run, x.floor[series]
    return zero, refused, falling, away


def show(found, indent='  '):
    for (series, source), (most, name, where, y, floor) in sorted(found.items()):
        asked = f'thresholds 4^-({y.kind})' if series == 'accepted' else f'direction {y.kind}, asked {y.asked[0]:.2g} {y.asked[1]:.2g}'
        print(f'{indent}{series}, {source}: {most:.4g} at {name}, {where}, {asked}: r {y.r:.4g} s_z {y.s_z:.4g} error {y.error:.4g} '
              f'floor {floor:.2g}', flush=True)


def report(name, c, both, wide, noise, plain, everything):
    out, stencil, steps, points = both
    lines = {f'optimization {x["number"]}': x for x in steps} | {f'stencil {x["number"]}': x for x in points}
    r, d = out['results'], stencil['results']['displacements']
    noise_scale = F(str(out['thresholds']['gradient_noise']))
    path_error, raw, corrected = F(0), F(0), F(0)
    for where, x in lines.items():
        exact = wide[where].result().results
        path_error = max(path_error, largest(exact['gradient']['values'], x['gradient']))
        resolution = 16 * E64 * max(1, F(x['other_magnitudes']) + F(x['correction_magnitude']))
        total = F(exact['mp2']['total']['value'])
        raw = max(raw, abs(F(x['total']) - total) / resolution)
        corrected = max(corrected, abs(F(x['corrected']) - total) / resolution)
    mixing = [abs(float(m)) for x in lines.values() for m in x['mixing'] if m is not None]
    overlaps = [number(x['branch_overlap']) for x in r['iterations'] if x.get('branch_overlap')] + [number(d['min_branch_overlap'])]
    print(f'{name}: {len(steps)} evaluations, reference and {d["count"]} displaced points, dropped modes '
          f'{wide["stencil 1"].result().results["orthogonalization"]["dropped_count"]}, largest mu {max(mixing, default=0):.2g}, '
          f'smallest c {min(overlaps):.6f}, negative curvature at {sum(x["negative"] for x in lines.values())}, nearly singular '
          f'at {sum(x["singular"] for x in lines.values())}')
    print(f'  error of the path/eps_g {float(path_error / noise_scale):.3g}; error/eps_E of E_raw {float(raw):.3g}, of E_rc '
          f'{float(corrected):.3g}')
    plain = plain.result().results['displacements']
    print(f'  slope ratio {number(d["max_slope_ratio"]):.3g}, curvature ratio {number(d["max_curvature_ratio"]):.3g}; of the '
          f'determinant there {number(plain["max_slope_ratio"]):.3g}, {number(plain["max_curvature_ratio"]):.3g}; wavenumbers',
          [round(float(x), 2) for x in stencil['results']['wavenumbers']['values']])
    found = {}
    zero, refused, falling, away = ratios(name, {k: x.result() for k, x in noise.items()}, found)
    show(found)
    print('  refused:', ', '.join(f'{k} {n}' for k, n in sorted(refused.items())) or 'none')
    print(f'  denominators of zero: {len(zero)}', *(f'{w} {s} {k} error {e:.2g}' for w, s, k, e in zero[:4]))
    print(f'  error still falling at the last threshold: {len(falling)} of {3 * len(noise)} series', *falling[:6])
    print('  counts:', ', '.join(f'{" ".join(k)} {n}' for k, n in away.items() if n), flush=True)
    for k, x in found.items() if 'held' not in c else ():
        everything[k] = max(everything.get(k, (0,)), x, key=lambda y: y[0])


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    parser.add_argument('build', type=Path)
    parser.add_argument('work', type=Path)
    parser.add_argument('cases', nargs='*')
    parser.add_argument('--jobs', type=int, default=4)
    parser.add_argument('--time', action='store_true')
    options = parser.parse_args()
    if not set(options.cases) <= set(CASES):
        parser.error(f'cases: {", ".join(CASES)}')
    paths, names, status = Paths(options.build.resolve(), options.work, options.jobs), options.cases or list(CASES), 0
    runs = paths.runs
    cases = {n: CASES[n] | {'odd': ODD[n.split('-')[0]]} for n in names}
    first = {n: paths.logged('optimize', path(c)) for n, c in cases.items()}
    second, started = {}, {}

    def guarded(name, action):
        nonlocal status
        try:
            return action()
        except (RuntimeError, KeyError) as error:
            print('REFUSED', name, repr(error), flush=True)
            status = 1
            return None

    def stencil(name):
        """The reference of the stencil in the state of the optimization."""
        c, out = cases[name], json.loads((first[name].result() / 'out.json').read_text(encoding='utf-8'), parse_float=str)
        doc = path(c, places=[[F(x) for x in a['position']] for a in out['results']['final_geometry']['atoms']])
        second[name] = doc | {'symmetry': c.get('held', {'enabled': False})}
        return paths.logged('frequencies', second[name])
    ends = {n: guarded(n, lambda n=n: stencil(n)) for n in names}
    if options.time:
        for name in second:
            start = time.monotonic()
            subprocess.run([paths.build / 'bin/mahoqc-frequencies', '-'], input=json.dumps(second[name]), text=True, check=True,
                           cwd=options.work, stdout=subprocess.DEVNULL)
            print(f'{name}: {time.monotonic() - start:.2f} s', flush=True)
        return status

    def references(name):
        c, both = cases[name], path_of((first[name].result(), ends[name].result()), len(cases[name]['elements']))
        lines = {f'{what} {x["number"]}': x for what, some in (('optimization', both[2]), ('stencil', both[3])) for x in some}
        wide = {k: runs.submit('mp2-gradient', one_gradient(document(
            c, [[F(v) for v in x['position'][i:i + 3]] for i in range(0, len(x['position']), 3)], 'mpfr', 512, True))) for k, x in lines.items()}
        plain = second[name] | {'method': {'name': c['method']}}
        del plain['mp2']
        return c, both, lines, wide, runs.submit('frequencies', plain)
    ends = {n: x for n, x in ends.items() if x}
    prepared = {n: x for n in ends if (x := guarded(n, lambda n=n: references(n)))}

    def measured(c, both, lines, wide, plain):
        noise, seen = {}, set()
        for where, x in lines.items():
            exact = wide[where].result().results
            if abs(F(exact['energy']['total']['value']) - F(x['scf_total'])) > F(1, 10 ** 9):
                raise RuntimeError(f'{where}: the reference with 512 bits is in another state')
            if tuple(x['position']) not in seen:  # the last step is the reference of the stencil
                seen.add(tuple(x['position']))
                noise[where] = paths.noise(c, x, exact)
        return c, both, wide, noise, plain
    prepared = {n: y for n, x in prepared.items() if (y := guarded(n, lambda x=x: measured(*x)))}
    everything = {}
    for name, x in prepared.items():
        guarded(name, lambda name=name, x=x: report(name, *x, everything))
    print('largest over the ordinary molecules, OH apart:')
    show(everything)
    return status


if __name__ == '__main__':
    sys.exit(main())
