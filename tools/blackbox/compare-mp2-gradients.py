#!/usr/bin/env python3
# Offline M10 check: <pyscf-venv>/bin/python -I tools/blackbox/compare-mp2-gradients.py BIN MEASURE WORK [--jobs N].
#
# Gradients of mahoqc-mp2-gradient against PySCF's documented interface. Systems and limits, fixed before any force
# existed: docs/verification/mp2-gradients.md#rohf-forces-external; with the judgement of the numbers in
# gradient_judgement.py. ROHF: difference quotients of total energies.
# Of a calculation of the external program only the total energies, the convergence flag of the SCF and printed warnings
# are read, for RHF and UHF also the gradient that it returns; no orbital, density or frozen orbital. The basis functions
# are matched before, by integrals of the external program (compare-integrals.py). An error shows its type only.
#
# MEASURE is the program measure_mp2_gradient of a build with mpfr. For every displaced point it gives residual and
# energies of MahoQC and a bound of the angle between its spaces and those of the center. Finished calculations stay in
# WORK under the checksum of all that they depend on, so that an interrupted run can be given again; WORK/results.json
# gets every number. Exit 1 for a missed limit, another state, a point without convergence or a number that is missing,
# 2 for a tool error or a run without all systems. No CTest dependency and no source of reference values.
import sys
sys.tracebacklimit = 0

import argparse
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from decimal import Decimal
import hashlib
from importlib import import_module, metadata
import json
import multiprocessing
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory, TemporaryFile

TOOLS = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(TOOLS), str(TOOLS / 'blackbox')]
from boundary import NotConverged, finish, reason
from gradient_judgement import AGAIN, CASES, POINTS, POSITIONS, STATE, UNIT, Judge, compare_all, require
rohf = import_module('compare-rohf-mp2')  # one thread for everything that follows

import numpy as np
from pyscf import mp

m5 = import_module('compare-gradients')
m2, m6, maximum = rohf.m2, rohf.m6, rohf.maximum

ROHF = ((1e-14, 1e-10, 1e-12), 120)  # conv_tol, conv_tol_grad, conv_tol_cpscf (without effect here); cycles
CLOSED = tuple((s, 200) for s in m5.SETTINGS)  # RHF and UHF
# Differences of energies of RHF and UHF, for which the plan has no settings: the tighter ones of M5. With the looser
# ones two numbers of NH2 miss the limit; with 200 cycles most of its points are not called converged.
CLOSED_DIFFERENCES = (m5.SETTINGS[-1], 2000)
# A calculation that did not converge is made again with the same settings, twice at most, from the density of MahoQC at
# the same reference geometry with the thresholds AGAIN of the orbital gradient. The tolerance 1e-14 hartree is between
# a third and one and a half units in the last place of these energies, so that rounding can keep a finished iteration
# from being called converged.


def sites(case, atom=None, direction=None, step=0):
    """Element and position in bohr, one coordinate moved."""
    out = []
    for a, line in enumerate(case.atoms):
        element, *position = line.split()
        out.append((element, np.array([float(Decimal(x) + (step * UNIT if (a, d) == (atom, direction) else 0))
                                       for d, x in enumerate(position)])))
    return out


def evaluate(job):
    """One calculation of the other program, in a process of its own. Total energies: the determinant and one for each
    core; with `gradient` the gradient for each core; the warnings that it prints. A failure gives the type of the error or
    a text of this repository."""
    with TemporaryFile('w+') as printed:
        for stream in (sys.stdout, sys.stderr):  # of this process, which has no other use for them
            stream.flush()
            os.dup2(printed.fileno(), stream.fileno())
        try:
            result = calculate(job)
        except Exception as error:
            return {'failed': reason(error)}
        sys.stdout.flush()
        sys.stderr.flush()
        printed.seek(0)
        return result | {'warnings': sorted({x.strip() for x in printed if x.startswith('WARN')})}


def calculate(job):
    mol = m2.pyscf_molecule(job['atoms'], job['basis'], False, 0, job['multiplicity'])
    require(not mol.cart and not mol.symmetry
            and np.array_equal(mol.atom_coords(unit='Bohr'), [x for _, x in job['atoms']]), 'sites')
    tolerances, cycles = job['settings']
    for attempt, seed in enumerate(job['seeds']):
        try:
            mf = m5.solve(mol, job['method'], tolerances, seed, cycles)
            break
        except NotConverged:
            pass
    else:
        return {'failed': 'not converged'}
    energies, gradients = [float(mf.e_tot)], []
    for core in job['cores']:
        calculation = mp.MP2(mf, frozen=core or None)
        calculation.kernel()
        energies.append(float(calculation.e_tot))
        if job['gradient']:
            gradients.append(np.asarray(calculation.nuc_grad_method().kernel(), dtype=float).ravel().tolist())
    return {'energies': energies, 'gradients': gradients, 'again': attempt}


class Store:
    """Finished calculations in a directory, each under the checksum of all that it depends on."""

    def __init__(self, work, jobs):
        self.work = work
        context = multiprocessing.get_context('spawn')
        self.processes, self.threads = ProcessPoolExecutor(jobs, mp_context=context), ThreadPoolExecutor(jobs)

    def _kept(self, key, calculate):
        path = self.work / (hashlib.sha256(json.dumps(key, sort_keys=True).encode()).hexdigest() + '.json')
        if path.exists():
            return json.loads(path.read_text(encoding='utf-8'))
        result = calculate()
        if 'failed' not in result:  # what failed is calculated again
            path.with_suffix('.part').write_text(json.dumps(result), encoding='utf-8')
            path.with_suffix('.part').rename(path)
        return result

    def external(self, job):
        key = {k: v for k, v in job.items() if k not in ('atoms', 'seeds')} | {
            'atoms': [(e, x.tolist()) for e, x in job['atoms']], 'basis': repr(job['basis']),
            'seeds': [hashlib.sha256(x.tobytes()).hexdigest() for x in job['seeds']],
            'versions': [metadata.version('pyscf'), np.__version__]}
        return self.threads.submit(self._kept, key, lambda: self.processes.submit(evaluate, job).result())

    def measure(self, program, data, mode, name, core):
        def calculate():
            done = subprocess.run([program, data, mode, name, str(core)], capture_output=True, text=True, check=False)
            if done.returncode or not done.stdout.endswith('\nend\n'):
                return {'failed': done.stderr.strip()[-200:] or 'incomplete output'}
            return {'lines': done.stdout.splitlines()}
        files = [program, *sorted(Path(data).iterdir())]
        key = [mode, name, core, [hashlib.sha256(f.read_bytes()).hexdigest() for f in files]]
        return self.threads.submit(self._kept, key, calculate)


def native(bins, work, name, case, calibration, judge):
    """The runs of MahoQC at the geometry of the table, and what the other program is given."""
    atoms = sites(case)
    system = {'geometry': {'unit': 'bohr', 'atoms': [{'element': e, 'position': x.tolist()} for e, x in atoms]},
              'charge': 0, 'multiplicity': case.multiplicity}
    basis = {'name': case.basis, 'functions': 'spherical'}
    base = {'schema': {'name': 'mahoqc-input', 'version': 2}, 'numerics': {'scalar_type': 'binary64'},
            'output': {'inline_limit': 0}}
    energies, gradients, seeds = [], [], []

    def calculated(folder, core, thresholds):
        out = m6.native(bins, Path(folder), 'mahoqc-mp2-gradient', base | {
            'system': system, 'basis': basis, 'method': {'name': case.method}, 'symmetry': case.symmetry,
            'mp2': {'frozen_core': core}, 'numerics': base['numerics'] | {'thresholds': thresholds}})
        return out, out['results']

    def seed(folder, r, mapping):
        density = [mapping.T @ m2.read_side_car(r['densities'][s], Path(folder)) @ mapping
                   for s in (('total',) if case.method == 'rhf' else ('alpha', 'beta'))]
        return density[0] if case.method == 'rhf' else np.stack(density)

    for core in case.cores:
        with TemporaryDirectory(dir=work) as folder:
            out, r = calculated(folder, core, {})
            limits = out['thresholds']
            if not energies:
                print(name, out['provenance']['program'], out['provenance']['source_revision'], r['electron_counts'],
                      r['symmetry'].get('occupations'))
                data, _, mapping = rohf.matched_basis(bins, Path(folder), base, system, basis, r, calibration)
                seeds.append(seed(folder, r, mapping))
                energies.append(r['energy']['total']['value'])
            used = np.array([a['position'] for a in r['geometry']['atoms']])
            gradient = r['gradient']
            require(r['geometry']['unit'] == 'bohr' and gradient['unit'] == 'hartree_per_bohr'
                    and gradient['shape'] == [3, len(atoms)]
                    and all(r[k]['total']['unit'] == 'hartree' for k in ('energy', 'mp2')), 'units')
            judge.add(name, 'positions, bohr', f'core {core}', maximum(used - [x for _, x in atoms]), POSITIONS)
            judge.condition(name, f'core {core}: other frozen orbitals', all(
                r['mp2'][s]['frozen'] == list(range(core)) for s in ('alpha', 'beta')))
            judge.condition(name, f'core {core}: another determinant', r['energy']['total']['value'] == energies[0])
            scf, response = r['iterations'][-1]['max_residual'], r['mp2_gradient']['response']['residual']
            judge.condition(name, f'core {core}: a residual above its threshold',
                            0 <= scf['value'] <= limits['mp2_orbital_gradient']
                            and 0 <= response['value'] <= limits['mp2_response'])
            print(f'  core {core}: SCF residual', scf['value'], 'response residual', response['value'], 'energy',
                  r['mp2']['total']['value'], 'gradient', gradient['values'])
            energies.append(r['mp2']['total']['value'])
            gradients.append(gradient['values'])
    for threshold in AGAIN:
        with TemporaryDirectory(dir=work) as folder:
            _, r = calculated(folder, case.cores[0], {'orbital_gradient': threshold})
            judge.add(name, 'state of MahoQC, hartree', f'density with {threshold}',
                      r['energy']['total']['value'] - energies[0], STATE)
            seeds.append(seed(folder, r, mapping))
    return {'energies': energies, 'gradients': gradients, 'data': out['run']['data_directory']['path'],
            'job': {'atoms': atoms, 'basis': data, 'multiplicity': case.multiplicity, 'method': case.method,
                    'cores': case.cores, 'seeds': seeds, 'gradient': False}}


def main():
    parser = argparse.ArgumentParser(description='Compare second-order gradients with PySCF.')
    parser.add_argument('bin_dir', type=Path)
    parser.add_argument('measure', type=Path)
    parser.add_argument('work', type=Path)
    parser.add_argument('--jobs', type=int, default=4)
    parser.add_argument('--only', nargs='+', choices=CASES, default=list(CASES))
    options = parser.parse_args()
    bins, work = options.bin_dir.resolve(), options.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    print('PySCF', metadata.version('pyscf'), 'NumPy', np.__version__, 'settings', ROHF, CLOSED, CLOSED_DIFFERENCES)
    with TemporaryDirectory(dir=work) as folder:
        calibration = {('spherical', l): m2.calibrate(bins / 'mahoqc-integrals', 'spherical', l, Path(folder))
                       for l in (0, 1, 2)}
    store, judge = Store(work, options.jobs), Judge()

    def prepare(name, case):
        own = native(bins, work, name, case, calibration, judge)
        job, closed = own.pop('job'), case.method != 'rohf'
        data, program = own.pop('data'), options.measure.resolve()

        def measure(mode):
            return store.measure(program, data, mode, case.measured, case.cores[-1])
        differences = {'settings': CLOSED_DIFFERENCES if closed else ROHF}
        found = {'center': measure('spaces'), 'moved': {},
                 'table': [store.external(job | {'settings': s, 'gradient': closed})
                           for s in (CLOSED if closed else (ROHF,))]}
        if case.trial:
            found['library'] = store.external(job | differences | {'basis': case.basis})
        for atom in range(len(case.atoms)) if case.quotient else ():
            for d in range(3):
                found['moved'][atom, d] = (measure(f'spaces:{atom}:{d}'), {
                    s: store.external(job | differences | {'atoms': sites(case, atom, d, s)}) for s in POINTS})
        return own, found
    status = compare_all(options.only, prepare, judge)
    (work / 'results.json').write_text(json.dumps(judge.rows, indent=1) + '\n', encoding='utf-8')
    return status


if __name__ == '__main__':
    finish('compare-mp2-gradients', main)
