#!/usr/bin/env python3
# Offline M10 check: <pyscf-venv>/bin/python -I tools/blackbox/compare-mp2-frequencies.py BIN WORK [--jobs N].
#
# mahoqc-optimize and mahoqc-frequencies with MP2 against PySCF's documented interface: water (RHF) and OH (UHF), 6-31G,
# one frozen orbital. At the final geometry of an optimization the Hessian from central differences of the gradients of
# the other program, with the step of MahoQC, its wavenumbers with the masses and the projection of MahoQC, and its
# gradient. Plan and limits: docs/verification/mp2-gradients.md, outside evidence of part E, with frequency_judgement.py.
# What is read of the other program, the kept results and the exit status are those of compare-mp2-gradients.py. The state
# is tested before any difference is formed: by the energies of both programs at every point with every setting, by the
# final energies of the optimization, and by the occupied and frozen spaces of MahoQC along the stencil.
import sys
sys.tracebacklimit = 0

import argparse
from importlib import import_module, metadata
import json
from pathlib import Path
from tempfile import TemporaryDirectory

TOOLS = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(TOOLS), str(TOOLS / 'blackbox'), str(TOOLS / 'reference')]
from boundary import Refusal, finish
from frequency_judgement import AGAIN, CASES, OFF, POSITIONS, Judge, compare_all, displaced, expected, judge_case, require
from mp2_path_points import Output, State
one = import_module('compare-mp2-gradients')  # one thread for everything that follows

import numpy as np

m2, m6, rohf = one.m2, one.m6, one.rohf
MATRIX = 'hartree_per_bohr_squared'
# The two of the plan, the second of which is judged. The third was added after a result, with the tolerances that M5 has
# for such differences and the cycles of the quotients of energies: with 200 four points of OH do not converge.
SETTINGS = (*one.CLOSED, (one.m5.ROHF_DIFFERENCES[2], 2000))


def native(bins, work, name, case, calibration, judge):
    """The optimization, the frequencies at its final geometry, runs at one geometry for the reference and every displaced
    point, and what the other program is given."""
    basis, core = {'name': case.basis, 'functions': 'spherical'}, case.cores[0]
    base = {'schema': {'name': 'mahoqc-input', 'version': 2}, 'basis': basis, 'mp2': {'frozen_core': core}}

    def calculated(folder, program, sites, symmetry, correlation, thresholds):
        system = {'charge': 0, 'multiplicity': case.multiplicity, 'geometry': {
            'unit': 'bohr', 'atoms': [{'element': e, 'position': list(map(float, x))} for e, x in sites]}}
        out = m6.native(bins, Path(folder), program, base | {
            'system': system, 'method': {'name': case.method} | correlation, 'symmetry': symmetry,
            'numerics': {'scalar_type': 'binary64', 'thresholds': thresholds}, 'output': {'inline_limit': 0}})
        return out, out['results'], system

    def path(folder, program, sites, symmetry=OFF):
        return calculated(folder, program, sites, symmetry, {'correlation': 'mp2'}, {})

    def single(folder, sites, thresholds={}):
        return calculated(folder, 'mahoqc-mp2-gradient', sites, case.symmetry, {}, thresholds)

    def state(folder, out, system):
        """The occupied orbitals of a run at one geometry; the overlap matrix takes the place of the other files."""
        (Path(folder) / 'out.json').write_text(json.dumps(out), encoding='utf-8')
        run = Output(Path(folder))
        columns = {s: run.numbers(x['coefficients']) for s, x in run.results['orbitals'].items()}
        ints = m6.native(bins, Path(folder), 'mahoqc-integrals', {k: base[k] for k in ('schema',)} | {
            'system': system, 'basis': basis, 'numerics': {'scalar_type': 'binary64'}, 'output': {'inline_limit': 0}})
        overlap = m2.read_side_car(ints['results']['spherical']['overlap'], Path(folder)).tolist()
        for s, x in run.results['orbitals'].items():  # the directory is removed
            x['coefficients'] = {'values': columns[s], 'shape': x['coefficients']['shape']}
        return State(run, overlap)

    def numbers(r):
        return {'energies': [r['energy']['total']['value'], r['mp2']['total']['value']], 'gradients': [r['gradient']['values']]}
    with TemporaryDirectory(dir=work) as folder:
        out, r, _ = path(folder, 'mahoqc-optimize', one.sites(case))
        require(r['final_geometry']['unit'] == 'bohr', 'units')
        atoms = [(a['element'], np.array(a['position'])) for a in r['final_geometry']['atoms']]
        max_force = out['thresholds']['max_force']
        final = [r['final_energy'][k]['value'] for k in ('total', 'mp2_total')]
        print(name, out['provenance']['program'], out['provenance']['source_revision'], 'final geometry, bohr',
              [(e, x.tolist()) for e, x in atoms])
        out, r, system = path(folder, 'mahoqc-frequencies', atoms, case.symmetry)
        here, masses = r['reference'], np.array([m['mass']['value'] for m in r['masses']])
        require(r['hessian']['unit'] == MATRIX and here['energy']['total']['unit'] == here['gradient']['unit'][:7] == 'hartree'
                and out['provenance']['constants_set'] == 'CODATA2022'
                and {m['mass']['unit'] for m in r['masses']} == {'electron_mass'}, 'units')
        own = {'final': final, 'spaces': {}, 'energies': [here['energy']['total']['value'], here['energy']['mp2_total']['value']], 'max_force': max_force,
               'step': out['thresholds']['finite_difference_step'], 'wavenumbers': r['wavenumbers']['values'],
               'hessian': m2.read_side_car(r['hessian'], Path(folder)).tolist(), 'points': {},
               'spectrum': lambda matrix: one.m5.spectrum(np.array(matrix), np.array([x for _, x in atoms]), masses).tolist()}
        judge.condition(name, 'other frozen orbitals', all(
            here['mp2'][s]['frozen'] == list(range(core)) for s in ('alpha', 'beta')))
    seeds = []
    for threshold in (None, *AGAIN):
        with TemporaryDirectory(dir=work) as folder:
            out, r, system = single(folder, atoms, {'orbital_gradient': threshold} if threshold else {})
            if not threshold:
                data, _, mapping = rohf.matched_basis(
                    bins, Path(folder), {k: base[k] for k in ('schema',)} | {
                        'numerics': {'scalar_type': 'binary64'}, 'output': {'inline_limit': 0}}, system, basis, r, calibration)
                own['points'][None] = numbers(r)
                center = state(folder, out, system)
                used = np.array([a['position'] for a in r['geometry']['atoms']])
                judge.add(name, 'positions, bohr', '', one.maximum(used - [x for _, x in atoms]), POSITIONS)
                scf, response = r['iterations'][-1]['max_residual'], r['mp2_gradient']['response']['residual']
                judge.condition(name, 'a residual above its threshold',
                                0 <= scf['value'] <= out['thresholds']['mp2_orbital_gradient']
                                and 0 <= response['value'] <= out['thresholds']['mp2_response'])
            density = [mapping.T @ m2.read_side_car(r['densities'][s], Path(folder)) @ mapping
                       for s in (('total',) if case.method == 'rhf' else ('alpha', 'beta'))]
            seeds.append(density[0] if case.method == 'rhf' else np.stack(density))
    places = {None: atoms}
    for i, sign in displaced(case):
        places[i, sign] = [(e, x + sign * own['step'] * np.eye(3 * len(atoms))[i].reshape(-1, 3)[a])
                           for a, (e, x) in enumerate(atoms)]
        with TemporaryDirectory(dir=work) as folder:
            out, r, system = single(folder, places[i, sign])
            own['points'][i, sign] = numbers(r)
            # A hole in a pi level can turn about the axis.
            axis = (atoms[1][1] - atoms[0][1]).tolist() if len(atoms) == 2 else None
            try:
                own['spaces'][i, sign] = list(state(folder, out, system).against(center, axis))
            except RuntimeError as error:
                raise Refusal(f'MahoQC, displaced point: {error}') from None
    job = {'basis': data, 'multiplicity': case.multiplicity, 'method': case.method, 'cores': case.cores, 'seeds': seeds,
           'gradient': True}
    return own, {point: job | {'atoms': x} for point, x in places.items()}


def main():
    parser = argparse.ArgumentParser(description='Compare MP2 frequencies with PySCF.')
    parser.add_argument('bin_dir', type=Path)
    parser.add_argument('work', type=Path)
    parser.add_argument('--jobs', type=int, default=4)
    parser.add_argument('--only', nargs='+', choices=CASES, default=list(CASES))
    options = parser.parse_args()
    bins, work = options.bin_dir.resolve(), options.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    print('PySCF', metadata.version('pyscf'), 'NumPy', np.__version__, 'settings', SETTINGS)
    with TemporaryDirectory(dir=work) as folder:
        calibration = {('spherical', l): m2.calibrate(bins / 'mahoqc-integrals', 'spherical', l, Path(folder)) for l in (0, 1)}
    store, judge = one.Store(work, options.jobs), Judge(expected)

    def prepare(name, case):
        own, jobs = native(bins, work, name, case, calibration, judge)
        return own, {point: [store.external(job | {'settings': s}) for s in SETTINGS] for point, job in jobs.items()}
    status = compare_all(options.only, prepare, judge, CASES, judge_case)
    (work / 'results.json').write_text(json.dumps(judge.rows, indent=1) + '\n', encoding='utf-8')
    return status


if __name__ == '__main__':
    finish('compare-mp2-frequencies', main)
