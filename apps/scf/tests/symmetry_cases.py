"""M4 D: binary64 oracles, restart and sample checks outside the regression runs."""

import json
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

from test_mahoqc_scf import run, side_car

ROOT = Path(__file__).resolve().parents[3]


def water_restart(root, scf, job, source):
    def observables(out):
        r = out['results']
        return (float(r['energy']['total']['value']),
                side_car(root, r['densities']['total'], 'binary64', 53))

    energy, density = observables(source)
    (root/'saved.json').write_text(json.dumps(source))
    job['method']['guess'] = {'kind': 'restart', 'file': 'saved.json'}
    resumed = run(scf, root/'restart.json', job)
    assert resumed['results']['iterations'][0]['energy_change'] is None
    (root/'saved.json').unlink()
    replay = run(scf, root/'replay.json', resumed['input'])
    for out in (resumed, replay):
        for field in ('detected_group', 'working_group', 'selection', 'geometry_used', 'enabled',
                      'blocks', 'occupations', 'symmetrized_geometry'):
            assert out['results']['symmetry'][field] == source['results']['symmetry'][field]
        for field in ('labels', 'occupations'):
            assert out['results']['orbitals']['spatial'][field] == source['results']['orbitals']['spatial'][field]
        value, new = observables(out)
        # M3 change-detector margins, using water's 75 hartree scale.
        assert abs(energy-value) < 75*256*2**-52
        assert max(abs(float(a-b)) for a, b in zip(density, new, strict=True)) < 2.4e-10


def coupled(root, scf, integrals, discovery, output):
    # Independent dense generalized solve by Cholesky whitening, and a
    # complex Hermitian solve in the unchanged standalone frame (SYM-EQ-110).
    from mpmath import mp
    mp.dps = 50
    r = output['results']
    frame = discovery['results']['symmetry']
    assert frame['blocks'] == r['symmetry']['blocks']
    assert [(b['dimension'], b['copies']) for b in frame['blocks']] == [(2, 2), (1, 2)]
    assert frame['symmetrized_geometry'] == r['symmetry']['symmetrized_geometry']
    request = {'schema': output['input']['schema'],
               'system': dict(output['input']['system'], geometry=frame['symmetrized_geometry']),
               'basis': output['input']['basis'], 'numerics': {'scalar_type': 'binary64'},
               'output': {'inline_limit': 4096}}
    ints = run(integrals, root/'ints.json', request)['results']['spherical']

    def matrix(values):
        return mp.matrix([[mp.mpf(str(values[i+6*j])) for j in range(6)] for i in range(6)])

    v = matrix(frame['adapted_coefficients']['values'])
    p = matrix(side_car(root, r['densities']['total'], 'binary64', 53))
    s = matrix(ints['overlap']['values'])
    h = matrix(ints['kinetic_energy']['values']) + matrix(ints['nuclear_attraction']['values'])
    eri = list(map(mp.mpf, ints['electron_repulsion']['values']))
    f = h.copy()
    for i in range(6):
        for j in range(6):
            f[i, j] += mp.fsum(p[k, l]*(eri[i+6*j+36*k+216*l]-eri[i+6*k+36*j+216*l]/2)
                               for k in range(6) for l in range(6))
    x = mp.cholesky(s).T**-1
    # Two rank-six transforms and solve, with the part B arithmetic factor.
    tol = 3*32*6*2**-52
    assert mp.norm(v.T*s*v-mp.eye(6)) < tol
    # A separate SCF run solves in the full real space at exactly these sites.
    request.update(method=output['input']['method'], symmetry={'enabled': False})
    full = run(scf, root/'full.json', request)['results']
    unblocked = matrix(side_car(root, full['densities']['total'], 'binary64', 53))
    assert mp.norm(unblocked-p) < 16*mp.mpf(output['thresholds']['orbital_gradient'])
    assert abs(mp.mpf(full['energy']['total']['value'])-mp.mpf(r['energy']['total']['value'])) < 3*256*2**-52
    for op in (h, f):
        m = v.T*op*v
        a, b = m[:2, :2], m[2:4, :2]
        gate = tol*mp.norm(m)
        print('C3 skew, gate:', float(abs(b[0, 1])), float(gate))
        assert abs(b[0, 1]) > gate
        assert mp.norm(b+b.T)+mp.norm(m[:2, 2:4]+b)+mp.norm(m[2:4, 2:4]-a) < gate
        pair = mp.eighe(a+1j*b, eigvals_only=True)
        expected = sorted(list(pair)*2 + list(mp.eigsy(m[4:, 4:], eigvals_only=True)))
        energies, vectors = mp.eigsy(x.T*op*x)
        assert max(abs(e-d) for e, d in zip(energies, expected)) < gate
        if op is f:
            occ = x*vectors[:, :3]
            assert mp.norm(2*occ*occ.T-p) < 16*mp.mpf(output['thresholds']['orbital_gradient'])
            levels = r['orbitals']['spatial']['energies']['values']
            assert max(abs(e-mp.mpf(d)) for e, d in zip(energies, levels, strict=True)) < gate


def main(root, scf, symmetry, integrals, reader):
    shutil.copytree(ROOT/'regressions/molecules', root/'molecules')
    work = root/'M000004'/'cases'
    for name in ('rhf-water', 'rhf-water-off', 'rhf-c3-pair', 'rohf-oh-auto'):
        print(name, flush=True)
        case = ROOT/'regressions/M000004'/('sym-'+name)
        job = json.loads((case/'input.json').read_text())
        if name != 'rohf-oh-auto':
            out = run(scf, work/(name+'.json'), job)
        if name == 'rhf-water':
            water = out['results']
            water_restart(work, scf, job, out)
        if name == 'rhf-water-off':
            current = out['results']
            assert abs(float(water['energy']['total']['value']) - float(current['energy']['total']['value'])) < 75*256*2**-52
            left, right = (side_car(work, r['densities']['total'], 'binary64', 53) for r in (water, current))
            assert max(abs(float(a-b)) for a, b in zip(left, right, strict=True)) < 2.4e-10
        if name in ('rhf-c3-pair', 'rohf-oh-auto'):
            del job['method'], job['symmetry']
            discovery = run(symmetry, work/'catalogue.json', job)
            if name == 'rhf-c3-pair':
                coupled(work, scf, integrals, discovery, out)
            else:
                assert [(b['species'], b['dimension'], b['copies']) for b in
                        discovery['results']['symmetry']['blocks']] == [('sigma+', 1, 4), ('pi', 2, 1)]
    for sample in (ROOT/'samples/M000004').glob('sym-*'):
        dest = root/sample.name
        shutil.copytree(sample, dest)
        job = json.loads((dest/'input.json').read_text())
        run(scf if 'method' in job else symmetry, dest/'input.json', job)
        if sample.name == 'sym-rhf-ammonia':
            path = dest/'implicit.json'
            del job['symmetry']
            for program in (scf, symmetry):
                if program == symmetry:
                    del job['method']
                implicit = run(program, path, job)
                assert implicit['results']['symmetry']['working_group'] == 'C3v'
                subprocess.run([reader, '--symmetry', path], check=True)
                result = subprocess.run([reader, path], text=True, capture_output=True)
                assert result.returncode == 1 and 'numerics.thresholds.symmetry_distance' in result.stdout
            for key, value in [('symmetry_distance', 0), ('symmetry_distance', '1e999'),
                               ('symmetry_distance', 'NaN'), ('unknown_distance', 1)]:
                job['numerics']['thresholds'] = {key: value}
                path.write_text(json.dumps(job))
                result = subprocess.run([reader, '--symmetry', path], text=True, capture_output=True)
                assert result.returncode == 1 and 'numerics.thresholds.'+key in result.stdout, result


if __name__ == '__main__':
    with TemporaryDirectory() as directory:
        main(Path(directory), *sys.argv[1:])
