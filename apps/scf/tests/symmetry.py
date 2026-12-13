"""M4 C: whole-copy filling, paired solves, restart and same-branch comparisons."""
import copy
import json
import math
from hashlib import sha256
import shutil
import sys
from decimal import Decimal as D, getcontext
from pathlib import Path
from tempfile import TemporaryDirectory

from test_mahoqc_scf import document, open_shell_request, run, side_car, unrestricted, paired

scf, integrals, kind, precision, mode = sys.argv[1:]
bits = int(precision)
getcontext().prec = bits + 30
eps = D(2)**(1-bits)


def job(atoms, method='rhf', multiplicity=1, charge=0):
    doc = document(kind, bits)
    del doc['symmetry']
    doc['system'] = {'multiplicity': multiplicity, 'charge': charge, 'geometry': {
        'unit': 'bohr', 'atoms': [{'element': a, 'position': list(map(str, xyz))} for a, xyz in atoms]}}
    doc['method']['name'] = method
    return doc


def atom(element, method='rhf', multiplicity=1):
    return job([(element, [0, 0, 0])], method, multiplicity)


def compare(root, doc, group, working=None):
    on = run(scf, root/'on.json', doc)
    result = on['results']
    sym = result['symmetry']
    assert sym['detected_group'] == group and sym['working_group'] == (working or group), sym
    assert sym['enabled'] and sym['geometry_used'] == 'symmetrized'
    assert sym['constrained'] and any('stability' in w for w in on['warnings'])
    disabled = copy.deepcopy(doc)
    disabled['symmetry'] = {'enabled': False}
    disabled['system']['geometry'] = sym['symmetrized_geometry']
    off = run(scf, root/'off.json', disabled)['results']
    assert off['symmetry']['detected_group'] == group
    assert off['symmetry']['selection'] == 'off' and off['symmetry']['occupations'] is None
    rank = result['orthogonalization']['retained_count']
    assert off['orthogonalization'] == result['orthogonalization']
    eig = list(map(D, result['orthogonalization']['overlap_eigenvalues']))
    cond = eig[-1]/eig[0]
    energy = D(result['energy']['total']['value'])
    error = abs(energy-D(off['energy']['total']['value']))
    residual = D(result['iterations'][-1]['max_residual']['value'])
    # M3's 256-spacing energy hypothesis. For orbitals add first-order
    # stopping error: a rank-length residual norm times inverse gap (these
    # small closed or full-spin shells have gaps of order 0.1 hartree).
    gradient = D(on['thresholds']['orbital_gradient'])
    budget = 256*eps*max(1, abs(energy))
    first_order = 16*rank*gradient + 256*rank*eps*cond
    dims = {b['species']: b['dimension'] for b in sym['blocks']}
    for spin in ('alpha', 'beta'):
        name = spin if doc['method']['name'] == 'uhf' else 'spatial'
        block = result['orbitals'][name]
        labels = block['labels']
        assert len(labels) == rank and off['orbitals'][name]['labels'] is None
        n = result['electron_counts']['n_'+spin]
        assert {a['species']: a[spin] for a in sym['occupations'] if a[spin]} == {
            label: sum(a['species'] == label for a in labels[:n]) for label in {a['species'] for a in labels[:n]}}
        copies = {}
        for j, a in enumerate(labels):
            key = a['species'], a['copy']
            copies.setdefault(key, []).append(j)
        for (label, index), cols in copies.items():
            assert [labels[j]['row'] for j in cols] == list(range(dims[label]))
            assert len({block['energies']['values'][j] for j in cols}) == 1
            assert len({block['occupations'][j] for j in cols}) == 1
        for b in sym['blocks']:
            assert [i for s, i in copies if s == b['species']] == list(range(b['copies']))
        for x, y in zip(block['energies']['values'], off['orbitals'][name]['energies']['values']):
            assert abs(D(x)-D(y)) < first_order, (group, x, y)
    if 'spin_squared' in result:
        assert abs(D(result['spin_squared']['value'])-D(off['spin_squared']['value'])) < first_order
    # ||S^(1/2) delta P S^(1/2)||_F <= lambda_max(S) ||delta P||_F.
    distance = D(0)
    for key, desc in result['densities'].items():
        p = side_car(root, desc, kind, bits)
        q = side_car(root, off['densities'][key], kind, bits)
        distance = max(distance, eig[-1]*sum((x-y)**2 for x, y in zip(p, q)).sqrt())
    print(bits, group, doc['method']['name'], rank, *(f'{v:.5E}' for v in (cond, residual, distance, error)), flush=True)
    assert error <= budget and distance <= first_order, (group, error, distance)
    return on


def ring(z, radius, height, hexagon=False, turn=False):
    r = D(radius)
    y = D(3).sqrt()*r/2
    points = [(r, 0), (-r/2, y), (-r/2, -y)]
    if hexagon:
        points += [(-x, -v) for x, v in points]
    return [(z, [(-v if turn else x), (x if turn else v), height]) for x, v in points]


def molecules(root):
    water = job([('O', [0, 0, 0]), ('H', [1, 0, 1]), ('H', [-1, 0, 1])])
    result = compare(root, water, 'C2v')
    counts = result['results']['symmetry']['occupations']
    water['symmetry'] = {'occupations': counts[::-1]}
    fixed = run(scf, root/'fixed.json', water)
    assert fixed['input']['symmetry']['occupations'] == counts
    assert fixed['results']['symmetry']['occupations'] == counts
    ammonia = job([('N', [0, 0, 1])] + ring('H', '1.7', 0))
    parent = compare(root, ammonia, 'C3v')['results']['symmetry']
    cycle = next(i for i, op in enumerate(parent['detected']['operations'])
                 if op['permutation'] == [0, 2, 3, 1])
    ammonia['symmetry'] = {'subgroup': {'generators': [cycle]}}
    paired = compare(root, ammonia, 'C3v', 'C3')['results']['symmetry']
    assert any(len(s['members']) == 2 for s in paired['species'])
    assert all('matrices' not in m for s in paired['species'] for m in s['members'])
    methane = job([('C', [0, 0, 0])] + [('H', [x, y, x*y]) for x in (-1, 1) for y in (-1, 1)])
    td = compare(root, methane, 'Td')['results']['symmetry']
    if bits == 53:
        # The even permutations form T. Its three involutions commute;
        # together with identity they give D2, not a mirror subgroup of Td.
        methane['method']['name'] = 'rohf'
        methane['system'].update(charge=1, multiplicity=2)
        operations = td['detected']['operations']
        even = []
        for i, op in enumerate(operations):
            p = op['permutation']
            if sum(x > y for j, x in enumerate(p) for y in p[j+1:]) % 2 == 0:
                even.append(i)
        methane['symmetry'] = {'subgroup': {'generators': even}}
        sub = run(scf, root/'ion.json', methane)['results']['symmetry']
        assert sub['detected_group'] == 'Td' and sub['working_group'] == 'D2'
        assert sub['descent']['from_group'] == 'T' and sub['descent']['spin'] == 'beta'
        assert sub['descent']['stage'] == 'core' and sub['descent']['remaining'] == 2
        assert len(sub['descent']['source_catalogue']['working']['operations']) == 12
        assert len(sub['working']['operations']) == 4
    rectangle = [('H', [x, y, 0]) for x in (-1, 1) for y in (-2, 2)]
    compare(root, job(rectangle), 'D2h')
    compare(root, job(ring('H', 2, -1) + ring('H', 3, 1, turn=True)), 'C3')


def controls(root):
    def refuse(doc, key):
        run(scf, root/'bad.json', doc, ('invalid_input', key))
    doc = document(kind, bits)
    del doc['symmetry']
    base = compare(root, doc, 'Dinfh')
    assert run(scf, root/'on.json', doc)['results'] == base['results']
    assert base['input']['symmetry'] == {'enabled': True}
    assert base['results']['symmetry']['blocks'][0]['species'] == 'sigma_g+'
    odd = {'species': 'sigma_u+', 'alpha': 1, 'beta': 1}
    doc['symmetry'] = {'occupations': [odd]}
    out = run(scf, root/'odd.json', doc)
    assert out['results']['orbitals']['spatial']['labels'][0]['species'] == 'sigma_u+'
    for controls, at in [({'enabled': False, 'occupations': []}, 'occupations'),
                         ({'enabled': False, 'subgroup': 'C1'}, 'subgroup'),
                         ({'enabled': False, 'point_group': 'C1'}, 'point_group'),
                         ({'subgroup': 'Td'}, 'subgroup'), ({'occupations': []}, 'occupations'),
                         ({'occupations': [odd, odd]}, 'occupations[1].species'),
                         ({'occupations': [dict(odd, species='x')]}, 'occupations[0].species'),
                         ({'occupations': [dict(odd, alpha=-1)]}, 'occupations[0].alpha'),
                         ({'occupations': [dict(odd, beta=0)]}, 'occupations[0].beta')]:
        doc['symmetry'] = controls
        refuse(doc, 'symmetry.'+at)
    doc['method']['name'] = 'uhf'
    doc['symmetry'] = {'occupations': [dict(odd, alpha=0), dict(odd, beta=0, species='sigma_g+')]}
    assert run(scf, root/'independent.json', doc)['results']['symmetry']['occupations'] == doc['symmetry']['occupations'][::-1]
    doc['method']['name'] = 'rohf'
    refuse(doc, 'symmetry.occupations[0].beta')
    doc['system']['charge'] = 2
    doc['symmetry'] = {'occupations': []}
    assert run(scf, root/'empty.json', doc)['results']['symmetry']['occupations'] == []
    doc = document(kind, bits)
    doc['numerics']['thresholds'] = {'symmetry_distance': 1}
    assert run(scf, root/'undetermined.json', doc)['results']['symmetry']['detected_group'] == 'undetermined'
    del doc['symmetry']
    refuse(doc, 'system.geometry')
    for element, mult in [('B', 2), ('C', 3)]:
        doc = atom(element, 'uhf', mult)
        r = run(scf, root/'partial.json', doc)['results']['symmetry']
        assert r['detected_group'] == 'O(3)' and r['working_group'] == 'D2h'
        assert r['descent']['species'] == 'l1' and r['descent']['remaining'] == mult-1
        doc['symmetry'] = {'occupations': [dict(odd, species='l1')]}
        refuse(doc, 'symmetry.occupations[0].alpha')
    compare(root, atom('Ne'), 'O(3)')
    if bits == 53:
        bent = job([('O', [0, 0, 0]), ('H', [1, 0, 1]), ('H', ['-1.01', 0, 1])])
        bent['symmetry'] = {'point_group': 'C2v', 'subgroup': 'Cs'}
        result = compare(root, bent, 'C2v', 'Cs')['results']
        assert D(result['symmetry']['max_displacement']['value']) > 0
        original = run(scf, root/'original.json', dict(bent, symmetry={'enabled': False}))
        assert original['results']['energy']['nuclear_repulsion'] != result['energy']['nuclear_repulsion']
        h = atom('H', 'uhf', 2)
        h['numerics']['thresholds'] = {'symmetry_distance': '0.01'}
        out = run(scf, root/'atom.json', h)
        assert out['thresholds']['symmetry_distance'] is None
        assert out['input']['numerics']['thresholds']['symmetry_distance'] == '0.01'
    for method in ('uhf', 'rohf'):
        compare(root, atom('Li', method, 2), 'O(3)')


def rotated_restart(root):
    # A row permutation within the filled Ne p shell preserves the copy
    # projector. Exchanging a p and s column preserves the entire occupied
    # projector and metric too, but must fail the individual copy test.
    doc = atom('Ne')
    out = run(scf, root/'ne.json', doc)
    block = out['results']['orbitals']['spatial']
    desc = block['coefficients']
    payload = root / desc['file']
    raw = payload.read_bytes()
    width = len(raw)//5
    cols = [raw[i:i+width] for i in range(0, len(raw), width)]
    p = [j for j, label in enumerate(block['labels']) if label['species'] == 'l1']
    s = next(j for j in range(5) if j not in p)
    doc['method']['guess'] = {'kind': 'restart', 'file': 'saved.json'}
    for other in (p[1], s):
        new = cols[:]
        new[p[0]], new[other] = new[other], new[p[0]]
        payload.write_bytes(b''.join(new))
        desc['sha256'] = sha256(payload.read_bytes()).hexdigest()
        (root/'saved.json').write_text(json.dumps(out))
        error = ('invalid_input', 'method.guess.file') if other == s else None
        run(scf, root/'rotated.json', doc, error)


def displacement_restart(root):
    doc = job([('N', [0, 0, 1])] + ring('H', '1.7', 0))
    doc['numerics']['thresholds'] = {'symmetry_distance': 0.001}
    source = run(scf, root/'ammonia.json', doc)
    doc['method']['guess'] = {'kind': 'restart', 'file': 'saved.json'}
    maximum = source['results']['symmetry']['max_displacement']
    value = float(maximum['value'])
    for changed in (math.nextafter(value, math.inf), -float(eps), 1):
        maximum['value'] = changed
        (root/'saved.json').write_text(json.dumps(source))
        expected = None if 0 <= changed < 1 else ('invalid_input', 'method.guess.file')
        run(scf, root/'distance.json', doc, expected)
    maximum['value'] = value
    for field, key in [(source['input']['numerics']['thresholds'], 'symmetry_distance'),
                       (source['results']['orthogonalization'], 'cutoff')]:
        old = field[key]
        field[key] = math.nextafter(float(old), math.inf)
        (root/'saved.json').write_text(json.dumps(source))
        run(scf, root/'distance.json', doc, ('invalid_input', 'method.guess.file'))
        field[key] = old


def descent_history(root, first, doc, archive):
    bad_file = ('invalid_input', 'method.guess.file')
    source = copy.deepcopy(first)
    event = source['results']['symmetry']['descent']
    rows = source['results']['iterations']
    # Synthetic outgoing event: validate provenance, not the old trajectory.
    event.update(stage='trial', step=len(rows))
    path = root/'source'/'saved.json'
    path.write_text(json.dumps(source))
    run(scf, root/'terminal.json', doc, bad_file)
    event['step'] -= 1
    assert event['step'] > 2
    path.write_text(json.dumps(source))
    short = run(scf, root/'short.json', doc)
    assert len(short['results']['iterations']) < event['step']
    again = copy.deepcopy(doc)
    again['method']['guess']['file'] = 'saved.json'
    (root/'saved.json').write_text(json.dumps(short))
    resumed = run(scf, root/'inherited.json', again)
    assert resumed['results']['symmetry']['descent'] == dict(event, inherited=True)
    rows[-2]['diis_vectors'] = 0
    path.write_text(json.dumps(source))
    run(scf, root/'no_step.json', doc, bad_file)
    bad = copy.deepcopy(archive)
    del bad['results']['symmetry']['descent']['inherited']
    (root/'saved.json').write_text(json.dumps(bad))
    run(scf, root/'fresh.json', again, bad_file)
    for inherited in (False, True):
        replay = copy.deepcopy(archive['input'])
        event = replay['method']['guess']['record']['symmetry']['descent']
        event.update(stage='trial', step=2**63-1)
        if inherited:
            event['inherited'] = True
        run(scf, root/'impossible.json', replay, ('invalid_input', 'method.guess.record'))


def restart(root):
    if bits == 53:
        rotated_restart(root)
        displacement_restart(root)
    for method in ('uhf', 'rohf'):
        doc = open_shell_request(kind, bits, 'oh')
        doc['method']['name'] = method
        del doc['symmetry']
        first = run(scf, root/'source'/'a.json', doc)
        r = first['results']['symmetry']
        assert (r['detected_group'], r['working_group'], r['selection']) == ('Cinfv', 'C2v', 'partial_aufbau')
        assert r['descent']['species'] == 'pi' and r['descent']['spin'] == 'beta'
        assert r['descent']['reason'] == 'partial_multiplet'
        direct = run(scf, root/'direct.json', dict(doc, symmetry={'subgroup': 'C2v'}))
        assert direct['results']['energy'] == first['results']['energy']
        (root/'source'/'saved.json').write_text(json.dumps(first))
        doc['method']['guess'] = {'kind': 'restart', 'file': 'source/saved.json'}
        archive = run(scf, root/'b.json', doc)
        assert archive['results']['symmetry']['descent'] == dict(r['descent'], inherited=True)
        if bits == 53:
            descent_history(root, first, doc, archive)
        shutil.rmtree(root/'source')
        replay = run(scf, root/'c.json', archive['input'])
        assert replay['results'] == archive['results']
        assert replay['results']['iterations'][0]['energy_change'] is None
        if bits == 53:
            # The archive output points at its starting guess as well as
            # its final coefficients. A file restart must ignore the former.
            archived = copy.deepcopy(archive)
            archived['input']['method']['guess']['record']['symmetry'] = None
            (root/'saved.json').write_text(json.dumps(archived))
            doc['method']['guess']['file'] = 'saved.json'
            resumed = run(scf, root/'resumed.json', doc)
            assert resumed['results']['symmetry']['descent']['inherited']
            for change in ({'enabled': False}, {'subgroup': 'C2v'}):
                run(scf, root/'bad.json', dict(doc, symmetry=change), ('invalid_input', 'method.guess.file'))
        for key in ('working_group', 'blocks', 'constants_set', 'cutoff', 'labels', 'occupations'):
            bad = copy.deepcopy(archive['input'])
            bad['method']['guess']['record']['symmetry'][key] = None
            run(scf, root/'bad.json', bad, ('invalid_input', 'method.guess.record'))


def split_valence(root, methods):
    # The smallest retained overlap is about 0.00067. Long AO sums
    # followed by projection used to fail the very first physical gate.
    atoms = [(element, [radius*math.cos(k*math.pi/3), radius*math.sin(k*math.pi/3), 0])
             for element, radius in [('C', 1.39), ('H', 2.47)] for k in range(6)]
    for method in methods:
        charge = int(method != 'rhf')
        doc = job(atoms, method, 1+charge, charge)
        doc['system']['geometry']['unit'] = 'angstrom'
        doc['basis']['name'] = '6-31g'
        out = run(scf, root/(method+'.json'), doc)
        result = out['results']
        sym = result['symmetry']
        assert sym['enabled'] and sym['detected_group'] == 'D6h'
        # The wider binary32 tie band permits whole copies at core.
        if bits == 53 or charge:
            assert sym['working_group'] == 'D2h' and sym['selection'] == 'partial_aufbau'
            assert sym['descent']['remaining'] == 1
            assert sym['descent']['stage'] == ('core' if bits == 53 else 'trial')
        else:
            assert sym['working_group'] == 'D6h' and sym['selection'] == 'full'
        assert result['orthogonalization']['retained_count'] == 66
        assert result['electron_counts'] == {'n_alpha': 21, 'n_beta': 21-charge}
        final = result['iterations'][-1]
        assert abs(D(final['energy_change']['value'])) < D(out['thresholds']['energy_change'])
        assert D(final['max_residual']['value']) < D(out['thresholds']['orbital_gradient'])
        print(bits, method, final, flush=True)


with TemporaryDirectory() as temp:
    root = Path(temp)
    if mode == 'benzene':
        compare(root, job(ring('C', '2.64', 0, True) + ring('H', '4.7', 0, True)), 'D6h')
    elif mode == 'split':
        split_valence(root, ['rhf'])
    elif mode == 'split-ions':
        split_valence(root, ['uhf', 'rohf'])
    elif mode == 'molecules':
        molecules(root)
    elif mode == 'controls':
        controls(root)
    elif mode == 'restart':
        restart(root)
    else:
        # Reuse the independent M3 determinant, Fock, coupling and residual
        # reconstruction, including the tighter stopping test, with blocking.
        for case, right in [('h2', 'H'), ('heh_plus', 'He')]:
            paired(scf, integrals, root, kind, bits, case, right, symmetry=True)
        for method in ('uhf', 'rohf'):
            oracle = json.loads(Path(__file__).with_name(method+'-oracle-values.json').read_text())
            unrestricted(scf, integrals, root, kind, bits, 'oh', oracle['oh'], method == 'rohf', symmetry=True)
