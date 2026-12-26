"""M8 part E: `ci.density` of mahoqc-ci as a program: input, files, checks, failures.

Arguments: mahoqc-ci, the test program of test_density.cpp, a mode, and the options
MAHOQC_ENABLE_BINARY128 and MAHOQC_ENABLE_MPFR. docs/verification/rdm.md, "Part E".
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, isqrt
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import os
import runpy
import subprocess
import sys

from density_reader import Density, full_array
from roundtrip import unpack

ROOT = Path(__file__).resolve().parents[3]
CI, FAULTY = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
TYPES = ['binary32', 'binary64'] + [t for t, flag in zip(['binary128', 'mpfr'], sys.argv[4:]) if flag == 'ON']
CONDITIONS = ['one_particle', 'one_hole', 'p', 'q', 'g', 't1', 't2', 't2_prime']


def molecule(atoms, scalar='binary64', method='rhf', multiplicity=1, charge=0, **ci):
    numerics = {'scalar_type': scalar} | ({'precision_bits': 256} if scalar == 'mpfr' else {})
    return {'schema': {'name': 'mahoqc-input', 'version': 2},
            'system': {'geometry': {'unit': 'bohr', 'atoms': [
                {'element': e, 'position': p} for e, p in atoms]},
                'charge': charge, 'multiplicity': multiplicity},
            'method': {'name': method}, 'basis': {'name': 'sto-3g'}, 'numerics': numerics,
            'output': {'prefix': 'run'}, 'ci': {'method': 'fci', **ci}}


H2 = [('H', [0, 0, 0]), ('H', [0, 0, 1.4])]
H3 = [('H', [0, 0, 0]), ('H', [0, 0, 1.7]), ('H', [0, 0, 3.4])]
# At 3.0 bohr a binary32 product of the integral transformation underflows, which M7 refuses.
LIH = [('Li', [0, 0, 0]), ('H', [0, 0, 3.2])]
WATER = [('O', [0, 0, 0]), ('H', [0, 1.43, 1.11]), ('H', [0, -1.43, 1.11])]


def run(doc, cwd='.', program=CI, failure=None, env=None):
    p = subprocess.run([program, '-'], cwd=cwd, input=json.dumps(doc), capture_output=True, text=True,
                       env=os.environ | (env or {}))
    assert not p.stderr, p.stderr
    out = json.loads(p.stdout)
    if failure:
        assert p.returncode == 1 and out['status'] == 'error' and 'results' not in out, (failure, out.get('error'))
        assert (out['error']['kind'], out['error']['location']) == failure, (failure, out['error'])
    else:
        assert p.returncode == 0 and out['status'] == 'success', out.get('error')
    return out


def number(value):
    return Q(str(value['value'] if isinstance(value, dict) else value))


def root_of(value, digits=60):
    """An upper bound of the square root of a Fraction."""
    scale = 10 ** digits
    return Q(isqrt(value.numerator * scale * scale // value.denominator) + 1, scale)


class Run:
    """The files of one output, read by density_reader.py."""

    def __init__(self, out, directory):
        self.out, self.directory = out, Path(directory)
        self.ci = out['results']['ci']
        self.density = self.ci['density']
        self.scalar = out['provenance']['scalar_type']
        self.eps = Q(2) ** (1 - self.scalar['precision_bits'])
        self.codes = {item['label']: item['code'] for item in self.ci['blocking']['labels']}
        self.labels = [self.codes[o['label']] for o in self.ci['orbitals']['active']]
        self.n = len(self.labels)
        e = self.density['electrons']
        self.electrons = (e['alpha'], e['beta'])

    def packed(self, r, order):
        desc = self.density['roots'][r]['side_cars'][f'ci_rdm{order}_root{r}']
        assert desc['file'].startswith(f'run.ci_rdm{order}_root{r}.')
        return Density(desc, self.directory, self.n, order, self.scalar)

    def summed(self, r, order):
        desc = self.density['roots'][r]['side_cars'][f'ci_rdm{order}_sum_root{r}']
        return full_array(desc, self.directory, [self.n] * (2 * order), self.scalar)

    def transition(self, item):
        desc = item['side_car']
        assert desc['file'].startswith(f"run.ci_trdm1_root{item['bra']}_root{item['ket']}.")
        return full_array(desc, self.directory, [self.n, self.n, 2], self.scalar)

    def integrals(self):
        precision = self.scalar['precision_bits']
        return [unpack(self.out['results']['ci_integrals'][k], self.directory, self.n, rank, precision)
                for k, rank in (('one_body', 2), ('two_body', 4))]


def check_document(run):
    """Shape and states of the records, against docs/design/rdm.md."""
    d, thresholds, warnings = run.density, run.out['thresholds'], run.out['warnings']
    echo = run.out['input']['ci']['density']
    assert set(echo) == {'max_order', 'write', 'three_index', 'transitions'}
    assert set(d) == {'max_order', 'electrons', 'roots'} | ({'transitions'} if echo['transitions'] else set())
    assert d['max_order'] == echo['max_order']
    assert [r['root'] for r in d['roots']] == list(range(len(run.ci['roots'])))
    limits, undecided = {k: 0 for k in thresholds if k.startswith('rdm_')}, []
    assert set(limits) == {'rdm_' + k for k in 'trace transition_trace contraction spin energy eigenvalue'.split()}
    for owner in d['roots'] + d.get('transitions', []):
        for record in owner['checks']:
            assert set(record) == {'check', 'block', 'status', 'value', 'limit', 'reason'}
            name, status = record['check'], record['status']
            key = 'rdm_eigenvalue' if name in CONDITIONS else 'rdm_' + name
            whole = name in CONDITIONS and record['block'] is None
            if status == 'passed' and not whole and name != 'structural_zero' and number(record['limit']) != 0:
                limits[key] += 1
                value, limit = number(record['value']), number(record['limit'])
                assert limit > 0 and (value >= -limit if name in CONDITIONS else 0 <= value <= limit), record
                entry = ({k: owner[k] for k in ('root', 'bra', 'ket') if k in owner} | (record['block'] or {})
                         | ({'check': name} if name in CONDITIONS else {}) | {'limit': record['limit']})
                assert entry in thresholds[key], entry
            elif status == 'not_decisive':
                assert record['limit'] is None and record['reason'] == 'rounding_not_separated'
                undecided.append(name)
            elif status == 'not_applicable':
                assert record['limit'] is record['block'] is record['value'] is None
                assert record['reason'] in ('not_requested', 'empty_spectrum')
            else:
                assert status == 'passed' and record['reason'] is None
                assert whole or number(record['value']) == number(record['limit']) == 0
    assert {k: len(thresholds[k]) for k in limits} == limits
    texts = [w for w in warnings if 'does not decide these density checks' in w]
    assert len(texts) == bool(undecided)
    for name in set(undecided):
        assert name in texts[0]
    for root in d['roots']:
        assert set(root) == set('root cluster_size natural_occupations traces contraction_defects energy '
                                'energy_defect spin_squared spin_squared_summed lowest_eigenvalues checks '
                                'side_cars'.split())
        names = CONDITIONS[:8 if echo['three_index'] else 5]
        assert list(root['lowest_eigenvalues']) == names
        for name in CONDITIONS:
            records = [c for c in root['checks'] if c['check'] == name]
            total = [c for c in records if c['block'] is None]
            assert len(total) == 1 and records[-1] is total[0]
            blocks = records[:-1]
            lowest = root['lowest_eigenvalues'].get(name)
            if lowest is None:
                assert not blocks and total[0]['status'] == 'not_applicable'
            else:
                assert number(lowest) == min(number(c['value']) for c in blocks) == number(total[0]['value'])
                states = {c['status'] for c in blocks}
                assert total[0]['status'] == ('not_decisive' if 'not_decisive' in states else 'passed')
        above = d['max_order'] >= 2
        for key in ('energy', 'energy_defect', 'spin_squared', 'spin_squared_summed'):
            assert (root[key] is not None) == above
        assert len(root['traces']) == sum(k + 1 for k in range(1, d['max_order'] + 1))
        assert len(root['contraction_defects']) == 3 * (d['max_order'] - 1)


def check_files(run, energy=True):
    """Elements, traces, partial sums and the energy from the files alone."""
    n, (na, nb), eps = run.n, run.electrons, run.eps
    modes = range(2 * n)
    spatial = lambda p, s: p + s * n
    # A generous count of the additions of the program in one element, times one spacing.
    size = 64 * eps * max(1, na + nb) ** 2 * comb(n, na) * comb(n, nb)
    write = run.out['input']['ci']['density']['write']
    for r, root in enumerate(run.density['roots']):
        expected = {f'ci_rdm{k}_root{r}' for k in write} | {f'ci_rdm{k}_sum_root{r}' for k in write if k < 3}
        assert set(root['side_cars']) == expected
        code = run.codes[run.ci['roots'][r]['label']]
        packed = {k: run.packed(r, k) for k in write}
        for item in root['traces']:
            k, m = item['order'], item['k_alpha']
            assert item['exact'] == comb(na, m) * comb(nb, k - m)
            assert abs(number(item['value']) - item['exact']) <= size
            if k in packed:
                assert abs(packed[k].trace(m) - item['exact']) <= size
        for k, density in packed.items():
            for (upper, lower), value in density.stored.items():
                change = 0
                for p in upper + lower:
                    change ^= run.labels[p % n]
                assert change == 0 or value == 0
        for k in packed:  # RDM-EQ-007, both spins removed one after the other
            if k - 1 in packed:
                for upper, lower in packed[k - 1].stored:
                    total = sum((packed[k].element(upper + (x,), lower + (x,)) for x in modes), Q(0))
                    assert abs(total - (na + nb - k + 1) * packed[k - 1].element(upper, lower)) <= size
        if 1 in packed:
            bar = run.summed(r, 1)
            for p, q in product(range(n), repeat=2):
                total = sum(packed[1].element((spatial(p, s),), (spatial(q, s),)) for s in (0, 1))
                assert abs(bar(p, q) - total) <= size
            for item in root['natural_occupations']:
                members = [p for p in range(n) if run.labels[p] == item['code']]
                values = list(map(number, item['occupations']))
                assert len(values) == len(members) > 0 and values == sorted(values, reverse=True)
                assert abs(sum(values) - sum(bar(p, p) for p in members)) <= n * size
                square = sum(bar(p, q) ** 2 for p in members for q in members)
                assert abs(sum(v * v for v in values) - square) <= 8 * n * size
        if 2 in packed:
            bar2 = run.summed(r, 2)
            for p, q, a, b in product(range(n), repeat=4):
                total = sum(packed[2].element((spatial(p, s), spatial(q, t)), (spatial(a, s), spatial(b, t)))
                            for s, t in product((0, 1), repeat=2))
                assert abs(bar2(p, q, a, b) - total) <= size
            if energy and 1 in packed:
                f, g = run.integrals()
                core = number(run.ci['core_energy'])
                terms = [f[p, q] * bar(p, q) for p, q in f] + [
                    g[p, a, q, b] * bar2(p, q, a, b) / 2 for p, q, a, b in product(range(n), repeat=4)]
                scale = abs(core) + sum(map(abs, terms))
                value = core + sum(terms)
                for other in (root['energy'], run.ci['roots'][r]['energy']):
                    assert abs(value - number(other)) <= size * scale + number(run.ci['roots'][r]['residual'])


def files():
    """Every scalar type through the reader; the content does not depend on the memory limit."""
    for scalar in TYPES:
        for case, doc in enumerate([
                molecule(H3, scalar, 'rohf', 2, species='all', roots=1, write_integrals=True,
                         density={'max_order': 3, 'write': [3, 1, 2], 'three_index': True, 'transitions': True}),
                molecule(LIH, scalar, 'rhf', species='all', roots=1, frozen_core=1,
                         write_integrals=True, density={'max_order': 4, 'write': [1, 2, 4]})]):
            place = Path(f'{scalar}-{case}')
            place.mkdir()
            out = run(doc, place)
            result = Run(out, place)
            check_document(result)
            check_files(result)
            assert result.out['input']['ci']['density']['write'] == doc['ci']['density']['write']
            missing = {c['check'] for r in result.density['roots'] for c in r['checks']
                       if c['status'] == 'not_decisive'}
            if scalar == 'binary32':
                assert {'spin', 'energy'} <= missing
            else:
                assert not missing
            before = {p.name: p.read_bytes() for p in place.iterdir()}
            doc['ci']['memory_mib'] = 77
            other = run(doc, place)
            assert other['results']['ci']['density'] == out['results']['ci']['density']
            assert before == {p.name: p.read_bytes() for p in place.iterdir()}


def edges():
    """Empty spin, one root, order one, truncated ROHF spaces, replay."""
    everything = {'max_order': 4, 'write': [1, 2, 3, 4], 'three_index': True, 'transitions': True}
    cases = {
        'triplet': molecule(H2, method='rohf', multiplicity=3, twice_ms=2, density=everything),
        'full': molecule([('He', [0, 0, 0])], density=everything),
        'one': molecule(H2, species='R1.8', density={'transitions': True}),
        'labels': molecule(H2, species='all', roots=2, density=everything),  # two and one roots
        'lowest': molecule(H2, density={'max_order': 1, 'write': [1]}),
        'cis': molecule(H3, method='rohf', multiplicity=2, species='all', roots=3, density=everything),
        'cisd': molecule(H3, method='rohf', multiplicity=2, roots=2, density=everything),
        'default': molecule(H2, density={}),
    }
    cases['cis']['ci']['method'] = 'cis'
    cases['cisd']['ci']['method'] = 'cisd'
    results = {}
    for name, doc in cases.items():
        doc['ci']['write_integrals'] = True
        Path(name).mkdir()
        results[name] = Run(run(doc, name), name)
        check_document(results[name])
        check_files(results[name])
        # Replay: the echoed input gives the same results and bytes.
        before = {p.name: p.read_bytes() for p in Path(name).iterdir()}
        again = run(results[name].out['input'], name)
        for key in ('input', 'results', 'thresholds', 'warnings'):
            assert again[key] == results[name].out[key], (name, key)
        assert before == {p.name: p.read_bytes() for p in Path(name).iterdir()}
    assert results['triplet'].electrons == (2, 0)
    zero = [t for t in results['triplet'].density['roots'][0]['traces'] if t['exact'] == 0]
    assert zero and all(number(t['value']) == 0 for t in zero)
    owners = [r['label'] for r in results['labels'].ci['roots']]
    assert sorted(map(owners.count, set(owners))) == [1, 2]
    pairs = results['labels'].density['transitions']
    assert len(pairs) == 3
    for t in pairs:  # an exact zero between the labels
        assert owners[t['bra']] == owners[t['ket']] or number(t['overlap']) == 0
    assert results['one'].density['transitions'] == []
    assert results['default'].out['input']['ci']['density'] == {
        'max_order': 2, 'write': [], 'three_index': False, 'transitions': False}
    assert results['default'].density['roots'][0]['side_cars'] == {}
    assert not list(Path('default').glob('*rdm*'))
    first = results['lowest'].density['roots'][0]
    assert first['energy'] is None and first['contraction_defects'] == []
    # Helium in one orbital: nothing can be added, no pair of equal spin exists.
    assert first is not None and results['full'].n == 1
    lowest = results['full'].density['roots'][0]['lowest_eigenvalues']
    assert lowest['t1'] is None and number(lowest['one_hole']) == 0 and number(lowest['q']) == 0
    # a+_a a_b a_a takes the pair to one electron, as a_b does: 1 for T2, dependent in T2'.
    assert number(lowest['t2']) == 1 and abs(number(lowest['t2_prime'])) <= 16 * results['full'].eps


def contract():
    """Refused members, their location, and what is checked first."""
    def refused(density, member, **ci):
        location = 'ci.density' + (member and '.' + member if member[:1] != '[' else member)
        run(molecule(H2, density=density, **ci), failure=('invalid_input', location))
    for bad in [None, [], True, 2]:
        refused(bad, '')
    for bad in [0, 5, -1, 2.5, '2', True, None]:
        refused({'max_order': bad}, 'max_order')
    refused({'write': 1}, 'write')
    for bad, i in [([3], 0), ([1, 0], 1), ([2, 1, 2], 2), ([1, '2'], 1), ([1, 1, 9], 1)]:
        refused({'write': bad}, f'write[{i}]')
    for key in ('three_index', 'transitions'):
        for bad in [1, None, 'true']:
            refused({key: bad}, key)
    refused({'max_order': 1, 'three_index': True}, 'three_index')
    refused({'max_order': 1, 'write': [2]}, 'write[0]')
    # The order of docs/design/rdm.md, "Order": each document has two or more errors.
    refused({'max_order': 9, 'write': [9], 'three_index': 1, 'transitions': 1, 'limit': 1}, 'limit')
    refused({'max_order': 9, 'write': [9], 'three_index': 1, 'transitions': 1}, 'max_order')
    refused({'max_order': 9, 'write': [0]}, 'max_order')
    refused({'write': [9], 'three_index': 1, 'transitions': 1}, 'write[0]')
    refused({'three_index': 1, 'transitions': 1}, 'three_index')
    run(molecule(H2, roots=0, density={'max_order': 9}), failure=('invalid_input', 'ci.roots'))
    doc = molecule(H2, density={'max_order': 9})
    doc['numerics']['thresholds'] = {'ci_residual': -1}
    run(doc, failure=('invalid_input', 'numerics.thresholds.ci_residual'))
    # A refused density input precedes the SCF, which cannot converge here.
    doc = molecule(LIH, density={'max_order': 9})
    doc['method']['max_iterations'] = 2
    run(doc, failure=('invalid_input', 'ci.density.max_order'))
    doc['ci']['density'] = {}
    assert run_kind(doc) != ('invalid_input', 'ci.density.max_order')
    # The memory bound before the SCF, then the plan after it, then the root count before it.
    large = molecule([('N', [0, 0, 0]), ('N', [0, 0, 2.1])], memory_mib=1)
    large['ci'] |= {'method': 'casci', 'active_orbitals': 8, 'active_electrons': 10}
    large['method'] = {'name': 'rhf', 'max_iterations': 2}
    large['ci']['density'] = {'max_order': 4}
    out = run(large, failure=('invalid_input', 'ci.memory_mib'))
    assert 'at least 8 active orbitals' in out['error']['message'], out['error']
    later = molecule(WATER, memory_mib=1, density={'max_order': 4, 'three_index': True})
    later['ci']['method'] = 'cis'
    out = run(later, failure=('invalid_input', 'ci.memory_mib'))
    assert 'density matrices of label' in out['error']['message'], out['error']
    later['ci'] |= {'roots': 10 ** 6, 'species': 'R1.4'}
    run(later, failure=('invalid_input', 'ci.roots'))
    del later['ci']['roots'], later['ci']['density']
    run(later)


def run_kind(doc):
    p = subprocess.run([CI, '-'], input=json.dumps(doc), capture_output=True, text=True)
    error = json.loads(p.stdout)['error']
    return error['kind'], error['location']


def failures():
    """Decisive failures in the test program, then I/O failures at every kind of file."""
    env = {'MAHOQC_BASIS_DATA_DIR': str(CI.parent.parent / 'share/mahoqc/basis/bse')}
    p = subprocess.run([FAULTY, 'unit'], capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    doc = molecule(H2, species='all', roots=1, write_integrals=True,
                   density={'write': [1, 2], 'transitions': True})
    place = Path('clean')
    place.mkdir()
    clean = run(doc, place, FAULTY, env=env)
    density = clean['results']['ci']['density']
    order = [d['file'] for r in density['roots'] for d in r['side_cars'].values()]
    order += [t['side_car']['file'] for t in density['transitions']]
    produced = {p.name for p in place.iterdir()}
    assert len(order) == 9 and set(order) < produced
    good = {p.name: p.read_bytes() for p in place.iterdir()}
    for call in ('write', 'close', 'rename'):
        for number_ in (1, 5, 9, 10):  # first, middle, last density file, first later file
            place = Path(f'{call}{number_}')
            place.mkdir()
            for name in produced:
                (place / name).write_bytes(b'earlier')
            out = run(doc, place, FAULTY, ('io_failure', 'output.directory'),
                      env | {'MAHOQC_TEST_FAULT': f'{call}:{number_}'})
            left = {p.name: p.read_bytes() for p in place.iterdir()}
            assert set(left) == produced, set(left) ^ produced
            renamed = {name for name in left if left[name] != b'earlier'}
            published = order[:number_ - 1] if call == 'rename' else order if number_ == 10 else []
            assert renamed == set(published), (call, number_, renamed)
            assert all(left[name] == good[name] for name in renamed)
            if number_ < 10:
                assert order[number_ - 1] in out['error']['message'], out['error']
    budgets(env)
    # Without the test program: the final name of a file is a directory.
    place = Path('taken')
    place.mkdir()
    (place / order[4]).mkdir()
    run(doc, place, CI, ('io_failure', 'output.directory'))
    assert {p.name for p in place.iterdir()} == set(order[:5])


def budgets(env):
    """The bytes left to the solver of each label, observed at its call by the test program."""
    sizes = {'binary32': 4, 'binary64': 8, 'binary128': 16, 'mpfr': 32 + 8 * (256 // 64 + 1)}
    for scalar in TYPES:
        seen = {}
        for case, transitions in (('single', False), ('pairs', True)):
            place = Path(f'budget-{scalar}-{case}')
            place.mkdir()
            doc = molecule(H3, scalar, 'rohf', 2, species='all', roots=2,
                           density={'max_order': 1, 'transitions': transitions})
            out = run(doc, place, FAULTY, env=env | {'MAHOQC_TEST_BUDGETS': 'budgets'})
            seen[case] = [tuple(map(int, line.split())) for line in (place / 'budgets').read_text().splitlines()]
            solved = [(b['determinants'], b['roots']) for b in out['results']['ci']['blocks'] if b['roots']]
            assert [line[:2] for line in seen[case]] == solved and len(solved) >= 2, seen
        retained = 0
        for i, (determinants, roots, left) in enumerate(seen['pairs']):
            # The columns of the labels before; without transitions none is kept.
            assert left == seen['single'][i][2] - retained, (scalar, i, seen)
            assert seen['single'][i][2] == seen['single'][0][2], (scalar, i, seen)
            retained += determinants * roots * sizes[scalar]


def oracle():
    """The files against operators applied to a solution found without the program."""
    try:
        import mpmath
    except ImportError:
        sys.exit(77)
    mpmath.mp.dps = 100
    rdm = runpy.run_path(str(ROOT / 'tools/reference/rdm-oracle.py'))
    hamiltonian = runpy.run_path(str(ROOT / 'tools/reference/ci-oracle.py'))
    Gaussian = rdm['Gaussian']
    exact = lambda x: mpmath.mpf(x.numerator) / x.denominator

    for scalar in TYPES:
        place = Path(scalar)
        place.mkdir()
        doc = molecule(H3, scalar, 'rohf', 2, species='all', roots=2, write_integrals=True,
                       density={'max_order': 4, 'write': [1, 2, 3, 4], 'three_index': True, 'transitions': True})
        result = Run(run(doc, place), place)
        n, (na, nb) = result.n, result.electrons
        assert (n, na, nb) == (3, 2, 1)
        f, g = result.integrals()
        core = number(result.ci['core_energy'])
        # The program uses the lower triangle; the transformation leaves rounding in both.
        f = {(p, q): f[max(p, q), min(p, q)] for p, q in f}
        g = {(p, q, r, s): g[max((max(p, q), min(p, q)), (max(r, s), min(r, s)))
                             + min((max(p, q), min(p, q)), (max(r, s), min(r, s)))] for p, q, r, s in g}
        for table in (f, g):
            for index in table:
                code = 0
                for p in index:
                    code ^= result.labels[p]
                if code:
                    table[index] = Q(0)
        states, errors = {}, {}
        everything = hamiltonian['all_determinants'](n, na, nb)
        for label in result.codes.values():
            dets = [d for d in everything if rdm['label_of']([p for p in range(2 * n) if d >> p & 1],
                                                            result.labels) == label]
            roots = [r for r, item in enumerate(result.ci['roots']) if result.codes[item['label']] == label]
            if not roots:
                continue
            matrix = hamiltonian['dense_hamiltonian'](dets, n, core, f, g)
            spin = hamiltonian['spin_matrix'](dets, n, 'H3')
            # A shift of the spin operator separates the doublets from the quartets.
            shifted = mpmath.matrix(len(dets), len(dets))
            for i, j in product(range(len(dets)), repeat=2):
                shifted[i, j] = exact(matrix[i][j] + 25 * (spin[i][j] - (3 if i == j else 0)))
            values, vectors = mpmath.eigsy(shifted)
            order = sorted(range(len(dets)), key=lambda i: values[i])
            norm = max(sum(abs(x) for x in row) for row in matrix)
            for k, r in enumerate(roots):
                item = result.ci['roots'][r]
                gap = min(abs(values[order[k]] - values[j]) for j in range(len(dets)) if j != order[k])
                # The error of the vector is estimated from the residual theorem: residual and
                # rounding of the matrix over the gap, twice. It is not a measured difference. The
                # 32 is a chosen allowance for rounding, not a constant of the theorem.
                perturbation = exact(number(item['residual']) + 32 * len(dets) * result.eps * norm)
                assert abs(values[order[k]] - exact(number(item['energy']))) <= perturbation
                errors[r] = 2 * perturbation / gap
                states[r] = {d: Gaussian(vectors[i, order[k]], mpmath.mpf(0))
                             for i, d in enumerate(dets) if abs(vectors[i, order[k]]) > mpmath.mpf(10) ** -90}
        assert len(states) == len(result.ci['roots']) >= 4
        # Only against a comparison that means nothing: neither a limit of the energy nor the error
        # allowed for an element.
        assert max(errors.values()) < mpmath.mpf(2) ** (-8 if scalar == 'binary32' else -36), errors
        zero = Gaussian(mpmath.mpf(0), mpmath.mpf(0))
        compared = 0
        for r, state in states.items():
            # |<x|A|x> - <y|A|y>| <= 2 |x - y| for a product of ladder operators, plus the kernel.
            allowed = 2 * errors[r] + 64 * exact(result.eps) * len(everything)
            for k in (1, 2, 3, 4):
                density = result.packed(r, k)
                images = {t: rdm['removed'](t, state) for block in density.blocks for t in block}
                for (upper, lower), value in density.stored.items():
                    reference = (rdm['overlap'](images[upper], images[lower]) + zero).re
                    assert abs(reference - exact(value)) <= allowed, (scalar, r, k, upper, lower)
                    compared += value != 0
            # The lowest eigenvalue of every block, by the signed net numbers of its row and its
            # label, from operators on the state: none of these matrices is made from another.
            blocks = {name: {} for name in CONDITIONS}
            for name, creates in (('one_particle', False), ('one_hole', True)):
                sign = -1 if creates else 1
                for spin, label in product((0, 1), sorted(set(result.labels))):
                    images = [rdm['act']([(p + spin * n, creates)], state)
                              for p in range(n) if result.labels[p] == label]
                    blocks[name][(0, sign, label) if spin else (sign, 0, label)] = [
                        [rdm['overlap'](x, y) for y in images] for x in images]
            for name, key, border, matrix in rdm['condition_matrices'](n, result.labels, state):
                assert key not in blocks[name]
                blocks[name][key] = matrix
            assert len(blocks['one_particle']) == len(blocks['one_hole']) == 4
            for name, matrices in blocks.items():
                records = [c for c in result.density['roots'][r]['checks'] if c['check'] == name]
                found = [(c['block']['removed_alpha'], c['block']['removed_beta'],
                          result.codes[c['block']['label']]) for c in records if c['block']]
                assert sorted(found) == sorted(matrices), (scalar, r, name, found)
                assert len(records) == len(found) + 1, (scalar, r, name)
                written = {key: exact(number(c['value'])) for key, c in
                           zip(found, (c for c in records if c['block']))}
                lowest, bound = [], 0
                for key, matrix in matrices.items():
                    size = len(matrix)
                    dense = mpmath.matrix(size, size)
                    for i, j in product(range(size), repeat=2):
                        dense[i, j] = mpmath.mpf((matrix[i][j] + zero).re)
                    lowest.append(min(mpmath.eigsy(dense, eigvals_only=True)))
                    # Weyl: the norm of the change is at most size times that of an element. That is
                    # an element of the files for the first two conditions; for the others at most
                    # nine of them have constant and lower-order terms with small factors.
                    change = (1 if name.startswith('one') else 16) * size * allowed
                    assert abs(lowest[-1] - written[key]) <= change, (scalar, r, name, key)
                    bound = max(bound, change)
                least = exact(number(result.density['roots'][r]['lowest_eigenvalues'][name]))
                assert abs(min(lowest) - least) <= bound, (scalar, r, name)
                assert least == min(written.values()), (scalar, r, name)
                summary, = (c for c in records if not c['block'])
                assert exact(number(summary['value'])) == least, (scalar, r, name)
        assert compared > 100
        pairs = result.density['transitions']
        count = len(states)
        assert [(t['bra'], t['ket']) for t in pairs] == list(combinations(range(count), 2))
        signs = {0: 1}
        for item in pairs:
            r, t = item['bra'], item['ket']
            matrix = result.transition(item)
            allowed = errors[r] + errors[t] + 64 * exact(result.eps) * len(everything)
            reference = {}
            for p, q, s in product(range(n), range(n), (0, 1)):
                bra, ket = (rdm['annihilate'](x + s * n, states[y]) for x, y in ((p, r), (q, t)))
                reference[p, q, s] = (rdm['overlap'](bra, ket) + zero).re
            # The sign of each vector is free; that of the pair is fixed by the largest element.
            index = max(reference, key=lambda i: abs(reference[i]))
            sign = 1 if reference[index] * exact(matrix(*index)) >= 0 else -1
            if abs(reference[index]) > 4 * allowed:
                assert signs.setdefault(t, sign * signs[r]) == sign * signs[r] if r in signs else True
            for i, value in reference.items():
                assert abs(sign * value - exact(matrix(*i))) <= allowed, (scalar, r, t, i)
            for s, spin in enumerate(('alpha', 'beta')):
                size = mpmath.sqrt(sum(abs(v) ** 2 for i, v in reference.items() if i[2] == s))
                assert abs(size - exact(number(item['frobenius_norm'][spin]))) <= n * allowed
                assert abs(exact(number(item['trace'][spin]))) <= n * allowed
            assert abs(exact(number(item['overlap']))) <= allowed


def molecules():
    """RDM-EQ-012: the square of the axial angular momentum of LiH from the files, against M7."""
    for scalar in TYPES:
        place = Path(scalar)
        place.mkdir()
        doc = molecule(LIH, scalar, species='all', roots=2, frozen_core=1, write_integrals=True,
                       density={'write': [1, 2], 'transitions': True})
        result = Run(run(doc, place), place)
        check_document(result)
        check_files(result)
        # The two orbitals of a degenerate pair are 2p_x and 2p_y of lithium alone, so i L_z
        # is antisymmetric with elements of magnitude one between them; the sign is free.
        f, _ = result.integrals()
        pair = [(p, q) for p, q in combinations(range(result.n), 2)
                if result.labels[p] != result.labels[q] and abs(f[p, p] - f[q, q]) < 64 * result.eps
                and result.ci['orbitals']['active'][p]['label'] != 'R1.1']
        assert len(pair) == 1, pair
        x, y = pair[0]
        a = {(x, y): 1, (y, x): -1}
        seen = set()
        for r, root in enumerate(result.ci['roots']):
            one, two = result.summed(r, 1), result.summed(r, 2)
            # <A^+ A> = sum a_pq a_rs <E_qp E_rs>, E_qp E_rs = delta_pr E_qs + e_{qr,ps}.
            value = sum(u * v * ((one(q, s) if p == t else 0) + two(q, t, p, s))
                        for (p, q), u in a.items() for (t, s), v in a.items())
            momentum = root['angular_momentum']
            assert momentum['operator'] == 'lambda_squared'
            assert abs(value - number(momentum['value'])) <= 4096 * result.eps + number(
                result.out['thresholds']['ci_angular']), (scalar, r, float(value), momentum)
            seen.add(momentum['quantum_number'])
        assert {0, 1} <= seen, seen


if __name__ == '__main__':
    with TemporaryDirectory() as tmp:
        os.chdir(tmp)
        globals()[sys.argv[3]]()
