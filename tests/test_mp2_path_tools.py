#!/usr/bin/env python3
"""What tools/reference/mp2-path-checks.py and mp2-path-calibration.py refuse, with made-up outputs and programs: a kept
run or an array that is not complete, a log without every evaluation, a determinant without its gaps or frozen orbitals, a
point in another state before a difference is formed."""
from fractions import Fraction as F
from importlib import import_module
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'tools' / 'reference'))
import mp2_path_points as points  # noqa: E402

checks, calibration = import_module('mp2-path-checks'), import_module('mp2-path-calibration')
COUNT = [0]
UNIT = [[float(i == j) for i in range(4)] for j in range(4)]


def refused(part, action):
    try:
        action()
    except RuntimeError as error:
        assert part in str(error), (part, error)
        COUNT[0] += 1
        return
    raise AssertionError(f'not refused: {part}')


def rohf(folder, change=lambda out: None):
    """Two closed orbitals in four orthonormal functions as ROHF, one of them frozen."""
    def array(values, *shape):
        return {'values': [str(x) for x in values], 'shape': list(shape)}
    spin = {'frozen': [0], 'gap': {'value': '0.5'}, 'freeze_gap': {'value': '2'}}
    density = [1, 0, 0.98, 0, 0, 0.01, 0, 0, 0, 0.01]  # packed, for each spin; the second orbital is active
    out = {'status': 'success', 'input': {
        'system': {'charge': -1, 'multiplicity': 1, 'geometry': {'atoms': [{'element': 'H'}] * 3}},
        'method': {'name': 'rohf'}, 'mp2': {'frozen_core': 1}, 'numerics': {'scalar_type': 'binary64'}},
        'results': {'orthogonalization': {'retained_count': 4, 'ao_count': 4}, 'electron_counts': {'n_alpha': 2, 'n_beta': 2},
                    'basis': {'shells': [{'angular_momentum': 0}] * 4},
                    'orbitals': {'spatial': {'coefficients': array([x for column in UNIT for x in column], 4, 4),
                                             'occupations': [2, 2, 0, 0]}},
                    'mp2': {'alpha': dict(spin), 'beta': dict(spin)},
                    'mp2_gradient': {'density': {'side_cars': {'unrelaxed_mo': array(density + density, 20) | {
                        'packing': {'orbitals': 4}}}}}}}
    change(out)
    (folder / 'out.json').write_text(json.dumps(out), encoding='utf-8')
    return points.State(points.Output(folder), UNIT)


def states(folder):
    good = rohf(folder)
    assert good.gaps == [0.5, 2.0] * 2 and good.same(rohf(folder), 'itself') == (1.0, 0.0)

    def density(values):
        def change(out):
            out['results']['mp2_gradient']['density']['side_cars']['unrelaxed_mo']['values'][:3] = values
        return change

    def spin(key, value):
        return lambda out: out['results']['mp2']['beta'].update({key: value})
    refused('freeze_gap None', lambda: rohf(folder, spin('freeze_gap', None)))
    refused('gap 0.0', lambda: rohf(folder, spin('gap', {'value': '0'})))
    refused('2 occupied and 0 frozen', lambda: rohf(folder, spin('frozen', [])))
    refused('not those of the input', lambda: rohf(folder, lambda out: out['input']['system'].update(charge=0, multiplicity=2)))
    refused('from the occupation one', lambda: rohf(folder, density(['0.999', '0', '0.98'])))
    refused('from the occupation one', lambda: rohf(folder, density(['1', '0', '0.9999'])))
    refused('19 numbers', lambda: rohf(folder, lambda out: out['results']['mp2_gradient']['density']['side_cars'][
        'unrelaxed_mo']['values'].pop()))

    def exchanged(out):
        values = out['results']['orbitals']['spatial']['coefficients']['values']
        values[:8] = values[4:8] + values[:4]
    refused('another state, c 1.000000, mu 1.000000', lambda: rohf(folder, exchanged).same(good, 'a point'))


def arrays(folder):
    data = b'\0' * 32
    (folder / 'x.bin').write_bytes(data)
    output = object.__new__(points.Output)
    output.folder, output.scalar = folder, 'binary64'
    node = {'file': 'x.bin', 'shape': [2, 2], 'sha256': points.hashlib.sha256(data).hexdigest()}
    assert output.numbers(node) == [0] * 4
    refused('4 numbers', lambda: output.numbers(node | {'shape': [3, 2]}))
    (folder / 'x.bin').write_bytes(data[:24])
    refused('checksum', lambda: output.numbers(node))


def slopes(folder):
    """An end of the limit in another state gives no slope, and too much noise neither."""
    good = rohf(folder)

    def exchanged(out):
        out['results']['orbitals']['spatial']['coefficients']['values'] = [str(x) for i in (2, 3, 0, 1) for x in UNIT[i]]
    other = rohf(folder, exchanged)

    class Center:
        c, places, size, correction = {'elements': 'HH'}, None, F(1), F(0)
        like, noise = checks.Energies.like, checks.Energies.noise

        def __init__(self, state):
            self.center, self.wanted = [None, type('Done', (), {'result': lambda _: state.out})()], state

        def state(self, _):
            return self.wanted

    def values():
        asked.append(1)
        return {0: F(0)} | {m: m * m for m in checks.STEPS}
    asked = []
    slope, k, _ = checks.slope_at(Center(good), values, F(1), good)
    assert (slope, k) == (0, 2)
    refused('another state', lambda: checks.slope_at(Center(other), values, F(1), good))
    assert len(asked) == 1, 'a difference of a point in another state'
    noisy = Center(good)
    noisy.correction = F(1, 10 ** 100)
    refused('noise', lambda: checks.slope_at(noisy, values, F(1), good))


def kept(folder):
    """A failed calculation leaves nothing, and an old one is not taken for another input."""
    runs = points.Runs(folder, folder / 'work', 1)

    def fails(part):
        (part / 'log').write_text('{}')
        raise RuntimeError('planted')
    refused('planted', lambda: runs.kept('a', {'x': 1}, fails))
    assert not list(runs.work.iterdir())
    done = runs.kept('a', {'x': 1}, lambda part: (part / 'log').write_text('{}'))
    assert (done / 'log').exists() and runs.kept('a', {'x': 1}, fails) == done
    refused('another input', lambda: runs.kept('a', {'x': 2}, fails))
    line = {'position': ['0'] * 6, 'gradient': ['0'] * 6}
    whole = [line | {'number': i} for i in range(1, 5)]
    for lines, part in ((whole, None), (whole[:3], 'a log of 3'), (whole[:2] + whole[3:], 'a log of 3'),
                        (whole[:3] + [whole[3] | {'gradient': ['0'] * 5}], 'every component')):
        (done / 'log').write_text(''.join(json.dumps(x) + '\n' for x in lines), encoding='utf-8')
        if part:
            refused(part, lambda: calibration.lines_of(done, 4, 2))
        else:
            assert calibration.lines_of(done, 4, 2) == whole


if __name__ == '__main__':
    for check in (states, arrays, slopes, kept):
        with TemporaryDirectory() as place:
            check(Path(place))
    print('faults refused:', COUNT[0])
