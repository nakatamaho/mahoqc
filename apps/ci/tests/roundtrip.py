"""Independent CI-EQ-007 reader. Compare *every* slot and solve the small file by the M7 oracle."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from pathlib import Path
import re
import runpy

oracle = runpy.run_path(str(Path(__file__).resolve().parents[3] / 'tools/reference/ci-oracle.py'))


def rounded(value, precision, kind):
    """Nearest even on the exact binade grid; IEEE subnormals share one grid."""
    if not value:
        return Q(0)
    exponent = abs(value.numerator).bit_length() - value.denominator.bit_length()
    if abs(value) < Q(2) ** exponent:
        exponent -= 1
    if kind != 'mpfr':
        minimum = {'binary32': -126, 'binary64': -1022, 'binary128': -16382}[kind]
        exponent = max(minimum, exponent)
    step = Q(2) ** (exponent + 1 - precision)
    return round(value / step) * step  # Fraction.__round__ breaks ties to even.


def unpack(desc, directory, n, rank, precision):
    assert desc['unit'] == 'hartree' and desc['shape'] == [n] * rank
    assert desc['complex'] is False and desc['symmetry'] == 'none'
    data = (directory / desc['file']).read_bytes()
    assert sha256(data).hexdigest() == desc['sha256']
    if desc['element_type'] == 'mpfr':
        assert desc['precision_bits'] == precision
        values = [rounded(Q(line), precision, 'mpfr') for line in data.decode().splitlines()]
    else:
        # Decode IEEE bits without a conversion via host floating point.
        assert desc['byte_order'] == 'little'
        width = int(desc['element_type'][6:]) // 8
        bits = width * 8 - precision
        bias = 2 ** (bits - 1) - 1
        values = []
        for i in range(0, len(data), width):
            word = int.from_bytes(data[i:i+width], 'little')
            sign_exp, fraction = divmod(word, 2 ** (precision - 1))
            sign, exp = divmod(sign_exp, 2 ** bits)
            assert exp != 2 ** bits - 1
            significand = fraction + (2 ** (precision - 1) if exp else 0)
            values.append((-1) ** sign * significand * Q(2) ** (max(1, exp) - bias - precision + 1))
    assert len(values) == n ** rank
    return {tuple(reversed(idx)): value for idx, value in zip(product(range(n), repeat=rank), values)}


def read(text, source, output, directory):
    ci = source['results']['ci']
    labels = ci['blocking']['labels']
    codes = {item['label']: sum(2 ** j for j, sign in enumerate(item['characters']) if sign == -1)
             for item in labels}
    assert {item['label']: item['code'] for item in labels} == codes
    assert {item['label']: item['code'] - 1 for item in output['labels']} == codes
    orbitals = ci['orbitals']
    orbital = [codes[o['label']] for o in orbitals['active']]
    target = codes[output.get('species', ci['roots'][0]['label'])]
    header, body = text.split('/')
    fields = re.fullmatch(r'&FCI\s+NORB=(\d+),\s*NELEC=(\d+),\s*MS2=(-?\d+),\s*ORBSYM=((?:\d+,)*)\s*ISYM=(\d+),\s*', header)
    assert fields, header
    n, electrons, ms = map(int, fields.group(1, 2, 3))
    assert n == len(orbital) and electrons == sum(source['results']['electron_counts'].values()) - 2*len(orbitals['inactive'])
    assert ms == ci['twice_ms'] == output['ms2']
    assert list(map(int, fields[4].split(',')[:-1])) == [i+1 for i in orbital]
    assert int(fields[5]) == target + 1 == output['isym']
    assert sha256(text.encode()).hexdigest() == output['sha256']
    # Enumerate ordered tuples independently, group by sorted pairs, compare
    # the complete sequence, including symmetry-allowed zero coefficients.
    def representative(indices):
        pairs = [tuple(sorted(indices[i:i+2], reverse=True)) for i in range(0, len(indices), 2)]
        return sum(sorted(pairs, reverse=True), ())

    p = source['provenance']['scalar_type']['precision_bits']
    eps = Q(2) ** (1-p)
    lines = iter(body.strip().splitlines())
    arrays = []
    for rank, key in [(4, 'two_body'), (2, 'one_body')]:
        desc = source['results']['ci_integrals'][key]
        assert desc['element_type'] == source['provenance']['scalar_type']['name']
        raw = unpack(desc, directory, n, rank, p)
        allowed = set()
        for idx in raw:
            code = 0
            for i in idx:
                code ^= orbital[i]
            if not code:
                allowed.add(representative(idx))
        assert output[key + '_records'] == len(allowed)
        parsed = {}
        for expected in sorted(allowed):
            value, *slots = next(lines).split()
            assert list(map(int, slots)) == [i+1 for i in expected] + [0]*(4-rank)
            parsed[expected] = rounded(Q(value), p, desc['element_type'])
        full = {idx: parsed.get(representative(idx), Q(0)) for idx in raw}
        for idx, value in raw.items():
            if representative(idx) in allowed:
                assert full[idx] == value, (idx, full[idx], value)
            else:
                # Forbidden slots contain AO transformation roundoff: four small
                # contractions plus the two MO frame changes, 64 n spacings.
                assert abs(value) <= 64*n*eps, (idx, value)
        arrays.append(full)
    core, *zeros = next(lines).split()
    assert zeros == ['0']*4 and not list(lines) and output['core_records'] == 1
    assert Q(core) == Q(str(ci['core_energy']['value']))
    if orbitals['inactive'] and electrons == 2 and ci['multiplicity'] == 1:
        # Frozen LiH: the one remaining occupied pair restores the RHF diagonal.
        hf = Q(core) + 2*arrays[1][0, 0] + arrays[0][0, 0, 0, 0]
        # Allow the same small-contraction roundoff per term and addition.
        assert abs(hf - Q(str(ci['reference_energy']['value']))) <= 5*64*n*eps
    # The verifier builds the full Hamiltonian by operator application, then
    # brackets the spectrum in exact spin coordinates (not the production solver).
    dets = [d for d in oracle['all_determinants'](n, (electrons+ms)//2, (electrons-ms)//2)
            if oracle['label'](d, orbital) == target]
    spin = oracle['spin_matrix'](dets, n, 'FCIDUMP')
    t = ci['multiplicity'] - 1
    for i, row in enumerate(spin):
        row[i] -= t*(t+2)
    h = oracle['dense_hamiltonian'](dets, n, Q(core), arrays[1], arrays[0])
    energies = oracle['spectrum'](h, oracle['kernel'](spin))
    roots = [r for r in ci['roots'] if codes[r['label']] == target]
    assert len(energies) >= len(roots) > 0
    for exact, root in zip(energies, roots):
        # Ritz residual plus assembly/decimal roundoff at these tiny dimensions.
        assert abs(exact - Q(str(root['energy']['value']))) <= Q(str(root['residual']['value'])) + 128*len(dets)*eps
