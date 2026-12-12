"""M4 B: independent geometric models and regular-module certificates.

Run with PROGRAM MODE BITS (small, poly, axial, all). No class eigensolve
or right-permutation splitting. SYM-EQ-003/004/005,103/104/110.
"""
import itertools as it
import sys
from collections import Counter
from math import prod
from mpmath import mp
from symmetry import fixtures, key, job, matrix, rotation


def gate(q, bits):
    x = q * mp.power(2, 1-bits)
    return 32*x/(1-x)


def scalar(z):
    return mp.matrix([[z]])


def plane(z):
    return mp.matrix([[z.real, -z.imag], [z.imag, z.real]])


def transverse(group):
    """Generate the axial models by inducing the weights of a cyclic axis."""
    turns = [q for q in group if mp.det(q[:2, :2]) > 0]
    mirrors = [q for q in group if mp.det(q[:2, :2]) < 0]
    # Possibly an independent horizontal sign, or a single improper step.
    def angle(q):
        return int(mp.nint(len(group)*mp.atan2(q[1, 0], q[0, 0])/(2*mp.pi))) % len(group)
    angles = sorted(set(map(angle, turns)))
    h = len(turns)//len(angles)
    step = next(q for q in turns if angle(q) == angles[1 % len(angles)]
                and (h == 1 or q[2, 2] > 0))
    mirror = mirrors[0] if mirrors else mp.eye(3)
    n = len(turns)//h
    words = {}
    for i, j, k in it.product(range(n), range(1+bool(mirrors)), range(h)):
        words[key(step**i * mirror**j * mp.diag([1, 1, (-1)**k]))] = i, j, k
    assert len(words) == len(group)
    for m in range(n//2+1 if mirrors else n):
        paired = mirrors and 2*m % n != 0
        for b, c in it.product(range(2 if mirrors and not paired else 1), range(h)):
            model = []
            for q in group:
                i, j, k = words[key(q)]
                z = mp.expjpi(mp.mpf(2*m*i)/n)*(-1)**(b*j+c*k)
                model.append(plane(z)*mp.diag([1, (-1)**j]) if paired else scalar(z))
            yield model


def standard(perms):
    """Permutation module minus the constant direction, orthonormal contrasts."""
    n = len(perms[0])
    u = mp.matrix(n, n-1)
    for j in range(n-1):
        v = mp.matrix([1]*(j+1)+[-j-1]+[0]*(n-j-2))
        u[:, j] = v/mp.norm(v)
    for p in perms:
        permuted = mp.matrix(n, n-1)
        for i, t in enumerate(p):
            permuted[t, :] = u[i, :]
        yield u.T*permuted


def polyhedral(name, group):
    """Models from the geometry proof, not tabulated traces."""
    proper = [q*mp.sign(mp.det(q)) for q in group]
    models = [[scalar(1) for q in proper], proper]
    if name in ('T', 'Th'):
        # Quotient by diagonal half turns acts cyclically on axis lines.
        for sign in (-1, 1):
            models.append([scalar(mp.expjpi(mp.mpf(2*sign)*next(
                i for i in range(3) if abs(q[i, 0]) > mp.mpf('0.5'))/3)) for q in proper])
    elif name in ('O', 'Oh', 'Td'):
        perms = [tuple(max(range(3), key=lambda i: abs(q[i, j])) for j in range(3))
                 for q in proper]
        signs = [prod(1 if p[i] < p[j] else -1 for i, j in it.combinations(range(3), 2))
                 for p in perms]
        models.extend([[scalar(s) for s in signs], [q*s for q, s in zip(proper, signs)],
                       list(standard(perms))])
    else:
        # Golden field conjugation on entries 0, +/-1, +/-1/2, +/-phi/2,
        # +/-1/(2 phi); independently build the five cosets of tetrahedral T.
        def conjugate(x):
            if abs(x) < mp.mpf('0.25') or abs(2*x-mp.nint(2*x)) < mp.sqrt(mp.eps):
                return x
            return -1/(4*x)
        models.append([q.apply(conjugate) for q in proper])
        t = [q for q in group if mp.det(q) > 0 and all(abs(x-mp.nint(x)) < mp.sqrt(mp.eps) for x in q)
             and prod(mp.fsum(q[i, :]) for i in range(3)) > 0]
        assert len(t) == 12
        coset, reps = {}, []
        for q in proper:
            if key(q) not in coset:
                coset.update({key(q*h): len(reps) for h in t})
                reps.append(q)
        assert len(reps) == 5
        models.append(list(standard([[coset[key(q*r)] for r in reps] for q in proper])))
        tensors = [mp.diag([1, -1, 0]), mp.diag([1, 1, -2])]
        for i, j in it.combinations(range(3), 2):
            a = mp.zeros(3)
            a[i, j] = a[j, i] = 1
            tensors.append(a)
        tensors = [a/mp.norm(a) for a in tensors]
        models.append([mp.matrix([[mp.fdot(a, q*b*q.T) for b in tensors] for a in tensors])
                       for q in proper])
    for model in models:
        yield model
        if name.endswith('h'):
            yield [mp.sign(mp.det(q))*a for a, q in zip(model, group)]


def trace(a):
    return mp.fsum(a[i, i] for i in range(a.rows))


def unpack(q, shape, bits):
    assert q['shape'] == shape and q['unit'] == 'dimensionless' and q['complex'] is True
    assert len(q['values']) == prod(shape)
    with mp.workprec(bits):
        return [mp.mpc(x, y) for x, y in q['values']]


def parse(member, n, k, bits):
    d = member['degree']
    chi = unpack(member['characters'], [k], bits)
    data = unpack(member['matrices'], [d, d, n], bits)
    return chi, [mp.matrix([data[i:i+d] for i in range(j, j+d*d, d)]).T
                 for j in range(0, len(data), d*d)]


def algebra(group, descriptor):
    n = len(group)
    index = {key(q): i for i, q in enumerate(group)}
    table = [[index[key(q*r)] for r in group] for q in group]
    inv = [row.index(0) for row in table]
    reached = [0]
    for x in reached:
        for g in descriptor['generators']:
            if table[g][x] not in reached:
                reached.append(table[g][x])
    assert len(reached) == n and table[0] == list(range(n))
    for x, y in it.product(range(n), repeat=2):
        assert table[table[x][y]] == [table[x][z] for z in table[y]]
    classes = descriptor['classes']
    which = [None]*n
    for c, members in enumerate(classes):
        a = members[0]
        assert which.index(None) == a
        assert members == sorted({table[table[x][a]][inv[x]] for x in reached})
        assert len(members)*sum(table[x][a] == table[a][x] for x in reached) == n
        for x in members:
            which[x] = c
    assert None not in which
    counts = {}
    for i, j in it.product(range(len(classes)), repeat=2):
        sums = Counter(table[x][y] for x in classes[i] for y in classes[j])
        mult = {which[x]: v for x, v in sums.items()}
        assert all(sums[x] == v for c, v in mult.items() for x in classes[c])
        counts[i, j] = mult
    return table, inv, which, counts


def products(model, table, bits):
    # All products in exact integer arithmetic on a finer grid than the
    # input. Conversion error < 2^(-2p-32) per component, below gate/10.
    d = model[0].rows
    unit = 1 << (2*bits+32)
    bound = int(mp.floor(gate(d, bits)*unit**2))**2
    worst = 0
    data = [[int(mp.nint(z.real*unit)) for z in a] for a in model]
    if d == 1:
        imag = [int(mp.nint(a[0, 0].imag*unit)) for a in model]
        for x, row in enumerate(table):
            u, v = data[x][0], imag[x]
            for y, z in enumerate(row):
                a, b = data[y][0], imag[y]
                worst = max(worst, (u*a-v*b-unit*data[z][0])**2+(u*b+v*a-unit*imag[z])**2)
    else:
        assert all(not z.imag for a in model for z in a)
        for x, row in enumerate(table):
            left = data[x]
            for y, z in enumerate(row):
                right, want = data[y], data[z]
                worst = max(worst, sum((sum(left[i*d+k]*right[k*d+j] for k in range(d))-unit*want[i*d+j])**2
                                       for i in range(d) for j in range(d)))
    assert worst <= bound
    return mp.sqrt(worst)/unit**2


def negative_product(bits):
    # C2 scalar: the nonidentity square misses one by about 1.5 degree gates.
    z = 1+3*gate(1,bits)/4
    assert gate(1,bits) < z*z-1 < gate(2,bits)
    try:
        products([mp.eye(1),mp.matrix([[z]])], [[0,1],[1,0]], bits)
    except AssertionError:
        return
    raise AssertionError('Accepted product outside the degree gate')


def certify(result, group, bits):
    desc = result['working']
    n = len(group)
    tol = gate(n, bits)
    classes = desc['classes']
    k = len(classes)
    table, inv, which, counts = algebra(group, desc)
    name = result['working_group']
    geometric = polyhedral(name, group) if name[0] in 'TOI' else transverse(group)
    expected = [[trace(m[c[0]]) for c in classes] for m in geometric]
    rows, coefficients = [], []
    worst = mp.mpf(0)
    for species in result['species']:
        members = species['members']
        d = members[0]['degree']
        assert species['dimension'] == len(members)*d
        if len(members) == 2:
            assert d == 1 and species['species'] == 'E('+','.join(a['label'] for a in members)+')'
            x, y = [parse(a, n, k, bits)[0] for a in members]
            assert max(abs(a-b.conjugate()) for a, b in zip(x, y)) < tol
            assert abs(sum(len(c)*trace(plane(a))**2 for a, c in zip(x, classes))/n-2) < 2*tol
            for z in x:
                v = mp.mpc(3, -2)*z
                assert mp.norm(plane(z)*mp.matrix([3, -2])-mp.matrix([v.real, v.imag])) < tol
        else:
            assert species['species'] == members[0]['label']
        for member in members:
            chi, model = parse(member, n, k, bits)
            hit = [i for i, signature in enumerate(expected)
                   if max(abs(a-b) for a, b in zip(chi, signature)) < d*tol]
            assert len(hit) == 1, (name, chi)
            expected.pop(hit[0])
            rows.append((d, chi, member['label']))
            matrix_tol = gate(d, bits)
            assert mp.norm(model[0]-mp.eye(d)) <= matrix_tol and abs(chi[0]-d) < d*tol
            worst = max(worst, products(model, table, bits)/matrix_tol)
            for g, a in enumerate(model):
                assert mp.norm(a.H*a-mp.eye(d)) <= matrix_tol
                assert mp.norm(a.H-model[inv[g]]) <= matrix_tol
                assert abs(trace(a)-chi[which[g]]) < d*tol
                assert abs(chi[which[inv[g]]]-chi[which[g]].conjugate()) < d*tol
            assert abs(sum(chi[which[row[i]]] for i, row in enumerate(table))/n-(len(members)==1)) < tol
            central = [len(c)*z/d for c, z in zip(classes, chi)]
            for c, value in zip(classes, central):
                assert mp.norm(sum((model[g] for g in c), mp.zeros(d))-value*mp.eye(d)) < len(c)*tol
            for (i, j), mult in counts.items():
                defect = central[i]*central[j]-sum(v*central[c] for c, v in mult.items())
                assert abs(defect) <= 3*len(classes[i])*len(classes[j])*tol
            # Eliminate rows of L_g W = W D_g along a generator spanning
            # tree. W[0] (d free entries) fixes every other row. Check
            # non-tree edges, then all d^2 image columns by their Gram.
            solutions = {0: mp.eye(d)}
            queue = [0]
            for x in queue:
                for g in desc['generators']:
                    y = table[g][x]
                    block = solutions[x]*model[g].H
                    if y not in solutions:
                        queue.append(y)
                        solutions[y] = block
                    assert mp.norm(solutions[y]-block) <= len(queue)*tol
            for i, j in it.product(range(d), repeat=2):
                coefficients.append(([solutions[x][i, j] for x in range(n)],
                                     [a[j, i].conjugate() for a in model], d))
    print('max product / degree gate', mp.nstr(worst, 6), flush=True)
    assert not expected and len(rows) == k and len(coefficients) == n
    # Both the independently eliminated ranges and the reported coefficients.
    for i, (a, b, d) in enumerate(coefficients):
        for j, (c, f, _) in enumerate(coefficients[:i+1]):
            target = mp.mpf(i == j)/d
            assert abs(mp.fdot(a, c, conjugate=True)/n-target) < n*tol
            assert abs(mp.fdot(b, f, conjugate=True)/n-target) < tol
    assert sum(all(abs(x-1)<tol for x in v) for _, v, _ in rows) == 1
    for i, (d, a, _) in enumerate(rows):
        for j, (_, b, _) in enumerate(rows):
            assert abs(sum(len(c)*x.conjugate()*y for c, x, y in zip(classes, a, b))/n-(i==j)) < tol
        assert abs(sum(r*v[i] for r, v, _ in rows)/n-(i==0)) < tol
        for j in range(k):
            assert abs(sum(v[i].conjugate()*v[j] for _, v, _ in rows)*len(classes[i])/n-(i==j)) < tol
    for d in set(r for r, _, _ in rows):
        ordered = sorted((int(label.split('.')[1]), chi) for r, chi, label in rows if r == d)
        assert [i for i, _ in ordered] == list(range(1, len(ordered)+1))
        for (_, u), (_, v) in zip(ordered, ordered[1:]):
            assert next(t for a, b in zip(u, v) for t in ((b-a).real, (b-a).imag) if abs(t)>2*d*tol)>0


def coupled():
    turn = mp.matrix([[0, -1], [1, 0]])
    h = 2*mp.eye(4)
    h[:2, 2:], h[2:, :2] = -turn, turn
    delta = h-2*mp.eye(4)
    assert delta**2 == mp.eye(4) and trace(delta) == 0
    z = mp.expjpi(mp.mpf(2)/3)
    a = mp.eye(4)*z.real
    a[:2, 2:], a[2:, :2] = -mp.eye(2)*z.imag, mp.eye(2)*z.imag
    assert mp.norm(h*a-a*h) < 32*mp.eps


def main(program, mode, bits):
    mp.prec = 2*bits+100
    coupled()
    negative_product(bits)
    for name, group, seeds in fixtures('all' if mode in ('all', 'axial') else 'poly' if mode == 'poly' else 'basic'):
        if mode == 'axial' and name != 'D31h':
            continue
        sites = [(z, y) for z, x in enumerate(seeds, 1) for y in {key(q*x):q*x for q in group}.values()]
        clean = [(z, [0 if abs(v)<256*mp.eps else v for v in x]) for z, x in sites]
        result = job(program, bits, clean)
        assert name == result['working_group']
        # Match the independently generated matrices, then use only their
        # products. Coordinate noise is bounded by the frame and site gates.
        oracle = []
        for op in result['working']['operations']:
            q = matrix(op['matrix'])
            a = min(group, key=lambda m: mp.norm(q-m))
            assert mp.norm(q-a) < gate(max(3, len(group)), bits)
            oracle.append(a)
        assert len(set(map(key, oracle))) == len(group)
        print(bits, name, len(group), flush=True)
        certify(result, oracle, bits)


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]))
