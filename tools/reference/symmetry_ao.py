"""M4 B independent AO checks (SYM-EQ-005--009,011,108).

Usage: PROGRAM MODE BITS. Read neutral basis data directly. Evaluate functions
at inverse images, not via production polynomial substitutions. The S oracle
uses Gaussian means and variances; the angular oracle differentiates Legendre
polynomials. Only mpmath and standard Python are used.
"""
import hashlib
import itertools as it
import json
import os
from math import factorial, prod
from pathlib import Path
import subprocess
import sys
import tempfile
from mpmath import mp
from symmetry import matrix, rotation, vector, ELEMENTS
from symmetry_species import gate, parse, plane, trace

ROOT = Path(__file__).resolve().parents[2]
STO = json.loads((ROOT/'modules/basis/data/bse/sto-3g.json').read_text())['elements']


def shell(i, l, contracted=False):
    return dict(atom=i, angular_momentum=l, exponents=['1', '0.25'] if contracted else ['1'],
                coefficients=['1', '-0.125'] if contracted else ['1'])


def run(program, bits, sites, basis, *, limit=10000, directory='.', cutoff=None,
        subgroup=None, error=None):
    numerics = {'scalar_type': {24:'binary32', 53:'binary64', 113:'binary128'}.get(bits, 'mpfr')}
    if bits > 113:
        numerics['precision_bits'] = bits
    if cutoff is not None:
        numerics['thresholds'] = {'overlap_eigenvalue': str(cutoff)}
    doc = {'schema': {'name':'mahoqc-input', 'version':2},
           'system': {'charge':0, 'multiplicity':1+sum(z for z, _ in sites)%2,
                      'geometry': {'unit':'bohr', 'atoms': [
                          {'element':ELEMENTS[z-1], 'position':[str(x) if abs(x)>256*mp.eps else '0' for x in p]}
                          for z, p in sites]}}, 'numerics':numerics,
           'output':{'directory':str(directory), 'prefix':'block', 'inline_limit':limit}}
    if basis is not None:
        doc['basis'] = basis
    if subgroup:
        doc['symmetry'] = {'subgroup':subgroup}
    p = subprocess.run([program, '-'], input=json.dumps(doc), capture_output=True, text=True,
                       env={**os.environ, 'OPENBLAS_NUM_THREADS':'1'})
    assert p.stdout, p.stderr
    out = json.loads(p.stdout, parse_float=str)
    if error:
        assert p.returncode and 'results' not in out and out['error']['location']==error, out.get('error')
        return out
    assert not p.returncode, (bits, out.get('error'), p.stderr)
    assert out['schema']['version']==3 and out['provenance']['scalar_type']['precision_bits']==bits
    assert out['input']['basis']['functions']==basis.get('functions','spherical')
    assert out['results']['orthogonalization']['cutoff']==out['thresholds']['overlap_eigenvalue']
    return out


def array(q, bits):
    k, n = q['shape']
    assert q['unit']=='dimensionless' and len(q['values'])==k*n
    with mp.workprec(bits):
        v = list(map(mp.mpf, q['values']))
    return mp.matrix([v[j:j+k] for j in range(0, k*n, k)]).T


def extract(out, bits):
    results = out['results']
    record = results['basis']
    info = results['orthogonalization']
    sym = results['symmetry']
    c = array(sym['adapted_coefficients'], bits)
    assert (c.rows,c.cols)==(info['ao_count'],info['retained_count'])
    assert info['dropped_count']==c.rows-c.cols
    assert len(info['overlap_eigenvalues'])==c.rows
    assert record[record['function_kinds'][0]+'_function_count']==c.rows
    blocks = sym['blocks']
    offset = 0
    for b in blocks:
        assert offset==b['offset']
        offset += b['dimension']*b['copies']
    assert offset==c.cols
    if isinstance(sym['species'],list):
        assert [(b['species'],b['dimension']) for b in blocks]==[(s['species'],s['dimension']) for s in sym['species']]
    return sym, c


def normalization(l, exponents, coeff):
    # Gaussian radial overlaps of equal-degree, unit-angular-norm functions.
    power = l+mp.mpf(3)/2
    norm = mp.sqrt(mp.fsum(u*v*(2*mp.sqrt(a*b)/(a+b))**power
                           for a,u in zip(exponents,coeff) for b,v in zip(exponents,coeff)))
    return [(a, u*(2*a/mp.pi)**mp.mpf('0.75')*(4*a)**(mp.mpf(l)/2)/
             (norm*mp.sqrt(mp.fac2(2*l-1)))) for a,u in zip(exponents,coeff)]


def functions(out, bits):
    sym = out['results']['symmetry']
    spec = out['input']['basis']
    cart = spec['functions']=='cartesian'
    for i, atom in enumerate(sym['symmetrized_geometry']['atoms']):
        z = ELEMENTS.index(atom['element'])+1
        with mp.workprec(bits):
            pos = vector(atom['position'])
        if spec.get('name'):
            entries = [(l, s['exponents'], u) for s in STO[str(z)]['electron_shells']
                       for l,u in zip(s['angular_momentum'], s['coefficients'])]
        else:
            entries = [(s['angular_momentum'], s['exponents'], s['coefficients'])
                       for s in spec['shells'] if s['atom']==i]
        for l, e, c in entries:
            with mp.workprec(bits):
                a, u = list(map(mp.mpf,e)), list(map(mp.mpf,c))
            radial = normalization(l,a,u)
            labels = ([(x,y,l-x-y) for x in range(l,-1,-1) for y in range(l-x,-1,-1)]
                      if cart else range(l,-l-1,-1))
            for label in labels:
                yield i, pos, l, label, radial


def harmonic(l, m, p):
    # r^l times normalized associated Legendre, removing the Condon sign.
    x,y,z = p
    r = mp.norm(p)
    a = abs(m)
    if not r:
        return mp.mpf(l==0)
    t = z/r
    derivative = mp.fsum((-1)**j*factorial(2*l-2*j)*t**(l-2*j-a)/
                         (2**l*factorial(j)*factorial(l-j)*factorial(l-2*j-a))
                         for j in range((l-a)//2+1))
    power = mp.mpc(x,y)**a
    factor = mp.sqrt(mp.mpf(1+(a!=0))*factorial(l-a)/factorial(l+a))
    return (power.real if m>=0 else power.imag)*r**(l-a)*derivative*factor


def values(funcs, p):
    result = []
    for _, center, l, label, radial in funcs:
        y = p-center
        if isinstance(label,tuple):
            angular = prod(x**k for x,k in zip(y,label))*mp.sqrt(
                mp.fac2(2*l-1)/prod(mp.fac2(2*k-1) for k in label))
        else:
            angular = harmonic(l,label,y)
        result.append(angular*mp.fsum(c*mp.exp(-a*mp.fdot(y,y)) for a,c in radial))
    return mp.matrix(result)


def sp_overlap(funcs):
    def axis(l, label):
        assert l<=1
        return None if not l else label.index(1) if isinstance(label,tuple) else {1:0,0:2,-1:1}[label]
    s = mp.zeros(len(funcs))
    for i, (_,x,l,a,u) in enumerate(funcs):
        for j, (_,y,h,b,v) in enumerate(funcs[:i+1]):
            d = y-x
            r2 = mp.fdot(d,d)
            left, right = axis(l,a), axis(h,b)
            total = 0
            for (f,c),(g,e) in it.product(u,v):
                t = f+g
                mean = (g*d[left]/t if l else 1)*(-f*d[right]/t if h else 1)
                if l and left==right:
                    mean += 1/(2*t)
                total += mean*c*e*mp.exp(-f*g*r2/t)*(mp.pi/t)**mp.mpf('1.5')
            s[i,j] = s[j,i] = total
    return s


def representation(s, x, n, count, bits):
    a = parse(s['members'][0],n,count,bits)[1][x]
    return plane(a[0,0]) if len(s['members'])==2 else a.apply(mp.re)


def expected_action(blocks, models):
    size = sum(b['dimension']*b['copies'] for b in blocks)
    a = mp.zeros(size)
    for b,d in zip(blocks, models):
        n,o = b['copies'],b['offset']
        for i,j in it.product(range(d.rows),repeat=2):
            for r in range(n):
                a[o+i*n+r,o+j*n+r] = d[i,j]
    return a


def nullity(actions, models, tol):
    # Direct generator constraints T W - W D. Eliminate the largest
    # available pivot of each incoming row; one free parameter per copy.
    n,d = actions[0].rows,models[0].rows
    pivots = {}
    for a,z in zip(actions,models):
        for i,j in it.product(range(n),range(d)):
            row = [mp.mpf(0)]*(n*d)
            for k in range(n):
                row[k*d+j] = a[i,k]
            for k in range(d):
                row[i*d+k] -= z[k,j]
            for p,u in pivots.items():
                if row[p]:
                    row = [x-row[p]*v for x,v in zip(row,u)]
            pos = max(range(n*d),key=lambda k:abs(row[k]))
            if abs(row[pos]) > tol:
                pivots[pos] = [v/row[pos] for v in row]
    return n*d-len(pivots)


def metric(c,s,tol):
    defect = mp.norm(c.T*s*c-mp.eye(c.cols))
    assert defect < tol, (defect, tol)
    return defect


def units(actions, models, c, blocks, tol):
    # SYM-EQ-007: all units, independently in the reported orthonormal
    # frame. Pull a rank-one bilinear form back over the entire orbit.
    inverse = c**-1
    retained = [inverse*a*c for a in actions]
    k = c.cols
    seed = mp.matrix([mp.sqrt(i+1) for i in range(k)])
    f = mp.zeros(k)
    for a in retained:
        v = a.T*seed
        f += v*v.T/len(actions)
    complete = mp.zeros(k)
    basis = {}
    for t,b in enumerate(blocks):
        d = b['dimension']
        for i,j in it.product(range(d), repeat=2):
            e = mp.zeros(k)
            for a,z in zip(retained,models):
                e += (d*z[t][i,j]/len(actions))*a
            basis[t,i,j] = e
            if i==j:
                complete += e
            assert mp.norm(e*f-f*e) < tol*mp.norm(f)
    assert mp.norm(complete-mp.eye(k)) < tol
    for (t,i,j), e in basis.items():
        assert mp.norm(e.T-basis[t,j,i]) < tol
        for (u,h,l), other in basis.items():
            assert mp.norm(e*other-(basis[t,i,l] if t==u and j==h else mp.zeros(k))) < tol


def molecular(out, bits, name):
    sym,c = extract(out,bits)
    assert sym['working_group']==name
    funcs = list(functions(out,bits))
    assert c.rows==len(funcs)==c.cols
    # Compare the same working-precision inputs with two independent
    # reference precisions, not unrounded published basis decimals.
    s = sp_overlap(funcs)
    tol = gate(c.rows,bits)
    with mp.workprec(2*mp.prec):
        assert mp.norm(s-sp_overlap(list(functions(out,bits)))) < tol/10
    defect = metric(c,s,tol)
    vals = list(map(mp.mpf,out['results']['orthogonalization']['overlap_eigenvalues']))
    eig = mp.eigsy(s,eigvals_only=True)
    assert max(abs(x-y) for x,y in zip(eig,vals)) < tol*max(eig)
    blocks = sym['blocks']
    desc = sym['working']
    ops = desc['operations']
    n = len(ops)
    center = vector(sym['center']['values'])
    p = mp.matrix([mp.sqrt(2)/3,mp.sqrt(3)/2,-mp.sqrt(5)/4])+center
    v = values(funcs,p)
    actions,models = [],[]
    for x,op in enumerate(ops):
        q = matrix(op['matrix'])
        a = mp.zeros(c.rows)
        for j,(atom,_,l,label,_) in enumerate(funcs):
            for i,(target,_,h,other,_) in enumerate(funcs):
                if target==op['permutation'][atom] and l==h:
                    if l:
                        idx = {1:0,0:2,-1:1}
                        a[i,j] = q[idx[other],idx[label]]
                    elif funcs[j][4]==funcs[i][4]:
                        a[i,j] = 1
        actions.append(a)
        models.append([representation(z,x,n,len(desc['classes']),bits) for z in sym['species']])
        partner = expected_action(blocks,models[-1])
        assert mp.norm(a.T*v-values(funcs,q.T*(p-center)+center)) < tol
        assert mp.norm(a.T*s*a-s) < tol*mp.norm(s)
        assert mp.norm(a*c-c*partner) < tol*mp.norm(c)
    for i,block in enumerate(blocks):
        count = mp.fsum(trace(d[i])*trace(a) for a,d in zip(actions,models))/n
        pair = len(sym['species'][i]['members'])==2
        assert abs(count-block['copies']*(1+pair)) < tol
        gens = desc['generators']
        assert nullity([actions[g] for g in gens],[models[g][i] for g in gens],tol)==block['copies']*(1+pair)
    if name in ('C2v','C3v','Td'):
        units(actions,models,c,blocks,tol)
    if name=='C2v':
        assert blocks[-1]['species']=='R1.4' and blocks[-1]['copies']==4 and any(not b['copies'] for b in blocks)
        # An orthogonal partner exchange passes the metric but not transport.
        broken = c.copy()
        broken[:,0],broken[:,c.cols-1] = c[:,c.cols-1],c[:,0]
        metric(broken,s,tol)
        assert any(mp.norm(a*broken-broken*expected_action(blocks,d))>tol for a,d in zip(actions,models))
        broken[:,0] *= 2
        assert mp.norm(broken.T*s*broken-mp.eye(c.cols))>tol
    if name=='C3':
        assert any(len(z['members'])==2 and b['copies']==2 for z,b in zip(sym['species'],blocks))
        assert any(mp.norm(a*c-c*expected_action(blocks,[z.T for z in d]))>tol for a,d in zip(actions,models))
    print(bits,name,c.rows,'condition',mp.nstr(max(eig)/min(eig),6),'metric/gate',mp.nstr(defect/tol,6),flush=True)


def rings(z,n,r,h,angle=0):
    return [(z,rotation(angle+2*mp.pi*i/n)*mp.matrix([r,0,h])) for i in range(n)]


def molecules(program,bits,large):
    if large:
        cases = [('D6h',rings(6,6,3,0)+rings(1,6,5,0))]
    else:
        cases = [('C2v',[(8,[0,0,0]),(1,[1,0,1]),(1,[-1,0,1])]),
                 ('C3v',[(7,[0,0,1])]+rings(1,3,2,0)),
                 ('Td',[(6,[0,0,0])]+[(1,[x,y,x*y]) for x,y in it.product([-1,1],repeat=2)]),
                 ('C3',rings(1,3,2,-1)+rings(1,3,3,1,mp.pi/9))]
    for name,sites in cases:
        out = run(program,bits,sites,{'name':'sto-3g'})
        assert out['provenance']['data_files'][0]['sha256']==out['results']['basis']['data']['sha256']
        molecular(out,bits,name)


def nonminimal(program, bits, mode):
    benzene = rings(6,6,mp.mpf('2.64'),0)+rings(1,6,mp.mpf('4.70'),0)
    ethylene = [(6,[s*mp.mpf('1.26'),0,0]) for s in (-1,1)] + [
        (1,[s*mp.mpf('2.35'),t*mp.mpf('1.74'),0]) for s,t in it.product((-1,1),repeat=2)]
    # Carbon: 9, 9+d, 9+d functions; H: 2, 2, 5. No dropped modes.
    for kind,d in [('spherical',5),('cartesian',6)]:
        cases = [('6-31g',benzene,'D6h',66)] if mode=='split' else [
            ('6-31g*',benzene,'D6h',66+6*d), ('cc-pvdz',benzene,'D6h',84+6*d),
            ('cc-pvdz',ethylene,'D2h',38+2*d)]
        for name,sites,group,rank in cases:
            print(bits,kind,name,group,rank,flush=True)
            out = run(program,bits,sites,{'name':name,'functions':kind},limit=rank**2)
            sym,c = extract(out,bits)
            assert sym['working_group']==group and c.rows==c.cols==rank
            assert all(mp.isfinite(v) for v in c)


def angular_models(bits):
    # O(3) matrices by interpolation on a generic latitude: distinct
    # Fourier weights, with one sample for each real harmonic.
    angle = mp.sqrt(2)
    q = rotation(angle,1,2)
    r = rotation(mp.sqrt(3),0,2)
    for l in range(7):
        n = 2*l+1
        points = [rotation(2*mp.pi*j/n)*mp.matrix([1,0,mp.sqrt(2)/3]) for j in range(n)]
        def samples(a):
            return mp.matrix([[harmonic(l,m,a.T*p) for m in range(l,-l-1,-1)] for p in points])
        dual = samples(mp.eye(3))**-1
        d = dual*samples(q)
        assert abs(trace(d)-sum(mp.cos(m*angle) for m in range(-l,l+1))) < gate(n,bits)/10
        assert mp.norm(d.T*d-mp.eye(n)) < gate(n,bits)/10
        assert mp.norm(d*dual*samples(r)-dual*samples(q*r)) < gate(n,bits)/10
        assert mp.norm(dual*samples(-q)-(-1)**l*d) < gate(n,bits)/10
    # Exact Gaussian-integer Fourier coefficients scaled by 2. Include
    # both reflection signs; inversion duplicates each with opposite parity.
    entries = []
    for sign in (1,-1):
        entries.append((1,[{0:2},{0:2*sign}]))
    for m in range(1,7):
        for i,j in it.product(range(2),repeat=2):
            entries.append((2,[{a*m: (-1)**(mirror*j)*(1 if i==j else (j-i)*a*1j)
                                  for a in (1,-1)} for mirror in (0,1)]))
    for i,(d,u) in enumerate(entries):
        for j,(_,v) in enumerate(entries):
            assert sum(x.conjugate()*b.get(m,0) for a,b in zip(u,v) for m,x in a.items())*d==8*(i==j)


def continuous(program,bits):
    angular_models(bits)
    # Exact Fourier integration: O(3) normalized measure on even
    # characters keeps constant coefficient minus twice-weight half modes.
    for l,h in it.product(range(7),repeat=2):
        assert sum(2*(i+j==0)-(abs(i+j)==1) for i in range(-l,l+1) for j in range(-h,h+1))==2*(l==h)
    angle = mp.sqrt(2)
    for m in range(1,7):
        j = mp.diag([1,-1])
        a = rotation(m*angle)[:2,:2]
        assert mp.norm(j*a*j-a.T)<gate(2,bits)
        assert mp.norm(a*rotation(m*mp.sqrt(3))[:2,:2]-rotation(m*(angle+mp.sqrt(3)))[:2,:2])<gate(2,bits)
    for kind in ('spherical','cartesian'):
        for l in range(7):
            for line in (False,True):
                sites = [(2,[0,0,0])] if not line else [(2,[0,0,0]),(1,[1,2,3])]
                spec = {'functions':kind,'shells':[shell(0,l,l%2==0)]}
                out = run(program,bits,sites,spec)
                sym,c = extract(out,bits)
                assert sym['species']=={'rule':'axial_frequency' if line else 'harmonic_degree'}
                funcs = list(functions(out,bits))
                tol = gate(c.rows,bits)
                axes = matrix(sym['axes'])
                blocks = sym['blocks']
                p = mp.matrix([mp.sqrt(3)/2, mp.sqrt(2)/3, -mp.sqrt(5)/3])
                original = c.T*values(funcs,p)
                degrees = [l] if kind=='spherical' else list(range(l%2,l+1,2))
                if line:
                    labels = ['sigma+','pi','delta','phi','m4','m5','m6']
                    assert [b['species'] for b in blocks]==labels[:l+1]
                    assert [b['copies'] for b in blocks]==[sum(h>=m for h in degrees) for m in range(l+1)]
                    reflection = mp.diag([1,-1,1])
                    # Uniform quadrature with 2l+1 nodes. Integrate cosine
                    # and sine against both components to recover the rows.
                    projected = mp.zeros(c.cols,1)
                    for mirror in (0,1):
                        for a in [angle]+[2*mp.pi*j/(2*l+1) for j in range(2*l+1)]:
                            q = axes*rotation(a)*reflection**mirror*axes.T
                            moved = c.T*values(funcs,q.T*p)
                            models = [mp.eye(1)]+[(rotation(m*a)*reflection**mirror)[:2,:2] for m in range(1,l+1)]
                            assert mp.norm(moved-expected_action(blocks,models).T*original)<tol*max(1,mp.norm(original))
                            if a!=angle:
                                for m,b in enumerate(blocks):
                                    start,n = b['offset'],b['copies']
                                    for j in range(n):
                                        scale = moved[start+j]*(1+(m!=0))/(2*(2*l+1))
                                        projected[start+j] += scale*mp.cos(m*a)
                                        if m:
                                            projected[start+n+j] += scale*mp.sin(m*a)
                    assert mp.norm(original-projected)<tol*max(1,mp.norm(original))
                else:
                    assert [b['species'] for b in blocks]==['l'+str(h) for h in degrees]
                    assert mp.norm(c.T*values(funcs,-p)-(-1)**l*original)<tol
                    for h,b in zip(degrees,blocks):
                        assert b['copies']==1 and b['dimension']==2*h+1
                        start = b['offset']
                        for y in (p, rotation(angle,1,2)*p):
                            actual = (c.T*values(funcs,y))[start:start+2*h+1,:]
                            reference = mp.matrix([harmonic(h,m,y) for m in range(h,-h-1,-1)])
                            factor = mp.fdot(reference,actual)/mp.fdot(reference,reference)
                            assert abs(factor)>tol and mp.norm(actual-factor*reference)<tol
    # Repeated s and d blocks on a tilted line. Each exchanged shell pair
    # supplies both parities; Cartesian d adds one trace at frequency zero.
    for kind,count in [('spherical',2),('cartesian',3)]:
        spec = {'functions':kind,'shells':[shell(i,l) for i in range(2) for l in (0,2)]}
        sym,_ = extract(run(program,bits,[(1,[-1,-2,-3]),(1,[1,2,3])],spec),bits)
        assert [(b['species'],b['copies']) for b in sym['blocks']] == [
            ('sigma_g+',count),('sigma_u+',count),('pi_g',1),('pi_u',1),('delta_g',1),('delta_u',1)]
    for l in (1,2,4):
        spec = {'shells':[shell(i,l) for i in range(2)]}
        out = run(program,bits,[(1,[-1,-2,-3]),(1,[1,2,3])],spec)
        sym,c = extract(out,bits)
        assert sym['working_group']=='Dinfh'
        labels = [s+'_'+p+('+' if s=='sigma' else '') for s in ['sigma','pi','delta','phi','m4'][:l+1] for p in 'gu']
        assert [b['species'] for b in sym['blocks']]==labels
        for j in range(2*l+1):
            for b in sym['blocks']:
                parity = 1 if '_g' in b['species'] else -1
                for i in range(b['offset'],b['offset']+b['dimension']):
                    assert abs(c[j,i]-parity*(-1)**l*c[j+2*l+1,i]) < gate(c.rows,bits)


def high_shells(program,bits):
    # A tilted mirror and a threefold turn mix powers on all three axes.
    frame = rotation(mp.sqrt(2),0,2)*rotation(1,1,2)
    sites = [(7,frame*mp.matrix([0,0,1]))]+[(z,frame*p) for z,p in rings(1,3,2,0)]
    for kind,l,contracted in it.product(('cartesian','spherical'),range(7),(False,True)):
        spec = {'functions':kind,'shells':[shell(0,l,contracted)]}
        out = run(program,bits,sites,spec)
        sym,c = extract(out,bits)
        assert sym['working_group']=='C3v'
        funcs = list(functions(out,bits))
        origin = vector(sym['center']['values'])
        desc = sym['working']
        p = mp.matrix([mp.sqrt(3)/2, -mp.sqrt(2)/3, mp.sqrt(5)/3])
        v = c.T*values(funcs,p)
        for i,op in enumerate(desc['operations']):
            q = matrix(op['matrix'])
            ref = values(funcs,origin+q.T*(p-origin))
            with mp.workprec(2*mp.prec):
                assert mp.norm(ref-values(list(functions(out,bits)),origin+q.T*(p-origin))) < gate(c.rows,bits)/10
            models = [representation(s,i,6,len(desc['classes']),bits) for s in sym['species']]
            partner = expected_action(sym['blocks'],models)
            assert mp.norm(c.T*ref-partner.T*v) < gate(max(c.rows,6),bits)*max(1,mp.norm(v))


def boundary(program,bits):
    sites = [(1,[-1,0,0]),(1,[1,0,0])]
    spec = {'shells':[shell(0,0),shell(1,0)]}
    with tempfile.TemporaryDirectory(dir='.') as temporary:
        directory = os.path.relpath(temporary)
        a = run(program,bits,sites,spec,limit=4,directory=directory)
        b = run(program,bits,sites,spec,limit=4,directory=directory)
        assert a['results']==b['results']
        assert 'values' in a['results']['symmetry']['adapted_coefficients']
        out = run(program,bits,sites,spec,limit=3,directory=directory)
        desc = out['results']['symmetry']['adapted_coefficients']
        assert desc['file'].startswith('block.adapted_coefficients.')
        assert hashlib.sha256((Path(directory)/desc['file']).read_bytes()).hexdigest()==desc['sha256']
    run(program,bits,sites,None,cutoff='1',error='numerics.thresholds.overlap_eigenvalue')
    run(program,bits,sites,dict(spec,functions='both'),error='basis.functions')
    run(program,bits,sites,spec,cutoff='2',error='basis')
    spec['shells'][1]['exponents'] = ['2']
    run(program,bits,sites,spec,error='basis')
    out = run(program,bits,sites,spec,subgroup='C1')
    assert out['results']['symmetry']['working_group']=='C1'
    # Only overlap should be allocated: 252 AOs would require over 15 GiB
    # even at binary32 for an ERI tensor. All identical radial copies drop.
    if bits==24:
        out = run(program,bits,[(2,[0,0,0])],{'functions':'cartesian','shells':[shell(0,6)]*9})
        assert out['warnings'] and out['results']['orthogonalization']['retained_count']==28


if __name__=='__main__':
    program, mode, bits = sys.argv[1],sys.argv[2],int(sys.argv[3])
    mp.prec = 2*bits+100
    if mode in ('split','polarized'):
        nonminimal(program,bits,mode)
    elif mode=='shells':
        high_shells(program,bits)
    elif mode=='continuous':
        continuous(program,bits)
    elif mode=='boundary':
        boundary(program,bits)
    else:
        molecules(program,bits,mode=='benzene')
