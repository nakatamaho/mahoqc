"""Independent M4 A geometry certificates and calibration (no QC packages).

SYM-EQ-001/002 and SYM-EQ-101: use generating isometries, Gram matching
and constrained least squares, never a permutation-averaged row projector.
Run: python3 tools/reference/symmetry.py PROGRAM MODE BITS
"""
import itertools as it
import json
import os
import subprocess
import sys
from mpmath import mp


ELEMENTS = ['H', 'He', 'Li', 'Be', 'B', 'C', 'N', 'O']


def job(program, bits, sites, t=None, controls=None, failure=None):
    numerics = {'scalar_type': {24: 'binary32', 53: 'binary64', 113: 'binary128'}.get(bits, 'mpfr')}
    if bits > 113:
        numerics['precision_bits'] = bits
    if t is not None:
        numerics['thresholds'] = {'symmetry_distance': str(t)}
    doc = {'schema': {'name': 'mahoqc-input', 'version': 2},
           'system': {'charge': 0, 'multiplicity': 1 + sum(z for z, _ in sites) % 2,
                      'geometry': {'unit': 'bohr', 'atoms': [
                          {'element': ELEMENTS[z-1], 'position': list(map(str, x))} for z, x in sites]}},
           'numerics': numerics}
    if controls is not None:
        doc['symmetry'] = controls
    p = subprocess.run([program, '-'], input=json.dumps(doc), capture_output=True, text=True,
                       env={**os.environ, 'OPENBLAS_NUM_THREADS': '1'})
    assert p.stdout, p.stderr
    output = json.loads(p.stdout, parse_float=str)
    assert output['schema'] == {'name': 'mahoqc-output', 'version': 3}
    if failure:
        assert p.returncode and failure in str(output.get('error')), (failure, output.get('error'))
        assert 'results' not in output
        return output['error']
    assert not p.returncode, (bits, output.get('error'), p.stderr)
    assert output['input']['schema'] == doc['schema']
    assert output['provenance']['scalar_type']['precision_bits'] == bits
    assert output['provenance']['program'] == 'mahoqc-symmetry'
    result = output['results']['symmetry']
    result['limits'] = output['thresholds']
    return result


def matrix(q):
    v = list(map(mp.mpf, q['values']))
    return mp.matrix([v[i:i+3] for i in range(0, 9, 3)]).T


def vector(v):
    return mp.matrix(list(map(mp.mpf, v)))


def coords(result):
    return [vector(a['position']) for a in result['symmetrized_geometry']['atoms']]


def rotation(angle, i=0, j=1):
    r = mp.eye(3)
    r[i,i] = r[j,j] = mp.cos(angle)
    r[j,i], r[i,j] = mp.sin(angle), -mp.sin(angle)
    return r


def key(x):
    # Hash at half the reference precision, far finer than fixture separations.
    return tuple(int(mp.nint(a * mp.power(2, mp.prec//2))) for a in x)


def close(gens):
    queue = [mp.eye(3)]
    seen = {key(queue[0])}
    for a in queue:
        for b in gens:
            q = a*b
            if key(q) not in seen:
                seen.add(key(q))
                queue.append(q)
    return queue


def isometries(sites):
    """Independent full stabilizer by oriented spanning frames (both plane lifts)."""
    origin = sum(x for _, x in sites) / len(sites)
    y = [x-origin for _, x in sites]
    tol = mp.sqrt(mp.eps)
    basis = []
    for j, x in enumerate(y):
        if mp.norm(x) < tol:
            continue
        cols = mp.matrix([list(y[i]) for i in basis+[j]])
        if abs(mp.det(cols*cols.T)) > tol:
            basis.append(j)
        if len(basis) == 3:
            break
    assert len(basis) >= 2
    def frame(indices):
        rows = [list(y[i]) for i in indices]
        if len(rows) == 2:
            a,b = rows
            rows.append([a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3)])
        return mp.matrix(rows).T
    inverse = frame(basis)**-1
    cloud = {(z,key(x)) for (z,_),x in zip(sites,y)}
    candidates = [[j for j,x in enumerate(y) if sites[i][0] == sites[j][0]
                   and abs(mp.norm(y[i])-mp.norm(x)) < tol] for i in basis]
    def extend(image):
        if len(image) == len(basis):
            f = frame(image)
            for sign in ([1,-1] if len(image) == 2 else [1]):
                q = f*mp.diag([1,1,sign])*inverse
                if all((z,key(q*x)) in cloud for (z,_),x in zip(sites,y)):
                    yield q
            return
        i = basis[len(image)]
        for j in candidates[len(image)]:
            if all(abs(mp.fdot(y[i],y[k])-mp.fdot(y[j],y[l])) < tol for k,l in zip(basis,image)):
                yield from extend(image+[j])
    return list(extend([]))


def poly(name):
    signs = list(it.product([-1,1], repeat=3))
    if name[0] == 'T':
        vertices = [mp.matrix([a,b,c]) for a,b,c in signs if a*b*c == 1]
    elif name[0] == 'O':
        vertices = [s*mp.eye(3)[:,i] for s in [-1,1] for i in range(3)]
    else:
        phi = (1+mp.sqrt(5))/2
        vertices = [mp.matrix(x[i:]+x[:i]) for a,b in it.product([-1,1],repeat=2)
                    for x in [[0,a,b*phi]] for i in range(3)]
    full = isometries([(1,x) for x in vertices])
    proper = [q for q in full if mp.det(q)>0]
    if name == 'Th':
        return proper+[-q for q in proper], [mp.matrix([1,2,3])]
    if len(name)==1:
        return proper, [mp.matrix([1,2,4])]
    return full, [vertices[0]]


def fixtures(mode):
    h,v,d = (mp.diag(s) for s in ([1,1,-1],[1,-1,1],[1,-1,-1]))
    if mode in ('basic','all'):
        for name,gens in [('C1',[]), ('Cs',[v]), ('Ci',[-mp.eye(3)])]:
            yield name,close(gens),[mp.matrix(x) for x in [[1,2,3],[2,-1,1],[4,2,1],[-1,1,2]]]
    if mode in ('poly','all'):
        for name in ['T','Td','Th','O','Oh','I','Ih']:
            yield name,*poly(name)
    orders = {'basic':[3], 'all':[2,3,4,5,6,7,12,31], 'poly':[]}[mode]
    for n in orders:
        r = rotation(2*mp.pi/n)
        s = rotation(mp.pi/n)*h
        a,b = mp.matrix([1,0,1]),mp.matrix([2,mp.mpf('0.37'),-1])
        ring = mp.matrix([1,0,0])
        for name,gens,seeds in [
                (f'C{n}',[r],[a,b]), (f'C{n}v',[r,v],[ring,mp.matrix([0,0,1])]),
                (f'C{n}h',[r,h],[ring,b]),(f'S{2*n}',[s],[a,b]),
                (f'D{n}',[r,d],[b]),(f'D{n}h',[r,d,h],[ring] if n>2 else [a]),
                (f'D{n}d',[s,d],[rotation(-mp.pi/(2*n))*a])]:
            if n==2 and name=='D2h':
                seeds=[mp.matrix([2,0,1])]
            yield name, close(gens),seeds


def certify(result, sites, ops, bits, noise):
    data = result['detected']
    got = data['operations']
    assert len(got)==len(ops)
    assert sorted(it.chain.from_iterable(data['classes']))==list(range(len(got)))
    axes = matrix(result['axes'])
    e = mp.power(2,1-bits)
    # Product gates at q=3; allow two matrix conversions and propagation
    # of the imposed input perturbation through a fitted frame.
    gate = 96*e/(1-3*e)
    assert abs(mp.det(axes)-1)<gate and mp.norm(axes.T*axes-mp.eye(3))<gate
    projected = coords(result)
    center = vector(result['center']['values'])
    radius = max(mp.norm(x-center) for x in projected)
    tol = 32*e*max(len(sites),len(ops),3)*radius+mp.mpf(result['limits']['symmetry_arithmetic'])
    assert mp.norm(sum(projected)/len(sites)-center)<tol
    p0 = sum(x for _,x in sites)/len(sites)
    lookup = {(z,key(x-p0)):i for i,(z,x) in enumerate(sites)}
    expected = {}
    for q in ops:
        perm = tuple(lookup[z,key(q*(x-p0))] for z,x in sites)
        expected[perm,mp.sign(mp.det(q))]=q
    elements=[]
    for item in got:
        q = matrix(item['matrix'])
        p = item['permutation']
        assert mp.norm(q.T*q-mp.eye(3))<gate
        elements.append((tuple(p),int(mp.sign(mp.det(q)))))
        oracle = expected.pop(elements[-1])
        assert mp.norm(oracle-q) < gate+32*noise, (oracle,q)
        assert max(mp.norm(q*(x-center)+center-projected[p[i]]) for i,x in enumerate(projected))<tol
    assert not expected
    # A site permutation and determinant sign uniquely identify a lift.
    # Reconstruct the Cayley table without the program's operation indices.
    index={element:i for i,element in enumerate(elements)}
    assert elements[0]==(tuple(range(len(sites))),1)
    table=[[index[tuple(p[j] for j in r),a*b] for r,b in elements] for p,a in elements]
    inverses=[row.index(0) for row in table]
    reached=[0]
    for i in reached:
        for j in data['generators']:
            if table[i][j] not in reached:
                reached.append(table[i][j])
    assert len(reached)==len(got)
    for members in data['classes']:
        assert sorted({table[table[i][members[0]]][inverses[i]] for i in reached})==members


def continuous(program,bits):
    e=mp.power(2,1-bits)
    gate=96*e/(1-3*e)
    atom=job(program,bits,[(2,[1,2,3])])
    assert atom['detected_group']=='O(3)' and matrix(atom['axes'])==mp.eye(3)
    assert coords(atom)==[mp.matrix([1,2,3])]
    for moved in (False,True):
        f=rotation(mp.sqrt(3))*rotation(1,0,2) if moved else mp.eye(3)
        shift=mp.matrix([1,-1,1]) if moved else mp.zeros(3,1)
        noise=e**mp.mpf('0.75') if moved else 0
        for end in (1,3):
            sites=[(z,shift+f*mp.matrix([noise*(i==0),0,i]))
                   for i,z in zip([-1,0,1],[1,2,end])]
            result=job(program,bits,sites)
            assert result['detected_group']==('Dinfh' if end==1 else 'Cinfv')
            assert result['detected']['reversal']==([2,1,0] if end==1 else None)
            projected=coords(result)
            # Transverse noise is even in axial coordinate, so the least
            # squares axis is unchanged and only the mean noise survives.
            for i,x in enumerate(projected):
                assert mp.norm(x-shift-f*mp.matrix([noise/3,0,i-1]))<gate
            out=job(program,bits,sites,controls={'point_group':'Cinfv'})
            assert out['detected_group']==result['detected_group']


def families(program,bits,mode):
    if mode!='poly':
        continuous(program,bits)
    for name,group,seeds in fixtures(mode):
        print(bits,name,len(group),flush=True)
        sites=[]
        for z,x in enumerate(seeds,1):
            sites.extend((z,y) for y in {key(q*x):q*x for q in group}.values())
        assert {key(q) for q in isometries(sites)}=={key(q) for q in group},name
        for moved in (False,True):
            f = rotation(mp.sqrt(2))*rotation(1,1,2)*mp.diag([1,1,-1]) if moved else mp.eye(3)
            origin = mp.matrix([1,-1,1]) if moved else mp.zeros(3,1)
            exact = [(z,f*x+origin) for z,x in (reversed(sites) if moved else sites)]
            noise = mp.power(2,mp.mpf(3)*(1-bits)/4) if moved else 0
            # Products of up to 124 generators leave reference roundoff at
            # exact coordinate zeros (e.g. cos(pi/2) in S4). Do not serialize
            # those residues as nonzero sub-range binary32 inputs. This floor
            # is at oracle precision, far below the imposed site noise.
            actual = []
            for i,(z,x) in enumerate(exact):
                clean = mp.matrix([0 if abs(v)<256*mp.eps else v for v in x])
                actual.append((z,clean+mp.matrix([noise*(i==0),noise*(z==2),0])))
            result = job(program,bits,actual)
            assert result['detected_group']==name,(name,result['detected_group'])
            certify(result,exact,[f*q*f.T for q in group],bits,noise)


def calibration(program,bits):
    e = mp.power(2,1-bits)
    relative = 16*e**mp.mpf('0.75')
    def check(label,points,want,t=None,distinct=False):
        sites = [(i+1 if distinct else 1,mp.matrix(x)) for i,x in enumerate(points)]
        failure = want if ' ' in want else None
        result=job(program,bits,sites,t,failure=failure)
        if failure:
            print(bits,label,'refused',failure,flush=True)
            return
        assert result['detected_group']==want,(label,want,result['detected_group'])
        # Reparse the decimal data at the production precision. Shortest
        # binary output decimals are not the exact binary numbers either.
        decimal_sites=[(z,list(map(str,x))) for z,x in sites]
        with mp.workprec(bits):
            rounded=[(z,vector(x)) for z,x in decimal_sites]
            out=coords(result)
            origin=vector(result['center']['values'])
            ops=result['detected']['operations']
            qms=[(matrix(op['matrix']),op['permutation']) for op in ops]
        sites=rounded
        limit=mp.mpf(result['limits']['symmetry_distance'])
        guard=mp.mpf(result['limits']['symmetry_arithmetic'])
        radius=max(mp.norm(x-origin) for _,x in sites)
        assert abs(limit-(t if t is not None else relative*radius))<guard
        def measure():
            worst=max(mp.norm(q*(x-origin)+origin-sites[p[i]][1]) for q,p in qms for i,(_,x) in enumerate(sites))
            shift=max(mp.norm(x-y) for (_,x),y in zip(sites,out))
            return worst,shift
        coarse=measure()
        with mp.workprec(2*mp.prec):
            worst,shift=measure()
            assert max(abs(a-b) for a,b in zip(coarse,(worst,shift)))<guard/10
        assert abs(shift-mp.mpf(result['max_displacement']['value']))<guard
        scale=max(radius,max(mp.norm(x) for _,x in sites))
        expected=8*(1+(len(sites)-1).bit_length())*e*scale
        assert abs(guard-expected)<96*e*expected and guard<limit/4
        assert worst < 2*limit-guard and shift < limit-guard
        assert max(mp.norm(q*(x-origin)+origin-out[p[i]]) for q,p in qms for i,x in enumerate(out))<guard+32*max(len(sites),len(ops))*e*radius
        if label.startswith('rect'):
            assert len(ops)==16 and abs(shift-mp.mpf('0.6')*mp.sqrt(2)*limit)<guard
            assert abs(worst-mp.mpf('1.2')*mp.sqrt(2)*limit)<guard
            assert max(abs(abs(x[j])-1) for x in out for j in (0,1))<guard
        print(bits,label,want,*[mp.nstr(x,6) for x in (guard/limit,shift/limit,worst/limit)],flush=True)
    for i,t in enumerate([mp.mpf('0.001'),relative*mp.sqrt(2)]):
        d=t*mp.mpf('0.6')
        check('rect'+str(i),[[a*(1+d),b*(1-d),0] for a,b in it.product([-1,1],repeat=2)],'D4h',t)
    for i,t in enumerate([mp.mpf('1e-5'),relative]):
        check('hex'+str(i),[[mp.cos(k*mp.pi/3),mp.sin(k*mp.pi/3),10*t*(k==0)] for k in range(6)],
              'Insufficient resolution' if bits==24 and i==0 else 'Cs',t)
    cloud=[[1,0,0],[-1,0,0],[0,1,0],[0,-1,0]]+list(it.product([mp.mpf('0.5'),-mp.mpf('0.5')],repeat=3))
    translated=[[x+5,y,z] for x,y,z in cloud]
    check('centered',cloud,'D4h')
    check('translated',translated,'Insufficient resolution' if bits==24 else 'D4h')
    check('translatedOverride',translated,'D4h',mp.mpf('0.001'))
    check('translatedScaled',translated,'D4h',relative*2)
    for label,height,t in [('exact',mp.sqrt(3),None),('rounded',mp.mpf('1.73205081'),None),('override',mp.mpf('1.73205081'),mp.mpf('0.001')),('scaled',mp.mpf('1.73205081'),max(2*relative,mp.mpf('1e-8')))]:
        check(label,[[-1,0,0],[1,0,0],[0,height,0]],'C2v' if label=='rounded' and bits>24 else 'D3h',t)
    for i,t in enumerate([mp.mpf('0.001'),max(mp.mpf('0.002') if bits==24 else 0,relative*8)]):
        for factor,want in [('0.6','Cs'),('1','Unresolved least-squares rank'),('1.2','C1')]:
            d=t*mp.mpf(factor)/3
            f=rotation(1)*rotation(2,1,2) if i else mp.eye(3)
            check('thin'+str(i)+'/'+factor,[f*mp.matrix(x) for x in [[3,0,3*d],[1,2,-2*d],[1,-2,-2*d],[-5,0,d]]],want,t,True)
    check('loss',translated,'Insufficient resolution',e)


def thin_pairs(h, rotate):
    f=mp.matrix([[1,2,-2],[2,1,2],[2,-2,-1]])/3 if rotate else mp.eye(3)
    return [(z,f*mp.matrix(x)) for z,x in [(1,[9,0,h]),(1,[-9,0,h]),
                                           (6,[3,9,-h]),(6,[-3,-9,-h])]]


def holdout(program,bits):
    e=mp.power(2,1-bits)
    r=16*e**mp.mpf('0.75')
    for factor,want in [('0.6','C2h'),('1','Unresolved least-squares rank'),('1.1','C2'),('3','C2')]:
        t=r*mp.sqrt(90)
        sites=thin_pairs(mp.mpf(factor)*t,True)
        result=job(program,bits,sites,t,failure=want if ' ' in want else None)
        if ' ' not in want:
            assert result['detected_group']==want
            assert [1,0,3,2] in [op['permutation'] for op in result['detected']['operations']]
        print(bits,'thin',factor,want,flush=True)
    # Translation sweep: exactly unit radius before rounding. Use a square
    # and an octahedron so the summation depth changes as well as B.
    for n in (4,6):
        depth=1+(n-1).bit_length()
        for ratio in (mp.mpf('0.24'),mp.mpf('0.26')):
            shift=ratio*r/(8*depth*e)-1
            sites=[(1,mp.matrix([shift,0,0])+s*mp.eye(3)[:,j])
                   for j in range(n//2) for s in (-1,1)]
            texts=[list(map(str,x)) for _,x in sites]
            with mp.workprec(bits):
                rounded=list(map(vector,texts))
            origin=sum(rounded)/n
            radius=max(mp.norm(x-origin) for x in rounded)
            b=8*depth*e*max(radius,max(map(mp.norm,rounded)))
            t=r*radius
            fail='Insufficient resolution' if b>=t/4 else None
            result=job(program,bits,sites,failure=fail)
            conversion=max(mp.norm(x-y) for (_,x),y in zip(sites,rounded))/b
            if fail:
                print(bits,n,'refused',mp.nstr(b/t,7),'conversion/b',mp.nstr(conversion,5))
                continue
            assert result['detected_group']==('D4h' if n==4 else 'Oh')
            assert abs(mp.mpf(result['limits']['symmetry_arithmetic'])-b)<96*e*b
            center=vector(result['center']['values'])
            centering=mp.norm(origin-center)/b
            shift_use=max(mp.norm(x-y) for x,y in zip(rounded,coords(result)))/(t-b)
            match_use=max(mp.norm(matrix(op['matrix'])*(x-center)+center-rounded[op['permutation'][i]])
                          for op in result['detected']['operations'] for i,x in enumerate(rounded))/(2*t-b)
            assert max(conversion,centering,shift_use,match_use)<1
            print(bits,n,'accepted',*[mp.nstr(x,7) for x in (b/t,conversion,centering,shift_use,match_use)],flush=True)


def nullspace_check(result,sites,bits):
    # Construct rows of Q x_i - x_{p(i)} = 0 at the reported frame.
    # Removing an orthonormal row basis projects onto the common kernel.
    e=mp.power(2,1-bits)
    with mp.workprec(bits):
        x=[vector(t) for t in sites]
    center=sum(x)/len(x)
    y=mp.matrix([v for point in x for v in point-center])
    rows=[]
    # The generator constraints are redundant. Drop roundoff rows below
    # the full ambient-dimension gate; check the nullity independently.
    gate=32*len(y)*e
    for k in result['detected']['generators']:
        op=result['detected']['operations'][k]
        q=matrix(op['matrix'])
        for i,j in enumerate(op['permutation']):
            for r in range(3):
                v=mp.zeros(len(y),1)
                for c in range(3):
                    v[3*i+c]=q[r,c]
                v[3*j+r]-=1
                for _ in range(2):
                    for u in rows:
                        v-=mp.fdot(v,u)*u
                if mp.norm(v)>gate:
                    rows.append(v/mp.norm(v))
    # One free representative in a mirror plane and one on the axis.
    assert len(y)-len(rows)==3
    target=y-sum(mp.fdot(y,u)*u for u in rows)
    tol=gate*mp.norm(y)
    for i,(point,out) in enumerate(zip(x,coords(result))):
        expected=target[3*i:3*i+3,:]+center
        assert mp.norm(out-expected)<tol
        assert mp.norm(vector(result['displacements']['values'][3*i:3*i+3])+point-expected)<tol


def requests(program,bits):
    # SYM-EQ-002, review round 2. Compare to exact zero, analytic square
    # radii and a feasible regular orbit, not a second production fit.
    e=mp.power(2,1-bits)
    gate=96*e/(1-3*e)
    f=rotation(mp.sqrt(2))*rotation(1,1,2)
    h=mp.mpf('1e-4' if bits==24 else '1e-8')
    height=mp.mpf('1.7320805401915351' if bits==24 else '1.7320508075689325')
    for name,cloud in [('Cs',[(1,[-1,0,0]),(6,[1,0,0]),(8,[0,3*h,0])]),
                       ('C2',[(1,[-1,0,h]),(1,[1,0,h]),(6,[0,0,-2*h])]),
                       ('C2',[(1,[-1,0,0]),(1,[1,0,0]),(6,[0,height,0])])]:
        for transform in (mp.eye(3),f):
            sites=[(z,transform*mp.matrix(x)) for z,x in cloud]
            for order in it.permutations(sites):
                result=job(program,bits,order,controls={'point_group':name})
                assert mp.mpf(result['max_displacement']['value'])<gate
    # Between the rank-one tail exclusion and the rank-two gap gate,
    # fallback must still explain the span failure on a successful C1 job.
    span=[(1,[-1,0,0]),(6,[1,0,0]),(8,[0,540*e,0])]
    out=job(program,bits,span,t=e,controls={'point_group':'C1'})
    message=out['higher_symmetry_unresolved']
    assert all(word in message for word in ('span','map','gap=','gate='))
    # Break exact containment. Identity's residual singular gap is about
    # three 9-row gates, but its line cost cannot beat the nearly exact swap.
    sites=[(1,[-1,0,0]),(1,[1,0,0]),(6,[240*e,mp.sqrt(3)*(1+1152*e),0])]
    result=job(program,bits,sites,t=e,controls={'point_group':'C2'})
    assert mp.mpf(result['max_displacement']['value'])<240*e
    sites[-1]=(6,[0,mp.sqrt(3)*(1+288*e),0])
    error=job(program,bits,sites,controls={'point_group':'Cinfv'},failure='spectral gap=')
    assert all(field in error['message'] for field in ('assignment','width=','gate='))
    if bits==53:
        for y,fallback in [('1.7320508075690888',True),('1.732050807569185',False)]:
            triangle=[(1,[-1,0,0]),(1,[1,0,0]),(1,[0,y,0])]
            result=job(program,bits,triangle,t=e,controls={'point_group':'C2v','subgroup':{'generators':[2]}})
            assert ('higher_symmetry_unresolved' in result)==fallback
            assert result['detected_group']=='C2v' and result['working_group']=='Cs'
            ops=result['detected']['operations']
            assert [op['permutation'] for op in ops[2:]]==[[1,0,2]]*2
            assert [mp.sign(matrix(op['matrix'])[2,2]) for op in ops]==[1,-1,1,-1]
            assert result['working']['operations'][1]==ops[2]
            assert result['detected']['generators']==[1,2]
            assert result['detected']['classes']==[[i] for i in range(4)]
    rect=[(1,mp.matrix([a,b,0])) for a,b in it.product((-2,2),(-1,1))]
    center=(6,mp.zeros(3,1))
    for cloud,r in [(rect,rotation(144*e)),(rect+[center],mp.eye(3)),([center]+rect,f)]:
        for name in ('C4','C4v','D4h'):
            sites=[(z,r*x) for z,x in cloud]
            result=job(program,bits,sites,controls={'point_group':name})
            assert result['detected_group']=='D4h'
            for (_,x),y in zip(cloud,coords(result)):
                assert mp.norm(y-r*mp.diag([mp.mpf('0.75'),mp.mpf('1.5'),0])*x)<3*gate
    # A proper turn in the kernel (the square of S4) forces a line.
    # The original undistorted orbit gives a feasible upper cost bound.
    step=mp.mpf(1)/4096
    turn=mp.matrix([[3,4,0],[-4,3,0],[0,0,5]])/5
    sites=[(1,turn*mp.matrix(x)) for x in [(1+step,0,2),(-1,0,2),(0,1,-2),(0,-1,-2)]]
    for t in (None,e):
        out=job(program,bits,sites,t,{'point_group':'D2d'})
        assert out['detected_group']=='D2d'
        assert mp.sqrt(sum(mp.norm(x-y)**2 for (_,x),y in zip(sites,coords(out))))<=step+3*gate
    if bits==53:
        # Independent radial optimum and antipodal pair have a common frame.
        radial=[mp.matrix([1,0,0])]+[mp.matrix([-1,s*mp.sqrt(3),0])/2 for s in (1,-1)]
        pair=[mp.matrix([0,0,s]) for s in (1,-1)]
        shift=radial[0]*step/5
        expected=[v*(1+step/3) for v in radial]+pair
        cloud=[(1,radial[0]*(1+step))]+[(1,v) for v in radial[1:]]+[(6,v) for v in pair]
        for order in (cloud,cloud[::-1]):
            out=job(program,bits,order,controls={'point_group':'D3h'})
            assert out['detected_group']=='D3h'
            points=coords(out) if order is cloud else coords(out)[::-1]
            assert max(mp.norm(x+shift-y) for x,y in zip(expected,points))<gate
    delta=mp.matrix([1,2,-3])/10000
    triangle=[(1,mp.matrix([1,0,0])+delta)]+[(1,mp.matrix([-1,s*mp.sqrt(3),0])/2) for s in (1,-1)]
    cloud=triangle+[(6,mp.matrix([0,0,s])) for s in (1,-1)]
    reference=None
    for order in [(0,1,2,3,4),(0,1,4,2,3),(4,3,2,1,0)]:
        result=job(program,bits,[cloud[i] for i in order],controls={'point_group':'D3h'})
        assert result['detected_group']=='D3h'
        points=[coords(result)[order.index(i)] for i in range(5)]
        assert mp.norm(mp.matrix([mp.norm(x-y) for (_,x),y in zip(cloud,points)]))<=mp.norm(delta)+gate
        if reference is not None:
            assert max(mp.norm(x-y) for x,y in zip(points,reference))<gate
        reference=points
    tetra=[mp.matrix(x) for x in [(-5,-1,-1),(3,-3,-3),(1,-1,5),(1,5,-1)]]
    octa=[s*mp.matrix(x) for x in [(1,2,2),(2,1,-2),(-2,2,-1)] for s in (1,-1)]
    for name,vertices in [('Td',tetra),('Oh',octa)]:
        for order in (vertices,vertices[::-1]):
            result=job(program,bits,[(1,x) for x in order],controls={'point_group':name})
            assert result['detected_group']==name
            assert mp.mpf(result['max_displacement']['value'])<gate*mp.norm(order[0])
        template=([mp.matrix([i,j,i*j]) for i,j in it.product((-1,1),repeat=2)] if name=='Td'
                  else [s*mp.eye(3)[:,i] for i in range(3) for s in (1,-1)])
        for transform,reverse in [(mp.eye(3),False),(f,False),(f,True)]:
            x=[transform*(v+delta if i==0 else v) for i,v in enumerate(template)]
            if reverse:
                x.reverse()
            result=job(program,bits,[(1,v) for v in x],controls={'point_group':name})
            assert result['detected_group']==name
            y=coords(result)
            assert mp.sqrt(sum(mp.norm(u-v)**2 for u,v in zip(x,y)))<=mp.norm(delta)+gate
            edges=sorted(mp.norm(u-v) for u,v in it.combinations(y,2))
            assert edges[5 if name=='Td' else 11]-edges[0]<3*gate
            if name=='Oh':
                assert max(abs(v-mp.sqrt(2)*edges[0]) for v in edges[-3:])<3*gate


def clustered_costs(program,bits,e):
    # Orthogonal columns of equal norm before scaling. Both line fits
    # separate all sites, but the relative split is three q=4 allowances.
    cloud=[(1,[x,y*(1-384*e),0]) for x,y in [(-3,1),(-1,-3),(1,3),(3,-1)]]
    err=job(program,bits,cloud,controls={'point_group':'Cinfv'},failure='spectral gap=')
    assert all(s in err['message'] for s in ('assignment','separation gate=','cost gate='))
    # A feasible bisector keeps the bend and puts every pair midpoint
    # at the centroid. Compare displacement norms, not singular values.
    for sign in (-1,1):
        triple=[(1,[-1,0,0]),(1,[1,0,0]),(6,[240*e,600*e,sign*600*e])]
        assert job(program,bits,triple,100*e)['detected_group']=='Cs'
        oxygen=[(8,[s*(1-2000*e),0,0]) for s in (-1,1)]
        for sites,t in [(triple,100*e),(triple+oxygen,None)]:
            shift=240*e/len(sites)
            witness=mp.sqrt((len(sites)-1)*shift**2+(240*e-shift)**2)
            for request in ('C2','C2v'):
                out=job(program,bits,sites,t,{'point_group':request})
                assert out['requested_group']==request
                delta=[y-vector(x) for (_,x),y in zip(sites,coords(out))]
                # Allow one centering budget per serialized site.
                b=(24 if len(sites)==3 else 32)*e
                assert mp.sqrt(sum(mp.norm(d)**2 for d in delta))<=witness+mp.sqrt(len(sites))*b
                assert all(mp.norm(d-mp.matrix([shift-(240*e if i==2 else 0),0,0]))<b
                           for i,d in enumerate(delta))


def exact_mirrors(program,bits,e):
    for pair,bend,t in [([1,1,0],[200,-200,200],142),([1,1,1],[192,-192,0],174)]:
        x,z=mp.matrix(pair),e*mp.matrix(bend)
        assert mp.fdot(x,z)==0
        triple=[(1,x),(1,-x),(6,z)]
        for order in it.permutations(range(3)):
            sites=[triple[i] for i in order]
            out=job(program,bits,sites,t*e,{'point_group':'C2v'})
            assert out['detected_group']=='C2v'
            assert max(mp.norm(y-u) for (_,u),y in zip(sites,coords(out)))<24*e*mp.norm(x)
            ops=out['detected']['operations']
            mirrors=[op['permutation'] for op in ops if mp.det(matrix(op['matrix']))<0]
            swap=[order.index((1,0,2)[i]) for i in order]
            assert sorted(mirrors)==[list(range(3)),swap]
            center=z/3
            for op in ops:
                q=matrix(op['matrix'])
                for (_,u),target in zip(sites,op['permutation']):
                    assert mp.norm(q*(u-center)+center-sites[target][1])<24*e*mp.norm(x)


def focused(program,bits):
    e=mp.power(2,1-bits)
    gate=96*e/(1-3*e)
    h=mp.mpf('3e-10') if bits==53 else 16*e**mp.mpf('0.75')*mp.sqrt(90)*mp.mpf('1.1')
    for rotated in (False,True):
        out=job(program,bits,thin_pairs(h,rotated))
        assert out['detected_group']=='C2'
        assert out['detected']['operations'][1]['permutation']==[1,0,3,2]
    clustered_costs(program,bits,e)
    if bits in (24,53):
        exact_mirrors(program,bits,e)
    # A contained request inherits the full detector answer, not a fresh fit.
    for y,z,name in [(300*e,-300*e,'Dinfh'),(192*e,0,'Dinfh'),(1,-1,'C2v')]:
        bent=[(1,[-1,0,0]),(1,[1,0,0]),(6,[0,y,z])]
        ordinary=job(program,bits,bent)
        assert ordinary['detected_group']==name
        for request in ('C1','C2','C2v','Cs'):
            out=job(program,bits,bent,controls={'point_group':request})
            assert out.pop('requested_group')==request and out==ordinary
        if name=='Dinfh':
            for request in ('Cs','C2'):
                forced=job(program,bits,bent,100*e,{'point_group':request})
                assert forced['detected_group']==request and 'higher_symmetry_unresolved' in forced
                assert mp.mpf(forced['max_displacement']['value'])<24*e
    # Force realization at the rejected-line boundary. The kernel mirror
    # determines the normal and index 2 must be the positive lift.
    bent=[(1,[-1,0,0]),(1,[1,0,0]),(6,[0,192*e,0])]
    out=job(program,bits,bent,100*e,{'point_group':'C2v','subgroup':{'generators':[2]}})
    assert out['detected_group']=='C2v' and out['working_group']=='Cs'
    assert all(k in out['higher_symmetry_unresolved'] for k in ('map','value=','gate='))
    ops=out['detected']['operations']
    assert [op['permutation'] for op in ops]==[[0,1,2]]*2+[[1,0,2]]*2
    assert [mp.sign(matrix(op['matrix'])[2,2]) for op in ops]==[1,-1,1,-1]
    assert out['working']['operations'][1]==ops[2]
    # 288e places the reversal directly on the old 2t search boundary;
    # the fixed-site test still resolves the non-reversing line.
    for delta,name in [(240*e,'Cinfv'),(288*e,'Cinfv'),(0,'Dinfh')]:
        line=[(1,[0,0,-1]),(6,[0,0,delta]),(1,[0,0,1])]
        out=job(program,bits,line,t=e,controls={'point_group':'C1'})
        assert out['detected_group']==out['working_group']==name and out['selection']=='full'
        assert out['working']['reversal']==(None if delta else [2,1,0])
        assert 'higher_symmetry_unresolved' not in out
        assert mp.mpf(out['max_displacement']['value'])==0
    close_sites=[(1,[0,0,-1]),(6,[0,0,1]),(1,[0,0,1+48*e])]
    err=job(program,bits,close_sites,controls={'point_group':'C1'},failure='atoms 1 and 2')
    assert err['location']=='symmetry.point_group'
    assert all(k in err['message'] for k in ('Input detection:', 'realization:', 'value=', 'gate='))
    # The 8b plane search admits a mirror but its fixed-site defect is
    # 240e > 152e. No second projection and no uncertified extension.
    thin=[(i+1,[a,b,120*e*a*b]) for i,(a,b) in enumerate(it.product((-1,1),repeat=2))]
    out=job(program,bits,thin,t=e,controls={'point_group':'C1'})
    assert out['working_group']=='C1' and 'higher_symmetry_unresolved' in out
    assert mp.mpf(out['max_displacement']['value'])==0
    rect=[(1,mp.matrix([a,b,0])) for a,b in it.product((-2,2),(-1,1))]
    for order in [(0,1,2,3),(0,1,3,2),(2,0,3,1)]:
        for name in ('C4','C4v','D4h'):
            sites=[rect[i] for i in order]
            result=job(program,bits,sites,controls={'point_group':name})
            assert result['detected_group']==result['working_group']=='D4h'
            for (_,x),y in zip(sites,coords(result)):
                assert mp.norm(y-mp.diag([mp.mpf('0.75'),mp.mpf('1.5'),0])*x)<3*gate
    tetra=[(1,mp.matrix([a,b,a*b])) for a,b in it.product((-1,1),repeat=2)]
    f=rotation(mp.sqrt(2))*rotation(1,1,2)
    for transform in (mp.eye(3),f):
        sites=[(z,transform*x) for z,x in tetra]
        out=job(program,bits,sites,controls={'point_group':'Cinfv'})
        assert abs(sum(mp.norm(x-y)**2 for (_,x),y in zip(sites,coords(out)))-8)<8*gate
        assert min(mp.norm(x-y) for x,y in it.combinations(coords(out),2))>gate
    allene=[(6,mp.matrix([0,0,z])) for z in (-1,0,1)]+[(1,mp.matrix(v)) for s in (-1,1) for v in ([s,0,2],[0,s,-2])]
    for name,cloud in [('Td',tetra),('D2d',allene)]:
        sites=[(z,f*x) for z,x in cloud]
        out=job(program,bits,sites)
        assert out['detected_group']==name
        certify(out,sites,isometries(sites),bits,0)
        frame=matrix(out['axes'])
        x,z=frame[:,0],frame[:,2]
        ops=[matrix(op['matrix']) for op in out['detected']['operations']]
        if name=='Td':
            assert max(abs(mp.fdot(z,v)) for _,v in sites)>mp.sqrt(3)-gate
            assert any(mp.det(q)<0 and mp.norm(q*z-z)+mp.norm(q*x-x)<gate for q in ops)
        else:
            assert abs(mp.fdot(z,f[:,2]))>1-gate
            assert any(mp.norm(q-(2*x*x.T-mp.eye(3)))<gate for q in ops)
    noise=e**mp.mpf('0.75')
    sites=[(z,list(map(str,f*mp.matrix(x)))) for z,x in [(1,[-1,noise,1]),(8,[noise,0,0]),(1,[1,0,1+noise])]]
    out=job(program,bits,sites)
    assert out['detected_group']=='C2v'
    nullspace_check(out,[x for _,x in sites],bits)


if __name__=='__main__':
    executable,mode,precision=sys.argv[1:]
    bits=int(precision)
    mp.prec=2*bits+100
    if mode in ('calibrate','focused','holdout','requests'):
        {'calibrate':calibration,'focused':focused,'holdout':holdout,'requests':requests}[mode](executable,bits)
    else:
        families(executable,bits,mode)
