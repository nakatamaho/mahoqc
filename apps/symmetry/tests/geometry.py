"""M4 A executable contract and geometry counterexamples."""
import sys
from pathlib import Path
from mpmath import mp

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / 'tools' / 'reference'))
from symmetry import coords, job, matrix, rotation, vector


def test_definitive_least_squares_rank(program):
    # Judge decision 2026-12-12: the best plane misses by 1.2t.
    # A tilted plane passing the maximum-miss test must not yield Cs.
    sites = [(1, [3, 0, '0.0012']), (2, [1, 2, '-0.0008']),
             (3, [1, -2, '-0.0008']), (4, [-5, 0, '0.0004'])]
    result = job(program, 53, sites, '0.001')
    assert result['detected_group'] == 'C1'
    assert [op['permutation'] for op in result['detected']['operations']] == [[0, 1, 2, 3]]


def test_conflicts(program):
    # The four mirrors and half turn pass, but the quarter turns have
    # minimum RMS > 2.25t, so taking the first closed subgroup would be wrong.
    square = [[0.998, 1, 0], [1, -1.0005, 0], [-0.998, -1, 0], [-1, 1, 0]]
    error = job(program, 53, [(1, x) for x in square], '0.001', failure='Nonclosed')
    assert error['location'] == 'system.geometry'
    assert all(word in error['message'] for word in ('residual=', 'missing [', 'gate='))
    for distance in ['0.0039', '0.004']:
        job(program, 53, [(1,[0,0,0]), (2,[distance,0,0])], '0.001', failure='separation')
    job(program, 53, [(1,[0,0,0]), (2,['0.0041',0,0])], '0.001')
    # The line fits, but simultaneous transverse and paired axial corrections
    # exceed t. The central site would move sqrt(0.8^2+0.8^2)t.
    sites = [(1,[-1.0004,-0.0004,0]), (2,[0.0008,0.0008,0]), (1,[0.9996,-0.0004,0])]
    job(program, 53, sites, '0.001', failure='incompatible shared fit')


def test_requested_group(program):
    # A non-square rectangle is far outside the detection band. Its projected
    # half-side is the arithmetic mean, not the larger or smaller side.
    rect = [(1,[a,b,0]) for a in (-2,2) for b in (-1,1)]
    out = job(program, 53, rect, '1e-30', {'point_group':'C4'})
    assert out['requested_group']=='C4' and out['detected_group']=='D4h'
    tol = 96*mp.power(2,-52)  # q=3 orientation budget on unit-scale components
    shifts = out['displacements']
    assert shifts['shape']==[3,4] and shifts['unit']=='bohr'
    assert abs(mp.mpf(out['max_displacement']['value'])-mp.sqrt(2)/2)<3*tol
    for i,((_,x),y) in enumerate(zip(rect,coords(out))):
        assert abs(abs(y[0])-mp.mpf('1.5'))<3*tol and abs(abs(y[1])-mp.mpf('1.5'))<3*tol
        assert mp.norm(vector(shifts['values'][3*i:3*i+3])+mp.matrix(x)-y)<3*tol
    # Under inversion these three unlike pairs have no assignment freedom.
    # The H and He sites would coincide pairwise (judge example).
    sites = [(1,[1,3,0]),(1,[-1,3,0]),(2,[1,-3,0]),(2,[-1,-3,0]),
             (3,[1,1,1]),(3,[-1,-1,-1])]
    job(program,53,sites,controls={'point_group':'Ci'},failure='atoms 0 and 2')
    job(program,53,sites[:1]+sites[2:3],controls={'point_group':'Ci'},failure='Incompatible')
    # S2 is the inversion alias; higher symmetry is allowed. Of three
    # pairings only the opposite corners give zero cost.
    out = job(program,53,rect,controls={'point_group':'S2'})
    assert out.pop('requested_group')=='S2' and out==job(program,53,rect)
    out = job(program,53,rect,'1e-30',{'point_group':'S2'})
    assert out['detected_group']=='D2h' and mp.mpf(out['max_displacement']['value'])==0
    bent = [(1,[-1,0,0]),(2,[0,1,0]),(1,[1,0,0])]
    out = job(program,53,bent,controls={'point_group':'Dinfh'})
    assert out['detected_group']=='Dinfh'
    assert abs(mp.mpf(out['max_displacement']['value'])-mp.mpf(2)/3)<tol
    # A single mirror or half turn admits a direct residual SVD.
    # These clouds are already invariant, so zero is the least cost.
    for name in ('Cs', 'C2'):
        out=job(program,53,bent,controls={'point_group':name})
        assert out['detected_group']=='C2v' and mp.mpf(out['max_displacement']['value'])<tol
    # Collinear opposite differences admit free polar completions. The
    # all-fixed axial assignment beats every nonzero square correction.
    line=[(1,[i,2*i,-i]) for i in (-2,-1,1,2)]
    out=job(program,53,line,controls={'point_group':'C4'})
    assert out['detected_group']=='Dinfh' and mp.mpf(out['max_displacement']['value'])<6*tol
    job(program,53,bent,controls={'point_group':'S3'},failure='symmetry.point_group')
    job(program,53,bent,controls={'point_group':'O(3)'},failure='atoms 0 and 1')


def test_subgroups_and_controls(program):
    atom = [(2,[0,0,0])]
    helium=job(program,53,atom)
    assert list(helium)==['detected_group','enabled','geometry_used','center','axes',
                          'symmetrized_geometry','displacements','max_displacement',
                          'detected','working_group','working','selection','species','limits']
    assert helium['species']=={'rule':'harmonic_degree'}
    assert helium['displacements']['shape']==[3,1] and helium['selection']=='full'
    out = job(program,53,atom,controls={'subgroup':'D2h'})
    assert out['working_group']=='D2h' and len(out['working']['operations'])==8
    assert out['limits']=={'symmetry_distance':None,'symmetry_arithmetic':None}
    line = [(1,[-1,0,0]),(2,[1,0,0])]
    out=job(program,53,line,controls={'subgroup':{'generators':[1,2]}})
    assert out['working_group']=='C2v' and out['selection']=='requested'
    for controls,location in [({'subgroup':'Ci'},'symmetry.subgroup'),
                              ({'subgroup':{'generators':[4]}},'symmetry.subgroup'),
                              ({'enabled':False},'symmetry.enabled'),
                              ({'occupations':[]},'symmetry.occupations')]:
        job(program,53,line,controls=controls,failure=location)
    job(program,53,line,t=0,failure='numerics.thresholds.symmetry_distance')
    square = [(1,[a,b,0]) for a in (-1,1) for b in (-1,1)]
    out = job(program,53,square,controls={'subgroup':'Cs'})
    assert out['detected_group']=='D4h' and out['working_group']=='Cs'
    # z-first lexicographic sign key selects the horizontal mirror.
    mirror = matrix(out['working']['operations'][1]['matrix'])
    assert mp.norm(mirror-mp.diag([1,1,-1])) < 96*mp.power(2,-52)


if __name__ == '__main__':
    mp.prec=200
    for test in (test_definitive_least_squares_rank,test_conflicts,
                 test_subgroups_and_controls,test_requested_group):
        test(sys.argv[1])
