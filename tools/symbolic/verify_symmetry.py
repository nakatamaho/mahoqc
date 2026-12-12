"""M4 A: docs/derivations/symmetry/point-groups.md, SYM-EQ-101/102
from SYM-EQ-001, fixed-action SYM-EQ-002. Real coordinates, integer n>=2,
exact orthogonal generators, equal weights, distinct sites. Involution
residual reduction from SYM-EQ-002 assumes a real unit axis. The hexagon
fit is a separate numerical check, not a symbolic proof.
"""
from itertools import permutations, product
import sympy as s
from mpmath import mp


def turn(theta):
    return s.Matrix([[s.cos(theta),-s.sin(theta),0],
                     [s.sin(theta),s.cos(theta),0],[0,0,1]])


def axial():
    n = s.symbols('n', integer=True, positive=True)
    t = s.symbols('t', real=True)
    r = turn(2*s.pi/n)
    # Angle addition gives the induction step; specialize the nth power.
    assert s.trigsimp(turn(t)*r-turn(t+2*s.pi/n)) == s.zeros(3)
    assert turn(n*(2*s.pi/n)) == s.eye(3)
    for q in [s.diag(1,-1,1),s.diag(1,-1,-1)]:
        assert q*r*q == r.T
    h=s.diag(1,1,-1)
    assert h*r==r*h
    assert s.trigsimp((turn(s.pi/n)*h)**2-r)==s.zeros(3)


def involution_residual():
    # For one swapped pair verify the two discarded components directly
    # against the identity-plus-involution average; d=0 gives fixed sites.
    z=s.Matrix(s.symbols('z0:3', real=True))
    a=s.Matrix(s.symbols('a0:3', real=True))
    d=s.Matrix(s.symbols('d0:3', real=True))
    turn=2*z*z.T-s.eye(3)
    for q,u,v in [(turn,a,d),(-turn,d,a)]:
        residuals=[(x-q*y)/2 for x,y in [(a+d,a-d),(a-d,a+d)]]
        cost=sum(r.dot(r) for r in residuals)
        blocks=2*(u.cross(z).dot(u.cross(z))+v.dot(z)**2)
        assert s.rem(cost-blocks,z.dot(z)-1,z[2])==0


def rectangle():
    t=s.Rational(1,1000)
    d=t*3/5
    y=s.Matrix([[a*(1+d),b*(1-d),0] for a,b in product([-1,1],repeat=2)]).T
    def dist(i,j):
        return (y[:,i]-y[:,j]).norm()
    pairs=list(product(range(4),repeat=2))
    delta=s.Matrix(4,4,lambda i,j:dist(i,j)**2)
    h=s.eye(4)-s.ones(4)/4
    assert -h*delta*h/2==y.T*y
    defects={p:max(abs(dist(i,j)-dist(p[i],p[j])) for i,j in pairs)
             for p in permutations(range(4))}
    assert sum(1 for v in defects.values() if v<=2*t)==4
    maps=[p for p,e in defects.items() if e<=4*t]
    assert len(maps)==8 and max(defects[p] for p in maps)==12*t/5
    v=s.diag(1/(2+2*d),1/(2-2*d))*y[:2,:]
    lifts={p:v[:,p]*v.T for p in maps}
    for p,q in product(maps,repeat=2):
        assert lifts[p]*lifts[q]==lifts[tuple(p[i] for i in q)]
    # Include identity permutation with both normal signs. Find the fixed
    # space by nullspace elimination rather than by averaging coordinates.
    rep=[s.kronecker_product(s.eye(4)[:,p],s.diag(lifts[p],sign))
         for p,sign in product(maps,[1,-1])]
    constraints=s.Matrix.vstack(*(q-s.eye(12) for q in rep))
    w=s.Matrix.hstack(*constraints.nullspace())
    projection=w*(w.T*w).inv()*w.T
    assert projection==sum(rep,s.zeros(12))/16 and projection**2==projection
    fitted=projection*y.vec()
    assert w.T*(y.vec()-fitted)==s.zeros(w.cols,1)
    assert fitted==s.Matrix([[a,b,0] for a,b in product([-1,1],repeat=2)]).T.vec()


def lifted(precision):
    with mp.workprec(precision):
        t=mp.mpf('1e-5')
        y=mp.matrix([[mp.cos(i*mp.pi/3),mp.sin(i*mp.pi/3),10*t*((i==0)-mp.mpf(1)/6)] for i in range(6)])
        u,values,_=mp.svd(y)
        miss=values[2]*max(map(abs,u[:,2]))/t
        average=mp.zeros(6)
        errors=[]
        for step,offset in product([1,-1],range(6)):
            p=[(offset+step*i)%6 for i in range(6)]
            z=mp.matrix([list(y[i,:]) for i in p])
            assert max(abs(mp.norm(y[i,:]-y[j,:])-mp.norm(z[i,:]-z[j,:])) for i,j in product(range(6),repeat=2))<4*t
            left,singular,right=mp.svd(y.T*z)
            # At offsets two and four the cross covariance loses rank.
            # Both polar completions minimize RMS but not the maximum.
            signs=[1,-1] if singular[2]<mp.sqrt(mp.eps) else [1]
            residuals=[y*left*mp.diag([1,1,sign])*right-z for sign in signs]
            rms=mp.norm(residuals[0])/(mp.sqrt(6)*t)
            worst=min(max(mp.norm(error[i,:]) for i in range(6)) for error in residuals)/t
            assert (worst<2 if offset==0 else rms>2)
            errors.extend([rms,worst])
            rows=mp.matrix([list(u[i,:]) for i in p])
            average+=rows*rows.T/12
        eigen=mp.eigsy(average,eigvals_only=True)
        assert max(abs(3*x-y) for x,y in zip(eigen,[0,1,1,1,3,3]))<mp.sqrt(mp.eps)
        assert abs(miss-5)<100*t*t
        return [miss]+errors


if __name__=='__main__':
    axial()
    involution_residual()
    rectangle()
    with mp.workprec(384):
        assert max(abs(a-b) for a,b in zip(lifted(192),lifted(384)))<mp.power(2,-150)
