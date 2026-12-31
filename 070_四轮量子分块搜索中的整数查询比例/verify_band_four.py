"""Uniform four-round certificates over a closed band of query ratios.
Run with Python 3.11+ and python-flint 0.9.0, assertions enabled.
"""
from fractions import Fraction as Q
import verify_analytic_short as sh
from verify_analytic_short import A,Mat,Jet,asball,rect,hull,ctx
ctx.prec=158
I=Q(1,12)
W=Q(1,10000)
ZMAX=Q(1,576)
def ratio(f):
    sh.f=f
    sh.rho=1+f
    sh.H=(1+f)/2
def deriv(y,t,z,f):
    q=y+[t,z,f]
    n=len(y)
    jets=[Jet(a,[A(int(i==j)) for j in range(len(q))]) for i,a in enumerate(q)]
    ratio(jets[-1])
    try:
        F=sh.system(jets[:n],*jets[n:n+2])
        return Mat([[x.b] for x in F]),Mat([x.d[:n] for x in F]),Mat([x.d[n:] for x in F])
    finally:ratio(f)
def test(f,t,z,seed=None):
    u=[t,z,f]
    T,S,B=[x.mid() for x in u]
    ratio(B)
    y=sh.center(4,T,S,seed)
    n=len(y)
    vr=[x.rad() for x in u]
    F,M,P=deriv(y,T,S,B)
    C=Mat([[v.mid() for v in row] for row in M.inv().tolist()])
    assert not C.det().contains(0)
    def bound(G):
        return [abs(a)+sum(abs(b)*r for b,r in zip(row,vr)) for a,row in zip((C*F).entries(),(C*G).tolist())]
    eps=A("1e-32")
    dr=[a.upper()*2+eps for a in bound(P)]
    for _ in range(6):
        Y=rect(y,dr)
        _,D,E=deriv(Y,t,z,f)
        H=(C*D).tolist()
        new=[a+sum(abs(b-int(i==k))*r for k,(b,r) in enumerate(zip(row,dr))) for i,(a,row) in enumerate(zip(bound(E),H))]
        if all(x<r for x,r in zip(new,dr)):
            return Y
        if any(not x.is_finite() or x>A('0.01') for x in new):return None
        dr=[max(r,x.upper()*A("1.5")+eps) for r,x in zip(dr,new)]
    return None
def score(y,t,z,f,verbose=False):
    if not y:return None
    ratio(f)
    if not sh.accept(y,t,z):return None
    trace=sh.system(y,t,z,True)
    Z,u,v,_,g,ge=trace[0]
    # Use the exact tie and the quadratic coefficient at its larger root.
    p=(1+f)*(1+f)/4-z
    a=Z+v-u
    d=Z*a
    r=2*p-f*(1+f)
    L=d*r-8*u*v*p*(p-f)
    D=d*d-4*u*v*d*r+16*u*u*v*v*p*(p-f)
    den=(1+t*Z*g)*D+4*t*u*(Z+v)*L
    assert den>0
    der=-16*u*v*sh.signs(trace[0])[-1]*(p-f)/den
    gamma=A(1)
    for a,b,c,_,d,e in trace[1:]:
        gamma*=sh.branch(a,b,c,t,d)[1]
    mass=2*(sum(y[:4])+y[7])
    assert mass>0 and 1-t*mass*mass>0
    loss=-der*gamma*y[-1]/(4*576*(1-t*mass*mass).sqrt())
    if verbose:print('weight',y[-1],'slope',loss,'P',mass*mass*t)
    return loss
def dslope(y,t,z,f):
    ratio(Jet(f,[A(1)]))
    try:
        val=sh.system(y,t,z,True)[-1][-1]
        mass=2*(sum(y[:4])+y[7])
        return val.d[0]/(4*(1-t*mass*mass).sqrt())
    finally:ratio(f)
def point(f,t,z):
    f,t,z=[asball(q) for q in (f,t,z)]
    y=test(f,t,z)
    assert score(y,t,z,f) is not None
    r=2*(sum(y[:4])+y[7])
    return (r*t.sqrt()).asin()/t.sqrt(),r*r*t,dslope(y,t,z,f)
def validate(D):
    low=A(1)
    high=A(0)
    dr=A(100)
    drhigh=A(0)
    count=0
    def cells(lo,hi,n):
        for i in range(n):
            yield hull(lo+(hi-lo)*i/n,lo+(hi-lo)*(i+1)/n)
    for f in cells(I-W,I+W,D[0]):
        for t in cells(Q(0),W,D[1]):
            seed=None
            for z in cells(Q(0),ZMAX,D[2]):
                y=test(f,t,z,seed)
                s=score(y,t,z,f)
                assert (s is not None and s>9*A(10)**-9 and s<12*A(10)**-9)
                der=dslope(y,t,z,f)
                assert A('3.57')<der<A('3.60')
                if der.lower()<dr:dr=der.lower()
                if der.upper()>drhigh:drhigh=der.upper()
                count+=1
                seed=[x.mid() for x in y]
                if s.lower()<low:low=s.lower()
                if s.upper()>high:high=s.upper()
    assert count==D[0]*D[1]*D[2]
    print('PASS',count,low,high,dr,drhigh,flush=True)

def minimal():
    _,p0,_=point(I,W,ZMAX)
    _,p2,_=point(I,W,0)
    assert A("1.9881e-11")<p2-p0<A("1.9882e-11")
    print("K=10000; m=13,n=12",p0,"m=26,n=24",p2)
    for k in (2314373,2314374):
        a,b=13*k+1,12*k+1
        assert 13*b-12*a==1
        z=Q(a%2,4*b*b)
        _,p,_=point(Q(k,b),W,z)
        if k==2314373:
            assert z==0 and A("-1.291e-18")<p-p0<A("-1.290e-18")
        else:
            assert b==27772489 and 2*(b-12)>b
            assert A("7.30015e-18")<p-p0<A("7.30016e-18")
        print('m,n',a,b,p,'difference',p-p0)
if __name__=='__main__':
    if not __debug__:raise SystemExit('keep assertions enabled')
    minimal()
    validate((6,6,6))
