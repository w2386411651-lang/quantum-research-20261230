"""Two-round analytic comparison at rho=13/12, all grid scales.
Use python -B verify_analytic_two.py. No external packages.
"""
from contextlib import redirect_stdout
from io import StringIO
from fractions import Fraction as Q
from math import sqrt
from verify_wide import I, AD, U, box, dot, inverse
from verify_wide_scale import blockpair, poly, equations
from verify_terminal_pair import sqrtI
import verify_wide_irrational as irr

F = Q(1,12)
RHO = 1+F
R = 4*F*(1-F)
L0 = 1-2*F
DZ, DM, DL = Q(".05"), Q(".18"), Q(".003")
RAD = U//10**30


def pure_data(t,s,root):
    p = 1-2*RHO*t
    d = root(1-2*t)
    L = 4*(1+F*F-RHO*RHO*t)
    c = root(1-s*s)
    b = p+L0+(p-L0)*c-2*d*s
    P = p*p-t*(L*c+R)
    Y = (1+P)*(2*RHO*(1+p)+L*c+R)-R*b*b
    W = P+root((1-t)*Y)
    Z = 2*d*R*b/L/s
    err = W-Z*c-R*b/L*(p-L0)
    mu = Z-W+b*L0
    nu = Z+W+t*R*b/p
    return err,p,P,Y,W,Z,mu,nu


def guess(t):
    # The bisection only proposes a bracket. All signs are rechecked.
    a,b = .05,.08
    for _ in range(45):
        s = (a+b)/2
        if pure_data(t,s,sqrt)[0]<0:a=s
        else:b=s
    return Q(round(s*10**12),10**12)


def pure_box(t):
    s = guess(float(t.midpoint()))
    radius = Q(t.hi-t.lo,U)+Q(1,10**10)
    if radius>Q(1,2000):return False
    a,b = box(s-radius),box(s+radius)
    if pure_data(t,a,sqrtI)[0].hi>=0 or pure_data(t,b,sqrtI)[0].lo<=0:return False
    _,p,P,Y,W,Z,mu,nu = pure_data(t,I(a.lo,b.hi),sqrtI)
    if min(P.lo,Y.lo,mu.lo,(Z-mu).lo,(nu*p-mu).lo)<=0:return False
    g = W/(nu*p)
    H = g*(Z+1-mu)
    C = mu*g*g-1+(1-g)*(1-g)*mu/Z
    if C.hi>=0 or (H+C).lo<=0:return False
    d = -C/(H+C)
    w = 4*mu/(Z*(Z+1-mu))
    k = w/d
    h = RHO/2
    gap = 1-(k+w)*h-F*(1+k*(1-h-F)-w*h*F)/(1-w*F*(1-F))
    return (w.hi<41*U//100 and k.hi<125*U//100 and gap.lo>0
            and (2*(1-w/4)-RHO*(k+w)).lo>0)


def large():
    for K in range(18,35):
        assert pure_box(box(Q(1,K))), K
    stack = [(0,box(Q(1,35)).hi,0)]
    count = 0
    while stack:
        a,b,i = stack.pop()
        if pure_box(I(a,b)):
            count += 1
        else:
            assert i < 24
            m=(a+b)//2
            stack.extend([(a,m,i+1),(m,b,i+1)])
    print("K >= 18: pure E, 17 singletons and",count,"intervals")


def endpoint_eqs(K,X):
    a,(u,v,s,y) = blockpair(K,12,X,Q(0))
    return [a,u-(1-Q(13,6*K))**2,v-R/K,y-(K-1)*X[3]*X[3]*s,X[4]]


def root_box(K,q):
    # q=0: continuous, q=-1: the E-only problem, q>0: adjacent 0 and 1/q.
    def system(X):
        if q == -1:
            return endpoint_eqs(K,X)
        return equations(K,12,q,X,offset=0)
    def seed(X):
        return [AD(x,[box(int(i==j)) for j in range(5)]) for i,x in enumerate(X)]
    _,_,P,_,W,Z,mu,nu = pure_data(1/K,float(guess(1/K)),sqrt)
    c = [box(Q(str(x))) for x in (Z,mu,nu,(W/P-1)/(K-1),.01)]
    for i in range(10):
        Y=system(seed(c))
        M=inverse([e.d for e in Y])
        v=[x-dot(row,[e.v for e in Y]) for x,row in zip(c,M)]
        c=[I((x.lo+x.hi)//2,(x.lo+x.hi)//2) for x in v]
        if max(e.v.absmax() for e in Y)<U//10**50:break
    X=[x+I(-RAD,RAD) for x in c]
    J=[e.d for e in system(seed(X))]
    M=inverse(J)
    slope=max(sum((int(i==j)-dot(row,col)).absmax()
                  for j,col in enumerate(zip(*J))) for i,row in enumerate(M))
    residual=system(c)
    err=max(dot(row,residual).absmax() for row in M)
    assert 10*err<RAD and 10*slope<U
    return X


def parameters(K,X):
    Z,m,n,l,x=X
    p=1-Q(13,6*K)
    assert (n*p-m).lo>0 and 0<l.lo<=l.hi<U
    value=1-(1/l-1)/K*(n*p*p+m*R/K-Z-1)
    A,_,_=poly(K,12,X)
    assert A.lo>0 and 0<value.lo<=value.hi<U
    return value


def shape(K,Z,m,l):
    # Monotonicity on all allocations; merging at full budget.
    p=1-Q(13,6*K)
    kappa=1+(K-1)*l
    a=(Z-m)*(Z+1)
    B=4*RHO*m/(K*a)
    low=(p-B)/(1+Z/kappa+(Z+1)*B)
    top=1/(1+Z/kappa)
    g=I(low.lo,top.hi)
    assert min(m.lo,(a-3*m).lo,low.lo,l.lo,U-l.hi,Z.lo)>0
    assert (p*top-1/(Z+1)).lo>0
    Qg=Z-m-m*(Z+1)*g*g
    assert (low*(a-m)).lo>Qg.absmax()
    full=Z-m-m*(Z+1)*(p*top)*(p*top)
    r=m/a
    margin=low*Q(5,9)*m*(3-r)/((1+r)*(1+r)*(1+r))
    assert (full+margin).lo>0


def all_scales(K,X,V):
    # Box about the continuous optimizer, and a gap on every face.
    z,m,n,l,x=X
    k=K-1
    p=1-Q(13,6*K)
    r2=R/K
    u2=1-p*p-r2
    assert u2>0 and 0<x.lo<=x.hi<13*U//1000
    Z,M,L=[v+I(-int(d*U),int(d*U)) for v,d in zip((z,m,l),(DZ,DM,DL))]
    shape(K,Z,M,L)
    nu=((1-V)*K*L/(1-L)+Z+1-M*r2)/(p*p)
    assert (nu*p-M).lo>0
    kap=1+k*L
    g0=Q(K-2,K)/Z
    b0=1/kap-Q(2,K)
    A=M*(M*(g0+b0*(1-nu*g0))-2*nu*(g0+b0)/K)
    _,(_,_,s,_)=blockpair(K,12,X,x)
    assert s.lo>0
    D=box(1)
    for a in (1-x/12,(1+x)/12):
        D*=Z*(Z+1-M)-4*M*a*(1-a)
    H=D*(1/Z+1/kap)/(n+(DZ+k*DL+DM)/(p*p))
    C1=s*k*DL*DL/(1-L)
    C2=min(u2*DZ*DZ,u2*r2*DM*DM/(1-p*p))/(Z+kap+1+k*(1-p*p)*(1-L))
    assert A.hi>0 and H.lo>0
    loss=p*p*A*Q(11,36)**2*x/H
    gap=min(C1.lo,C2.lo)
    assert 0<10*loss.hi<9*gap
    # Sign prerequisites for the primal elimination.
    ts=[1-2*(1+x)/12,2*x/12-1,box(1)]
    ds=[(z-m)*(z+1)+m*t*t for t in ts]
    G=sum(N*(z+1-m*t*t)/D for N,t,D in zip((1,1,K-2),ts,ds))/K
    H=sum(N*t*(z+1-m)/D for N,t,D in zip((1,1,K-2),ts,ds))/K
    gamma=H/(G+1/(1+k*l))
    beta=[(t-gamma*(z+1))/D for t,D in zip(ts,ds)]
    assert beta[1].hi<beta[0].lo<beta[0].hi<0 and gamma.lo>0
    assert all((z-m+m*gamma*t).lo>0 for t in ts[:2])
    return loss.hi,gap


def small():
    for K in range(12,18):
        X=root_box(K,0)
        V=parameters(K,X)
        loss,gap=all_scales(K,X,V)
        steps=(1,2) if K<17 else (-1,19)
        vals=[]
        for q in steps:
            y=root_box(K,q)
            shape(K,y[0],y[1],y[3])
            if q>0:
                assert 0<y[-1].lo<=y[-1].hi<U
            else:
                assert blockpair(K,12,y,Q(1,18),True).lo>0
                assert blockpair(K,12,y,Q(1,19),True).hi<0
            vals.append(parameters(K,y))
        assert vals[0].hi<vals[1].lo and vals[1].hi<V.lo
        print(K,'x',X[-1].digits(15),'V',V.digits(18),'box ratio <=',-((-1000*loss)//gap)/1000,
              'P1',vals[0].digits(18),'P'+str(steps[1]),vals[1].digits(18))


def resultant_13(v):
    # K=13 has a common spurious factor, 11 v + 13 W^2.
    a,b=zip(*(irr.point(13,12,v,W) for W in range(25)))
    f=irr.interpolate(a)
    g=irr.interpolate(b[:7])
    q=[]
    for j in range(6,1,-1):
        n,r=divmod(g[j],13)
        assert r==0
        g[j-2]-=n*11*v
        q.append(n)
    assert not any(g[:2])
    rows=[]
    for poly,n in ((f[::-1],4),(q,24)):
        rows.extend([[0]*i+poly+[0]*(n-1-i) for i in range(n)])
    return irr.determinant(rows)


def irrational():
    for K,prime in zip(range(12,18),(31,71,41,17,17,23)):
        if K!=13:
            with redirect_stdout(StringIO()):
                f=irr.test(K,12,prime)
        else:
            f=irr.interpolate([resultant_13(v) for v in range(81)])
            assert f[44] and not any(f[45:])
            f=irr.primitive(f[:45])
            for _ in range(16):
                q=[]
                n=f[-1]
                for a in reversed(f[:-1]):
                    b,r=divmod(n,144)
                    assert r==0
                    n=a+169*b
                    q.append(b)
                assert n==0
                f=q[::-1]
            assert len(f)==29 and f[-1]%prime
            assert all(sum(a*pow(v,i,prime) for i,a in enumerate(f))%prime
                       for v in range(prime))
        print(K,"irrationality polynomial degree",len(f)-1,"modulus",prime,flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    assert 11*Q(631,2178)**2+4*R*Q(53,66)**2/11==Q(35755,35937)<1
    assert 12*Q(889,2592)**2==Q(790321,559872)>1
    large()
    small()
    irrational()
