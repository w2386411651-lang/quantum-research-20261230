"""Uniform enclosure of the two neighboring optimal sectors using integer intervals."""
from fractions import Fraction as Q
from verify_wide import AD,I,U,C,RAD,box,inverse,dot
from verify_wide_scale import CENTERS,blockpair
from verify_wide_hessian import seed

def quantities(K,n,z,m,l,x):
    # E=0 are mass and readout matching for one sector (normalized vector).
    p=1-Q(2*(n+1),K*n)
    _,(X,Y,S,T)=blockpair(K,n,[z,m,1,l,0],x)
    E=[X-p*p,Y-Q(4*(n-1),K*n*n),T-(K-1)*l*l*S]
    # Use the two-block derivative formula of the compression lemma.
    a=(z-m)*(z+1); L=z+1-m
    t=1-2*(1+x)/n
    u=2*x/n-1
    F=G=H=0
    for r,N in [(t,1),(u,1),(1,K-2)]:
        d=1-r*r
        den=z*L-m*d
        h=Q(N,K)
        F+=h*(L-d)/den
        G+=h*(L+m*d)/den
        H+=h*r*L/den
    gam=H/(G+1/(1+(K-1)*l))
    b=z-m-m*(z+1)*gam*gam
    def slope(r):
        den=a+m*r*r
        return (gam*(a-m*r*r)-b*r)/(den*den)
    W=slope(u)-slope(t)
    # W= - Kn/(4L) Phi_x
    return E,W,F-H*gam,S

def band(z,v):
    r=box(v).hi
    return z+I(-r,r)

def run(K,n,c,L=64,beta=Q(1,50),R=(Q(1,50),Q(1,5),Q(1,200))):
    a=[I(v*(U//C)-RAD,v*(U//C)+RAD) for j,v in enumerate(CENTERS[c]) if j!=2]
    j0,w0,_,_=quantities(K,n,*seed(a))
    B=inverse([row.d[:3] for row in j0])
    s=[-dot(row,[r.d[3] for r in j0]) for row in B]
    big=[band(v,r/L) for v,r in zip(a,(*R,Q(1)))]
    args=[AD(X,[AD(y,[box(0)]*4) for y in X.d]) for X in seed(big)]
    EE,WW,phi,S=quantities(K,n,*args)
    A=list(R)+[1]
    H=[[[dot(row,[r.d[i].d[j] for r in EE]) for j in range(4)] for i in range(4)] for row in B]
    norms=[sum(H[i][j][k].absmax()*R[j]*A[k] for j in range(3) for k in range(4))/Q(L) for i in range(3)]
    rad=[(sum(a.absmax()*u*v for row,u in zip(block,A) for a,v in zip(row,A))/Q(2*L)) for block in H]
    # B is a rational matrix, with entries given by the midpoints of its
    # rounded enclosures. Check the residual term B E_z - I at the center.
    err=[sum((int(i==j)-dot(row,col)).absmax()*R[j] for j,col in enumerate(
            zip(*(r.d[:3] for r in j0)))) for i,row in enumerate(B)]
    assert all(e < U*r/10**40 for e,r in zip(err,R))
    # beta, R and all inequalities are exact rational numbers.
    z,m,l,x=big
    kap=1+(K-1)*l
    assert z.lo>=32*U//10 and z.hi<=34*U//10
    assert m.lo>=112*U//100 and m.hi<=117*U//100
    assert 98*U//10<=kap.lo and kap.hi<=11*U and 0<l.lo<=l.hi<U
    assert phi.v.v.lo>0 and S.v.v.lo>0
    assert (1-Q(2*(n+1),K*n)-m*phi.v.v).lo>0
    assert EE[1].v.d[3].lo>U//10
    assert 0<2*(a[-1]+Q(1,L)).hi<(n-1)*U
    assert all(u.v.lo<=0<=u.v.hi for u in [*j0,w0])
    assert all(5*(d+e)<r*U for d,e,r in zip(norms,err,R))
    bounds=[int(d+e)+1 for d,e in zip(rad,err)]
    assert all(20*(b+beta*v.absmax())<19*r*U for b,v,r in zip(bounds,s,R))
    u=[beta*v+I(-d,d) for v,d in zip(s,bounds)]
    slope=dot(WW.v.d[:3],u)+I(-U,U)*WW.v.d[3]
    assert slope.lo>U//500
    print(K,'contraction < 1/5; self-map < 19/20; slope lower, ppm',slope.lo//(U//10**6))
    print('remainder upper bounds, ppm', [v//(U//10**6)+1 for v in bounds])
from verify_wide_scale import equations, certify
from contextlib import redirect_stdout
from io import StringIO

def small(K,n,c,q):
    x=[box(Q(y,C)) for y in CENTERS[c]]
    y=x[-1]*q
    phase=(x[-1]+I(-RAD,RAD))*q
    j=phase.lo//U
    assert j==phase.hi//U and 2*(j+1)<q*(n-1)
    x[-1]=y-j
    def eq(X,audit=False):return equations(K,n,q,X,audit,offset=j)
    for i in range(8):
        F=eq(seed(x))
        M=inverse([r.d for r in F])
        dx=[dot(row,[r.v for r in F]) for row in M]
        x=[box((a-b).midpoint()) for a,b in zip(x,dx)]
        if max(u.absmax() for u in dx)<U//10**63:break
    r=RAD
    X=[a+I(-r,r) for a in x]
    J=[row.d for row in eq(seed(X))]
    M=inverse(J)
    f=eq(x)
    assert max(dot(row,f).absmax() for row in M)<r//100
    assert max(sum((int(i==j)-dot(row,col)).absmax()
        for j,col in enumerate(zip(*J))) for i,row in enumerate(M))<U//100
    with redirect_stdout(StringIO()):
        value=eq(X,True)
    return value,X[-1],j

def scan(K,n,c):
    data=[small(K,n,c,q) for q in range(1,64)]
    print(K, 'double sectors',len(data),'min mass * 10^6 >=',min(min(m.lo,U-m.hi) for v,m,j in data)//(U//10**6))
    return data

if __name__=='__main__':
    if not __debug__:raise SystemExit("Keep assertions enabled")
    for K,n,c in [(12,10,5),(11,13,11)]:
        certify(c)
        run(K,n,c)
        data=scan(K,n,c)
        assert all(200*min(m.lo,U-m.hi)>U for _,m,j in data)
    print('PASS: both uniform boxes and 126 finite optima')
