"""Uniform grid stability for K=57 with two candidate optimal sectors.

Run python -B verify_capacity_57_grid.py. Standard library and adjacent scripts.
"""
from fractions import Fraction as Q
from verify_wide import I,U,box
from verify_capacity_57 import K,certify,sector,digits
from verify_capacity_108 import compression

# The coefficient multiplies j*(8-j)/(8*n*n) in Phi, not in 1-nu*Phi.
C_SHARP=Q("0.00040575677600652512756139")
N_MIN=10**15
N_SHARP=10**40
PERTURB=Q(1,10**5)

def curvature(Z,mu,g,x):
    t=1-2*x
    A=(Z-mu)*(Z+1)
    L=Z+1-mu
    q=Z-mu-mu*(Z+1)*g*g
    D=A+mu*t*t
    return -4*L*(2*g*mu*t*(3*A-mu*t*t)+q*(A-3*mu*t*t))/(K*D*D*D)

def expand(t,r):
    return t+I(-r,r)

def localize(N):
    # For any competing full grid partition, every psi <= 5700/n^2.
    assert 5700*PERTURB==Q(K,1000)
    # Outside all four 1/100-neighbourhoods, psi >= 10^-12.
    assert 5700*10**12<N*N
    # Near an endpoint, psi >= 10^-10 times distance.
    assert 5700*10**10<N
    # Near f or q, psi >= 10^-8 times squared distance.
    assert 5700*10**8<10**12

def verify(verbose=False):
    X=certify()
    Z,mu,nu,f,w=X
    p=1-2*(7+f)/K
    g=sector(Z,mu,nu,[(8,(7+f)/8),(49,0)])[2]
    c0=curvature(Z,mu,g,(7+f)/8)
    scaled=c0*nu*nu*p*p
    Z,mu,f=[expand(u,U//10**12) for u in (Z,mu,f)]
    rho=7+f
    q=rho/8
    assert (100*f-5).lo>0 and (6-100*f).lo>0
    assert (100*q-88).lo>0 and (89-100*q).lo>0
    lo,hi,m,M,C,margin=compression(K,7,rho,Z,mu)
    assert (lo-Q(6,10)).lo>0 and (Q(68,100)-hi).lo>0
    D=Z+1-mu
    a=(Z-mu)*(Z+1)
    def qmax(u):
        return (Z-mu-mu*(Z+1)*u*u).absmax()
    lmax=max(qmax(lo),qmax(box(1)))
    first=4*D*(lo*(a-mu)-I(lmax,lmax))/((a+mu)*(a+mu))
    assert (first-6*PERTURB).lo>0
    m1=m-120*PERTURB
    M1=M+120*PERTURB
    margin=m1/2-M1/14-2*C*C/(1+K/Z)
    assert (margin-Q(3,100)).lo>0

    # Values here are Phi, not the normalized slack.
    def phi(j):
        return 1-sector(Z,mu,1,[(j,rho/j),(K-j,0)],False)
    alt=phi(8)
    gaps=[]
    for j in range(9,K+1):
        diff=alt-phi(j)-PERTURB
        assert (diff-Q(1,10000)).lo>0
        gaps.append(diff)

    n=N_MIN
    localize(n)
    assert 10**6*10**9<=n and 57*10**6*1000<n
    # If a full partition is sufficiently close to {0,f,q,1}, its rounded
    # total can equal rho to within 10^-3 only for the two indicated counts.
    best=U
    for ones in range(8):
        for nf in range(58-ones):
            for nq in range(58-ones-nf):
                if (ones,nf,nq) in ((7,1,0),(0,0,8)):
                    continue
                residual=ones+nf*f+nq*q-rho
                distance=max(residual.lo,-residual.hi)
                best=min(best,distance)
    assert 100000*best>199*U

    width=U//10**9
    gbox=I(60*U//100,68*U//100)
    crude=curvature(Z,mu,gbox,expand(q,width))
    assert (crude-Q(2,10000)).lo>0 and (Q(5,10000)-crude).lo>0
    assert all(j*(8-j)<=16 for j in range(8))

    # Sharp estimate at, and near, the full eight-block split.
    Z,mu,f=[expand(X[j],U//10**27) for j in (0,1,3)]
    q=(7+f)/8
    g=sector(Z,mu,1,[(8,q),(49,0)])[2]
    assert N_SHARP>=N_MIN
    sharp=curvature(Z,mu,g,expand(q,U//N_SHARP))
    assert (sharp-C_SHARP).lo>0
    assert (C_SHARP+Q(1,10**27)-sharp).lo>0
    if verbose:
        print("PASS: perturbed compression, margin",digits(I(margin.lo,margin.lo),12))
        print("lower bound on unused perturbed gaps",digits(I(min(x.lo for x in gaps),min(x.lo for x in gaps)),12))
        print("lower bound on rounded mismatch",digits(I(best,best),12))
        print("exact two-type maximum for n >=",N_MIN)
        print("sharp lower coefficient for n >=",N_SHARP,":",digits(box(C_SHARP),26))
        print("limiting coefficient",digits(c0,55))
        print("scaled coefficient",digits(scaled,55))
    return sharp

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Keep Python assertions enabled.")
    verify(True)
