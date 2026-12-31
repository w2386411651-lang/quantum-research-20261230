"""Exact certificate for the K=11, T=2 zero-error capacity threshold.

Python 3.9+, standard library and adjacent scripts. Keep assertions enabled.
"""
from fractions import Fraction as Q
from math import isqrt
from verify_wide import box, I, AD, U, inverse, dot
from verify_wide_scale import blockpair, poly

K = 11
k = 10


def equations(z,details=False):
    Z,mu,nu,e,x = z
    b = 1/e
    data = [Z,mu,nu,Q(1),x]   # lambda = 1 exactly, kappa = 11
    p = 1-2*(1+e)/K
    r2 = 4*e*(1-e)/K
    slack,(X,R,S,Y) = blockpair(K,b,data,x)
    r0,r1,r2d = [blockpair(K,b,data,Q(j),True) for j in range(3)]
    y1 = 4*e*(1-2*e)
    y2 = 8*e*(1-3*e)
    y = 4*x*e*(1-(1+x)*e)
    A = ((r2d-r0)/y2-(r1-r0)/y1)/(y2-y1)
    B = (r1-r0)/y1-A*y1
    if details:
        return p,r2,A,X,R,S,Y
    return [slack,2*A*y+B,X-p*p,R-r2,Y-k*S]


def jacobian(z):
    args = [AD(x,[box(int(i==j)) for j in range(5)]) for i,x in enumerate(z)]
    return [r.d for r in equations(args)]


# Coordinates Z, mu, nu, epsilon = c-1, x, all divided by 10^100.
SCALE = 10**100
RADIUS = U//10**95
CENTER = [
    32246430603131124478343177571278910690706399113505170397427929347107813320102090725490182891357147645,
    11250844648163398471335879838305046907387059810166832620749943339554727507948612360500402652640964686,
    64943250165281412423960715583157446496545764506179521905371698597890123756920941605187793239824683992,
    798116914643285627787652041149151297195948052558152931581373801823724371340373242004725809699189604,
    184021143525206997816580980499283863707738044028991604875161597815402595250231753443163433452187523,
]
N_BLOCK = 38669629832973598183262668231985341368556
EXTRA = 3086288565269084072892214647090793234545
J = 56794235102958730541733934075439527060


def digits(x,n=40):
    """Truncate only if the entire enclosing interval gives the same result."""
    assert 0<n<=110 and x.lo>=0
    v = U//(10**n)
    a = x.lo//v
    assert a==x.hi//v
    return str(a//(10**n))+"."+str(a%(10**n)).zfill(n)


def certify():
    assert K==k+1==11 and U==10**110 and SCALE==10**100 and RADIUS==U//10**95
    centers = [a*(U//SCALE) for a in CENTER]
    intervals = [I(a-RADIUS,a+RADIUS) for a in centers]
    J = jacobian(intervals)
    M = inverse(J)
    residual = equations([I(a,a) for a in centers])
    corr = max(dot(row,residual).absmax() for row in M)
    slope = max(sum((int(i==j)-dot(row,col)).absmax()
                    for j,col in enumerate(zip(*J))) for i,row in enumerate(M))
    assert corr<RADIUS//100 and slope<U//100
    Z,mu,nu,e,x = intervals
    p,r2,A,X,R,S,Y = equations(intervals,True)
    assert (13*e-1).lo>0 and (9-100*e).lo>0
    assert (100*x-1).lo>0 and (1-50*x).lo>0
    b = 1/e
    assert (b-5).lo>0 and (b-1-2*x).lo>0
    assert (5*Z-16).lo>0 and (17-5*Z).lo>0
    assert (25*mu-28).lo>0 and (117-100*mu).lo>0
    assert (nu-6).lo>0 and (7-nu).lo>0
    assert (nu*p-mu-4).lo>0 and (10*A-1).lo>0
    assert min(t.lo for t in (X,1-X-R,R,S,Y,1-S-Y))>0
    assert (nu*p*p+mu*r2-Z-1).lo<=0<=(nu*p*p+mu*r2-Z-1).hi
    # Additional endpoint conditions in the compression lemma.
    lo,hi = Q(14,13),Q(109,100)
    assert Q(4,5)<=1-2*hi/K<=1-2*lo/K<=Q(49,60)
    assert 4*Q(117,100)*hi/(K*Q(4263,500))<Q(3,50)
    assert 2*hi/3<Q(11,15)
    print("PASS: interior root and strict inequalities")
    for name,a in [("c",1+e),("b",b),("x",x),("f1",e*(1+x)),("f2",1-e*x),
                   ("A",A),("p",p),("input 0",X),("input 1",1-X-R),
                   ("input 2",R),("output 0",S),("output 1",Y),
                   ("output 2",1-S-Y),("nu*p-mu",nu*p-mu)]:
        print(name,digits(a))
    return intervals


def check_lower(box_root):
    n,d,j = N_BLOCK,EXTRA,J
    Z = Q(CENTER[0],SCALE)+Q(15,100000*n)
    mu = Q(CENTER[1],SCALE)+Q(375,100000*n)
    e = Q(d,n)
    p = 1-2*(1+e)/K
    r = 4*e*(1-e)/K
    nu = (Z+1-mu*r+Q(1,10000*n*n))/(p*p)
    assert Q(16,5)<Z<Q(17,5) and Q(28,25)<mu<Q(117,100)
    assert Q(14,13)<1+e<Q(109,100) and nu*p>mu>0
    assert 0<2*j<2*(j+1)<n-d
    data = [Z,mu,nu,Q(1),0]
    A,B,G = poly(K,Q(n,d),data)
    assert A>Q(1,10)
    for y,sig in ((j,-1),(j+1,1)):
        arg = Q(4*y*(n-d-y),n*n)
        slack = blockpair(K,1/e,data,Q(y,d),True)
        assert A*arg*arg+B*arg+G==slack
        assert slack*n*n>Q(1,100) and sig*(2*A*arg+B)>0
    diff = (d-n*box_root[3])*n
    assert (diff-Q(203,10000)).lo>0 and (Q(205,10000)-diff).lo>0
    phase = n*box_root[3]*box_root[4]-j
    assert phase.lo>0 and phase.hi<U
    print("PASS: ceiling m =",n+d,"scaled gap",digits(diff,8))
    return Z,mu


def root_box(x):
    u = isqrt((x.numerator*U*U)//x.denominator)
    assert u*u<=x*U*U<(u+1)*(u+1)
    return I(u,u+1)


def check_upper(Z,mu):
    n,d,j = N_BLOCK,EXTRA+1,J
    e = Q(d,n)
    p = 1-2*(1+e)/K
    r = 4*e*(1-e)/K
    assert d+j<=n and j>0
    G=H=0
    parts = []
    for count,num in ((d+j,1),(n-j,1),(0,K-2)):
        t = 1-Q(2*count,n)
        delta = 1-t*t
        D = (Z-mu)*(Z+1)+mu*t*t
        weight = Q(num,K)
        G += weight*(Z+1-mu*t*t)/D
        H += weight*t*(Z+1-mu)/D
        parts.append((t,delta,D,weight))
    gamma = H/(G+Q(1,K))
    mean=second=inside=0
    coords = []
    for t,delta,D,weight in parts:
        v = (Z-mu+t*t-gamma*t*(Z+1-mu))/D
        u = (t-gamma*(Z+1))/D
        mean += weight*v
        second += weight*v*v
        inside += weight*delta*u*u
        coords.append((t,delta,v,u,weight))
    assert min(1-p*p-r,r,second-mean*mean,inside)>0
    a = root_box((1-p*p-r)/(second-mean*mean))
    b = root_box(r/inside)
    out = out2 = box(0)
    for t,delta,v,u,weight in coords:
        L = t*(p+a*(v-mean))+b*(delta*u)
        out += weight*L
        out2 += weight*L*L
    gain = n*(out2-K*out*out)
    print("negative signed gap times n =",digits(gain,40))
    assert (gain-3).lo>0 and (4-gain).lo>0
    print("PASS: exact minimum M(n) =",n+d)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Keep Python assertions enabled.")
    check_upper(*check_lower(certify()))
