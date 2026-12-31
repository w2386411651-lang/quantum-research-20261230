"""Two rounds, zero error, K=19,27,42,57. Small lengths and safe rounding.
Run python -B verify_capacity_small.py with assertions enabled.
Only the standard library and adjacent modules are needed.
"""
from fractions import Fraction as Q
from verify_wide import box, I, U, AD
from verify_capacity_exceptions import evaluate
import verify_capacity_mixed as mixed
import verify_capacity_57 as seven

N0 = 48
N1 = 10**40
GAIN = 6000
# K: (L, lower bound on -W_f in hundredths, upper bound on W_hh/2
# in millionths, number of adjacent fraction pairs, worst short n).
CASES = {19: (2,236,300,76,32), 27: (3,204,120,79,34),
         42: (5,165,120,80,38), 57: (7,144,15,84,33)}
# For k=1,2: lower bound for I_k, upper bounds for |(E_k)_f|, |(E_k)_hh|/2.
LAYERS = [(Q(37,100), Q(44,100), Q(11,10000)),
          (Q(38,10000), Q(2,100), Q(14,10000))]


def root(K,L):
    if K == 57:
        assert L == 7 and K == seven.K
        X = seven.certify()
        p,r,_,_,E,F = seven.equations(X,True)
    else:
        assert L == mixed.DATA[K][0]
        X = mixed.certify(K)
        p,r,_,_,E,F = mixed.equations(K,X,True)
    Z,mu,nu,f,w = X
    assert mu.lo > 0 and (Z-mu).lo > 0 and Z.hi < 8*U
    assert p.lo > 0 and r.lo > 0 and nu.lo > 0
    # w is the normalized F mass. evaluate() uses an unnormalized vector.
    alpha = w*F[0]/(p*p)
    assert 0 < alpha.lo <= alpha.hi < U
    for residual in (w*F[0]+(1-w)*E[0]-p*p,
                     w*F[1]+(1-w)*E[1]-r):
        assert residual.lo <= 0 <= residual.hi
    # These zeros follow from the defining equations, not from containment.
    a = evaluate(K,L,Z,mu,f)
    b = evaluate(K,L,Z,mu,f,0)
    for u in (a[0], b[0], (1-alpha)*a[1]+alpha*b[1],
              (1-alpha)*a[2]+alpha*b[2]):
        assert u.lo <= 0 <= u.hi
    return Z,mu,f,alpha


def short(K,L,f,expected):
    # Use the concentrated allocation twice, with a reflection between rounds.
    worst = []
    for n in range(1,N0):
        d = n*f.lo//U + 1
        assert (d-1)*U < n*f.lo <= n*f.hi < d*U
        assert 0 < d <= n
        e = Q(d,n)
        p = 1-2*(L+e)/K
        I2 = 4*e*(1-e)/K
        gap = K*(2*p*p-1)**2 + 4*p*p*I2 - 1
        assert gap < -Q(6,10000)
        worst.append((gap,n))
    assert max(worst)[1] == expected


def seed(v,index=None):
    # Forward differentiation twice in the two coordinates f,h.
    inner = AD(v,[box(int(i == index)) for i in range(2)])
    return AD(inner,[AD(t,[box(0)]*2) for t in inner.d])


def derivatives(K,L,Z,mu,f,alpha,u,v):
    t = I(0,(U+N0-1)//N0)
    e = f + t
    # Both branches are valid throughout the full box, for every remainder.
    assert 0 < e.lo <= e.hi < U and 2*(L+e).hi < K*U
    assert (L+e-L*t).lo > 0 and (L+e+L*t).hi < (L+1)*U
    p = 1-2*(L+e)/K
    I2 = 4*e*(1-e)/K
    I1 = 1-p*p-I2
    for mass,(lower,A,B) in zip((I1,I2),LAYERS):
        assert mass.lo > U*lower
        assert A/N0+B/(N0*N0) < lower
    args = (K,L,seed(Z),seed(mu),seed(e,0))
    a = evaluate(*args)
    for j in range(L+1):
        b = evaluate(*args,j,seed(t,1))
        for k,(x,y) in enumerate(zip(a,b)):
            df = (1-alpha)*x.v.d[0] + alpha*y.v.d[0]
            dhh = (1-alpha)*x.d[1].d[1] + alpha*y.d[1].d[1]
            if k == 0:
                assert df.hi < -u*U and dhh.hi < 2*v*U
            else:
                _,A,B = LAYERS[k-1]
                assert df.absmax() < A*U and dhh.absmax() < 2*B*U
    # Correct the two layer masses. Delta and h are each at most 1/N0.
    D,C = u,v
    for lower,A,B in LAYERS:
        D -= (K+8)*(A*A/N0+2*A*B/(N0*N0))/lower
        C += (K+8)*B*B/(N0*N0*lower)
    assert D > GAIN*C > 0 and D > (D//C)*C
    return D,C


def fractions(f,pairs):
    z = f.midpoint()
    assert (f-z).absmax()*N1**2 <= U//10**15
    h = 1/z
    p,q,r,s = 0,1,1,0
    first = []
    while q < N1:
        loss = abs(q*(p-q*z))
        assert loss > Q(4,1000)
        first.append((loss,q))
        k = h//1
        p,q,r,s = k*p+r,k*q+s,p,q
        assert 0 < s < q and abs(p*s-q*r) == 1 and (p-q*z)*(r-s*z) < 0
        if q < N1:
            h = 1/(h-k)
    assert len(first) == pairs
    assert Q(4,1000)-Q(1,10**15) > Q(1,GAIN)
    return min(first)[1]


def verify(K):
    L,uf,vf,pairs,worst = CASES[K]
    Z,mu,f,alpha = root(K,L)
    short(K,L,f,worst)
    D,C = derivatives(K,L,Z,mu,f,alpha,Q(uf,100),Q(vf,10**6))
    q = fractions(f,pairs)
    print('PASS',K,'short cases',N0-1,'remainders',L+1,
          'D/C >',D//C,'adjacent pairs',pairs,'smallest loss at q =',q)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Keep Python assertions enabled.')
    assert 2*N0 < N1 and GAIN >= 6000
    for K in CASES:
        verify(K)
