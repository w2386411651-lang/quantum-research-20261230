"""Integer interval certificates for the final unchanged multiplier."""
from fractions import Fraction as Q
from verify_wide import I, U, C, RAD, box, dot, inverse
from verify_wide_hessian import seed
from verify_wide_scale import CENTERS, certify, blockpair
from verify_wide_large import one

def single(K,n,c,q,j):
    eq=lambda X:one(K,n,q,j,X)
    x=[box(Q(v,C)) for v in CENTERS[c][:-1]]
    for i in range(9):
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
    P=one(K,n,q,j,X,True)
    return P,X

def check(K,n,c,q):
    b=CENTERS[c][-1]*(U//C)
    x=I(b-RAD,b+RAD)
    delta=x*q
    j=(delta.lo+U//2)//U
    assert j==(delta.hi+U//2)//U and 0<j<q
    P,X=single(K,n,c,q,j)
    d=delta-j
    assert d.lo*d.hi>0
    sgn=1 if d.lo>0 else -1
    def sign(l):
        # R(y) evaluated at the next refined-grid point toward x_*.
        assert 0<j*l+sgn<l*q
        a=blockpair(K,n,X+[0],Q(j*l+sgn,l*q),True)
        assert a.lo*a.hi>0
        return a.lo>0
    left=1
    assert sign(left)
    while sign(2*left):
        left*=2
    right=left*2
    while right-left>1:
        mid=(left+right)//2
        if sign(mid):left=mid
        else:right=mid
    assert sign(left) and not sign(left+1)
    print(K,q,j,left,q*left,q*(left+1),P.digits(36))
    return left

if __name__=='__main__':
    if not __debug__:raise SystemExit("Keep assertions enabled")
    for K,n,c,items in [(12,10,5,[1290,430,143482,905757]),(11,13,11,[1284,6728,341125])]:
        certify(c)
        for q in items:check(K,n,c,q)
