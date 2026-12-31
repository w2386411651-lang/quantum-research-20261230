"""Bounds for local curvatures and the limiting phase law, with integer intervals."""
from fractions import Fraction as Q
from verify_wide import AD, I, U, C, RAD, box, dot
from verify_wide_scale import CENTERS, certify

def seed(inputs):
    return [AD(x,[box(int(i==j)) for j in range(len(inputs))]) for i,x in enumerate(inputs)]

def fun(K,n,Z,mu,l,x):
    k=K-1
    P=1-Q(2*(n+1),K*n)
    r2=Q(4*(n-1),K*n*n)
    w=(1/l-1)/k
    kap=1+k*l
    F=G=H=0
    for t,N in [(1-2*(1+x)/n,1),(2*x/n-1,1),(1,K-2)]:
        d=1-t*t
        D=Z*(Z+1-mu)-mu*d
        h=Q(N,K)
        F+=h*(Z+1-mu-d)/D
        G+=h*(Z+1-mu+mu*d)/D
        H+=h*t*(Z+1-mu)/D
    nu=1/(F-H*H/(G+1/kap))
    return w*(nu*P*P+mu*r2-Z-1)

def det(A):
    if len(A)==1:return A[0][0]
    return sum((-1)**i*a*det([row[:i]+row[i+1:] for row in A[1:]])
               for i,a in enumerate(A[0]))

def details(case):
    k0,n=[(12,10),(11,13)][case//6]
    v=[int(a*(U//C)) for a in CENTERS[case]]
    inputs=seed([I(c-RAD,c+RAD) for i,c in enumerate(v) if i!=2])
    # value, gradient and all second derivatives from nested first derivatives
    args=[AD(X,[AD(y,[box(0)]*4) for y in X.d]) for X in inputs]
    s=fun(k0,n,*args)
    assert all(x.lo<=0<=x.hi for x in s.v.d)
    J=[x.d for x in s.d]
    L=[[-u for u in row] for row in J]
    for i in range(1,4):
        assert det([r[:i] for r in L[:i]]).lo>0
    a=J[3][3]
    Qmat=[r[:] for r in L]
    Qmat[3][3]=box(0)
    H=[r[:3] for r in L[:3]]
    b=-det(Qmat)/det(H)
    assert a.lo>0 and b.lo>0
    tau=a/(2*(a+b))
    avg=2*((a+b)*tau*tau*tau/6+a/24 - a*tau*tau/4+a*tau*tau*tau/6-a*a*(Q(1,2)-tau)*(Q(1,2)-tau)*(Q(1,2)-tau)/(6*b))
    factor=Q(k0-1,k0)
    print(k0,'A',a.digits(24),'B',b.digits(24),'cutoff',tau.digits(22))
    print('upper', (factor*a/8).digits(24),'mean', (factor*avg).digits(24))
    return a,b,tau

if __name__=='__main__':
    if not __debug__:raise SystemExit("Keep assertions enabled.")
    for i in (5,11):
        certify(i)
        details(i)
