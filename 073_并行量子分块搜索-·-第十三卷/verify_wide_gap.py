"""Integer certificates of the missing round. Requires verify_wide.py."""
from fractions import Fraction as Q
from math import isqrt
from verify_wide import box,U,I

CASES = (
    (2,11,13,14,1600,1450),
    (2,12,51,62,2368,2320),
    (3,21,267,281,1719,1280),
    (3,22,77,86,2336,2180),
    (4,34,129,133,1474,1080),
    (4,35,103,110,2008,1870),
    (5,50,267,271,1014,969),
    (5,51,103,107,1635,1445),
)

def sqrt(x):
    x=box(x)
    assert x.lo>=0
    return I(isqrt(x.lo*U),isqrt(x.hi*U)+1)

def check(T,K,n,m,lo,hi):
    assert T>=2 and K>=11 and 4*n<4*m<=5*n
    k=K-1
    W=sqrt(Q(K,k))
    s=Q(m-n,n)
    p=1-Q(2*m,K*n)
    t=1-2*s
    sig=sqrt(1-p*p)
    r2=4*s*(1-s)/K
    C=sqrt(k*(1-p*p-r2))
    H=1+(p-t)/C
    d0=p-C/k
    D=sqrt(Q(K,k)-d0*d0)
    assert d0.lo>0
    a,b=box(1),box(0)
    for j in range(1,T):
        sg=b
        a,b=p*a-sig*b,sig*a+p*b
        assert a.lo>0 and b.lo>0
    ast=D/W
    eps=W*b-d0
    e=ast-a
    assert eps.lo>0 and e.lo>0
    low=b/sig*sqrt(r2-2*sig*e/b)-sqrt(2*sg*e/sig)
    high=d0/(W*D)*(sqrt(r2*H*H+20*C*eps)+sqrt(2*eps/C))+sqrt(2*e/ast)
    assert low.lo>lo*U//10000>=hi*U//10000>high.hi
    print(K,n,m,'relaxation',T,'true',T+1,'bounds',low.digits(12),high.digits(12))

if __name__=='__main__':
    if not __debug__:raise SystemExit("Keep Python assertions enabled")
    for row in CASES:check(*row)
    print("PASS: 8 certified families under joint integer scaling")
