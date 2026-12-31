"""Exact checks for integer round separations. Python 3.9+."""
from fractions import Fraction as Q
from pathlib import Path
from verify_terminal_pair import bounds, sqrtI, rho, U, I, box

def atan_unit(n):
    # Alternating sum, even number of terms; the next term bounds the remainder.
    lower=sum(Q((-1)**i,(2*i+1)*n**(2*i+1)) for i in range(80))
    return I(box(lower).lo,box(lower+Q(1,161*n**161)).hi)
PI=16*atan_unit(5)-4*atan_unit(239)
S=sqrtI(rho)
def nearest(a):
    x=(a.lo+U//2)//U
    assert x==(a.hi+U//2)//U
    return x
def center(T,L=PI/2):
    a=(2*T*S+box(Q('0.971724342')))/L
    return nearest(a*a)
def beta_scale(K):
    # 2 asin(sqrt(rho/K))*sqrt(K), through terms of degree 3 in rho/K
    x=box(rho/K)
    return 2*S*(1+x/6+3*x*x/40+5*x*x*x/112+I(0,(x*x*x*x/(1-x)).hi))
def offset(T,K,L=PI/2):
    return L*sqrtI(K)-T*beta_scale(K)
from functools import lru_cache
@lru_cache(maxsize=1)
def values():
    a,b=Path(__file__).with_name('terminal-grid-data.txt').read_text('ascii').splitlines()
    return bounds(Q(1,24),a),bounds(0,b)

def certify(t,k,L=PI/2,verbose=False):
    assert k>=9000000 and t>=31
    a,b=values()
    d=offset(t,k,L)
    ds=beta_scale(k)
    upper=Q(20*30**3,k)
    lower=Q(400*30**3,k)
    margins=(d-a-upper, a-d+ds-lower, b-d-lower, d+ds-b-upper)
    assert min(e.lo for e in margins)>0, (t,k)
    if verbose:print(t,k,d.digits(24),'margin units 1e-12',min(e.lo for e in margins)*10**12//U)
    return d,margins
if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions on.')
    d,m=certify(50000000,4390584706482524,verbose=True)
    assert d.digits(22)=='0.9717243402860906625619' and min(e.lo for e in m)*10**10>65*U
    for j in range(10):
        t=10**8+j
        for L in (PI/2,PI/3,PI/4,PI/6):
            d,m=certify(t,center(t,L),L,j==0)
    print('PASS: finite integer optima and 40 checks of the family')
