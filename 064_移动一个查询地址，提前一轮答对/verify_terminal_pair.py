"""Uniform terminal mixing, ratio 13/12. Python 3.9+, standard library."""
from fractions import Fraction as Q
from verify_wide import I,U,box,AD,inverse,dot
rho=Q(13,12)
f=Q(1,12)
def seg(a,b):
    return I(box(Q(a)).lo,box(Q(b)).hi)

def part(x,Z,u,v):
    D=Z*(Z+v-u)-4*u*v*x*(1-x)
    p=x*(Z+(v-u)*x)/D
    A=Z+2*v*x
    B=Z-2*u*x
    W=x*(1-x)/(D*D)
    return p,(p*(2*Z+v-u)-x)/D,W*A*A,W*B*B

def total(xx,Z,u,v):
    a,b=[part(x,Z,u,v) for x in xx]
    return [x+y for x,y in zip(a,b)]


def sqrtI(x):
    from math import isqrt
    a=box(x)
    assert a.lo>=0
    return I(isqrt(a.lo*U),isqrt(a.hi*U)+1)
def absolute(x):
    return I(0,x.absmax())
def lengths(X,O):
    return sqrtI(X-O),sqrtI(O)
def delta(a,b):
    return sum(absolute(x-y) for x,y in zip(a,b))
def dynamic(n,Z,u,v):
    # Independent: all integer allocations, including unused slots.
    m=n*13//12
    a=[part(Q(i,n),Z,u,v)[0].hi for i in range(1,n+1)]
    dp=[0]
    for t in range(1,m+1):
        dp.append(max(dp[-1],max(x+dp[t-i-1] for i,x in enumerate(a[:t]))))
    return dp[m]

def bounds(s,data,show=False):
    N=30
    a=[box(Q(int(x),10**17)) for x in data.split()]
    assert len(a)==2*N+1
    t=a[-1]
    assert 0<t.lo<t.hi+1<=U
    err=box(0)
    dist=box(0)
    val=box(0)
    prev=lengths(1,f*(1-f)/rho)
    for i in range(N):
        Z=a[i]
        u=box(0) if i==0 else a[N+i-1]
        v=a[N+i]
        assert (Z-u).lo>0 and (Z+v).hi<2*U
        p,X,R,O=total([1,f],Z,u,v)
        upper=I(p.hi,p.hi)
        if i<N-1:
            assert seg('1.02','1.06').lo<=Z.lo<=Z.hi<=seg('1.02','1.06').hi
            assert 0<v.lo<=v.hi<=232*U//1000
            assert u.lo>=0 and (56*v-100*u).lo>=0
        else:
            for x,c,r in [(Z,'1.02908',8),(u,'.22927',8),(v,'.511315',8)]:
                assert (x-box(Q(c))).absmax()<=r*U//10**5
            F=total([rho/2+s,rho/2-s],Z,u,v)
            upper=I(max(upper.hi,F[0].hi),max(upper.hi,F[0].hi))
            p,X,R,O=[x+t*(y-x) for x,y in zip([p,X,R,O],F)]
        assert dynamic(12 if s else 24,Z,u,v)==upper.hi
        dist+=delta(prev,lengths(X,R))
        prev=lengths(X,O)
        val+=Z+upper-2*sqrtI(rho)
        err+=upper-p+2*dist*dist
    val+=v+1/(4*v)
    diff=absolute(prev[0]-1/(2*v))+dist
    err+=v*diff*diff
    assert err.hi*10**16<3*U and dist.hi*10**10<5*U
    if show:print("terminal distance and score error (upper bounds)",dist.hi/U,err.hi/U)
    return I(val.lo-err.hi,val.hi)
def certify_pairs():
    from pathlib import Path
    a,b=Path(__file__).with_name('terminal-grid-data.txt').read_text('ascii').splitlines()
    first=bounds(Q(1,24),a,True)
    second=bounds(0,b,True)
    dens=(second-first)/(2*sqrtI(rho))
    print("PASS",first.digits(15),second.digits(15),dens.digits(14))
    assert first.digits(15)=='0.971724333577836'
    assert second.digits(15)=='0.971724349937073'
    assert dens.digits(14)=='0.00000000785872'
    assert first.lo>971724333577836*(U//10**15)
    assert second.lo>971724349937073*(U//10**15)
    assert dens.lo>785872*(U//10**14)
    return first,second,dens

if __name__=='__main__':
    if not __debug__:raise SystemExit("Keep assertions enabled")
    certify_pairs()
