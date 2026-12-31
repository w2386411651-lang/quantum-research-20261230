"""One-parameter frontier for quantum partial search with abstention.

Python 3.11+, no external library. Keep exact.py in the same folder.
R is probability of no answer, not probability of an incorrect answer.
"""
from fractions import Fraction as Q
from dataclasses import dataclass
from math import isqrt
from functools import lru_cache
import argparse
from exact import turn,solve,validate

@dataclass(frozen=True)
class Quad:
    """a + b sqrt(d), with rational data."""
    a: Q
    b: Q=Q(0)
    d: Q=Q(0)

    def other(self,x):
        if not isinstance(x,Quad):
            x=Quad(Q(x))
        assert self.d==x.d or not self.b or not x.b
        return x
    def __add__(self,x):
        x=self.other(x)
        return Quad(self.a+x.a,self.b+x.b,self.d if self.b else x.d)
    __radd__=__add__
    def __neg__(self):
        return Quad(-self.a,-self.b,self.d)
    def __sub__(self,x):return self+(-x)
    def __rsub__(self,x):return -self+x
    def __mul__(self,x):
        x=self.other(x)
        d=self.d if self.b else x.d
        return Quad(self.a*x.a+self.b*x.b*d,self.a*x.b+self.b*x.a,d)
    __rmul__=__mul__
    def __truediv__(self,x):return self*(1/Q(x))
    def sign(self):
        a,b,d=self.a,self.b,self.d
        if not b or not d:return (a>0)-(a<0)
        if b<0:return -(-self).sign()
        if a>=0:return 1
        t=b*b*d-a*a
        return (t>0)-(t<0)
    def bounds(self,bits=100):
        if not self.b or not self.d:return self.a,self.a
        x,y=sqrt_bounds(self.d,bits)
        if self.b<0:x,y=y,x
        return self.a+self.b*x,self.a+self.b*y

def sqrt_bounds(q,bits=100):
    assert q>=0
    m=1<<bits
    i=isqrt(q.numerator*m*m//q.denominator)
    return Q(i,m),Q(i+(i*i*q.denominator!=q.numerator*m*m),m)

@dataclass(frozen=True)
class Route:
    p: Quad
    s: Quad
    global_steps: int
    local_steps: int
    kappa: Quad|None=None

    def reject(self):
        return self.p*self.p-self.s*self.s

@lru_cache(256)
def saturated(K,b,T):
    return solve(K,b,T).meets(1)


def route(K,b,T,lam):
    """For T below exact depth. Output exact in a single quadratic field."""
    validate(K,b,T)
    lam=Q(lam)
    if not 0<=lam<=1 or saturated(K,b,T):
        raise ValueError("require lambda in [0,1] and T below exact depth")
    h,m,N=K-1,K*(b-1),K*b
    if T==0 or b==1:
        p,s=turn(N,T)
        return Route(Quad(p),Quad(s),T,0)
    if K==2:
        x,_=turn(b,T)
        return Route(Quad((1+x)/2),Quad((1-x)/2),0,T)
    for n in range(T):
        x,y=turn(b,n)
        A=(h-lam+(1+lam)*x)/K
        C=(h-lam-h*(1+lam)*x)/K
        Bm=(1+lam)*(b-1)*y
        L=A+Bm
        j=T-n
        p,s=turn(N,j)
        assert p>s>0 and (C<0 or lam==n==0)
        wm=h*s*L-(p-m*s)*C
        wp=h*s*(A-Bm)-(p+m*s)*C
        assert wp>=0
        kappa=None
        if j==1 or wm>=0:
            P,Y,Z=Quad(p),Quad(s),Quad(s)
        else:
            p,s=turn(N,j-1)
            H=m+1
            g=2*(p+(m-h)*s)/N
            test=h*(s+g)*L-(p-g-m*(g-s))*C
            if test<0:continue
            t=p-s
            D=h*L*L+H*C*C
            d=Quad(Q(0),Q(-1),h*L*L*(H-m*t*t)/D)
            P=(m*t+d)/H
            Y=d*C/(h*L)
            Z=(t-d)/H
            kappa=(N*(p-P)/2-p-m*s)/(h*s)
            assert (kappa+1).sign()>=0 and (1-kappa).sign()>=0
            j-=1
        pf=((h+x)*P+h*(1-x)*Y)/K-(b-1)*y*Z
        sf=P+Y-pf
        assert (pf-sf).sign()>0 and sf.sign()>0
        return Route(pf,sf,j,n,kappa)
    raise AssertionError("no route")

def bounds(K,b,T,R,lam,bits=100):
    """Certified lower and upper bounds on joint wrong-answer probability."""
    R,lam=Q(R),Q(lam)
    if not 0<=R<=1 or bits<1:raise ValueError("invalid R or precision")
    f=route(K,b,T,lam)
    p,s=f.p,f.s
    d=lam*p-s
    z=p*p-lam*p*s-R
    lower=Q(0)
    if d.sign()>0 and z.sign()>0:
        num=(d*z).bounds(bits)[0]
        den=(lam*p).bounds(bits)[1]
        lower=max(Q(0),num/den)
    upper=Q(0)
    if (f.reject()-R).sign()>0:
        x=sqrt_bounds((p*p-R).bounds(bits)[1],bits)[1]
        upper=(x-s.bounds(bits)[0])**2
    factor=Q(K-1,K)
    assert lower<=upper
    return factor*lower,factor*upper

def minimize(K,b,T,R,bits=64):
    """Return (joint error lower, upper, lambda used for upper, route)."""
    validate(K,b,T)
    R=Q(R)
    if not 0<=R<=1 or bits<1:raise ValueError("invalid R or precision")
    if saturated(K,b,T):return Q(0),Q(0),None,None
    if T==0:
        e=Q(K-1,K)*(1-R)
        return e,e,Q(1),route(K,b,T,1)
    a,c=Q(0),Q(1)
    for step in range(bits*2+120):
        lam=c if step==0 else (a+c)/2
        f=route(K,b,T,lam)
        if step==0 or step>=bits//2 or (f.reject()-R).sign()<=0:
            lo,hi=bounds(K,b,T,R,lam,bits+64+step)
            if hi-lo<=Q(1,1<<bits):
                return lo,hi,lam,f
        if (lam*f.p-f.s).sign()<0 or ((1-lam*lam)*f.p*f.p-R).sign()>0:
            a=lam
        else:
            c=lam
    raise ArithmeticError("increase precision and use bounds explicitly")

def zero_error(K,b,T,bits=64):
    """Enclose the minimum refusal rate at zero error."""
    validate(K,b,T)
    if bits<1:raise ValueError("invalid precision")
    if saturated(K,b,T):return Q(0),Q(0)
    if T==0:return Q(1),Q(1)
    a,c=Q(0),Q(1)
    lower,upper=Q(0),Q(1)
    for i in range(bits*2+120):
        lam=c if i==0 else (a+c)/2
        f=route(K,b,T,lam)
        p,s=f.p,f.s
        upper=min(upper,f.reject().bounds(bits+64+i)[1])
        if (lam*p-s).sign()>=0:
            lower=max(lower,(p*p-lam*p*s).bounds(bits+64+i)[0])
            c=lam
        else:a=lam
        assert upper>=lower
        if upper-lower<=Q(1,1<<bits):return lower,upper
    raise ArithmeticError("increase precision")

def show(interval,digits):
    m=10**digits
    x,y=interval
    low=(x*m)//1
    high=-((-y*m)//1)
    def fmt(n):return ("-" if n<0 else "")+f"{abs(n)//m}.{abs(n)%m:0{digits}d}"
    return "["+fmt(low)+", "+fmt(high)+"]"

if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for k in ['K','b','T']:a.add_argument(k,type=int)
    a.add_argument('--reject',type=Q,default=Q(0))
    a.add_argument('--digits',type=int,default=12)
    o=a.parse_args()
    if not 1<=o.digits<=250:raise SystemExit("digits must be 1..250")
    n=o.digits*4+10
    lo,hi,l,f=minimize(o.K,o.b,o.T,o.reject,n)
    print("Minimum joint error",show((lo,hi),o.digits))
    print("Minimum rejection at zero error",show(zero_error(o.K,o.b,o.T,n),o.digits))
    if f:
        print("Witness: global, bridge, local",f.global_steps,int(f.kappa is not None),f.local_steps)
        print("Witness lambda",str(l))
        if f.kappa is not None:print("Bridge coefficient",show(f.kappa.bounds(n),o.digits))
