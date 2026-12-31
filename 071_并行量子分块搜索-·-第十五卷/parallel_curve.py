"""Exact finite parallel partial-search envelope; see para-curve.md.
All inequality tests use rational arithmetic. Decimal displays are illustrative.
"""
from fractions import Fraction as Q
from functools import lru_cache
from dataclasses import dataclass
from decimal import Decimal,localcontext
import argparse

@lru_cache(maxsize=8192)
def turn(n,m,t):
    """Return cos(t delta), sin(t delta) / sqrt((n-m)/m), delta=2 asin sqrt(m/n)."""
    assert 0<m<=n and t>=0
    x,y,d=1,0,1
    a,b,c=n-2*m,2,n
    while t:
        if t&1:x,y,d=x*a-(n-m)*m*y*b,x*b+y*a,d*c
        t>>=1
        if t:a,b,c=a*a-(n-m)*m*b*b,2*a*b,c*c
    return Q(x,d),Q(m*y,d)

def cross(f):
    j=1
    while not f(j):j*=2
    i=j//2
    while i+1<j:
        k=(i+j)//2
        if f(k):j=k
        else:i=k
    return j

@dataclass(frozen=True)
class Bound:
    K:int
    U:Q
    D:Q
    kind:str

    def admits(self,goal):
        """Envelope reaches a rational success level. Not a feasibility claim for a strict bound."""
        d=(1-Q(goal))*self.K/(self.K-1)
        h=self.U**2-self.D-d
        return self.U<=0 or h<=0 or h**2<=4*d*self.D

    def value(self):
        if self.admits(1):return Decimal(1)
        with localcontext() as ctx:
            ctx.prec=36
            dec=lambda z:Decimal(z.numerator)/Decimal(z.denominator)
            v=dec(self.U**2-self.D)/(dec(self.U)+dec(self.D).sqrt())
            return 1-(self.K-1)*v**2/self.K

class Curve:
    def __init__(self,K,n,m):
        if min(K,n,m)<1 or K<2 or m>n:raise ValueError('K>=2 and 1<=m<=n required')
        self.K,self.n,self.m=K,n,m
        N=K*n;k=K-1
        def full(t):
            p,b=turn(N,m,t)
            return p<=b
        self.G=cross(full)
        self.l=0
        self.valid=True
        if K==2 or m==n:return
        def cutoff(t):
            x,y=turn(n,m,t)
            return 2*k*(x-y)<=K-2
        self.l=cross(cutoff)
        assert 1<=self.l<=self.G
        x,y=turn(n,m,self.l)
        self.A=(K-2+2*x)/K
        C=(K-2-2*k*x)/K
        self.W2=Q(K,k)-self.A**2
        self.H=C*C/(k*self.W2)
        j=m%K
        self.low=Q(j*(K-j),m*(N-m));self.high=Q(k*m,N-m)
        self.valid=self.low<=self.H
        assert 0<=self.H<=self.high and self.low<=self.high

    def at(self,t):
        if t<0:raise ValueError('budget must be nonnegative')
        K,n,m=self.K,self.n,self.m
        def end(u):return Bound(K,Q(u),Q(0),'exact')
        if t==0:return end(1)
        if t>=self.G:return end(0)
        if K==2:
            hit=cross(lambda i:turn(n,m,i)[0]<=0)
            return end(0 if t>=hit else turn(n,m,t)[0])
        if m==n:
            x,y=turn(K*n,m,t)
            return end(x-y)
        if t<=self.l:return end((K-2+2*turn(n,m,t)[0])/K)
        x=turn(K*n,m,t-self.l)[0]
        u=self.A*x;d=(1-x*x)*self.W2
        label='exact' if self.valid else ('strict' if u>=0 and u*u>=d else 'upper')
        return Bound(K,u,d,label)

    def first(self,target):
        target=Q(target)
        if not 0<=target<=1:raise ValueError('target must be in [0,1]')
        if target*self.K<=1:return 0
        lo,hi=0,self.G
        while hi-lo>1:
            i=(hi+lo)//2
            if self.at(i).admits(target):hi=i
            else:lo=i
        return hi

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ('K','n','m'):ap.add_argument(name,type=int)
    group=ap.add_mutually_exclusive_group()
    group.add_argument('--budget',type=int)
    group.add_argument('--target',type=Q,default=Q(1))
    args=ap.parse_args()
    c=Curve(args.K,args.n,args.m)
    if c.l:
        print('Local cutoff',c.l,'ratio test',c.valid)
        if max(c.H.numerator.bit_length(),c.H.denominator.bit_length())<1800:
            print('Admissible ratio',c.low,c.high,'target',c.H)
    t=args.budget
    if t is None:
        t=c.first(args.target)
        print('Minimum rounds' if c.at(t).kind=='exact' else 'Lower bound on rounds',t)
    b=c.at(t)
    print('Rounds',t,'probability',{'strict':'strict upper bound','upper':'upper bound',
                                  'exact':'optimum'}[b.kind],b.value())
    if max(b.U.numerator.bit_length(),b.D.numerator.bit_length())<1800:
        print('Exact envelope 1-(K-1)/K*max(U-sqrt(D),0)^2', 'U',b.U,'D',b.D)
