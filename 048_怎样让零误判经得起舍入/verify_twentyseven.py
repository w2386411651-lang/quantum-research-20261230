"""Independent rational checks for three-query search, K=3 and b=9.
Run with Python 3.11+ and assertions enabled. Only the standard library is used.
"""
from fractions import Fraction as Q
from math import isqrt
from dataclasses import dataclass

@dataclass(frozen=True)
class I:
    l: Q
    u: Q
    @staticmethod
    def wrap(x):
        return x if isinstance(x,I) else I(Q(x),Q(x))
    def __add__(self,x):
        x=I.wrap(x)
        return I(self.l+x.l,self.u+x.u)
    __radd__=__add__
    def __neg__(self):return I(-self.u,-self.l)
    def __sub__(self,x):return self+(-x)
    def __rsub__(self,x):return -self+x
    def __mul__(self,x):
        x=I.wrap(x)
        v=[a*b for a in (self.l,self.u) for b in (x.l,x.u)]
        return I(min(v),max(v))
    __rmul__=__mul__
    def __truediv__(self,x):
        x=I.wrap(x)
        assert x.l>0
        return self*I(1/x.u,1/x.l)
    def __rtruediv__(self,x):return I.wrap(x)/self
    def sqrt(self):
        assert self.l>0
        m=1<<360
        def root(x):return isqrt(x.numerator*m*m//x.denominator)
        return I(Q(root(self.l),m),Q(root(self.u)+1,m))
    def inside(self,a,b):
        assert Q(a)<self.l<=self.u<Q(b),(a,b,self)

def lengths(t):
    D=3686+2944*t+5819*t*t
    w=(3686/D).sqrt()
    p=(4232-(1843+736*t)*w)/6075
    s=(1472+(1472+5819*t)*w)/12150
    return p,s,w

def enclosure():
    t=I(Q(19,20),Q(1))
    p,s,w=lengths(t)
    k=(27*(73+46*t)*w-1679)/200
    g=(73+(73+46*t)*w)/675
    P=Q(25,27)-g
    Z=g-Q(2,27)
    Y=(23*t-4)*w/54
    j=2*(P-2*Y+24*Z)/27
    w.inside('.544','.561')
    k.inside('.17','.63')
    g.inside('.202','.208')
    P.inside('.717','.725')
    Y.inside('.179','.198')
    Z.inside('.127','.134')
    j.inside('.24','.27')
    p.inside('.44','.49')
    s.inside('.42','.47')
    h=2*(1+t)/27
    assert (1/w-h/Z).l>0 and (t*j-2*h*s).l>0
    ds=19282050*w/(12150*(3686+2944*t+5819*t*t))
    ds.inside('0','.08')
    def f(x):
        a,b,_=lengths(I.wrap(x))
        return a*x-b
    assert f(t.l).u<0 and f(t.u).l>0
    print('Whole-interval signs and endpoint comparisons PASS.')

def probabilities():
    l,u=Q(976,1000),Q(977,1000)
    def difference(q):
        p,s,_=lengths(I.wrap(q))
        assert (q*p-s).l>0
        return (1-q*q)*p*p-Q(1,100)
    assert difference(l).l>0 and difference(u).u<0
    for _ in range(100):
        m=(l+u)/2
        d=difference(m)
        if d.l>0:l=m
        else:
            assert d.u<0
            u=m
    t=I(l,u)
    p,s,_=lengths(t)
    E=Q(2,3)*(t*p-s)*(t*p-s)
    E.inside('.00003320991714439648','.00003320991714439649')
    print('E in (0.00003320991714439648, 0.00003320991714439649).')
    l,u=Q(19,20),Q(1)
    for _ in range(100):
        v=(l+u)/2
        p,s,_=lengths(I.wrap(v))
        if (v*p-s).l>0:u=v
        else:
            assert (v*p-s).u<0
            l=v
    t=I(l,u)
    p,s,_=lengths(t)
    crit=(1-t*t)*p*p
    crit.inside('.016337840822062421','.016337840822062422')
    print('R* in (0.016337840822062421, 0.016337840822062422).')
    m=Q(5,6)
    t=(7372*m-2944)/(5819-3686*m*m)
    w=1/(1+t*m)
    p=(4232-(1843+736*t)*w)/6075
    s=(1472+(1472+5819*t)*w)/12150
    assert t==Q(57588,58667) and t*p>s
    assert w*w*(3686+2944*t+5819*t*t)==3686
    assert (1-t*t)*p*p==Q(6278934802440625,799043474391628489)
    assert Q(2,3)*(t*p-s)**2==Q(47215892117400,799043474391628489)
    print('Rational specialization PASS.')
class Poly(tuple):
    """Rational coefficients, constant first. Zero has no coefficients."""
    def __new__(cls,a=()):
        if isinstance(a,(Q,int)):a=(a,)
        a=list(map(Q,a))
        while a and not a[-1]:a.pop()
        return super().__new__(cls,a)
    def __call__(self,t):
        v=Q(0)
        for x in reversed(self):v=v*t+x
        return v
    def __neg__(self):return Poly(-a for a in self)
    def __add__(self,b):
        b=Poly(b)
        c=list(self)+[Q(0)]*max(len(b)-len(self),0)
        for i,t in enumerate(b):c[i]+=t
        return Poly(c)
    __radd__=__add__
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return -self+b
    def __mul__(self,b):
        b=Poly(b)
        c=[Q(0)]*(len(self)+len(b)-1)
        for i,a in enumerate(self):
            for j,y in enumerate(b):c[i+j]+=a*y
        return Poly(c)
    __rmul__=__mul__
    def derivative(self):return Poly(i*x for i,x in enumerate(self) if i)
    def divrem(self,b):
        if not b:raise ZeroDivisionError
        a=list(self)
        q=[Q(0)]*(len(a)-len(b)+1)
        while len(a)>=len(b):
            i=len(a)-len(b)
            q[i]=v=a[-1]/b[-1]
            for j,t in enumerate(b):a[i+j]-=t*v
            while a and not a[-1]:a.pop()
        return Poly(q),Poly(a)
    def monic(self):return self*(1/self[-1]) if self else self
    def gcd(self,b):
        a=self
        while b:a,b=b,a.divrem(b)[1]
        return a.monic()
    def simple(self):return self.divrem(self.gcd(self.derivative()))[0].monic()

X=Poly([0,1])

def identities():
    D=3686+2944*X+5819*X*X
    L=73+46*X
    # pairs denote A(t)+B(t) w. Clear D for all squared identities.
    g0,g1=Q(73,675),L*Q(1,675)
    Y1=(23*X-4)*Q(1,54)
    a,b=Q(25,27),Q(2,27)
    k0,k1=Q(-1679,200),27*L*Q(1,200)
    assert 2*(a+24*b+2*b*k0)/27==g0 and 4*b*k1*Q(1,27)==g1
    rest=(b*b+g0*g0-2*b*k0*g0)*D+(g1*g1-2*b*k1*g1-Y1*Y1)*3686
    assert not rest and not (2*g0*g1-2*b*(k0*g1+k1*g0))
    P0,Z0=a-g0,g0-b
    j0,j1=2*(P0+24*Z0)/27,2*(23*g1-2*Y1)*Q(1,27)
    assert P0-j0==Q(4232,6075) and j0==Q(1472,12150)
    assert -g1-j1==-(1843+736*X)*Q(1,6075)
    assert Y1+j1==(1472+5819*X)*Q(1,12150)
    h=2*(1+X)*Q(1,27)
    assert P0==24*Z0 and 25*g1==1+23*h
    assert Y1==X*Q(1,2)-h
    H=D.derivative()*Q(1,2)
    assert 5819*D-H*H==Poly(19282050)
    assert 2*((1843+736*X)*H-736*D)==19282050*X
    print('Two-reflection identities, bridge equality, derivatives PASS.')

def polynomial():
    D=3686+2944*X+5819*X*X
    b=1843+736*X
    A=(1-X*X)*(4232**2*D+3686*b*b)-Q(6075**2,100)*D
    B=2*(1-X*X)*4232*b*D
    v,r=(B*B).divrem(D)
    assert not r
    F=A*A-3686*v
    P=(2*4232*X-1472)*B-(2*X*b+1472+5819*X)*A
    return F,P*P,6*6075**2*B*B
def check_factors(Y,q,record):
    from math import isqrt
    assert all(q%i for i in range(2,isqrt(q)+1))
    scale,fs=record
    assert len({tuple(f) for f in fs})==len(fs)
    def trim(a):
        a=[i%q for i in a]
        while a and not a[-1]:a.pop()
        return a
    def sub(a,b):
        c=list(a)+[0]*max(0,len(b)-len(a))
        for i,y in enumerate(b):c[i]-=y
        return trim(c)
    def mul(a,b):
        c=[0]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b):c[i+j]+=x*y
        return trim(c)
    def rem(a,b):
        assert b
        while len(a)>=len(b):
            v=a[-1]*pow(b[-1],-1,q)
            a=sub(a,[0]*(len(a)-len(b))+[v*x for x in b])
        return a
    prod=[scale]
    for f in fs:
        assert len(f)>=2 and f[-1]==1
        prod=mul(prod,f)
        d=len(f)-1
        x=[0,1]
        a=x
        for _ in range(d//2):
            v=[1]
            for _ in range(q):v=rem(mul(v,a),f)
            a=v
            g,h=f,sub(a,x)
            while h:g,h=h,rem(g,h)
            assert len(g)==1
    assert prod==trim(Y) and len(prod)==len(Y)

def modular():
    facts={17:[[4,1],[15,13,3,4,16,0,6,1]],
           31:[[2,1],[9,12,1],[9,5,8,1,16,1]],
           37:[[11,4,9,29,32,17,1,32,1]]}
    F,num,den=polynomial()
    assert len(F)==9 and F.gcd(den)==Poly(1)
    def reduce(a,q):
        return [x.numerator*pow(x.denominator,-1,q)%q for x in a]
    for q,fs in facts.items():
        assert reduce(F,q)[-1]!=0
        check_factors(reduce(F.monic(),q),q,(1,fs))
        print('Prime',q,'verified factor degrees',[len(x)-1 for x in fs])
    residue=Poly([14,13,34,29,3,32,12,34])
    assert not any(reduce((num-den*residue).divrem(F)[1],37))
    assert any(reduce(den.divrem(F)[1],37))
    print('Error is nonconstant in the degree-eight field mod 37.')
    assert 17*31*37==19499

if __name__=='__main__':
    if not __debug__:raise SystemExit("Keep assertions enabled.")
    identities()
    enclosure()
    probabilities()
    modular()
    print('PASS')
