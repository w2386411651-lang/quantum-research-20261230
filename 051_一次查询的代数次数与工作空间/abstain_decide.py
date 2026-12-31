"""Exact rational threshold decision for the finite abstention problem.

No floating point and no package dependencies. See capacity-abstain-algebra.md.
"""
from fractions import Fraction as Q
from functools import lru_cache
from abstain import route,saturated,turn,validate,Quad

def sign(x):
    return (x>0)-(x<0)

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
    def stable(self,l,u):
        lo=hi=Q(0)
        for a in reversed(self):
            lo,hi=min(lo*l,lo*u)+a,max(hi*l,hi*u)+a
        return 1 if lo>0 else -1 if hi<0 else 0

X=Poly([0,1])

def transition(K,b,T,n,lam):
    """Two affine tests governing continuation and the bridge."""
    h,m,N=K-1,K*(b-1),K*b
    x,y=turn(b,n)
    L=(h-lam+(1+lam)*x)/K+(1+lam)*(b-1)*y
    C=(h-lam-h*(1+lam)*x)/K
    p,s=turn(N,T-n)
    first=h*s*L-(p-m*s)*C
    p,s=turn(N,T-n-1)
    g=2*(p+(m-h)*s)/N
    return first,h*(s+g)*L-(p-g-m*(g-s))*C

@lru_cache(64)
def knots(K,b,T):
    vals={Q(0),Q(1)}
    for n in range(T-1):
        for a,b1 in zip(transition(K,b,T,n,Q(0)),transition(K,b,T,n,Q(1))):
            if a*b1<0:vals.add(a/(a-b1))
    return tuple(sorted(vals))

def piece(K,b,T,lam):
    """p=u+v/sqrt(W), s=w+z/sqrt(W) on a single open piece."""
    f=route(K,b,T,lam)
    if f.kappa is None:
        return f.p.a,Poly(),f.s.a,Poly(),Poly(1)
    h,m,N=K-1,K*(b-1),K*b
    H=m+1
    p,s=turn(N,f.global_steps)
    t=p-s
    x,y=turn(b,f.local_steps)
    A=(h-X+(1+X)*x)*Q(1,K)
    C=(h-X-h*(1+X)*x)*Q(1,K)
    MB=(1+X)*(b-1)*y
    U=(A*m-MB)*t*Q(1,H)
    L=A+MB
    W=(L*L*h+C*C*H)*((H-m*t*t)/(h*H*H))
    assert len(W)==3 and W[1]*W[1]<4*W[0]*W[2]
    u,w=U(0),U(0)-U(1)
    z=W.derivative()*Q(1,2)
    v=z*X-W
    assert u>0 and len(v)<=2
    return u,v,w,z,W

def tests(K,b,T,R,target,t):
    """Each pair a,b denotes a+b*sqrt(W); positive denominators cleared."""
    u,v,w,z,W=piece(K,b,T,t)
    h=K-1
    A=X*u-w
    B=X*v-z
    zero=B,A
    refusal=W*R-(1-X*X)*(W*u*u+v*v), -(1-X*X)*2*u*v
    error=W*target*K-h*(W*A*A+B*B),-2*h*A*B
    return W,zero,refusal,error

def norm(pair,W):
    a,b=pair
    if not b:return a
    return a*a-W*b*b

def rational_compare(f,t,R,target,K):
    p,s=f.p,f.s
    a=(t*p-s).sign()
    q=(R-(1-t*t)*p*p).sign()
    y=(target*K-(K-1)*(t*p-s)*(t*p-s)).sign()
    return min(a,q),y

def compare(K,b,T,R,target):
    """Sign of target minus minimum joint error: -1, 0 or +1."""
    validate(K,b,T)
    R,target=Q(R),Q(target)
    if not (0<=R<=1 and 0<=target<=1):raise ValueError('probability out of range')
    if saturated(K,b,T):return sign(target)
    if not T:return sign(target-(1-R)*Q(K-1,K))
    def at(t):
        return rational_compare(route(K,b,T,t),t,R,target,K)
    if not R:return at(Q(1))[1]
    cuts=(Q(0),Q(1)) if K==2 or b==1 else knots(K,b,T)
    i,j=0,len(cuts)-1
    while j-i>1:
        mid=(i+j)//2
        side,y=at(cuts[mid])
        if not side:return y
        if side<0:i=mid
        else:j=mid
    l,u=cuts[i],cuts[j]
    W,zero,refusal,error=tests(K,b,T,R,target,(l+u)/2)
    prod=norm(zero,W)*norm(refusal,W)
    assert prod and len(prod)<=13
    root=prod.simple()
    slope=root.derivative()
    def refine(l,u):
        m=(l+u)/2
        side,y=at(m)
        if not side:return None,None,y
        return (m,u,None) if side<0 else (l,m,None)
    while not (slope.stable(l,u) and root(l)*root(u)<0):
        l,u,y=refine(l,u)
        if y is not None:return y
    # Exactly one root, simple. Use gcd to handle equality before intervals.
    def sgn(q):
        if not q:return 0
        h=root.gcd(q)
        if h(l)*h(u)<0:return 0
        a,b1=l,u
        while True:
            s=q.stable(a,b1)
            if s:return s
            a1,b2,y=refine(a,b1)
            if y is not None:return sign(q((a+b1)/2))
            a,b1=a1,b2
    a,b1=error
    sa,sb=sgn(a),sgn(b1)
    if not sa or not sb or sa==sb:return sa or sb
    return sa*sgn(norm(error,W))

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    for k in ['K','b','T']:parser.add_argument(k,type=int)
    parser.add_argument('--reject',type=Q,default=Q(0))
    parser.add_argument('--error',type=Q,default=Q(0))
    opts=parser.parse_args()
    v=compare(opts.K,opts.b,opts.T,opts.reject,opts.error)
    print({-1:'NO: target below optimum',0:'YES: exact equality',1:'YES: slack'}[v])
