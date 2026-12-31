"""Exact checks for the across-half bound. Python standard library only."""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt

@lru_cache(None)
def cosseq(s):
    """Cosines up to the first nonpositive value, for beta(s)."""
    out=[F(1), F(s-2,s)]
    while out[-1]>0:
        out.append(2*out[1]*out[-1]-out[-2])
    assert -1<=out[-1]<=0 and all(x>y for x,y in zip(out,out[1:]))
    return tuple(out)

def T(s):
    return len(cosseq(s))-1

def root_check(s,t,a,b):
    theta=cosseq(s)[t-1]
    upper=theta*F(s-2,s)
    assert upper>=0 and b>=0
    assert (s-1)*b+s*a*b*b>=a
    assert a>0
    # Reduce polynomials modulo s*a*u^2+(s-1)*u-a.
    # Every overlap is first multiplied by (u+a).
    def reduce(p):
        c0,c1,c2=p
        return c0+c2/s,c1-c2*(s-1)/(s*a)
    assert reduce((-a/(s-1),F(1),s*a/(s-1)))==(0,0)  # distinct small
    assert reduce((-a/s,F(1)-F(1,s),a))==(0,0)  # small mean
    d=(s-1)**2+4*s*a*a
    m=10**36
    z=isqrt(d.numerator*m*m//d.denominator)
    lo=2*a/(s-1+F(z+1,m))
    hi=2*a/(s-1+F(z,m))
    g=lambda u:(s-1)*u+s*a*u*u-a
    assert 0<lo<=hi and g(lo)<=0<=g(hi) and lo<=b
    for u in (lo,hi):
        w=u/(a+u)
        assert 0<w<1 and w*a-(1-w)*u==0

def main():
    if not __debug__: raise SystemExit("Keep Python assertions enabled.")
    counts=[0,0,0]
    examples=[]
    for N in range(4,801):
        middle=T(F(N,2))
        for s in range(2,N//2+1):
            A=N-s
            t=T(s)
            assert t<=middle<=T(A)
            if t<middle:
                counts[0]+=1
            elif T(A)==t:
                counts[1]+=1
                assert F(1,s)-(1-F(1,s))/(s-1)==0
            else:
                a=cosseq(A)[t]
                b=-cosseq(s)[t]
                assert b>=a>0
                root_check(s,t,a,b)
                counts[2]+=1
                if len(examples)<5:examples.append((N,A,s,t))
    print("verification / zero both / tuned branch",counts,sum(counts),examples)
    assert sum(counts)==sum(n//2-1 for n in range(4,801))
    print("PASS: half comparisons and exact endpoint identities.")

if __name__=="__main__":main()
