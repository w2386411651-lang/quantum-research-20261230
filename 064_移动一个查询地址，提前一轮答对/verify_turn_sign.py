"""Exact polynomial signs for capacity-turn-sign.md. Standard library only.

Run python -B verify_turn_sign.py with assertions enabled.
"""
from fractions import Fraction as Q
from math import comb
from collections import defaultdict
from itertools import product


class Poly(dict):
    """A rational polynomial in (z, omega, t, X, f)."""
    def __init__(self,x):
        if not isinstance(x,dict):
            x={(0,0,0,0,0):Q(x)}
        super().__init__({k:v for k,v in x.items() if v})

    def __add__(self,other):
        result = defaultdict(Q,self)
        for k,v in Poly(other).items():
            result[k] += v
        return Poly(result)
    __radd__=__add__

    def __neg__(self):
        return Poly({k:-v for k,v in self.items()})

    def __sub__(self,other):
        return self+(-other)

    def __rsub__(self,other):
        return other+(-self)

    def __mul__(self,other):
        result=defaultdict(Q)
        other=Poly(other)
        for a,p in self.items():
            for b,q in other.items():
                result[tuple(i+j for i,j in zip(a,b))] += p*q
        return Poly(result)
    __rmul__=__mul__

    def deriv(self,j):
        return Poly({a[:j]+(a[j]-1,)+a[j+1:]:a[j]*p
                     for a,p in self.items() if a[j]})

    def degree(self,j):
        return max(a[j] for a in self)

    def mapped(self,j,interval):
        """Substitute (l+r*t)/(1+t) and multiply by (1+t)^degree."""
        l,r=interval
        n=self.degree(j)
        terms=defaultdict(Q)
        for k in range(n+1):
            for i in range(k+1):
                for m in range(n-k+1):
                    terms[k,i+m]+=comb(k,i)*comb(n-k,m)*l**(k-i)*r**i
        result=defaultdict(Q)
        for a,p in self.items():
            for i in range(n+1):
                result[a[:j]+(i,)+a[j+1:]]+=p*terms[a[j],i]
        return Poly(result)

    def at(self,j,x):
        result=defaultdict(Q)
        for a,p in self.items():
            result[a[:j]+(0,)+a[j+1:]]+=p*x**a[j]
        return Poly(result)


def factors():
    z,w,t,X,f=[Poly({tuple(int(i==j) for i in range(5)):Q(1)}) for j in range(5)]
    p=X*Q(1,4)
    b=w*(z+1)
    a=z+1-b
    rho=1+f
    D=z*z*a*a-4*b*z*a*(-rho*f+2*p)+16*b*b*p*(p-f)
    L=z*a*(-rho*f+2*p)-8*b*p*(p-f)
    R=z*a*rho-4*b*p*(2-rho)
    U=z*a*rho*rho-8*b*p*(rho-2*p)
    N=D+4*(a*R+(b-1)*L)-4*t*((z-b)*L+a*U)
    H=(1+t*z)*D+4*t*b*(z+1)*L
    W=(z+1)*N
    A=W.deriv(0)*H-W*H.deriv(0)
    B=N.deriv(3)*H-N*H.deriv(3)
    return A,B,N,H



def certify(P,intervals,degrees,lower):
    # Strict positivity of every coefficient including all corners.
    for j,x in enumerate(intervals):
        if not isinstance(x,tuple):
            P=P.at(j,x)
    assert tuple(P.degree(j) for j in range(5))==degrees
    for j,x in enumerate(intervals):
        if isinstance(x,tuple):
            P=P.mapped(j,x)
    target=set(product(*(range(d+1) for d in degrees)))
    assert set(P)==target
    assert min(P.values())>lower
    return len(target)


def boxes(A,B):
    rows=[
        (Q(1,12),Q('.09'),Q('2.16'),Q('.18'),Q('.69'),Q(32)),
        (Q('.09'),Q('.12'),Q('2.25'),Q('.18'),Q(35),Q(44)),
        (Q('.12'),Q('.2'),Q('2.40'),Q('.18'),Q(91),Q(88))
    ]
    rows.extend((Q(j,72),Q(j+1,72),Q(13,6),Q('.183'),Q(4),Q('.76'))
                for j in range(6))
    intervals=sorted((lo,hi) for lo,hi,*_ in rows)
    assert intervals[0][0]==0 and intervals[-1][1]==Q(1,5)
    assert all(a[1]==b[0] for a,b in zip(intervals,intervals[1:]))
    count=0
    for lo,hi,z0,w0,first,second in rows:
        assert lo<hi and Q('2.16')<=z0<3 and 0<w0<=Q('.183')
        ext=[(Q(0),Q(1,69)),(4*lo,(1+hi)**2),(lo,hi)]
        count+=certify(A,[z0,(Q(0),w0)]+ext,(0,4,2,4,3),first)
        count+=certify(B,[(z0,Q(3)),(w0,Q('.28'))]+ext,
                       (8,4,2,2,3),second)
        if lo>=Q(1,12):
            Y=(1+z0)/(1-z0/67)
            assert Y*Y+1 < 2*lo*(67+Y)
        else:
            assert hi<=Q(1,12) and z0==Q(13,6)
    # If f*(K-2)>=67/12, then 1/(K-2)<=12*f/67.
    f=Q(1,12)
    z0=Q(13,6)
    assert 12*z0==26 and 1+z0==Q(19,6)
    assert 0<67-26*f and 26*(1+z0-f)>67
    Y=(1+z0)/(1-26*f/67)
    assert Y==Q(1273,389)
    assert Q(67,6)-(Y*Y-2*f*Y+1)==Q(434,151321)>0
    assert count==17280
    print('PASS:',count,'positive coefficients on nine ranges; f*(K-2)>=67/12.')


def bounds():
    fmax=Q(1,5)
    tmax=Q(1,69)
    cap=Q(7,25)
    assert Q(3,11)<cap and (1+3*tmax)**2/4<cap
    assert 4*cap/(1-cap)==Q(14,9)
    d=Q(7,8)
    assert Q(14,9)*Q(4,3)*(1+fmax)/d < 3
    assert 3*(1-2*tmax*(1+fmax)/d)/(1+6*tmax)>Q(53,20)
    peak=Q(16,21)
    val=peak*((32-14*peak)/9)**2/(d*d)
    assert val<Q(28,5)
    assert (1+fmax)*Q(28,5)<(1-tmax)*Q(53,20)**2
    omega=Q('.183')
    bmax=4*omega
    wz=4*omega/(1-omega)
    assert bmax==Q('.732') and 1-bmax==Q('.268')
    assert wz==Q(732,817) and wz/Q('2.16')<Q('.43')
    assert (Q('2.16')-bmax)*(1-tmax)>2*tmax*(1+fmax)*4
    assert 2*(1+fmax)/3<=Q('.8')
    assert (1-bmax)*(1-Q('.43')*(1+fmax)**2/4)-wz*fmax>Q('.047')
    print('PASS: readout and shape bounds.')


def example(A,N,H):
    f=Q(1,13)
    t=Q(1,69)
    z=Q('2.13')
    X=4*f
    Y=8*f*(1-f)
    def pin(P,x):
        return P.at(0,z).at(2,t).at(3,x).at(4,f)
    F=pin(N,X)*pin(H,Y)-pin(N,Y)*pin(H,X)
    lo,hi=Q('.164'),Q('.1642')
    zero=(0,0,0,0,0)
    assert F.at(1,lo)[zero]>Q('.048')
    assert F.at(1,hi)[zero]<-Q('.061')
    assert certify(-pin(A,X),[Q(0),(lo,hi),Q(0),Q(0),Q(0)],
                   (0,4,0,0,0),Q('6.6')) == 5
    assert certify(pin(A,Y),[Q(0),(lo,hi),Q(0),Q(0),Q(0)],
                   (0,4,0,0,0),Q('6.6')) == 5
    b=hi*(z+1)
    k=z*(z+1-b)/b
    y=(z+1)/(1-z/67)
    assert 0<lo<hi<Q('.183') and 0<b<Q('.732')<1<z<67 and 4/k<Q('.43')
    assert f*67<Q(67,12)
    assert (z-b)*(1-t)>2*t*(1+f)*(z+1)
    assert y*y-2*f*y+1>2*f*67
    print('PASS: K=69, rho=14/13, a balanced readout tie with negative sign.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    A,B,N,H=factors()
    bounds()
    boxes(A,B)
    example(A,N,H)
