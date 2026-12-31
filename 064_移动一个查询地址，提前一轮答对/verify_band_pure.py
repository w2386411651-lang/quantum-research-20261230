"""Exact inequalities for the pure concentrated branch of parallel search.

Run python -B verify_band_pure.py. Python >=3.9 and three local modules.
Polynomial signs are checked on entire boxes. No floating point is used.
"""
from collections import defaultdict
from fractions import Fraction as Q
from math import comb, lcm, prod
from verify_wide import U, I
from verify_terminal_pair import seg
from verify_parity_open import sign


class Poly(dict):
    """Sparse integer polynomial in three variables."""

    def __init__(self, terms):
        super().__init__({k:v for k,v in terms.items() if v})

    @staticmethod
    def coerce(p):
        return p if isinstance(p, Poly) else Poly({(0,0,0):p})

    def __neg__(self):
        return Poly({k:-v for k,v in self.items()})

    def __add__(self, p):
        result = defaultdict(int, self)
        for k,v in Poly.coerce(p).items():
            result[k] += v
        return Poly(result)

    __radd__ = __add__

    def __sub__(self, p):
        return self+(-p)

    def __rsub__(self, p):
        return -self+p

    def __mul__(self, p):
        p = Poly.coerce(p)
        result = defaultdict(int)
        for (a,b,c), m in self.items():
            for (e,f,g), n in p.items():
                result[a+e,b+f,c+g] += m*n
        return Poly(result)

    __rmul__ = __mul__

    def __pow__(self, n):
        result = Poly.coerce(1)
        for _ in range(n):
            result = result*self
        return result

    def degree(self):
        return tuple(max(row) for row in zip(*self))


def positive(poly, ranges):
    """Substitute (lo+hi*s)/(1+s), clear positive factors, check all coefficients."""
    degrees = poly.degree()
    terms = poly
    for axis,(lo,hi) in enumerate(ranges):
        lo,hi = Q(lo),Q(hi)
        z = lcm(lo.denominator, hi.denominator)
        l,h = int(z*lo),int(z*hi)
        n = degrees[axis]
        coeff = [[0]*(n+1) for _ in range(n+1)]
        for i in range(n+1):
            for j in range(i+1):
                for k in range(n-i+1):
                    coeff[i][j+k] += comb(i,j)*l**(i-j)*h**j*z**(n-i)*comb(n-i,k)
        updated = defaultdict(int)
        for powers,w in terms.items():
            for j,c in enumerate(coeff[powers[axis]]):
                if c:
                    key = powers[:axis]+(j,)+powers[axis+1:]
                    updated[key] += c*w
        terms = updated
    total = prod(i+1 for i in degrees)
    assert min(terms.values())>0 and len(terms)==total, degrees
    return total


def polys(x,y,f):
    c,d = f*(1-f),1-2*f
    A = 1+x-y-4*c*x*y
    t,w = 1+f*(x-y),c*(x+y)**2
    H = t*t+w
    a,b = 1+2*f*x,1-2*f*y
    e = 1+4*f*x+2*f*x*(x+d*y)
    q = 1-4*f*y+2*f*y*(y+d*x)
    T = A**3+f*(t*H+w*(2+x-y))
    B = 2*c*a*b*(d*T-c*e*q)
    P = 2*c*a*a*((1+4*c*x)*T-c*e**2)
    M = 2*c*b*b*((1-4*c*y)*T-c*q**2)
    return A,H,A**3*T,B,P,M


def derivatives():
    x,y,f = (Poly({k:1}) for k in [(1,0,0),(0,1,0),(0,0,1)])
    terminal = [('.4','.525'),('0','.225'),('.1','.415')]
    prefix = [('0','.225'),('0','.5'),('.1','.415')]
    _,_,_,B,P,M = polys(x,y,f)
    counts = [positive(p,terminal) for p in (B,P,M,P*M-B*B)]
    # y now denotes u/v, so y*x denotes u/Z.
    A,H,D,B,P,M = polys(x,x*y,f)
    counts.append(positive(B,prefix[:2]+[('.1','.4')]))
    p = B-2*f*(1-f)*(1-2*f-f*f)
    assert all(i>=1 for i,j,k in p)
    reduced = Poly({(i-1,j,k):v for (i,j,k),v in p.items()})
    counts.append(positive(reduced,prefix[:2]+[('.4','.415')]))
    low = 2*A*A+3*f*H
    high = (2+f)**3
    tests = (P,M,
             14*D*low-200*A*A*B,
             4000*A*A*(P-2*B)+D*low*(167-190*x*y*(2+f)),
             16000*P-D*high*(113+190*x*y*(2+f)),
             8000*(2*M-B)-D*high*(167-380*x))
    counts += [positive(p,prefix) for p in tests]
    print('Positive coefficients per polynomial:',counts,'total:',sum(counts))

def root(v,u,f):
    """Bracket the zero of X(Z,v,u;f)-1 with rational endpoints."""
    assert (v*U)%1 == (u*U)%1 == 0
    i,j = int(v*U),int(u*U)
    lo,hi = 102*U//100,125*U//100
    assert sign(lo,i,j,f)>0>sign(hi,i,j,f),(v,u,f)
    while hi-lo>U//10**10:
        mid = (lo+hi)//2
        if sign(mid,i,j,f)>0:
            lo = mid
        else:
            hi = mid
    return lo,hi


def data(v,u,fl,fh):
    f = seg(fl,fh)
    z = I(root(v,u,fl)[0],root(v,u,fh)[1])
    c = f*(1-f)
    A = z*(z+v-u)-4*c*u*v
    assert A.lo>0
    a,b = z+2*f*v,z-2*f*u
    return c*a*a/(A*A),c*b*b/(A*A)


def margins():
    # X decreases with v and increases with u and f on each triangle.
    # The upper endpoint v=0,u=.1125 bounds all prefix pairs.
    assert Q('.415')**2+2*Q('.415')>1
    for v,u,f in [('.525','0','.1'),('.509','.225','.415'),
                  ('.225','0','.1'),('0','.1125','.415')]:
        root(Q(v),Q(u),Q(f))
    top,fh = Q('.225'),Q('.415')
    assert 2*fh*top*(3+2*top)<1
    assert Q('.509')/Q('1.25')>Q('.4')
    assert Q(2,3)*(1+fh)<1
    assert 1-2*fh/(1+fh)-Q('.36')*(2*(1+fh)/3)**2/2>0
    w,r = 2*top**2/Q('1.02')**2,4*top/Q('1.02')
    assert w<Q('.1') and r<Q('.883')
    H = (1+fh)/2
    assert 1-r*(H+fh)-w*fh*H*(1-r)>0
    assert r*(1+fh)<2*(1-w/4)


def shape(fl,fh,u,v):
    """Check every last-step pair in [a,v] x [0,u]."""
    a = Q('.509')
    h = (1+fh)/2
    z = Q(root(v,0,fl)[0],U)
    w = 4*v*u/(z*(z+v-u))
    if w>=Q('.36'):
        return False
    for lo,hi in [(0,min(Q('.20'),u)),(Q('.20'),u)]:
        if lo>=hi:
            continue
        low = Q(root(v,lo,fl)[0],U)
        r = 4*a*hi/(low*(a-hi))
        wmin = 4*a*lo/(Q('1.25')*(Q('1.25')+a-lo))
        t = 1-r*(h+fh)-(w if r<1 else wmin)*fh*h*(1-r)
        if min(t,2*(1-w/4)-r*(1+fh))<=0:
            return False
    return True


def check(fl,fh):
    a,b = fl-Q('.1'),fh-Q('.1')
    u = Q('.2231')-Q('.90')*a+Q('.9')*a*a
    v = min(Q('.525'),Q('.51315')+Q('.088')*b-Q('.1')*b*b)
    assert 0<u<Q('.225') and Q('.509')<v<=Q('.525')
    assert (U*u/2)%1 == (U*v)%1 == 0
    R,Qo = data(v,u,fl,fh)
    lo = Q('.509')
    R1,Q1 = data(lo,0,fl,fh)
    gaps = (Q1-1+1/(4*lo*lo),
            1-1/(4*v*v)-Qo,
            R-data(u,u/2,fl,fh)[1],
            data(0,0,fl,fh)[1]-R1)
    return min(x.lo for x in gaps)>0 and shape(fl,fh,u,v),gaps


def terminal():
    stack = [(Q('.1'),Q('.415'),0)]
    count = depth = 0
    smallest = U
    while stack:
        a,b,d = stack.pop()
        ok,gaps = check(a,b)
        if ok:
            count += 1
            smallest = min(smallest,min(x.lo for x in gaps))
            depth = max(depth,d)
            continue
        assert d<20,(a,b)
        c = (a+b)/2
        stack.extend([(a,c,d+1),(c,b,d+1)])
    assert (count,depth)==(356,13)
    assert smallest>U//10**7
    print('Terminal boxes:',count,'maximum depth:',depth,'boundary margins > 1e-7')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled.')
    derivatives()
    margins()
    terminal()
    print('PASS: 1/10 <= f <= sqrt(2)-1; exact coefficient and interval checks')
