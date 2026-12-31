"""Exact local verification of all four arcs for three queries on 3 x 9.

Standard library only. No other file imports or floating-point operations.
See capacity-abstain-counts.md for the counting and specialization theorems.
"""
from fractions import Fraction as Q
from math import gcd, isqrt, comb, lcm

# Coefficients in ascending order, with zeros retained for homogeneous forms.
def mul(f,g):
    z = [0]*(len(f)+len(g)-1)
    for i,x in enumerate(f):
        for j,y in enumerate(g):
            z[i+j] += x*y
    return z


def sub(f,g):
    assert len(f) == len(g)
    return [x-y for x,y in zip(f,g)]


def val(f,z):
    v = 0
    for t in reversed(f):
        v = v*z+t
    return v


def scale(f,a):
    return [i*a for i in f]


def derivative(f):
    return [i*v for i,v in enumerate(f) if i]


X, Z = [-2944,7372,0], [5819,0,-3686]
Y, P, S = [5819,-2944,3686], [2645,-2944,3686], [0,3174,0]
H = mul(Z,Y)
F = mul(sub(mul(Z,Z),mul(X,X)),mul(P,P))
G = mul(H,H)
threshold = sub(mul(X,P),mul(Z,S))
R_limit = Q(817,50000)  # 0.01634

# eps=sign(x), eta=sign(y). Endpoint boxes in thousandths for R=0, R=R*.
# The next entries give sqrt-center and a lower bound on 100 |x|.
arcs = [(1,-1,(-2838,-2837),(-2855,-2854),32541,99),
        (-1,1,(-335,-334),(-320,-319),6239,97),
        (1,1,(837,838),(828,829),4396,96),
        (-1,-1,(2334,2335),(2351,2352),16619,98)]


class I:
    """Closed interval of rationals."""
    def __init__(self,x,y=None):
        if isinstance(x,I):
            self.lo,self.hi = x.lo,x.hi
        else:
            self.lo,self.hi = Q(x),Q(x if y is None else y)
        assert self.lo <= self.hi

    def __add__(self,y):
        y = I(y)
        return I(self.lo+y.lo,self.hi+y.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi,-self.lo)

    def __sub__(self,y):
        return self+-I(y)

    def __rsub__(self,y):
        return -self+y

    def __mul__(self,y):
        y = I(y)
        t = [a*b for a in (self.lo,self.hi) for b in (y.lo,y.hi)]
        return I(min(t),max(t))

    __rmul__ = __mul__

    def __truediv__(self,y):
        y = I(y)
        assert y.lo*y.hi > 0
        return self*I(1/y.hi,1/y.lo)

    def __rtruediv__(self,y):
        return I(y)/self

    def sqrt(self):
        assert self.lo > 0
        D = 10**46
        def root(x):
            return isqrt(x.numerator*D*D//x.denominator)
        return I(Q(root(self.lo),D),Q(root(self.hi)+1,D))

    def inside(self,l,h):
        assert Q(l) < self.lo <= self.hi < Q(h)

    def digits(self,n):
        k = 10**n
        v = self.lo*k//1
        self.inside(Q(v,k),Q(v+1,k))
        return f"{v//k}.{v%k:0{n}d}"


def resultant(f,g):
    # Absolute value by the Euclidean recurrence, both leading terms nonzero.
    m,n = len(f)-1,len(g)-1
    if n == 0:
        return abs(g[0])**m
    z = f[:]
    while len(z) >= len(g):
        v = Q(z[-1],g[-1])
        j = len(z)-len(g)
        for i,a in enumerate(g):
            z[j+i] -= v*a
        while z and z[-1] == 0:
            z.pop()
    assert z
    return abs(g[-1])**(m+1-len(z))*resultant(g,z)


def chart(f,h,p,reverse=False):
    # Lift h=0 only to precision p^ceil(j/2). Finish f by linearization.
    roots = [r for r in ([0] if reverse else range(p)) if val(h,r)%p == 0]
    fp = derivative(f)
    v = p
    counts = []
    while True:
        for w in (v//p,v):
            count = 0
            for r in roots:
                d = gcd(w,val(fp,r))
                if val(f,r)%(v*d) == 0:
                    count += d
            if not count:
                return counts
            counts.append(count)
        roots = [r+k*v for r in roots for k in range(p) if val(h,r+k*v)%(v*p) == 0]
        v *= p


def local_product():
    assert gcd(*F,*G) == 1
    M = resultant(F,H)**2
    assert M == resultant(F,G)
    out = I(1)
    primes = (2,3,5,7,19,23,59,71,97,211)
    orders = (92,76,16,4,24,48,2,4,24,2)
    for p,e in zip(primes,orders):
        assert all(p%j for j in range(2,isqrt(p)+1))
        assert M%(p**e)==0 and M%(p**(e+1)) != 0
        M /= Q(p**e)
        one = chart(F,H,p)
        two = chart(F[::-1],H[::-1],p,True)
        n = max(len(one),len(two))
        assert 0 < n <= e
        counts = [a+b for a,b in zip(one+[0]*(n-len(one)),two+[0]*(n-len(two)))]
        tails = [Q(1)]+[Q(v,p**j*(p+1)) for j,v in enumerate(counts)]+[Q(0)]
        assert all(a >= b for a,b in zip(tails,tails[1:]))
        f = sum((a-b)*I(p**j).sqrt().sqrt()
                for j,(a,b) in enumerate(zip(tails,tails[1:])))
        out *= f
    assert M == 1
    out.inside('227.13997989197476855','227.13997989197476856')
    return out


def pi_interval():
    def atan(n):
        v = sum(Q((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(35))
        return I(v-Q(1,71*n**71),v)
    return 16*atan(5)-4*atan(239)


def bisect(f,box):
    l,h = [Q(k,1000) for k in box]
    a,b = val(f,l),val(f,h)
    assert a*b < 0
    for _ in range(120):
        m = (l+h)/2
        s = val(f,m)
        if s == 0:
            return I(m)
        if a*s < 0:
            h = m
        else:
            l = m
    return I(l,h)


def preimage(R,box):
    def side(r):
        return bisect(sub(scale(F,r.denominator),scale(G,r.numerator)),box)
    a,b = side(R.lo),side(R.hi)
    return I(min(a.lo,b.lo),max(a.hi,b.hi))


def area(left,right,center,sgn):
    def partial(l,h):
        assert l < h
        diff = scale(H,sgn)
        diff[0] -= center**2
        term = [1]
        total = Q(0)
        for k in range(25):
            den = lcm(*range(1,len(term)+1))
            antideriv = [0]+[x*(den//(i+1)) for i,x in enumerate(term)]
            integ = (val(antideriv,h)-val(antideriv,l))/den
            total += Q((-1)**k*comb(2*k,k),(4*center**2)**k)*integ
            term = mul(term,diff)
        err = (h-l)*Q(1,16)**25*Q(16,15)
        return I(total-err,total+err)/center
    return I(partial(left.hi,right.lo).lo,partial(left.lo,right.hi).hi)


def arc_areas():
    z0 = bisect(threshold,arcs[2][3])
    R = val(F,z0)/val(G,z0)
    R.inside('0.01633784082206242103132758078658','0.01633784082206242103132758078659')
    assert R.hi < R_limit
    out = []
    for eps,eta,zero_box,star_box,c,_ in arcs:
        a = min(zero_box[0],star_box[0])
        b = max(zero_box[1],star_box[1])
        l,h = Q(a,1000),Q(b,1000)
        assert l*h > 0 and val(derivative(Y),l)*val(derivative(Y),h)>0
        def span(poly):
            return I(*sorted([val(poly,l),val(poly,h)]))
        assert (eta*span(Z)).lo > 0 and span(Y).lo > 0
        assert (eps*eta*span(X)).lo > 0
        assert (eps*span(X)/span(Z)).lo > Q(94,100)
        (eta*span(Z)*span(Y)/c**2).inside(Q(15,16),Q(17,16))
        left,right = sorted((bisect(sub(X,scale(Z,eps)),zero_box),preimage(R,star_box)),
                            key=lambda i:i.lo)
        if (eps,eta)==(1,1):
            assert left.lo <= z0.hi and z0.lo <= left.hi
        out.append(area(left,right,c,eta))
    return out

s0 = Q(1843,6075)
u = Q(4232,6075)
a = s0*s0
d = s0*Q(736,6075)
c = s0*Q(5819,12150)
D = a*c-d*d


def at(t,eps,eta):
    y = I(a+2*d*eps*t+c*t*t).sqrt()
    p = u-eta*(a+d*eps*t)/y
    return y,p,(1-t*t)*p*p


def density(t,eps,eta):
    # |y| increases with t, p is monotone with derivative eta*D*t/|y|^3.
    y0,p0,_ = at(t.lo,eps,eta)
    y1,p1,_ = at(t.hi,eps,eta)
    y = I(y0.lo,y1.hi)
    p = I(min(p0.lo,p1.lo),max(p0.hi,p1.hi))
    v = eta*D/(y*y*y)
    h = p-(1-t*t)*v
    assert h.lo > 0
    g = (eps*d+c*t)/(y*y)
    rate = (s0/y)*(s0/y).sqrt()/(14744*t*p*h)
    logder = (Q(3,2)*g+1/t+v*t/p+3*v*(t+(1-t*t)*g)/h)/(2*t*p*h)
    return 10**6*rate,logder


def inverse_t(r,eps,eta):
    if not r:
        return I(1)
    lo,hi = Q('0.94'),Q(1)
    for _ in range(70):
        m = (lo+hi)/2
        _,_,f = at(m,eps,eta)
        if f.hi < r:
            hi = m
        else:
            assert f.lo > r
            lo = m
    return I(lo,hi)


def all_intervals():
    # Polynomial identities for x=X/Z, y=s0*Y/Z and the derivative.
    assert mul(X,derivative(Z)) != mul(derivative(X),Z)
    assert sub(mul(derivative(X),Z),mul(X,derivative(Z))) == scale(Y+[0],7372)
    assert scale(mul(Y,Y),a) == sub(sub(scale(mul(Z,Z),a),scale(mul(Z,X),-2*d)),
                                   scale(mul(X,X),-c))
    assert scale(P,s0) == sub(sub(scale(Y,u*s0),scale(Z,a)),scale(X,d))
    assert scale(S,s0) == sub(sub(scale(Y,Q(1472,12150)*s0),scale(Z,-d)),scale(X,-c))
    assert D > c**3 > 0 and Q('0.94')*c > d > 0
    margin = 1-Q('0.94')**2
    assert margin*(u-s0)**2 > R_limit and u-s0 > margin
    tables = [((31,33),(0,1)),((140,156),(5,Q('6.1'))),
              ((125,139),(Q('5.5'),7)),((62,66),(0,1))]
    for (eps,eta,_,_,_,l),(f,g) in zip(arcs,tables):
        assert at(Q(l,100),eps,eta)[2].lo > R_limit
        rate,der = density(I(Q(l,100),1),eps,eta)
        rate.inside(*f)
        der.inside(*g)
    assert 1+Q(51,10)*Q(156,156+31+62) < Q('4.5')
    for R,goal in ((0,('1.874','1.875')),(R_limit,('1.804','1.805'))):
        v = [density(inverse_t(R,e,b),e,b)[0] for e,b,*_ in arcs]
        ((v[0]+v[1]+v[3])/v[2]).inside(*goal)
    print('Four monotone branches, log derivatives and pointwise ratio bounds PASS.')


def main():
    all_intervals()
    pi = pi_interval()
    factor = 3*local_product()/(pi*pi)
    values = [factor*ar for ar in arc_areas()]
    one = values[2]
    seven = values[0]+values[1]+values[3]
    total = one+seven
    conditional = one/total
    digits = ['0.000035957214785338918219','0.000165506492302892904828',
              '0.000148700066107579821612','0.000071986225305939677277',
              '0.000273449932394171500325','0.000422149998501751321937',
              '0.352244620716166905021371']
    numbers = values+[seven,total,conditional]
    names = ['I','II','III (physical)','IV','C7','C1+C7','C1/(C1+C7)']
    for label,x,expected in zip(names,numbers,digits):
        assert x.digits(24) == expected
        print(label,expected,'< value < printed endpoint + 1e-24')
    print('PASS: four volumes, local factors, C1, C7, and conditional proportion.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O to keep all assertions enabled.')
    main()
