"""A certified obstruction to a fastest two-round prefix, followed by any last round.
Uses Python 3.8+ standard library and no numerical optimizers. Run without -O.
"""
from fractions import Fraction as Q
from math import isqrt

K, n, m = 32, 4, 5
k = K-1
p, b2, r2 = Q(59,64), Q(519,4096), Q(3,128)
assert p*p+b2+r2 == 1


def partitions(total, first=1):
    if not total:
        yield ()
    for i in range(first, min(n,total)+1):
        for tail in partitions(total-i, i):
            yield (i,)+tail


def upper_bound():
    lam = Q(427465,10**6)
    a,b,c = Q(259958,10**6), -Q(164432,10**6), -Q(144390,10**6)
    w = (1/lam-1)/k
    Z, mu, nu, kappa = -1-b/w, (c-b)/w, (a-b)/w, 1+(1-lam)/w
    assert Z > mu >= 0 and nu > 0 and kappa > 0
    checks = []
    for total in range(m+1):
        for part in partitions(total):
            ff = gg = hh = (K-len(part))/Z
            for i in part:
                t = 1-Q(2*i,n)
                d = 1-t*t
                det = Z*(Z+1-mu)-mu*d
                assert det > 0
                ff += (Z+1-mu-d)/det
                gg += (Z+1-mu+mu*d)/det
                hh += t*(Z+1-mu)/det
            ff, gg, hh = ff/K, gg/K, hh/K
            slack = 1-nu*(ff-hh*hh/(gg+1/kappa))
            assert slack > Q(6,10**6), (part,slack)
            checks.append((slack,part))
    assert len(checks) == 18 and min(checks)[1] == (1,4)
    # c > b, so lower bound the pre-final potential at maximum H.
    delta2 = a*(2*p*p-1)**2 + 4*p*p*(b*b2+c*r2)
    assert delta2 == Q(94249978387,2097152000000)
    bound = 1-Q(k,K)*delta2
    assert bound < Q(956463,10**6)
    print("last-step sectors checked:",len(checks), "minimum slack at",min(checks)[1])
    print("fastest prefix success <=",bound,"< 0.956463")
    return bound


class I:
    """Endpoints represent integer multiples of 10^-24."""
    D = 10**24

    def __init__(self, lo, hi):
        assert type(lo) is int and type(hi) is int and lo <= hi
        self.lo, self.hi = lo, hi

    @classmethod
    def of(cls, x):
        if isinstance(x, cls):
            return x
        assert isinstance(x, (int,Q))
        y = x*cls.D
        return cls(y//1, -((-y)//1))

    def __add__(self, other):
        y = I.of(other)
        return I(self.lo+y.lo,self.hi+y.hi)

    __radd__ = __add__

    def __sub__(self, other):
        y = I.of(other)
        return I(self.lo-y.hi,self.hi-y.lo)

    def __rsub__(self, other):
        return I.of(other)-self

    def __mul__(self, other):
        y = I.of(other)
        vals = [a*b for a in (self.lo,self.hi) for b in (y.lo,y.hi)]
        return I(min(vals)//I.D, -((-max(vals))//I.D))

    __rmul__ = __mul__

    def root(self):
        assert self.lo >= 0
        return I(isqrt(self.lo*I.D),isqrt(self.hi*I.D)+1)

    def in_range(self, x, y):
        return x*I.D < self.lo <= self.hi < y*I.D


def construction():
    b, r = I.of(b2).root(), I.of(r2).root()
    t, f = Q(1,2), I.of(Q(3,4)).root()
    # Partial-block entries of the two perpendicular between-block axes.
    a = (t-p)*I.of(1/(K*b2)).root()
    c = Q(-2,K)*I.of(30/b2).root()
    P,Y,R = I.of(p),b,r
    for step,h in enumerate((60,15),2):
        ct, st = Q(h*h-1,h*h+1), Q(-2*h,h*h+1)
        assert ct*ct+st*st == 1
        P,R = p*P-b*Y*ct-r*R, r*P-f*Y*(a*ct+c*st)+t*R
        Y = (1-P*P-R*R).root()
        assert min(P.lo,Y.lo,R.lo)>0
        if step == 2:
            assert P.lo > (2*p*p-1)*I.D
    diff = P-Y*I.of(Q(1,k)).root()
    assert diff.in_range(Q(21186728,10**8),Q(21186729,10**8))
    success = 1-Q(k,K)*diff*diff
    assert success.in_range(Q(95651499,10**8),Q(95651500,10**8))
    print("explicit three rounds: 0.95651499 < success < 0.95651500")
    return Q(success.lo,I.D)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    gap = construction()-upper_bound()
    assert gap > Q(52,10**6)
    print("PASS: strict separation > 0.000052 in success probability")
