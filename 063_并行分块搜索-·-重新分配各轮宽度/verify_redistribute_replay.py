"""Exact-sign replay via integral interval endpoints, units 10**(-64).
Run with python -B verify_redistribute_replay.py. Standard library only.
"""
from csv import DictReader
from math import isqrt
from pathlib import Path

T = 10**64


class I:
    def __init__(self, lo, hi=None):
        if hi is None:
            lo, hi = T*lo, T*lo
        assert type(lo) is type(hi) is int and lo <= hi
        self.lo, self.hi = lo, hi

    @staticmethod
    def wrap(y):
        return y if isinstance(y, I) else I(y)

    def __add__(self, y):
        y = I.wrap(y)
        return I(self.lo+y.lo, self.hi+y.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return -self + y

    def __mul__(self, y):
        y = I.wrap(y)
        a = [u*v for u in (self.lo, self.hi) for v in (y.lo, y.hi)]
        return I(min(a)//T, -((-max(a))//T))

    __rmul__ = __mul__

    def __truediv__(self, y):
        y = I.wrap(y)
        assert y.lo > 0
        return self * I(T*T//y.hi, -((-T*T)//y.lo))

    def __pow__(self, n):
        assert n == 2
        return self*self

    def __abs__(self):
        assert self.lo > 0 or self.hi < 0
        return self if self.lo > 0 else -self

    def sqrt(self):
        assert self.lo > 0
        return I(isqrt(T*self.lo), isqrt(T*self.hi)+1)

    def decimal(self, digits=13):
        lower = (self.lo*10**digits)//T
        assert 0 < lower and self.hi*10**digits < (lower+1)*T
        return "0."+str(lower).zfill(digits)


def replay(K, n, widths, pars, details=False):
    """Walk from a perfect readout to boundary 1, then complete its triangle."""
    J = len(widths)
    assert K >= 3 and J >= 3 and all(n < a < 2*n for a in widths[:-1])
    assert 0 < widths[-1] < n and len(pars) == J-1
    t = I(1)/K
    h, s = t.sqrt(), (1-t).sqrt()
    r = I(pars[-1])/100000
    read = (1-r**2).sqrt()
    p, b = h*read, s*read
    rho = I(widths[-1])/n
    W = 2*(rho*(1-rho)).sqrt()
    p, r = ((1-2*rho*t)*p+2*rho*h*s*b+h*W*r,
            abs(h*W*p+(2*rho-1)*r-s*W*b))
    for i in range(J-2, 0, -1):
        if details:
            print("  boundary", i+1, p.decimal(), r.decimal())
        b = (1-p**2-r**2).sqrt()
        rho = I(widths[i])/n
        f = rho-1
        A = 1-2*rho*t
        S = 2*(rho*t*(1-rho*t)).sqrt()
        d = (f*(1-f)/(rho*(1-rho*t))).sqrt()
        k = 1-d**2
        lam = (1-2*f-A*d**2)/k
        sigma = (k*(1-lam**2)).sqrt()
        sn = I(pars[i-1])/100000
        co = (1-sn**2).sqrt()
        p, r = (A*p+S*(d*r+k.sqrt()*b*co),
                abs(S*d*p-(1-2*f)*r+d*(1-2*f-A)/k.sqrt()*b*co+sigma*b*sn))
    assert p.lo > 0 and r.lo > 0 and (1-p**2-r**2).lo > 0
    if details:
        print("  boundary 1", p.decimal(), r.decimal())
    rem = widths[0]-n
    f = I(rem)/n
    P0 = (1-2*t)**2
    P1 = (1-2*(1+f)*t)**2
    R1 = 4*t*f*(1-f)
    jump = 8*t*(rem//2)*((rem+1)//2)/(n*n)
    mu = (P0-p**2)/(P0-P1)
    w = (r**2-mu*R1)/jump
    probs = [1-mu, mu-w, w]
    assert min(z.lo for z in probs)*100000 > 9*T
    assert max(z.hi for z in probs) < T
    return probs


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    root = Path(__file__).resolve().parent
    rows = {}
    with (root/"redistribute-replay.csv").open(encoding="utf8", newline="") as f:
        for a in DictReader(f):
            key = tuple(int(a[x]) for x in ("K", "n", "m"))
            ws, ps = rows.setdefault(key, ([], []))
            assert int(a["i"]) == len(ws)+1
            if ws:
                ps.append(int(a["parameter_1e5"]))
            else:
                assert not a["parameter_1e5"]
            ws.append(int(a["width"]))
    expected = [(99,3434,3751,7,50),(99,3499,3822,7,51),
                (894,6332,6917,22,107),(1336,26843,29321,27,461),
                (1336,38033,41544,27,654)]
    assert len(rows) == len(expected)
    for K,n,m,J,saved in expected:
        w, pars = rows[K,n,m]
        assert len(w) == J and sum(w) == J*m-saved
        assert max(w) > m and min(w) < n
        pr = replay(K,n,w,pars,details=(n == 3434))
        print("n", n, "sum", sum(w), "saved", saved, "first probabilities [truncated]")
        print(*(p.decimal() for p in pr))
    print("PASS: five exact constructions from integer parameters, all weights > 0.00009.")


if __name__ == "__main__":
    main()
