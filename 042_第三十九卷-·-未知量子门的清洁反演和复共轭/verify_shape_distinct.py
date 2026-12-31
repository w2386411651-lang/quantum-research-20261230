"""Certificates for capacity-shape-distinct.md. Python 3.11+, python-flint 0.9.

The integer enumeration uses Fraction and integer arithmetic. The table uses
Arb intervals. No local input files, quadrature routines or optimizers.
"""
from fractions import Fraction as F
from math import isqrt, lcm
from pathlib import Path
import sys

try:
    from flint import arb as R, ctx
except ImportError:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / ".research-deps"))
    from flint import arb as R, ctx


def distinct(rem, first=1):
    # Strictly increasing lengths with given sum.
    yield (rem,)
    for a in range(first, (rem+1)//2):
        for rest in distinct(rem-a, a+1):
            yield (a,) + rest


def weight(e, n, root):
    # Original address-weighted quadratic, independently of the formula for F.
    x = min(F(1), 4*root/(2*e*n+3*root))
    return (e*n*x*x + root*(1-x)*(5-3*x)/2)/(root*root)


def integer_tests():
    count = groups = 0
    params = (F(1,8), F(1,2), F(3,4))
    for root in range(1, 11):
        size = root*root
        weights = []
        for e in params:
            vals = [weight(e,n,root) for n in range(size+1)]
            den = lcm(*(w.denominator for w in vals))
            weights.append([int(w*den) for w in vals])
        bounds = {}
        for k in range(1, (isqrt(1+8*size)-1)//2 + 1):
            q,r = divmod(size-k*(k+1)//2, k)
            lower = tuple(range(1,k)) + (size-k*(k-1)//2,)
            upper = tuple(i+q+(i>k-r) for i in range(1,k+1))
            assert sum(lower)==sum(upper)==size
            assert len(set(lower))==len(set(upper))==k
            bounds[k] = [(sum(w[i] for i in lower),sum(w[i] for i in upper))
                         for w in weights]
            groups += 1
        for p in distinct(size):
            assert sum(p) == size
            for (lo,hi),w in zip(bounds[len(p)],weights):
                assert lo <= sum(w[i] for i in p) <= hi
            count += 1
    print("distinct partitions",count,"(S,K) pairs",groups,"comparisons",count*len(params))


def positive_root(v):
    a, b, c = 20-8*v, 4+24*v, 3+18*v+5*v*v-2*v**3
    return (b+(b*b+4*a*c).sqrt())/(2*a)


def zero(z):
    assert z.contains(0) and abs(z)<R("1e-32"), z


def solve(e):
    left, right = R(0), R(1)/2
    target = e*e
    def f(x):
        return x*positive_root(x)-target
    for _ in range(140):
        mid = (left+right)/2
        if f(mid) < 0:
            left = mid
        else:
            assert f(mid) > 0
            right = mid
    assert f(left) < 0 < f(right) and right-left<R("1e-41")
    v = left.union(right)
    r = positive_root(v)
    k = v/e
    a, b, cut = 1/k-k/2, 1/k+k/2, 1/(2*e)
    assert 0 < k < cut < a < b and k*k < R(2)/3
    zero(e/k-r)
    zero((20-8*v)*r*r-(4+24*v)*r-3-18*v-5*v*v+2*v**3)
    zero((5-2*e*k)*((2*e+3*k)**2-e*e*k**4)-16*k*(3*k+4*e))

    # Independent endpoint derivative of the two moving integrals.
    def gap_prime(t):
        x,y = 1/t-t/2, 1/t+t/2
        assert t < cut < x
        fx,fy = R(5)/2-8/(2*e*x+3), R(5)/2-8/(2*e*y+3)
        return (1/(t*t)+R(1)/2)*fx-(1/(t*t)-R(1)/2)*fy-e*t
    zero(gap_prime(k))
    assert gap_prime(k-R("1e-33"))>0>gap_prime(k+R("1e-33"))
    low = e*k*k/2
    high = R(5)*k/2-4/e*((2*e*b+3)/(2*e*a+3)).log()
    assert 0<low<high<e
    return k,low,high


def dec(x, digits=8):
    scale = 10**digits
    n = (scale*x+R(1)/2).floor().unique_fmpz()
    assert n is not None and abs(scale*x-R(n)) < R(1)/2
    whole, rem = divmod(int(n),scale)
    return f"{whole}.{rem:0{digits}d}"


def table():
    c = R.pi()/4
    assert positive_root(R(1)/2)/2 > c*c
    prevk = prevgap = R(0)
    print("u E kappa L U gap percent")
    for label in ("1.01","1.1","1.25","1.5","2","4","10","100","forbidden"):
        if label=="forbidden":
            e = c
        else:
            s = 1/R(label)
            z = R.pi()*s.sqrt()
            e = c*(1-s+(1+s)*z.sin()/z)/2
        k,low,high = solve(e)
        gap = high-low
        assert k>prevk and gap>prevgap
        prevk,prevgap = k,gap
        print(label, *(dec(x) for x in (e,k,low,high,gap)), dec(100*gap/c,4))
    for j in range(1,129):
        solve(c*j/128)
    print("128 additional parameter intervals checked")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    ctx.prec = 256
    integer_tests()
    table()
    print("PASS")
