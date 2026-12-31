"""Exact two-round parallel partial-search thresholds from para-example.md.

    python two_exact.py 7 3 2 --target 1
    python two_exact.py 7 3 2 --target 1 --single
    python two_exact.py 6 4 2 --target 99/100
    python two_exact.py --selftest

Use meets(K, n, m, target) with an integer, Fraction or rational string.
The optional keyword single=True restricts each sector to one block.
Only Python's standard library is needed, including for the self-test.
"""
import argparse
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as Q
from math import isqrt


@dataclass(frozen=True)
class _Quad:
    """a + b*sqrt(r). Operations stay in a common real quadratic extension."""
    r: Q
    a: Q
    b: Q = Q(0)

    def __add__(self, other):
        assert self.r == other.r
        return _Quad(self.r, self.a+other.a, self.b+other.b)

    def __sub__(self, other):
        if isinstance(other, _Quad):
            assert self.r == other.r
            return _Quad(self.r, self.a-other.a, self.b-other.b)
        return _Quad(self.r, self.a-other, self.b)

    def __mul__(self, other):
        if isinstance(other, _Quad):
            assert self.r == other.r
            return _Quad(self.r, self.a*other.a + self.r*self.b*other.b,
                         self.a*other.b + self.b*other.a)
        return _Quad(self.r, self.a*other, self.b*other)

    def nonpositive(self):
        """Compare with zero, preserving equality even for square r."""
        a, b, r = self.a, self.b, self.r
        if not b or not r:
            return a <= 0
        if b > 0:
            return a < 0 and a*a >= r*b*b
        return a <= 0 or a*a <= r*b*b


@dataclass(frozen=True)
class Answer:
    """Success equals 1 - (K-1)/K * max(U-sqrt(W), 0)^2."""
    K: int
    branch: str
    U: _Quad
    W: _Quad

    def meets(self, target):
        target = Q(target)
        if not 0 <= target <= 1:
            raise ValueError("target must be in [0,1]")
        # U <= sqrt(W) + sqrt(t). Check the sign before each squaring.
        if self.U.nonpositive():
            return True
        t = (1-target)*self.K/(self.K-1)
        z = self.U*self.U - self.W - t
        return z.nonpositive() or (z*z - self.W*(4*t)).nonpositive()


def solve(K, n, m, *, single=False):
    """Return an exact representation reusable for many rational targets."""
    if any(type(x) is not int for x in (K, n, m)) or K < 2 or not 1 <= m <= n:
        raise ValueError("integer K >= 2 and 1 <= m <= n required")

    def simple(branch, v):
        return Answer(K, branch, _Quad(Q(0), Q(v)), _Quad(Q(0), Q(0)))

    s = Q(m, K*n)
    if 4*s >= 1:
        return simple("one-round", 0)
    if K == 2:
        # The first local cosine is positive here. Clip the second at zero.
        return simple("two-block", 2*(1-Q(2*m, n))**2-1)
    if n == m:
        return simple("full-block", 1-12*s+16*s*s)

    k, j, p = K-1, m % K, 1-2*s
    h, M2 = 2*k*s, 1/s-K
    H = 1-2*h
    high = 4*s*s
    low = high if single else Q(4*j*(K-j), k*(K*n)**2)
    free = H*H*(1-p*p)/(k*H*H + 4*h*h*M2)
    b2 = min(high, max(low, free))
    r = M2*(1-p*p-k*b2)
    # g(x)=a+h*x and a=2s(p+Mc), where Mc=sqrt(r).
    a = _Quad(r, 2*s*p, 2*s)
    a2 = a*a
    P = _Quad(r, p)
    B = _Quad(r, b2)

    # The endpoint tests are H*a >= q*b (left) and H*a <= -q*b
    # (right). For q<=0 the right test always holds since H<0.
    q = h*(2+H)
    if q <= 0 or (B*(q*q) - a2*(H*H)).nonpositive():
        # At the selected endpoint Y=g-x and H*x=-|H|b.
        branch = "zero" if not b2 else ("left" if H > 0 else "right")
        return Answer(K, branch, P-a*2, B*(H*H))

    # Complete the square in Y^2=b^2+a^2+2(h-1)ax-h(2-h)x^2.
    # max(g+Y)=a/(2-h)+sqrt(2/(2-h)*(b^2+a^2/(h*(2-h)))).
    inv = 1/(2-h)
    W = (B + a2*(inv/h))*(2*inv)
    return Answer(K, "interior", P-a*inv, W)


def meets(K, n, m, target, *, single=False):
    """Whether the optimum with at most two rounds is at least target."""
    return solve(K, n, m, single=single).meets(target)


def _enclose(K, n, m, single):
    """Independent rational bounds via derivative bisection in (4).

    Used only in the self-test for K>=3, m<n, 4s<1. With x=b*t, |t|<=1,
    g+Y = a+h*b*t + norm(a+(h-1)*b*t, b*sqrt(1-t^2)).
    Its maximum changes by at most 2|da|+3|db| since 0<h<2.
    """
    eps = Q(1, 1 << 80)

    def floor_root(z):
        return isqrt(z // (eps*eps))*eps

    k, j, s = K-1, m % K, Q(m, K*n)
    p, lam, M2 = 1-2*s, 4*k*s, Q(K*(n-m), m)
    bmin2 = Q(4*j*(K-j), k*K*K*n*n)
    bfree2 = (1-p*p)/(k + lam**2*M2/(1-lam)**2) if lam != 1 else Q(0)
    b2 = 4*s*s if single else max(bmin2, min(4*s*s, bfree2))
    b = floor_root(b2)
    a = 2*s*p + floor_root(4*s*s*M2*(1-p*p-k*b2))
    h = lam/2

    def geometry(x):
        g = a+h*x
        return g, b*b+g*g-2*g*x, (h-1)*g-h*x  # g, Y^2, Y*Y'

    lo, hi = -b, b
    for _ in range(80):
        mid = (lo+hi)/2
        _, y2, d = geometry(mid)
        if d >= 0 or h*h*y2 >= d*d:
            lo = mid
        else:
            hi = mid
    g, y2, d = geometry(lo)
    lower = g + floor_root(y2) - 5*eps
    # The tangent to the concave quadratic Y^2 bounds it above on [lo,hi].
    ymax2 = y2 + max(0, 2*d)*(hi-lo)
    upper = a+h*hi + floor_root(ymax2) + 6*eps

    def success(gain):
        return 1-Q(k, K)*max(0, p-gain)**2

    return success(lower), success(upper)


def selftest():
    """All comparisons, including the independent enclosures, are rational."""
    if not __debug__:
        raise RuntimeError("run self-test without -O")
    counts = Counter()
    tiny = Q(1, 10**100)
    # The radicals cancel exactly: 1+sqrt(2)-sqrt(9/4+sqrt(2))=1/2.
    nested = Answer(4, "test", _Quad(Q(2), Q(1), Q(1)),
                    _Quad(Q(2), Q(9, 4), Q(1)))
    for delta in (-tiny, 0, tiny):
        assert nested.meets(Q(13, 16)+delta) == (delta <= 0)
        counts["equality_tests"] += 1
    # Exact equality and neighboring rational targets.
    for K, n, m, single, gap in (
        (2, 20, 1, False, Q(31, 50)),
        (12, 1, 1, False, Q(1, 9)),
        (6, 4, 2, True, Q(1, 9)),
        (7, 3, 2, True, Q(1, 441)),
        (3, 100, 1, False, 1-Q(16*99, 3*100**2)),
    ):
        exact = 1-Q(K-1, K)*gap**2
        for delta in (-tiny, 0, tiny):
            assert meets(K, n, m, exact+delta, single=single) == (delta <= 0)
            counts["equality_tests"] += 1

    assert meets(6, 4, 2, "99/100") and not meets(6, 4, 2, "99/100", single=True)
    assert meets(7, 3, 2, 1) and not meets(7, 3, 2, 1, single=True)
    assert meets(6, 18, 6, "9/10") and not meets(6, 18, 6, "9/10", single=True)
    for args in ((1, 5, 1, 1), (2, 1, 0, 1), (3, 2, 3, 1),
                 (4, 2, 1, 2), (3, 2, 1, -1)):
        try:
            meets(*args)
        except ValueError:
            continue
        raise AssertionError(args)

    checked = set()
    for K in (2, 3, 4, 5, 6, 7, 8, 11, 16, 32):
        for n in range(1, 19):
            for m in range(1, n+1):
                general = solve(K, n, m)
                single = solve(K, n, m, single=True)
                if m == 1 or n == m or K == 2:
                    assert general == single, (K, n, m)
                for target in (Q(1, K), Q(9, 10), Q(99, 100), Q(1)):
                    assert general.meets(target) >= single.meets(target), (K, n, m)
                for restricted, ans in enumerate((general, single)):
                    key = K, n, m, restricted
                    counts[ans.branch] += 1
                    assert ans.meets(Q(1, K)), key
                    if ans.branch in ("two-block", "full-block", "one-round"):
                        continue
                    # Check every branch plus a deterministic subset of the grid.
                    case = ans.branch, restricted
                    if case in checked and (7*K+3*n+m) % 11:
                        continue
                    checked.add(case)
                    lower, upper = _enclose(K, n, m, restricted)
                    assert 0 <= lower <= upper <= 1 and upper-lower < Q(1, 10**12), key
                    assert ans.meets(lower), key
                    if upper < 1:
                        assert not ans.meets(upper+min(tiny, 1-upper)), key
                    counts["enclosures"] += 1
    assert {branch for branch, _ in checked} == {"left", "right", "zero", "interior"}
    return dict(counts)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("K", "n", "m"):
        parser.add_argument(name, nargs="?", type=int)
    parser.add_argument("--single", action="store_true", help="only single-block sectors")
    parser.add_argument("--target", type=Q, help="required success, default 1")
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args()
    if args.selftest:
        if args.K is not None or args.single or args.target is not None:
            parser.error("--selftest takes no other arguments")
        print("PASS", selftest())
        return
    if args.m is None:
        parser.error("supply K n m or use --selftest")
    target = Q(1) if args.target is None else args.target
    try:
        ans = solve(args.K, args.n, args.m, single=args.single)
        result = ans.meets(target)
    except ValueError as err:
        parser.error(str(err))
    print("Single-block" if args.single else "Unrestricted", "branch", ans.branch)
    print("Two rounds meet", target, result)


if __name__ == "__main__":
    main()
