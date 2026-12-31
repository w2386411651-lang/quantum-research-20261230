"""Inverse thresholds in capacity-narrow.md. Python 3.9+, no external packages.

Run python -B verify_capacity_narrow.py for the checks, or pass K T n.
T=1 allows all K. For T>=2 this is restricted to continuous threshold <=1.
All decisions are integer/rational, via the earlier exact forward curves.
"""
import argparse
from fractions import Fraction as Q
from math import isqrt
from itertools import combinations_with_replacement

from parallel_curve import Curve as Envelope, turn
from full_curve import Curve as Exact


def one(K):
    """Continuous threshold for one round."""
    if type(K) is not int or K < 2:
        raise ValueError("integer K>=2 required")
    a = (K-isqrt(K-1)-1)//2
    assert 0 <= a and 2*a < K-1
    return a+Q((K-2*a)**2-K, 4*(K-1-2*a))


def guard(K, T, n):
    if any(type(v) is not int for v in (K, T, n)) or K < 2 or min(T, n) < 1:
        raise ValueError("integer K>=2, T>=1 and n>=1 required")
    if T >= 2 and not Envelope(K, 1, 1).at(T).admits(1):
        raise ValueError("T>=2 branch requires continuous threshold <=1")


def ceiling(K, T, n):
    """Return ceil(c*n) without approximating c."""
    guard(K, T, n)
    if T == 1:
        v = n*one(K)
        return -(-v.numerator//v.denominator)
    lo, hi = 0, n
    while hi-lo > 1:
        m = (lo+hi)//2
        if Envelope(K, n, m).at(T).admits(1):
            hi = m
        else:
            lo = m
    return hi


def minimum(K, T, n):
    """Minimum integer capacity for success one."""
    m = ceiling(K, T, n)
    if T == 1 or K == 2 or m == n:
        return m
    return m if Exact(K, n, m).at(T).meets(1) else m+1


def C(K, n, m, s):
    return (K-2-2*(K-1)*turn(n, m, s)[0])/K


def cutoff(K, T):
    """Certified N for which every n>=N has M(n)=ceil(c*n)."""
    guard(K, T, 1)
    if K == 2 or T == 1:
        return 1
    N = 2
    while True:
        N *= 2
        j = ceiling(K, T, N)
        lo, hi = j-1, j+1
        if lo <= 0 or hi >= N:
            continue
        left, right = Envelope(K, N, lo), Envelope(K, N, hi)
        if right.G <= T or left.l >= T:
            continue
        assert 1 <= right.l <= left.l
        # Every i*delta, i<=left.l, stays below pi at the upper endpoint.
        if any(turn(N, hi, i)[1] <= 0 for i in range(1, left.l+1)):
            continue
        for s in range(right.l, left.l+1):
            u, v = C(K, N, lo, s), C(K, N, hi, s)
            assert u < v
            if u <= 0 <= v:
                break
            lower = min(abs(u), abs(v))**2/K
            if lower < Q(K*K, 4*lo*(K-1)*N):
                break
        else:
            return N


def exceptions(K, T):
    """Enumerate all exceptional n. Runtime depends on the certified cutoff."""
    limit = cutoff(K, T)
    if limit == 1:
        return limit, []
    mesh = limit**3
    high = ceiling(K, T, mesh)
    bad = []
    for n in range(1, limit):
        m = ((high-1)*n)//mesh+1
        if m != (high*n+mesh-1)//mesh:
            m = ceiling(K, T, n)
        if m == n:
            continue
        j = m % K
        # Sufficient slack, with c <= high/mesh. See the angular loss bound.
        if n >= 3 and (m*mesh-high*n)*m*(K*n-m) >= mesh*n*j*(K-j):
            continue
        if not Exact(K, n, m).at(T).meets(1):
            assert Exact(K, n, m+1).at(T).meets(1)
            bad.append(n)
    return limit, bad


def brute_one(K, n):
    """Enumerate unordered allocations; unqueried mass can be mixed in."""
    N = K*n
    ans = N
    for parts in combinations_with_replacement(range(n+1), K):
        s = sum(parts)
        if s < ans and 2*s <= N and (K-1)*(N-2*s)**2 <= 4*(K*sum(t*t for t in parts)-s*s):
            ans = s
    return ans


def selftest():
    if not __debug__:
        raise SystemExit("Keep Python assertions enabled.")
    for K in range(2, 10):
        for n in range(1, 7):
            assert minimum(K, 1, n) == brute_one(K, n)
    print("PASS: 48 one-round instances by direct allocation enumeration")
    for T in range(2, 9):
        for n in range(1, 26):
            m = minimum(2, T, n)
            assert Exact(2, n, m).at(T).meets(1)
            assert m == 1 or not Exact(2, n, m-1).at(T).meets(1)
    print("PASS: 175 two-block checks")
    for K, N0 in enumerate((32, 128, 64, 128, 128, 256, 256, 1024), 3):
        limit, bad = exceptions(K, 2)
        print("two rounds", K, "cutoff", limit, "exceptions", bad)
        assert limit == N0 and not bad
    assert not Envelope(11, 1, 1).at(2).admits(1)
    for K, T, N0, n0 in ((6, 3, 128, 15), (7, 3, 128, 3),
                         (9, 4, 128, 4), (10, 4, 16384, 18)):
        limit, bad = exceptions(K, T)
        print((K, T), "cutoff", limit, "exceptions", bad)
        assert limit == N0 and bad == [n0]
    rows = 0
    gaps = []
    for T in range(2, 7):
        for K in range(3, 1000):
            if not Envelope(K, 1, 1).at(T).admits(1):
                break
            N = 10**6
            m0 = ceiling(K, T, N)
            for n in range(1, 36):
                # Integer ceiling independently bracketed by a fixed mesh.
                lo, hi = (m0-1)*n//N+1, (m0*n+N-1)//N
                m = lo if lo == hi else ceiling(K, T, n)
                r = m if Exact(K, n, m).at(T).meets(1) else m+1
                assert Exact(K, n, r).at(T).meets(1)
                assert r == 1 or not Exact(K, n, r-1).at(T).meets(1)
                assert m <= r <= min(m+1, n)
                if m < r:
                    gaps.append((K, T, n, m))
                rows += 1
    print("PASS: %d narrow cases, %d exceptions" % (rows, len(gaps)))
    assert rows == 5950 and len(gaps) == 18
    assert {(6, 3, 15, 4), (7, 3, 3, 1), (9, 4, 4, 1), (10, 4, 18, 5)} <= set(gaps)
    actual = Exact(7, 3, 1).at(3)
    assert actual.d0.x == Q(82, 189) and actual.d0.y == Q(66539, 357210)
    assert actual.cosine == 1 and actual.d0.w == actual.d0.v == 0
    optimistic = Envelope(7, 3, 1).at(3)
    assert optimistic.U == Q(4777, 9261) and optimistic.D == Q(26049760, 9261**2)
    print("PASS: exact three-round example")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("params", nargs="*", type=int, help="K T n")
    args = ap.parse_args()
    if not args.params:
        selftest()
    elif len(args.params) == 3:
        K, T, n = args.params
        try:
            print("ceil(c*n)", ceiling(K, T, n), "M(n)", minimum(K, T, n))
        except ValueError as e:
            ap.error(str(e))
    else:
        ap.error("expected either no arguments or K T n")
