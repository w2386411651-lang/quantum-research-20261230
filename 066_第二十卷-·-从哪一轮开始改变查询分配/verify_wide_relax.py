"""Exact checks for wide-relax.md. Run with python verify_wide_relax.py.

Python 3.9+ standard library only. No data files or network access.
The grid counts apply to the relaxation and the sufficient conditions in
the note. Individual values of P_T outside those conditions are not inferred.
"""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as Q


DEVELOPMENT = (5, 8, 12, 16)
CROSS_CHECK = (3, 4, 7, 11, 19, 32, 64)


def sign(x):
    return int(x > 0) - int(x < 0)


def radical_sign(a, b, z):
    """Sign of a+b*sqrt(z) over the rationals, including exact zero."""
    assert z >= 0
    if b == 0 or z == 0:
        return sign(a)
    if a == 0 or sign(a) == sign(b):
        return sign(b)
    return sign(a) * sign(a*a - b*b*z)


@dataclass(frozen=True)
class Thresholds:
    relaxed: int
    fast: int
    ratio_fits: bool
    critical: bool

    def guaranteed(self):
        """Return a proven common threshold, or None for a one-round gap."""
        if self.fast == self.relaxed or self.ratio_fits:
            return self.relaxed
        if self.critical:
            return self.fast
        return None


def thresholds(K, n, m):
    if K < 3 or n < 1 or not n < m <= K*n//2:
        raise ValueError("Require K>=3, n>=1 and n<m<=floor(K*n/2)")
    N, k = K*n, K-1
    a, remainder = divmod(m, n)
    s = Q(remainder, n)
    t = 1 - 2*s
    p = 1 - Q(2*m, N)
    r2 = 4*s*(1-s)/K
    u2 = 1-p*p-r2
    assert u2 == Q(4, K*K)*(a*(K-a)-2*a*s+k*s*s) > 0
    assert K*K*k*u2 > 4*a*a
    H_high = u2/(1-p*p)
    H_low = Q((m % K)*(K-m % K), m*(N-m))
    assert 0 <= H_low <= H_high <= 1

    # h=p+sqrt(z), h^2=h2+2p*sqrt(z), (h-t)^2=ht2+2(p-t)*sqrt(z).
    z = k*u2
    h2 = p*p+z
    ht2 = (p-t)**2+z
    fits = True
    if remainder:
        assert H_low <= Q(1, 2)
        # H_req > 1/2 iff u^2 (h^2+K r^2) > 2r^2 (h-t)^2.
        assert radical_sign(u2*(h2+K*r2)-2*r2*ht2,
                            2*u2*p-4*r2*(p-t), z) > 0
        fits = radical_sign((1-p*p)*ht2-u2*(h2+K*r2),
                            2*(1-p*p)*(p-t)-2*u2*p, z) >= 0

    if k*p*p <= u2:
        return Thresholds(1, 1, fits, False)
    assert K >= 5 and (s < Q(1, 2) or fits)
    # At iteration i, old=cos((i-1)d), new=cos(i*d). Stop each test
    # separately at its first crossing. Never use squared cosines after it.
    old, new = Q(1), p
    i = 1
    relaxed = fast = None
    critical = False
    while relaxed is None or fast is None:
        if relaxed is None:
            test = radical_sign(k*p*p+u2-K*(1-old*old), -2*p, z)
            if old <= 0 or test <= 0:
                relaxed = i
                critical = old > 0 and test == 0
        if fast is None and (new <= 0 or k*new*new <= H_high*(1-new*new)):
            fast = i
        old, new = new, 2*p*new-old
        i += 1
    assert 2 <= relaxed <= fast <= relaxed+1
    if not remainder:
        assert relaxed == fast
    if critical and not fits:
        assert fast == relaxed+1
    return Thresholds(relaxed, fast, fits, critical)


def verify_counterexample():
    """Section 7. Check strict inequalities without evaluating angles."""
    p = Q(59, 64)
    u2 = Q(519, 4096)
    assert u2/(1-p*p) == Q(173, 205)
    assert 4**2 < Q(519, 31) < 5**2
    assert Q(32, 31)-Q(27, 32)**2 < Q(1, 3) < Q(58, 100)**2
    assert Q(32, 31)-Q(55, 64)**2 > Q(1071, 4096)
    assert 27**2*16 < 16089
    assert (1-p*p)*Q(25, 16) < Q(1071, 4096)
    cos_beta = 2*p*p-1
    assert cos_beta == Q(1433, 2048) > Q(69, 100)
    assert 1-cos_beta**2 < Q(73, 100)**2
    assert Q(27, 32)*Q(69, 100) > Q(58, 100)*Q(73, 100)
    result = thresholds(32, 4, 5)
    assert result.relaxed > 3 and not result.ratio_fits


def verify_saturated_pair():
    """Section 8. Use an exact change of direction in the second layer."""
    result = thresholds(12, 9, 11)
    assert result == Thresholds(2, 3, False, False)
    p = Q(43, 54)
    t = Q(5, 9)
    r2 = Q(42, 27**2)
    u2 = Q(899, 2916)
    assert p*p+u2+r2 == 1
    assert 12*(2*p*p-1)**2 + 4*p*p*r2 == Q(2207, 2187)
    c, s = Q(99, 101), Q(20, 101)
    assert c*c+s*s == 1
    # In the four-dimensional basis of section 8, the third-layer
    # coordinate is r*(2p+(t-p)(1-c)) - 2*sqrt(10)*sqrt(1-t^2)*s/12.
    P = 2*p*p-1+u2*(1-c)
    A = (2*p+(t-p)*(1-c))/27
    B = 2*s/27
    assert 35*B*B == Q(40, 144)*(1-t*t)*s*s
    assert P == Q(20195, 73629) < Q(11, 40)
    assert A == Q(4330, 73629) and B == Q(1080, 73629)
    assert 42*A*A > 35*B*B
    assert 42 < Q(13, 2)**2 and 35 > Q(59, 10)**2
    assert A*Q(13, 2)-B*Q(59, 10) < Q(3, 10)
    assert 12*Q(11, 40)**2+Q(3, 10)**2 < 1
    return 2


def verify_group(blocks):
    counts = Counter()
    gaps = []
    for K in blocks:
        for n in range(2, 13):
            for m in range(n+1, K*n//2+1):
                result = thresholds(K, n, m)
                counts["triples"] += 1
                counts["one"] += int(result.fast == 1)
                if result.fast != result.relaxed:
                    gaps.append((K, n, m, result.relaxed, result.fast))
                exact = result.guaranteed()
                if exact is None:
                    assert (K, n, m) == (12, 9, 11)
                    exact = verify_saturated_pair()
                assert exact == result.relaxed
                # Only count unsaturated budgets covered by Theorem 3.
                if not result.ratio_fits:
                    counts["strict"] += max(0, result.relaxed-3)
    return (counts["triples"], counts["one"], len(gaps), counts["strict"]), gaps


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so that verification is enabled")
    assert radical_sign(0, 1, 0) == radical_sign(6, -3, 4) == 0
    assert radical_sign(-6, 3, 5) == 1
    assert radical_sign(6, -3, 5) == -1
    verify_counterexample()
    verify_saturated_pair()
    dev, gaps1 = verify_group(DEVELOPMENT)
    cross, gaps2 = verify_group(CROSS_CHECK)
    assert dev == (1268, 494, 2, 0)
    assert cross == (4841, 1051, 3, 166)
    assert gaps1+gaps2 == [(12, 9, 11, 2, 3), (16, 7, 12, 2, 3),
                           (32, 4, 15, 2, 3), (32, 8, 30, 2, 3),
                           (32, 12, 45, 2, 3)]
    print("group: triples, one-round, distinct thresholds, strict budgets")
    print("development:", *dev)
    print("cross-check:", *cross)
    print("K n m Q_rel Q_fast")
    for row in gaps1+gaps2:
        print(*row)
    print("PASS: all 6109 minimum zero-error round counts equal Q_rel.")


if __name__ == "__main__":
    main()
