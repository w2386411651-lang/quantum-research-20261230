"""Verify eight finite zero-error thresholds in eight.md, without floating point.

Run python verify_eight.py [--details] with parallel_curve.py in this directory.
All interval endpoints are integer multiples of 10**(-30). Every operation
is rounded outwards, including conversion of non-grid rational constants.
"""
import argparse
from dataclasses import dataclass
from fractions import Fraction as Q
from math import isqrt

from parallel_curve import Curve, turn

# K, n, m, T, y, z. The decimal strings are exact rationals.
CASES = (
    (16, 31,  2, 11, "0.225027", "-0.530449"),
    ( 6, 65,  2,  9, "0.107565", "-1"),
    ( 7, 54,  2,  9, "0.154156", "0.370829"),
    (11, 63,  5,  8, "0.125456", "0.712294"),
    (32, 27,  7,  8, "0.233033", "0.068056"),
    (32, 54, 14,  8, "0.140230", "0.079877"),
    (32, 63,  2, 23, "0.162867", "0.230618"),
    (10,  7,  2,  4, "0.465082", "0.171763"),
)
# Global prefix length, cutoff ell, floor(10**9 * (s_final - p_final)).
CERTIFICATES = (
    (8, 2, 467972), (5, 3, 5903), (5, 3, 19083), (5, 2, 308134),
    (6, 1, 11374), (6, 1, 649400), (19, 3, 191599), (2, 1, 14284677),
)

D = 10**30


def ceildiv(num, den):
    return -((-num) // den)


def interval(value):
    if isinstance(value, I):
        return value
    if not isinstance(value, (int, Q)):
        raise TypeError("exact rational constants only")
    q = Q(value) * D
    return I(q.numerator // q.denominator, ceildiv(q.numerator, q.denominator))


@dataclass(frozen=True)
class I:
    """Closed interval [lo/D, hi/D]."""
    lo: int
    hi: int

    def __post_init__(self):
        assert isinstance(self.lo, int) and isinstance(self.hi, int)
        assert self.lo <= self.hi

    def __add__(self, other):
        b = interval(other)
        return I(self.lo + b.lo, self.hi + b.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-interval(other))

    def __rsub__(self, other):
        return interval(other) + (-self)

    def __mul__(self, other):
        b = interval(other)
        products = [x*y for x in (self.lo, self.hi) for y in (b.lo, b.hi)]
        return I(min(products) // D, ceildiv(max(products), D))

    __rmul__ = __mul__

    def __abs__(self):
        if self.lo >= 0:
            return self
        if self.hi <= 0:
            return -self
        return I(0, max(-self.lo, self.hi))

    def square(self):
        v = abs(self)
        return I(v.lo**2 // D, ceildiv(v.hi**2, D))

    def contains(self, value):
        return self.lo <= D*value <= self.hi


def root(value):
    a = interval(value)
    assert a.lo >= 0
    lo, hi = isqrt(D*a.lo), isqrt(D*a.hi)
    if hi**2 < D*a.hi:
        hi += 1
    assert lo**2 <= D*a.lo <= D*a.hi <= hi**2
    return I(lo, hi)


def verify(K, n, m, T, y_text, z_text, details=False):
    assert 1 < m < min(K, n)
    k, N, L = K-1, K*n, Q(K*n, m)
    y, z = Q(y_text), Q(z_text)
    assert 0 < y < 1 and -1 <= z <= 1
    c = Curve(K, n, m)
    ell, h = c.l, T-c.l-1
    assert 1 <= ell < T-1 < T < c.G
    assert h >= 1 and h+2+(ell-1) == T
    assert c.low == Q(K-m, N-m) and c.high == Q(k*m, N-m)
    assert min(y*y-c.low, c.high-y*y) > Q(1, 1000)
    assert not c.valid and c.first(1) == T
    # The envelope at T-1 is strictly below one, independently of attainability.
    last = c.at(T-1)
    assert last.U > 0 and last.U**2 - last.D > Q(1, 25)
    assert not last.admits(1)

    # Exact cos(alpha), sin(alpha)/sqrt(L-1) for the h-round prefix.
    ca, scaled_sine = turn(N, m, h)
    assert ca > 0 and scaled_sine > 0
    assert ca**2 + (L-1)*scaled_sine**2 == 1
    a = interval(ca)
    sin_alpha = root(L-1)*scaled_sine
    b, d = sin_alpha*y, sin_alpha*root(1-y*y)
    assert (a.square()+b.square()+d.square()).contains(1)

    # One address in each of m distinct blocks.
    e, f = root(Q(K, m)-1), root(L-Q(K, m))
    M, B = root(L-K), root(k)
    g = (a+e*b+f*d)*(2/L)
    q, s, u = a-g, abs(e*g-b), f*g-d
    assert min(q.lo, s.lo, u.lo) > 0
    assert (q.square()+s.square()+u.square()).contains(1)

    # One block with partial activation of the second layer.
    w = (q+B*z*s+M*u)*(2/L)
    p = q-w
    second_mass = (s*z-B*w).square()+s.square()*(1-z*z)
    sigma = root(second_mass*Q(1, k))
    r = M*w-u
    assert min(p.lo, sigma.lo, r.lo) > 0
    assert (p.square()+k*sigma.square()+r.square()).contains(1)
    initial_sum = p+sigma
    assert initial_sum.lo*10 > 3*D
    if details:
        print(f"K={K} n={n} m={m} T={T}   H in [{c.low}, {c.high}], y^2={y*y}")
        print(f"  U={last.U}   U^2-D={last.U**2-last.D}")
        print(f"  interval endpoints below use denominator {D}")
        for name, value in zip("a b d g q s u w p sigma r".split(),
                               (a, b, d, g, q, s, u, w, p, sigma, r)):
            print(f"  {name}: [{value.lo}, {value.hi}]")

    # Signed recurrence for the remaining ell-1 full local rotations.
    for _ in range(ell-1):
        delta = (p-k*sigma+M*r)*(2/L)
        p, sigma, r = p-delta, sigma+delta, M*delta-r
        assert (p.square()+k*sigma.square()+r.square()).contains(1)
        assert ((p+sigma)-initial_sum).contains(0)

    final_sum, gap = p+sigma, sigma-p
    assert final_sum.lo*10 > 3*D and gap.lo > 0
    assert gap.hi-gap.lo < D//10**23
    j = (gap.lo*10**9)//D
    assert j*D < gap.lo*10**9 <= gap.hi*10**9 < (j+1)*D
    if details:
        print(f"  p_f+s_f: [{final_sum.lo}, {final_sum.hi}]")
        print(f"  s_f-p_f: [{gap.lo}, {gap.hi}]")
    return h, ell, j


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true", help="print rational bounds")
    args = parser.parse_args()
    assert len(CASES) == len(CERTIFICATES) == len({row[:3] for row in CASES}) == 8
    print("K n m T h ell   strict interval for 10^9 * (s_f-p_f)")
    for row, expected in zip(CASES, CERTIFICATES):
        result = verify(*row, details=args.details)
        assert result == expected, (row, result, expected)
        h, ell, j = result
        print(*row[:4], h, ell, f"  ({j}, {j+1})")
    print("PASS: 8 exact minimum round counts. No conclusion on the ninth instance.")


if __name__ == "__main__":
    main()
