"""Exact block-search probabilities. See exact.md and readout.md.
All branching, including success exactly one, uses integer/rational arithmetic.
The decimal probability and transition parameter are for display only.
"""
from fractions import Fraction as Q
from dataclasses import dataclass
from functools import lru_cache
from decimal import Decimal, localcontext
import argparse


def dec(q):
    return Decimal(q.numerator) / Decimal(q.denominator)


@dataclass(frozen=True)
class Answer:
    K: int
    b: int
    T: int
    global_steps: int
    local_steps: int
    U: Q
    W: Q = Q(0)
    switch: tuple = ()  # a+b*sqrt(c)

    def meets(self, target):
        target = Q(target)
        if not 0 <= target <= 1:
            raise ValueError('target must lie in [0,1]')
        D = (1-target)*self.K/(self.K-1)
        H = self.U*self.U - self.W - D
        return self.U <= 0 or H <= 0 or H*H <= 4*self.W*D

    def value(self, digits=24):
        if self.meets(1):
            return Decimal(1)
        with localcontext() as ctx:
            ctx.prec = digits+12
            v = dec(self.U**2-self.W)/(dec(self.U)+dec(self.W).sqrt())
            out = Decimal(1)-v*v*(self.K-1)/self.K
            ctx.prec = digits
            return +out

    def coefficient(self, digits=24):
        if not self.switch:
            return None
        a, b, c = self.switch
        with localcontext() as ctx:
            ctx.prec = digits+16
            out = dec(a)+dec(b)*dec(c).sqrt()
            ctx.prec = digits
            return +out


@lru_cache(maxsize=2048)
def turn(n, j):
    """cos(2j asin(1/sqrt(n))) and sin(...)/sqrt(n-1), rational."""
    assert n >= 2 and j >= 0
    x, y, d = 1, 0, 1
    a, b, c = n-2, 2, n
    while j:
        if j & 1:
            x, y, d = a*x-(n-1)*b*y, b*x+a*y, c*d
        j >>= 1
        if j:
            a, b, c = a*a-(n-1)*b*b, 2*a*b, c*c
    return Q(x, d), Q(y, d)


def first_cross(test):
    lo, hi = 0, 1
    while not test(hi):
        lo, hi = hi, hi*2
    while lo+1 < hi:
        mid = (lo+hi)//2
        if test(mid):
            hi = mid
        else:
            lo = mid
    return hi


@lru_cache(maxsize=1024)
def full_depth(N):
    def past(j):
        p, s = turn(N, j)
        return p <= s
    return first_cross(past)


@lru_cache(maxsize=1024)
def local_limit(K, b):
    return first_cross(lambda n: turn(b, n)[0]*(2*K-2) <= K-2)


def weights(K, b, n):
    x, y = turn(b, n)
    return (K-2+2*x)/K, (K-2-2*(K-1)*x)/K, 2*(b-1)*y


def validate(K, b, T):
    if any(type(z) is not int for z in (K, b, T)) or K < 2 or b < 1 or T < 0:
        raise ValueError('integer K >= 2, b >= 1, T >= 0 required')


def solve(K, b, T, *, linear=False):
    """Return a schedule and success 1-(K-1)/K*max(U-sqrt(W),0)^2."""
    validate(K, b, T)
    N, h, m = K*b, K-1, K*(b-1)
    if not T:
        return Answer(K, b, T, 0, 0, Q(1))
    if K == 2 and b >= 2:
        n = min(T, local_limit(K, b))
        return Answer(K, b, T, 0, n, turn(b, n)[0])
    G = full_depth(N)
    if T >= G or b == 1:
        j = min(T, G)
        p, s = turn(N, j)
        return Answer(K, b, T, j, 0, p-s)

    def knot(n):
        j = T-n
        p, s = turn(N, j)
        A, C, Bm = weights(K, b, n)
        assert C < 0 and p > s > 0
        wm = h*s*(A+Bm) - (p-m*s)*C
        wp = h*s*(A-Bm) - (p+m*s)*C
        assert wp >= 0 or wm > 0
        return j, p, s, A, C, Bm, wm, wp

    def whole(n):
        j, p, s, A, C, Bm, wm, wp = knot(n)
        assert wp >= 0 and (j == 1 or wm >= 0)
        return Answer(K, b, T, j, n, A*p+(C-Bm)*s)

    def needs_test(n):
        return T-n > 1 and knot(n)[6] < 0

    def bridge(n):
        j, _, _, A, C, Bm, wm, wp = knot(n)
        assert j > 1 and wm < 0 and wp > 0
        p, s = turn(N, j-1)
        H, L, t = m+1, A+Bm, p-s
        g = 2*(p+(m-h)*s)/N
        if h*(s+g)*L-(p-g-m*(g-s))*C < 0:
            return None
        D = h*L*L+H*C*C
        w = H-m*t*t
        assert D > 0 and w > 0
        rad = h*L*L*w/D
        aa = (N-2*H)*(p+m*s)/(2*H*h*s)
        bb = N/(2*H*h*s)
        U, W = (A*m-Bm)*t/H, w*D/(h*H*H)
        return Answer(K, b, T, j-1, n, U, W, (aa, bb, rad))

    if linear:
        for n in range(T):
            if not needs_test(n):
                return whole(n)
            ans = bridge(n)
            if ans is not None:
                return ans
        raise AssertionError('loop invariant')
    if not needs_test(0):
        return whole(0)
    lo, hi = 0, min(T-1, local_limit(K, b))
    while lo+1 < hi:
        mid = (lo+hi)//2
        if needs_test(mid):
            lo = mid
        else:
            hi = mid
    return bridge(lo) or whole(hi)


def query_count(K, b, target=Q(1)):
    validate(K, b, 0)
    target = Q(target)
    if not 0 <= target <= 1:
        raise ValueError('target must lie in [0,1]')
    if K*target <= 1:
        return 0
    lo, hi = 0, full_depth(K*b)
    while lo+1 < hi:
        mid = (lo+hi)//2
        if solve(K, b, mid).meets(target):
            hi = mid
        else:
            lo = mid
    return hi


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('K', type=int)
    parser.add_argument('b', type=int)
    task = parser.add_mutually_exclusive_group()
    task.add_argument('--target', type=Q, default=Q(1), help='rational, e.g. 2/3, 0.99, 1')
    task.add_argument('--budget', type=int)
    args = parser.parse_args()
    T = args.budget
    if T is None:
        T = query_count(args.K, args.b, args.target)
        print('Minimum queries', T)
    ans = solve(args.K, args.b, T)
    print('Optimal probability (decimal)', ans.value())
    print('Exactly one', ans.meets(1))
    print('Global, transition, local', ans.global_steps, int(bool(ans.switch)), ans.local_steps)
    if ans.switch:
        print('Transition coefficient (decimal)', ans.coefficient())
    if not ans.meets(1) and ans.U.numerator.bit_length()+ans.W.numerator.bit_length() < 2000:
        print('Exact v = U - sqrt(W), U =', ans.U, 'W =', ans.W)
