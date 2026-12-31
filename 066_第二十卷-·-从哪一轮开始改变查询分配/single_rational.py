"""Exact single-block-sector parallel query probabilities (para-single.md).

The restriction is per phase sector, not a restriction on the hidden block.
Requires only the standard library and sibling files exact.py, parallel_curve.py.

Examples:
    python single_rational.py 7 3 2 --budget 2
    python single_rational.py 7 3 2 --target 1
    python single_rational.py 4 13 3 --target 9/10
    python single_rational.py --selftest

Use rational targets or strings for exact thresholds. The formula represented by
an Answer is 1 - (K-1)/K * max(U - sqrt(W), 0)**2. The decimal display is rounded.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
import argparse

import exact
from parallel_curve import Curve as UnrestrictedEnvelope, cross, turn


@dataclass(frozen=True)
class Answer(exact.Answer):
    """As in exact.Answer, but b=n/m can be fractional and T counts rounds."""
    b: Q


class Curve:
    """Single-block restriction. Unlike parallel_curve.Curve, at() is always exact."""

    def __init__(self, K, n, m):
        if any(type(x) is not int for x in (K, n, m)) or K < 2 or not 1 <= m <= n:
            raise ValueError("integer K >= 2, 1 <= m <= n required")
        self.K, self.n, self.m = K, n, m
        self.b = Q(n, m)
        # Every turn uses reduced integer parameters, even if n/m is not integral.
        self._a, self._c = self.b.numerator, self.b.denominator
        if K == 2:
            self.G = cross(lambda j: self._local(j)[0] <= 0)
        else:
            def hit(j):
                p, s = self._global(j)
                return p <= s
            self.G = cross(hit)

    def _global(self, j):
        return turn(self.K * self._a, self._c, j)

    def _local(self, j):
        return turn(self._a, self._c, j)

    def at(self, T):
        """Optimal success at budget T. All branch comparisons are exact."""
        if type(T) is not int or T < 0:
            raise ValueError("budget must be a nonnegative integer")
        K, b = self.K, self.b
        if T == 0:
            return Answer(K, b, T, 0, 0, Q(1))
        if K == 2:
            j = min(T, self.G)
            # At b=1 only the cosine is needed. The single round is saturated.
            return Answer(K, b, T, 0, j, self._local(j)[0])
        if b <= 2 or T >= self.G:
            j = min(T, self.G)
            p, s = self._global(j)
            return Answer(K, b, T, j, 0, p - s)

        k, L, M2 = K - 1, K * b, K * (b - 1)

        def coefficients(l):
            x, y = self._local(l)
            return (K-2 + 2*x)/K, (K-2 - 2*k*x)/K, 2*(b-1)*y

        # At a candidate junction l local rounds remain. The sign tested here
        # is that of W^- multiplied by k*s > 0. See exact.md (3)-(5).
        def need_bridge(l):
            if T - l == 1:
                return False
            p, s = self._global(T-l)
            A, C, MB = coefficients(l)
            return k*s*(A+MB) < (p-M2*s)*C

        def pure(l):
            p, s = self._global(T-l)
            A, C, MB = coefficients(l)
            return Answer(K, b, T, T-l, l, A*p + (C-MB)*s)

        if not need_bridge(0):
            return pure(0)
        end = cross(lambda l: 2*k*self._local(l)[0] <= K-2)
        # Only a neighboring true/false pair is required, not monotonicity.
        lo, hi = 0, min(T-1, end)
        while hi-lo > 1:
            l = (lo+hi)//2
            if need_bridge(l):
                lo = l
            else:
                hi = l

        j = T-lo-1
        p, s = self._global(j)
        A, C, MB = coefficients(lo)
        B = A+MB
        g = 2*(p+(M2-k)*s)/L
        if k*(s+g)*B < (p-g-M2*(g-s))*C:  # J(-1)<0
            return pure(hi)

        # A transition. H,D and w encode the constrained norm and the one
        # radical in the last difference; compare exact.md (6) and (15).
        H, t = 1+M2, p-s
        D, w = k*B*B+H*C*C, H-M2*t*t
        U = (A*M2-MB)*t/H
        W = w*D/(k*H*H)
        switch = ((L-2*H)*(p+M2*s)/(2*H*k*s), L/(2*H*k*s), k*B*B*w/D)
        return Answer(K, b, T, j, lo, U, W, switch)

    def first(self, target=1):
        """Minimum rounds for a rational target in [0,1]."""
        target = Q(target)
        if not 0 <= target <= 1:
            raise ValueError("target must lie in [0,1]")
        if target*self.K <= 1:
            return 0
        lo, hi = 0, self.G
        while hi-lo > 1:
            t = (lo+hi)//2
            if self.at(t).meets(target):
                hi = t
            else:
                lo = t
        return hi


def solve(K, n, m, T):
    return Curve(K, n, m).at(T)


def query_count(K, n, m, target=1):
    return Curve(K, n, m).first(target)


def _sign(x):
    return (x > 0) - (x < 0)


def _difference(x, y, z):
    """Exact sign of x + sqrt(y) - sqrt(z), y,z nonnegative."""
    if x < 0:
        return -_difference(-x, z, y)
    if not x:
        return _sign(y-z)
    h = z-x*x-y
    if h < 0:
        return 1
    return _sign(4*x*x*y-h*h)


def _compare(a, u, w):
    """Compare positive parts of a.U-sqrt(a.W) and u-sqrt(w)."""
    zero_a = a.U <= 0 or a.U*a.U <= a.W
    zero_b = u <= 0 or u*u <= w
    if zero_a or zero_b:
        return int(zero_b)-int(zero_a)
    return _difference(a.U-u, w, a.W)


def _two_rounds(K, n, m):
    """Independent check using the constrained ellipse in para-example.md (4)."""
    if K == 2:
        x = 1-Q(2*m, n)
        return (2*x*x-1 if x > 0 else Q(0)), Q(0)
    h = Q(m, K*n)
    if 4*h >= 1:
        return Q(0), Q(0)
    k = K-1
    p, b, M2 = 1-2*h, 2*h, 1/h-K
    # For a concentrated first round, minimizing the terminal difference
    # amounts to maximizing g+Y. Here Y^2 = r-z*(g-g0)^2, g in [gl,gr].
    g0 = (p+M2*b)/(1+M2)
    r = (1-M2*(p-b)**2/(1+M2))/k
    z = (1+M2)/k
    gl, gr = 2*h*(p+(M2-k)*b), 2*h*(p+(M2+k)*b)
    shift2 = r/(z*(1+z))
    if gl >= g0 and (gl-g0)**2 >= shift2:
        return p-gl-abs(gl+b), Q(0)
    if gr <= g0 or (gr-g0)**2 <= shift2:
        return p-gr-abs(gr-b), Q(0)
    return p-g0, r*(1+1/z)


def selftest():
    """Deterministic, no files or network. Includes exact comparisons of radicals."""
    if not __debug__:
        raise RuntimeError("run selftest without -O")
    counts = dict(parameters=0, budgets=0, integer=0, envelope=0, strict=0,
                  nonintegral_first=0, nonintegral_second=0, transitions=0,
                  targets=0, grouping_gaps=0, rounding_cases=0)

    def check(K, n, m):
        c = Curve(K, n, m)
        env = UnrestrictedEnvelope(K, n, m)
        counts["parameters"] += 1
        prev = None
        for t in range(c.G+2):
            ans = c.at(t)
            key = K, n, m, t
            counts["budgets"] += 1
            assert ans.global_steps + ans.local_steps + bool(ans.switch) <= t, key
            assert ans.W >= 0 and ans.meets(Q(1, K)), key
            if t >= c.G:
                assert ans.meets(1), key
            if ans.switch:
                x, y, rad = ans.switch
                assert rad >= 0 and y > 0, key
                assert _difference(x+1, y*y*rad, Q(0)) >= 0, key
                assert _difference(x-1, y*y*rad, Q(0)) <= 0, key
                counts["transitions"] += 1
            if prev is not None:
                assert _compare(ans, prev.U, prev.W) <= 0, key
            prev = ans
            upper = env.at(t)
            gap = _compare(ans, upper.U, upper.D)
            assert gap >= 0, key
            if upper.kind == "strict":
                assert gap > 0, key
                counts["strict"] += 1
            if K == 2 or m == n or t <= env.l or (m == 1 and upper.kind == "exact"):
                assert gap == 0, key
            counts["envelope"] += 1
            if n % m == 0:
                reference = exact.solve(K, n//m, t, linear=True)
                assert _compare(ans, reference.U, reference.W) == 0, key
                counts["integer"] += 1
            elif t == 1:
                assert _compare(ans, 1-Q(4*m, K*n), Q(0)) == 0, key
                counts["nonintegral_first"] += 1
            elif t == 2:
                assert _compare(ans, *_two_rounds(K, n, m)) == 0, key
                counts["nonintegral_second"] += 1
        for target in (Q(0), Q(1, K), Q(9, 10), Q(1)):
            t = c.first(target)
            assert c.at(t).meets(target) and (not t or not c.at(t-1).meets(target))
            assert t >= env.first(target)
            counts["targets"] += 1

    for K in (2, 3, 4, 5, 6, 7, 8, 11, 16, 32):
        for n in (1, 2, 3, 4, 5, 6, 7, 8, 11, 13, 17, 23):
            for m in range(1, n+1):
                check(K, n, m)
        for n, m in ((97, 2), (211, 3), (213, 17), (319, 29)):
            check(K, n, m)

    # All seven round differences from grouping.csv.
    for K, b, target, t in (
        (4, 818, "9/10", 26), (5, 396, "9/10", 21), (6, 3, "9/10", 2),
        (6, 71, "9/10", 10), (7, 3, "1", 3), (7, 27, "1", 9),
        (11, 162, "9/10", 22),
    ):
        env = UnrestrictedEnvelope(K, K*b, K)
        assert env.valid and env.first(target) == t
        assert query_count(K, K*b, K, target) == exact.query_count(K, b, target) == t+1
        counts["grouping_gaps"] += 1

    # Seventeen second-order or phase-rounding exceptions in the earlier volume.
    for K, goal, rows in (
        (3, "1", ((4, 2), (2110, 48), (686795, 849))),
        (8, "1", ((4784, 131), (7429, 163))),
        (16, "1", ((65606, 718),)),
        (5, "3/4", ((6, 2),)),
        (7, "3/5", ((6, 2), (24505, 131), (29651, 144), (44915, 177))),
        (11, "1/2", ((88, 9), (92464, 293))),
        (17, "3/8", ((4, 3), (35, 7), (19796, 144), (76439, 282))),
    ):
        for b, t in rows:
            c = Curve(K, 3*b, 3)
            assert c.at(t).meets(goal) and not c.at(t-1).meets(goal)
            counts["rounding_cases"] += 1
    # The two exact separations from para-example.md.
    assert solve(6, 4, 2, 2).U == Q(1, 9)
    assert solve(7, 3, 2, 2).U == Q(1, 441)
    assert query_count(7, 3, 2) == 3
    return counts


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("K", "n", "m"):
        ap.add_argument(name, nargs="?", type=int)
    group = ap.add_mutually_exclusive_group()
    group.add_argument("--budget", type=int, help="at most this many rounds")
    group.add_argument("--target", type=Q, help="required success, e.g. 9/10 (default 1)")
    group.add_argument("--selftest", action="store_true", help="run deterministic cross-checks")
    args = ap.parse_args()
    if args.selftest:
        if args.K is not None:
            ap.error("--selftest takes no positional arguments")
        print("PASS", selftest())
        return
    if args.m is None:
        ap.error("supply K n m or use --selftest")
    try:
        c = Curve(args.K, args.n, args.m)
        t = args.budget
        if t is None:
            t = c.first(1 if args.target is None else args.target)
            print("Minimum rounds", t)
        result = c.at(t)
    except ValueError as err:
        ap.error(str(err))
    print("Single-block sectors; effective block length", result.b)
    print("Rounds", t, "optimal success (decimal)", result.value())
    print("Exactly one", result.meets(1))
    print("Global, transition, local", result.global_steps, int(bool(result.switch)), result.local_steps)
    if result.switch:
        print("Transition coefficient (decimal)", result.coefficient())
    if not result.meets(1) and max(abs(x).bit_length() for z in (result.U, result.W)
                                   for x in (z.numerator, z.denominator)) < 1800:
        print("Exact 1-(K-1)/K*max(U-sqrt(W),0)^2: U", result.U, "W", result.W)


if __name__ == "__main__":
    main()
