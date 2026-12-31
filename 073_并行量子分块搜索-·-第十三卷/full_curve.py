"""Exact finite success thresholds for parallel block search (complete.md).

    python full_curve.py 10 63 2
    python full_curve.py 7 54 2 --budget 9 --target 1
    python full_curve.py 6 18 6 --target 9/10
    python full_curve.py --selftest

Use Curve(K,n,m).at(T).meets(target) and Curve(K,n,m).first(target=1).
Use rational strings or Fraction for thresholds. Only value() rounds for
display. The previous results are imported from the sibling modules
parallel_curve.py and single_rational.py, which also uses exact.py.
"""
import argparse
from collections import Counter
from dataclasses import dataclass
from decimal import Decimal, localcontext
from fractions import Fraction as Q

from parallel_curve import Curve as Envelope, turn
from single_rational import Curve as Single


def _nonpositive(a, b, y):
    """Test a+b*sqrt(y) <= 0 exactly. No independence of roots is assumed."""
    if not b or not y:
        return a <= 0
    if b > 0:
        return a < 0 and a*a >= y*b*b
    return a <= 0 or a*a <= y*b*b


@dataclass(frozen=True)
class Radical:
    """x - sqrt(y) - sqrt(w + v*sqrt(y)), with nonnegative y, w, v."""
    x: Q
    y: Q = Q(0)
    w: Q = Q(0)
    v: Q = Q(0)

    def at_most(self, a, b):
        """Compare with sqrt(a)+sqrt(b) by sign-aware squaring."""
        x, y, w, v = self.x, self.y, self.w, self.v
        if x <= 0 or x*x <= y:
            return True
        if not w and not v and not b:
            z = x*x-y-a
            return z <= 0 or z*z <= 4*y*a
        # In the basis 1,sqrt(y) write t=(x-sqrt(y))^2 and W=w+v*sqrt(y).
        # If t>W, square sqrt(t)-sqrt(W) <= sqrt(a)+sqrt(b).
        t0, t1 = x*x+y, -2*x
        if _nonpositive(t0-w, t1-v, y):
            return True
        # g=t+W-a-b <= sqrt(L)+sqrt(R), L=4*t*W, R=4*a*b.
        g0, g1 = t0+w-a-b, t1+v
        if _nonpositive(g0, g1, y):
            return True
        L0, L1 = 4*(t0*w+y*t1*v), 4*(t0*v+t1*w)
        R = 4*a*b
        h0, h1 = g0*g0+y*g1*g1-L0-R, 2*g0*g1-L1
        if _nonpositive(h0, h1, y):
            return True
        # h=g^2-L-R > 0. The final comparison is h^2 <= 4*L*R.
        return _nonpositive(h0*h0+y*h1*h1-4*L0*R, 2*h0*h1-4*L1*R, y)


def _target(target):
    target = Q(target)
    if not 0 <= target <= 1:
        raise ValueError("target must be in [0,1]")
    return target


@dataclass(frozen=True)
class Answer:
    K: int
    T: int
    branch: str
    d0: Radical
    cosine: Q = Q(1)
    kind = "exact"

    def meets(self, target):
        target = _target(target)
        cos2 = self.cosine**2
        if cos2 <= 1-target:
            return True
        scale = Q(self.K, self.K-1)
        return self.d0.at_most(scale*(1-target)*cos2, scale*target*(1-cos2))

    admits = meets

    def value(self, digits=36):
        """Rounded success probability for display. Thresholds use meets()."""
        if type(digits) is not int or digits < 1:
            raise ValueError("digits must be a positive integer")
        if self.meets(1):
            return Decimal(1)

        def dec(q):
            return Decimal(q.numerator)/Decimal(q.denominator)

        with localcontext() as ctx:
            ctx.prec = digits+24
            d = self.d0
            root = dec(d.y).sqrt()
            base = dec(d.x) - root - (dec(d.w)+dec(d.v)*root).sqrt()
            scale = Decimal(self.K)/(self.K-1)
            diff = base*dec(self.cosine)
            if self.cosine != 1:
                rad = max(Decimal(0), scale-base*base)
                diff -= (rad*dec(1-self.cosine**2)).sqrt()
            result = 1-max(Decimal(0), diff)**2/scale
            ctx.prec = digits
            return +result


def _middle(curve):
    """Choose the transition once for all budgets in complete.md (1)."""
    K, n, m = curve.K, curve.n, curve.m
    k, L = K-1, Q(K*n, m)
    M2, S = L-K, L-k
    p = 1-2/L
    u2 = (1-p*p)*curve.low
    r2 = 1-p*p-u2
    A = curve.A
    c2 = curve.H*curve.W2
    # turn's second component is sin(phi)/sqrt((n-m)/m).
    B_over_M = 2*turn(n, m, curve.l)[1]/K
    f = A+B_over_M  # F/M
    G = M2*B_over_M-A
    assert G > 0 and f > 0 and u2 > 0 and r2 > 0
    # Gu <= cP iff G^2*u^2 <= c^2*(p^2+M^2*r^2+2p*sqrt(M^2*r^2)).
    z = G*G*u2-c2*(p*p+M2*r2)
    if z <= 0 or z*z <= 4*c2*c2*p*p*M2*r2:
        return "complete", Radical(A*p, c2*u2, B_over_M**2*M2*r2)
    # (FJ-QD)/S with D^2=p^2+M^2*r^2+S*u^2+2p*sqrt(M^2*r^2).
    Q2 = G*G+S*c2
    x = M2*f*p/S
    y = (f/S)**2*M2*r2
    w = Q2*(p*p+M2*r2+S*u2)/(S*S)
    v = 2*p*Q2/(S*f)
    return "partial", Radical(x, y, w, v)


class Curve(Envelope):
    """Exact optima for K>=2, 1<=m<=n, including nonintegral n/m.

    The inherited valid flag refers only to the old envelope's ratio test.
    at() returns an exact answer for either value of that flag.
    """

    def __init__(self, K, n, m):
        if any(type(t) is not int for t in (K, n, m)) or K < 2 or not 1 <= m <= n:
            raise ValueError("integer K >= 2 and 1 <= m <= n required")
        super().__init__(K, n, m)
        self._single = Single(K, n, m) if m == 1 else None
        self._transition = None

    def at(self, T):
        if type(T) is not int or T < 0:
            raise ValueError("budget must be a nonnegative integer")
        if self._single is not None:
            old = self._single.at(T)
            return Answer(self.K, T, "single", Radical(old.U, old.W))
        if not self.valid and self.l < T < self.G:
            if self._transition is None:
                self._transition = _middle(self)
            branch, d0 = self._transition
            cosine = turn(self.K*self.n, self.m, T-self.l-1)[0]
            return Answer(self.K, T, branch, d0, cosine)
        old = super().at(T)
        assert old.kind == "exact"
        return Answer(self.K, T, "envelope", Radical(old.U, old.D))

    def first(self, target=1):
        target = _target(target)
        if target*self.K <= 1:
            return 0
        lo, hi = 0, self.G
        while lo+1 < hi:
            mid = (lo+hi)//2
            if self.at(mid).meets(target):
                hi = mid
            else:
                lo = mid
        return hi


def solve(K, n, m, T):
    return Curve(K, n, m).at(T)


def query_count(K, n, m, target=1):
    return Curve(K, n, m).first(target)


NINE = (
    (6, 65, 2, 9), (7, 54, 2, 9), (10, 7, 2, 4),
    (10, 63, 2, 13), (11, 63, 5, 8), (16, 31, 2, 11),
    (32, 27, 7, 8), (32, 54, 14, 8), (32, 63, 2, 23),
)


def selftest():
    """Deterministic checks using exact rational thresholds."""
    if not __debug__:
        raise RuntimeError("run self-test without -O")
    from two_exact import solve as two_rounds

    counts = Counter()
    # Exact equality with dependent roots, and perturbations far smaller
    # than the precision used in value(). All four square roots are active.
    tiny = Q(1, 10**100)
    for delta in (-tiny, Q(0), tiny):
        d = Radical(10+delta, Q(4), Q(5), Q(2))
        assert d.at_most(Q(4), Q(9)) == (delta <= 0)
        counts["root_comparisons"] += 1
    for q in range(1, 25):
        # The old envelope is exactly 529/1215 at two rounds. Its
        # attainability depends on the remainder of 5q modulo 15.
        curve = Curve(15, 19*q, 5*q)
        t = 2 if q % 3 == 0 or q >= 19 else 3
        goal = Q(529, 1215)
        assert curve.first(goal) == t and curve.first(goal+tiny) == 3
        counts["critical"] += 1
    for K,n,m,expected in ((6,15,4,4), (10,18,5,5), (16,14,3,7)):
        assert Curve(K, n, m).first() == expected
        counts["bridge"] += 1
    for K, n, m, expected in NINE:
        curve = Curve(K, n, m)
        t = curve.first()
        assert t == expected and curve.at(t).meets(1) and not curve.at(t-1).meets(1), (K,n,m,t)
        counts["nine"] += 1
    for K in (2, 3, 4, 5, 6, 7, 8, 10, 11, 16, 32, 64):
        for n in (1, 2, 3, 4, 5, 6, 7, 8, 11, 13, 17, 23):
            for m in range(1, n+1):
                key = K, n, m
                full, env, one = Curve(*key), Envelope(*key), Single(*key)
                two = two_rounds(*key)
                counts["parameters"] += 1
                goals = (Q(1,K), Q(1,2), Q(9,10), Q(99,100), Q(1))
                first = [None]*len(goals)
                for t in range(max(2, full.G)+1):
                    ans, upper, lower = full.at(t), env.at(t), one.at(t)
                    counts[ans.branch] += 1
                    for i, goal in enumerate(goals):
                        result = ans.meets(goal)
                        assert upper.admits(goal) >= result >= lower.meets(goal), (key,t,goal)
                        if upper.kind == "exact":
                            assert result == upper.admits(goal), (key,t,goal)
                        if t == 2:
                            assert result == two.meets(goal), (key,t,goal)
                            counts["two_round_checks"] += 1
                        if result and first[i] is None:
                            first[i] = t
                        assert result == (first[i] is not None), (key,t,goal)
                assert first == [full.first(g) for g in goals], key
                counts["thresholds"] += len(goals)
                if full.at(2).branch in ("complete", "partial") and not two.meets(1):
                    # Independently bracket the two-round optimum by dyadics.
                    lo, hi = Q(0), Q(1)
                    for _ in range(24):
                        mid = (lo+hi)/2
                        if two.meets(mid):
                            lo = mid
                        else:
                            hi = mid
                    assert full.at(2).meets(lo) and not full.at(2).meets(hi), key
                    counts["two_round_brackets"] += 1
    return dict(counts)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("K", "n", "m"):
        parser.add_argument(name, nargs="?", type=int)
    parser.add_argument("--budget", type=int, help="test this many rounds")
    parser.add_argument("--target", type=Q, help="success threshold, default 1")
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args()
    if args.selftest:
        if args.K is not None or args.budget is not None or args.target is not None:
            parser.error("--selftest takes no other arguments")
        print("PASS", selftest())
        for K,n,m,_ in NINE:
            print("K n m", K,n,m, "minimum exact rounds", query_count(K,n,m))
        return
    if args.m is None:
        parser.error("supply K n m or use --selftest")
    target = Q(1) if args.target is None else args.target
    try:
        curve = Curve(args.K, args.n, args.m)
        budget = args.budget
        if budget is None:
            budget = curve.first(target)
            print("Minimum rounds", budget)
        ans = curve.at(budget)
        print("Rounds", budget, "branch", ans.branch, "meets", target, ans.meets(target))
        print("Success (rounded)", ans.value(), "exactly one", ans.meets(1))
    except ValueError as err:
        parser.error(str(err))


if __name__ == "__main__":
    main()
