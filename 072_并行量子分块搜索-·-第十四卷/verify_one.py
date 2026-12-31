"""Finite exact checks of the one-round sandwich in para-one.md.

Run python -B verify_one.py next to parallel_curve.py, single_rational.py and
exact.py. Only the standard library and those local files are used. No output
file is created. All decisions use integers and rational arithmetic.
"""
from collections import Counter
from fractions import Fraction as Q
from math import isqrt
import sys

sys.dont_write_bytecode = True

from parallel_curve import Curve as Envelope
from single_rational import Curve as Single


def positive(u, d):
    """Whether u - sqrt(d) is positive."""
    assert d >= 0
    return u > 0 and u*u > d


def le(left, right):
    """Test [u - sqrt(d)]+ <= [w - sqrt(e)]+ exactly."""
    u, d = left
    w, e = right
    if not positive(u, d):
        return True
    if not positive(w, e):
        return False
    diff = u-w
    if diff >= 0:
        # sqrt(d) >= diff + sqrt(e)
        t = d-diff*diff-e
        return t >= 0 and t*t >= 4*diff*diff*e
    # sqrt(e) <= (-diff) + sqrt(d)
    t = e-diff*diff-d
    return t <= 0 or t*t <= 4*diff*diff*d


def rational_target(K, pair):
    """Exact success probability when the radical is rational, else None."""
    u, d = pair
    if not positive(u, d):
        return Q(1)
    q = Q(isqrt(d.numerator), isqrt(d.denominator))
    if q*q == d:
        return 1-Q(K-1, K)*(u-q)**2


def rotate(p, s, f):
    """Advance cos(i*d), sin(i*d) tan(d/2), where sin(d/2)^2 = f."""
    return (1-2*f)*p-2*(1-f)*s, 2*f*p+(1-2*f)*s


def global_path(f):
    pts = [(Q(1), Q(0))]
    while pts[-1][0] > pts[-1][1]:
        p, s = rotate(*pts[-1], f)
        assert s > 0 and p*p+(1/f-1)*s*s == 1
        pts.append((p, s))
    assert abs(p) <= s
    return pts


def cutoff(K, rho):
    k = K-1
    x, y = Q(1), Q(0)
    local = [Q(1)]
    while 2*k*(x-y) > K-2:
        x, y = rotate(x, y, rho)
        assert y > 0
        local.append((K-2+2*x)/K)
    C = (K-2-2*k*x)/K
    MB = 2*(1/rho-1)*y
    return local, C, MB


def suffix(p, s, steps, K, L):
    """Signed amplitudes. The third coordinate z means r/sqrt(L-K)."""
    k = K-1
    z = abs(s)
    total = p+s
    assert p > abs(s)
    for _ in range(steps):
        g = 2*(p-k*s+(L-K)*z)/L
        p, s, z = p-g, s+g, g-z
        assert p+s == total and p*p+k*s*s+(L-K)*z*z == 1
    if p <= s:
        assert p*p <= s*s  # idle interpolation into zero error
    else:
        assert abs(abs(p)-abs(s)) <= p-s
    return p, s, z


def check(K, n, m, stats):
    one = Single(K, n, m)
    upper = Envelope(K, n, m)
    rho = Q(m, n)
    L = K/rho
    k = K-1
    grid = global_path(rho/K)
    G = len(grid)-1
    assert G == upper.G == one.G
    stats['triples'] += 1
    stats['nonintegral'] += int(n % m != 0)
    stats['many_slots'] += int(m >= 1000)
    stats['large_K'] += int(K >= 256)
    stats['rho_equal_cut'] += int(rho == Q(3, 16))
    stats['rho_equal_half'] += int(rho == Q(1, 2))
    if m < n:
        local, C, MB = cutoff(K, rho)
        ell = len(local)-1
        A = local[-1]
        W2 = C*C/k + MB*MB/(L-K)
        assert ell == upper.l and A == upper.A and W2 == upper.W2
        assert W2 == Q(K, k)-A*A
        assert upper.H <= upper.high == k/(L-1) <= rho
        if rho >= Q(3, 16):
            assert ell == 1
        if ell+2 < G:
            assert L > 19 and A > 0
            if rho >= Q(3, 16):
                poly = 1-12/L+16/(L*L)
                assert A == 1-4/L and poly > 0
                assert (1-1/L)*poly**2 < Q(k, K)*A*A
            else:
                H = upper.high
                # A sin(2 theta) >= W (1 - sqrt(1-H)), after squaring.
                r = W2*(2-H) - A*A*4*(1-1/L)/L
                assert r <= 0 or r*r <= 4*W2*W2*(1-H)
                if K == 3:
                    assert rho < Q(3, 19) and A > Q(1, 5) and H <= Q(5, 7)*rho
                else:
                    assert A > Q(3, 8) and W2 < Q(7, K)
    else:
        ell = 0

    singles = [one.at(i) for i in range(G+3)]
    bounds = [upper.at(i) for i in range(G+2)]
    targets = {Q(0), Q(1, K), Q(3, 4), Q(9, 10), Q(1)}
    for T, bound in enumerate(bounds):
        key = (K, n, m, T)
        current = (singles[T].U, singles[T].W)
        nxt = (singles[T+1].U, singles[T+1].W)
        pair = (bound.U, bound.D)
        assert le(nxt, pair) and le(pair, current), key
        if T:
            prev = bounds[T-1]
            other = (prev.U, prev.D)
            assert le(pair, other), key
            if positive(*other):
                assert not le(other, pair), key
        if bound.kind == 'strict':
            assert not le(current, pair), key
            stats['strict'] += 1
        if T == G-1:
            assert singles[T+1].meets(1), key
        stats['budgets'] += 1
        stats['bridges'] += int(bool(singles[T].switch))
        if T in (1, ell, ell+1, G-1):
            u = rational_target(K, pair)
            if u is not None and Q(1, K) < u < 1:
                targets.update([u, u+(1-u)/100003])
                stats['rational_ties'] += 1
        # Verify the proof's actual construction, independently of the
        # one-sector optimizer. W = w[0]-sqrt(w[1]) is its signed difference.
        if m == n:
            w = (grid[min(T,G)][0] - grid[min(T,G)][1], Q(0))
            assert le(current, pair), key
            stats['whole_block'] += 1
        elif T <= ell:
            w = (local[T], Q(0))
            assert le(current, pair), key
            stats['early'] += 1
        elif T+1 >= G:
            w = (grid[G][0] - grid[G][1], Q(0))
            stats['global_finish'] += 1
        else:
            t = T-ell
            x = grid[t][0]
            assert pair == (A*x, (1-x*x)*W2), key
            if rho >= Q(3, 16):
                p, s = grid[T+1]
                assert ell == 1 and p > s > 0
                w = (p-s, Q(0))
                stats['large_rho'] += 1
                stats['large_cut_equal'] += int(rho == Q(3, 16))
            else:
                p, s = grid[t+1]
                b = -s if C > 0 else s
                pf, sf, rf = suffix(p, b, ell, K, L)
                expected = A*p-(abs(C)+MB)*s
                assert expected == pf-sf, key
                assert A*x >= expected and (A*x-expected)**2 >= (1-x*x)*W2, key
                assert p+b > 0, key
                w = (expected, Q(0))
                stats['small_rho'] += 1
                stats['small_K3'] += int(K == 3)
                stats['small_K4'] += int(K == 4)
                stats['negative_input'] += int(b < 0)
                stats['negative_terminal'] += int(min(pf, sf, rf) < 0)
                stats['idle_mixing'] += int(pf < sf)
            stats['interior_saturated'] += int(not positive(*pair))
        assert le(nxt, w) and le(w, pair), key

    for goal in sorted(targets):
        low = next(i for i, z in enumerate(bounds) if z.admits(goal))
        high = next(i for i, z in enumerate(singles) if z.meets(goal))
        assert low == upper.first(goal) and high == one.first(goal), (K,n,m,goal)
        assert low <= high <= low+1, (K, n, m, goal)
        if bounds[low].kind == 'strict':
            tie = rational_target(K, (bounds[low].U, bounds[low].D))
            if goal == tie:
                assert high == low+1
                stats['strict_ties'] += 1
        stats['targets'] += 1
        stats['round_gap'] += int(high == low+1)


def parameters():
    for label, Ks in (('development', (3,4,8,16)), ('check', (5,6,7,11,32,64,128))):
        for K in Ks:
            for n in (*range(1,13), 16,17,23):
                for m in range(1,n+1):
                    yield label,K,n,m
            for n,m in ((64,1),(97,2),(113,21),(987,185),(16000,2999),
                        (16000,3000),(16000,3001),(1000003,999999),
                        (1000003,333333),(1000003,500001)):
                yield label,K,n,m
    for K,n,m in ((257,97,17),(1024,32,6),(4096,11,2),
                  (65537,8,7),(100000,3,2),(100000,1,1)):
        yield 'large_K',K,n,m


def examples():
    for K, b, target, t in (
        (4,818,'9/10',26), (5,396,'9/10',21), (6,3,'9/10',2),
        (6,71,'9/10',10), (7,3,'1',3), (7,27,'1',9), (11,162,'9/10',22),
    ):
        low, one = Envelope(K,K*b,K), Single(K,K*b,K)
        assert low.valid and low.first(target) == t
        assert one.first(target) == t+1

    # Exact, possibly irrational targets in the period examples. Their
    # unrestricted optimum is certified by the equality/strictness theorem.
    for K,n,m,D,t in ((10,18,5,2,3),(8,7,2,4,2)):
        base = Envelope(K,n,m).at(t)
        target = (base.U,base.D)
        assert positive(*target) and rational_target(K,target) is None
        for q in range(1,17):
            e, c = Envelope(K,n*q,m*q), Single(K,n*q,m*q)
            assert e.valid == (q % D == 0)
            assert (e.at(t).U,e.at(t).D) == target
            x, y = c.at(t), c.at(t+1)
            assert not le((x.U,x.W),target) and le((y.U,y.W),target)

    # Post-scan example. The exact rational threshold is attained at two
    # rounds just on multiples of three and at every scale q >= 19.
    goal = Q(529,1215)
    for q in range(1,25):
        e, c = Envelope(15,19*q,5*q), Single(15,19*q,5*q)
        expected = (q % 3 == 0 or q >= 19)
        assert e.l == 1 and e.H == Q(1,9409)
        assert e.low == (Q(1,28*q*q) if q % 3 else 0)
        assert e.valid == expected
        two = e.at(2)
        assert two.U == Q(2915,3249) and two.D == Q(388,3249)**2
        assert rational_target(15, (two.U,two.D)) == goal
        assert two.kind == ('exact' if expected else 'strict')
        assert e.first(goal) == 2 and c.first(goal) == 3
        assert not two.admits(goal+Q(1,10**20))
        assert two.admits(goal-Q(1,10**20))


def main():
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    groups = {}
    for label,K,n,m in parameters():
        check(K,n,m,groups.setdefault(label,Counter()))
    examples()
    for group, stats in groups.items():
        print(group, dict(sorted(stats.items())))
    tally = sum(groups.values(),Counter())
    assert all(tally[k] for k in ('large_rho','small_rho','small_K3','small_K4',
        'negative_input','idle_mixing','nonintegral','large_cut_equal',
        'whole_block','large_K','bridges','strict','many_slots','round_gap'))
    print('PASS',dict(sorted(tally.items())))
    print('Additional checks: 7 grouping gaps, 32 period examples, 24 rational ties')


if __name__ == '__main__':
    main()

