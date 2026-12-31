"""One-query zero-error checks. Python standard library, assertions enabled.

Float candidates do not certify any claim. Feasibility and dual upper
bounds are checked with Fraction after rounding. The strict threshold uses
integer square-root enclosures. No optimization package or external files.
"""
from fractions import Fraction as Q
from math import sqrt, isqrt
from itertools import combinations

ONE, ZERO = Q(1), Q(0)
GRID = 10**13
EPS = Q(1, 10**9)
TOL = Q(1, 10**8)


def rat(value):
    return Q(round(GRID*value), GRID)


def partitions(s, largest):
    if s == 0:
        yield ()
    for n in range(min(s, largest), 0, -1):
        for tail in partitions(s-n, n):
            yield (n,)+tail


def strict(A, small):
    """Compare A with (sum sqrt(n_i))^2 without rounding the sign."""
    lo = hi = GRID*sum(small)
    for m, n in combinations(small, 2):
        q = GRID*GRID*m*n
        r = isqrt(q)
        lo += 2*r
        hi += 2*(r+(r*r != q))
    assert lo >= A*GRID or hi < A*GRID
    return hi < A*GRID


def check_psd(F):
    """Exact Schur complements, allowing singular matrices."""
    while F:
        v = F[0][1:]
        a = F[0][0]
        assert a >= 0
        if a == 0:
            assert not any(v)
            F = [row[1:] for row in F[1:]]
        else:
            F = [[z-y*x/a for x, z in zip(v, row[1:])]
                 for y, row in zip(v, F[1:])]


def feasible(ns, x, p):
    """Full refusal Gram matrix on block means."""
    assert len(x) == len(p) == len(ns)
    assert all(isinstance(t, Q) for t in (*x, *p))
    assert min(x) >= 0 and sum(n*t for n, t in zip(ns, x)) <= 4
    assert all((n-1)*t <= n*s <= n for n, t, s in zip(ns, x, p))
    F = [[1-p[i] if i == j else 1-(xx+yy)/2
          for j, yy in enumerate(x)] for i, xx in enumerate(x)]
    check_psd(F)
    return sum(n*s for n, s in zip(ns, p))/sum(ns), min(p)


def candidates_x(ns, values):
    tail = [rat(x) for x in values]
    return [(4-sum(n*t for n, t in zip(ns[1:], tail)))/ns[0]]+tail


def average(ns):
    A, small = ns[0], ns[1:]
    S, N = sum(small), sum(ns)
    l, r = 0., float(A)
    for _ in range(65):
        z = (l+r)/2
        a = sqrt(1/A+z)-1/sqrt(A)
        if sum(n*sqrt(1/n+z) for n in small)+(S-2)*a < sqrt(A):
            l = z
        else:
            r = z
    b = [sqrt(1/n+z) for n in ns]
    C = S-2+b[0]*sum(n/w for n, w in zip(small, b[1:]))
    D = 4*b[0]/C
    x = candidates_x(ns, [D/w for w in b[1:]])
    p = [(n-1)*v/n for n, v in zip(ns, x)]
    p[0] = ONE if S == 2 else x[0]+rat((D+a*float(x[0]))/sqrt(A))-EPS
    lower = feasible(ns, x, p)[0]
    # Any u_i^2 >= n_i is allowed, even with rounding errors.
    u = [rat(sqrt(A))+Q(2, GRID)]
    u.extend(-rat(n*(a+w))-Q(2, GRID) for n, w in zip(small, b[1:]))
    assert all(v*v >= n for v, n in zip(u, ns))
    U = sum(u)
    lam = max([ZERO]+[(v*v/n+n-1-U*v)/n for v, n in zip(u, ns)])
    upper = (U*U+4*lam)/N
    assert lower > Q(4, N)
    assert 0 <= upper-lower < TOL
    assert lower-EPS <= rat(4*(1+z)/N) <= upper+EPS
    if S == len(small):
        closed = Q((A+S*(S-2))**2, A*(S-1)**2*N)
        assert lower <= closed <= upper
    return lower, upper


def two(A, S):
    """Exact minimizer and its derivative sign certificate."""
    if S == 2:
        assert feasible((A, S), [ZERO, Q(2)], [ONE, ONE]) == (1, 1)
        return ONE, Q(2)
    alpha = Q(S-1, S)
    y0 = Q(4*S, A*(S-2)+S*S)
    if A <= S*S:
        y, p = y0, Q(4*(S-1), A*(S-2)+S*S)
    else:
        y = 2/alpha-Q(2*(A-2), A-S)
        p = Q((A+S*(S-2))**2, (A*(S-1))**2)
    x = (4-S*y)/A
    c, b = 1-(x+y)/2, 1-alpha*y
    derivative = alpha*c-Q(A-S, A)*b
    assert 0 < y0 <= y <= Q(4, S) and 0 < b <= c
    assert (y == y0 and b == c and derivative >= 0) or derivative == 0
    assert feasible((A, S), [x, y], [1-c*c/b, 1-b])[1] == p > Q(4, A+S)
    return p, y


def wc_candidate(ns):
    A, small = ns[0], ns[1:]
    k = len(small)

    def at(t):
        lo, hi = 0., sqrt(A)
        for _ in range(57):
            a = (lo+hi)/2
            b, B = sqrt(A+a*a), sqrt(1+a*a)
            w = [min(max(sqrt(n+a*a), (n-1)*t), n*B+(n-1)*a)
                 for n in small]
            residual = b-(k-1)*a-sum(w)
            if residual < 0:
                hi = a
            else:
                lo = a
        y = [1-t/b]
        u = [b-a]
        gamma = [0.]
        for n, v in zip(small, w):
            u.append(-v-a)
            gamma.append(0 if n == 1 else (v*v-a*a-n)*n/(n-1))
            if (n-1)*t <= sqrt(n+a*a):
                y.append(1+t/sqrt(n+a*a))
            elif (n-1)*t >= n*B+(n-1)*a:
                y.append((t-a)/B)
            else:
                y.append(n/(n-1))
        G = sum(n*z for n, z in zip(ns, y))
        f = a*G+sum(v*z for v, z in zip(u, y))+2*(t-a)
        return b, residual, f, y, u, gamma, G

    lo, hi = 0., at(0)[0]
    for _ in range(57):
        t = (lo+hi)/2
        b, residual, f, y, u, g, G = at(t)
        if t > b or residual < -1e-10 or f < 0:
            hi = t
        else:
            lo = t
    return [4*z/G for z in y[1:]], u, g, 4/G


def worst(ns):
    A, small = ns[0], ns[1:]
    S, N = sum(small), sum(ns)
    cand, vec, mult, pred = wc_candidate(ns)
    x = candidates_x(ns, cand)
    p = [max(rat(pred)-EPS, (n-1)*v/n) for n, v in zip(ns, x)]
    lower = feasible(ns, x, p)[1]
    u = [rat(v) for v in vec]
    U = sum(u)
    g = [max(ZERO, min(v*v, rat(t))) for v, t in zip(u, mult)]
    assert all(0 <= m <= v*v for m, v in zip(g, u))
    denom = sum(v*v-m for m, v in zip(g, u))
    assert denom > 0
    lam = max([ZERO]+[(v*v-U*v-Q(n-1, n)*m)/n
                      for v, m, n in zip(u, g, ns)])
    upper = (U*U+4*lam)/denom
    assert lower > Q(4, N)
    assert 0 <= upper-lower < TOL
    assert lower-EPS <= rat(pred) <= upper+EPS
    if S == len(small):
        r = Q(A-S, S*(S-1))
        closed = (r+1)**2/((N-2)*r+r*r+1)
        assert lower <= closed <= upper
    agg, y = two(A, S)
    if all((n-1)*y >= n*agg for n in small):
        assert lower <= agg <= upper
    else:
        assert upper < agg
    return lower, upper


def check(ns):
    N, A, S = sum(ns), ns[0], sum(ns[1:])
    if N <= 4 or not S or S == 1:
        # Trivial cases: zero queries, padding to four, or querying a singleton.
        if S == 1:
            assert feasible(ns, [ZERO, Q(2)], [ONE, ONE]) == (1, 1)
        return 0
    baseline = Q(4, N)
    if not strict(A, ns[1:]):
        # Constant rank-one refusal matrix at equal weights.
        assert 1-baseline >= 0
        return 1
    av = average(ns)
    if len(ns) == 2:
        p = two(A, S)[0]
        assert p <= av[1]
        return 2
    wc = worst(ns)
    assert wc[0] <= av[1]
    if ns == (5, 1, 1):
        assert av[0] <= Q(5, 7) <= av[1]
        assert wc[0] <= Q(25, 43) <= wc[1]
    return 3


def main():
    if not __debug__:
        raise SystemExit("Keep Python assertions enabled.")
    counts = [0]*4
    for N in range(1, 25):
        for ns in partitions(N, N):
            counts[check(ns)] += 1
    extra = [(10, 1, 1, 1), (25, 2, 1), (25, 2, 2), (100, 10, 4, 3),
             (100, 3, 3, 3), (350, 7, 3, 2, 1), (500, 1, 1, 1),
             (1000, 10, 4, 3), (1000, 3), (101, 10), (100, 10)]
    for ns in extra:
        check(ns)
    print("N=1..24:", sum(counts), "partitions")
    print("trivial, baseline, strict-two, strict-many:", counts)
    print("PASS:", len(extra), "additional examples. Rational gaps < 1e-8.")


if __name__ == "__main__":
    main()
