"""Exact checks for para-scale.md, including the two periodic examples.

Run: python verify_scale.py
No files, network or external packages. All comparisons use integers or Fraction.
The finite grid checks identities and inequalities; it is not a proof outside
the grid and does not re-prove the number-theoretic input of section 2.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from math import gcd, isqrt


def ceil_root(x):
    """Smallest nonnegative q with q^2 >= x, for x a positive fraction."""
    return 1 + isqrt((x.numerator-1)//x.denominator)


def radical_sign(a, b):
    """Sign of a + sqrt(b) for rational a and b >= 0."""
    assert b >= 0
    if a >= 0:
        return int(a > 0 or b > 0)
    return (b > a*a) - (b < a*a)


def rotate(x, y, f):
    # One step of angle h=2 asin sqrt(f). State is cos(t*h), sin(t*h)*tan(h/2).
    return (1-2*f)*x-2*(1-f)*y, 2*f*x+(1-2*f)*y


@lru_cache(maxsize=2048)
def local(K, f):
    """Compute the first cutoff by a linear recurrence, not angle rounding."""
    k = K-1
    x, y, ell = Q(1), Q(0), 0
    base = 2-4*f
    pre, R = base, Q(2)
    while 2*k*(x-y) > K-2:
        x, y = rotate(x, y, f)
        pre, R = R, base*R-pre
        ell += 1
        assert y > 0 and R == 2*x
        assert R.denominator == base.denominator**ell
    C = (K-2-2*k*x)/K
    A = (K-2+2*x)/K
    B2 = 4*(1-x*x)/K
    W2 = B2+C*C/k
    H = C*C/(k*W2)
    assert A*A+W2 == Q(K, k)
    assert -2*k*y <= K*C < 2*k*y
    assert 0 <= H <= k*f/(K-f)
    assert (C == 0) == (f == Q(K, 4*k))
    if C == 0:
        assert ell == 1 and A == Q(k-1, k) and B2 == Q(3*k-1, k*k)
    return ell, A, B2, H


def allocation(K, n, m, q):
    """Reconstruct the lower endpoint from the squared block counts."""
    g, j = divmod(m*q, K)
    N = K*n
    assert 0 <= g <= g+(j > 0) <= q*n
    sq = (K-j)*g*g+j*(g+1)**2
    num = K*sq-(q*m)**2
    assert num == j*(K-j)
    den = q*q*m*(N-m)
    assert (num == 0) == (q % (K//gcd(K, m)) == 0)
    assert 4*num <= K*K and (not num or num >= K-1)
    assert num*(N-m) <= (K-1)*m*den
    return Q(num, den)


def global_points(K):
    """At the special ratio, L=4k; return all angles up to G."""
    k = K-1
    f = Q(1, 4*k)
    pts = [(Q(1), Q(0))]
    while pts[-1][0] > pts[-1][1]:
        x, y = rotate(*pts[-1], f)
        assert x*x+(4*k-1)*y*y == 1 and y > 0
        pts.append((x, y))
    return pts


def special(K, n, m, stats):
    k = K-1
    N = K*n
    D = K//gcd(K, m)
    ell, A, B2, H = local(K, Q(m, n))
    assert H == 0 and ell == 1 and 4 % D == 0
    rad = (3*k-1)*(4*k-1)
    assert gcd(3*k-1, 4*k-1) == 1 and isqrt(rad)**2 != rad
    points = global_points(K)
    G = len(points)-1
    stats["special"] += 1
    stats[f"period_factor_{D}"] += 1
    for T in range(2, G):
        p, y = points[T-1]
        previous, y0 = points[T-2]
        r2 = 1-p*p
        U = 4*k*y0
        # v=A*p-(y/k)*sqrt(rad); both coefficients are positive.
        assert A*p > 0 and y > 0 and B2*r2 == (y/k)**2*rad
        assert A*A*p*p != B2*r2
        neg = A*A*p*p < B2*r2
        stats["v_negative" if neg else "v_positive"] += 1
        if neg:
            h0 = 1-A*A*p*p/(B2*r2)
            q0 = ceil_root(Q(K*K, 4*m*(N-m))/h0)
        else:
            # At h=s=0 in para-gap.md, F=1/Delta_1 and
            # Lambda/Delta_1 = L*g = 2*(p+y*sqrt(rad)).
            # D_g <= C_g/(2 B_g) iff q*N*H_-(q)*r2 <= C_g*Lambda*previous.
            # Dropping the positive radical gives a sufficient integer q0.
            # In Lambda = 2*(A+p*B_0/r), B_0/r = w*sqrt(rad).
            # Check both coefficients of L*Delta_1*g = Lambda.
            w = y/(k*r2)
            assert 2*y*w*rad-4 == 2*A and 2*p*w == 2*p*y/(k*r2)
            # C_g*Lambda*(B_0/r)-Lambda = 4+U*w*sqrt(rad) > 0.
            # Thus the lower gap coefficient is below the feasible upper one.
            assert 2*y*w*rad-2*A == 4 and U*w >= 0
            sufficient = Q(N*K*K, 4*m*(N-m))*r2/((U+2*p)*previous)
            q0 = max(1, -(-sufficient.numerator//sufficient.denominator))
        for q in sorted(set(range(1, 2*D+5)) | {max(1, q0-1), q0, q0+1, 101}):
            h = allocation(K, n, m, q)
            if neg:
                if q >= q0:
                    assert h <= h0 and A*A*p*p <= B2*(1-h)*r2
            elif q % D:
                # Exact radical comparison, including the sign of the gap branch.
                sig = radical_sign((U+2*p)*previous-q*N*h*r2, (2*y*previous)**2*rad)
                if q >= q0:
                    assert sig >= 0
                stats["quadratic_branch" if sig >= 0 else "linear_branch"] += 1
                assert h > 0 and q*q*h >= Q(k, m*(N-m))
            else:
                assert h == 0
            stats["special_late_scales"] += 1


def grid_case(K, n, m, stats):
    N = K*n
    D = K//gcd(K, m)
    ell, _, _, H = local(K, Q(m, n))
    stats["families"] += 1
    stats["nondividing"] += int(n % m != 0)
    stats["multiple_local_steps"] += int(ell > 1)
    scales = {1, 2, 3, 4, 5, 7, 8, 11, 16, 32, D, D+1, 2*D}
    if H:
        threshold2 = Q(K*K, 4*m*(N-m))/H
        q0 = ceil_root(threshold2)
        assert (q0-1)**2 < threshold2 <= q0*q0
        scales.update([max(1, q0-1), q0, q0+1, 2*q0])
        stats["largest_sufficient_q"] = max(stats["largest_sufficient_q"], q0)
        stats["nonspecial"] += 1
    else:
        special(K, n, m, stats)

    for q in sorted(scales):
        low = allocation(K, n, m, q)
        stats["scale_tests"] += 1
        assert Q(q*m, q*n) == Q(m, n)
        if q % D == 0:
            assert low == 0
        if H and q >= q0:
            assert low <= H
            stats["bound_checks"] += 1
        if H and q < q0 and low <= H:
            stats["earlier_ratio_match"] += 1
        if q % D and low > H:
            stats["outside_ratio"] += 1


def period(K, n, m, T, D, G):
    """Certify the example for all q via a worst-case ratio at q=1."""
    ell, A, B2, H = local(K, Q(m, n))
    assert (ell, H, K//gcd(K, m)) == (1, 0, D)
    pts = global_points(K)
    assert len(pts)-1 == G and 1 < T < T+1 < G
    p, y = pts[T-1]
    after, _ = pts[T]
    assert A*A*p*p > B2*(1-p*p)
    worst = allocation(K, n, m, 1)
    assert Q(K*K, 16*m*(K*n-m)) <= worst   # all q >= 2
    # The next round has a strictly smaller untruncated difference than v_T,
    # even at this largest possible lower endpoint. No irrational target is rounded.
    assert 0 < after < p and (1-worst)*(1-after*after) > 1-p*p
    for q in range(1, 65):
        low = allocation(K, n, m, q)
        assert low <= worst
        assert (low <= H) == (q % D == 0)
        assert A*A*p*p > B2*(1-low)*(1-p*p)
    if K == 8:
        assert A*p == Q(78, 98) and B2*(1-p*p) == Q(540, 98**2)
    else:
        assert (p, y) == (Q(127, 162), Q(17, 162))
        assert (A, B2) == (Q(8, 9), Q(26, 81))
        assert after == Q(391, 729)
        h0 = 1-A*A*after*after/(B2*(1-after*after))
        assert worst == Q(1, 35) and h0 == Q(909, 153790)
        assert worst/9 < h0 < worst
        # At q >= 2 all even q attain zero ratio, all odd q have ratio <= worst/9.
        assert all(allocation(K, n, m, q) == (worst/(q*q) if q % 2 else 0)
                   for q in range(1, 65))
    return tuple(T if q % D == 0 else T+1 for q in range(1, 9))


def ten_block_gap():
    """Recheck the stricter four-round exclusion at q=1 in para-gap.md (9).

    To avoid numerical square roots, symbols ending in _c are coefficients of
    sqrt(65). The original angle is from three global rounds; the modified
    comparison angle is defined by v=0.
    """
    K, n, m, k, L = 10, 18, 5, 9, 36
    N = K*n
    _, A, B2, _ = local(K, Q(m, n))
    pts = global_points(K)
    p, y = pts[3]
    prev, y0 = pts[2]
    h2 = (1-p*p)*allocation(K, n, m, 1)
    assert h2 == y*y and y > 0
    a2 = Q(k, K)
    pc = Q(1, 15)
    mc = Q(8, 15)
    assert 65*pc*pc == a2*B2 and 65*mc*mc == (L-K)*a2*A*A
    gc = 2*(pc+mc)/L
    b_over_r_c = Q(1, 12)
    assert 65*b_over_r_c**2 == B2/(a2*A*A)
    gap_c = A/(65*pc)+b_over_r_c
    delta_c = b_over_r_c-1/(65*k*gc)
    assert (gap_c, delta_c) == (Q(15, 52), Q(5, 156))
    U, V = L*y0, N*y/(2*prev)
    lambda_c = 2*p*gap_c
    Cg_c = (U/lambda_c+1/delta_c)/65
    Bg_c = V/(65*lambda_c)
    assert (U, V) == (Q(34, 9), Q(2080, 127))
    assert (Cg_c, Bg_c) == (Q(384, 575), Q(202176, 248285))
    assert y < Cg_c/(2*Bg_c) == Q(2159, 5265)
    eps_c = h2/(65*Cg_c)-gap_c*(a2*B2-p*p)
    assert eps_c == Q(4891, 41452398) > 0
    gap = a2*a2*(65*pc*pc/4)*(65*eps_c*eps_c)
    assert gap == Q(23921881, 451887258369600) > Q(529, 10**10)
    return gap


def main():
    if not __debug__:
        raise SystemExit("run without -O to keep assertions active")
    stats = Counter()
    blocks = (3, 4, 5, 6, 7, 8, 10, 11, 16, 32)
    for K in blocks:
        for n in range(2, 76):
            for m in range(1, n):
                grid_case(K, n, m, stats)
    assert stats["families"] == len(blocks)*75*74//2
    assert stats["special"] == sum(75//(4*(K-1)//gcd(K, 4)) for K in blocks)
    print("K =", blocks, "and 1 <= m < n <= 75")
    print("Ratios and scale tests:", dict(sorted(stats.items())))
    print("K=10, U_3 target, q=1..8:", period(10, 18, 5, 3, 2, 5))
    print("K=8,  U_2 target, q=1..8:", period(8, 7, 2, 2, 4, 4))
    print("K=10, q=1, four-round failure lower bound:", ten_block_gap())
    print("PASS")


if __name__ == "__main__":
    main()
