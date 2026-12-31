"""Exact rational checks for capacity-abstain-two.md. Standard library only.

The tested rejection mesh uses H linear between A0 and B0, so R=B0^2-H^2
and the two amplitudes are rational. No floating-point optimizer is needed.
"""
from fractions import Fraction as Q

ONE = Q(1)
ZERO = Q(0)


def cosines(N):
    """First arc, including the first crossing. Preserve its sign for tuning."""
    k = 1-Q(4, N)
    cs = [ONE, k]
    while cs[-1] > 0:
        cs.append(2*k*cs[-1]-cs[-2])
    assert -1 <= cs[-1] <= 0
    assert all(x > y for x, y in zip(cs, cs[1:]))
    return cs


def active_step(n, t, cs, pair):
    """Amplitude at the marked and each other address in units 1/sqrt(n).

    Keep the last idle copy via its norm and its distinct-mark overlap.
    """
    p, q = pair
    old = cs[t-1]
    goal = max(ZERO, cs[t])
    assert (p+(n-1)*q)/n == old
    assert p*p+(n-1)*q*q == n
    r = ONE
    if cs[t] < 0:
        a = cs[1]*old
        r = a/(a-cs[t])
        assert 0 <= r < 1
    idle = (1-r*r)*(1-old*old)
    p, q = old+r*(p-old), old+r*(q-old)
    signed_mean = (-p+(n-1)*q)/n
    p, q = 2*signed_mean+p, 2*signed_mean-q
    assert (p+(n-1)*q)/n == goal
    assert (p*p+(n-1)*q*q)/n + idle == 1
    overlap = (2*p*q+(n-2)*q*q)/n - idle/(n-1)
    assert overlap == goal*goal-(1-goal*goal)/(n-1)
    return (p, q), overlap


def filter_check(c, j):
    B, A = (1+c)/2, (1-c)/2
    H = A+Q(j, 8)*c
    R, h, g = B*B-H*H, H+A, H-A
    assert 0 <= R <= c and 0 <= g <= h
    assert R == (1+g)*(c-g) and c == g+R/(1+g)
    P, E = (h*h+1-c*c)/2, g*g/2
    assert P+E+R == 1
    # Fixed inconclusive rate in the two-dimensional mean subspace.
    W = B*B+A*A
    assert W-R-2*E >= 0 and (W-R-2*E)**2 == (W-R)**2-(c-R)**2
    if j == 0:
        assert E == 0 and P == 1-c
        for keep in (ZERO, Q(2, 3), ONE):
            refusal = R+(1-keep)*P
            assert refusal == 1-keep*(1-c) and c <= refusal <= 1
    if j == 8:
        assert R == 0 and E == c*c/2
    return A, B, H, h, g, R, P, E


def split_half(n, c, local_overlap, data):
    """Both diagonal entries and every class of off-diagonal entries."""
    A, B, H, h, g, R, P, E = data
    assert Q(1, n) <= A <= H <= B
    q = 2*A*(B+H)/((n-1)*h*h+4*A*H)
    w = (B-H+2*H*q)/(2*B)
    s2 = 1-c*c
    assert 0 < q <= 1 and 0 <= w <= 1
    assert (n-1)*h*h*q == (1-w)*s2
    # Actual local-search Gram entries vs. the desired output Gram entries.
    before = (ONE, ONE, w*local_overlap+1-w, w+(1-w)*local_overlap, c)
    after = (R+h*h*(1-q)+g*g*q+w*s2,
             R+g*g*(1-q)+n*h*h*q,
             R+h*h*(1-q)+g*g*q-w*s2/(n-1),
             R+g*g*(1-q), R+h*g)
    assert before == after
    left_ok, right_ok = h*h*(1-q)+w*s2, n*h*h*q
    left_err, right_err = g*g*q, g*g*(1-q)
    assert (left_ok+right_ok)/2 == P
    assert (left_err+right_err)/2 == E
    if c == 0:
        assert w == Q(1, n) and left_ok == right_ok == 1


def gap_check(N):
    """Section 4: 2 sin(beta/2) <= beta <= 2 tan(beta/2)."""
    assert N >= 14
    beta_hi_sq, beta_lo_sq = Q(8, N-2), Q(8, N)
    m2_hi, m2_lo = Q(4, N*N), Q(2, N*N)
    delta2 = Q(1, N-2)
    sigma2_hi = m2_hi**2/(32*delta2)
    assert sigma2_hi <= Q(1, 2*N**3) < beta_lo_sq
    assert sigma2_hi/2 <= m2_lo/4
    # Require three times the angle loss in the theorem, for zeta <= 1.
    factor = Q(3, 64*N*N)
    assert Q(2, N)**2 >= beta_hi_sq*factor**2
    assert m2_lo/8 >= factor
    assert m2_lo**3/(256*delta2) >= beta_hi_sq*factor**2
    # eta/theta <= 1/(64*N^2*T) and T>=2 ensure theta-3*eta >= theta/2.
    assert Q(6, 128*N*N) <= 1


def strengthened_readout():
    """Keep the original A0. Test the weakest permitted c3=2*c_plus-c."""
    count = 0
    for i in range(17):
        c = Q(i,16)
        A0 = (1-c)/2
        for j in range(9):
            cp = c+(1-c)*Q(j,16)
            c3 = 2*cp-c
            assert c <= cp <= c3 <= 1
            # Regression for the reversed inequality in the first draft.
            if cp>c:
                assert A0 > (1-cp)/2
            for k in range(9):
                g = cp*Q(k,8)
                R = (1+g)*(cp-g)
                assert 0 <= R <= cp
                assert ((1+cp)/2)**2-R == (g+(1-cp)/2)**2
                assert cp-R == g*g+(1-cp)*g
                excess = A0*A0+c3-R-(A0+g)**2
                assert excess == (cp-c)*(1-g) >= 0
                count += 1
    return count


def scalar_grid():
    """Angle inequality and the loss retained from the unused sector."""
    count = 0
    for b in range(13):
        for a in range(b+1):
            B, A = Q(b, 12), Q(a, 12)
            rest = 1-B*B-A*A
            if rest < 0:
                continue
            u, v, d = A+B, B-A, B*B-A*A
            for j in range(9):
                l = rest*Q(j, 8)
                cost = (1-u*u)**2+2*u*u*l
                assert u*u*(2-u*u-v*v-2*l) == 1-d*d-cost
                assert cost == (u*u-1+l)**2+2*l-l*l >= l
                count += 1
    return count


def main():
    if not __debug__:
        raise SystemExit("Keep Python assertions enabled.")
    filters = splits = gaps = 0
    for N in range(2, 257):
        cs = cosines(N)
        if N <= 4:
            assert len(cs) == 2
        if N >= 4:
            # Inner product for two distinct marks after one uniform query.
            assert Q(N-2-2, N) == cs[1] >= 0
        if len(cs) >= 3 and cs[2] >= 0:
            gap_check(N)
            gaps += 1
        pair = (ONE, ONE)
        for t, raw in enumerate(cs):
            c = max(ZERO, raw)
            real = N >= 4 and N % 2 == 0 and t >= 1
            if real:
                pair, overlap = active_step(N//2, t, cs, pair)
            for j in range(9):
                data = filter_check(c, j)
                filters += 1
                if t == 0:
                    R, P, E = data[-3:]
                    assert P == E == (1-R)/2
                if real:
                    split_half(N//2, c, overlap, data)
                    splits += 1
    example = filter_check(cosines(20)[1], 6)
    assert example[-3:] == (Q(8, 25), Q(1, 2), Q(9, 50))
    assert gaps == 243
    readouts = strengthened_readout()
    assert readouts == 1377
    print("N=2..256 | angle grid", scalar_grid(), "| gap checks", gaps)
    print("stronger readout comparisons", readouts)
    print("filter cases", filters, "| refined-half Gram checks", splits)
    print("PASS: N=20 T=1 example (R, P, E) =", *example[-3:])


if __name__ == "__main__":
    main()
