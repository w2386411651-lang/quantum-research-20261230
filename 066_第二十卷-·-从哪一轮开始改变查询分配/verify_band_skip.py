"""Last skipped candidate and exact jump distribution for four rounds.
Python 3.11+, python-flint 0.9.0. All bounds checked by strict comparisons.
"""
from collections import Counter
from flint import arb_series as Series
import verify_analytic_short as sh
from verify_band_four import (A, Mat, Q, asball, ctx, deriv, hull, ratio,
                              score, test, I, ZMAX)
from verify_band_last import (FIRST, LAST, MAXK, D0, D1, endpoints,
                             first_derivatives, gap, mass)

ctx.prec = 158
ctx.cap = 16
FLO, FHI = Q(FIRST - 1, D0), I
FM = (FLO + FHI) / 2


def coeff(f, t, z, r, along_f=False):
    """Enclose Taylor coefficients through order r at every point in a box."""
    y = test(f, t, z)
    assert y and score(y, t, z, f) is not None
    _, J, _ = deriv(y, t, z, f)
    C = Mat([[q.mid() for q in row] for row in J.inv().tolist()])
    assert not C.det().contains(0)
    inv = (C * J).inv() * C
    assert all(q.is_finite() for q in inv.entries())
    rows = [[yi] for yi in y]
    try:
        for i in range(1, r + 1):
            # Set the i-th coefficient of each unknown to zero. The residual
            # at order i is minus J times the missing coefficient vector.
            ratio(Series([f, 1], prec=i + 1) if along_f else f)
            T = t if along_f else Series([t, 1], prec=i + 1)
            eq = sh.system([Series(q, prec=i + 1) for q in rows], T, z)
            assert len(eq) == len(rows) == 9
            assert all(q.prec > i for q in eq)
            rhs = Mat([[q[i]] for q in eq])
            delta = -(inv * rhs)
            for row, val in zip(rows, delta.entries()):
                assert val.is_finite()
                row.append(val)
    finally:
        ratio(f)
    return [2 * (sum(q[i] for q in rows[:4]) + rows[7][i])
            for i in range(r + 1)]


def slopes():
    # G = M_t(t,I,0) - M_t(t,I,ZMAX). Subtract coefficients before
    # substituting interval dt. The degree-10 remainder uses the full cell.
    B, C, Z = asball(I), A(0), asball(ZMAX)
    for i in range(8):
        t = hull(Q(i, 80000), Q(i + 1, 80000))
        a = coeff(B, t.mid(), C, 10)
        b = coeff(B, t.mid(), Z, 10)
        g = 11 * (coeff(B, t, C, 11)[11] - coeff(B, t, Z, 11)[11])
        dt = A(0, t.rad())
        for j in range(10, 0, -1):
            g = g * dt + j * (a[j] - b[j])
        assert A("4.99e-7") < g < A("5.272e-7"), (i, g)

    # Only the tiny z-range occupied by challengers needs mixed derivatives.
    f = hull(FLO, FHI)
    z = hull(Q(0), Q(1, 4 * D0**2))
    for i in range(32):
        t = hull(Q(i, 320000), Q(i + 1, 320000))
        y = test(f, t, z)
        assert y and score(y, t, z, f) is not None
        mz, dz, mf, df = first_derivatives(y, t, z, f)
        assert A("3.56") < mf < A("3.59")
        assert -A("12e-9") < mz < 0 and abs(dz) < A("4e-6")
        assert -159 < df < -148
    lo, hi = Q("9.39e-7"), Q("1.005e-6")
    mn, mx = Q("4.53e-15"), Q("4.66e-15")
    dz_max = Q(144, D0**2)
    assert lo < Q("4.99e-7") + Q(148, 12 * D1) - Q("4e-6") * dz_max
    assert hi > Q("5.272e-7") + Q(159, 12 * D0) + Q("4e-6") * dz_max
    assert mn < Q("3.56") / D1**2 - Q("12e-9") * dz_max
    assert mx > Q("3.59") / D0**2 + Q("12e-9") * dz_max
    for K, max_inc in [(10000, 3), (10600, 2), (15000, 1)]:
        assert hi / (K * (K + 1)) < max_inc * mn
    assert lo / (14100 * 14101) > mx
    print("PASS: derivative and spacing bounds, 8 + 32 cells", flush=True)


def interpolator(t):
    """Validated on all f in [FLO,I] and the full closed t interval."""
    assert abs(coeff(hull(FLO, FHI), t, A(0), 3, along_f=True)[3]) < 300
    assert 300 * (FHI - FLO)**3 < Q("1e-23")
    tables = []
    for f, z in [(FLO, 0), (FM, 0), (FHI, 0), (I, ZMAX)]:
        f, z = asball(f), asball(z)
        tables.append(coeff(f, t.mid(), z, 11))
        rem = coeff(f, t, z, 12)[12] * t.rad()**12
        assert abs(rem) < A("3e-22")

    def at(K):
        dt = 1 / A(K) - t.mid()

        def poly(coefs):
            w = coefs[-1]
            for c in coefs[-2::-1]:
                w = w * dt + c
            return w + A(0, A("3e-22"))

        y0, ym, y1, ref = [poly(q) for q in tables]

        def compare(k):
            assert FIRST - 1 <= k <= LAST
            n, m = 12 * k + 1, 13 * k + 1
            x = (A(k) / n - asball(FM)) / asball(FHI - FM)
            b = ym - ref + x * (y1 - y0) / 2 + x * x * ((y1 + y0) / 2 - ym)
            grid = hull(Q(0), Q((m % 2) * 144 * 12, 10**9 * n**2))
            return b + A(0, A("1e-23")) - grid

        return compare

    return at


def certify_band(left, right):
    at = interpolator(hull(Q(1, right), Q(1, left)))
    table = {}
    k = FIRST
    for K in range(left, right + 1):
        compare = at(K)
        if K == left:
            lo, hi = FIRST - 1, LAST
            while hi - lo > 1:
                m = (lo + hi) // 2
                if compare(m) < 0:
                    lo = m
                else:
                    hi = m
            k = hi
        while compare(k) < 0:
            k += 1
        # Search only proposes an answer. These two signs certify it.
        assert compare(k - 1) < -A("8e-19") and compare(k) > A("8e-19"), (K, k)
        table[K] = k
    jumps = {K: table[K + 1] - table[K] for K in range(left, right)}
    print("band", left, right, "indices", table[left], table[right],
          "jump counts", Counter(jumps.values()), flush=True)
    return table, jumps


def direct_check():
    """An independent pointwise check of the last skipped candidate."""
    for K, k in [(14384, 2320730), (14385, 2320732)]:
        t = Q(1, K)
        base = mass(I, t, ZMAX)
        assert gap(k - 1, t, base) < 0 < gap(k, t, base)
        r = gap(2320731, t, base)
        p = asball(t) * r * (2 * base + r)
        if K == 14384:
            assert A("6.0039e-18") < p < A("6.0040e-18")
        else:
            assert A("-2.9478e-20") < p < A("-2.9477e-20")
        print("K", K, "first k", k, "skipped k probability gap", p)


def main():
    endpoints()
    slopes()
    a, early = certify_band(10000, 10600)
    b, late = certify_band(14100, 15000)
    assert (a[10000], a[10600], b[14100], b[15000]) == (
        FIRST, 2315548, 2320437, 2321330)
    assert Counter(early.values()) == {1: 32, 2: 562, 3: 6}
    assert Counter(late.values()) == {0: 17, 1: 873, 2: 10}
    triples = [K for K, d in early.items() if d == 3]
    assert triples == [10011, 10027, 10044, 10063, 10087, 10118]
    assert [K for K, d in late.items() if d == 2] == [
        14113, 14133, 14153, 14175, 14199, 14225, 14254, 14288, 14328, 14384]
    assert max(K for K, d in late.items() if d >= 2) == 14384
    assert min(K for K, d in late.items() if d == 0) == 14588
    assert b[14384] == 2320730 and b[14385] == 2320732
    assert b[14588] == b[14589] == 2320935
    direct_check()
    # The first segment is strictly increasing, the tail takes every index.
    distinct = 14384 - 10000 + 1 + LAST - b[14385] + 1
    pos = distinct - 1
    two = LAST - FIRST - pos - 2 * len(triples)
    counts = {0: MAXK - 10000 - pos, 1: pos - two - len(triples),
              2: two, 3: len(triples)}
    assert counts == {0: 587905787, 1: 17204, 2: 1961, 3: 6}
    assert sum(d * c for d, c in counts.items()) == LAST - FIRST
    assert distinct == 19172 and LAST - FIRST + 1 - distinct == 1973
    print("PASS: last skip at K=14384, first plateau at K=14588")
    print("distinct lengths", distinct, "jump counts through final change", counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    main()
