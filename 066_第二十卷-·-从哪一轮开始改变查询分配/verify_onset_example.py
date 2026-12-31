"""Exact common block lengths in capacity-onset-example.md.
Python 3.11+ with python-flint 0.9.0. Keep assertions enabled.
"""
from verify_critical_shift import (
    A, Mat, Jet, Q, sh, ratio, hull, asball, deriv, critical_point,
    augmented, midpoint_inverse, ctx,
)

ctx.prec = 320
T_ALL = hull(Q(0), Q(1, 10**14))
T_EXAMPLE = asball(Q(1, 65536))
FMIN, FMAX = Q(".09230"), Q(".09242")
F = hull(FMIN, FMAX)
ZMAX = Q(1, 16900)
WMAX = Q(1, 25000)
ZERO = A(0)
D = 10**17


def geometry(T, Y, f, w, z):
    """Full-budget two-sector reduction and positive mass conditions."""
    j = len(Y) // 2
    ratio(f)
    trace = sh.system(Y + [w], T, z, True)
    assert A(".079") < f < A(".1") and 4*T < f and T < A(".01")
    assert T * (2 * (sum(Y[:j]) + Y[-1]))**2 < 1
    gamma = A(1)
    for i, row in enumerate(trace):
        a, u, v, _, g, ge = row
        assert a > u >= 0 and v > 0 and g > 0 and ge > 0
        c2 = sh.branch(a, u, v, T, g)[1]
        assert c2 > 0
        if i or j == 1:
            assert T * v * g < 1
            if j > 1:
                assert v < A(".27") * a and u < A(".57") * v
                gamma *= c2
        else:
            arg, amin, neg, w0, k, h = sh.signs(row)
            assert u > 0 and arg > 0 and amin > 0 and neg > 0
            assert w0 < A(".4") and k < 2 and h > 0
            assert ge > g / (1 + T * a * g)
            assert sh.branch(a, u, v, T, g, z)[1] > 0
    assert A('.9') < gamma < A('1.1')
    assert Q(1) - Q(".4") * Q("1.1")**2 / 4 - 2*Q(".1") > 0
    return trace[0]


def simultaneous(j, T):
    """Critical f on an entire interval of t, including an endpoint at 0."""
    a0, f0 = critical_point(j, T.mid())
    a = [x.mid() for x in a0]
    f = f0.mid()
    residual, d = deriv(a, T.mid(), f, ZERO)
    n = 2*j
    C = midpoint_inverse(augmented(d, n))
    r = [A("5e-11").upper()]*n + [A("5.5e-15").upper()]
    box = sh.rect(a+[f], r)
    _, d = deriv(box[:-1], T, box[-1], ZERO)
    B = (C*augmented(d, n)).tolist()
    dt = (C*Mat([[row[-3]] for row in d.tolist()])).entries()
    for i, (x, y, row) in enumerate(zip((C*residual).entries(), dt, B)):
        defect = abs(x) + abs(y)*T.rad()
        rem = sum(abs(b-int(i == k))*s for k, (b, s) in enumerate(zip(row, r)))
        assert defect + rem < r[i]
    return box[:-1], box[-1]


def enclosure(j, T):
    """One common contraction box for all (f,weight,z) of a given length."""
    w = hull(Q(0), WMAX) if j >= 7 else ZERO
    z = hull(Q(0), ZMAX) if j >= 7 else ZERO
    n = 2*j
    f0, w0 = F.mid(), w.mid()
    ratio(f0)
    a = sh.center(j, T.mid(), None)
    for _ in range(8):
        res, d = deriv(a, T, f0, w0, ZERO)
        H = Mat([q[:n] for q in d.tolist()[:n]])
        step = H.solve(Mat([[q] for q in res.entries()[:n]])).entries()
        a = [(x-v).mid() for x, v in zip(a, step)]
        if all(abs(x) < A("1e-70") for x in step):
            break
    assert all(q.is_exact() for q in a)
    # Keep t and z as full, independent intervals in this residual.
    res, d = deriv(a, T, f0, w0, z)
    H = Mat([q[:n] for q in d.tolist()[:n]])
    C = midpoint_inverse(H)
    err = Mat([[q] for q in res.entries()[:n]])

    def split(M):
        rows = M.tolist()
        return Mat([r[:n] for r in rows[:n]]), Mat([r[-2:] for r in rows[:n]])

    def defect(P):
        return [abs(x)+abs(b)*F.rad()+abs(c)*w.rad()
                for x, (b,c) in zip((C*err).entries(),(C*P).tolist())]

    eps = A("1e-28")
    rad = [(2*x+eps).upper() for x in defect(split(d)[1])]
    for _ in range(12):
        Y = sh.rect(a, rad)
        _, d = deriv(Y, T, F, w, z)
        H, P = split(d)
        B = (C*H).tolist()
        need = [x + sum(abs(b-int(i == k))*s for k,(b,s) in enumerate(zip(row,rad)))
                for i,(x,row) in enumerate(zip(defect(P),B))]
        if all(x < r for x, r in zip(need, rad)):
            break
        rad = [max(r, (x*A("1.25")+eps).upper()) for r, x in zip(rad, need)]
    else:
        raise AssertionError("contraction failed")
    last = d.tolist()[-1]
    tang = (C*H).solve(C*P)
    gf, gw = (Mat([last[-2:]]) - Mat([last[:n]])*tang).entries()
    a1, u, v, _, g, _ = geometry(T, Y, F, w, z)
    if j >= 7:
        # At weight zero the stationary point does not depend on z.
        zz = Jet(z, [A(1)])
        gz = sh.branch(a1, u, v, T, g, zz)[0].d[0]/4
        root, fj = simultaneous(j, T) if T is T_ALL else critical_point(j, T)
        assert all(abs(x-y)<r for x,y,r in zip(root,a,rad))
        assert -A(".9") < gf < -A(".6")
        assert -5 < gw < -3
        assert abs(gz) < A(".02")
        lo = int((fj * D).lower().floor().unique_fmpz())
        hi = int((fj * D).upper().ceil().unique_fmpz())
        assert asball(FMIN) < fj < A(".09238")
        assert lo < fj * D < hi
        print("  J", j, "f * 10^17 in", lo, hi)
        return D+lo, D+hi
    else:
        assert abs(gf) < 1
        # A smaller box at f0 separates the sign for lengths 1 to 6.
        b = A("5e-11").upper()
        assert all(b < r for r in rad)
        tight = sh.rect(a, [b]*n)
        small, d0 = deriv(tight, T, f0, w0, z)
        D0 = (C*split(d0)[0]).tolist()
        assert all(abs(x)+sum(abs(y-int(i==k))*b for k,y in enumerate(row))<b
                   for i,(x,row) in enumerate(zip((C*err).entries(),D0)))
        assert small.entries()[-1] < -A(".00008")
        assert F.rad() < A(".000061")


def least(n, a, ell):
    """Smallest admissible budget >= n*a/D."""
    r = ell - 1
    return r + ell*((n*a-r*D + ell*D-1)//(ell*D))


def first_candidate(L, H, R, ell):
    """Outward rounding weakens necessary inequalities for the even copy."""
    low = 1 if R == 7 else 1 + ell*D//(H[R]-L[R-2])
    for n in range(low, low + 100000):
        # The last two targets have distinct, ordered budgets.
        if R > 7 and (least(n,L[R-2],ell)+ell)*D >= n*H[R]:
            continue
        m = 1-ell
        for j in range(7,R+1):
            m = max(least(n,L[j-1],ell),m+ell)
            if m*D >= n*H[j]:
                break
        else:
            return n
    raise AssertionError("increase the search limit")


def witness(L, H, R, ell):
    n = first_candidate(L,H,R,ell)
    assert n >= 65
    budgets = []
    for j in range(7,R+1):
        m = least(n,H[j-1],ell)
        assert m%ell == ell-1
        assert FMIN <= Q(m,n)-1 <= FMAX
        assert m*D >= n*H[j-1]
        assert Q(".6")*(Q(L[j],D)-Q(m,n)) > Q(".02")/(4*n*n)
        budgets.append(m)
    assert all(x < y for x,y in zip(budgets,budgets[1:]))
    print("  R",R,"step",ell,"n",n,"m",budgets)
    return n


def fixed_score(j, m, n, unrestricted):
    """At K=65536, certify the gains for selected budgets."""
    t = T_EXAMPLE
    f = asball(Q(m,n)-1)
    z = asball(Q(m%2,4*n*n)) if unrestricted else None
    ratio(f)
    a = sh.center(j,t,z)
    for _ in range(4):
        r, H, _ = sh.deriv(a,t,z)
        a = [x.mid() for x in (sh.column(a)-H.solve(r)).entries()]
    r, H, _ = sh.deriv(a,t,z)
    C = midpoint_inverse(H)
    b = A("1e-45").upper()
    Y = sh.rect(a,[b]*len(a))
    _, H, _ = sh.deriv(Y,t,z)
    assert all(abs(x)+sum(abs(y-int(i==k))*b for k,y in enumerate(row)) < b
               for i,(x,row) in enumerate(zip((C*r).entries(),(C*H).tolist())))
    if unrestricted:
        assert 0 < Y[-1] < asball(WMAX)
        geometry(t,Y[:-1],f,Y[-1],z)
    else:
        geometry(t,Y,f,ZERO,ZERO)
    return t*(2*(sum(Y[:j])+Y[2*j-1]))**2


def compare_points():
    # Each row encloses (unrestricted - concentrated)*10**power
    # strictly between m0 and m0+1 in integer arithmetic.
    rows = [
        (7, 71, 65, 24, 44078451866),
        (7, 15704, 14377, 24, 67998132022),
        (8, 15705, 14377, 28, 15646977056),
        (12, 1922894, 1760280, 34, 25908787023),
        (16, 492437402, 450793273, 41, 15194840301),
    ]
    for j, m, n, power, m0 in rows:
        p = fixed_score(j, m, n, True)
        pe = fixed_score(j, m, n, False)
        assert 0 < pe < p < 1 and m0 < (p-pe)*10**power < m0+1
        print("  J", j, "n", n, "m", m, "gain", p-pe)


def verify(T):
    assert T is T_ALL or T is T_EXAMPLE
    print("K >= 10^14" if T is T_ALL else "K = 65536",flush=True)
    assert Q(".9")*(Q(".09238")-FMIN)+Q(".02")*ZMAX < 3*WMAX
    L, H = {}, {}
    L[6] = H[6] = int(D*(1+FMIN))
    assert L[6] == D*(1+FMIN)
    for j in range(1,7):
        enclosure(j,T)
    for j in range(7,17):
        L[j],H[j] = enclosure(j,T)
        assert H[j-1] < L[j] < H[j] < D*(1+FMAX)
    expected = [
        (65, 65), (18104, 36273), (32026, 64106), (109999, 220063),
        (439983, 879154), (1758544, 3517900), (7036848, 14071011),
        (28152749, 56300940), (112644762, 225273977), (450689488, 901343324),
    ] if T is T_ALL else [
        (65, 65), (14377, 28689), (27496, 54927), (109960, 220353),
        (440260, 878972), (1760280, 3517778), (7038325, 14076217),
        (28157985, 56316403), (112673841, 225319678), (450793273, 901581415),
    ]
    for R, pair in enumerate(expected, 7):
        for ell, value in enumerate(pair, 1):
            n = witness(L, H, R, ell)
            assert n == value


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    verify(T_ALL)
    verify(T_EXAMPLE)
    compare_points()
    print("PASS: all 40 minima, exact integer budgets and every positive multiple.")
