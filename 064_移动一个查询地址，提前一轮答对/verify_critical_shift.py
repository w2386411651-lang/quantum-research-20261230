"""Finite-block shift of the pure/balanced boundary.
Python 3.11+, python-flint 0.9.0. Keep assertions enabled.
All Decimal iterations and Newton centres are proposals only.
"""
from decimal import Decimal, localcontext
from flint import arb_series as Series
import verify_critical_pure as cp
import verify_critical_mix as cm
from verify_band_four import A, Jet, Mat, Q, asball, hull, ratio, sh, ctx

ctx.prec = 320
ctx.cap = 8
F0 = Q(".09236508544134287881067901618559160211392463459518")
F1 = F0 + Q(1, 10**50)
FG = Q(482433582458549056, 5223116290678061693)
MINN = 2 * 10**18
# J, positive t radius, quadratic Taylor error bound, last mixed integer K
# (None means no claim on the last mixed integer for this J).
DATA = [
    (3, "5e-7", 2000, None),
    (4, "2e-7", 3000, None),
    (5, "1e-7", 4000, None),
    (8, "1e-8", 6000, None),
    (10, "4e-9", 9000, None),
    (13, "1e-8", 110000, 100851975),
    (16, "1e-9", 2500000, 6461457825),
    (20, "1e-10", 1200000, 1656500103308),
    (25, "1e-12", 60000, 1699290577042735),
    (30, "1e-13", 20000, 1743186408017377820),
]


def infinite():
    """Enclose f_infinity by two signs using the uniform prefix estimates."""
    H, b, _, _ = cm.jac(cm.Y, cm.box(0), cm.box(0))
    inv = cm.inverse(H)
    slope = max(sum((int(i == j) - cm.dot(row, col)).absmax()
                    for j, col in enumerate(zip(*H))) for i, row in enumerate(inv))
    assert 10 * slope < cm.U
    assert max(sum(a.absmax() for a in row) for row in inv) < 7 * cm.U
    assert sum(a.absmax() for a in b) < 2 * cm.U
    assert cm.FL < F0 < F1 < cm.FH
    assert (F0 * 10**50).denominator == 1 and (F0 * 10**50) % 2 == 0
    for f0, sgn in [(F0, 1), (F1, -1)]:
        ratio(asball(f0))
        with localcontext() as c:
            c.prec = 85
            p = Decimal(f0.numerator) / Decimal(f0.denominator)
            seq = cp.newton(180, p)
            data = [(A(str(v)), A(str(cp.proposed_step(v, u, p)[-1])))
                    for u, v in zip(seq, seq[1:])]
        assert len(data) == 181 and seq[0] == 0
        u, t = A(0), A(0)
        for j, (v, z) in enumerate(data[:-1]):
            assert 0 < v < A(".232") and 0 <= u < A(".56") * v
            dr = A("1e-68")
            assert A("1.02") < z - dr < z + dr < A("1.06")
            assert sh.branch(z-dr, u, v, t, A(0))[2] > 1
            assert sh.branch(z+dr, u, v, t, A(0))[2] < 1
            _, _, _, R, Qo = sh.branch(z+A(0, dr), u, v, t, A(0))
            # e bounds |g_infinity(v) - u| at each proposed knot v.
            if j == 0:
                e = A(".56") * v
            else:
                e = (abs(R-prev) + A(".12") * e) / A(".13")
            prev, u = Qo, v
        v, z = data[-1]
        assert all(abs(a - A(h)) < A(".00032") for a, h in
                   zip((z, u, v), ("1.03238", ".22718", ".512213")))
        g, _, X, R, Qo = sh.branch(z, u, v, t, A(0))
        assert e < A("1e-57")
        rr = [abs(1-X), abs(R-prev)+A(".12")*e, abs(1-Qo-1/(4*v*v))]
        assert all(a < A("1e-58") for a in rr)
        gap = (sh.branch(z, u, v, t, A(0), A(0))[0] - g) / 4
        assert sgn * gap > A("1e-52")
        assert Q(2 * 7 * 10, 9) * Q("1e-58") < Q("1e-52")
        print("infinite f", f0, "gap before residual allowance", gap.str(12))


def deriv(y, t, f, w, z=A(0)):
    """Mass equations and quarter gap. Columns are y,t,f,w."""
    n = len(y)
    P = y + [t, f, w]
    V = [Jet(x, [A(int(i == k)) for k in range(n + 3)]) for i, x in enumerate(P)]
    ratio(V[-2])
    try:
        eq = sh.system(V[:n]+[V[-1]], V[-3], z)
        return Mat([[x.b] for x in eq]), Mat([x.d for x in eq])
    finally:
        ratio(f)


def midpoint_inverse(H):
    C = Mat([[x.mid() for x in row] for row in H.inv().tolist()])
    assert not C.det().contains(0)
    return C


def augmented(d, n):
    return Mat([q[:n] + [q[-2]] for q in d.tolist()])


def expansion(Y, t, f):
    """First and second Taylor coefficients of the critical f at t."""
    n = len(Y)
    _, d = deriv(Y, t, f, A(0))
    H = augmented(d, n)
    C = midpoint_inverse(H)
    inv = (C * H).inv() * C
    dt = (-inv * Mat([[row[-3]] for row in d.tolist()])).entries()
    ratio(Series([f, dt[-1]], prec=3))
    try:
        y = [Series([a, b], prec=3) for a, b in zip(Y, dt[:-1])]
        T = Series([t, 1], prec=3)
        eq = sh.system(y, T, None)
        z, u, v, t1, g, ge = sh.system(y, T, None, True)[0]
        eq.append((sh.branch(z, u, v, t1, g, A(0))[0] - ge) / 4)
        assert all(q.prec >= 3 for q in eq)
    finally:
        ratio(f)
    ddt = (-inv * Mat([[q[2]] for q in eq])).entries()
    assert all(x.is_finite() for x in dt + ddt)
    return dt[-1], ddt[-1]


def critical_point(j, t, y=None, f=None):
    """Validate y, f jointly on the pure branch with the tie equation."""
    if y is None:
        f = A(".092365")
        ratio(f)
        y = sh.center(j, t, None)
    n = 2 * j
    for _ in range(12):
        r, d = deriv(y, t, f, A(0))
        step = augmented(d, n).solve(r).entries()
        y = [(q - a).mid() for q, a in zip(y, step[:-1])]
        f = (f - step[-1]).mid()
        if all(abs(a) < A("1e-70") for a in step):
            break
    assert all(q.is_exact() for q in y + [f])
    r, d = deriv(y, t, f, A(0))
    C = midpoint_inverse(augmented(d, n))
    rad = A("1e-58")
    box = sh.rect(y + [f], [rad] * (n + 1))
    _, d = deriv(box[:-1], t, box[-1], A(0))
    B = C * augmented(d, n)
    for i, (a, row) in enumerate(zip((C*r).entries(), B.tolist())):
        assert abs(a) + sum(abs(b - int(i == k)) for k, b in enumerate(row))*rad < rad
    return box[:-1], box[-1]


def geometry(Y, t, f, w, z):
    """Check the global shape conditions up to the sign of the tie."""
    j = len(Y) // 2
    ratio(f)
    trace = sh.system(Y + [w], t, z, True)
    gamma = A(1)
    assert A(".079") < f < A(".1") and 4*t < f and t < A(".01")
    assert t * (2 * (sum(Y[:j]) + Y[-1]))**2 < 1
    for i, row in enumerate(trace):
        Z, u, v, _, g, ge = row
        assert Z > u >= 0 and v > 0 and g > 0 and ge > 0
        assert sh.branch(Z, u, v, t, g)[1] > 0
        if i == 0:
            arg, amin, neg, w0, k, h = sh.signs(row)
            assert u > 0 and arg > 0 and amin > 0 and neg > 0
            assert w0 < A(".4") and k < 2 and h > 0
            assert ge > g / (1 + t * Z * g)
            assert sh.branch(Z, u, v, t, g, z)[1] > 0
            zz = Jet(z, [A(1)])
            dz = sh.branch(Z, u, v, t, g, zz)[0].d[0] / 4
            assert -A(".006") < dz < -A(".004")
        else:
            assert v < A(".27") * Z and u < A(".57") * v and t * v * g < 1
            gamma *= sh.branch(Z, u, v, t, g)[1]
    assert A('.9') < gamma < A('1.1')
    assert Q(1) - Q(".4") * Q("1.1")**2 / 4 - 2*Q(".1") > 0


def domain(y, t, f, w):
    """Uniform stationary solutions and derivatives on a full parameter box."""
    n = len(y)
    T, F, W = t.mid(), f.mid(), w.mid()
    ratio(F)
    a = sh.center(n//2, T, None, y)
    for _ in range(10):
        res, d = deriv(a, T, F, W)
        H = Mat([q[:n] for q in d.tolist()[:n]])
        step = H.solve(Mat([[q] for q in res.entries()[:n]])).entries()
        a = [(x-v).mid() for x, v in zip(a, step)]
        if all(abs(x) < A("1e-70") for x in step):
            break
    assert all(q.is_exact() for q in a)
    # Use the same ball for z as for t, independently in each occurrence.
    z = t
    res, d = deriv(a, T, F, W, z)
    H = Mat([q[:n] for q in d.tolist()[:n]])
    C = midpoint_inverse(H)
    delta = [x.rad() for x in (t, f, w)]
    err = Mat([[q] for q in res.entries()[:n]])

    def bound(d):
        p = Mat([row[n:] for row in d.tolist()[:n]])
        return [abs(q) + sum(abs(u)*v for u, v in zip(row, delta))
                for q, row in zip((C*err).entries(), (C*p).tolist())]

    floor = A("1e-56")
    rad = [2*x.upper()+floor for x in bound(d)]
    for _ in range(10):
        Y = sh.rect(a, rad)
        _, d = deriv(Y, t, f, w, z)
        H = Mat([q[:n] for q in d.tolist()[:n]])
        B = (C*H).tolist()
        e = [a0 + sum(abs(q-int(i==k))*s for k, (q, s) in enumerate(zip(row, rad)))
             for i, (a0, row) in enumerate(zip(bound(d), B))]
        if all(x < b for x, b in zip(e, rad)):
            break
        rad = [max(r, (x*A("1.25")).upper()+floor) for r, x in zip(rad, e)]
    else:
        raise AssertionError("contraction failed")
    p = Mat([row[n:] for row in d.tolist()[:n]])
    tang = (C*H).solve(C*p)
    gt, gf, gw = (Mat([d.tolist()[-1][n:]]) - Mat([d.tolist()[-1][:n]])*tang).entries()
    assert A(".35") < gt < A("1.13")
    assert -A(".78") < gf < -A(".64")
    assert -A("4.1") < gw < -A("3.3")
    geometry(Y, t, f, w, z)
    return a, rad, Y


def lower(x, places):
    """Return a left endpoint with certified width 10^-places."""
    scale = 10**places
    lo = int((x * scale).floor().unique_fmpz())
    assert lo < x * scale < lo + 1
    return str(lo // scale) + "." + str(lo % scale).zfill(places)


def local_gain(y, f):
    """Constants at t=0, z=w=0. Check agreement with the pure root box."""
    n = len(y)
    j = n // 2
    assert A(".17") < y[-2] < A(".26") and A(".509") < y[-1] < A(".514")
    assert all(1 < a < A("1.05") for a in y[:j])
    assert all(0 < a < A(".56")*b for a, b in zip(y[j:-2], y[j+1:-1]))
    t = A(0)
    _, mat = deriv(y, t, f, A(0))
    rows = mat.tolist()
    h = Mat([q[:n] for q in rows[:n]])
    u = h.solve(Mat([q[n:] for q in rows[:n]]))
    gt, gf, gw = (Mat([rows[-1][n:]]) - Mat([rows[-1][:n]])*u).entries()
    assert gt > 0 > gf and gw < 0
    M = 2 * (sum(y[:j]) + y[-1])
    c = M * gt * gt / (-gw)
    assert c > 0
    if j == 3:
        assert A("0.760494745689") < c < A("0.760494745690")
    if j == 30:
        assert A("10.184166981595") < c < A("10.184166981596")
    print("  K^3 probability coefficient", lower(c, 12))


def verify(j, eps, bound, last):
    ep = Q(eps)
    y, fj = critical_point(j, A(0))
    s, d = expansion(y, A(0), fj)
    print("J", j, "f(0)", lower(fj, 26), "s", lower(s, 26), "quadratic",
          lower(d, 14), flush=True)
    assert fj < asball(F0) and A(".95") < s < A("1.01") and A(".84") < d < A(".89")
    local_gain(y, fj)
    t = hull(Q(0), ep)
    f = fj + A(0, 3*asball(ep))
    center, rad, Y = domain([a.mid() for a in y], t, f, 2*t)
    assert all(abs(q-a) < b for q, a, b in zip(y, center, rad))
    assert abs(expansion(Y, t, f)[1]) < bound
    if last is not None:
        assert ep >= Q(1, last)
        assert fj < asball(FG) < asball(F1) < fj + 3*asball(ep)
        # Verify opposite signs at consecutive integers by solving the
        # augmented equations again at each exact rational t.
        for K in (last, last + 1):
            tt = asball(Q(1, K))
            box, root = critical_point(j, tt, [a.mid() for a in y], fj.mid())
            assert all(abs(q-a) < b for q, a, b in zip(box, center, rad))
            assert abs(root-fj) < 3*asball(ep)
            gap = root-asball(F1) if K == last else asball(FG)-root
            assert gap > A("1e-39")
            if j == 30 and K == last:
                assert A("1.5521e-39") < gap < A("1.5522e-39")
            if j == 30 and K == last + 1:
                assert A("2.2032e-37") < gap < A("2.2033e-37")
            print("  K", K, "f margin over interval", gap.str(14), flush=True)


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    infinite()
    assert FG.denominator > MINN and FG < F0 < F1
    assert (1+FG).numerator == 5705549873136610749
    assert (F1-FG)*MINN*FG.denominator < 1
    assert Q(".01")/(4*MINN**2) < Q("1e-39")
    assert Q(".9")*Q(".64")**2/(2*Q("4.1")) > Q(".044")
    assert Q("1.1")*Q(".78")**2/(2*Q("3.3")) < Q(".102")
    for row in DATA:
        verify(*row)
    print("PASS: pure branch, finite shift, quadratic terms, last mixed integers")


if __name__ == "__main__":
    main()
