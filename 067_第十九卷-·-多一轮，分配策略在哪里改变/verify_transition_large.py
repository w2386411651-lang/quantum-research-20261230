"""Exact finite plateaus at 50 and 100 rounds, python-flint 0.9.0.
Run python -B verify_transition_large.py with assertions enabled.
The large integers are hypotheses. Each transition uses two rigorous
signs at exact consecutive integers, independent of how they were found.
"""
from decimal import Decimal, localcontext
from math import gcd

from verify_critical_infinite import proposal, critical
from verify_critical_shift import (A, Mat, Q, asball, ctx, sh, hull, deriv,
                                   midpoint_inverse, geometry, ratio)
import verify_critical_pure as cp


CASES = {
    50: dict(
        p=637118864052033888985549351591,
        d=583247187724442781963331651996,
        a=1566464309520196447019088248351,
        b=1434011696636482661451374454468,
        qlim=32251252228043522164242150127525,
        approx="0.0923650854413428788106790161850968289627817820642822411851217616121302118110339596884455471463592539612073050856526731472467009195026997143306189192",
        B=99758516240351032153041109566355276790096544515711202127958,
        last=2117700828315446561900804668,
        # (exponent of L, inclusive lower K, width)
        windows=[
            (6, 99758516240351030001239668011400353113210994626417728628222,
             4303598579510254344625578354705137049),
            (9, 99758516240351032153038957767063370939439679778987613163463,
             4303598579508102733145378240),
            (16, 99758516240351032153041109566355276768578551618170686321190,
             4303598),
        ],
    ),
    100: dict(
        p=26571308702581249778123022763439260506456398249551972216342467,
        d=24324567909313739143539760192011348314652776134228985773462159,
        a=43144419038312802263575211866002257826595186558123406453282495,
        b=39496336539245370876046673248275750934109811010862693264486691,
        qlim=41620606058114629445191069543533828057413505693701663937023768,
        approx="0.0923650854413428788106790161855916021139246345951823336089169226697679802596124923548828134935779096851248973526733926455960010811020921407697019449",
        B=114937213202339806841573110251606593407782838535550123119044284960737885799607639074121766922595202424062719380319393789776,
        last=75712452184930774019617507245191185510212057216035940263135,
        # (exponent of L, inclusive lower K, width)
        windows=[
            (6, 114937213202339803076136716997511690230806485248907240871580998908887144728311862403168877058810823836662738763906348655851,
             7530865255641051202271828690415162880840940903181761143124080066654020149549229299276319867913132531),
            (9, 114937213202339806841569344818975009332020656925505006291473440123712988026991176452717527884708514961905643062307536139429,
             7530865255637286266842970792469881376986755771676320418488758133589561557429000983724932880),
            (36, 114937213202339806841573110251606593407782838535550123119044284960737885799603873641493948279463663408263382279788088026535,
             7530865256),
        ],
    ),
}


def seed(j, f0):
    """A trial centre. Its accuracy will be certified by contraction."""
    with localcontext() as c:
        c.prec = ctx.dps
        f = Decimal(f0.numerator) / Decimal(f0.denominator)
        seq = cp.newton(j - 1, f)
        zs = [A(str(cp.proposed_step(v, u, f)[-1])).mid()
              for u, v in zip(seq, seq[1:])]
        vs = [A(str(v)).mid() for v in seq[1:]]
    assert len(vs) == j and all(x.is_exact() for x in zs + vs)
    return zs + vs


def norm(row):
    return max(abs(q).upper() for q in row)


def matnorm(mat):
    return max(sum(abs(q) for q in row).upper() for row in mat.tolist())


def full_box(j, f0, e, radius):
    """Enclose the full weighted chain, then eliminate the stationarity variables."""
    n = 2*j
    center = seed(j, f0)
    _, d = deriv(center, A(0), asball(f0), A(0))
    C = midpoint_inverse(Mat([q[:n] for q in d.tolist()[:n]]))
    w = hull(Q(0), e)
    f = asball(f0) + A(0, asball(e/10).upper())
    Y = sh.rect(center, [radius]*n)
    res, _ = deriv(center, w, f, w, w)
    corr = norm((C * sh.column(res.entries()[:n])).entries())
    _, d = deriv(Y, w, f, w, w)
    rows = d.tolist()
    H = Mat([q[:n] for q in rows[:n]])
    Z = (C*H).tolist()
    nr = max(sum(abs(q - int(i == k)) for k, q in enumerate(row)).upper()
             for i, row in enumerate(Z))
    assert nr < A(".01") and corr < radius/2
    print("J", j, "contraction", nr.str(6), "correction/r", (corr/radius).str(6))
    geometry(Y, w, f, w, w)
    assert all(1 < z < A("1.05") for z in Y[:j])
    assert A(".17") < Y[-2] < A(".26") and A(".509") < Y[-1] < A(".514")
    assert all(0 < u < A(".56")*v for u, v in zip(Y[j:-2], Y[j+1:-1]))
    assert 2*j < 2*(sum(Y[:j]) + Y[-1]) < A("2.2")*j
    P = Mat([q[n:] for q in rows[:n]])
    tang = -C*P
    row = rows[-1]
    grad = (Mat([row[n:]]) + Mat([row[:n]])*tang).entries()
    rem = nr*matnorm(tang)*sum(abs(g) for g in row[:n])/(1-nr)
    gt, gf, gw = [q + A(0, rem.upper()) for q in grad]
    assert A(".73") < gt < A(".75") and -A(".78") < gf < -A(".76")
    assert -A("3.40") < gw < -A("3.39")
    print("  Gt Gf Gtau", *(u.str(10) for u in (gt, gf, gw)), flush=True)
    return center, C


def verify(j, f0, finf, *, p, d, a, b, qlim, approx, B, last, windows):
    ctx.dps = 180 if j == 50 else 360
    e = Q("1e-28" if j == 50 else "1e-56")
    radius = A("1e-20" if j == 50 else "1e-45")
    center, C = full_box(j, f0, e, radius)

    def val(t, f, z):
        """Enclose G^0 with the residual bound of the uniform fixed point."""
        assert 0 <= t < asball(e) and 0 <= z < asball(e)
        assert abs(f-asball(f0)) < asball(e/10)
        ratio(f)
        y = center
        for _ in range(7):
            step = (C*sh.column(sh.system(y, t, None))).entries()
            y = [(q - dq).mid() for q, dq in zip(y, step)]
        assert norm([q-c for q, c in zip(y, center)]) < radius
        err = 2*norm((C*sh.column(sh.system(y, t, None))).entries())
        assert err < A("1e-160" if j == 50 else "1e-320")
        box = sh.rect(y, [err]*(2*j))
        Z, u, v, _, g, ge = sh.system(box, t, None, True)[0]
        return (sh.branch(Z, u, v, t, g, z)[0] - ge)/4

    # Certify the zero of G^0 at t=z=0 and all the construction inequalities.
    fleft = Q(approx)
    fright = fleft + Q("1e-148")
    assert val(A(0), asball(fleft), A(0)) > 0
    assert val(A(0), asball(fright), A(0)) < 0
    xi = 1 + hull(fleft, fright)
    x = (1-2*finf-finf*finf)/(1+finf*finf)
    lam = (x/(1+(1-x*x).sqrt()))**2
    T = lam**(-(j-1))
    assert qlim-1 < 100*T < qlim
    assert 1 <= d <= qlim and gcd(p, d) == 1 and abs(p-d*xi)*qlim < 1
    assert A(".14") < T*(1+finf-A(p)/d) < A(".18")
    assert d**3 > T and d <= b < 3*d and gcd(a, b) == 1 and a % 2
    assert p % 2 and a*d-b*p == 8
    gap = (A(a)/b-xi)*b*d
    assert A("7.98") < gap < A("8.01")
    assert Q(1, 4*b*b) < e and Q(a, b)-1 > fright
    print("  Q", qlim, "gap*bd", gap.str(12))
    print("  a", a, "b", b)
    f = asball(Q(a, b)-1)

    def boundary(q, r):
        """q=0 stands for the continuous and all even grids."""
        assert q == 0 or (q > 0 and q % 2)
        assert r-1 > 1/e
        z = asball(Q(1, 4*b*b*q*q)) if q else A(0)
        gl = val(A(1)/(r-1), f, z)
        gr = val(A(1)/r, f, z)
        assert gl > 0 > gr
        print("  q", q or "even", "G(left), G(right)", gl.str(10), gr.str(10))
        return gl, gr

    boundary(0, B)
    print("  B", B)
    for exponent, low, width in windows:
        L = 10**exponent
        assert width > 0 and low + width <= B and L < last
        boundary(2*L-1, low)
        boundary(2*L+1, low+width)
        print("  L", L, "first", low, "last", low+width-1, "count", width)
    _, gminus = boundary(2*last-1, B-1)
    gplus, _ = boundary(2*last+1, B)
    # Probability improvement at the first escaping odd multiplier.
    assert Q(".9")*4/(2*Q("3.40")) > Q(".5")
    assert Q("1.1")*Q("4.4")/(2*Q("3.39")) < Q(".75")
    unit = j*gplus*gplus/(B-1)
    lo, hi = unit/2, 3*unit/4
    if j == 50:
        assert A("2e-351") < lo and hi < A("4e-351")
    else:
        assert A("5e-728") < lo and hi < A("8e-728")
    print("  max L", last, "at K=B-1", "G", gminus.str(8), gplus.str(8))
    print("  probability bounds", lo.str(8), hi.str(8), flush=True)


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    xs, f = proposal(190, 32)
    p, d = critical(xs, f, 32, 190)
    f0 = Q(p-d, d)
    finf = hull(f0, f0 + Q(1, d))
    for j in (50, 100):
        verify(j, f0, finf, **CASES[j])
    print("PASS: six exact windows and two maximal initial plateaus")


if __name__ == "__main__":
    main()
