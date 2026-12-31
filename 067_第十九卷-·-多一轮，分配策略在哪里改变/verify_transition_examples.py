"""Certified simultaneous critical transitions at ten finite horizons.

Python 3.11+, python-flint 0.9.0.  Run without -O.  The optional --short
omits the two largest Jacobians. Proposals never enter the proof unchecked.
"""
from decimal import Decimal, localcontext
from math import gcd
import sys
from verify_critical_shift import (A, Mat, Q, asball, ctx, sh, hull, deriv,
                                   midpoint_inverse, domain)
from verify_critical_infinite import proposal, critical
import verify_critical_pure as cp

NUM = 3589766646170079529119444261618377201263423931702185758404625447738845124877
DEN = 3286233415927719634951581197206826836349048649374368127840025007048736960628
# J -> (last mixed integer K, left endpoint of fractional part, scaled K).
TABLE = {
    16: (6461457825, "0.50908737", "5.985521133285699367269"),
    17: (25855072275, "0.87704379", "5.985521213369940580452"),
    25: (1699290577042735, "0.70898343", "5.985521242618488162769"),
    26: (6799592489459740, "0.03209978", "5.985521242618983167006"),
    33: (111683634855211750126, "0.29257427", "5.985521242619156611649"),
    34: (446894259884959642884, "0.41407084", "5.985521242619156621710"),
    50: (1930405553120229065027805237938, "0.61383259", "5.985521242619156625206"),
    51: (7724382914810041748536769756561, "0.82710708", "5.985521242619156625206"),
    100: (2491210216915286750011571323376976149482578868301911069377520, "0.39945894", "5.985521242619156625206"),
    101: (9968403585265778187702078712743328940620953227554305612675134, "0.86146807", "5.985521242619156625206"),
}
RATIO_GAPS = {
    16: ("5.3537e-8", "5.3538e-8"),
    25: ("3.3091e-13", "3.3092e-13"),
    33: ("6.7258e-18", "6.7259e-18"),
    50: ("5.9971e-28", "5.9972e-28"),
    100: ("9.4325e-58", "9.4326e-58"),
}


def propose(j, f0):
    """Find a joint root of mass and tie, varying t, at fixed f."""
    with localcontext() as c:
        c.prec = 200
        p = Decimal(f0.numerator) / Decimal(f0.denominator)
        seq = cp.newton(j-1, p)
        Z = [A(str(cp.proposed_step(v, u, p)[-1])).mid()
             for u, v in zip(seq, seq[1:])]
        V = [A(str(v)).mid() for v in seq[1:]]
    y = Z + V
    f, t = asball(f0).mid(), A(0)
    for _ in range(8):
        res, d = deriv(y, t, f, A(0))
        D = Mat([row[:2*j+1] for row in d.tolist()])
        step = D.solve(res).entries()
        y = [(q-a).mid() for q, a in zip(y, step[:-1])]
        t = (t-step[-1]).mid()
        if all(abs(x) < A("1e-125") for x in step):
            break
    assert all(q.is_exact() for q in y + [t])
    return y, t


def verify(j, f0, fg, lam):
    y, t = propose(j, f0)
    f = hull(f0, fg)
    n = len(y)
    assert n == 2*j
    res, d = deriv(y, t, f, A(0))
    H = Mat([row[:n+1] for row in d.tolist()])
    C = midpoint_inverse(H)
    rad = A("1e-140")
    box = sh.rect(y+[t], [rad]*(n+1))
    Y, T = box[:-1], box[-1]
    _, d = deriv(Y, T, f, A(0))
    D = Mat([row[:n+1] for row in d.tolist()])
    for i, (q, row) in enumerate(zip((C*res).entries(), (C*D).tolist())):
        assert abs(q) + sum(abs(a-int(i == k)) for k, a in enumerate(row))*rad < rad

    K, fraction, scaled = TABLE[j]
    assert K > 100 and A(fraction) < 1/T - K < A(fraction) + A("1e-8")
    assert A(scaled) < K*lam**(j-1) < A(scaled) + A("1e-21")
    zmax = Q(1, 4*DEN**2)
    assert zmax < Q(1, K)
    assert asball(Q(1, K+1)) < T < asball(Q(1, K))-asball(zmax)
    # Cover t, tau and z independently on [0,2/K]. This also checks
    # signs of the reduced derivatives and global shape inequalities.
    tbox = hull(Q(0), Q(2, K))
    center, radii, Yfull = domain(y, tbox, f, tbox)
    assert all(abs(a-b) < c for a, b, c in zip(Y, center, radii))
    assert 2*j < 2*(sum(Yfull[:j])+Yfull[-1]) < A("2.2")*j
    print("PASS J", j, "K", K, "fraction", (1/T-K).str(12),
          "scaled", (K*lam**(j-1)).str(36), flush=True)


def main(short):
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    xs, f = proposal(190, 32)
    p, d = critical(xs, f, 32, 190)
    ctx.dps = 205
    f0, fu = Q(p-d, d), Q(p+1-d, d)
    fg = Q(NUM, DEN)-1
    assert NUM % 2 == 1 and gcd(NUM, DEN) == 1
    assert f0 < fu < fg and Q("5.32e-152") < fg-fu < fg-f0 < Q("5.33e-152")
    assert (fg-f0)*DEN**2 < 1
    # Integer fractions throughout [1+f0, NUM/DEN] have denominator >= DEN.
    f = hull(f0, fu)
    x = (1-2*f-f*f)/(1+f*f)
    lam = (x/(1+(1-x*x).sqrt()))**2
    assert A("4.001430115202820050638256581365") < 1/lam
    assert 1/lam < A("4.001430115202820050638256581366")
    assert Q(".344")**2 * Q(".9") * 4 * Q(".99")**2 / Q("8.2") > Q(".05")
    assert Q("1.13")**2 * Q("1.1") * Q("4.4") / Q("6.6") < Q(".94")
    for j, (lo, hi) in RATIO_GAPS.items():
        if short and j >= 100:
            continue
        for h in (j, j+1):
            verify(h, f0, fg, lam)
        diff = A(TABLE[j+1][0]) / TABLE[j][0] - 1/lam
        assert A(lo) < diff < A(hi)
        print("PASS ratio gap", j, diff.str(12), flush=True)
    if not short:
        for j in (100, 101):
            c = TABLE[j][0]*lam**(j-1)
            assert A("5.98552124261915662520688076943770878807268211151579707020") < c
            assert c < A("5.98552124261915662520688076943770878807268211151579707021")
    print("PASS: adjacent integer transitions", "(short)" if short else "(full)")


if __name__ == "__main__":
    main("--short" in sys.argv)
