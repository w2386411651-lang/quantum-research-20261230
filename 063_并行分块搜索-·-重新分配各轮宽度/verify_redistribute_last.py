"""Exact terminal-slot thresholds for the five original problem families.

Run Python 3.11+ with python-flint 0.9.0, -B, and assertions enabled.
One interval per family covers all rounding offsets and all query scales.
"""
import argparse
from verify_spread_prefix import prefix
from verify_saving_example import B, CASES, Jet, Mat, Instance, branch, ctx, sqrt
import verify_analytic_short as sh


DEN = 10**39
LIMIT = 10**18
# (first scale allowing one deleted terminal query, floor(n*alpha(0)*DEN))
TABLE = (
    (28,   36174167454048998309313809354814586819),
    (29,   34623852509291910362582050772083040681),
    (2326,   429943986698494549446648370544304698),
    (676,   1480428837903326290446415911637172029),
    (1036,   965953307387166281720765211655769166),
)


class Last(Instance):
    """Prefix parameters are unchanged. Only the terminal ratio decreases."""

    def residual(self, Y, z, info=False):
        rho = self.rho-Y[-1]
        # Existing branch() reads the two terminal shape constants from sh.
        # The prefix reads only the original self.A, self.S, self.d, etc.
        old = sh.f, sh.H, self.z
        sh.f, sh.H, self.z = rho-1, rho/2, z
        try:
            trace = super().system(Y[:-1], True, True)
            if not info:
                eq = super().system(Y[:-1], True)
                return eq+[trace[-1][5]]  # L_1 = 0
            Z, u, v, tau, alpha = Y[-5:]
            E = branch(Z, u, v, self.t, 1/v)
            F = branch(Z, u, v, self.t, 1/v, z)
            return trace, E, F
        finally:
            sh.f, sh.H, self.z = old

    def system(self, U, mix):
        assert mix
        return self.residual(U, B(0))

    def center(self, mix):
        assert mix
        c = Instance(self.j, int(self.K.unique_fmpz()), self.n, self.m)
        c.z = B(0)
        a = c.center(True)+[B(0)]
        for _ in range(20):
            f, g = self.derive(a, True)
            step = g.solve(f).entries()
            a = [(x-q).mid() for x, q in zip(a, step)]
            if all(abs(q) < B("1e-60") for q in step):
                return a
        raise ArithmeticError("Newton proposal failed")

    def dz(self, y, z):
        vals = self.residual([Jet(x, [B(0)]) for x in y], Jet(z, [B(1)]))
        return Mat([[x.d[0]] for x in vals])

    def jacobian(self, y, z):
        jets = [Jet(x, [B(int(j == i)) for j in range(len(y))])
                for i, x in enumerate(y)]
        return Mat([x.d for x in self.residual(jets, z)])


def continuation(c):
    """A single contraction contains the root and its derivative for every z."""
    root0 = c.enclose(True)
    a = [x.mid() for x in root0]
    E, H = c.derive(a, True)
    C = Mat([[x.mid() for x in row] for row in H.inv().tolist()])
    assert not C.det().contains(0)
    zmax = B(1)/(4*c.n*c.n)
    z = B(0).union(zmax)
    initial = (C*c.dz(a, z)).entries()
    r = [((abs(d)+B("1e-12"))*zmax*2).upper() for d in initial]
    box = [x+B(0, w) for x, w in zip(a, r)]
    assert all(abs(q-x) < w for q, x, w in zip(root0, a, r))
    R = (C*c.jacobian(box, z)).tolist()
    err = [sum(abs(w-int(i == j))*radius for j, (w, radius) in
               enumerate(zip(row, r))) for i, row in enumerate(R)]
    dz = (C*c.dz(box, z)).entries()
    lhs = [abs(e)+abs(d)*zmax+t for e, d, t in zip((C*E).entries(), dz, err)]
    assert all(w < B(".51")*radius for w, radius in zip(lhs, r))
    # -alpha' = (C H_z)_last - [(I - C H_y)y']_last, |y'_i| <= r_i/zmax.
    slope = dz[-1]+B(0, (err[-1]/zmax).upper())
    assert B("9e-7") < slope < B("6e-6")
    return root0, box, z, slope


def strict_dual(c, Y, z):
    """Global bounds at the critical ratio and the retained pair offset."""
    trace, E, F = c.residual(Y, z, True)
    assert all(a > 0 for a in Y[:c.j-1])
    prefix(c, Y, trace, skip_first=True)
    Z, u, v, tau, alpha = Y[-5:]
    rho, t = c.rho-alpha, c.t
    assert 0 < tau < B(".01") and E[2] < 1 < F[2]
    assert E[0] > 2 and F[0] > 2 and E[1] > 0 and F[1] > 0
    assert 0 < alpha < B(".000011") and 1 < rho < c.rho < B("1.1")
    assert rho-1 < rho/2-1/(2*B(c.n))
    assert Z > u > 0 and v > u and c.A > B(".006")
    a = Z+v-u
    P = 4*u*v
    w = P/(Z*a)
    assert w < B(".43") and w*Z/(v-u) < 2
    assert (Z-u)*(1-t) > 2*t*rho*a
    g = 1/v
    D = g-E[0]*(1+t*Z*g)
    G = 4*(u-v-t*g*v*(Z-u))-E[0]*4*t*u*(Z+v)
    C2 = D*P*P-2*P*G-16*t*a*P
    assert C2 > B(".05")
    return E, F, C2


def frozen_derivative(c, Y, sector, old, new, velocity):
    """Keep the critical pre-query input coordinates while varying the query."""
    Z, u, v = Y[-5:-2]
    cm = sqrt(sector[1])
    d = (1-cm)/2
    p = (c.K-2)*d/Z
    dp = qq = B(0)
    for x, y, vel in zip(old, new, velocity, strict=True):
        chi = x*(1-x)
        det = Z*(Z+v-u)-4*u*v*chi
        assert det > 0
        r = -sqrt(chi)*(cm*Z+v*(2*x+cm-1))/det
        b = (d*(Z-u+v*(2*x-1)**2)+cm*x*(Z-u+v*(2*x-1)))/det
        t = sqrt(y*(1-y))
        p += (1-2*y)*b+2*t*r
        if vel:
            assert t > 0
            q = 2*t*b+(2*y-1)*r
            dp += vel*(-2*b+(1-2*y)*r/t)
            qq += vel*q*((1-2*y)*b/t+2*r)
    return 2*(p*dp+qq)


def feasible(c, Y, E, F):
    rho = c.rho-Y[-1]
    old = [B(1), rho-1]
    new = [B(1), (rho-1).union(c.f)]
    de = frozen_derivative(c, Y, E, old, new, [0, 1])
    offset = B(0, (1/(2*B(c.n))).upper())
    xf = rho/2+offset
    yf = xf.union(c.rho/2+offset)
    df = frozen_derivative(c, Y, F, [xf]*2, [yf]*2, [B(".5")]*2)
    assert de < B("-1.6") and df < -2
    return de, df


def bracket(p):
    """For every q<=LIMIT, prove q^2*(p/DEN - floor(q beta)/q) > .0004."""
    l, d, r, e = 0, 1, 1, 1
    count = 0
    assert 0 < p < p+1 < DEN and p*2500 > DEN
    while d+e <= LIMIT:
        a, b = l+r, d+e
        assert r*d-l*e == 1
        if b*p > DEN*a:
            l, d = a, b
            assert d*(d*p-DEN*l)*2500 > DEN
        else:
            assert b*(p+1) < DEN*a
            r, e = a, b
        count += 1
    assert r*d-l*e == 1 and d+e > LIMIT
    return count


def whole(i, q):
    c = Last(*CASES[i][:4])
    root0, box, z, slope = continuation(c)
    E, F, C2 = strict_dual(c, box, z)
    de, df = feasible(c, box, E, F)
    first, p = TABLE[i]
    beta = c.n*root0[-1]
    assert p < beta*DEN < p+1
    assert (first-1)*(p+1) < DEN < first*p and first <= LIMIT
    count = bracket(p)
    assert 3*2500 < 2*10**6*c.n
    print("J,K,n,m", *CASES[i][:4], "first q", first,
          "continuous", (1/beta).str(20))
    print("  -alpha'", slope.str(6), "C2", C2.str(7),
          "derivatives", de.str(6), df.str(6), "mediants", count)
    lo, hi = q*p//DEN, (q*(p+1)-1)//DEN
    if q <= LIMIT:
        assert lo == hi
    elif (c.m*q-lo) % 2 and 2*10**6*c.n*q*(q*p-lo*DEN) < 3*DEN:
        # Finite decimal data might not settle the odd terminal case.
        lo = max(0, lo-1)
    print("  q", q, "removable", lo if lo == hi else (lo, hi), flush=True)
    return first


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--scale", type=int, default=10**6)
    args = parser.parse_args()
    if args.scale < 1:
        parser.error("Require a positive scale.")
    assert ctx.prec >= 320 and len(CASES) == len(TABLE) == 5
    firsts = [whole(i, args.scale) for i in range(5)]
    print("PASS: exact one-slot thresholds", firsts,
          "and floor formula through", LIMIT)
