"""Necessary per-round widths for all distributions, certified with Arb.
Run with python-flint 0.9.0 and assertions enabled.
"""
from verify_spread_prefix import prefix
from verify_saving_example import B, CASES, Instance, branch


# (upper bound on average missing slots / q, q_max, errors for 1 and q_max)
BOUNDS = [
    (".099062", 10, "6.22e-11", "6.76e-17"),
    (".094816", 10, "6.05e-11", "1.98e-15"),
    (".00289734", 345, "4.12e-13", "6.16e-25"),
    (".012049", 82, "1.03e-14", "2.26e-22"),
    (".00786176", 127, "5.19e-15", "7.93e-25"),
]


def terminal(c, Y):
    Z, u, v, tau = Y[-4:]
    t, rho, g = c.t, c.rho, 1/v
    assert c.z.is_zero() and Z > u > 0 and v > u and 0 < tau < 1
    value = branch(Z, u, v, t, g, c.z)[0]
    a = Z+v-u
    A = 1+t*Z*g
    w = 4*u*v/(Z*a)
    assert 0 < w < B(".43") and (Z-u)*(1-t*v*g) > 2*t*rho*a
    assert w*Z/(v-u) < 2 and rho < B("1.1")
    P = 4*u*v
    G = 4*(u-v-t*g*v*(Z-u))-value*(4*t*u*(Z+v))
    D = g-value*A
    C2 = D*P**2-2*P*G-16*t*a*P
    assert C2 > 0 and value > 0
    beta = 4*t*u*rho/(Z-u)
    cmin = (1-2*t*rho-v/(Z+v)*beta)/(A+beta)
    assert v/a < cmin < 1
    slope = 4/Z*min((cmin-(v-u*cmin*cmin)/a).lower(),
                    (cmin*(1-w)+(v-u)/a).lower())
    end = (Z-u)*slope/value
    assert end > 0
    return end


def width(c, bounds):
    c.z = B(0)   # Continuous upper bound, even for odd m*q.
    Y, tr = c.matched(True)
    vj = Y[-2]
    coeffs = [terminal(c, Y)]
    ce = prefix(c, Y, tr, skip_first=True)
    ss = 1/(2*c.t.sqrt()*tr[0][0])
    for (cv, lam, _), row in zip(ce, tr):
        p, C, x, y, ell, L, H, mu, nu, R, T, det = row
        Z = ell*ss/L
        u = Z*nu/(c.d*y+c.k*(nu-c.lam*mu))
        pp = c.A*p+c.S*C*x
        sn = H*p*ss/(L*pp)
        coeffs.append((Z-u)*4*cv*(1-lam)/(Z*(c.K/sn)))
        ss = sn
    coeffs.append(4*c.t*ss*(c.A-B(".006")))
    p, C, x, y, ell, L, H, mu, nu, R, T, det = tr[-1]
    v1 = ss*ell*Y[0]/R
    gap = ss*(p*p-c.A*c.A)+v1*((C*R)**2-(c.S*c.d)**2)
    coeff = min(a.lower() for a in coeffs)
    assert len(coeffs) == c.j and coeff > 0 and gap > 0 and vj > 0
    assert L < 0 and 0 < v1/ss < B(".006")
    upper, qmax, error1, error_max = bounds
    assert gap*c.n/coeff < B(upper) and B(upper)*qmax < 1
    print(c.n, "gap", gap.str(16), "min", coeff.str(10),
          "max missing per q", (gap*c.n/coeff).str(10))
    for q, floor in ((1, error1), (qmax, error_max)):
        dif = (coeff/(q*c.n)-gap)/vj
        assert dif > 0
        error = ((1+dif).sqrt()-1)**2/c.K
        assert error > B(floor)
        print("  q", q, "error lower certificate", error.str(10))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    assert len(CASES) == len(BOUNDS) == 5
    for row, bounds in zip(CASES, BOUNDS):
        width(Instance(*row[:4]), bounds)
    print("PASS: five unrestricted width bounds, including every prefix and terminal slot.")
