"""Offline Arb check of capacity-arbitrary-refine.md, Section 7.

Run with Python 3.11+ and python-flint 0.9.0. No external input.
"""
from functools import reduce
from pathlib import Path
import sys

try:
    from flint import arb as R, ctx
except ImportError:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / ".research-deps"))
    from flint import arb as R, ctx


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    ctx.prec = 192
    S, A, T, r = 98_301_600, 147_452_400, 7787, 1239
    na, nb, m, n = 13_653, 27_306, 2400, 2400
    assert 0 < na < nb and na*m + nb*n == S < A
    assert 7200*na == 3600*nb == S and 1 <= r and 2*r < T
    a, b = R(na)/S, R(nb)/S

    # Equation (2).
    h, p = 1/R(S).sqrt(), R.pi()/2
    beta = 2*h.asin()
    L = T*beta
    delta = L-p
    lam = (1/R(A).sqrt()).asin()/h.asin()
    E = (R.pi()*(1-lam**2)+(1+lam**2)*(R.pi()*lam).sin()/lam)/8
    assert 0 < delta < beta/2 and 0 < lam < 1 and E > 0
    bs, hs = (delta/E).sqrt(), (beta-delta)/2
    eb = E*h/hs
    ee = (delta+E*delta*(2*bs+delta))/(h*hs)
    X = (bs+delta)*(((lam*p).sin()/lam-2*E)*bs+(2*p*delta).sqrt()+lam*delta)
    gam = (X+delta.sin())/delta.cos()

    # Equations (7) and (10). Index zero is a dummy except in alpha.
    g = (1-h*h).sqrt()
    ell, Db = h/g, beta+2*(1/g-1)
    t = [L-(R(i)-R(1)/2)*beta for i in range(2*r+1)]
    s = [x.sin() for x in t]
    zet = [ell*x.cos()/x.sin() for x in t]
    Bs = [R(1).min(bs+p-x)/g for x in t]
    assert beta/2 < t[-1] < t[1] < p
    assert all(0 < z < 1 for z in zet[1:])
    wj = [R((r-j)*(r-j+1))/(r*(r+1)) for j in range(r)]
    v = [R(0)] + [w for w in wj for _ in range(2)]
    al = [(v[i]*(1+zet[i])+(v[i+1]*(1-zet[i+1]) if i < 2*r else 0))/2
          for i in range(2*r+1)]
    assert all(x > 0 for x in al)
    om = [-v[i]*(1-zet[i]**2) for i in range(2*r+1)]
    for i in range(3, 2*r, 2):
        om[i] += 4*al[i-1]*al[i]/(al[i-1]+al[i])
    Om = sum(om[i]*s[i]**2 for i in range(1, 2*r+1))
    # Use Arb min/max on intervals, including overlapping balls.
    d = reduce(R.max,
               [abs(om[1])*Bs[1], abs(om[-1])*Bs[-1]] +
               [abs(om[i]+om[i+1])*Bs[i]+abs(om[i+1])*Db for i in range(1, 2*r)])
    peak = reduce(R.max, map(abs, om[1:]))
    pos = reduce(R.max, om[1:], R(0))

    def y(e):
        return h.min(2*e)

    def G(e):
        q = al[0] + e/y(e)
        return y(e)*(4*q*al[1]/(q+al[1])+Om)

    def rhs(cp, cs, Z):
        H = ell*(2*cp*gam/(beta*s[-1]**2)).sqrt()
        C1 = 4*cp*(h*ee+Bs[1]**2).min(1-s[1]**2+(X+delta.sin())/h)
        C2 = cs*(peak*(2*r*h*h/g**2+h*ee) +
                 d*((2*r+1)*h*(1+1/g)+((2*r+1)*2*h*ee).sqrt()))
        C3 = Z*pos*(X+delta.sin())/h
        return (ee.sqrt()+H)**2+C1+C2+C3, (H, C1, C2, C3)

    # Two distinct block lengths. The one remaining spectral direction
    # has reciprocal eigenvalue rc between a and b.
    rc = a*b/(n*b*b+m*a*a)
    assert a < rc < b
    ca = ((1-R(1)/m)*y(eb*a)+n*b/m*y(eb*rc))/a
    cb = ((1-R(1)/n)*y(eb*b)+m*a/n*y(eb*rc))/b
    Z = (m-1)*y(eb*a)+(n-1)*y(eb*b)+y(eb*rc)
    assert (m*a*ca+n*b*cb-Z).contains(0)
    cp, cs = ca.max(cb), abs(ca-Z).max(abs(cb-Z))
    lhs13 = (m-1)*G(eb*a)+(n-1)*G(eb*b)+G(eb*rc)
    rhs13, _ = rhs(cp, cs, Z)
    assert G(h/2) > 0
    lhs14 = m*G(eb*a)+(n-1)*G(eb*b)
    rhs14, terms14 = rhs(2*eb, 2*eb, 2*eb)
    caps = ("0.00000113", "0.00005723", "0.00030830", "0.00009649")
    for term, cap in zip(terms14, caps, strict=True):
        assert 0 < term < R(cap), (term, cap)

    rows = (
        ("S*delta", S*delta, "0.26226685", "0.26226686"),
        ("Ebar", eb, "0.26998506", "0.26998507"),
        ("energy", ee, "0.26228439", "0.26228440"),
        ("Omega", Om, "-1.50038863", "-1.50038862"),
        ("d_prime", d, "0.00060226", "0.00060227"),
        ("G(h/2)", G(h/2), "0.00005039", "0.00005040"),
        ("lhs14", lhs14, "0.26334824", "0.26334825"),
        ("rhs14", rhs14, "0.26274756", "0.26274757"),
        ("lhs13", lhs13, "0.26335573", "0.26335574"),
        ("rhs13", rhs13, "0.26248552", "0.26248553"),
    )
    for name, value, lower, upper in rows:
        assert R(lower) < value < R(upper), (name, value)
        print(name, value.str(14))
    gap13, gap14 = lhs13-rhs13, lhs14-rhs14
    assert gap13 > gap14 > R("0.00060068")
    print("gap13", gap13.str(14), "gap14", gap14.str(14))
    print("PASS: both necessary inequalities fail at T =", T)


if __name__ == "__main__":
    main()
