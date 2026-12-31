"""Verify the finite single-step criteria for capacity-band-step.md.

Standard-library rational numbers plus the outward-rounded integer intervals
and automatic differentiation in the accompanying verify_wide.py.
Run python -B -X utf8 verify_band_step.py with assertions enabled.
"""
from fractions import Fraction as Q
from verify_wide import I, U, box, AD

FL, FH = Q(1, 12)-Q(".0001"), Q(1, 12)+Q(".0001")
ZL, ZH = Q("1.02900"), Q("1.02916")
UL, UH = Q(".22918"), Q(".22935")
VL, VH = Q(".51123"), Q(".51140")


def margins():
    t, u, w = Q(".01"), Q(".28"), Q(".33")
    assert 4*u*Q(".27")/(1+Q(".27")-u) < w
    for W, D, f in [(Q(".27"), Q("1.44"), Q(1, 8)),
                    (Q(".23"), Q("1.22"), Q(1, 5))]:
        assert 4*W*Q(".57") < D*(1-Q(".57"))
        assert D*(1+3*f) < 2
    assert 4*Q(".05")**2 < w
    assert 4*Q(".05") <= 1-Q(".75")-Q(".05")
    assert Q(".232")/Q("1.02") < Q(".23")
    f, rho, D = Q(1, 4), Q(5, 4), Q("1.45")
    H, M, b = 1-w/4, Q(".8"), Q("1.8")
    assert H == Q(".9175")
    assert max(w/2, 2*u/(1-u)) < M
    assert w+4*t*u/(1-u) < Q(".35")
    assert 2*b/((1-2*t)*H) < Q("4.1")
    assert Q("4.1")*t*(1+M) < 1
    assert 2+Q("4.1")*f < 4
    assert t/(1-2*t)*((b*b+2*f*b*M)/H+f*b*b*Q(".35")/(H*H)) < Q(".05")
    assert 1-D*f-w*rho*rho/4 > 0
    assert D*rho/H < 2
    assert (1-w)**2-w > 0
    assert (1+3*f)/2 > 1/2 > w*rho*f/2
    assert 1-Q(".43")/4-Q(".43")**2/16 > 0
    a = ZH+VH-UL
    assert 0 < UH < VL and 4*UH*VH/(ZL*(ZL+VL-UH)) < Q(".36")
    assert (ZL-UH)*(1-t) > 2*t*(1+FH)*a
    assert Q(".36")*ZH/(VL-UH) < Q("1.32")
    assert 1-Q(".36")*(1+FH)**2/4-Q("1.32")*FH > 0
    assert (1+FH/(1-Q(".36")*FH*(1-FH)))/ZL < Q("1.056")
    assert VL-UH-2*t*a-2*UH*VH*Q("1.056") > Q(".007")
    print("PASS: prefix regions, reduction and strict curvature at a tie")


def polynomial():
    # Identity after the two denominators are cleared.
    # Degrees in (f,lambda,w) are bounded by (5,1,2).
    count = 0
    for i in range(6):
        f = Q(i, 20)
        h = (1+f)/2
        for j in range(2):
            lam = Q(j)
            for k in range(3):
                w = Q(k, 4)
                def N(x):
                    return x-lam*x*(1-x)
                def D(x):
                    return 1-w*x*(1-x)
                lhs = D(f)*D(h)+N(f)*D(h)-2*N(h)*D(f)
                rhs = (1-f)**2/2*(lam-w*(1+3*f)/2+w*h*f*(w-lam))
                assert lhs == rhs
                count += 1
    # N D' - N' D. Degrees in (rho,d,w,p) <= (3,1,3,3).
    hits = 0
    for i in range(4):
        rho = 1+Q(i, 12)
        for j in range(2):
            d = Q(j, 3)
            for k in range(4):
                w = Q(k, 9)
                for l in range(4):
                    p = Q(l, 10)
                    f = rho-1
                    N = rho+d*rho*rho-(2*d+w*(2-rho+d*rho))*p+2*w*d*p*p
                    Np = -(2*d+w*(2-rho+d*rho))+4*w*d*p
                    D = 1+w*rho*f-(2*w+w*w*f)*p+w*w*p*p
                    Dp = -(2*w+w*w*f)+2*w*w*p
                    assert N*Dp-Np*D == numerator(rho,d,w,p)
                    hits += 1
    print("PASS: two polynomial identities by interpolation,",count,"and",hits,"nodes")


def numerator(rho, d, w, p):
    f = rho-1
    A = 2*d-(3*rho-2+d*rho)*w-rho*f*f*w*w
    B = w*((1+(2-rho)*d)*rho*w-2*d)
    J = w*w*(2*d-(1+d)*(2-rho)*w)
    return A+2*p*B+p*p*J


def slope(Z, u, v, f, t, z):
    """V_z/4, at fixed single-step parameters and g=1/v."""
    rho = 1+f
    p = rho*rho/4-z
    a = Z+v-u
    w = 4*u*v/(Z*a)
    D = 1+w*rho*f-(2*w+w*w*f)*p+w*w*p*p
    L = (-rho*f+2*p-2*w*p*(p-f))/(Z*a*D)
    R = (rho-w*p*(2-rho))/(Z*a*D)
    c = (1-2*t*(Z*a*R-2*u*v*L))/(1+t*(Z/v+4*u*(Z+v)*L))
    r = v-u*c*c-u*v/Z*(1-c)*(1-c)
    d = r/(a*c-r)
    return c*numerator(rho,d,w,p)/(Z*(1+d)*D*D)


def derivative_box():
    bounds = ((ZL, ZH), (UL, UH), (VL, VH), (FL, FH),
              (Q(0), Q(1, 1000)), (Q(0), Q(1, 576)))
    def vec(i, x):
        return AD(I(box(x[0]).lo, box(x[1]).hi), [box(int(i==j)) for j in range(6)])
    S = slope(*(vec(i, x) for i, x in enumerate(bounds)))
    intervals = [(".45", ".54"), ("-4.07", "-3.84"), (".74", ".83"),
                 ("-1.23", "-1.19"), ("5.88", "6.59"), (".028", ".074")]
    assert len(S.d) == len(intervals)
    for b, (l, r) in zip(S.d, intervals):
        assert Q(l)*U < b.lo <= b.hi < Q(r)*U
    assert slope(ZL, UH, VL, FH, Q(0), Q(0)) > Q("-.00559")
    print("PASS: six signed derivatives over the full closed box")


def thresholds():
    def peak(K, f, z):
        return slope(ZH, UL, VH, f, Q(1, K), z)
    assert FL == Q(2497, 30000) and (1+FL).numerator == 32497
    assert (1+FL).denominator == 30000
    assert Q("1.19")*4*834 > Q(".074")*30000
    for K, target in [(1429, 0), (9471, Q("-.0037"))]:
        assert peak(K, FL, Q(1, 576)) < target < peak(K-1, FL, Q(1, 576))
    for K, target in [(1402, 0), (8301, Q("-.0037"))]:
        z = Q(1, 4*30000**2)
        assert peak(K, FL, z) < target < peak(K-1, FL, z)
        assert peak(K, Q(1, 12), Q(1, 576)) < target
    print("PASS: rectangular thresholds 1429, 9471 and grid thresholds 1402, 8301")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    margins()
    polynomial()
    derivative_box()
    thresholds()
