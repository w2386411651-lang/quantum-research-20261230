"""Rational checks for capacity-terminal-shape.md, rho=13/12.

Run python -B verify_terminal_shape.py with assertions enabled.
All decimals in inequalities are exact. No sampling or floating point.
"""
from fractions import Fraction as R


def verify():
    C = R(13, 12)
    H, t = C / 2, C - 1
    dmax, wmax, kmax = R(".28"), R(".36"), R("1.30")
    wa, ka = R(".12"), R("1.06")
    Dmin = 1 - wmax / 4

    # A. Maximum of w and k occurs at largest r=u/v, v and smallest Z.
    Z, r, v = R("1.02"), R(".56"), R(".232")
    a = Z + (1 - r) * v
    assert v / Z < dmax
    assert 4*r*v*v / (Z*a) < wa < wmax
    assert 4*r*v / ((1-r)*a) < ka < kmax

    # B. Independent enclosures of a, d and w.
    zl, zh = R("1.02900"), R("1.02916")
    ul, uh = R(".22918"), R(".22935")
    vl, vh = R(".51123"), R(".51140")
    al, ah = zl + vl - uh, zh + vh - ul
    dl, dh = (vl-uh) / zh, (vh-ul) / zl
    wl, wh = 4*ul*vl / (zh*ah), 4*uh*vh / (zl*al)
    assert 0 < al <= ah and 0 < dl <= dh < dmax
    assert 0 < wl <= wh < wmax and wh/dl < kmax

    # Monotonicity, pair comparison, merging two small parts, strict E in A.
    assert Dmin == R(".91") and 1 - wmax*(1+dmax) > 0
    assert kmax*C*(1+dmax)/Dmin < 2
    assert 1 - kmax*t - wmax*(2*C/3)**2/2 > 0
    assert 1 - (ka+wa)*H - t*(1+ka)/Dmin > 0

    # B. Psi'(z) = (A + 2p B + p^2 J) / (a D_pair^2).
    pl, ph = H*H - R(1, 576), H*H
    assert pl == R(7, 24)
    assert H - R(1, 24) == R(1, 2) and H + R(1, 24) == R(7, 12)
    m = R(7, 12) * R(5, 12)
    a0 = 2*dl - (3*C-2+dh*C)*wh - C*(C-1)**2*wh**2
    a1 = 2*dh - (3*C-2+dl*C)*wl - C*(C-1)**2*wl**2
    b0 = wh*((1+(2-C)*dl)*C*wl - 2*dh)
    b1 = wl*((1+(2-C)*dh)*C*wh - 2*dl)
    j0 = wl**2*(2*dl - (1+dh)*(2-C)*wh)
    j1 = wh**2*(2*dh - (1+dl)*(2-C)*wl)
    assert b0 <= b1 < 0 < j0 <= j1
    g0 = a0 + 2*ph*b0 + pl**2*j0
    g1 = a1 + 2*pl*b1 + ph**2*j1
    den0 = al*(1-wh/4)**4
    den1 = ah*(1-m*wl)**4
    assert R("-.00568") < g0 <= g1 < R("-.00342")
    assert R(".911") < den0 <= den1 < R(".922")
    assert R("-.00625") < R("-.00568") / R(".911")
    assert R("-.00342") / R(".922") < R("-.0037")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    verify()
    print("rho=13/12, A and B verified, -0.00625 < Psi'(z) < -0.0037")
