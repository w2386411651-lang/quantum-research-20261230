"""Uniform negative first correction at f = 6/65 and z = 0.
Python 3.10+, standard library. All constants and bounds are rational.
The proof of the underlying stationary branch is in the cited local notes.
"""
from fractions import Fraction as Q


def prefix():
    # True at every zero-end concentration step of the prefix.
    v, e, f = Q(".232"), Q(".56"), Q(".1")
    u = e*v
    assert e*((1+2*v*f)/(1-2*u*f))**2 < 1
    assert 4*u*f < Q(".052")
    assert 1-e-4*u*f > 0
    assert f*(1+4*u*v*f*f) < Q(".101")
    assert 1-e-Q(".052")-Q(".101") > 0


def terminal():
    f = Q(6, 65)
    rho, c = 1+f, f*(1-f)
    tau = Q(".00003")
    zl, ul, vl = (Q("1.03206"), Q(".22686"), Q(".511893"))
    zh, uh, vh = Q("1.03270"), Q(".22750"), Q(".512533")
    for low, high, mid in zip((zl, ul, vl), (zh, uh, vh), ("1.03238", ".22718", ".512213")):
        assert low == Q(mid)-Q(".00032") and high == Q(mid)+Q(".00032")
    al, ah = zl+vl-uh, zh+vh-ul
    dl, dh = zl*al-4*uh*vh*c, zh*ah-4*ul*vl*c
    df = zl*al-uh*vh
    assert 0 < df <= dl < dh and vl > uh
    phi_hi = 1/zl + f*(zh+(vh-ul)*f)/dl
    psi_lo = 1/zh + f*(al+2*ul*(1-f))/dh
    re_hi = c*((zh+2*f*vh)/dl)**2
    rf_hi = Q(1, 2)*((zh+rho*vh)/df)**2
    W = Q("3.064")
    assert W > 1/(2*vl)+2*phi_hi
    assert 1/(2*vh) > 0 and 3*(1/(2*vh))**2 > rho
    assert 1/(2*vh)+psi_lo > Q("2.064")
    assert re_hi+tau*rf_hi < Q(".062")
    assert zl > Q("1.032") and uh < Q(".228")
    bound = ((W**3-rho*W)/6 - Q("1.032")*(1-tau)*Q("2.064")**2
             + Q(".228")*Q(".062")*W**2)
    assert bound < -Q(".027")
    print("Exact upper bound:", bound)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    prefix()
    terminal()
    print("PASS: negative correction on the entire terminal box.")
