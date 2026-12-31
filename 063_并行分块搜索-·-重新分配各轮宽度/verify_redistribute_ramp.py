"""Exact outward-rounded verification of the 6-address and adjacent cases."""
from flint import arb as R, ctx
ctx.prec=256


def six():
    J,K,n=10000,178339783,6
    t=R(1)/K
    h=t.sqrt()
    beta=2*h.asin()
    other=2*(7*t/6).sqrt().asin()
    start=h.asin()
    assert start+3910*beta+6090*other < R.pi()/2
    assert 66091 < K*n//2
    assert start+3909*beta+6091*other > R.pi()/2
    p=h
    r=R(0)
    A=1-2*t
    S=2*(t*(1-t)).sqrt()
    d=(1/(2*(1-t))).sqrt()
    z=(1-d*d).sqrt()
    delta=R(7)/320
    for i in range(16):
        C=(1-p*p).sqrt()
        U=r/C
        x=z*U/d+delta
        mu=U*U+x*x
        assert 0<mu<1
        ps=A*p*mu.sqrt()+S*C*(d*U+z*x)
        pf=(A*p+S*C)
        r=d*(A*C*x/z-S*p*mu.sqrt())
        p=((1-mu)*pf*pf+ps*ps).sqrt()
        assert 0<p<1 and r>0
    U=r/(1-p*p).sqrt()
    target=(R(5)/42/(1-7*t/6)).sqrt()
    assert target < R(".34504") < R(".35") < U < R(".35001") < d
    assert U**2<1-(R(7)/6*t+R(1)/6)
    excess=(p.asin()+(3909-16)*beta+6091*other-R.pi()/2)/h
    assert R(".03029")<excess<R(".03030")
    assert p.asin()+(3909-16)*beta+6090*other<R.pi()/2
    print("PASS: n=6, 66091 exact. R =",U.str(16),"slack/h =",excess.str(14))


def finite():
    assert R(3)/4 < R(".9")**2
    assert (R(9)/16)*(R(16)/15) < R(".9")**2
    assert 8*R(".05")*(R(".9")+R(".05")/2) < R(".5")
    assert R(27)/8<4 and R(9)/4*16/15<4
    print("PASS: ramp constants.")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    finite()
    six()
