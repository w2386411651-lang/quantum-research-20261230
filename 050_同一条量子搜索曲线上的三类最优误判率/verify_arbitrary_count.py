"""Arb enclosures and exact rational tests for the attainable boundary."""
import sys
from pathlib import Path
from fractions import Fraction as F
try:
    from flint import arb as R, ctx
except ImportError:
    sys.path.insert(0,str(Path(__file__).resolve().parents[2]/".research-deps"))
    from flint import arb as R, ctx

def ratio(u):
    r2=1/R(u)
    z=R.pi()*r2.sqrt()
    return (1-r2+(1+r2)*z.sin()/z)/2

def B(e,k):
    if k>=2*e: return e
    assert k<2*e
    return 5*k/2-8*k*k/(2*e+3*k)

def main():
    if not __debug__: raise SystemExit("keep assertions enabled")
    ctx.prec=192
    assert ratio("1.93109553260166")<R(1)/2<ratio("1.93109553260167")
    for u,opt,flat,mixed in [
        ("1.1","0.09188","0.03479","0.08344"),
        ("1.5","0.34375","0.10681","0.22559"),
        ("2","0.51864","0.13123","0.24965"),
        ("4","0.77289","0.11231","0.17553"),
        ("10","0.91389","0.05953","0.07870")]:
        theta=ratio(u)
        # Dimensionless units C=1. Solve B_1(k)=theta using the smaller root.
        k=8*theta/(10-6*theta+((10-6*theta)**2-16*theta).sqrt())
        assert 0<k<2*theta and (B(R(1),k)-theta).contains(0)
        vals=theta,theta-B(theta,k),theta*(1-theta)
        for v,printed in zip(vals,(opt,flat,mixed),strict=True):
            assert abs(v-R(printed))<R("0.000005"),(u,v,printed)
        print("u",u,*(x.str(11) for x in vals))
    # Check that sampled secants of the upper boundary decrease.
    cases=0
    for i in range(1,41):
        e=F(i,41)
        x,y,slope=F(0),F(0),F(1)
        for j in range(1,201):
            k=F(j,100)
            w,v=B(F(1),k),B(e,k)
            m=(v-y)/(w-x)
            assert x<w and e*w<=v<=min(e,w) and 0<=m<=slope
            x,y,slope=w,v,m
            cases+=1
    print("shape boundary, rational secants:",cases)

if __name__=="__main__":main()
