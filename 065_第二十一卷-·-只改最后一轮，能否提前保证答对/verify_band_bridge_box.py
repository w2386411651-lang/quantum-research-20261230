"""Exact polynomial and boundary checks for capacity-band-bridge-box.md.
Run python -B verify_band_bridge_box.py. Standard library plus local modules.
"""
from fractions import Fraction as Q
from verify_band_pure import Poly, polys, positive, root, U


def polynomial_bounds():
    # Common rectangle for the prefix, the terminal step and connecting segments.
    low = Q('1.12')
    assert root(Q('.525'),0,Q('.40'))[0] > low*U
    assert root(0,Q('.1125'),Q('.44'))[1] < Q('1.25')*U
    assert Q('.525')/low < Q('.47') and Q('.1125')/low < Q('.101')
    x,y,f = (Poly({k:1}) for k in [(1,0,0),(0,1,0),(0,0,1)])
    _,_,D,B,P,M = polys(x,y,f)
    ranges = [('0','.47'),('0','.101'),('.40','.44')]
    tests = (3*112**3*D-100**4*B, 3*112**3*D+100**4*B,
             64*100*P-15*125*D, 64*100*M-7*125*D)
    counts = [positive(p,ranges) for p in tests]
    assert counts == [637]*4
    print('PASS polynomial coefficients:',counts,'total',sum(counts))


def boundary():
    fl,fh = Q('.4'),Q('.44')
    def linear_bound(f):
        return 4*(2*f-1+f*f)+4*(1+f)*f*f-(1+f*f)
    assert fl*fl+2*fl<1<fh*fh+2*fh
    assert linear_bound(fl) < 0 < linear_bound(fh)
    B,P,M,L = Q('.03'),Q('.15'),Q('.07'),Q('.05')
    assert M-B/2 > L > 0 and P+L > 2*B and P*M>B*B
    V0,V1,W = Q('.509'),Q('.525'),Q('.1')
    assert P*W-B*V1+M*W-B*W/2 > Q('.0047')
    assert fl*(1-fl)/(Q('1.25')+V0)**2-B*W-1+1/(4*V0**2) > Q('.039')
    for i,z in enumerate(['1.127','1.131','1.135','1.140']):
        a,b = Q(40+i,100),Q(41+i,100)
        assert root(V1,0,a)[0] > Q(z)*U
        assert b*(1-b)/(Q(z)+V1)**2+B*W-1+1/(4*V1**2) < -Q('.001')
    assert Q('.25')/Q('1.12')**2 < Q('.2')
    assert Q('.24')/(Q('1.25')+V1)**2 > Q('.075')
    assert all(not (fl <= Q(j,n) <= fh) for n in range(1,5) for j in range(n+1))
    assert 1-(1+fh)/2-1/(2*25*(1+fl)) > Q('.265')
    print('PASS terminal U=.1 and V=.509,.525; zero outgoing potential; two-block mix')


def shape():
    f,w,r = Q('.44'),Q('.14'),Q('.82')
    rho = 1+f
    H = rho/2
    assert 2*rho/3<1 and 1-2*f/rho-w*(2*rho/3)**2/2 > Q('.32')
    assert 2*(1-w/4)-r*rho > Q('.74')
    assert 1-r*(H+f)-w*f*H*(1-r)>Q('.04')
    assert Q('.225')/Q('1.12') < Q('.202')
    assert Q('.525')/Q('1.12') < Q('.47')
    assert Q('.1')/Q('.509') < Q('.2')
    for x,b in [(Q('.202'),Q('.501')),(Q('.47'),Q('.2'))]:
        assert 4*x*b/(1-b)<r
        assert 4*x*x*b/(1+(1-b)*x)<w
        assert x/((1+x)*Q('.99')) < 1
    # Small-potential case allowing unbounded t Z g.
    small,t = Q('.025'),Q('.01')
    assert small/(1-small)<Q('.03')
    assert (1-3*t)/(1+Q('.03')*t)>Q('.96')
    assert 1-Q('.56')-small > Q('.4')
    assert 4*small/Q('.4')<r and 4*small*small/(1-small)<w
    assert small/((1-small)*Q('.96'))<1
    print('PASS strict concentration at c=1 or 0.99<=c<=1 and small potentials')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled.')
    polynomial_bounds()
    boundary()
    shape()
    print('PASS exact bridge bounds for 0.40<=f<=0.44')
