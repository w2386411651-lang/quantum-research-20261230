"""Check the uniform separation polynomial and the 200-address family.
Python 3.11+, python-flint 0.9.0. Retain assertions.
"""
from flint import fmpz_mpoly_ctx, arb as R, ctx
ctx.prec = 224


def polynomial():
    ring = fmpz_mpoly_ctx.get(("x","a","f","z","y"))
    x,a,f,z,y = ring.gens()
    rho = a*a+f
    A = a+x
    # D2 = 2D, T4 = 4T^2 and B4 = 4B^2.
    D2 = 2*a*A-a*a+2*rho
    T4 = (2+2*a)**2*rho-4*a*a*(1+a)*A+a**4
    B4 = 4*rho*(1+4*rho+4*A)
    raw = 4*D2**2*T4-(B4-D2**2-T4)**2
    F = raw//16
    assert F*16 == raw
    # Substitute x = y f^2/a and divide by a^4 f, with z = 1/a.
    P = 0
    for (i,j,k,_,_),value in F.to_dict().items():
        i,j,k = map(int,(i,j,k))
        assert 4+i-j >= 0 and 2*i+k-1 >= 0
        P += int(value)*z**(4+i-j)*y**i*f**(2*i+k-1)
    test = 5*P-1
    deg = [int(n) for n in test.degrees()][2:]
    assert deg == [7,6,4]
    # New variables f,z,y now range from zero to infinity.
    out = 0
    for idx,value in test.to_dict().items():
        term = int(value)
        for i,j,X,b in zip(map(int,idx[2:]),deg,[f,z,y],[3,1,2]):
            term *= X**i*(b*(1+X))**(j-i)
        out += term
    coeffs = out.to_dict()
    assert len(coeffs) == 280
    assert min(coeffs.values()) == 5803
    print("PASS: 280 positive coefficients, minimum 5803.")


def margin(k,f):
    a = R(k).sqrt()
    rho = k+f
    A = (k+f*f).sqrt()
    D = rho+a*A-R(k)/2
    C = (1+a)*A-R(k)/2
    T = (C*C+(1+a)**2*f*(1-f)).sqrt()
    B = (rho*(1+4*rho+4*A)).sqrt()
    assert D+T-B > f/(640*k)
    return D+T-B


def family():
    rho = R(11)/10
    root = rho.sqrt()
    L = (1+4*rho+4*(1+(rho-1)**2).sqrt()).sqrt()
    assert L-2*root-1/(8*root) < R(".852394")
    assert 2*rho*root+1/(8*root) < R("2.44")
    assert L**3 < 30
    assert R(".852394")+R("3.04")/10000+R(30)/10**8 < R(".8528")
    # a_J = 2*sqrt(rho)*J + .8528, S = pi sqrt(K)/2
    pi2 = R.pi()**2/4
    assert 4*rho > 1+pi2
    assert pi2/(2*root+(4*rho-pi2/10**8).sqrt()) < R(".6")
    assert 1-root+R("2.5")/10000+R(1)/10**8 < 0
    assert 2*(rho*10000/9999)**(R(3)/2) < R("2.5")
    t = R(0,R("1.0001e-8").upper())
    l = R(193)/200
    Q = 1-2*t
    c = 2*l-1
    W = 2*(l*(1-l)).sqrt()
    d = ((rho-1)*(2-rho)/(rho*(1-rho*t))).sqrt()
    def output(r):
        return (1+2*l*Q)*(1-r*r).sqrt()+W*r
    def match(r):
        return W*Q*(1-r*r).sqrt()-c*r-d*(1-t*output(r)**2).sqrt()
    lo,hi = R(".086185"),R(".086187")
    assert match(lo) > 0 > match(hi)
    r = lo.union(hi)
    assert 0 < r < 1 and W*Q > d > 0
    P = output(r)
    assert R(".85315") < P-2*root < R(".85317") and P < 3
    assert 3-4*root+R("2.44")/10000+R(27)/10**8 < 0
    print("PASS: all J >= 10000, P-2 sqrt(rho)", (P-2*root).str(12))
    for J in [10000,100000,1000000]:
        aJ = 2*root*J+R(".8528")
        K = int((aJ*aJ/pi2).floor().unique_fmpz())
        h = 1/R(K).sqrt()
        y = rho-R(1)/(8*J)
        Ly = (1+4*y+4*(1+(y-1)**2).sqrt()).sqrt()
        bad = (2*(J-1)*(h*y.sqrt()).asin()+(h*Ly).asin()-R.pi()/2)/h
        good = (2*(J-1)*(h*root).asin()+(h*P).asin()-R.pi()/2)/h
        assert bad < 0 < good
        print("J K",J,K,"equal",220*J,"variable",220*J-27,
              "signed margins",bad.str(8),good.str(8))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    polynomial()
    for k in [1,2,7,1000,1000000]:
        gain = margin(k, R(1)/10)
        print("k", k, "f=0.1 margin", gain.str(15))
    family()
