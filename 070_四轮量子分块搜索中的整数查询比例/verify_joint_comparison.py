"""Rational checks for capacity-joint-comparison.md. No dependencies."""
from fractions import Fraction as F

f = F(1, 12)
h = (1+f)/2
rho = 1+f
D = F

def margins():
    t = F(1, 100)
    U = D('.28')
    W = D('.23')
    w = D('.28')
    assert 4*U*W/(1+W-U) < w
    assert 4*D('.57')*D('.23') < D('1.22')*(1-D('.57'))
    assert 4*D('.05')**2 < w
    assert D('.20') < D('1.22')*(1-D('.65'))
    assert D('.57')*D('2.1')*W <= U and W*D('1.1') <= 1
    assert D('.232')/D('1.02') < W
    assert max(w/2,2*U/(1-U)) < D('.8')
    assert w+4*t*U/(1-U) < D('.30')
    H, b = 1-w/4, D('1.8')
    assert H == D('.93')
    assert 2*t*f*b/((1-2*t)*H) < D('.004')
    assert 1/(D('.996')*(1-2*t)) < F(12,11)
    assert 1-D('1.22')*f-w*rho**2/4 > 0
    assert D('1.22')*rho/H < 2
    assert 1-D('1.22')*h-f*D('2.22')/H > 0
    assert (1-w)**2-w > 0
    assert D('.996')*F(12,11)-D('.004')*D('.8') > 1
    assert t/(1-2*t)*((b*b+2*f*b*D('.8'))/H+f*b*b*D('.30')/H**2) < D('.04')
    Z, z, u, a = D('1.02916'), D('1.02900'), D('.22935'), D('.22918')
    v, c = D('.51140'), D('.51123')
    assert u < c and 4*u*v/(z*(z+c-u)) < D('.36')
    assert (z-u)*(1-t) > 2*t*rho*(Z+v-a)
    assert (1+f/(1-D('.36')*f*(1-f)))/z < D('1.056')
    assert c-u-2*t*(Z+v-a)-2*u*v*D('1.056') > D('.007')
    print('PASS: prefix and final-step margins')

def value(Z,u,v,g,t,x):
    # Evaluate the quadratic L at -1,0,1 and interpolate independently.
    a = Z+v-u
    def L(c):
        r = v-u*c**2-u*v/Z*(1-c)**2
        return g*c*c+(1-c)**2/(t*Z)+4*sum(
            X*(a*c-r+r*X)/(Z*a-4*u*v*X*(1-X)) for X in x)
    C = L(F(0))
    B = (L(F(1))-L(F(-1)))/2
    A = L(F(1))-B-C
    assert A > 0
    return -B/(2*A), C-B*B/(4*A)

def check(Z,u,v,g,t):
    a = Z+v-u
    w = 4*u*v/(Z*a)
    A = 1+t*Z*g
    c0,V0 = value(Z,u,v,g,t,[1])
    assert c0 == (1-2*t)/A
    lam = (v-u*c0*c0-u*v/Z*(1-c0)**2)/(a*c0)
    mu = (-2*u*c0+2*u*v/Z*(1-c0))/a
    for j in range(13):
        s = f*j/12
        c,V = value(Z,u,v,g,t,[1,s])
        b = 1-mu*(1-s)
        d = 1-w*s*(1-s)
        H = d+4*t*u*(Z+v)/(A*Z*a)*s*(1-s)
        assert c == c0-2*t*s*b/(A*H)
        assert V-V0 == 4*s*c0/(Z*d)*(1-lam*(1-s)-t*s*b*b/((1-2*t)*H))
    if u == 0:
        W = v/Z
        delta = 1-(2+f)*t+(f-(2+f)*t)*W-(1-f)*t*v*g
        assert V-V0 == 4*f*delta/(Z*A*(1+W))
    return V-V0

def main():
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    margins()
    cases = 0
    for K in [100,101,10**6,10**20]:
        t = F(1,K)
        assert check(F(1),0,t,2/t**2,t) < 0
        for W in [D('.23'),F(1,10**30),F(10**5)]:
            g = (1-(2+f)*t+(f-(2+f)*t)*W)/((1-f)*t*W)
            assert check(F(1),0,W,g,t) == 0
        for U,W in [(D('.131'),D('.23')),(D('.05'),D('.05')),
                    (D('.27'),D('.23')),(D('.05'),F(1,10**30))]:
            for G in [F(1,100),F(1),1/W,2/W]:
                check(F(1),U,W,G/t,t)
                cases += 1
    print('PASS: 64 parameter sets with nonzero u, 12 exact ties, 4 strict counterexamples')
    assert cases == 64

if __name__ == '__main__':
    main()
