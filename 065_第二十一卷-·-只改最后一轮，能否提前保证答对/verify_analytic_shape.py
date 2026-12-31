"""Exact checks for capacity-analytic-shape.md; standard library only.

python -B verify_analytic_shape.py
Run with assertions enabled. Algebra and test cases use fractions throughout.
"""
from fractions import Fraction as Q
from functools import lru_cache

rho = Q(13,12)
f = Q(1,12)


def constants():
    """Check the strict margins, including both losses of curvature."""
    zmax, vmax, umax = Q('1.10'), Q('.55'), Q('.33')
    kmax, wmax = Q('1.30'), Q('.36')
    dmax = Q('.551')
    eps = Q(5,10**6)
    D = 1-wmax/4
    assert rho*(1+2*umax)/D < 2 and rho*umax*(1+vmax)/D < 1
    assert zmax*4/10**6 < eps
    assert eps*(zmax+vmax+umax) < Q('.00002')
    assert (1+3*eps)/Q('.99998') < Q('1.0001')
    assert vmax*Q('1.0001') < dmax
    assert Q('.99998')/(zmax+vmax) > Q('.60')
    assert 1-wmax*(1+dmax) > 0
    assert 1-kmax*Q(4,9)-wmax*Q(13,18)**2 > Q(1,5)
    assert rho*(kmax+wmax)/D < Q('1.98')
    k0 = Q('1.06')
    assert 1-(k0+wmax)*rho/2-f*(1+k0)/D > Q('.04')
    assert 2*(2*eps+eps**2) < Q('.001')
    assert 4*Q('.6')/(1-Q('.6'))**2 == 15
    assert k0/15 > Q('.07') and k0**2/15 > Q('.07')
    assert 2*umax/(1+2*umax) < Q('.4')
    assert rho**2/4 < Q('.30') and rho/D < Q('1.20')
    assert 1 < rho <= rho*Q('1.4') < 2
    assert Q('.8')+wmax+4*Q('.4')*wmax*Q('.3') < Q('1.34')
    assert wmax*(2+wmax*f) < Q('.74')
    assert 4*Q('1.66')*(Q('1.34')+Q('1.2')*Q('.74'))/D**2 < 18
    gain = 8*Q('.6')*Q('.07')**2*Q('.02')
    assert gain-18**2*zmax/(2*10**6) > Q('.00029')
    assert Q('.00029')*D**4 > Q('.00019')
    assert Q('.00019')*D**4 > Q('.00013')
    assert Q('.00013')*(Q(7,24)-f)/2 > Q('.000013')
    assert 4*Q('.56')*Q('.232')/(Q('.44')*(Q('1.02')+Q('.44')*Q('.232'))) < k0


def term(x,c,Z,u,v):
    """Block expression from a direct 2 x 2 inverse, with w_x^2=x(1-x)."""
    y = x*(1-x)
    first = 1-c*(1-2*x)
    a,b = Z+4*v*y,Z-u+v*(2*x-1)**2
    det = a*b-4*v*v*(2*x-1)**2*y
    return (b*first**2+8*v*c*(2*x-1)*first*y+4*a*c*c*y)/det


def quadratic(x,Z,u,v):
    a = Z+v-u
    D = Z*a-4*u*v*x*(1-x)
    return (x*(Z+(v-u)*x)/D,x*(a+2*u*(1-x))/D,u*(1+v/Z)*x*(1-x)/D)


def partitions(m,n):
    if m == 0:
        yield ()
    else:
        for j in range(min(m,n),0,-1):
            for rest in partitions(m-j,j):
                yield (j,)+rest


def sample(n,g,Z,u,v):
    """Exhaust all full-budget integer partitions for representative inputs."""
    K = 10**6*(1+g)
    a = Z+v-u
    d, w = (v-u)/Z,4*u*v/(Z*a)
    assert 0 <= w <= Q('.36') and w/d <= Q('1.30')
    m = 13*n//12
    E = (n,m-n)
    F = ((m+1)//2,m//2)
    terms = [quadratic(Q(i,n),Z,u,v) for i in range(n+1)]
    for i in range(n+1):
        A,Y,W = terms[i]
        for c in (0,Q(1,3),1,Q(5,4)):
            assert term(Q(i,n),c,Z,u,v) == (1-c)**2/Z+4*(A+(c-1)*Y+(c-1)**2*W)

    @lru_cache(None)
    def score(xs):
        A,Y,W = (sum(terms[i][j] for i in xs) for j in range(3))
        h = (g+2*Y)/(K/Z+g+4*W)
        assert 0 < h < Q('.000005')
        val = g+4*A-(g+2*Y)*h
        if xs in (E,F):
            c = 1-h
            direct = g*c*c+(K-len(xs))*h*h/Z+sum(term(Q(i,n),c,Z,u,v) for i in xs)
            assert val == direct
        return val
    top = max(score(E),score(F))
    count = 0
    for xs in partitions(m,n):
        count += 1
        if xs not in (E,F):
            assert score(xs)<top
    if w/d <= Q('1.06'):
        assert score(E)>score(F)
    return count,'E' if score(E)>score(F) else 'F' if score(F)>score(E) else 'tie'


def main():
    if not __debug__:
        raise SystemExit('Keep assertions enabled.')
    constants()
    count = 0
    seen = set()
    for args in [('1.02','0','.51'),('1.04','.0000005','.000001'),
                 ('1.02708073','.18885372','.51062563'),
                 ('1.02908024','.22926537','.51131505'),
                 ('1.02908024','.22930','.51131505')]:
        for n in (12,24):
            checks,winner = sample(n,9,*map(Q,args))
            count += checks
            seen.add(winner)
    assert {'E','F'} <= seen
    print('PASS: rational margins, 2 x 2 elimination and',count,'partition checks')


if __name__=='__main__':
    main()
