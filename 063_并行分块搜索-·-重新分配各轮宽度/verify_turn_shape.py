"""Exact checks for capacity-turn-shape.md. No third-party packages.

python -B verify_turn_shape.py
"""
import sys
from fractions import Fraction as Q
from math import comb


class Surd:
    """a + b sqrt(D), positive square root. All D used below are nonsquares."""
    def __init__(self, a, b=0):
        self.a, self.b = Q(a), Q(b)

    def __add__(self, v):
        if not isinstance(v, Surd):
            v = Surd(v)
        return Surd(self.a + v.a, self.b + v.b)
    __radd__ = __add__

    def __neg__(self):
        return Surd(-self.a, -self.b)

    def __sub__(self, v):
        return self + (-v)

    def __rsub__(self, v):
        return (-self) + v

    def __mul__(self, v):
        if not isinstance(v, Surd):
            v = Surd(v)
        return Surd(self.a*v.a + self.D*self.b*v.b, self.a*v.b + self.b*v.a)
    __rmul__ = __mul__

    def inverse(self):
        n = self.a**2 - self.D*self.b**2
        return Surd(self.a/n, -self.b/n)

    def __truediv__(self, v):
        return self*(v.inverse() if isinstance(v, Surd) else 1/Q(v))

    def __rtruediv__(self, v):
        return v*self.inverse()

    def __pow__(self, n):
        assert isinstance(n, int) and n >= 0
        return 1 if not n else self*(self**(n-1))

    def sign(self):
        a, b = self.a, self.b
        if not b:
            return (a > 0) - (a < 0)
        if b < 0:
            return -(-self).sign()
        if a >= 0:
            return 1
        n = b*b*self.D - a*a
        return (n > 0) - (n < 0)

    def __lt__(self, v):
        return (self-v).sign() < 0

    def __gt__(self, v):
        return (self-v).sign() > 0


def raw(K, f, z, b, X):
    """Original two-term numerator and denominator with v=g=1."""
    t, rho, a, p = Q(1,K), 1+f, z+1-b, X/4
    D = (z*a)**2-4*b*z*a*(rho-rho*rho+2*p)+16*b*b*p*(1-rho+p)
    L = z*a*(rho-rho*rho+2*p)-8*b*p*(1-rho+p)
    R = z*a*rho-4*b*p*(2-rho)
    U = z*a*rho*rho-8*b*p*(rho-2*p)
    return D+4*(a*R+(b-1)*L)-4*t*((z-b)*L+a*U), (1+t*z)*D+4*t*b*(z+1)*L


def transformed(K, f, z, b, X):
    t, e = Q(1,K), Q(1,K-2)
    k = z*(z+1-b)/b
    y = (z+1)/(1-e*z)
    l, C = 1+e*y, y*y-2*f*y+1
    D = X*X-2*(k*l+2*f)*X+k*k*(2*l-1)+4*k*l*f*(1+f)
    U = (2*l-1)*k+2*f*(1+f-2*y)+2*e*y*(y-f)**2
    S = (k-C)*(X-U)-2*y*(y-f)**2*(e*C-2*f)
    fac = b*b*(1-t*(z+2))
    return fac*((2/b-y/(z+1))*D+2*k*S/(z*(z+1))), fac*D


def pol(coeff, x):
    a = 0
    for c in reversed(coeff):
        a = a*x+c
    return a


E = [-258,-145,-397,-451,-21,-288,108]
F = [-289,-654,-89,-360,144]
Q1 = [-3,30,-137,-481,-21,-288,108]
f = Q(1,12)


def psi(K,y,X):
    e = Q(1,K-2)
    k = 2*f/e
    l = 1+e*y
    U = (2*l-1)*k+2*f*(1+f-2*y)+2*e*y*(y-f)**2
    D = (y*y+1+2*f-X)**2
    diff = ((1+e)*k/(y-1)-2*(y-f)*l)*(X-U)-4*e*y*(y-f)**3*l
    P = -D+2*k*diff/(y-1)
    if X == 4*f:
        assert (P*108*(y-1)**2-pol(E,y)).sign() == 0
    if X == (1+f)**2:
        assert (P*20736*(y-1)**2-(12*y-1)**2*pol(F,y)).sign() == 0
    if X == Q(7,6):
        assert (P*108*(y-1)**2-pol(Q1,y)).sign() == 0
    return P/D


def check_flat():
    # Use unique positive roots of the first two polynomials.
    assert pol(E,Q('3.247')) < 0 < pol(E,Q('3.25'))
    assert pol(F,Q('3.195')) < 0 < pol(F,Q('3.22'))
    assert (12*Q('3.195')-1)**2 > 24*66-191
    assert (12*Q('3.25')-1)**2 < 24*69-191
    assert 147 > 24*Q('3.25')
    assert all(sum(c*comb(i,j)*Q('3.22')**(i-j)
                   for i,c in enumerate(Q1) if i>=j)>0 for j in range(7))
    for K,lo,hi in [(67,'.5370','.5416'),(68,'.02780','.02804')]:
        Surd.D = 24*K-191
        assert 37**2 < Surd.D < 38**2
        y = Surd(Q(1,12),Q(1,12))
        z = (y-1)/(1+y/(K-2))
        assert Q('3.22') < y < Q('3.247')
        k = 2*f*(K-2)
        b = z*(z+1)/(z+k)
        assert 0 < b < 1 < z < K-2 and 4/k < Q('.43')
        assert (z-b)*(1-Q(1,K)) > 2*(1+f)*(z+1-b)/K
        a = psi(K,y,4*f)
        c = psi(K,y,Q(7,6))
        d = psi(K,y,(1+f)**2)
        assert a < 0 < c < d
        assert Q(lo)<a/(a-d)<a/(a-c)<Q(hi)
        for X in (4*f,Q(7,6),(1+f)**2):
            N,D = raw(K,f,z,b,X)
            assert (N-(2/b-y/(z+1))*D).sign() == 0
    for K,lo,hi in [(68,'2.14136','2.14137'),(69,'2.16708','2.16709')]:
        Surd.D = 24*K-191
        y = Surd(Q(1,12),Q(1,12))
        z = (y-1)/(1+y/(K-2))
        assert Q(lo) < z < Q(hi)


def check_examples():
    for z,X2,left,right,sign in [
        (Q('2.1'), Q(7,6), Q('10.75'), Q(11), 1),
        (Q('2.2'), Q(11,18), Q('11.25'), Q('11.5'), -1)]:
        gaps = []
        for k in (left,right):
            b = z*(z+1)/(k+z)
            assert Q('.49') < b < Q('.53')
            n,d = raw(68,f,z,b,4*f)
            u,v = raw(68,f,z,b,X2)
            gaps.append(n*v-u*d)
        assert gaps[0]*gaps[1] < 0
        y = (z+1)/(1-z/66)
        assert sign*(11-(y*y-2*f*y+1)) > 0
    assert Q('.49') < Q('.53') < 1
    assert 4/Q('10.75') < Q('.43')
    assert (Q('2.1')-Q('.53'))*Q(67,68) > 2*(1+f)*Q('3.2')/68


def check_normalization():
    n = 0
    for K in (5,22,67,68,69,115):
        for g in (f,Q(1,5),Q(2,3),Q(9,10)):
            for z in (Q(1,2),Q('2.1'),Q('2.7'),Q('3.5')):
                for b in (z/6,z/3,z*Q(9,10)):
                    for X in (4*g,Q(2),(1+g)**2):
                        assert raw(K,g,z,b,X) == transformed(K,g,z,b,X)
                        n += 1
    assert Q(14,5)**2 < 8
    assert 1-Q(2,7)-Q(1,25) > Q(112,174)
    return n


def check_chains():
    """Optional cross-check of twelve stationary boxes. Requires python-flint."""
    import verify_analytic_short as chain
    A = chain.A
    for J in (3,4,5):
        for K in (68,69):
            t = chain.asball(Q(1,K))
            for q in (1,2):
                pos = Q(11,24)-Q(1,12*q) if K==68 else Q(q%2,24)
                pos = chain.asball(pos**2)
                y = chain.locate(J,t,pos)
                Y = chain.test(J,t,pos,y)
                assert Y is not None and 0 < Y[-1] < 1
                Z,u,v,_,g,m = chain.system(Y,t,pos,True)[0]
                assert 0 < u < Z and v>0
                z,b = Z/v,u/v
                assert z<K-2 and 4*b < A('.50')*z*(z+1-b)
                assert b*(1+t*t*z) < (1+t*z)**2
                if K==68:
                    assert A('2.14268') < z < A('2.14287')
                else:
                    assert A('2.14069') < z < A('2.14087')
                print(J,K,q,z)
    print('PASS: readout ratio in 12 stationary boxes.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    check_flat()
    check_examples()
    print('PASS: flat readout, opposite signs at K=68,',check_normalization(),'rational identities.')
    if '--chains' in sys.argv:
        check_chains()
