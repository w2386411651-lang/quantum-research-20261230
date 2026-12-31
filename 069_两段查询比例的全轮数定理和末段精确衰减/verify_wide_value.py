"""Exact modular certificate of the two limiting success probability degrees.

Python 3.9+, standard library and adjacent proof scripts only. Keep assertions on.
Integer coefficients are in ascending order in every polynomial.
"""
from verify_wide_degree import check, rank
from verify_wide_irrational import test, point, interpolate


def extension(coeffs, p):
    """F_p[X]/H, where the degree certificate has already proved irreducibility."""
    n = len(coeffs)-1
    unit = pow(coeffs[n], -1, p)
    last = [-a*unit % p for a in coeffs[:n]]

    class Element:
        def __init__(self, a):
            if isinstance(a, int):
                a = [a]
            assert len(a) <= n
            self.vec = [x % p for x in a]+[0]*(n-len(a))

        def __bool__(self):
            return any(self.vec)

        def __neg__(self):
            return Element([-x for x in self.vec])

        def __add__(self, y):
            if isinstance(y, int):
                y = Element(y)
            return Element([u+v for u,v in zip(self.vec,y.vec)])

        __radd__ = __add__

        def __sub__(self, y):
            return self+(-y)

        def __rsub__(self, y):
            return (-self)+y

        def __mul__(self, y):
            if isinstance(y, int):
                return Element([x*y for x in self.vec])
            out = [0]*(2*n-1)
            for i,x in enumerate(self.vec):
                if x:
                    for j,z in enumerate(y.vec):
                        out[i+j] += x*z
            for i in range(n-2, -1, -1):
                a = out.pop() % p
                if a:
                    for j,z in enumerate(last):
                        out[i+j] += a*z
            return Element(out)

        __rmul__ = __mul__

        def inverse(self):
            assert self
            y = Element(1)
            for bit in bin(p**n-2)[2:]:
                y = y*y
                if bit == '1':
                    y = y*self
            assert not (self*y-1)
            return y

        def __truediv__(self, y):
            if isinstance(y, int):
                return self*pow(y,-1,p)
            return self*y.inverse()

    return Element


def horner(f, x):
    y = 0
    for c in reversed(f):
        y = y*x+c
    return y


def polynomials(K, b, E):
    # Interpolate the two integer polynomials M and b^4 e_3 with respect
    # to W and then v. Represent v by the residue class of X modulo H.
    tab = [[point(K,b,v,w) for w in range(25)] for v in range(9)]
    def one(i,m,n):
        by_w = [interpolate([pair[i] for pair in row[:m+1]])
                for row in tab[:n+1]]
        return [E(interpolate(col)) for col in zip(*by_w)]
    return one(0,24,8), one(1,6,2)


def recover_w(K, b, E):
    original = polynomials(K,b,E)
    f,g = original
    assert f[-1] and g[-1]
    deg = [len(f)-1,len(g)-1]
    while len(g)>2:
        # Pseudo-division without inversions. Drop exactly the top term
        # in each step, including a possible zero one.
        while len(f)>=len(g):
            y = f[-1]
            r = [g[-1]*x for x in f]
            j = len(f)-len(g)
            for i,u in enumerate(g):
                r[j+i] -= y*u
            assert not r[-1]
            f = r[:-1]
        f,g = g,f
        assert len(g)==len(f)-1 and g[-1]
        deg.append(len(g)-1)
    print("pseudo-remainder degrees:",deg)
    assert deg==[24,6,5,4,3,2,1]
    W = -g[0]/g[1]
    assert all(not horner(poly,W) for poly in original)
    return W


def recover_value(K,b,E,v,W):
    k,l = K-1,K-2
    t = E(-1)/b
    D = 1-t*t+W*W
    assert D and W
    du = v/W
    Tm,Tp = 2*t-W-du,2*t+W+du
    V0 = W*(Tp-(t+W)*Tm)
    B0 = W*(Tm-(t-W)*Tp)
    P = l+2*t
    r = -4*t*(1+t)
    R = 2*((W*W+v)*(1-t*t-v)-4*t*v*W)*D*D
    assert not (l*(V0-2*W*D)*(V0-2*W*D)-2*k*(W*W-v)*D*D)

    def equations(A):
        E0 = V0+A*B0
        U = (W*(A+t)+v)*D
        S = 2*U+l*E0
        J = 2*(U*U+v*D*D*(t+W-A)*(t+W-A))+l*E0*E0
        return [(K-r)*R-r*J, P*P*R-r*S*S],S

    (c,f),_ = equations(0)
    (plus1,plus2),_ = equations(1)
    (minus1,minus2),_ = equations(-1)
    s,e = (plus1-minus1)/2,(plus2-minus2)/2
    a,d = plus1-c-s,plus2-f-e
    A = (d*c-a*f)/(a*e-s*d)
    zeros,S = equations(A)
    assert not any(zeros) and S
    beta = P*W*D/S
    eta = A*(t-W)-1
    h = beta*A*Tm
    inv_wd = (W*D).inverse()
    diff = eta*beta*(2+l*V0*inv_wd)
    # Independent moment check from the reflected coordinates.
    mean_pair = beta*(1+A*(t-du))
    odd_part = beta*(1+A*(W-t))
    empty = beta*(V0+A*B0)*inv_wd
    mean = (2*mean_pair+l*empty)/K
    second = (2*(mean_pair*mean_pair+du*du*odd_part*odd_part/v)
              +l*empty*empty)/K
    assert not (K*(h-mean)-diff)
    assert not ((h-mean)*(h-mean)-k*(second-mean*mean))
    return 1-(k*h-diff)*(k*h-diff)/(K*k)


def certify(K,b,h,p):
    coeffs = test(K,b,h)
    check(K,b,p,coeffs)
    E = extension(coeffs,p)
    v = E([0,1])
    assert not horner(coeffs,v)
    W = recover_w(K,b,E)
    V = recover_value(K,b,E,v,W)
    x = E(1)
    rows = []
    for _ in range(30):
        rows.append(x.vec)
        x = x*V
    print("V in the basis of v modulo",p,V.vec)
    r = rank(rows,p)
    assert r==30
    print("PASS:",K,b,"power rank and exact degree of V =",r)


def check_real(K,b,case):
    """Enclose formula (1) using the independently certified real solution."""
    from fractions import Fraction
    from verify_wide import I, C, U, RAD, box
    from verify_wide_scale import CENTERS, certify as certify_scale

    target = certify_scale(case)
    Z,mu,_,lam,x = [I(c*(U//C)-RAD,c*(U//C)+RAD) for c in CENTERS[case]]
    k,l = K-1,K-2
    d = (b-1-2*x)/b
    t = box(Fraction(-1,b))
    v = d*d
    P = l+2*t
    G = H = 0
    parts = []
    for y,n in ((t+d,1),(t-d,1),(box(1),l)):
        den = (Z-mu)*(Z+1)+mu*y*y
        G += n*(Z+1-mu*y*y)/den/K
        H += n*y*(Z+1-mu)/den/K
        parts.append((y,den))
    gamma = H/(G+1/(1+k*lam))
    # A common normalization cancels from A and W.
    a1,a2 = [(Z-mu+mu*gamma*y)/den for y,den in parts[:2]]
    b1,b2 = [(y-gamma*(Z+1))/den for y,den in parts[:2]]
    A = (a1+a2)/(b1+b2)
    W = d*(b1+b2)/(b1-b2)
    D = 1-t*t+W*W
    Tm,Tp = 2*t-W-v/W,2*t+W+v/W
    V0 = W*(Tp-(t+W)*Tm)
    B0 = W*(Tm-(t-W)*Tp)
    S = 2*(W*(A+t)+v)*D+l*(V0+A*B0)
    beta = P*W*D/S
    h = beta*A*Tm
    eta = A*(t-W)-1
    diff = eta*beta*(2+l*V0/(W*D))
    value = 1-(k*h-diff)*(k*h-diff)/(K*k)
    assert max(value.lo,target.lo)<=min(value.hi,target.hi)
    assert value.digits(40)==target.digits(40)
    print("PASS: real formula (1)",value.digits(40))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep Python assertions enabled.")
    for K,b,h,p,case in ((12,10,19,349,5),(11,13,59,397,11)):
        certify(K,b,h,p)
        check_real(K,b,case)
