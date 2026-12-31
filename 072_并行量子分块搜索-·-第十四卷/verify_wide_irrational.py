"""Integer verification of the primal elimination in wide-irrational.md.
Run python verify_wide_irrational.py with Python 3.9+, without -O.
Polynomials are lists with ascending coefficients. No third-party packages.
"""
from math import gcd


def point(K, b, v, W):
    """Return the inner quadratic resultant and the third equation."""
    k, l = K-1, K-2
    r, P = 4*(b-1), b*l-2  # b^2 r_0, b K p
    D = b*b-1+(b*W)**2
    lo = -2*W-b*(W*W+v)
    hi = -2*W+b*(W*W+v)
    V = b*hi+(1-b*W)*lo
    B = b*lo+(1+b*W)*hi
    R = 2*((W*W+v)*(b*b-1-b*b*v)+4*b*v*W)*D*D
    third = l*(V-2*W*D)**2-2*k*(W*W-v)*D*D

    def two(A):
        E = b*(V+A*B)
        U = ((b*A-1)*W+b*v)*D
        S = 2*U+l*E
        J = 2*(U*U+v*D*D*(b*W-1-b*A)**2)+l*E*E
        return (b*b*K-r)*R-r*J, P*P*R-r*S*S

    c,f = two(0)
    plus,minus = two(1),two(-1)
    # Recover a A^2 + s A + c and d A^2 + e A + f.
    assert all((x-y) % 2 == 0 for x,y in zip(plus,minus))
    s,e = [(x-y)//2 for x,y in zip(plus,minus)]
    a,d = plus[0]-c-s,plus[1]-f-e
    return (a*f-c*d)**2-(a*e-s*d)*(s*f-c*e), third


def interpolate(values):
    """Newton forward differences at 0,1,... for integer polynomials."""
    coeffs = [0]*len(values)
    base = [1]
    fact = 1
    for i in range(len(values)):
        a,r = divmod(values[0],fact)
        assert r == 0
        for j,x in enumerate(base):
            coeffs[j] += a*x
        values = [y-x for x,y in zip(values,values[1:])]
        base = [x-i*y for x,y in zip([0]+base,base+[0])]
        fact *= i+1
    return coeffs


def determinant(rows):
    """Bareiss elimination with row pivoting."""
    sign,prev,n = 1,1,len(rows)
    for j in range(n-1):
        if not rows[j][j]:
            s = next((i for i in range(j+1,n) if rows[i][j]),None)
            if s is None:
                return 0
            rows[j],rows[s] = rows[s],rows[j]
            sign = -sign
        row = rows[j]
        pivot = row[j]
        for i in range(j+1,n):
            col = rows[i]
            for h in range(j+1,n):
                num = col[h]*pivot-col[j]*row[h]
                if num:
                    col[h],rest = divmod(num,prev)
                    assert rest == 0
                else:
                    col[h] = 0
        prev = pivot
    return sign*rows[-1][-1]


def eliminate(K, b, v):
    first,third = zip(*(point(K,b,v,W) for W in range(25)))
    f,g = interpolate(first),interpolate(third[:7])
    # Keep the formal degrees 24 and 6 even when a specialization makes
    # a leading coefficient vanish.
    rows = []
    scalar = 1
    for poly,n in ((f,6),(g,24)):
        content = gcd(*poly)
        if not content:
            return 0
        scalar *= content**n
        norm = [x//content for x in reversed(poly)]
        rows += [[0]*i+norm+[0]*(n-1-i) for i in range(n)]
    return scalar*determinant(rows)


def primitive(f):
    g = gcd(*f)
    assert g
    return [a//g for a in f]


def test(K,b,p):
    f = interpolate([eliminate(K,b,v) for v in range(97)])
    assert not any(f[71:]) and f[70] and not any(f[:8])
    f = primitive(f[8:71])
    # Divide by b^2 v - (b+1)^2 exactly 32 times.
    for _ in range(32):
        quot = []
        rem = f[-1]
        for a in reversed(f[:-1]):
            c,r = divmod(rem,b*b)
            assert not r
            quot.append(c)
            rem = a+(b+1)**2*c
        assert not rem
        f = quot[::-1]
    f = primitive(f)
    assert len(f)==31 and f[0] and f[-1]%p != 0
    for x in range(p):
        y = 0
        for a in reversed(f):
            y = (y*x+a)%p
        assert y != 0, (x,p)
    print((K,b),"degree",len(f)-1,"no affine or infinite root modulo",p)
    print("coefficients modulo", p, "in ascending order:", [c%p for c in f])
    return f


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Keep Python assertions enabled.")
    for data in ((12,10,19),(11,13,59)):
        test(*data)
