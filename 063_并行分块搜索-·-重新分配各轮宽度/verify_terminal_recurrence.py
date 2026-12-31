"""Uniform interval certificate for the terminal recurrence at rho=13/12.

Run python -B verify_terminal_recurrence.py with assertions enabled.
Only the standard library and verify_wide.py are used.  Tail functions return
closed, outward rounded verify_wide.I intervals. Pass exact Fraction inputs.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import sqrt
from verify_wide import AD, I, U, box

F = Q(1, 12)
C = F*(1-F)
H = 1-2*F
TOP = Q(232, 1000)
CAP = Q(56, 100)
ZLO, ZHI = 102*U//100, 106*U//100
SLOPE = Q(155, 1000)
BASE = Q(63, 1000)


def _sign(z, v, u):
    """Sign of X-1 at arguments z/U, v/U, u/U by clearing denominators."""
    a = 36*z*(z+v-u)-11*v*u
    b = (12*z+v-u)**2+11*(v+u)**2
    return 4*(U*U-z*z)*a*a+3*b*z*z*U*U


@lru_cache(maxsize=8192)
def _point(v, u):
    assert 0 <= v <= TOP*U and 0 <= u <= 13*U//100
    # The floating point Newton steps only suggest a bracket.
    z, w, t = 1.04, v/U, u/U
    for _ in range(4):
        a = z*(z+w-t)-11*w*t/36
        b = z+(w-t)/12
        p = b*b+11*((w+t)/12)**2
        loss = 1/(z*z)+p/(12*a*a)-1
        slope = -2/z**3+(b-p*(2*z+w-t)/a)/(6*a*a)
        z -= loss/slope
    k, radius = int(z*U), U//10**15
    lo, hi = k-radius, k+radius
    if not (ZLO < lo < hi < ZHI and _sign(lo,v,u)>0 and _sign(hi,v,u)<0):
        lo, hi = ZLO, ZHI
        assert _sign(lo,v,u)>0 and _sign(hi,v,u)<0
        while hi-lo > 2*radius:
            mid = (lo+hi)//2
            if _sign(mid,v,u)>0:
                lo = mid
            else:
                hi = mid
    return I(lo, hi)


def _root(v, u):
    # Z_v<0 and Z_u>0 on the full rectangle.
    return I(_point(v.hi,u.lo).lo,_point(v.lo,u.hi).hi)


def quantities(v, u):
    """Intervals for Z, R, Q, B=-R_v=Q_u, P=R_u, M=-Q_v after eliminating Z."""
    v, u = box(v), box(u)
    z = _root(v, u)
    a = z*(z+v-u)-4*C*v*u
    assert a.lo>0
    t = z+F*(v-u)
    w = C*(v+u)*(v+u)
    A = t*t+w
    c, d = z+2*F*v, z-2*F*u
    s = 2*C/(a*a*a)
    E = s*c*(z*z+4*F*v*z+2*F*v*(v+H*u))
    Y = s*d*(z*z-4*F*u*z+2*F*u*(u+H*v))
    T = 2/(z*z*z)+2*F*(t*A+w*(2*z+v-u))/(a*a*a)
    B = s*c*d*H*z-E*Y/T
    P = s*c*c*(z+4*C*v)-E*E/T
    M = s*d*d*(z-4*C*u)-Y*Y/T
    return z, C*c*c/(a*a), C*d*d/(a*a), B, P, M


def _triangle():
    """Derivative estimates on 0<=u<=.56 v, 0<=v<=.232."""
    stack = [(0, int(TOP*U), 0, int(TOP*CAP*U), 0)]
    leaves = 0
    while stack:
        a,b,c,d,depth = stack.pop()
        if c > CAP*b:
            continue
        d = min(d, -(-CAP*b//1))
        v,u = I(a,b),I(c,d)
        _,_,_,B,P,M = quantities(v,u)
        L = BASE-SLOPE*v
        R = BASE-SLOPE*u
        if (min(B.lo,P.lo,(Q(12,100)-B).lo,(P+R-Q(13,100)).lo,
                (M-CAP*B-L).lo,(P+R-B/CAP).lo,
                (Q(15,100)-M).lo,(4*B-P-Q(15,100)).lo)>0):
            leaves += 1
            continue
        assert depth < 26, (a/U,b/U,c/U,d/U)
        if b-a >= d-c:
            k = (a+b)//2
            stack += [(a,k,c,d,depth+1),(k,b,c,d,depth+1)]
        else:
            k = (c+d)//2
            stack += [(a,b,c,k,depth+1),(a,b,k,d,depth+1)]
    return leaves


def upper(v):
    return v*(Q(526,1000)-Q(11,100)*v)


def upper_prime(v):
    return Q(526,1000)-Q(22,100)*v


def _upper_check():
    """The derivative of R(v,U(v))-Q(U(v),U(U(v))) is strictly positive."""
    stack = [(0,int(TOP*U),0)]
    leaves = 0
    while stack:
        a,b,depth = stack.pop()
        v = I(a,b)
        u = upper(v)
        w = upper(u)
        _,_,_,B,P,_ = quantities(v,u)
        _,_,_,J,_,M = quantities(u,w)
        derivative = -B+upper_prime(v)*(P+M-J*upper_prime(u))
        if derivative.lo > 0:
            leaves += 1
            continue
        assert depth < 18, (a/U,b/U)
        k = (a+b)//2
        stack += [(a,k,depth+1),(k,b,depth+1)]
    return leaves


def uniform():
    """Global sign checks, independent of the chain length."""
    v, u = int(TOP*U), 13*U//100
    assert TOP*CAP < Q(13,100)
    assert _sign(ZLO,v,0)>0 and _sign(ZHI,0,u)<0
    assert BASE-SLOPE*TOP > 0
    return _triangle(),_upper_check()


def _suggest(v, length, tail):
    """Tridiagonal Newton proposals without any role in acceptance."""
    f, c = float(F), float(C)

    def data(x,y):
        z = 1.04
        for _ in range(6):
            a = z*(z+x-y)-4*c*x*y
            p = z+f*(x-y)
            w = c*(x+y)**2
            t = 2/z**3+2*f*(p*(p*p+w)+w*(2*z+x-y))/a**3
            z += (1/z**2+f*(p*p+w)/a**2-1)/t
        b, d = z+2*f*x, z-2*f*y
        s = 2*c/a**3
        e = s*b*(z*z+4*f*x*z+2*f*x*(x+(1-2*f)*y))
        g = s*d*(z*z-4*f*y*z+2*f*y*(y+(1-2*f)*x))
        return (c*b*b/a**2, c*d*d/a**2, s*b*d*(1-2*f)*z-e*g/t,
                s*b*b*(z+4*c*x)-e*e/t, s*d*d*(z-4*c*y)-g*g/t)

    x = [v*.51**i for i in range(length+1)]
    for _ in range(5):
        x[-1] = tail*x[-2]
        vals = [data(a,b) for a,b in zip(x,x[1:])]
        d, e = [0.], [0.]
        for left,right in zip(vals, vals[1:]):
            pivot = left[3]+right[4]-left[2]*d[-1]
            e.append((right[1]-left[0]+left[2]*e[-1])/pivot)
            d.append(right[2]/pivot)
        step = tail*e[-1]/(1-tail*d[-1])
        for i in range(length-1,0,-1):
            step = e[i]+d[i]*step
            x[i] += step
    return x[1:-1]


@lru_cache(maxsize=1024)
def _barrier(v, length, side):
    # side=-1 is a lower solution, side=1 is an upper solution.
    assert Q('0.22') <= v <= TOP and 2 <= length <= 20
    tail = 0 if side<0 else CAP
    guess = _suggest(float(v),length,float(tail))
    knots = [box(v)]
    for a in guess:
        knots.append(box(Q(round(a*10**14)+side*1000,10**14)))
    knots.append(tail*knots[-1])
    vals = [quantities(a,b) for a,b in zip(knots,knots[1:])]
    for a,b in zip(knots,knots[1:-1]):
        assert b.lo>0 and (CAP*a-b).lo>0
    for left,right in zip(vals,vals[1:]):
        assert (side*(left[1]-right[2])).lo>0
    return knots


def tail_bounds(v=Q('0.22927'), length=12):
    """Return (g_N(v), Q(v,g_N(v))) intervals for ALL N >= length."""
    assert type(v) is Q
    lo,hi = (_barrier(v,length,sign) for sign in (-1,1))
    u = I(lo[1].lo,hi[1].hi)
    # Q increases in its second argument.
    return u,I(quantities(v,lo[1])[2].lo, quantities(v,hi[1])[2].hi)


def _slope(lo,hi,length):
    left = _barrier(lo,length,-1)
    right = _barrier(hi,length,1)
    x = [I(a.lo,b.hi) for a,b in zip(left,right)]
    data = [quantities(a,b) for a,b in zip(x,x[1:])]
    derivative = I(0,int(CAP*U))
    for i in range(length-2,-1,-1):
        B, P = data[i][3:5]
        J, M = data[i+1][3], data[i+1][5]
        derivative = B/(P+M-J*derivative)
    return derivative, -data[0][5]+data[0][3]*derivative


def tail_derivative(lo=Q('0.228'),hi=Q('0.231'),length=12,parts=32):
    """Return intervals for g_N' and dQ(v,g_N(v))/dv, ALL N >= length."""
    assert type(lo) is type(hi) is Q and lo<=hi
    assert type(parts) is int and parts>0
    dx = (hi-lo)/parts
    values = [_slope(lo+j*dx,lo+(j+1)*dx,length) for j in range(parts)]
    return tuple(I(min(x.lo for x in val),max(x.hi for x in val)) for val in zip(*values))


def tail_q(v, length=12, parts=32):
    """Enclose Q(v,g_N(v)) for Fraction, interval, or first-order AD v."""
    a = v.v if isinstance(v,AD) else box(v)
    lo,hi = Q(a.lo,U),Q(a.hi,U)
    if isinstance(v,AD):
        slope = tail_derivative(lo,hi,length,parts)[1]
        return AD(tail_q(a,length,parts), [slope*d for d in v.d])
    # The composed function is strictly decreasing throughout the range.
    return I(tail_bounds(hi,length)[1].lo, tail_bounds(lo,length)[1].hi)


def main():
    if not __debug__:
        raise SystemExit('Keep assertions enabled.')
    print('uniform certificate, leaves', uniform(), flush=True)
    values = (*tail_bounds(), *tail_derivative())
    endpoints = [('0.1138325049','0.1138325609'),('0.0564209637','0.0564209683'),
                 ('0.4709','0.4723'),('-0.05243','-0.05209')]
    for name,x,(a,b) in zip(('g','Q','dg','dQ'),values,endpoints):
        assert Q(a)*U < x.lo <= x.hi < Q(b)*U
        print(name, 'in', a, b)
    v = I(228*U//1000,231*U//1000)
    q = tail_q(AD(v,[box(1)]))
    assert q.d[0].lo == values[-1].lo and q.d[0].hi == values[-1].hi
    assert 5633*U < 100000*q.v.lo and 100000*q.v.hi < 5649*U
    print('PASS: all chain lengths N >= 12')


if __name__=='__main__':
    main()
