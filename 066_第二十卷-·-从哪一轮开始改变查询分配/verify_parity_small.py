"""Finite-terminal parity at 13/12. See capacity-parity-small.md."""
from fractions import Fraction as Q
from verify_wide import AD, I, U, box, dot, inverse
from verify_terminal_pair import seg, total, sqrtI, f, rho
from verify_terminal_grid import equations, derive
from verify_terminal_recurrence import (
    _suggest, quantities, uniform, CAP, tail_bounds, tail_derivative
)

# Coordinates times 10^8. Entry N=8 covers all lengths N>=8.
CENTERS = (
    (102708073, 18885372, 51062563),
    (102883665, 22612715, 51118972),
    (102904912, 22925619, 51128854, 123372),
    (102907184, 22926290, 51130789, 171589),
    (102907796, 22926470, 51131310, 184570),
    (102907962, 22926519, 51131452, 188099),
    (102908007, 22926533, 51131490, 189060),
    (102908024, 22926537, 51131505, 189419),
)


def barrier(v,N,side):
    """Finite N only: both comparison chains have last knot exactly 0."""
    guess = [] if N==1 else _suggest(float(v),N,0.)
    knots = [box(v)]
    knots += [box(Q(round(x*10**14)+side*1000,10**14)) for x in guess]
    knots.append(box(0))
    assert len(knots)==N+1 and 0<v<=Q('.232')
    for a,b in zip(knots,knots[1:-1]):
        assert b.lo>0 and (CAP*a-b).lo>0
    data = [quantities(a,b) for a,b in zip(knots,knots[1:])]
    for x,y in zip(data,data[1:]):
        assert (side*(x[1]-y[2])).lo>0
    return knots


def prefix(x,radius,N):
    """Value at the center and derivative on the whole u interval."""
    assert x.lo==x.hi
    mid = Q(x.lo,U)
    lo,hi = Q(x.lo-radius,U), Q(x.hi+radius,U)
    if N==8:
        return tail_bounds(mid,N)[1],tail_derivative(lo,hi,N,1)[1]
    left,right = [barrier(mid,N,side) for side in (-1,1)]
    value = quantities(x,I(left[1].lo,right[1].hi))[2]
    left,right = barrier(lo,N,-1),barrier(hi,N,1)
    points = [I(a.lo,b.hi) for a,b in zip(left,right)]
    data = [quantities(a,b) for a,b in zip(points,points[1:])]
    slope = box(0)
    for i in range(N-2,-1,-1):
        B,P = data[i][3:5]
        J,M = data[i+1][3],data[i+1][5]
        slope = B/(P+M-J*slope)
    return value,-data[0][5]+data[0][3]*slope


def derivative(Y):
    Z,u,v,tau = Y
    a = Z+v-u
    d = (v-u)/Z
    w = 4*u*v/(Z*a)
    M = a*total([1,f],Z,u,v)[0]
    p = seg(Q(7,24),Q(169,576))
    D = I((1-w/4).lo,(1-35*w/144).hi)
    return tau*w*(2*d-w*M)*(p-f)/(a*D*D*576)


# Outward bounds times 100 for the scaled derivative -10^9 dU/dchi.
DERIVATIVE = ((1040,1090),(1452,1510),(1563,1623),(1594,1654),
              (1602,1662),(1605,1665))


def certificate(N,show=True):
    """N=1,...,7 are finite prefixes, N=8 verifies all prefix lengths >=8."""
    parts = 16
    center = [box(Q(k,10**8)) for k in CENTERS[N-1]]
    mixed = N>=3
    radius = (16*U//10**6 if mixed else U//10**7)
    Y = [x+I(-radius,radius) for x in center]
    if not mixed:
        center.append(box(0))
        Y.append(box(0))
        parts = 1
    value,slope = prefix(center[1],radius,N)
    contraction = correction = 0
    for i in range(parts):
        s = seg(Q(i,24*parts),Q(i+1,24*parts)) if mixed else box(0)
        h = box(s.midpoint())
        J,_ = derive(Y,s,slope)
        residual = equations(center,h,value)
        if mixed:
            _,g = derive(center,s,slope)
        else:
            J = [row[:3] for row in J[1:]]
            residual = residual[1:]
            g = [box(0)]*3
        M = inverse(J)
        contraction = max(contraction,max(sum((int(i==j)-dot(row,col)).absmax()
                          for j,col in enumerate(zip(*J))) for i,row in enumerate(M)))
        correction = max(correction,max((dot(row,residual)+dot(row,g)*(s-h)).absmax()
                         for row in M))
    assert 25*contraction<U and 4*correction<3*radius
    Z,u,v,tau = Y
    assert U<Z.lo and 0<u.lo<u.hi<232*U//1000 and 2*v.lo>U
    a = Z+v-u
    d = (v-u)/Z
    w = 4*u*v/(Z*a)
    k = w/d
    assert 0<d.lo<=d.hi<32*U//100
    assert 0<w.lo<=w.hi<36*U//100 and k.hi<13*U//10
    assert (k*rho*(1+d)).hi<182*U//100
    assert 0<=tau.lo<=tau.hi<2*U//1000
    E = total([1,f],Z,u,v)
    if mixed:
        assert 0<tau.lo
        s = seg(0,Q(1,24))
        F = total([rho/2+s,rho/2-s],Z,u,v)
        assert (F[2]-E[2]).lo>6*U//10
        deriv = derivative(Y)
        lo,hi = DERIVATIVE[N-3]
        assert lo*U<deriv.lo*10**11<=deriv.hi*10**11<hi*U
    else:
        gap = E[0]-total([rho/2,rho/2],Z,u,v)[0]
        assert gap.lo>(29 if N==1 else 2)*U//1000
    if show:
        print('prefix',N if N<8 else '8+', 'contraction',contraction/U,
              'center shift / radius',correction/radius)


def short_system(Y,J,s):
    Z,vs = Y[:J],Y[J:2*J]
    gap = []
    score = vs[-1]+1/(4*vs[-1])-2*J*sqrtI(rho)
    u = 0
    for i,(a,v) in enumerate(zip(Z,vs)):
        step = total([1,f],a,u,v)
        if len(Y)>2*J and i==J-1:
            alt = total([rho/2+s,rho/2-s],a,u,v)
            gap.append(step[0]-alt[0])
            step = [x+Y[-1]*(y-x) for x,y in zip(step,alt)]
        phi,X,R,Qout = step
        gap.append(X-1)
        if i:gap.append(R-prev)
        score += a+phi
        u,prev = v,Qout
    gap.append(Qout-1+1/(4*u*u))
    return gap,score

def short_deriv(Y,J,s):
    args = [AD(a,[box(int(i==k)) for k in range(len(Y))]) for i,a in enumerate(Y)]
    return [row.d for row in short_system(args,J,s)[0]]

def narrow(J,s):
    N = J-1
    z,u,v,*tail = [box(Q(x,10**8)) for x in CENTERS[N-1]]
    inter = barrier(u.midpoint(),N,1)
    zs = [quantities(a,b)[0] for a,b in zip(inter,inter[1:])]
    y = zs[::-1]+[z]+inter[-2::-1]+[v]+tail
    for _ in range(3):
        gap,_ = short_system(y,J,s)
        M = inverse(short_deriv(y,J,s))
        y = [box((a-dot(row,gap)).midpoint()) for a,row in zip(y,M)]
    radius = U//10**21
    Y = [x+I(-radius,radius) for x in y]
    D = short_deriv(Y,J,s)
    M = inverse(D)
    slope = max(sum((int(i==j)-dot(row,col)).absmax()
                  for j,col in enumerate(zip(*D))) for i,row in enumerate(M))
    res = short_system(y,J,s)[0]
    corr = max(dot(row,res).absmax() for row in M)
    assert slope*4<U and 4*corr<radius,(slope/U,corr/radius)
    assert all((seg('1.02','1.06').lo<z0.lo and z0.hi<seg('1.02','1.06').hi)
               for z0 in Y[:N])
    pre = [box(0)]+Y[J:J+N]
    for x,w in zip(pre,pre[1:]):
        assert w.lo>0 and w.hi<U*232//1000 and (CAP*w-x).lo>0
    last = [Y[N],Y[J+N-1],Y[J+N]]+Y[2*J:]
    for x,b in zip(last,CENTERS[N-1]):
        assert abs(Q(x.hi,U)-Q(b,10**8))<(Q('0.000016') if tail else Q('0.0000001'))
        assert abs(Q(x.lo,U)-Q(b,10**8))<(Q('0.000016') if tail else Q('0.0000001'))
    score = short_system(Y,J,s)[1]
    return score

def main():
    if not __debug__:
        raise SystemExit('Keep assertions enabled.')
    assert 1-Q('1.30')*Q(4,9)-Q('.36')*Q(13,18)**2>Q(1,5)
    assert Q('.12')*Q('.232')==Q('.02784')
    print('prefix assumptions, leaves',uniform())
    for N in range(1,9):
        certificate(N)
    scores = {}
    for J,s,target in ((2,0,97266322002385686),
                       (3,0,97196727867338774),
                       (4,0,97178789669014701),
                       (4,Q(1,24),97178788603540319)):
        value = narrow(J,s)
        scores[J,s] = value
        assert target*U<value.lo*10**17<=value.hi*10**17<(target+1)*U
        print('J',J,'s',s,'score truncated at 17 places',value.digits(17))
    gap = scores[4,0]-scores[4,Q(1,24)]
    lower,upper = Q(1065474381,10**17),Q(1065474383,10**17)
    assert lower*U<gap.lo<=gap.hi<upper*U
    K = 420469987819
    assert K>(4*100)**2 and 70*4**3<lower*K
    print('PASS: first parity effect J=4, all lengths and all grids')


if __name__ == '__main__':
    main()

