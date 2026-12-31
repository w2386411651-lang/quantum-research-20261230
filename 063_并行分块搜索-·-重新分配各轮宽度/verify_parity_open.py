"""A rational neighbourhood certificate for capacity-parity-open.md.

Run python -B verify_parity_open.py. Standard library and local verify_wide.py,
verify_terminal_pair.py. No numerical root finder, floating-point test or network.
"""
from fractions import Fraction as Q
from functools import lru_cache
from verify_wide import I, U, box, AD, inverse, dot
from verify_terminal_pair import total, seg

RHO0 = Q(13, 12)
EPS = Q(1, 10000)
F0 = RHO0 - 1
FL, FH = F0 - EPS, F0 + EPS
F = seg(FL, FH)
RHO = 1 + F
TOP, CAP = Q('.232'), Q('.56')
ZLO, ZHI = 102*U//100, 106*U//100


def shape():
    """Uniform bounds for merging, concentration and the derivative in z."""
    assert 0 < FL < FH < Q(1, 11)
    # Bounds for sector parameters of the prefix, including the v -> 0 limit.
    zl, t = Q('1.02'), 1-CAP
    a = zl + t*TOP
    assert TOP/zl < Q('.28') and 4*CAP*TOP**2/(zl*a) < Q('.12')
    assert 4*CAP*TOP/(t*a) < Q('1.06')
    # Last-step parameter box. Strict interval bounds from the four endpoints.
    zl, zh = Q('1.02900'), Q('1.02916')
    ul, uh = Q('.22918'), Q('.22935')
    vl, vh = Q('.51123'), Q('.51140')
    al, ah = zl+vl-uh, zh+vh-ul
    dl, dh = (vl-uh)/zh, (vh-ul)/zl
    wl, wh = 4*ul*vl/(zh*ah), 4*uh*vh/(zl*al)
    assert 0 < dl <= dh < Q('.28')
    assert 0 < wl <= wh < Q('.36') and wh/dl < Q('1.30')
    C = 1+FH
    assert 1-Q('.36')*(1+Q('.28')) > 0
    assert Q('1.30')*C*(1+Q('.28'))/Q('.91') < 2
    assert 1-Q('1.30')*FH-Q('.36')*(2*C/3)**2/2 > 0
    assert 1-Q('1.18')*C/2-FH*Q('2.06')/Q('.91') > 0
    # Psi_z' as a rational function of p=C^2/4-z.
    def halves(lo,hi):
        mid = (lo+hi)/2
        return (lo,mid),(mid,hi)
    for D in halves(dl,dh):
        for V in halves(wl,wh):
            psi(D,V,al,ah)
    assert Q(11,10**9)*576 < Q('.0037')*Q('.001825')
    assert Q(22,10**9)*576 > Q('.00625')*Q('.001965')


def psi(D,V,al,ah):
    dl,dh = D
    wl,wh = V
    d, w, C = seg(dl, dh), seg(wl, wh), RHO
    p = C*C/4 - seg(0, Q(1,576))
    A = 2*d-(3*C-2+d*C)*w-C*(C-1)*(C-1)*w*w
    B = w*((1+(2-C)*d)*C*w-2*d)
    J = w*w*(2*d-(1+d)*(2-C)*w)
    xlo, xhi = (1+FL)/2-Q(1,24), (1+FH)/2+Q(1,24)
    assert 0 < xlo < xhi < 1
    y = min(xlo*(1-xlo), xhi*(1-xhi))
    den = seg(al*(1-wh/4)**4, ah*(1-wl*y)**4)
    deriv = (A+2*p*B+p*p*J)/den
    assert -Q('.00625')*U < deriv.lo <= deriv.hi < -Q('.0037')*U


def sign(z, i, j, f):
    """Sign of X(z/U, i/U, j/U)-1 for fractional block f=l/d."""
    l, d = f.numerator, f.denominator
    a = d*d*z*(z+i-j)-4*l*(d-l)*i*j
    b = (d*z+l*(i-j))**2 + l*(d-l)*(i+j)**2
    return (U*U-z*z)*a*a + l*d*b*z*z*U*U


@lru_cache(maxsize=8192)
def root(i, j, f):
    assert 0 <= i <= TOP*U and 0 <= j <= Q('.13')*U
    lo, hi = ZLO, ZHI
    assert sign(lo,i,j,f)>0 and sign(hi,i,j,f)<0
    while hi-lo > U//10**15:
        z = (lo+hi)//2
        if sign(z,i,j,f) > 0:
            lo = z
        else:
            hi = z
    return lo, hi


def data(v, u, central=False):
    """R,Q,B,P,M,R_f,Q_f after solving X=1 for Z."""
    v, u = box(v), box(u)
    l, h = (F0, F0) if central else (FL, FH)
    f = seg(l, h)
    z = I(root(v.hi, u.lo, l)[0], root(v.lo, u.hi, h)[1])
    c, d = f*(1-f), 1-2*f
    A, t = z*(z+v-u)-4*c*v*u, z+f*(v-u)
    assert A.lo > 0
    w = c*(v+u)*(v+u)
    H = t*t+w
    a,b = z+2*f*v,z-2*f*u
    s = 2*c/(A*A*A)
    E = s*a*(z*z+4*f*v*z+2*f*v*(v+d*u))
    Y = s*b*(z*z-4*f*u*z+2*f*u*(u+d*v))
    T = 2/(z*z*z)+2*f*(t*H+w*(2*z+v-u))/(A*A*A)
    assert min(a.lo,b.lo,E.lo,Y.lo,T.lo) > 0
    B = s*a*b*d*z-E*Y/T
    P = s*a*a*(z+4*c*v)-E*E/T
    M = s*b*b*(z-4*c*u)-Y*Y/T
    R, Qout = c*a*a/(A*A), c*b*b/(A*A)
    Hf = 2*t*(v-u)+d*(v+u)*(v+u)
    zf = ((H+f*Hf)/(A*A)+8*f*H*d*u*v/(A*A*A))/T
    rf = (d*a*a+4*c*v*a)/(A*A)+8*d*u*v*R/A-E*zf
    qf = (d*b*b-4*c*u*b)/(A*A)+8*d*u*v*Qout/A-Y*zf
    return R, Qout, B, P, M, rf, qf


def triangle():
    """Uniform recurrence estimates, with a linear barrier u=.56 v."""
    assert TOP*CAP < Q('.13')
    assert sign(ZLO,int(TOP*U),0,FL) > 0
    assert sign(ZHI,0,13*U//100,FH) < 0
    stack = [(0,int(TOP*U),0,int(TOP*CAP*U),0)]
    leaves = 0
    while stack:
        a,b,c,d,depth = stack.pop()
        if c > CAP*b:
            continue
        d = min(d,-(-CAP*b//1))
        v,u = I(a,b), I(c,d)
        B,P,M,Rf,Qf = data(v,u)[2:]
        Lv, Lu = Q('.063')-Q('.155')*v, Q('.063')-Q('.155')*u
        if min(2*U-Rf.absmax(),2*U-Qf.absmax(),B.lo,P.lo,(Q('.12')-B).lo,(P+Lu-Q('.13')).lo,
               (M-CAP*B-Lv).lo,(P+Lu-B/CAP).lo,(Q('.15')-M).lo)>0:
            leaves += 1
            continue
        assert depth < 24
        if b-a >= d-c:
            k = (a+b)//2
            stack.extend([(a,k,c,d,depth+1),(k,b,c,d,depth+1)])
        else:
            k = (c+d)//2
            stack.extend([(a,b,c,k,depth+1),(a,b,k,d,depth+1)])
    return leaves


def barrier(side, central=False):
    """Rational knots suggested by the central recurrence, padded on both sides."""
    lower = [113832505,57969175,29888046,15505985,8069831,4205848,
             2192144,1139730,586270,289246,118684]
    upper = [113832561,57969308,29888313,15506503,8070825,4207753,
             2195793,1146719,599652,314869,167743]
    knots = [Q('.22927')]
    for i,x in enumerate(lower if side<0 else upper):
        knots.append((x+side*(1000 if central else 200000)*Q(3,4)**i)/10**9)
    knots.append(knots[-1]*(0 if side<0 else CAP))
    for a,b in zip(knots,knots[1:]):
        assert 0 <= b <= CAP*a
    base = [data(a,b,True) for a,b in zip(knots,knots[1:])]
    tube = [data(a,b) for a,b in zip(knots,knots[1:])]
    for i in range(11):
        g = base[i][0]-base[i+1][1]
        dg = tube[i][5]-tube[i+1][6]
        assert (side*g).lo > (0 if central else EPS*dg.absmax()), (i,side,g.midpoint(),dg.midpoint())
    # Q_u > 0. At the central ratio we need only the value in the first step.
    return base[0][1] if central else knots


def previous():
    a,b = (barrier(side) for side in (-1,1))
    chain = [seg(x,y) for x,y in zip(a,b)]
    coeff = [data(x,y) for x,y in zip(chain,chain[1:])]
    e,d = seg(0,CAP),seg(-400,400)
    for i in range(10,-1,-1):
        B,P = coeff[i][2:4]
        J,_,M,_,g = coeff[i+1][2:]
        Rf = coeff[i][5]
        D = P+M-J*e
        assert D.lo>0
        e,d = B/D,(g-Rf+J*d)/D
    return coeff[0][6]+coeff[0][2]*d


def equations(Y,s,prev,f):
    z,u,v,t = Y
    E = total([1,f],z,u,v)
    H = (1+f)/2
    D = total([H+s,H-s],z,u,v)
    _,X,R,Qout = [a+t*(b-a) for a,b in zip(E,D)]
    return [D[0]-E[0], X-1, R-prev, Qout-1+1/(4*v*v)]


def derivative(Y,s,at_center=False):
    """Only the derivative of the prefix value enters these columns."""
    z,u,v,t,x,y = [AD(a,[box(int(k==i)) for k in range(6)])
                    for i,a in enumerate([*Y,s,F])]
    # |P_{N,f}| < 2 + .12*400 globally. Use the sharper bound at u=.22927.
    if at_center:
        assert Y[1].lo == Y[1].hi == 22927*U//100000
    df = seg('.47','.55') if at_center else seg(-50,50)
    prev = AD(box(0), [box(0), seg('-.15',0), box(0), box(0), box(0), df])
    A = equations([z,u,v,t],x,prev,y)
    return [a.d[:4] for a in A], [a.d[4] for a in A], [a.d[5] for a in A]


def terminal(parts=32):
    prev = seg('.05642088','.05642105')
    assert prev.lo <= barrier(-1,True).lo and barrier(1,True).hi <= prev.hi
    bound = previous()
    assert Q('.47')*U < bound.lo <= bound.hi < Q('.55')*U
    center = [box(Q(x)) for x in ('1.029080','.229270','.511315','.001895')]
    radius = 70*U//10**6
    Y = [x+I(-radius,radius) for x in center]
    for x,a,b in zip(Y,['1.02900','.22918','.51123','.001825'],
                       ['1.02916','.22935','.51140','.001965']):
        y = seg(a,b)
        assert y.lo <= x.lo <= x.hi <= y.hi
    assert Y[1].hi < TOP*U
    slopes = corrections = 0
    for i in range(parts):
        s = seg(Q(i,24*parts), Q(i+1,24*parts))
        J,_,_ = derivative(Y,s)
        M = inverse(J)
        slope = max(sum((int(i==j)-dot(row,col)).absmax()
                        for j,col in enumerate(zip(*J))) for i,row in enumerate(M))
        h = box(Q(2*i+1,48*parts))
        _,g,k = derivative(center,s,True)
        residual = equations(center,h,prev,F0)
        corr = max((dot(row,residual)+dot(row,g)*(s-h)+dot(row,k)*seg(-EPS,EPS)).absmax()
                   for row in M)
        slopes = max(slopes,slope)
        corrections = max(corrections,corr)
    assert 1000*slopes < 116*U and 1000*corrections < 533*radius
    return slopes, corrections, radius


def direct_derivatives():
    """Independent consistency check using the original one-step expressions."""
    for a,b in [(0,0),(100,40),(200,100),(230,125)]:
        r, q, B, P, M, rf, qf = data(Q(a,1000),Q(b,1000))
        i,j = a*U//1000, b*U//1000
        values = [I(root(i,j,FL)[0],root(i,j,FH)[1]),box(Q(a,1000)),box(Q(b,1000)),F]
        z,v,u,f = [AD(x,[box(int(k==j)) for k in range(4)])
                   for j,x in enumerate(values)]
        _,X,R,Qout = total([1,f],z,u,v)
        assert X.d[0].hi < 0
        def eliminated(w,k):
            return w.d[k]-w.d[0]*X.d[k]/X.d[0]
        for x,y in [(r,R.v),(q,Qout.v),(-B,eliminated(R,1)),
                    (P,eliminated(R,2)),(rf,eliminated(R,3)),
                    (-M,eliminated(Qout,1)),(B,eliminated(Qout,2)),
                    (qf,eliminated(Qout,3))]:
            assert x.lo <= y.hi and y.lo <= x.hi


def examples():
    for k in (70,71):
        for sign in (-1,1):
            a,b = 13*k+sign, 12*k+sign
            assert Q(a,b).denominator == b and abs(Q(a,b)-RHO0) < EPS
            assert a%2 == int(k==70)
    assert all((13*n)%12 not in (1,11) for n in range(834,839))
    gap = Q(11,10**9)*Q(12,839)**2/9
    j,K = 80,10**21
    assert 10**4*j*j <= K
    cost = Q(420*j**3,K)+Q('.22272')*j*CAP**(j-2)
    assert gap > Q('2.5e-13') and cost < Q('2.16e-13')


def main():
    if not __debug__:
        raise SystemExit('Keep assertions enabled.')
    shape()
    direct_derivatives()
    leaves = triangle()
    terminal()
    examples()
    print('PASS |rho-13/12| <= 1/10000; prefix leaves:', leaves)
    print('PASS all J>=13; 32 terminal intervals; norm < .116; correction < .533 r')
    print('PASS examples, including rho=909/839, q=2 versus q=3, K>=10^21')


if __name__ == '__main__':
    main()
