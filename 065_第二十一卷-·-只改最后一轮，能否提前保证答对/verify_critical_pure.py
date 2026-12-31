"""Exact monotonicity and root certificates for capacity-critical-pure.md.

Run python -B verify_critical_pure.py. Only the Python standard library
and the sibling verifiers are used. Decimal generates proposals only.
"""
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from functools import lru_cache

from verify_wide import I, U, box, AD
from verify_band_pure import Poly, positive, polys, seg, sign

FL, FH = Q('.079'), Q('.100')
VL, VH = Q('.509'), Q('.514')
UL, UH = Q('.17'), Q('.26')
CAP = Q('.56')


def z_derivatives(e,q,T,zf):
    return [-q/T,e/T,zf]


def normalization_identity():
    # Z=1 by homogeneity. Differentiate the numerator and denominator of X.
    x,y,f = (Poly({k:1}) for k in [(1,0,0),(0,1,0),(0,0,1)])
    def derivative(p,i):
        terms={}
        for k,w in p.items():
            if k[i]:
                key=list(k)
                key[i]-=1
                terms[tuple(key)]=w*k[i]
        return Poly(terms)
    c,d=f*(1-f),1-2*f
    A=1+x-y-4*c*x*y
    t=1+f*(x-y)
    W=c*(x+y)**2
    H=t*t+W
    m=A*A+f*H
    xv,xu,xf=[A*derivative(m,i)-2*m*derivative(A,i) for i in range(3)]
    e=2*c*(1+2*f*x)*(1+4*f*x+2*f*x*(x+d*y))
    q=2*c*(1-2*f*y)*(1-4*f*y+2*f*y*(y+d*x))
    T=2*A**3+2*f*(t*H+W*(2+x-y))
    assert xv==-q and xu==e and 2*m*A+x*xv+y*xu==T
    assert xf==A*(H+f*(2*t*(x-y)+d*(x+y)**2))+8*d*x*y*f*H
    assert z_derivatives(Q(3),Q(7),Q(2),Q(5))==[Q(-7,2),Q(3,2),Q(5)]
    print("PASS: normalization gradient in three independent variables")


def prefix():
    x,r,f = (Poly({k:1}) for k in [(1,0,0),(0,1,0),(0,0,1)])
    y = x*r
    A,H,D,B,P,M = polys(x,y,f)
    c,d = f*(1-f),1-2*f
    a,b = 1+2*f*x,1-2*f*y
    e = 1+4*f*x+2*f*x*(x+d*y)
    q = 1-4*f*y+2*f*y*(y+d*x)
    t = 1+f*(x-y)
    T = A**3+f*(t*H+c*(x+y)**2*(2+x-y))
    Hf = 2*t*(x-y)+d*(x+y)**2
    J = A*(H+f*Hf)+8*d*x*y*f*H
    # logarithmic f-derivatives offset by their common origin value.
    Lr = (1+f)*(4*x*A*T+8*d*x*y*a*T-e*J)+a*A*T
    Lq = (1+f)*(-4*y*A*T+8*d*x*y*b*T-q*J)+b*A*T
    Dr,Dq = (1+f)*a*A*T,(1+f)*b*A*T
    def divx(p):
        assert all(i>=1 for i,j,k in p)
        return Poly({(i-1,j,k):v for (i,j,k),v in p.items()})
    # lower and upper bounds for Z^3: lo/(2A^2), hi/8.
    lo,hi = 2*A*A+3*f*H,(2+f)**3
    tests = [divx(A*A-H),B,P,M,
             114*D*lo-2000*A*A*B,
             8000*(25*M-14*B)-25*D*hi*(63-155*x),
             4000*A*A*(14*P-25*B)+14*D*lo*(126-155*y*(2+f)),
             16000*P-D*hi*(134+155*y*(2+f)),
             82*(A*A+f*H)-1000*c*a*a,
             divx(Lr)-4*Dr,25*Dr-4*divx(Lr),
             2*divx(Lq)+3*Dq,5*Dq-2*divx(Lq)]
    ranges = [(0,UH),(0,CAP),(FL,FH)]
    counts = [positive(p,ranges) for p in tests]
    counts.append(positive(125*D*lo-2000*A*A*M,[(Q('.16'),UH)]+ranges[1:]))
    print('Positive coefficients:',counts,'total:',sum(counts))


@lru_cache(maxsize=10000)
def root(v,u,f):
    assert (v*U)%1 == (u*U)%1 == 0
    i,j = int(v*U),int(u*U)
    lo,hi = U,105*U//100
    assert sign(lo,i,j,f)>0>sign(hi,i,j,f),(v,u,f)
    while hi-lo>U//10**35:
        mid = (lo+hi)//2
        if sign(mid,i,j,f)>0:
            lo = mid
        else:
            hi = mid
    return lo,hi


def rectangle(vl,vh,ul,uh,fl,fh):
    return I(root(vh,ul,fl)[0],root(vl,uh,fh)[1])


def rq(v,u,f,z):
    c = f*(1-f)
    A = z*(z+v-u)-4*c*v*u
    a,b = z+2*f*v,z-2*f*u
    return c*a*a/(A*A),c*b*b/(A*A)


def gap(v,u,f,z):
    h = (1+f)/2
    w = 4*v*u/(z*(z+v-u))
    r = 4*v*u/(z*(v-u))
    C = 1-r*(h+f)-w*f*h*(1-r)
    return (1-f)*(1-f)*(v-u)*C/(2*z*(z+v-u)*(1-w*f*(1-f))*(1-w*h*(1-h))),C


def check_box(vl,vh,ul,uh,fl,fh):
    z = rectangle(vl,vh,ul,uh,fl,fh)
    v,u,f = seg(vl,vh),seg(ul,uh),seg(fl,fh)
    c,d = f*(1-f),1-2*f
    A = z*(z+v-u)-4*c*v*u
    t = z+f*(v-u)
    w = c*(u+v)*(u+v)
    H = t*t+w
    a,b = z+2*f*v,z-2*f*u
    s = 2*c/(A*A*A)
    e = s*a*(z*z+4*f*v*z+2*f*v*(v+d*u))
    q = s*b*(z*z-4*f*u*z+2*f*u*(u+d*v))
    T = 2/(z*z*z)+2*f*(t*H+w*(2*z+v-u))/(A*A*A)
    B = s*a*b*d*z-e*q/T
    P = s*a*a*(z+4*c*v)-e*e/T
    M = s*b*b*(z-4*c*u)-q*q/T
    Hf = 2*t*(v-u)+d*(v+u)*(v+u)
    zf = ((H+f*Hf)/(A*A)+8*f*H*d*u*v/(A*A*A))/T
    R,O = rq(v,u,f,z)
    logR = 4*v/a+8*d*u*v/A-2*(z*z+4*f*v*z+2*f*v*(v+d*u))*zf/(a*A)+1/(1+f)
    Qf = (d*b*b-4*c*u*b)/(A*A)+8*d*u*v*O/A-q*zf
    Vu,Vf = B/(M+1/(2*v*v*v)),Qf/(M+1/(2*v*v*v))
    lower = P-B*Vu+Q('.063')-Q('.155')*u
    upper = P-B*Vu+Q('.125')
    kmin = (R*(logR-5*u/2)-B*Vf)/upper
    kmax = (R*(logR+3*u/2)-B*Vf+Q('.114')*9*u)/lower
    v1,u1,f1 = (AD(vv,[box(int(i==j)) for j in range(3)]) for i,vv in enumerate([v,u,f]))
    z1 = AD(z,z_derivatives(e,q,T,zf))
    g,cs = gap(v1,u1,f1,z1)
    gv,gu,gf = g.d
    cv,cu,cf = cs.d
    gr = -(gu+gv*Vu)
    cr = -(cu+cv*Vu)
    return [P,M,B,Q('.1')-B,lower-Q('.09'),
            kmin-Q('.425'),5-kmax,Vf-Vu*kmax,
            gr-Q('.6'),Q('.95')-gr,
            cr-5,11-cr,
            gf+gv*Vf+gr*Q('.425')-Q('.002'),cf+cv*Vf+cr*Q('.425')-Q('.4'),
            1-gv,1+gv,1+gu,1-gu,Q('.2')-Vf,Q('.03')-Vu]


def split(a,b,n):
    for i in range(n):
        yield a+(b-a)*i/n,a+(b-a)*(i+1)/n


def terminal():
    assert Q('.114')*CAP*9+Q('.082')*(Q('6.25')+Q('1.5')*CAP)<Q('.13')*9
    assert UL/Q('1.05')>Q('.16')
    assert 4*CAP*UH*UH<Q('.16') and 4*CAP*UH/(1-CAP)<Q('1.33')
    assert 1-Q('1.33')*Q('.65')-Q('.16')*FH*Q('.55')>0
    assert 4*VH*UH/(1+VL-UH)<Q('.43')
    assert 1-2*FH/(1+FH)-Q('.43')*(2*(1+FH)/3)**2/2>0
    f = Poly({(0,0,1):1})
    # rho (1-w*f*h) < 1.78 (h+f-w*f*h) at w=.43.
    assert positive(178*(100*(1+3*f)-43*f*(1+f))-100*(1+f)*(200-43*f*(1+f)),
                    [(0,1),(0,1),(FL,FH)]) == 4
    assert Q('1.78')<2*(1-Q('.43')/4)
    count = 0
    for fl,fh in split(FL,FH,64):
        def data(v,u):
            return rq(v,u,seg(fl,fh),rectangle(v,v,u,u,fl,fh))
        gaps = (data(VL,UL)[1]-1+1/(4*VL*VL),1-1/(4*VH*VH)-data(VH,UH)[1],
                data(UL,0)[1]-data(VL,UL)[0],data(VH,UH)[0]-data(UH,CAP*UH)[1])
        assert min(t.lo for t in gaps)>U//10**6,(fl,fh)
    for vl,vh in split(VL,VH,1):
        for ul,uh in split(UL,UH,24):
            for fl,fh in split(FL,FH,8):
                gaps = check_box(vl,vh,ul,uh,fl,fh)
                assert min(t.lo for t in gaps)>0,(ul,fl)
                count += 1
    print('Terminal boxes:',count)


# Nonrigorous centre generation. No derivative or arithmetic from this
# Decimal block is used by the proof except for its proposed rational knots.
def proposed_step(v,u,f):
    z = (1+f).sqrt()
    c,d = f*(1-f),1-2*f
    for _ in range(7):
        A = z*(z+v-u)-4*c*v*u
        t = z+f*(v-u)
        w = c*(v+u)**2
        H = t*t+w
        T = 2/z**3+2*f*(t*H+w*(2*z+v-u))/A**3
        z += (1/z**2+f*H/A**2-1)/T
    a,b = z+2*f*v,z-2*f*u
    s = 2*c/A**3
    e = s*a*(z*z+4*f*v*z+2*f*v*(v+d*u))
    q = s*b*(z*z-4*f*u*z+2*f*u*(u+d*v))
    B = s*a*b*d*z-e*q/T
    P = s*a*a*(z+4*c*v)-e*e/T
    M = s*b*b*(z-4*c*u)-q*q/T
    R,O = rq(v,u,f,z)
    return R,O,B,P,M,z


def newton(n,f):
    xs = [Decimal(0)]+[Decimal('.227')*Decimal('.50')**i for i in reversed(range(n))]
    xs += [Decimal('.512')]
    for _ in range(10):
        coeff = [proposed_step(v,u,f) for u,v in zip(xs,xs[1:])]
        dd,rr = [],[]
        for i,(_,O,B,_,M,_) in enumerate(coeff):
            if i<n:
                R1,_,_,P1,_,_ = coeff[i+1]
                diag,rhs = M+P1,O-R1
            else:
                v = xs[-1]
                diag,rhs = M+1/(2*v**3),O-1+1/(4*v*v)
            if i:
                diag -= B*B/dd[-1]
                rhs += B*rr[-1]/dd[-1]
            dd.append(diag)
            rr.append(rhs)
        inc = Decimal(0)
        norm = Decimal(0)
        for i in reversed(range(n+1)):
            inc = (rr[i]+(coeff[i+1][2]*inc if i<n else 0))/dd[i]
            norm = max(norm,abs(inc))
            xs[i+1] += inc
        if norm<Decimal('1e-42'):
            break
    return xs


def certify(n,f,infinite=False):
    assert FL<=f<=FH and n>=1
    with localcontext() as ctx:
        ctx.prec = 64
        proposed = newton(n,Decimal(f.numerator)/Decimal(f.denominator))
        xs = [Q(round(t*10**35),10**35) for t in proposed]
    assert len(xs)==n+2 and xs[0]==0
    v,u = xs[-1],xs[-2]
    assert VL<v<VH and UL<u<UH
    err = CAP*xs[1] if infinite else Q(0)
    for i,(prev,cur) in enumerate(zip(xs,xs[1:])):
        if i<n:
            assert 0<=prev<=CAP*cur and 0<cur<=UH
        z = I(*root(cur,prev,f))
        R,O = rq(cur,prev,f,z)
        if i:
            err = Q((R-prior).absmax(),U)+Q('.114')*err
            if i<n:
                err /= Q('.13')
        prior = O
    ev = Q((O-1+1/(4*v*v)).absmax(),3*U)
    eu = (err+Q('.1')*ev)/Q('.09')
    assert ev+eu<Q('1e-26')
    if infinite:
        for t,centre in [(u,'.22718068633870468132'),(v,'.51221356013896418259')]:
            assert Q(centre)+Q('1e-23')<t<Q(centre)+Q('1e-20')-Q('1e-23')
    val = gap(v,u,f,z)[0]
    assert (val+ev+eu).hi<0 or (val-ev-eu).lo>0
    return 1 if val.lo>0 else -1


def critical():
    assert certify(1,FL)==1
    left = {
        3: '079666461527637769073705',
        4: '089674183847013219448915',
        5: '091727233278336486522567',
        6: '092208358789947864744177',
        7: '092326123903086027748297',
        8: '092355364016881598759460',
        9: '092362657088060626363644',
        10:'092364478651407743488015',
        16:'092365085293525951534598',
        33:'092365085441342878802127',
        'infinity':'092365085441342878810679',
    }
    for j,digits in left.items():
        infinite = j=='infinity'
        n = 96 if infinite else j-1
        assert len(digits)==24
        lo,hi = (Q(int(digits)+k,10**24) for k in (0,1))
        assert certify(n,lo,infinite)==-1
        assert certify(n,hi,infinite)==1
        print('J=',j,'left=0.'+digits,'width=1e-24')
    def p(t,f):
        return (1-2*f-f*f)*(1+t*t)-2*(1+f*f)*t
    # Smaller root decreases with f.
    a0,a1 = Q('.49991064176021820229'),Q('.49991064176021820230')
    assert p(a0,hi)>0>p(a1,lo)
    assert Q('.24991064974511321919')<a0*a0<a1*a1<Q('.24991064974511321921')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled.')
    normalization_identity()
    prefix()
    terminal()
    critical()
    print('PASS: 0.079 <= f <= 0.100; all pure branch lengths.')
