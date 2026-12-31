"""Verified arithmetic for the infinite critical ratio.

Run python -B verify_critical_infinite.py. Requires python-flint.
Decimal digits and continued fractions are accepted only after the
original infinite recurrence has passed independent ball checks.
"""
from pathlib import Path
from math import gcd
import sys
try:
    from flint import arb, arb_poly, ctx, fmpz
except ImportError:
    sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'.research-deps'))
    from flint import arb, arb_poly, ctx, fmpz


# Proposals only. The equations checked below do not assume convergence
# of the formal series, the Newton iteration or the boundary derivatives.
def manifold(f,K,x1,extra=0):
    # Coefficients for an orbit of the prefix recurrence near v=0.
    q=(1+f).rsqrt().mid()
    d=1-2*f
    root=q**-1
    b=(d-f*f)/(1+f*f)
    alpha=(b/(1+(1-b*b).sqrt())).mid()
    E=(root*(f*f-d)).mid()
    D=(root*(1+f*f)).mid()
    alpha_k=alpha
    c=[q,arb(-1)]; r=[q,-alpha]
    w=[(q*q).mid(),(f*q*(1+alpha)).mid()]
    z=[root.mid(),(-f*q*root**3*(1+alpha)/2).mid()]
    for k in range(2,K+1):
        alpha_k=(alpha_k*alpha).mid()
        wk=sum((r[i]-c[i])*(r[k-i]-c[k-i])+4*f*r[i]*c[k-i] for i in range(1,k))
        w.append((-wk/4).mid())
        zk=-sum((2*k-i)*w[i]*z[k-i] for i in range(1,k+1))/(2*k*w[0])
        z.append(zk.mid())
        ab=sum(z[k-i]*((1-alpha_k*d)*r[i]+(alpha_k-d)*c[i]) for i in range(k))
        ck=(-ab/(E*(1+alpha_k*alpha_k)+2*D*alpha_k)).mid()
        c.append(ck); r.append((alpha_k*ck).mid())
        w[-1]=(w[-1]-f*q*(1+alpha_k)*ck).mid()
        z[-1]=(z[-1]+f*q*root**3*(1+alpha_k)*ck/2).mid()
    def evalpair(coeff,t):
        value=coeff[-1]; der=arb(0)
        for j in range(K-1,-1,-1):
            der=(der*t+value).mid()
            value=(value*t+coeff[j]).mid()
        return value,der
    t=(q-x1).mid()
    for _ in range(K.bit_length()):
        val,der=evalpair(c,t)
        t=(t+(x1-val)/der).mid()
    if extra==-1:
        return alpha,t,c,r,z
    if extra:
        ans=[]
        for _ in range(extra):
            t=(alpha*t).mid()
            vv=c[-1]
            for k in reversed(range(K)):
                vv=(vv*t+c[k]).mid()
            ans.append(vv)
        return ans[::-1]
    rr,dr=evalpair(r,t)
    return rr,(dr/der).mid()


def startman(f,x1,K):
    r,d=manifold(f,K,x1)
    eps=arb(2)**(-(ctx.prec//3))
    fm=manifold((f-eps).mid(),K,x1)[0]
    fp=manifold((f+eps).mid(),K,x1)[0]
    return r,d,((fp-fm)/(2*eps)).mid()


def iteration(xs,f,K,fixed=False):
    c,d=f*(1-f),1-2*f
    h=(1+f)/2
    r,rq,rf=startman(f,xs[0],K)
    # Eliminate the tridiagonal Jacobian with two right-hand sides.
    sol=[]
    for i,q in enumerate(xs):
        z=(1-((r-q)**2+4*f*r*q)/4).rsqrt()
        a=z*(r-d*q)
        b=z*(q-d*r)
        ar=z*(1+a*a/4)
        eq=z*(a*b/4-d)
        bq=z*(1+b*b/4)
        arq=z*z*r*q/2
        af=2*z*q+a*arq
        bf=2*z*r+b*arq
        if i:
            dd=(pd+ar-pe*pe*inv).mid()
            rr=(4*f-pb-a-pe*ii).mid()
            tt=(4-pbf-af-pe*jj).mid()
            inv=(1/dd).mid()
            ii=(rr*inv).mid()
            jj=(tt*inv).mid()
            sol.append((ii,jj,(eq*inv).mid()))
        else:
            inv=ii=arb(0)
            jj=rf
            bq=bq+rq*eq
        pd,pe,pb,pbf=bq.mid(),eq.mid(),b.mid(),bf.mid()
        if i+1<len(xs):
            r=q
    sq=(1-c*q*q).rsqrt()
    dd=bq+2*c*sq**3-eq*eq*inv
    du=((2*f-b-2*c*q*sq-eq*ii)/dd).mid()
    dt=((2-bf-d*q*(2-c*q*q)*sq**3-eq*jj)/dd).mid()
    iu,ju,ku=sol[-1]
    ru,rt=(iu-ku*du).mid(),(ju-ku*dt).mid()
    V=sq/2
    U=(a-2*f)/(4*c*r)
    J=4*V*U
    D=z*(z+V-U)
    T=z*(V-U)
    C=T-J*(h+f)-J*f*h*(T-J)/D
    def directional(rd,qd,fd):
        zd=z*z*(a*rd+b*qd)/4+fd*z*arq
        vd=sq**3*(fd*d*q*q+2*c*q*qd)/4
        ud=(ar*rd+eq*qd+(af-2)*fd)/(4*c*r)-U*(fd*d/c+rd/r)
        kd=4*(V*ud+U*vd)
        td=zd*(V-U)+z*(vd-ud)
        dd=2*z*zd+td
        return td-kd*(h+f)-J*(3*fd)/2-((kd*f*h+fd*J*(h+f/2))*(T-J)+J*f*h*(td-kd)-J*f*h*(T-J)*dd/D)/D
    delta=arb(0) if fixed else (-(C+directional(ru,du,0))/directional(rt,dt,1)).mid()
    dx=(du+delta*dt).mid()
    xs[-1]=(xs[-1]+dx).mid()
    for i in reversed(range(len(sol))):
        u,v,w=sol[i]
        dx=(u+v*delta-w*dx).mid()
        xs[i]=(xs[i]+dx).mid()
    return (f+delta).mid(),delta



def proposal(digits,K):
    j=64
    ctx.dps=j+40
    f=arb('.092365085441342878810679').mid()
    q=(1+f).rsqrt().mid()
    xs=[(q-arb('.205')/2**k).mid() for k in reversed(range(4*j//K+12))]
    for _ in range(6):
        f,_=iteration(xs,f,K)
    while j<digits:
        j=min(j*2,digits)
        ctx.dps=j+40
        extra=4*j//K+12-len(xs)
        if extra>0:
            xs=manifold(f,K,xs[0],extra)+xs
        for _ in range(2):
            f,_=iteration(xs,f,K)
    return xs,f


def tail_proposal(x1,f,K):
    alpha,t,qs,rs,zs=manifold(f,K,x1,-1)
    c,d=f*(1-f),1-2*f
    vs=[arb(0)]
    for k in range(1,K+1):
        bk=sum(zs[k-i]*(qs[i]-d*rs[i]) for i in range(k+1))
        rest=sum(qs[i]*vs[k-i] for i in range(1,k))
        vs.append((-(bk/(4*c)+rest)/qs[0]).mid())
    return alpha,t,arb_poly(vs),arb_poly(zs)


# Rigorous checks start here. All intervals include rounding errors.
def weight(poly,t):
    s=arb(0)
    for v in reversed(poly.coeffs()):
        s=s*t+abs(v)
    return s.upper()


def certify_tail(alpha,t,v,z,f):
    assert alpha.is_exact() and alpha>0 and alpha<arb('.51')
    assert t.is_exact() and t>0
    assert v[0].is_zero()
    w=arb(0,t)
    assert v.derivative()(w)>arb('1.8') and v.derivative()(w)<arb('2.1')
    assert v(t)<arb('.01')
    assert z(w)>1 and z(w)<arb('1.05')
    # Tight derivative ratio guarantees u<=.56v.
    assert alpha*v.derivative()(w)<arb('.56')*v.derivative()(w)
    c=f*(1-f)
    def shrink(poly):
        return arb_poly([a*(alpha**i) for i,a in enumerate(poly.coeffs())])
    u=shrink(v)
    D=z*(z+v-u)-v*u*(4*c)
    H=(z+(v-u)*f)**2+(v+u)**2*c
    Xnum=(1-z*z)*D*D+z*z*H*f
    Qnum=(z-u*(2*f))**2*c
    Rnum=(z+v*(2*f))**2*c
    residual=Rnum*shrink(D*D)-D*D*shrink(Qnum)
    ez=weight(Xnum,t)
    # Denominators in both normalized residuals are at least one.
    eq=weight(residual,t)+2*ez
    err=eq/arb('.016')
    zc=arb(z(t),ez)
    vc,uc=v(t),u(t)
    dc=zc*(zc+vc-uc)-4*c*vc*uc
    qc=c*(zc-2*f*uc)**2/(dc*dc)
    return vc,qc,err


def residual(xs,f,K):
    assert f>arb('.079') and f<arb('.100')
    c,d=f*(1-f),1-2*f
    u,Qprev,err=certify_tail(*tail_proposal(xs[0],f.mid(),K),f)
    r=xs[0]
    for i,q in enumerate(xs[1:],1):
        z=(1-((r-q)**2+4*f*r*q)/4).rsqrt().mid()
        v=((2*f-z*(q-d*r))/(4*c*q)).mid()
        if i+1<len(xs):
            assert v>0 and v<arb('.26') and u<arb('.56')*v
        else:
            assert v>arb('.509') and v<arb('.514') and u>arb('.17') and u<arb('.26')
        assert z>1 and z<arb('1.05') and v.is_exact() and z.is_exact()
        A=z*(z+v-u)-4*c*v*u
        rx=1/(z*z)+f*((z+f*(v-u))**2+c*(v+u)**2)/(A*A)-1
        z=arb(z,abs(rx).upper())
        A=z*(z+v-u)-4*c*v*u
        R=c*(z+2*f*v)**2/(A*A)
        Q=c*(z-2*f*u)**2/(A*A)
        err=abs(R-Qprev)+arb('.114')*err
        if i+1<len(xs):
            err/=arb('.13')
            Qprev=Q
            u=v
            r=q
    ev=abs(Q-1+1/(4*v*v))/3
    eu=(err+arb('.1')*ev)/arb('.09')
    return u,v,z,eu.upper(),ev.upper()


def critical(xs,f,K,digits):
    assert f.is_exact()
    u,v,z,eu,ev=residual(xs,f,K)
    h=(1+f)/2
    w=4*v*u/(z*(z+v-u))
    m=4*v*u/(z*(v-u))
    C=1-m*(h+f)-w*f*h*(1-m)
    G=(1-f)**2*(v-u)*C/(2*z*(z+v-u)*(1-w*f*(1-f))*(1-w*h*(1-h)))
    radius=500*(ev+eu+abs(G))
    d=10**digits
    assert radius*d<1,radius.str(10)
    zf=arb(f,radius.upper())
    lo=(zf*d).floor().unique_fmpz()
    assert lo is not None and zf*d>lo and zf*d<lo+1
    print('digits',digits,'error',radius.str(8),'knots',len(xs))
    return int(lo)+d,d


def candidates(p,d,B):
    # Every candidate satisfying 0<b^2*(rho-a/b)<.00275
    # is a convergent of p/d. Check the enlarged closed strip.
    assert B*B*1000<d
    prev=(0,1)
    curr=(1,0)
    m,n=p,d
    out=[]
    index=0
    while n:
        k,r=divmod(m,n)
        a,b=k*curr[0]+prev[0],k*curr[1]+prev[1]
        if b>B:
            break
        if a%2:
            lo=(p*b-d*a)*b
            hi=lo+b*b
            if hi>0 and 4000*lo<=11*d:
                assert lo>0 and 4000*hi<11*d
                assert gcd(a,b)==1 and 9230*b<100000*(a-b)<9242*b
                # Entire root bracket lies inside this CF cylinder.
                assert (p+1)*(b+curr[1])<d*(a+curr[0])
                out.append((index,a,b,lo,hi))
        prev,curr=curr,(a,b)
        m,n=n,r
        index+=1
    assert n>0 and b>B
    return out


def direct(xs,a,b,K):
    f=arb(a-b)/b
    fixed=xs.copy()
    iteration(fixed,f.mid(),K,True)
    u,v,z,eu,ev=residual(fixed,f,K)
    assert eu+ev<arb(1)/(10**15*b*b)
    u=arb(u,eu)
    v=arb(v,(ev+arb('.03')*eu).upper())
    # Widen z from its trial argument using |Z_u|,|Z_v|<1.
    z=arb(z,(ev+arb('1.03')*eu).upper())
    def phi(x):
        return x*(z+(v-u)*x)/(z*(z+v-u)-4*u*v*x*(1-x))
    result=[]
    for k in (1,3,5):
        y=arb(1)/(2*k*b)
        h=(1+f)/2
        gain=(phi(h+y)+phi(h-y)-phi(arb(1))-phi(f))*(b*b)
        result.append(gain)
    return result


def main(numbers=False):
    K=32
    xs,f=proposal(10000,K)
    p,d=critical(xs,f,K,10000)
    assert d==10**10000
    records=candidates(p,d,10**4998)
    expected={
        556: 16430533515462760358,
        1846:16711098498384472157,
        2034:8457619903344139864,
        2990:25771981895341310346,
        3974:23513489832965753667,
        4878:12005001347216292700,
        6976:24434745364169786343,
        8326:7688108537358529530,
        9474:1136037486469828938,
    }
    patterns={556:'-++',1846:'-++',2034:'-++',2990:'+++',3974:'+++',
              4878:'-++',6976:'+++',8326:'-++',9474:'--+'}
    assert [r[0] for r in records]==list(expected)
    if numbers:
        print('rho lower numerator',fmpz(p))
    for idx,a,b,lo,hi in records:
        # Every bound in expected is divided by 10^22.
        s=expected[idx]
        assert s*d<lo*10**22<hi*10**22<(s+1)*d
        if idx==9474:
            assert 4000*25*lo>11*d and 10000*9*hi<11*d
        else:
            assert 4000*9*lo>11*d
        if idx<2034:
            assert 10000*lo>11*d
        if idx==2034:
            assert 10000*hi<11*d
        length=len(str(fmpz(b)))
        needed=2*length+40
        short=xs[-(4*needed//K+12):]
        ctx.dps=needed+40
        g=direct(short,a,b,K)
        signs=''.join('+' if t>0 else '-' if t<0 else '?' for t in g)
        assert signs==patterns[idx]
        print('CF index',idx,'denominator digits',length,'scaled gap',s,'signs',signs)
        if numbers:
            print('a',fmpz(a))
            print('b',fmpz(b))
    print('PASS: all denominators at most 10^4998')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled.')
    main('--numbers' in sys.argv[1:])
