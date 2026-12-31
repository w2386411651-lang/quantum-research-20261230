"""Certified one-sided loss, curvature and very small rounding errors.
Run with assertions, Python 3.11+ and python-flint 0.9.0.
See capacity-spread-loss.md.
"""
from fractions import Fraction

from verify_spread_prefix import global_step
from verify_spread_threshold import (B, Jet, Mat, branch, create, ctx, dual,
                                     farey, sqrt)

ctx.prec = 320
# Width in base addresses, panels, bounds on kappa'(D)/kappa(D*),
# integer floor of the leading coefficient times 10^scale, scale.
ROWS = (
    (".023", 4, "-.60", "-.53", 8076325167202738, 28),
    (".086", 15, "-.60", "-.53", 7250097590145186, 28),
    ("1", 20, ".00002", ".00021", 3537303128026558, 39),
    ("1", 3, ".00035", ".00050", 2421784523990679, 41),
    ("1", 3, "-.00007", "-.00004", 2509239678755679, 41),
)


def check_prefix(c,Y,trace):
    # Same exact global comparison as in the prefix proof, without its
    # additional pointwise numerical margins. Step one permits any Z1>0.
    assert 0 < 2*c.t*c.rho < c.f < B(".5")
    assert all(x>0 for x in Y[:c.j-1])
    s = 1/(2*c.t.sqrt()*trace[0][0])
    for i, row in zip(range(c.j-1, 0, -1), trace):
        p,C,x,y,ell,L,H,mu,nu,R,T,det=row
        assert s > 0 and 0 < p < 1 and C > 0 and 0 < R < 1
        assert x > 0 and H > 0 and det > 0 and ell > 0
        if i == 1:
            assert 0 < ell*Y[0]/R < B(".006")
            assert c.A*p+c.S*C*x>0
            break
        assert L>0 and y>0 and mu>0
        Z=ell*s/L
        v=Z*mu/R
        den=c.d*y+c.k*(nu-c.lam*mu)
        assert den>nu>0
        u=Z*nu/den
        global_step(c.t,c.f,Z,u,v,c.K/s)
        pp=c.A*p+c.S*C*x
        assert pp>0
        s=H*p*s/(L*pp)


def checkdual(c,both,Y):
    # Only s >= f is used in the proof. For a single terminal F,
    # compare slopes of the quadratic, including when F coincides with E.
    _,tr,E,F=c.residual(Y[:-1],Y[-1],both)
    check_prefix(c,Y,tr)
    Z,u,v=Y[2*c.j-2:2*c.j+1]
    s=Y[-1]
    if both:
        assert 0<Y[-2]<1 and s>c.f
    assert all(x>0 for x in (E[0],F[0],E[1],F[1]))
    f,t,rho=c.f,c.t,c.rho
    assert 0<s<rho/2
    assert Z>u>0 and v>u
    g=1/v
    a=Z+v-u
    A=1+t*Z*g
    value=F[0]
    w=4*u*v/(Z*a)
    assert w<B(".43") and (Z-u)*(1-t*v*g)>2*t*rho*a
    assert w*Z/(v-u)<2 and rho<B("1.1")
    P=4*u*v
    G=4*(u-v-t*g*v*(Z-u))-value*(4*t*u*(Z+v))
    D=g-value*A
    C2=D*P**2-2*P*G-16*t*a*P
    C1=D*(-2*P*Z*a+P**2*(1-rho))+4*a*(-P*(2-rho)+2*t*P*rho)+G*(2*Z*a-2*P*(1-rho))
    ph=s*(rho-s)
    if both:
        assert C2>0
    else:
        assert C1+2*C2*f>0 and C1+2*C2*ph>0


def envelope(c,b,Y,dy):
    """Kappa and its s derivative on the stationary branch.

    The outer Jet computes the partial derivative of V_F with respect
    to s at fixed Z,u,v. Each inner Jet takes a full path derivative.
    """
    n=c.j-1
    U=[Jet(x,[w]) for x,w in zip(Y,dy)]
    Z,u,v=U[2*n:2*n+3]
    tau=U[-2] if b else B(1)
    r=U[-1]
    ep=Jet(B(0),[B(0)])
    Z2,u2,v2=[Jet(x,[ep]) for x in (Z,u,v)]
    s2=Jet(r,[ep+1])
    z=(c.rho/2-s2)*(c.rho/2-s2)
    partial=branch(Z2,u2,v2,c.t,1/v2,z)[0].d[0]
    _,trace,*_=c.residual(U[:-1],U[-1],b)
    s1=1/(2*sqrt(c.t)*trace[0][0])
    for row in trace[:-1]:
        p,C,x,y,l,L,H,mu,nu,R,T,det=row
        pp=c.A*p+c.S*C*x
        s1=H*p*s1/(L*pp)
    p,C,x,y,l,L,H,mu,nu,R,T,det=trace[-1]
    p0=c.A*p+c.S*C*x
    fac=sqrt((1-c.A*c.d*U[0])*(1-c.A*c.d*U[0])+c.k*U[0]*U[0])
    return tau*partial*p0/(8*H*p*s1*C*fac*c.n)


def jac(c,b,Y):
    # Drop the last L1 equation. The third returned entry is -F_s.
    residual,M=c.derive(Y,b)
    rows=M.tolist()
    return Mat(residual.tolist()[:-1]), Mat([row[:-1] for row in rows[:-1]]), Mat([[-row[-1]] for row in rows[:-1]]), rows[-1]


def check_panel(c,b,point,s0,dw,previous):
    # s0 encloses the exact right endpoint. The actual s lies in [s0-dw,s0].
    if previous is not None:
        for _ in range(2):
            q,A,_,_=jac(c,b,point+[s0.mid()])
            point=[(x-dx).mid() for x,dx in zip(point,A.solve(q).entries())]
    q,A,G,_=jac(c,b,point+[s0])
    C=Mat([[x.mid() for x in row] for row in A.inv().tolist()])
    assert not C.det().contains(0)
    slope=(C*G).entries()
    rad=[(2*dw*max(abs(v).upper(), B("1e-6")*abs(y).upper())).upper()
         for v,y in zip(slope,point)]
    res=[abs(x).upper() for x in (C*q).entries()]
    for _ in range(6):
        Z=[y+B(0,r) for y,r in zip(point,rad)]+[s0+B(0,dw.upper())]
        _,T,U,_=jac(c,b,Z)
        H=(C*T).tolist()
        lip=[sum(abs(x-int(i==j))*r for j,(x,r) in enumerate(zip(row,rad)))
             for i,row in enumerate(H)]
        need=[a+b+abs(v)*dw for a,b,v in zip(res,lip,(C*U).entries())]
        if all(x<r*B(".95") for x,r in zip(need,rad)):
            break
        rad=[max((r*B("1.1")).upper(),(2*x).upper()) for r,x in zip(rad,need)]
    else:
        raise ArithmeticError("no contractions")
    # The scaled error at the anchor is below .00005/(1-.95) = .001.
    assert all(a<B(".00005")*r for a,r in zip(res,rad))
    if previous is not None:
        old,oldr=previous
        assert all(abs(x-y)+B(".001")*r<p for x,y,r,p in zip(point,old,rad,oldr))
    checkdual(c,b,Z)
    u=T.solve(U).entries()+[B(1)]
    f=envelope(c,b,Z,u)
    assert f.b>0
    return point, rad, f, slope


def refine(c,b,Y):
    a=[x.mid() for x in Y]
    r=B("1e-75").upper()
    box=[x+B(0,r) for x in a]
    assert all(x.contains(y) for x,y in zip(Y,box))
    F,H=c.derive(a,b)
    C=Mat([[x.mid() for x in row] for row in H.inv().tolist()])
    assert not C.det().contains(0)
    _,T=c.derive(box,b)
    for i,(e,row) in enumerate(zip((C*F).entries(),(C*T).tolist())):
        assert abs(e)+sum(abs(x-int(i==j))*r for j,x in enumerate(row)) < r
    return box


def tiny_grid(c,b,Y,k0,blo,bhi):
    # Pick a real integer grid with d exactly one below ceil(qD*).
    # The Farey routine is only a proposal. Check the inequalities directly.
    D=refine(c,b,Y)[-1]*c.n
    scale=10**60
    lo=int((D*scale).floor().unique_fmpz())
    assert lo < D*scale < lo+1
    d,q,*_=farey(Fraction(lo,scale),Fraction(lo+1,scale))
    x=(D*q-d)/q
    assert 0<x*q<1
    assert D-x>=c.m-c.n and x<B('1e-55')
    low=(k0*x*(1-bhi*x/2))**2
    high=(k0*x*(1-blo*x/2))**2
    assert low>0
    assert high.upper()<low.lower()*(1+B("1e-8"))
    print("  q",q,"d",d,"gap",x.str(12))
    print("  failure",low.union(high).str(12))
    return low, high


def verify(i):
    width,panels,blo,bhi,floor_a,scale=ROWS[i]
    width,blo,bhi=B(width),B(blo),B(bhi)
    c,b=create(i)
    Y=c.enclose(b)
    Dstar=c.n*Y[-1]
    print("J K n m =",c.j,int(c.K.unique_fmpz()),c.n,c.m,flush=True)
    dual(c,b,Y)
    if b:
        assert Dstar-width>c.m-c.n
    else:
        assert 0<Dstar-(c.m-c.n)<width
    _,A,G,last=jac(c,b,Y)
    u=A.solve(G).entries()+[B(1)]
    ell=sum(x*y for x,y in zip(u,last))
    m=(1-c.A*c.d*Y[0])**2+c.k*Y[0]**2
    k0=-c.S*ell*m.sqrt()/c.n
    assert k0>0 and ell<0
    k=envelope(c,b,Y,u)
    assert (k.b-k0).contains(0)
    assert floor_a<k0*k0*10**scale<floor_a+1
    assert blo<k.d[0]/(c.n*k0)<bhi and abs(bhi)*width<1
    print("  L1_s",ell.str(19),"coefficient",(k0*k0).str(20))
    print("  kappa'/kappa at threshold",(k.d[0]/(c.n*k0)).str(17))
    prev=None
    point=[x.mid() for x in Y[:-1]]
    step=width/(panels*c.n)
    for j in range(panels):
        s=Y[-1]-j*step
        point,r,f,slope=check_panel(c,b,point,s,step,prev)
        if prev is None:
            assert all(abs(x-y)<h for x,y,h in zip(point,Y,r))
        prev=(point,r)
        point=[(y-x*step).mid() for x,y in zip(slope,point)]
        assert blo<f.d[0]/(c.n*k0)<bhi
    print("  validated panels",panels)
    low,high=tiny_grid(c,b,Y,k0,blo,bhi)
    if i==4:
        assert low>B("3.02866257e-146") and high<B("3.02866259e-146")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Keep Python assertions enabled.")
    for i in range(5):
        verify(i)
    print("PASS: five quadratic coefficients, 45 panels and five tiny grid errors.")
