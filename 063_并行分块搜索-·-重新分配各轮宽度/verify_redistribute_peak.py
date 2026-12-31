"""Exact total costs under three fixed peaks for the five original instances.
Use python-flint 0.9.0, Python 3.11+, assertions enabled.
"""
import argparse
from fractions import Fraction

from verify_redistribute_last import Last, B, CASES, sh, sqrt, frozen_derivative, ctx
from verify_spread_threshold import farey
from verify_spread_prefix import global_step
from flint import arb_poly as Poly
from verify_saving_example import Jet, Mat

ctx.prec = 320
# Floors of n*alpha - J*h, h=1 and h=2. The figures are checked below.
SAVED = [(0,1), (0,1), (2,5), (3,6), (3,6)]


NET_LOWER = [
    (3617416745404899830931380935481458681,71239053897851755952892496031108503041,
     139086279287420055943409466455708204606),
    (3462385250929191036258205077208304068,71081876755153260404881660730752669920,
     138922686189988149444227863169214623783),
    (42994398669849454944664837054430469,270831447668752399544650251741116700389,
     543629175022537513930416380679994464918),
    (148042883790332629044641591163717202,338117213243429051802332383313286126214,
     676815797340707037211640950832033077169),
    (96595330738716628172076521165576916,337958839987257702293723917211075683693,
     676334592865036935252348379328500879418),
]
SCALE = 10**38
LIMIT = 10**17


class Peak(Last):
    """Use the old stationary equations with a slightly larger prefix ratio.
    mode 0: critical chain with a variable terminal ratio
    mode 1: full-width reference with a formal, unused first step
    """
    def __init__(self, i, h):
        j,K,n,m = CASES[i][:4]
        super().__init__(j,K,n,m)
        self.m = m+h
        f = self.f = B(self.m-n)/n
        rho = self.rho = 1+f
        A = self.A = 1-2*rho*self.t
        self.S = 2*sqrt(rho*self.t*(1-rho*self.t))
        d = self.d = sqrt(f*(1-f)/(rho*(1-rho*self.t)))
        self.k = 1-d*d
        self.lam = (1-2*f-A*d*d)/self.k
        self.z = B(0)
        self.P = B(".85") if i<2 else B(".885")
        self.Q = B(".79") if i<2 else B(".825")
        self.drop = h*j+SAVED[i][h-1] if h else 0
        self.mode = 0
        sh.f, sh.rho, sh.H = f,rho,rho/2

    def system(self,a,both):
        eq = self.residual(a,self.z)
        if self.mode == 1:
            eq[-1] = a[-1]   # alpha=0 instead of L1=0.
        return eq

    def center(self,both=True):
        n = self.j-1
        a = [B(".051")*B(".5")**(n-i) for i in range(1,n+1)]
        a += [B(1)]*n+[B("1.03238"),B(".22718"),B(".512213"),B(".001"),B(0)]
        for _ in range(16):
            f,g = self.derive(a,True)
            step = g.solve(f).entries()
            a = [(x-dx).mid() for x,dx in zip(a,step)]
            if all(abs(q)<B("1e-60") for q in step):
                return a
        raise ArithmeticError("Newton failed")

    def root(self,mode):
        self.mode = mode
        self.z = B(0)
        Y = self.enclose(True)
        if mode==0:
            self.basealpha=Y[-1]
        Y,self.z=self.strip(Y)
        if mode == 1:
            assert Y[-1].contains(0)
            Y[-1] = B(0)
        tr,E,F = self.residual(Y,self.z,True)
        assert all(x>0 for x in Y[:self.j-1])
        Z,u,v,tau,alpha = Y[-5:]
        assert Z>u>0 and v>0 and 0<tau<1
        assert E[0]>2 and F[0]>2 and E[1]>0 and F[1]>0
        assert B("1.08")<self.rho-alpha and self.rho<B("1.1")
        if mode != 1:
            assert self.drop < self.n*alpha < self.drop+1
        for i,row in zip(range(self.j-1,0,-1),tr):
            p,C,x,y,ell,L,H,mu,nu,R,T,det = row
            assert 0<p<1 and 0<C<1 and 0<R<1
            assert x>0 and H>0 and ell>0 and det>0
            if i>1:
                assert y>0 and L>0 and mu>0
                assert self.d*y+self.k*(nu-self.lam*mu)>nu>0
            elif mode!=1:
                assert L.contains(0)
        return Y,tr,E,F

    def strip(self,Y):
        a = [x.mid() for x in Y]
        height = B(1)/(4*self.n*self.n)
        z = B(0).union(height)
        F,A = self.derive(a,True)
        C = Mat([[x.mid() for x in row] for row in A.inv().tolist()])
        assert not C.det().contains(0)

        def jet(U,z):
            size=len(U)+1
            args=[Jet(w,[B(int(j==i)) for j in range(size)])
                  for i,w in enumerate(U+[z])]
            eq=self.residual(args[:-1],args[-1])
            if self.mode==1:
                eq[-1]=args[-2]
            return Mat([q.d[:-1] for q in eq]),Mat([[q.d[-1]] for q in eq])
        _,h = jet(a,B(0))
        radii = [(2*height*abs(x)+B("1e-23")).upper() for x in (C*h).entries()]
        for _ in range(8):
            box = [x+B(0,r) for x,r in zip(a,radii)]
            M,h = jet(box,z)
            R = (C*M).tolist()
            need = []
            for i,(x,y,row) in enumerate(zip((C*F).entries(),(C*h).entries(),R)):
                need.append(abs(x)+height*abs(y)+sum(
                    abs(w-int(i==j))*r for j,(w,r) in enumerate(zip(row,radii))))
            if all(x<B(".90")*r for x,r in zip(need,radii)):
                assert all(x.contains(y) for x,y in zip(box,Y))
                if self.mode==0:
                    slope=-M.solve(h).entries()[-1]
                    self.slope = slope
                    assert B("-.0001") < slope < 0
                return box,z
            radii = [max(r,(2*x).upper()) for x,r in zip(need,radii)]
        raise ArithmeticError("no strip")


def polynomial(t,Z,u,v,g,rho,target,terminal,balanced,offset=B(0)):
    # Use x in [0,1]. V_N - target V_D, multiplied by v for terminal
    # steps so that g=1/v causes no rational dependence on x.
    p = rho*rho*B(".25")-offset if balanced else rho-1
    a = Z+v-u
    P = 4*u*v
    d = (Z*a)**2-P*Z*a*(rho-rho*rho+2*p)+P**2*p*(1-rho+p)
    l = Z*a*(rho-rho*rho+2*p)-2*P*p*(1-rho+p)
    r = Z*a*rho-P*p*(2-rho)
    s = Z*a*rho*rho-2*P*p*(rho-2*p)
    mv,mg = (v,1) if terminal else (1,g)
    num = mg*d+4*mv*(a*r+(u-v)*l)-4*t*(mg*v*(Z-u)*l+mv*a*s)
    den = (mv+t*Z*mg)*d+4*t*mv*u*(Z+v)*l
    gap = num-target*den
    assert gap[0].contains(0)
    # Constant coefficient is exactly zero by equality at the reference.
    higher = sum(max(B(0),gap[i].upper()) for i in range(2,len(gap)))
    assert gap[1]+higher<0, (gap[1],higher)


def last_check(c,Y,V,h):
    Z,u,v,tau,alpha=Y[-5:]
    full=(c.mode==1)
    p=c.Q if full else c.P-B('.001')
    slope=B(0) if full else B("2.5")
    size=-B(".7")*h if full else (B(".3") if c.drop else B(1))*h
    step=Poly([0,size])
    for balanced in (False,True):
        polynomial(c.t,Z+(p-slope)*step,u,v+slope*step,None,
                   c.rho-alpha+step,V,True,balanced,c.z)
    # Check signs for the filling and merging lemma, and convexity of
    # the difference polynomial in the product of the two block counts.
    for i in range(8):
        e=size*(B(2*i+1)/16+B(0,B(1)/16))
        z=Z+(p-slope)*e
        w=v+slope*e
        rho=c.rho-alpha+e
        assert z>u>0 and w>u and 1<rho<B("1.1")
        a=z+w-u
        P=4*u*w
        k=P/(z*a)
        assert k<B(".43") and k*z/(w-u)<2 and (z-u)*(1-c.t)>2*c.t*rho*a
        G=4*(u-w-c.t*(z-u))-4*c.t*u*(z+w)*V
        C2=(1/w-V*(1+c.t*z/w))*P**2-2*P*G-16*c.t*a*P
        assert C2>0

def prefix_check(c,Y,tr,V,h):
    s=c.K/V
    move=Poly([0,h])
    for p,C,x,y,ell,L,H,mu,nu,R,T,det in tr[:-1]:
        Z=ell*s/L
        u=Z*nu/(c.d*y+c.k*(nu-c.lam*mu))
        v=Z*mu/R
        pp=c.A*p+c.S*C*x
        sn=H*p*s/(L*pp)
        assert sn>0
        polynomial(c.t,Z-c.P*move,u,v,c.K/s,c.rho-move,c.K/sn,False,False)
        for i in range(8):
            w=h*(B(2*i+1)/16+B(0,B(1)/16))
            global_step(c.t,c.f-w,Z-c.P*w,u,v,c.K/s)
        s=sn
    p,C,x,y,ell,L,H,mu,nu,R,T,det=tr[-1]
    v1=s*ell*Y[0]/R
    assert 0<v1/s<B(".006") and 4*c.t*(s*c.A-v1)>c.P
    gap=s*(p*p-c.A*c.A)+v1*((C*R)**2-(c.S*c.d)**2)
    if c.mode==1:
        assert 0<gap<h*(B(".3")*(c.P-B(".001"))+B(".7")*c.Q)
    else:
        assert gap.contains(0)

def check(i,h,q):
    c=Peak(i,h)
    print("n",c.n,"extra peak",h,flush=True)
    Y,tr,E,F=c.root(0)
    alpha=Y[-1]
    bracket(c,i,h,q)
    assert 0<c.Q<c.P-B(".001")<1
    reachable(c,Y,E,F)
    last_check(c,Y,E[0],alpha)
    prefix_check(c,Y,tr,E[0],alpha)
    if not c.drop:
        return
    X,tr,E,F=c.root(1)
    last_check(c,X,E[0],alpha)
    prefix_check(c,X,tr,E[0],alpha)


def reachable(c,Y,E,F):
    rho=c.rho-Y[-1]
    up=rho+2/B(c.n) if c.drop else c.rho
    assert 1<rho<up<B("1.1")
    old=[B(1),rho-1]
    new=[B(1),(rho-1).union(up-1)]
    de=frozen_derivative(c,Y,E,old,new,[0,1])
    off=B(0,(1/(2*B(c.n))).upper())
    xf=rho/2+off
    yf=xf.union(up/2+off)
    df=frozen_derivative(c,Y,F,[xf]*2,[yf]*2,[B(".5")]*2)
    print("  critical alpha slope",c.slope.str(6),"readout derivatives",de.str(5),df.str(5))
    assert de<-1 and df<-1


def bracket(c,i,h,q):
    x=c.n*c.basealpha-c.j*h
    lo=NET_LOWER[i][h]
    assert lo<x*SCALE<lo+1
    assert lo//SCALE==c.drop-c.j*h
    assert B(".0001")/(4*c.n)<B("1e-8")
    l,r=Fraction(lo,SCALE),Fraction(lo+1,SCALE)
    d=1
    while d<=LIMIT:
        b=farey(l-Fraction(1,10**8*d*d),r)[3]
        assert b>min(2*d-1,LIMIT)
        d*=2
    if q<=LIMIT:
        result=q*lo//SCALE
    else:
        # net savings differ from the continuous net q*x by less
        # than 1e-8/q before applying the floor.
        lower=int((q*x-B("1e-8")/q).lower().floor().unique_fmpz())
        upper=int((q*x).upper().floor().unique_fmpz())
        result=lower if lower==upper else (lower,upper)
    print("  net rate",x.str(16),"q",q,"net slots saved",result)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    parser=argparse.ArgumentParser()
    parser.add_argument("--scale",type=int,default=1)
    q=parser.parse_args().scale
    if q<1:
        parser.error("Require a positive scale.")
    for i in range(5):
        for h in range(3):
            check(i,h,q)
    print("PASS: 15 peak tradeoffs, all parity strips, discrete floors up to",LIMIT)
