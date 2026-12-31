"""Rigorous finite horizon tests. Requires python-flint 0.9.0."""
from flint import arb as A,arb_mat as Mat,ctx
from fractions import Fraction as Q
ctx.prec=120
class Jet:
    def __init__(self,b,d): self.b,self.d=b,d
    def __neg__(self):return Jet(-self.b,[-x for x in self.d])
    def __add__(self,r):
        if type(r)!=Jet:return Jet(self.b+r,self.d)
        return Jet(self.b+r.b,[a+b for a,b in zip(self.d,r.d)])
    __radd__=__add__
    def __sub__(self,r):return self+(-r)
    def __rsub__(self,r):return -self+r
    def __mul__(self,r):
        if type(r)!=Jet:return Jet(self.b*r,[x*r for x in self.d])
        a,b=self.b,r.b
        return Jet(a*b,[x*b+a*y for x,y in zip(self.d,r.d)])
    __rmul__=__mul__
    def inv(self):
        a=1/self.b
        s=-a*a
        return Jet(a,[s*x for x in self.d])
    def __truediv__(self,r):
        return self*r.inv() if type(r)==Jet else self*(A(1)/r)
    def __rtruediv__(self,r):return self.inv()*r
rho=A(13)/12
f=A(1)/12
H=rho/2
def branch(Z,u,v,t,g,z=None):
    a=Z+v-u
    if z is None:
        x=f; w=x*(1-x)
        D=Z*a-4*u*v*w
        L=w/D
        Y=1/Z+(a*x+2*u*w)/D
        Phi=1/Z+x*(Z+(v-u)*x)/D
    else:
        W=H*(1-H)-z
        w=1-2*H
        B=Z*a-4*u*v*W
        C=-4*u*v*w
        D=B*B-C*C*z
        L=2*(W*B-z*w*C)/D
        R=2*(H*B-z*C)/D
        Y=a*R+2*u*L
        Phi=a*R+(u-v)*L
    b=Z*(g+2*Y)/(1+t*(Z*g+4*u*(Z+v)*L))
    c=1-t*b
    d=t*b/2
    V=g+4*Phi-t*b*(g+2*Y)
    X0=(1-2*t)*t*b*b/(4*Z*Z)
    if z is None:
        r=(c*Z+v*(2*x+c-1))/D
        q=(Z-u*(1-c+2*c*x))/D
        R=w*r*r
        Qout=w*q*q
        y=(d*(Z-u+v*(2*x-1)*(2*x-1))+c*x*(Z-u+v*(2*x-1)))/D
        X=X0+(1+c)*(1+c)/(4*Z*Z)+y*y+R
    else:
        def ratio(y0,y1):return (y0*B-z*y1*C)/D,(y1*B-y0*C)/D
        def wr(y0,y1):
            a0,a1=ratio(y0,y1)
            return 2*(W*(a0*a0+z*a1*a1)+2*z*w*a0*a1)
        R=wr(c*Z+v*(2*H+c-1),2*v)
        Qout=wr(Z-u*(1-c+2*c*H),-2*c*u)
        # first coordinate numerator has second-degree coefficient 2v
        y0=d*(Z-u+v*w*w)+c*H*(Z-u-v*w)+2*v*z
        y1=-4*d*v*w+c*(Z-u+v*(4*H-1))
        a0,a1=ratio(y0,y1)
        X=X0+2*(a0*a0+z*a1*a1)+R
    return V,c*c,X,R,Qout
def system(y,t,z=None,info=False):
    J=len(y)//2
    Z=y[:J];V=y[J:2*J]
    mixed=len(y)%2
    assert (z is not None)==bool(mixed)
    g=1/V[-1]
    steps=[]
    trace=[]
    for i in range(J-1,-1,-1):
        u=V[i-1] if i else A(0)
        E=branch(Z[i],u,V[i],t,g)
        if info:trace.append((Z[i],u,V[i],t,g,E[0]))
        if i==J-1 and mixed:
            F=branch(Z[i],u,V[i],t,g,z)
            cur=[a+y[-1]*(b-a) for a,b in zip(E,F)]
            diff=(F[0]-E[0])/4
        else:cur=E
        g=cur[0]
        steps.append(cur)
    if info:return trace
    steps.reverse()
    R1=[]; R2=[]; ga=1
    for i,(_,c2,X,R,Qout) in enumerate(steps):
        R1.append(1-ga*X)
        if i:R2.append(ga*R-last)
        last=ga*Qout
        ga=ga*c2
    R2.append(1-last-ga/(4*V[-1]*V[-1]))
    if mixed:R2.append(diff)
    return R1+R2
def deriv(y,t,z):
    n=len(y)
    q=y+[t]+([] if z is None else [z])
    jets=[Jet(a,[A(int(i==j)) for j in range(len(q))]) for i,a in enumerate(q)]
    F=system(*[jets[:n],*jets[n:]])
    return (Mat([[x.b] for x in F]),Mat([x.d[:n] for x in F]),Mat([x.d[n:] for x in F]))
def asball(x):return A(x.numerator)/x.denominator
def column(vec):return Mat([[x] for x in vec])
def center(j,t,z,start=None):
    a=([A('1.035')]*j+[A('.23')*A('.48')**(j-i-2) for i in range(j-1)]+[A('.511')]+([] if z is None else [A('.001')])) if start is None else start
    for i in range(18):
        F,M,_=deriv(a,t,z)
        if all(abs(x)<A('1e-24') for x in F.entries()):return a
        a=[f.mid() for f in (column(a)-M.solve(F)).entries()]
    raise ValueError('failed to locate center')
def rect(a,r):
    return [x+A(0,v.upper()) for x,v in zip(a,r)]
def test(j,t,z,y):
    n=len(y)
    T=t.mid(); S=z.mid() if z is not None else None
    v=[t.rad()]+([z.rad()] if z is not None else [])
    F,M,B=deriv(y,T,S)
    C=M.inv()
    def bound(G):
        return [abs(a)+sum(abs(b)*r for b,r in zip(row,v)) for a,row in zip((C*F).entries(),(C*G).tolist())]
    floor=A("1e-25")
    dr=[a.upper()*2+floor for a in bound(B)]
    for step in range(5):
        Y=rect(y,dr)
        _,D,E=deriv(Y,t,z)
        H=(C*D).tolist()
        new=[a+sum(abs(b-int(i==k))*r for k,(b,r) in enumerate(zip(row,dr))) for i,(a,row) in enumerate(zip(bound(E),H))]
        if all(x<r for x,r in zip(new,dr)):return Y
        if any(not x.is_finite() or x>A('0.01') for x in new):return None
        dr=[max(r,x.upper()*1.5+floor) for r,x in zip(dr,new)]
    return None
def signs(row):
    Z,u,v,t,g,ge=row
    a=Z+v-u
    w=4*u*v/(Z*a)
    ell=rho/(Z*a-u*v)
    low=(1-2*t*Z*a*ell)/(1+t*(Z*g+4*u*(Z+v)*ell))
    high=1/(1+t*Z*g)
    def C(c):return u*c*c-v+(1-c)*(1-c)*u*v/Z
    d=-C(high)/(a*high+C(high))
    k=w/d
    h=u*v*g+2*(v-u)+2*t*g*v*(Z-u)-4*t*a-ge*u*(v*(1+t*Z*g)-2*t*(Z+v))
    return [low-v/(Z+v),low*a+C(low),-C(high),w,k,h]
def accept(y,t,z,flip=False):
    J=len(y)//2
    if z is not None and not 0<y[-1]<1:return False
    for i,(Z,u,v,_,g,ge) in enumerate(system(y,t,z,True)):
        if not (Z>u and u>=0 and v>0 and g>0 and ge>0):return False
        arg,amin,neg,w,k,h=signs((Z,u,v,t,g,ge))
        if not (arg>0 and amin>0 and neg>0 and w<A('0.4') and k<A('1.5')):return False
        if i==0 and z is not None:
            if not (h<0 if flip else h>0):return False
        else:
            if not (u==0 or h>0):return False
            if not ge>branch(Z,u,v,t,g,A(0))[0]:return False
    return True
def locate(j,t,z):
    try:return center(j,t,z)
    except (ValueError,ZeroDivisionError):
        y=None
        for i in range(1,8):y=center(j,t*i/7,z,y)
        return y
def hull(x,y):
    c=(x+y)/2
    return asball(c)+A(0,asball((y-x)/2))
def verify(j,ta,tb,za=None,zb=None,flip=False,seed=None,lvl=0):
    t=hull(ta,tb)
    z=None if za is None else hull(za,zb)
    T=t.mid()
    S=z.mid() if z is not None else None
    y=locate(j,T,S) if seed is None else center(j,T,S,seed)
    sol=test(j,t,z,y)
    if sol and accept(sol,t,z,flip):
        return 1,2*(sum(sol[:j])+sol[2*j-1])
    if lvl>=22:raise ValueError((j,ta,tb,za,zb,sol))
    if ta<tb:
        m=(ta+tb)/2
        l=[(ta,m,za,zb),(m,tb,za,zb)]
    elif za is not None and za<zb:
        m=(za+zb)/2
        l=[(ta,tb,za,m),(ta,tb,m,zb)]
    else:raise ValueError(('single point',j,ta,za,sol))
    return sum(verify(j,*cell,flip,y,lvl+1)[0] for cell in l),None

def checks():
    for J in (3,4):
        p=[]
        for q in [1,2,3,4]:
            z=(Q(11,24)-Q(1,12*q))**2
            n,x=verify(J,Q(1,68),Q(1,68),z,z,True)
            assert n==1 and x>0
            p.append(x*x/68)
        assert all(l<r for l,r in zip(p,p[1:]))
        print(J,'K=68 probabilities',p,flush=True)
    for J in (3,4):
        leaves=0
        for k in range(499,68,-1):
            t=Q(1,k)
            args=() if J==3 and k>=274 else (Q(0),Q(1,576))
            n,_=verify(J,t,t,*args)
            leaves+=n
        print(J,'K=69..499 leaves',leaves,flush=True)
        args=() if J==3 else (Q(0),Q(1,576))
        n,_=verify(J,Q(0),Q(1,500),*args)
        print(J,'K>=500 leaves',n,flush=True)
    print('PASS: 3 and 4 rounds for K>=69 with all grids; reversed ordering at K=68')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions on')
    checks()
