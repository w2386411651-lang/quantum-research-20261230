"""Continuous envelope for three and four rounds. python-flint 0.9.0."""
from verify_analytic_short import (A, Q, Jet, Mat, ctx, asball, rect, column, branch,
                                   f,rho,H,signs,locate,center,hull)
from verify_analytic_low import slope
import verify_analytic_short as base
import verify_analytic_low as low
ctx.prec=240
base.f=low.f=f=A(1)/12
base.rho=low.rho=rho=A(13)/12
base.H=H=rho/2

def slope2(Z,u,v,t,g,m,p,r):
    # T(r)/(r-p), where m=V(p), continued at r=p.
    a=Z+v-u
    w=4*u*v
    D=-2*w*Z*a+w*w*(1-rho+p+r)
    L=2*Z*a-2*w*(1-rho+p+r)
    R=-w*(2-rho)
    T=-2*w*(rho-2*p-2*r)
    N=g*D+4*(a*R+(u-v)*L)-4*t*(g*v*(Z-u)*L+a*T)
    D=(1+t*Z*g)*D+4*t*u*(Z+v)*L
    return N-m*D

def prod(x):return f+x*(11-x)/144

def system(y,t,L=None,R=None,info=False):
    J=len(y)//2
    Z=y[:J];V=y[J:2*J]
    g=1/V[-1]
    steps=[]
    trace=[]
    for i in range(J-1,-1,-1):
        u=V[i-1] if i else A(0)
        if i==J-1:
            p=prod(y[-1] if L is None else L)
            cur=branch(Z[i],u,V[i],t,g,H*H-p)
            r=prod(R) if R is not None else p
            m=cur[0]
            diff=slope2(Z[i],u,V[i],t,g,m,p,r)
            if R is not None:
                D=branch(Z[i],u,V[i],t,g,H*H-r)
                cur=[a+y[-1]*(b-a) for a,b in zip(cur,D)]
        else:
            cur=branch(Z[i],u,V[i],t,g)
            m=cur[0]
        if info:trace.append((Z[i],u,V[i],t,g,m))
        g=cur[0]
        steps.append(cur)
    if info:return trace
    steps.reverse()
    R1=[]; R2=[]; ga=1
    for i,(_,c2,X,Rin,Qout) in enumerate(steps):
        R1.append(1-ga*X)
        if i:R2.append(ga*Rin-last)
        last=ga*Qout
        ga=ga*c2
    R2.append(1-last-ga/(4*V[-1]*V[-1]))
    if L is None or R is not None:R2.append(diff)
    return R1+R2
def deriv(y,t,L,R):
    n=len(y)
    q=y+[t]+([] if L is None else [L])+([] if R is None else [R])
    jets=[Jet(a,[A(int(i==j)) for j in range(len(q))]) for i,a in enumerate(q)]
    F=system(*[jets[:n],*jets[n:]])
    return (Mat([[x.b] for x in F]),Mat([x.d[:n] for x in F]),Mat([x.d[n:] for x in F]))

def solve(a,t,L=None,R=None):
    for i in range(20):
        F,M,_=deriv(a,t,L,R)
        if all(abs(x)<A('1e-51') for x in F.entries()):return a
        a=[f.mid() for f in (column(a)-M.solve(F)).entries()]
    raise ValueError('failed to locate center')

def test(y,t,L=None,R=None):
    n=len(y)
    T=t.mid(); S=L.mid() if L is not None else None; U=R.mid() if R is not None else None
    v=[t.rad()]+([L.rad()] if L is not None else [])+([R.rad()] if R is not None else [])
    F,M,B=deriv(y,T,S,U)
    C=M.inv()
    def bound(G):
        return [abs(a)+sum(abs(b)*r for b,r in zip(row,v)) for a,row in zip((C*F).entries(),(C*G).tolist())]
    floor=A("1e-39")
    dr=[a.upper()*2+floor for a in bound(B)]
    for step in range(5):
        Y=rect(y,dr)
        _,D,E=deriv(Y,t,L,R)
        H=(C*D).tolist()
        new=[a+sum(abs(b-int(i==k))*r for k,(b,r) in enumerate(zip(row,dr))) for i,(a,row) in enumerate(zip(bound(E),H))]
        if all(x<r for x,r in zip(new,dr)):return Y
        if any(not x.is_finite() or x>A('0.01') for x in new):return None
        dr=[max(r,x.upper()*1.5+floor) for r,x in zip(dr,new)]
    return None

def valid(y,t,L=None,R=None,verbose=False):
    J=len(y)//2
    if L is None: assert 0<y[-1]<A('.25'), y[-1]
    if R is not None: assert 0<y[-1]<1, y[-1]
    for i,row in enumerate(system(y,t,L,R,True)):
        Z,u,v,_,g,ge=row
        arg,amin,neg,w,k,h=signs(row)
        if verbose:print(i,'w,k,h',w,k,h)
        assert Z>u and u>=0 and v>0 and g>0 and ge>0
        assert arg>0 and amin>0 and neg>0 and w<A('0.45') and k<3,('shape',i,signs(row))
        if i==0:assert h<0,('h',h)
        else:
            assert u==0 or h>0 or slope(*row)<0, ('slope',i,h,slope(*row))
            assert ge>branch(Z,u,v,t,g,A(0))[0], ('E',i)
    P=4*t*(sum(y[:J])+y[2*J-1])**2
    assert 0<P<1
    return P

def points(j,lo):
    hi=17 if j==2 else 68
    t=asball(Q(1,hi))
    seed=locate(j,t,A(9)/64)
    y=seed[:-1]+[A('.001')]
    for K in range(hi,lo-1,-1):
        t=asball(Q(1,K))
        y=solve(y,t)
        Y=test(y,t)
        assert Y, (j,K)
        p=valid(Y,t)
        yield K,t,Y,p
