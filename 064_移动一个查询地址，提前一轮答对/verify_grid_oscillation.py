"""Continuous interior stationary points for the 13/12 finite-grid oscillation law.
Requires local files verify_analytic_short, verify_analytic_low and python-flint.
"""
import verify_analytic_short as short
import verify_analytic_low as low
from verify_analytic_short import (A, Q, Jet, Mat, asball, locate, branch,
                                   signs, column)
from verify_analytic_low import slope
from flint import ctx
rho=short.rho

def last_derivative(Z,u,v,t,g,gout,x):
    """dV/dx, with p=(1+x)(12-x)/144."""
    a=Z+v-u
    p=(1+x)*(12-x)/144
    U=4*u*v
    z=Z*a
    r=rho-rho*rho
    D=z*z-U*z*(r+2*p)+U*U*p*(1-rho+p)
    L=z*(r+2*p)-2*U*p*(1-rho+p)
    Dp=-2*U*z+U*U*(1-rho+2*p)
    Lp=2*z-2*U*(1-rho+2*p)
    Rp=-U*(2-rho)
    Pp=-2*U*(rho-4*p)
    Np=g*Dp+4*(a*Rp+(u-v)*Lp)-4*t*(g*v*(Z-u)*Lp+a*Pp)
    Vp=(1+t*Z*g)*Dp+4*t*u*(Z+v)*Lp
    denom=(1+t*Z*g)*D+4*t*u*(Z+v)*L
    return (Np-gout*Vp)*(11-2*x)/(144*denom)

def system(y,t,check=False):
    J=len(y)//2
    x=y[-1]
    g=1/y[2*J-1]
    stages=[]
    for i in reversed(range(J)):
        Z=y[i]
        u=y[J+i-1] if i else A(0)
        v=y[J+i]
        z=(A(11)/24-x/12) if i==J-1 else None
        step=branch(Z,u,v,t,g,z*z if z is not None else None)
        gout=step[0]
        if i==J-1:
            dx=last_derivative(Z,u,v,t,g,gout,x)
        if check:
            assert Z>u and u>=0 and v>0 and g>0 and gout>0
            row=(Z,u,v,t,g,gout)
            arg,amin,neg,w,k,h=signs(row)
            assert arg>0 and amin>0 and neg>0 and w<A('0.45') and k<3
            if i==J-1:
                assert u>0 and h<0
            else:
                assert u==0 or h>0 or slope(*row)<0
                assert gout>branch(Z,u,v,t,g,A(0))[0]
        stages.append(step)
        g=gout
    ga=1
    left=[];right=[]
    for i,(_,c2,X,R,B) in enumerate(reversed(stages)):
        left.append(1-ga*X)
        if i:
            right.append(ga*R-previous)
        previous=ga*B
        if i==J-1:
            right.append(1-previous-ga*c2/(4*y[2*J-1]*y[2*J-1]))
            right.append(ga*dx/4)
        ga=ga*c2
    return left+right

def deriv(y,t):
    q=[Jet(a,[A(int(i==j)) for j in range(len(y))]) for i,a in enumerate(y)]
    G=system(q,t)
    return column([g.b for g in G]),Mat([g.d for g in G])

def solve(y,t):
    for _ in range(15):
        F,M=deriv(y,t)
        if all(abs(x)<A('1e-251') for x in F.entries()):
            break
        y=[x.mid() for x in (column(y)-M.solve(F)).entries()]
    return y

def farey_test(x,cap):
    # The proposed endpoints are validated by their determinant and denominator sum.
    mid=Q(str(x.mid().fmpq()))
    best=mid.limit_denominator(cap)
    a,b=best.numerator,best.denominator
    assert b>1
    sign=1 if mid>best else -1
    d=cap-((cap+sign*pow(a,-1,b))%b)
    c=(a*d+sign)//b
    if sign<0:
        a,b,c,d=c,d,a,b
    assert 0<b<=cap and 0<d<=cap and b+d>cap and b*c-a*d==1
    assert a<b*x and d*x<c

def cubic(y,t,w,delta):
    xi=w+[delta]
    Y=[Jet(Jet(a,[b]),[Jet(b,[A(0)])]) for a,b in zip(y,xi)]
    return sum(c*g.d[0].d[0] for c,g in zip(xi,system(Y,t)))/6

def tied(y,t,lam,d,dir0,r):
    alpha0=lam/(2*(lam+d))
    if r>1-alpha0:
        m=1-r
        mix=A(1)
    else:
        assert alpha0<r<1-alpha0
        m=-lam*(1-2*r)/(2*d)
        mix=m+r
    w=[-m*b for b in dir0]
    G=(lam*(r*(1-r)+(1-2*r)*m)+d*m*m)/2
    B=(1-mix)*cubic(y,t,w,-r)+mix*cubic(y,t,w,1-r)
    assert 0<mix<=1 and G>0
    return G,B

def verify(y,t):
    # Certify F=0 by a contraction on the sup-norm ball of radius r.
    J=len(y)//2
    n=len(y)
    y=[x.mid() for x in y]
    r=A(1)/(10**230)
    box=[x+A(0,r.upper()) for x in y]
    F,M=deriv(y,t)
    _,D=deriv(box,t)
    C=M.inv()
    assert all(abs(x)<r/4 for x in (C*F).entries())
    assert all(sum(abs(b-int(i==k)) for k,b in enumerate(row))<A(1)/4
               for i,row in enumerate((C*D).tolist()))
    system(box,t,True)
    x=box[-1]
    assert 0<4*t*(sum(box[:J])+box[2*J-1])**2<1
    assert A('0.00005')<x<A('0.026')
    farey_test(x,10**100)
    # Hessian of the continuous stationary objective, with its x-row last.
    H=Mat([row[:-1] for row in D.tolist()[:-1]])
    B=column([row[-1] for row in D.tolist()[:-1]])
    for k in range(1,2*J+1):
        assert Mat([row[:k] for row in H.tolist()[:k]]).det()>0
    lam=-D[n-1,n-1]
    d=(B.transpose()*H.solve(B))[0,0]
    assert A('7e-8')<lam<A('0.00029')
    assert A('0.006')<d<A('0.29')
    assert lam/(2*(lam+d))<A('0.002')
    if J>=3:
        assert x>A('0.005') and lam<A('0.00009') and lam/(2*(lam+d))<A('0.001')
    for r in (1-x/2,(1-x)/2):
        G,V=tied(box,t,lam,d,H.solve(B).entries(),r)
        assert A('0.997')<(G-V)/G<A('1.065')
    return x,lam,d

def check_rows():
    for J,lo in ((2,12),(3,22),(4,36)):
        hi=17 if J==2 else 68
        y=locate(J,A(1)/hi,asball((Q(11,24)-Q(1,12))**2))
        for K in range(hi,lo-1,-1):
            t=A(1)/K
            y=solve(y,t)
            x,lam,d=verify(y,t)
            if K in (lo,hi):
                print(J,K,'x =',x.str(16),'lambda =',lam.str(12),'d =',d.str(12),flush=True)
        print('PASS',J,'rounds,',hi+1-lo,'block counts',flush=True)

def checks():
    # The rational constants in the shared formulas first arose at 120 bits.
    # Restore module state after this higher-precision run.
    global rho
    saved=(ctx.prec,short.rho,short.f,short.H,low.rho,low.f,rho)
    try:
        ctx.prec=900
        short.rho=low.rho=rho=A(13)/12
        short.f=low.f=A(1)/12
        short.H=rho/2
        check_rows()
    finally:
        ctx.prec,short.rho,short.f,short.H,low.rho,low.f,rho=saved

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled.')
    checks()
