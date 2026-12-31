"""Exact lower bounds on the trade-off in per-round address limits."""
from verify_spread_threshold import B, create, dual
from verify_spread_prefix import prefix

# Bounds on prefix cost (lower), terminal benefit (upper), integer factor.
TABLE=[('.292','.03586',8),('.292','.03461',8),
       ('.124','.002420',51),('.103','.002869',35),('.103','.001697',60)]

def transfer(c,both,Y,i):
    out,tr,E,F=c.residual(Y[:-1],Y[-1],both)
    dual(c,both,Y)
    assert c.A>B(".006") and c.S>0
    Z,u,v=Y[2*c.j-2:2*c.j+1]
    s=Y[-1]
    if both:
        assert 0<Y[-2]<1 and F[2]>E[2] and E[2]<1
    else:
        assert F[0]>E[0]
    assert all(x>0 for x in (E[0],F[0],E[1],F[1]))
    assert F[0]**2/4>1 and 0<c.f<s<s+1/B(c.n)<c.rho/2
    f,t,rho=c.f,c.t,c.rho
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
    hp=rho*rho/4
    Dmin=(Z*a)**2*(1-w/4)**2
    slope=max(C1+2*C2*ph,C1+C2*(hp+ph))*(rho-2*s)/Dmin
    limit=(c.A+c.S*(c.K-1).sqrt())**2
    T=slope*limit/(value*value)
    ce=prefix(c,Y,tr,skip_first=True)
    ss=1/(2*c.t.sqrt()*tr[0][0])
    lower=[]
    for (cv,lam,omega),row in zip(ce,tr):
        p,C,x,y,l,L,H,mu,nu,R,t0,det=row
        Z=l*ss/L
        u=Z*nu/(c.d*y+c.k*(nu-c.lam*mu))
        pp=c.A*p+c.S*C*x
        sn=H*p*ss/(L*pp)
        lower.append((Z-u)*4*cv*(1-lam)/(Z*(c.K/sn)))
        ss=sn
    first=4*c.t*ss*(c.A-B(".006"))
    lower.append(first)
    low,high,factor=TABLE[i]
    assert 0<T<B(high)
    assert min(lower)>B(low)>factor*B(high)
    print('n',c.n,'min prefix >',low,'terminal <',high,
          'ratio >',factor,'sum multipliers',c.j-1,c.ceiling)
    for q in (1,10,100,1000):
        d=(c.n*q*Y[-1]).ceil().unique_fmpz()
        assert d is not None
        print('  q',q,'min total',(c.j-1)*(c.m-c.n)*q+int(d))

if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions enabled')
    for i in range(5):
        c,b=create(i)
        Y=c.enclose(b)
        transfer(c,b,Y,i)
    print('PASS: unique optimal schedules for five cases and all integer scales.')
