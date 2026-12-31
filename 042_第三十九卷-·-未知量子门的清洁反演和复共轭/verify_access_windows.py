"""Real-parameter certificates with and without access to a large block."""
from math import comb
from flint import arb as R,ctx
from verify_access_upper import prefix
from verify_groups_large_lower import calculate
from verify_access_lower import certificate
ctx.prec=256
S,A,T=98301600,147452400,7787
h=1/R(S).sqrt()
beta=2*h.asin()
p=R.pi()/2
delta=T*beta-p
assert 0<delta<beta/2
def finish(K, S, h, xi, data):
    x,y,whole,u,v,last = data
    d = R(K-1).sqrt()*h
    c = (1-R(K)/S).sqrt()
    g = (1-h*h).sqrt()
    q,z = d*whole/g,c*whole/g
    assert q>0 and z>0 and (x*x+y*y+q*q+z*z).contains(1)
    for (i,j),coef in zip(last,(xi,R(1)),strict=True):
        amp = h*(i*x+j*y)+d*coef*q+c*z
        x -= 2*h*amp*i
        y -= 2*h*amp*j
        q = ((coef*q-2*d*amp)**2+(1-coef*coef)*q*q).sqrt()
        z = abs(z-2*c*amp)
        assert q>0 and z>0 and (x*x+y*y+q*q+z*z).contains(1)
    cross = u*x+v*y
    inter = x*x+y*y-q*q/(K-1)
    alpha = 1/(1-cross)
    weight = 1/(1+(S-1)*alpha*(inter-cross))
    assert 0<alpha<1 and 0<weight<1
    assert (alpha*cross+1-alpha).contains(0)
    assert (weight*(alpha*inter+1-alpha)-(1-weight)/(S-1)).contains(0)
    return -cross,inter



def test(m,extra,large):
    K=R(S)/m
    kappa=(K-1)*h
    lam=2*(1/R(A).sqrt()).asin()/beta if large else R(0)
    E=p*(1-lam**2)/4+(1+lam**2)*(2*p*lam).sin()/(8*lam) if large else p/2
    a=4*kappa/(2*E+3*kappa)
    eps=h*(a+R(str(extra))*h)
    xi=(5-(2-a)**2)/4
    assert 0<a<1 and 0<xi<1
    if large:
        data=prefix(T,beta,lam,eps,p)
    else:
        g=(1-h*h).sqrt()
        # The angle here is eps*(i-1/2)*beta
        omega=eps*beta/2
        gamma=2*(g*omega.cos()).acos()
        assert 0<T*gamma<2*p
        mu=(gamma/2).sin()
        rho=g*omega.sin()/mu
        phi=2*(T-2)*omega
        angle=(T-2)*gamma
        x=phi.cos()*angle.cos()+rho*phi.sin()*angle.sin()
        y=phi.sin()*angle.cos()-rho*phi.cos()*angle.sin()
        z=h*angle.sin()/mu
        last=[(((2*i-1)*omega).cos(),((2*i-1)*omega).sin()) for i in (T-1,T)]
        data=x,y,z,R(1),R(0),last
    B,D=finish(K,S,h,xi,data)
    print(m,extra,B.str(8),D.str(8),(D+B).str(8))
    return B,D

if __name__=="__main__":
    if not __debug__: raise SystemExit("keep assertions enabled")
    B0,D0=test(73906,"0.048",False)
    B1,D1=test(26148,"0.04",True)
    assert min(B0,D0,B1,D1)>R("1.49e-15")
    assert calculate(S,T,3000,1331)>R(".00078")
    x,y=certificate(S,A,3792,T,3000)
    assert x-y>R(".000024")
    assert S//1331==73855 and S//3792==25923
    m,d,b=47952,21804,1025
    assert 2*m*b==S and m-d>=26148 and m+d<=73855
    count=comb(d,b)**2//(b*(d-b)+1)
    assert 871*10**3577<count<872*10**3577
    print("PASS: real-parameter windows; count lower bound",str(count)[:14],"digits",len(str(count)))
