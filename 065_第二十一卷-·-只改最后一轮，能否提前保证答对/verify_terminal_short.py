"""Sanity checks for the fixed-depth reversal and the single-slot asymptotic.
The large J test is a numerical cross-check, not an error certificate.
"""
from decimal import Decimal as D,localcontext
from fractions import Fraction as Q
from math import gcd
from parallel_curve import turn
from verify_terminal_narrow import single_gain
def dec(x):return D(x.numerator)/D(x.denominator)

def upper(n,J):
    r=D(1)/n
    s,e=r.sqrt(),(1-r).sqrt()
    best=D(0)
    for j in range(J):
        a,t=turn(n,1,j)
        if 2*a<1:break
        co,si=dec(a),dec(t)*D(n-1).sqrt()
        b=2*si
        c=2*co-1
        u=2*s*(J-j-1)
        if not u:
            x=D(1)
        else:
            h=u*u+2*s*u+r/(1-r)
            center=s*(2*r-1)/(e*e*u)
            A=s+b*e
            y=center+A*h.sqrt()/(e*u*(A*A+c*c*e*e).sqrt())
            x=max(1-4*r,min(D(1),y))
        k=1+(x-1)/(2*r)
        g=2*r+s*(1+x)*u
        v=(1-e*e*x*x)*u*u+4*r*s*(1+x-k)*u+4*r*r
        assert abs(v-((s*u)**2+g*g-2*k*s*u*g))<D('1e-42')
        if u:assert abs(v-h+e*e*u*u*(x-center)**2)<D('1e-42')
        w=u*u+2*g+4*(1-co)+1+2*c*v.sqrt()+2*b*e*(x*u+2*s)
        best=max(best,w)
    return best.sqrt()-2*s*J

def verify():
    with localcontext() as ctx:
        ctx.prec=80
        counts=0
        for n in range(2,130):
            r=D(1)/n
            B,H=single_gain(n)
            assert (H==0)==(n==8)==(n//gcd(n,4)==2)
            assert abs(upper(n,1)-((1+8*r).sqrt()-2*r.sqrt()))<D('1e-68')
            prev=D(1)
            for j in (1,2,5,10,25,100,1000,10**5,10**9):
                a=upper(n,j)
                assert prev+D('1e-48')>=a>D('0.1')
                prev=a
                if n==8:assert abs(a-D('.5').sqrt())<D('1e-50')
                counts+=1
            coeff=2*r.sqrt()*(upper(n,10**18)-upper(n,2*10**18))*2*10**18
            assert abs(float(coeff)-H)<1.e-12,(n,coeff,H)
            if n in (2,4,5,8,16,64):
                print('n',n,'B',B,'D',H,'extrapolated D',float(coeff))
        print('PASS',counts,'single-slot checks')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions enabled')
    verify()
