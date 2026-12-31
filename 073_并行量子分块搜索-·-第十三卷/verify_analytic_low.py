"""Point certificates below the parity transition. Run with assertions enabled."""
from verify_analytic_short import (A,Q,Jet,asball,center,locate,system,branch,test,signs,f,rho)

def slope(Z,u,v,t,g,ge):
    a=Z+v-u
    p=Jet(f,[A(1)])
    D=(Z*a)**2-4*u*v*Z*a*(rho-rho**2+2*p)+(4*u*v)**2*p*(1-rho+p)
    L=Z*a*(rho-rho**2+2*p)-8*u*v*p*(1-rho+p)
    R=Z*a*rho-4*u*v*p*(2-rho)
    T=Z*a*rho**2-8*u*v*p*(rho-2*p)
    N=g*D+4*(a*R+(u-v)*L)-4*t*(g*v*(Z-u)*L+a*T)
    D=(1+t*Z*g)*D+4*t*u*(Z+v)*L
    return (N-ge*D).d[0]

def assess(y,t,z):
    J=len(y)//2
    assert 0<y[-1]<1,('weight',y[-1])
    ga=A(1)
    for i,row in enumerate(reversed(system(y,t,z,True))):
        Z,u,v,_,g,ge=row
        assert Z>u and u>=0 and v>0 and g>0 and ge>0
        arg,amin,neg,w,k,h=signs(row)
        assert arg>0 and amin>0 and neg>0 and w<A('0.4') and k<2, ('reduction',i,signs(row))
        cur=branch(Z,u,v,t,g)
        if i==J-1:
            assert h<0,('h',i,h)
            F=branch(Z,u,v,t,g,z)
            cur=[a+y[-1]*(b-a) for a,b in zip(cur,F)]
        else:
            assert u==0 or h>0 or slope(*row)<0, ('slope',i,h,slope(*row))
            assert ge>branch(Z,u,v,t,g,A(0))[0], ('E',i)
        pi=t*ga*cur[1]*g*g/4
        bi=ga*cur[4]
        assert pi>0 and bi>0 and 1-pi-bi>0, ('mass',i,pi,bi,1-pi-bi)
        ga*=cur[1]
    P=4*(sum(y[:J])+y[2*J-1])**2*t
    assert 0<P<1
    return P

def checks():
    for J,lo in ((3,22),(4,36)):
        starts=[None]*4
        for K in range(68,lo-1,-1):
            t=asball(Q(1,K))
            prob=[]
            for q in range(1,5):
                z=asball((Q(11,24)-Q(1,12*q))**2)
                try:
                    y=locate(J,t,z) if K==68 else center(J,t,z,starts[q-1])
                    sol=test(J,t,z,y)
                    assert sol
                    prob.append(assess(sol,t,z))
                    starts[q-1]=y
                except Exception:
                    print('failure',J,K,q,flush=True)
                    raise
            assert all(x<y for x,y in zip(prob,prob[1:])),(J,K,prob)
            if K in (lo,68):print('J,K',J,K,'success',prob,flush=True)
        print('PASS',J,'rounds',lo,'..68:',4*(69-lo),'solutions',flush=True)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions on')
    checks()
