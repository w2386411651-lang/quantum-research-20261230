"""All grid spacings from the coarser certificate. Requires python-flint."""
from verify_grid_continuous import (A,Mat,Q,f,rho,prod,slope2,asball,points,signs,branch,
                                    center,valid)
import verify_analytic_short as coarse
from verify_analytic_low import assess

def eye(n):
    return Mat([[int(i==j) for j in range(n)] for i in range(n)])

def metric(y,t,q,factor):
    J=len(y)//2
    n=3*J-1
    z=(A(11)/24-A(1)/(12*q))**2
    T=coarse.system(y,t,z,True)
    e=Mat([[t.sqrt()],[0],[t.sqrt()],[0],[(1-2*t).sqrt()]])
    P=e*e.transpose()
    I=eye(5)
    B=Mat([[int(i==j and i in (1,3)) for i in range(5)] for j in range(5)])
    G=Mat(n,n)
    ga=A(1)
    for i,(Z,u,v,_,g,m) in enumerate(reversed(T)):
        s=1/(t*g)
        W=(I*Z+P*s+B*v)*factor
        inv=W.inv()
        d=A(1)/(12*q)
        dist=[(f,A(1),A(1))] if i+1<J else [(f,A(1),1-y[-1]),(f+d,1-d,y[-1])]
        for x,x2,weight in dist:
            D=eye(5)
            for a,idx in ((x,0),(x2,2)):
                D[idx,idx]=1-2*a
                D[idx+1,idx+1]=2*a-1
                D[idx+1,idx]=D[idx,idx+1]=2*(a*(1-a)).sqrt()
            # D times the equality vector, before multiplying by sqrt(ga*w)
            out=(I*Z+P*s+B*v-D*B*D*u).inv()*D*e/(2*t.sqrt())
            # 'out' is input in reverse order
            Lin=Mat(5,n)
            def put(k,col):
                for r in range(5):Lin[r,k]=col[r,0]
            put(i,out)
            if i==J-1:put(J+i,B*out+P*out/t)
            else:
                put(J+i,B*out)
                put(2*J+i,P*out)
            if i:
                put(J+i-1,-D*B*D*out)
                put(2*J+i-1,-D*P*D*out)
            G+=(Lin.transpose()*inv*Lin)*(ga*weight)
        c=branch(Z,u,v,t,g)[1]
        ga*=c
    return G,T

def pure(Z,u,v,t,g,d=0):
    if u==0:return True
    ge=branch(Z,u,v,t,g)[0]
    row=(Z,u,v,t,g,ge)
    if slope2(*row,f,f)<0 and slope2(*row,f,(rho/2)**2)<0:return True
    if d>14:
        return False
    l=[Z,u,v,g]
    i=d%4
    x=l[i]
    h=x.rad()/2
    for sig in (-1,1):
        l[i]=x.mid()+sig*h+A(0,h.upper())
        if not pure(*l[:3],t,l[-1],d+1):return False
    return True


def assessbox(Y,t,p,q,seed=None):
    J=len(Y)//2
    assert 0<Y[-1]<A('0.026') and (2*q-1)*Y[-1]<1
    z=(A(11)/24-A(1)/(12*q))**2
    s=coarse.locate(J,t,z) if seed is None else center(J,t,z,seed)
    y=coarse.test(J,t,z,s)
    assert y is not None
    pa=assess(y,t,z) if J>=3 else valid(y,t,A(0),A(1)/q)
    factor=A("1.10")
    G,T=metric(y,t,q,factor)
    s0=1/(t*T[-1][-1])
    diff=(p-pa)*s0
    assert diff>0 and s0>0
    M=G.inv()
    assert M.is_finite() if hasattr(M,'is_finite') else all(a.is_finite() for a in M.entries())
    def rad(i):return (diff*M[i,i]).sqrt()*A("1.001")
    box=y[:2*J]+[1/(t*r[4]) for r in list(reversed(T))[0:-1]]
    for i,x in enumerate(box):
        assert x>0 and diff*M[i,i]>0 and diff*M[i,i]<rad(i)**2
        assert rad(i)<x*A('0.051')
    rat=max(float(rad(i)/x) for i,x in enumerate(box))
    b=[x+A(0,rad(i).upper()) for i,x in enumerate(box)]
    bad=[]
    for i in range(J):
        Z=b[i]
        u=A(0) if i==0 else b[J+i-1]
        v=b[J+i]
        g=1/v if i==J-1 else 1/(t*b[2*J+i])
        ge=branch(Z,u,v,t,g)[0]
        row=(Z,u,v,t,g,ge)
        arg,amin,neg,w,k,h=signs(row)
        if not (Z>u and u>=0 and v>0 and g>0 and arg>0 and amin>0 and neg>0 and w<A("0.50") and k<4):
            bad.append(('shape',i))
        if i<J-1:
            if not pure(Z,u,v,t,g):bad.append(('pure',i))
    assert not bad,bad
    return rat,s

def check():
    for J,lo in ((2,12),(3,22),(4,36)):
        seed=None
        rr=[]
        for K,t,Y,p in points(J,lo):
            q=4 if J>=3 else (19 if K==17 else 2)
            rat,seed=assessbox(Y,t,p,q,None if J==2 and K==16 else seed)
            rr.append(rat)
        assert len(rr)==(18 if J==2 else 69)-lo
        print('PASS',J,lo,'to',17 if J==2 else 68,'; boxes',len(rr),'max relative radius',max(rr))
    print('PASS: all q from each reference size (earlier q checked in vol. 12)')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions on')
    check()
