"""Residue thresholds for all n>=10^15 in the four two-round mixed families.

Only Python's standard library and adjacent verification modules are used.
Run python -B verify_capacity_residue.py with assertions enabled.
verify(K) returns an outward-rounded interval enclosing H_K.
"""

from fractions import Fraction as Q
from verify_wide import box,I,U,AD,dot,inverse
from verify_capacity_exceptions import evaluate
from verify_capacity_mixed import certify as root_m,grid as grid_m
from verify_capacity_57 import certify as root_57
from verify_capacity_57_grid import verify as grid_57

L_MAP={19:2,27:3,42:5,57:7}
HH=U//10**15
RR=U//(2*10**12)

def data(K,L):
    if K==57:
        X=root_57()
    else:
        X=root_m(K)
    Z,m,nu,f,theta=X
    p=1-2*(L+f)/K
    WE,_,E2=evaluate(K,L,Z,m,f)
    WF,_,F2=evaluate(K,L,Z,m,f,0)
    assert E2.hi<0<F2.lo and WE.lo<=0<=WE.hi and WF.lo<=0<=WF.hi
    # Unnormalized coefficient; theta is the normalized F mass.
    a=-E2/(F2-E2)
    return [Z,m,a],f

def system(K,L,Y,f,j,h):
    Z,m,al=Y
    E=evaluate(K,L,Z,m,f)
    F=evaluate(K,L,Z,m,f,j,h)
    b=[s+al*(t-s) for s,t in zip(E,F)]
    return [E[0]-F[0],b[1],b[2]],b[0]

def adcase(Y,f,h):
    return [AD(v,[box(int(i==j)) for j in range(5)])
            for i,v in enumerate([*Y,f,h])]

def contract(K,L,X,fc,j):
    Y=[t+I(-RR,RR) for t in X]
    f=fc+I(0,2*HH)
    h=I(0,HH)
    z,m,a,fe,he=adcase(Y,f,h)
    G,W=system(K,L,[z,m,a],fe,j,he)
    J=[t.d[:3] for t in G]
    M=inverse(J)
    # X encloses the center. This tests all f,h parameters at once.
    residual,_=system(K,L,X,f,j,h)
    corr=max(dot(row,residual).absmax() for row in M)
    slope=max(sum((int(i==j)-dot(row,col)).absmax()
                        for j,col in enumerate(zip(*J))) for i,row in enumerate(M))
    deriv=max(sum(dot(row,col).absmax() for col in zip(*[g.d[3:] for g in G]))
              for row in M)
    assert 5*corr<RR and 100*slope<U and 50*deriv<343*U
    p=1-2*(L+f)/K
    r=4*f*(1-f)/K
    Z,mu,alpha=Y
    nu=(W.v+Z+1-mu*r)/(p*p)
    assert alpha.lo>0 and alpha.hi<U and (nu*p-mu).lo>0
    assert (Z-mu).lo>0 and mu.lo>0 and p.lo>0
    assert 0<f.lo<=f.hi<U and (1-p*p-r).lo>0 and r.lo>0
    assert ((L+f)/(L+1)-h).lo>0 and ((L+f)/(L+1)+h).hi<U
    return Y,f,h,-W.d[3],corr,slope,deriv


def factors(K,L,Y,f,j,h,u):
    # u is the independent signed offset in the curvature argument.
    Z,m,a=Y
    q=L+1
    t=1-2*(L+f)/q
    E=[(-1,L,0),(1-2*f,1,1),(1,K-L-1,0)]
    F=[(t+2*j*h/q,q-j,Q(1,q)),(t-2*(q-j)*h/q,j,Q(1,q)),(1,K-q,0)]
    p=1-2*(L+f)/K
    A=(Z-m)*(Z+1)
    D=Z+1-m
    def branch(parts):
        F=G=H=0
        for t0,c,_ in parts:
            d=1-t0*t0
            den=Z*D-m*d
            F+=c*(D-d)/den
            G+=c*(D+m*d)/den
            H+=c*D*t0/den
        g=H/(G+1)
        phi=(F-g*H)/K
        R=Z-m-m*(Z+1)*g*g
        partial=0
        for t0,c,rate in parts:
            if rate:
                d=A+m*t0*t0
                partial+=4*D*c*rate*(g*(A-m*t0*t0)-R*t0)/(K*d*d)
        S=4*p/(K*phi)+p*p*partial/(phi*phi)-4*m*(1-2*f)/K
        return g,phi,R,S
    SE=branch(E)[3]
    g,phi,R,SF=branch(F)
    x=t-2*u
    d=A+m*x*x
    C=-4*D*(2*g*m*x*(3*A-m*x*x)+R*(A-3*m*x*x))/(K*d*d*d)
    return a*p*p*C/(phi*phi),(1-a)*SE+a*SF

def digits(x,places):
    unit=U//10**places
    assert x.lo>=0 and x.lo//unit==x.hi//unit
    s=str(x.lo//unit).zfill(places+1)
    return s[:-places]+'.'+s[-places:]


def verify(K,verbose=False):
    assert U==10**110 and HH*10**15==U and RR*2*10**12==U
    L=L_MAP[K]
    if K==57:
        grid_57()
    else:
        grid_m(K)
    X,fc=data(K,L)
    zero=box(0)
    assert all(v.hi-v.lo<=U//10**80 for v in [*X,fc])
    assert RR+U//10**80<U//10**12 and 2*HH<U//10**12
    D0,S0=factors(K,L,X,fc,0,zero,zero)
    H=D0/S0
    assert H.lo>0 and H.hi<U//1000
    checks=[]
    for j in range(L+1):
        Y,f,h,adS,corr,slope,deriv=contract(K,L,X,fc,j)
        # The grid maximization result is invoked only for compatible
        # integer pairs. The same equations extend to this real rectangle.
        args=[AD(v,[box(int(i==k)) for k in range(6)])
              for i,v in enumerate([*Y,f,h,I(-HH,HH)])]
        D,S=factors(K,L,args[:3],args[3],j,*args[4:])
        assert 0<D.v.lo<=D.v.hi<U//1000
        assert U<S.v.lo<=S.v.hi<3*U and U<adS.lo<=adS.hi<3*U
        assert (adS-S.v).lo<=0<=(adS-S.v).hi
        assert sum(v.absmax() for v in S.d)<U
        assert sum(v.absmax() for v in D.d)<U
        assert D.v.lo<=D0.lo<=D0.hi<=D.v.hi
        assert S.v.lo<=S0.lo<=S0.hi<=S.v.hi
        assert j*(L+1-j)<=2*(L+1)
        checks.append((corr,slope,deriv))
    assert Q(343,50)/(1-Q(1,100))<7
    assert 2*14*(1+Q(1,1000))<40 and 40*10**12<10**15
    if verbose:
        print("K =",K,", all",len(checks),"residue classes passed")
        for name,value,d in [("alpha",X[2],25),("S",S0,25),("D",D0,25),("H",H,60)]:
            print(name,digits(value,d))
        print("PASS: local root for n>=10^15 and scaled remainder <=40/n")
    return H


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    for k in L_MAP:
        verify(k,True)
