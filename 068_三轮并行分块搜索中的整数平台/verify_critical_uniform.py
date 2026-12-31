"""Verified first t=1/K derivative of the pure-E crossing.

Run python -B verify_critical_uniform.py. Standard library and sibling modules.
Decimal simply proposes a short chain. Rational and integer interval operations
check its residual, the tail estimate, and all derivative enclosures.
"""
from fractions import Fraction as Q
from decimal import Decimal, localcontext
from verify_wide import I, U, box, AD, dot
from verify_terminal_pair import seg, total
import verify_critical_mix as mix
from verify_critical_pure import newton

CAP = Q('.56')
NARROW = (Q('.09236508544134287880'), Q('.09236508544134287882'))
START, STOP = Q('.0923644'), Q('.0923651')
MAX_S = Q(1,130)


def norm_root(v,u,fl,fh):
    """Solve X=1 by monotone endpoint comparison."""
    def fine(i,j,f):
        lo,hi = 102*U//100,106*U//100
        assert mix.op.sign(lo,i,j,f)>0>mix.op.sign(hi,i,j,f)
        while hi-lo>U//10**30:
            mid=(lo+hi)//2
            if mix.op.sign(mid,i,j,f)>0:
                lo=mid
            else:
                hi=mid
        return lo,hi
    return I(fine(v.hi,u.lo,fl)[0],fine(v.lo,u.hi,fh)[1])


def explicit(y,g,f,scale=box(1),half=None):
    """First t coefficient of V/4 and of 1-c. scale=1/s for the far tail."""
    Z,u,v=y
    a = Z+v-u
    h = (1+f)/2
    xs = [1,f] if half is None else [h+half,h-half]
    Y = sum(x*(a+2*u*(1-x))/(Z*a-4*u*v*x*(1-x)) for x in xs)
    L = Z*(g+2*scale*Y)
    return -L*(g+2*scale*Y)/4,L


def jets(y,f):
    return [AD(x,[box(int(i==j)) for i in range(4)]) for j,x in enumerate([*y,f])]


def step(v,u,g,fl,fh,scale=box(1)):
    F=seg(fl,fh)
    z=norm_root(v,u,fl,fh)
    Z,x,y,f=jets([z,u,v],F)
    phi,X,R,A = total([1,f],Z,x,y)
    assert X.d[0].hi<0
    def elim(a,j):
        return a.d[j]-a.d[0]*X.d[j]/X.d[0]
    B,P,H,Rf,Qf=elim(A,1),elim(R,1),-elim(A,2),elim(R,3),elim(A,3)
    E0,L=explicit([Z,x,y],g,F,scale)
    R1=E0.d[1]+R.d[0]*E0.d[0]/X.d[0]
    Q1=-E0.d[2]+A.d[0]*E0.d[0]/X.d[0]
    return (B,P,H,Rf,Qf,R1,Q1,v*L.v),phi.v


def early():
    assert Q('.232')*CAP**31<Q('1e-8')
    assert (1+STOP)/Q('.91')<Q('1.25')
    a=seg(0,'1e-8')
    (B,P,H,_,_,R1,Q1,L),_=step(a,a,seg(0,5),START,STOP,seg(0,1))
    mix.inside(B,seg(0,'.11'))
    mix.inside(P,seg('.13','.14'))
    mix.inside(H,seg('.13','.14'))
    assert max(R1.absmax(),Q1.absmax())<3*U and 0<=L.lo<=L.hi<Q('1e-7')*U
    assert Q('.26')-Q('.11')*CAP>Q('.19') and Q('.11')/Q('.19')<Q('.6')
    assert (6+Q('.11')*Q('2e-7')+Q('.14')*Q('1e-7'))/Q('.19')<40
    assert 640*Q(34,33)**2<1000 and 61*Q('1e-7')<Q('1e-5')


def tube(m,fl,fh):
    """All prefixes of length >=m, evaluated on their last m steps."""
    F=seg(fl,fh)
    with localcontext() as ctx:
        ctx.prec=57
        center=(fl+fh)/2
        p=newton(m,Decimal(center.numerator)/Decimal(center.denominator))
        v=[box(Q(round(t*10**30),10**30)) for t in p]
    assert len(v)==m+2 and v[0].lo==v[0].hi==0
    d=[0,Q((CAP*v[1]).hi,U)]
    for i in range(1,m+2):
        a,b=v[i],v[i-1]
        if i<=m:
            assert 0<a.lo<=a.hi<mix.TOP*U and 0<=b.lo<=b.hi<=CAP*a.lo
        z=norm_root(a,b,fl,fh)
        _,_,R,A=total([1,F],z,b,a)
        if i>=2:
            e=Q((R-prev).absmax(),U)+Q('.12')*d[-1]
            if i<=m:
                d.append(e/Q('.13'))
        prev=A
    res=max(e,Q((A-1+1/(4*a*a)).absmax(),U))
    y0=[z,b,a]
    H=mix.jac(mix.Y,box(0),box(0),F)[0]
    cols=[mix.solve(H,[box(int(i==j)) for i in range(3)]) for j in range(3)]
    assert max(sum(x.absmax() for x in row) for row in zip(*cols))<10*U
    Y=[x+seg(-10*res,10*res) for x in y0]
    for x,X in zip(Y,mix.Y):
        mix.inside(x,X)
    h=[0]*(m+1)
    h[m]=10*res
    for i in range(m,1,-1):
        h[i-1]=d[i]+CAP*h[i]
    T=[box(0)]
    for i in range(1,m+1):
        x=v[i]+seg(-h[i],h[i])
        T.append(I(max(0,x.lo),x.hi))
    T[0]=I(0,(CAP*T[1]).hi)
    return Y,T


def derivatives(m,fl,fh,s):
    assert m in (32,59) and START<=fl<fh<=STOP
    F=seg(fl,fh)
    Y,T=tube(m,fl,fh)
    Z,u,v=Y
    g=1/v
    gp=g+4*total([1,F],Z,u,v)[0]
    coef=[None]*(m+1)
    for i in range(m,0,-1):
        coef[i],phi=step(T[i],T[i-1],gp,fl,fh)
        gp=gp+4*phi
    e,d,w=seg(0,CAP),seg(-400,400),seg(-1000*(m+1)**2,1000*(m+1)**2)
    shift=seg(0,'.00001')
    for i in range(1,m):
        B,P,H,Rf,Qf,R1,Q1,L=coef[i]
        B2,P2,_,Rf2,_,R2,_,_=coef[i+1]
        D=P2+H-B*e
        assert D.lo>0
        e,d,w=B2/D,(B*d+Qf-Rf2)/D,(B*(w+shift)+Q1-P2*L-R2)/D
        shift=L
    B,P,H,Rf,Qf,R1,Q1,L=coef[m]
    du,df=-H+B*e,Qf+B*d
    dt=B*(w+shift)+Q1-du*L
    z,x,y,f=jets(Y,F)
    phi,X,R,A=total([1,f],z,x,y)
    p=AD(box(0),[box(0),du,box(0),df])
    residual=[1-X,R-p,1-A-1/(4*y*y)]
    mat=[r.d[:3] for r in residual]
    k=[r.d[3] for r in residual]
    gap=total([(1+f)/2+s,(1+f)/2-s],z,x,y)[0]-phi
    b=gap.d[:3]
    E0,L=explicit([z,x,y],g,F)
    E1=explicit([z,x,y],g,F,half=s)[0]
    c=[E0.d[0],E0.d[1]-dt,E0.d[2]+L.v/(2*v*v)]
    Gf=gap.d[3]-dot(b,mix.solve(mat,k))
    Gt=E1.v-E0.v-dot(b,mix.solve(mat,c))
    return Gf,Gt,-Gt/Gf


def main():
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    early()
    lo,hi=NARROW
    assert lo<Q('.092365085441342878802127')
    assert hi>Q('.092365085441342878810680')
    assert lo-Q('.011')*MAX_S**2>START and hi<STOP
    for i in range(7):
        a=START+(STOP-START)*i/7
        b=START+(STOP-START)*(i+1)/7
        F,T,R=derivatives(32,a,b,seg(0,MAX_S))
        mix.inside(F,seg('-.84','-.71'))
        mix.inside(T,seg('.48','1.01'))
        mix.inside(R,seg('.57','1.43'))
    print('PASS all J>=33, 0<=z<=1/16900: .57 < df/dt < 1.43')
    F,T,R=derivatives(32,lo,hi,box(0))
    mix.inside(F,seg('-.771749','-.771747'))
    mix.inside(T,seg('.7368','.7374'))
    mix.inside(R,seg('.9548','.9554'))
    print('PASS all J>=33, z=0: .9548 < df/dt < .9554')
    F,T,R=derivatives(59,lo,hi,box(0))
    mix.inside(F,seg('-.771747817','-.771747816'))
    mix.inside(T,seg('.7371062473','.7371062474'))
    mix.inside(R,seg('.95511283849','.95511283851'))
    print('PASS all J>=60, z=0: .95511283849 < df/dt < .95511283851')


if __name__=='__main__':
    main()
