"""Uniform short-chain bounds for capacity-transition-short.md.

Run python -B verify_transition_short.py. Decimal supplies proposals only.
All checks use exact fractions or outward-rounded integer intervals.
"""
from functools import lru_cache
from fractions import Fraction as Q
from decimal import Decimal, localcontext
from verify_wide import U, I, AD, box, dot
from verify_terminal_pair import seg
from verify_critical_pure import root, newton, rq
from verify_critical_uniform import step, explicit, jets, norm_root
from verify_critical_mix import solve, op, F, FL, FH

ZMAX=Q(1,16900)
ZVAR=seg(0,ZMAX)
TAU=seg(0,'.00004')
L0=Q('.22694')
H0=Q('.22727')
VL,VH=Q('.51220'),Q('.51222')
Y=[seg('1.0322','1.03255'),seg('.22658','.22730'),seg('.5121','.5123')]


def jac(y,s,DU):
    # Only the Hessian and the weight column are used.
    z,u,v,t,h,x = [AD(a,[box(int(k==i)) for k in range(6)])
                    for i,a in enumerate([*y,TAU,s,F])]
    prev = AD(box(0), [box(0), DU, box(0), box(0), box(0), box(0)])
    g,n,r,q = op.equations([z,u,v,t],h,prev,x)
    rows = [-n,r,-q]
    return [v.d[:3] for v in rows], [v.d[3] for v in rows]


def deriv_z(y,f=F):
    Z,u,v=y
    A=Z+v-u
    d=(v-u)/Z
    w=4*u*v/(Z*A)
    C=1+f
    p=C*C/4-ZVAR
    a=2*d-(3*C-2+d*C)*w-C*(C-1)*(C-1)*w*w
    b=w*((1+(2-C)*d)*C*w-2*d)
    j=w*w*(2*d-(1+d)*(2-C)*w)
    den=1-w*C*(1-C)+w*(w*(1-C)-2)*p+w*w*p*p
    assert den.lo>0
    return (a+2*p*b+p*p*j)/(A*den*den)


def compare(vl,vh,ul,uh):
    Z=I(root(vh,ul,FL)[0],root(vl,uh,FH)[1])
    u,v=seg(ul,uh),seg(vl,vh)
    E=op.total([1,F],Z,u,v)
    h=(1+F)/2
    x=seg(0,Q(1,130))
    J=op.total([h+x,h-x],Z,u,v)
    eta=seg(0,'.03')
    return J[0]-E[0],J[2]-E[2]+eta*(E[3]-J[3])+(1-J[1])*seg('-.03',1)


def inside(x,a,b):
    assert Q(a)*U<x.lo and x.hi<Q(b)*U


@lru_cache(maxsize=20)
def anchor(n,f):
    # Decimal is only a source of trial points.
    with localcontext() as ctx:
        ctx.prec=60
        trial=newton(n,Decimal(f.numerator)/Decimal(f.denominator))
        xs=[Q(round(x*10**32),10**32) for x in trial]
    v,u=xs[-1],xs[-2]
    assert xs[0]==0 and Q('.509')<v<Q('.514') and Q('.17')<u<Q('.26')
    err=mx=Q(0)
    for i,(a,b) in enumerate(zip(xs,xs[1:])):
        if i<n:
            assert 0<=a<=Q('.56')*b and 0<b<Q('.26')
        z=I(*root(b,a,f))
        R,O=rq(b,a,f,z)
        if i:
            err=Q((R-prior).absmax(),U)+Q('.114')*err
            if i<n:
                err/=Q('.13')
                mx=max(mx,err)
        prior=O
    ev=Q((O-1+1/(4*v*v)).absmax(),3*U)
    eu=(err+Q('.1')*ev)/Q('.09')
    assert ev+eu+mx/Q('.44')<Q('1e-23')
    w=U//10**22
    u,v=box(u)+I(-w,w),box(v)+I(-w,w)
    inside(u,L0,H0)
    inside(v,VL,VH)
    if n==6 and f==FL:
        z=z+I(-2*w,2*w)
        h=(1+f)/2
        g=op.total([h,h],z,u,v)[0]-op.total([1,f],z,u,v)[0]
        inside(g,'.000019','.000021')
    return [box(0)]+[box(x)+I(-w,w) for x in xs[1:]]


def pure():
    # J=1 readout equation on 1/2 <= v <= .515.
    for v,sign in [(Q('.5'),1),(Q('.515'),-1)]:
        z=I(root(v,0,FL)[0],root(v,0,FH)[1])
        assert (sign*(rq(v,0,F,z)[1]-1+1/(4*v*v))).lo>0
    assert compare(Q('.5'),Q('.515'),0,0)[0].hi<-U//10
    v=Q('.509')
    w=Q('.514')
    y=Q('.17')
    assert compare(v,w,y,y)[0].lo>-6*U//100
    assert compare(v,w,y,Q('.228'))[1].lo>U//3
    # Endpoint bounds and the smallest mixed length.
    for n in range(5,13):
        for f in (FL,FH):
            anchor(n,f)
    z=I(root(VH,L0,FL)[0],root(VL,H0,FH)[1])
    inside(z,'1.03230','1.03245')
    inside(deriv_z(Y),'-.008','-.0009')
    assert Q('.008')*ZMAX<Q('.000019')
    print('Pure bounds, length comparison and 16 endpoint roots passed.')


def mixed():
    # Q'_N in [-.125,-.027] by the prefix lemma at x>=.16.
    assert Q('.22658')/Q('1.05')>Q('.16')
    assert Q('.063')-Q('.155')*Q('.22730')>Q('.027')
    H,b=jac(Y,seg(0,Q(1,130)),seg('-.125','-.027'))
    y=solve(H,b)
    inside(y[0],0,'.35')
    inside(y[1],3,'6.2')
    inside(y[2],0,'.08')
    inside(dot(b,y),2,5)
    for l,h,i,C in [('1.03230','1.03245',0,'.35'),(L0,H0,1,'6.2'),(VL,VH,2,'.08')]:
        inside(seg(l,h)-TAU*seg(0,C),Q(Y[i].lo,U),Q(Y[i].hi,U))
    assert Q('1.1')*(Q('.092369')-FL)<2*Q('.00004')
    assert 4*Q('.515')*Q('.228')/(1+Q('.5')-Q('.228'))<Q('.43')
    assert 4*Q('.515')*Q('.228')*Q('1.11')<2*(Q('.5')-Q('.228'))
    print('All mixed-box bounds passed. Uniform negative gap slope below -2.')




def time_derivative(n,fl,fh,s):
    a,b=anchor(n,fl),anchor(n,fh)
    knots=[I(min(x.lo,y.lo),max(x.hi,y.hi)) for x,y in zip(a,b)]
    v,u=knots[-1],knots[-2]
    Z=norm_root(v,u,fl,fh)
    f=seg(fl,fh)
    gp=1/v+4*op.total([1,f],Z,u,v)[0]
    coeff=[None]*(n+1)
    for i in reversed(range(1,n+1)):
        coeff[i],phi=step(knots[i],knots[i-1],gp,fl,fh)
        gp+=4*phi
    e=d=w=shift=box(0)
    for i in range(1,n):
        B,_,M,_,Qf,_,Q1,L=coeff[i]
        A,P,_,Rf,_,R1,_,_=coeff[i+1]
        D=P+M-B*e
        assert D.lo>0
        e,d,w=A/D,(B*d+Qf-Rf)/D,(B*(w+shift)+Q1-P*L-R1)/D
        shift=L
    B,_,M,_,Qf,_,Q1,L=coeff[n]
    Pu,Pf=-M+B*e,Qf+B*d
    Pt=B*(w+shift)+Q1-Pu*L
    z,x,y,r=jets([Z,u,v],f)
    phi,X,R,O=op.total([1,r],z,x,y)
    P=AD(box(0),[box(0),Pu,box(0),Pf])
    residual=[1-X,R-P,1-O-1/(4*y*y)]
    mat=[t.d[:3] for t in residual]
    k=[t.d[3] for t in residual]
    gap=op.total([(1+r)/2+s,(1+r)/2-s],z,x,y)[0]-phi
    g=1/v
    E,L=explicit([z,x,y],g,f)
    W=explicit([z,x,y],g,f,half=s)[0]
    c=[E.d[0],E.d[1]-Pt,E.d[2]+L.v/(2*v*v)]
    Gf=gap.d[3]-dot(gap.d[:3],solve(mat,k))
    Gt=W.v-E.v-dot(gap.d[:3],solve(mat,c))
    return Gf,Gt


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled.')
    pure()
    mixed()
    for n in range(6,13):
        Gf,Gt=time_derivative(n,FL,FH,seg(0,Q(1,130)))
        inside(Gf,'-.87','-.68')
        inside(Gt,'.18','1.35')
    print('PASS: J=1..13, including signs of both derivatives for J=7..13.')
