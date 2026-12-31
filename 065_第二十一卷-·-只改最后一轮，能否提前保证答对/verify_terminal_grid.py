"""All grid scales, ratio 13/12. See capacity-terminal-grid.md."""
from verify_terminal_pair import part,total,f,rho,seg
from verify_wide import I,U,box,AD,inverse,dot
from fractions import Fraction as Q
def equations(Y,s,prev):
    Z,u,v,t=Y
    E=total([1,f],Z,u,v)
    F=total([rho/2+s,rho/2-s],Z,u,v)
    p,X,R,O=[a+t*(b-a) for a,b in zip(E,F)]
    return [F[0]-E[0],X-1,R-prev,O-1+1/(4*v*v)]
def derive(Y,s,prev):
    Z,u,v,t,x=[AD(a,[box(int(k==j)) for k in range(5)]) for j,a in enumerate([*Y,s])]
    B=AD(box(0),[box(0),prev,box(0),box(0),box(0)])
    A=equations([Z,u,v,t],x,B)
    return [a.d[:4] for a in A],[a.d[4] for a in A]

def verify(x0,deriv,N=32):
    center=[box(Q(x)) for x in ('1.029080','.229270','.511315','.001895')]
    radius=U*70//10**6
    Y=[x+I(-radius,radius) for x in center]
    slopes=corrections=0
    for i in range(N):
        s=seg(Q(i,24*N),Q(i+1,24*N))
        J,_=derive(Y,s,deriv)
        M=inverse(J)
        slope=max(sum((a-dot(row,col)).absmax() for col,a in
                    zip(zip(*J),[int(k==j) for k in range(4)])) for j,row in enumerate(M))
        h=box(Q(2*i+1,48*N))
        _,g=derive(center,s,deriv)
        residual=equations(center,h,x0)
        corr=max((dot(row,residual)+dot(row,g)*(s-h)).absmax() for row in M)
        slopes=max(slopes,slope)
        corrections=max(corrections,corr)
    print('terminal',N,slopes/U,corrections/radius)
    assert 10*slopes<U and 4*corrections<radius
    assert 0<Y[-1].lo<Y[-1].hi<U
    for x,a,b in zip(Y,['1.02900','.22918','.51123','.001825'],['1.02916','.22935','.51140','.001965']):
        y=seg(a,b)
        assert y.lo<=x.lo<=x.hi<=y.hi
    assert Q(11,10**9)*576<Q('.0037')*Q('.001825')
    assert Q(22,10**9)*576>Q('.00625')*Q('.001965')

if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions enabled')
    verify(seg('.0564209637','.0564209683'),seg('-.05243','-.05209'))
    print("PASS full terminal rectangle, all odd and even scales")
