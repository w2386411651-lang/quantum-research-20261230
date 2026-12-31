"""Rigorous finite plateaus for parallel partial search.
Python 3.11+ and python-flint 0.9.0, assertions required.
"""
from verify_band_four import A,Mat,Q,asball,hull,sh,ratio,ctx
from math import gcd
ctx.prec=240

def root(j,t,z):
    y=sh.center(j,t,None if z is None else z.mid())
    for _ in range(2):
        F,D,_=sh.deriv(y,t,z)
        y=[v.mid() for v in (sh.column(y)-D.solve(F)).entries()]
    F,D,_=sh.deriv(y,t,z)
    C=Mat([[v.mid() for v in line] for line in D.inv().tolist()])
    assert not C.det().contains(0)
    r=A('1e-54')
    x=sh.rect(y,[r]*len(y))
    _,M,_=sh.deriv(x,t,z)
    for i,(v,line) in enumerate(zip((C*F).entries(),(C*M).tolist())):
        assert abs(v)+sum(abs(w-int(i==k)) for k,w in enumerate(line))*r<r
    return x

def prefix(row):
    Z,u,v,t,g,ge=row
    return (Z>u and u>=0 and v>0 and g>0 and ge>0 and
            4*t<=sh.f<=A('.125') and t*v*g<=1 and
            v/Z<=A('.27') and u/Z<=A('.28') and u/v<=A('.57')*(1+t*Z*g))

def accept(x,t,z):
    if not 0<x[-1]<1:return False
    data=sh.system(x,t,z,True)
    Z,u,v,_,g,ge=data[0]
    if not (Z>u and u>0 and v>0 and g>0 and ge>0):return False
    arg,amin,neg,w,k,h=sh.signs(data[0])
    return (arg>0 and amin>0 and neg>0 and w<A('0.4') and k<A('1.5')
            and h>0 and all(map(prefix,data[1:])))

def pure(j,t,b,q):
    y=root(j,t,None)
    data=sh.system(y,t,None,True)
    for i,row in enumerate(data):
        Z,u,v,_,g,ge=row
        if i:
            assert prefix(row)
            continue
        assert Z>u and u>=0 and v>0 and g>0 and ge>0
        arg,amin,neg,w,k,h=sh.signs(row)
        assert arg>0 and amin>0 and neg>0 and w<A('0.4') and k<A('1.5')
        assert u==0 or h>0
        z=asball(Q(1,4*b*b*q*q)) if i==0 and q else A(0)
        assert ge>sh.branch(Z,u,v,t,g,z)[0]
    Z,u,v,_,g,ge=data[0]
    right=sh.branch(Z,u,v,t,g,A(0))[0]-ge
    assert (right>0 if q else right<0)
    return y

def prob(t,y,j):
    x=2*(sum(y[:j])+y[2*j-1])
    assert x>0 and t*x*x<1
    return t*x*x

def mixed(j,t,lo,hi,depth=0):
    z=hull(lo,hi)
    y=sh.center(j,t,z.mid())
    x=sh.test(j,t,z,y)
    if x and accept(x,t,z):
        assert prob(t,x,j)>0
        return 1
    assert depth<24,(j,t,z,x)
    mid=(lo+hi)/2
    return mixed(j,t,lo,mid,depth+1)+mixed(j,t,mid,hi,depth+1)

def example(j,a,b,K,q):
    assert q>0 and q%2==1 and gcd(a,b)==1 and (a+b)%2==1
    f=Q(a,b)
    assert 0<f<Q(1,10) and K>=1000
    ratio(asball(f))
    t=A(1)/K
    x=pure(j,t,b,q)
    p=prob(t,x,j)
    z=Q(1,4*b*b*(q+2)**2)
    count=mixed(j,t,Q(0),z)
    y=root(j,t,asball(z))
    d=prob(t,y,j)-p
    y2=root(j,t,A(0))
    assert accept(y,t,asball(z)) and accept(y2,t,A(0))
    c=prob(t,y2,j)-p
    assert 0<d<c
    if b==25:assert A('6.44608e-19')<d<A('6.44609e-19') and A('3.07690e-18')<c<A('3.07691e-18')
    if b==109:assert A('1.14659e-32')<d<A('1.14661e-32')
    if b==9791:assert A('5.02611e-49')<d<A('5.02612e-49') and A('1.49465e-42')<c<A('1.49466e-42')
    y0=pure(j,A(1)/(K+1),b,0)
    assert prob(A(1)/(K+1),y0,j)>0
    print('PASS',j,a+b,b,K,q,'boxes',count,'gains',d.str(12),c.str(12),flush=True)

def main():
    if not __debug__:raise SystemExit('Keep assertions enabled')
    for row in [(3,2,25,3002,5),(4,7,78,13942,7),(5,10,109,60356,229),
                (4,20,223,81216,33),(3,29,364,258864,37),
                (3,172,2159,19731819,723),(4,878,9791,143652013,1223),
                (13,5,54,4198,3)]:
        example(*row)

if __name__=='__main__':main()
