"""Million-term plateaus at three query rounds. python-flint 0.9.0."""
from math import gcd
from verify_band_four import A,Mat,Q,asball,hull,sh,ratio,ctx
from verify_critical_plateau import prefix,accept,prob
ctx.prec=650
j=3
a,b=225814555224577,209152143991829
s=1999999
K,M,N=37085516196236899338758752829,37085516196236899338788198244,37085516196236914061480924796
def root(j,t,z):
    y=sh.center(j,t,None if z is None else z.mid())
    for _ in range(4):
        F,D,_=sh.deriv(y,t,z)
        y=[v.mid() for v in (sh.column(y)-D.solve(F)).entries()]
    F,D,_=sh.deriv(y,t,z)
    C=Mat([[v.mid() for v in line] for line in D.inv().tolist()])
    assert not C.det().contains(0)
    r=A('1e-124')
    x=sh.rect(y,[r]*len(y))
    _,M,_=sh.deriv(x,t,z)
    for i,(v,line) in enumerate(zip((C*F).entries(),(C*M).tolist())):
        assert abs(v)+sum(abs(w-int(i==k)) for k,w in enumerate(line))*r<r
    return x


def test(k,q):
    z=A(1)/(4*b*b*q*q) if q else A(0)
    t=A(1)/k
    x=root(j,t,None)
    data=sh.system(x,t,None,True)
    assert all(map(prefix,data[1:]))
    Z,u,v,_,g,ge=data[0]
    arg,amin,neg,w,h,r=sh.signs(data[0])
    assert Z>u>0 and v>0 and g>0 and ge>0
    assert arg>0 and amin>0 and neg>0 and w<A('.4') and h<A('1.5') and r>0
    G=(sh.branch(Z,u,v,t,g,z)[0]-ge)/4
    p=prob(t,x,j)
    if G<0:return G,A(0)
    assert G>0
    y=root(j,t,z)
    assert accept(y,t,z)
    diff=prob(t,y,j)-p
    assert diff>0
    return G,diff

def main():
    if not __debug__:raise SystemExit("Keep assertions enabled")
    assert a%2==1 and gcd(a,b)==1
    assert abs(Q(a-b,b)-Q(79666461527637769073705,10**24))<Q('1e-20')
    assert M-K==29445415 and (s+1)//2==1000000
    ratio(A(a-b)/b)
    for stop,q in [(K,s),(M,s+2),(N,0)]:
        left,d=test(stop-1,q)
        right,e=test(stop,q)
        assert left>0>right and d>0 and e==0
        print('edge',stop,q,left.str(12),right.str(12),d.str(12))
    for k in [K,(K+M)//2,M-1]:
        assert test(k,s)[0]<0
        r=test(k,s+2)[1]
        p=test(k,0)[1]
        assert 0<r<p
        if k==K:assert A("9.3996e-129")<r<A("9.3997e-129")
        if k==M-1:assert A("1.70414e-144")<r<A("1.70415e-144")
        print('inside',k,r.str(14),p.str(14))
    print('PASS: exact first and last integer block counts for one million odd scales')

if __name__=='__main__':main()
