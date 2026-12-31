"""Two support-identical partitions. Uses only integer arithmetic."""
from math import isqrt
from fractions import Fraction as F

def partitions(S,K):
    d,R=(S+K-1)//K,isqrt(isqrt(S))
    q,r=divmod(S-3*K,d)
    q-=2*R+1
    assert R>=2 and 0<=q<=K-5
    a,b=divmod(q,R)
    sizes=(2,3,3+d,3+R*d,4+R*d+r)
    one=(1,K-4-q,1+q,1,1)
    two=(1,K-4-a-b,1+b,1+a,1)
    assert len(set(sizes))==5 and tuple(sorted(sizes))==sizes
    for vals in (one,two):
        assert sum(vals)==K and min(vals)>0
        assert sum(x*y for x,y in zip(sizes,vals))==S
    assert tuple(y-x for x,y in zip(one,two))==(0,a*(R-1),-a*R,a,0)
    return sizes,one,two

def weight(S,sizes,counts,E):
    # S a square here
    h=F(1,isqrt(S))
    def cost(n):
        x=min(1,4*h/(2*E*n/S+3*h))
        return E*n/S*x**2+h*(1-x)*(5-3*x)/2
    return sum(cost(n)*m for n,m in zip(sizes,counts))

if __name__=='__main__':
    if not __debug__: raise SystemExit("keep assertions enabled")
    total=0
    for d in range(3,14):
        for j in range(1,65):
            for off in (0,1,101,123451):
                S=10**(2*d)+off
                K=j*isqrt(S)//8
                sizes,one,two=partitions(S,K)
                if not off:
                    for e in [F(1,100),F(1,4),F(1,2),F(3,4)]:
                        assert weight(S,sizes,one,e)>=weight(S,sizes,two,e)
                total+=1
    print(total,"identical supports and count constraints passed")
