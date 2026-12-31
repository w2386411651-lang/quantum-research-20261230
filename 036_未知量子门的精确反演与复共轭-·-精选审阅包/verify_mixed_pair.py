"""Signed triangles for two exterior labels. Exact arithmetic only."""
from fractions import Fraction as F
from itertools import combinations
from collections import defaultdict

def triangle(a,b,c):
    return tuple(sorted((a,b,c)))
def check(n,i,j):
    z=defaultdict(F)
    def diff(i,j,k,x):
        # y_ij-y_ik from triangle differences with fixed j,k
        u,v=[t for t in range(n) if t not in (i,j,k)][:2]
        for a,b,y in [(i,u,x/2),(i,v,x/2),(u,v,-x/2)]:
            z[triangle(a,b,j)]+=y
            z[triangle(a,b,k)]-=y
    k=next(x for x in range(n) if x not in (i,j))
    z[triangle(i,j,k)]+=F(1,3)
    diff(i,j,k,F(1,3))
    diff(j,i,k,F(1,3))
    out=defaultdict(F)
    for T,weight in z.items():
        assert 6%weight.denominator==0
        for edge in combinations(T,2):
            out[edge]+=weight
        # Exterior signs, active column appended to the complement.
        L=tuple(a for a in range(n) if a not in T)
        vals=[]
        for t,x in enumerate(T):
            order=L+(x,)+T[:t]+T[t+1:]
            vals.append((-1)**(t+sum(a>b for l,a in enumerate(order) for b in order[l+1:])))
        assert len(set(vals))==1
        assert len(list(combinations(T,2)))%3==0
    assert {e:w for e,w in out.items() if w}=={(i,j):1}

if __name__=="__main__":
    count=0
    for n in range(5,21):
        for i,j in combinations(range(n),2):
            check(n,i,j)
            count+=1
    print("PASS",count,"triangle certificates, signs and mod 3 obstruction")
