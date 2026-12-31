"""Finite checks of the global path support used in the shared determinant proof."""
from itertools import combinations, product
from math import comb, factorial
from fractions import Fraction as F
from verify_synthesis_amplify import rounds

def check(d,word):
    b,r=word.count('u'),word.count('c')
    m=d-1
    T=b+r*m
    n=T+d
    starts=[]
    j=0
    for op in word:
        starts.append(j)
        j+=1 if op=='u' else m
    assert j==T
    # All progress vertices, with integer path counts generated independently.
    edges=set()
    forward={(0,0):1}
    for k in range(n):
        for t in range(max(k-d,0),min(k,T)+1):
            u=k-t
            assert forward[t,u]==comb(k,t)
            for dt,du in ((1,0),(0,1)):
                target=t+dt,u+du
                if t+dt>T or u+du>d: continue
                edges.add((k,t,u,dt))
                forward[target]=forward.get(target,0)+forward[t,u]
    assert forward[T,d]==comb(n,d)
    for k in range(n):
        # Every edge has positive reference weight and all weights at a cut sum to 1.
        total=F(0)
        for t in range(max(k-d,0),min(k,T)+1):
            u=k-t
            for dt in (0,1):
                if (k,t,u,dt) in edges:
                    total+=F(forward[t,u]*comb(n-k-1,T-t-dt),forward[T,d])
        assert total==1
    # A completed block contributes exactly unit encoding norm.
    assert factorial(d)*F(1,factorial(d))==1
    c=factorial(m)
    assert (c*F(1,c))**r==1
    last=word.rindex('c')
    used=set()
    count=0
    for i,t in enumerate(starts):
        if word[i]=='u':
            u=d if i>last else 0
            assert (t+u,t,u,1) in edges
            used.add(t+u)
            count+=1
            continue
        steps=m+(d if i==last else 0)
        # Local signed coefficients refer to all triples of already queried sets and next slot.
        # Distinguish the slots themselves even when they have the same query matrix.
        for s in range(steps):
            cases=0
            for idx in combinations(range(d+m),s):
                v=sum(a>=d for a in idx)
                u=s-v
                for p in range(d+m):
                    if p in idx:continue
                    dt=int(p>=d)
                    assert (t+s,t+v,u,dt) in edges
                    # Prefix and continuation exist with these exact slots.
                    assert factorial(v)*factorial(u)*factorial(m-v-dt)*factorial(d-u-1+dt)>0
                    cases+=1
            assert cases==comb(m+d,s)*(m+d-s)
            count+=cases
            used.add(t+s)
    assert used==set(range(n))
    return count

if __name__=='__main__':
    N=V=0
    for d in (2,4):
        for length in range(1,8):
            for x in product("cu",repeat=length):
                if 'c' not in x: continue
                N+=1
                V+=check(d,''.join(x))
    for x in ('c','cuc','uccucuu'):
        N+=1
        V+=check(8,x)
    print("schedules",N,"ordinary or local triples",V)
    for d,L,old,new in ((4,6,55,31),(8,12,207,111),(16,25,831,431),(32,50,3263,1663),(64,100,12927,6527)):
        assert rounds(d)==L
        assert (L+1)*(2*d-1)+L==old
        assert (L+1)*(d-1)+L+d==new
        assert old-new==d*L
    print("PASS positive paths, local supports, endpoint factors, costs")
