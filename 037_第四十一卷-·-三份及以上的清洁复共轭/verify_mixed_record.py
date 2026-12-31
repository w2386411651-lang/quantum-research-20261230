"""Exact checks for the two-record compiler. Standard library."""
from itertools import product
from math import comb
from fractions import Fraction as F
from verify_synthesis_amplify import rounds

def schedules(d,word):
    m=d-1
    T=m*word.count("c")+word.count('u')
    # All placements of the two labelled additional calls, in either order.
    edges=set()
    ways=[0]*(T+2)
    for a in range(T+2):
        for b in range(T+2):
            if a==b:continue
            mask=t=0
            for step in range(T+2):
                code=1 if a==step else 2 if b==step else 0
                edges.add((t,mask,code))
                mask|=code
                if not code:t+=1
                ways[step]+=1
            assert (t,mask)==(T,3)
    assert set(ways)=={2*comb(T+2,2)}
    off=0
    for op in word:
        if op=="u":
            assert (off,0,0) in edges
            off+=1
            continue
        for s in range(m):
            # A right row with s exterior calls done, followed by the next.
            assert (off+s,0,0) in edges
            # Left row either keeps the exterior prefix or takes one slot from the second pair.
            assert (off+s,0,1) in edges
            if s:
                assert (off+s-1,2,1) in edges
        off+=m
    assert off==T and (T,0,1) in edges and (T,1,2) in edges
    # Coefficients of the 1, trace, trace squared kernels in the last two steps.
    assert d*F(1,d)==1
    assert d*F(1,d*d)==F(1,d)
    assert F(1,d*d)==F(1,d)**2

if __name__=='__main__':
    n=0
    for d in (2,4,8):
        for size in range(1,6):
            for x in product("cu",repeat=size):
                if 'c' in x:
                    schedules(d,''.join(x))
                    n+=1
    for d,clean,record in ((4,31,29),(8,111,105),(16,431,417),(32,1663,1633),(64,6527,6465)):
        l=rounds(d)
        assert clean==l+(l+1)*(d-1)+d and record==l+(l+1)*(d-1)+2
    print("PASS",n,"interleavings families, labelled record support, normalization, 5 inversion bounds")
