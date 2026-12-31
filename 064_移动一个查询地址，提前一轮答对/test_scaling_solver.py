"""Numerical and structural cross-checks against the preceding volume."""
from scaling_solver import solve, compare, continuous, I, U, LIMIT, closed
from verify_wide_large import TARGETS, narrow
from verify_wide_scale import certify
from contextlib import redirect_stdout
from io import StringIO
from functools import lru_cache

@lru_cache(None)
def get(K,q):
    a=solve(K,q)
    assert 0<a.P.lo<=a.P.hi<continuous(K)[0].lo
    assert a.P.hi-a.P.lo < U//10**45
    if a.count==2:
        assert a.plateau==1 and a.alpha.lo>0 and a.alpha.hi<U
        if q>=64:
            t=continuous(K)[1]*q-a.j
            assert (a.alpha-t).absmax()<U//50
    return a

def same(p,r):
    assert max(p.lo,r.lo)<=min(p.hi,r.hi)

def main():
    if not __debug__:raise SystemExit('Keep assertions enabled')
    with redirect_stdout(StringIO()):
        for K,c,q0 in [(12,0,143),(11,6,51)]:
            for i in range(5):
                same(get(K,i+1).P,certify(c+i))
            for j in range(2):
                same(get(K,q0+j).P,certify(12+c//3+j))
            assert compare(get(K,q0),get(K,q0+1))==-1
        for i,(K,n,q,j) in enumerate(TARGETS):
            a=get(K,q)
            assert a.count==(2 if i<8 else 1) and a.j==j
            same(a.P,narrow(i))
    for K,q,l in [(12,430,15),(12,1290,5),(12,143482,1865),(12,905757,1883),
                  (11,1284,2),(11,6728,595),(11,341125,7935)]:
        a=get(K,q)
        assert a.count==1 and a.plateau==l
        b=get(K,q*l)
        assert b.count==1 and a.j*b.q==b.j*a.q and b.plateau==1
        same(a.P,b.P)
        assert compare(a,b)==0
        c=get(K,q*(l+1))
        assert compare(a,c)==1 and c.count==2 and c.P.lo>a.P.hi
        print(K,q,l,closed(c.P-a.P,44))
    for K in (11,12):
        for q in (6,63,64,65,1001,9973,987654321,10**10,10**11,LIMIT-1,LIMIT):
            get(K,q)
        assert compare(get(K,2),get(K,1))==-1
    assert compare(get(12,6450),get(12,1290))==0
    assert compare(get(12,1),get(11,1))==1
    assert compare(get(12,1),get(12,1))==0
    for K,q in ((10,1),(12,0),(11,-1),(11,LIMIT+1)):
        try:solve(K,q)
        except ValueError:pass
        else:raise AssertionError((K,q))
    print("PASS", get.cache_info().currsize, "solver cases; both limits; 24 earlier comparisons; seven plateaux")
if __name__=='__main__':main()
