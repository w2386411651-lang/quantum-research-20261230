"""Exact finite checks of the fixed prime construction and the two-round extension.
All numbers are rational or integer. No external dependencies.
"""
from itertools import product
from math import prod, gcd, isqrt, comb
from fractions import Fraction as F

def check(m):
    k=(m-1).bit_length()
    a=[]
    for i in range(k):
        q=1+(3*prod(a))**2
        assert gcd(prod(a),q)==1 and q%3==1 and isqrt(q)**2<q
        a.append(q)
    signs=list(product([-1,1],repeat=k))
    groups=[signs[j::m] for j in range(m)]
    for subset in product([0,1],repeat=k):
        assert sum(prod(x for b,x in zip(subset,s) if b) for s in signs)==(2**k if not any(subset) else 0)
    for omitted,group in enumerate(groups):
        tau=group[0]
        roots=list(tau)
        mod=3
        for h in range(1,11):
            assert all((x*x-q)%mod==0 for x,q in zip(roots,a))
            entries=[sum(prod(1+x*t for x,t in zip(roots,s)) for s in c)
                     *pow(2**k,-1,mod)%mod for c in groups]
            assert sum(entries)%mod==1
            assert [x%3 for x in entries]==[int(j==omitted) for j in range(m)]
            roots=[next(x+b*mod for b in range(3) if ((x+b*mod)**2-q)%(mod*3)==0)
                   for x,q in zip(roots,a)]
            mod*=3
    return k

def third():
    # E=1/3.  P maps zero to three labels, with a workspace that can retain the input outcomes.
    labels=[F(0)]*3
    for a,b,s in product(range(2),range(2),range(4)):
        y=0 if a else 1 if b or s==0 else 2
        labels[y]+=F(1 if a else 2,3)*F(1 if b else 2,3)*F(1,4)
    assert labels==[F(1,3)]*3
    good=[p*F(1,2) for p in labels for _ in range(3)]
    weight=sum(x*x for x in good)
    assert 1-2*weight==F(1,2) and all(2*x==F(1,3) for x in good)
    assert 9*F(1,3)**2==1

def dj(N,P):
    m=N
    primes=[]
    for p in range(2,N+1):
        if m%p:continue
        power=1
        while m%p==0:
            power*=p
            m//=p
        if p!=2 and p not in P:primes.append(power)
        if m==1:break
    f=N//prod(primes)
    M=f*f
    while M<=sum((q-1)*comb(N,q) for q in primes): M*=4
    c={q:M*pow(comb(N,q),-1,q)%q for q in primes}
    rem=M-sum(comb(N,q)*v for q,v in c.items())
    assert rem>0 and rem%N==0
    c[1]=rem//N
    assert sum(comb(N,q)*v for q,v in c.items())==M and all(q%2==1 for q in c)
    return max(c)

if __name__=="__main__":
    third()
    for m in range(2,34):check(m)
    for n in range(2,1025,2):
        for P in ([],[3],[13],[3,13]):
            r=dj(n,P)
            if n in (338,1014):
                assert r==(169 if 13 not in P else 3 if n==1014 and 3 not in P else 1)
    print("PASS one-third event, 32 finite families, lifts through 3^10, 2048 DJ weights")
