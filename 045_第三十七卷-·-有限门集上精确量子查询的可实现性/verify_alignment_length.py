"""Exact checks for the DJ bounds. No floating point or external dependencies."""
from math import comb, gcd, prod
from itertools import combinations, product
from collections import Counter

def odd_powers(n):
    assert n>=2 and not n%2
    while n%2==0:
        n//=2
    p=3
    while p*p<=n:
        if n%p==0:
            j=p
            n//=p
            while n%p==0:
                n//=p
                j*=p
            yield p,j
        p+=2
    if n>1:
        yield n,n

def plan(n, inverted=()):
    inv=set(inverted)
    other={p:j for p,j in odd_powers(n) if p not in inv}
    free=n//prod(other.values())
    C={j:comb(n,j) for j in other.values()}
    base=free**2
    bound=sum((j-1)*v for j,v in C.items())
    while base<=bound:
        base*=4
    counts={}
    for p,j in other.items():
        assert (C[j] - n//j)%p==0 and gcd(C[j],j)==1
        assert C[j]%(n//j)==0
        counts[j]=(base*pow(C[j],-1,j))%j
        assert counts[j]%p
    res=base-sum(C[j]*counts[j] for j in C)
    assert res>0 and res%n==0
    counts[1]=res//n
    assert sum(comb(n,j)*c for j,c in counts.items())==base
    return base,counts

def slice_check(p,q):
    count=comb(2*q-1,q)
    assert count%p==1
    for d in range(1,q+1):
        assert count*(q+1-d)%(2*q-d)==0
        count=count*(q+1-d)//(2*q-d)
        assert count%p==(d==q)
    assert count==1

def enumerate_slice(p,q):
    # Independently count each lower-degree monomial on x[-1]=0.
    # The degree-q indicator on an individual slice point is 1 there.
    m=2*q-1
    hist=[0]*(1<<m)
    for S in combinations(range(m),q):
        mask=sum(1<<j for j in S)
        hist[mask]=1
    for j in range(m):
        b=1<<j
        for i in range(1<<m):
            if i&b==0:
                hist[i]+=hist[i+b]
    for i,h in enumerate(hist):
        d=i.bit_count()
        assert h==(comb(m-d,q-d) if d<=q else 0)
        if d<q:
            assert h%p==(i==0)
    # Both constants and every balanced input. Verify the parity test.
    n=2*q
    pairs=[3<<(2*i) for i in range(q)]
    outcomes=Counter()
    for k in (0,q,n):
        for S in combinations(range(n),k):
            mask=sum(1<<j for j in S)
            mismatches=sum((mask&b).bit_count()==1 for b in pairs)
            assert (mismatches>0)==(k==q)
            assert mismatches%2==(k==q)
            outcomes[mismatches]+=1
    print('N',n,'all promised inputs',sum(outcomes.values()),
          'all slice monomials',len(hist),'pair mismatches',sorted(outcomes.items()))

def parity_gate():
    # Inputs after query are a,-a,b,-b, divided by 2.
    for a,b in product((1,-1),repeat=2):
        queried=[a,-a,b,-b]
        outputs=[sum((-1)**((j&k).bit_count())*x
                    for k,x in enumerate(queried)) for j in range(4)]
        assert outputs==([0,4*a,0,0] if a==b else [0,0,0,4*a])

def every_mask(n,inv=()):
    # Walsh transform computes the numerator of the accepting amplitude
    # on all 2^n inputs by a different route from the coefficient proof.
    base,c=plan(n,inv)
    vals=[c.get(i.bit_count(),0) for i in range(1<<n)]
    assert sum(vals)==base
    for j in range(n):
        b=1<<j
        for i in range(1<<n):
            if not i&b:
                vals[i],vals[i+b]=vals[i]+vals[i+b],vals[i]-vals[i+b]
    assert vals[0]==base and vals[-1]==-base
    assert all(v==0 for i,v in enumerate(vals) if i.bit_count()==n//2)
    return len(vals)

def main():
    if not __debug__:
        raise SystemExit("Keep Python assertions enabled")
    parity_gate()
    for p,q in [(3,3),(5,5),(7,7),(3,9)]:
        enumerate_slice(p,q)
    suites=[(),(3,),(3,5),(5,7,11)]
    total=0
    for n in range(2,19,2):
        for inv in ((),(3,)):
            total+=every_mask(n,inv)
    print("Walsh tables, number of entries",total)
    exps=set()
    for n in range(2,2050,2):
        for p,q in odd_powers(n):
            exps.add((p,q))
        for inv in suites:
            base,c=plan(n,inv)
            assert all(j%2==1 and v>0 for j,v in c.items())
            # First d whose odd degrees through d, in combination,
            # evade all lower prime-power divisibility obstructions.
            rem=n
            for k in (2,)+inv:
                while rem%k==0:
                    rem//=k
            g=rem
            deg=1
            for j in range(1,max(c)+1,2):
                g=gcd(g,comb(n,j)) if n<=256 else gcd(g,n//gcd(n,j))
                if g==1:
                    deg=j
                    break
            assert g==1 and deg==max(c)
    for p,q in sorted(exps):
        slice_check(p,q)
    print("Prime power lower-bound slices",len(exps))
    for n in (6,8,12,18,30,32,54,90,210,450,990):
        print("N",n,"queries",*[max(plan(n,inv)[1]) for inv in suites])
    print("PASS: all 1024 even lengths through 2048 in four gate libraries")
if __name__=="__main__":
    main()
