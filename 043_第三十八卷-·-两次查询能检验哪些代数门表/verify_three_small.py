"""Exact thresholds Q<=3 by elementary operations. Use python -B without -O."""
from collections import Counter
from fractions import Fraction as F
from verify_continuum_example import (at_most_three_small, queries as previous,
    merge, partitions, certify_yes, certify_no)
from verify_three_large import at_most_three_large, YES as YL
from three_certificates import YES, NO

# Ones at the end are implicit. Missing terms of the *input* are zero.
FRONT = {
    23: [(5,5,5,4,4), (5,5,5,5), (6,5,5), (7,4,4), (7,5), (8,)],
    24: [(6,6,6,5), (7,6,6), (8,5,5), (8,6), (9,)],
    25: [(8,7,7), (9,7,5), (9,8), (10,)],
    26: [(9,8,8), (10,7,7,2), (10,8,6), (10,10), (11,)],
    27: [(11,10,6), (11,11), (12,)],
    28: [(13,)],
    29: [(14,9,6), (14,12)],
}


def covers(p, row):
    diff=0
    for i,n in enumerate(row):
        diff+=(p[i] if i<len(p) else 0)-n
        if diff<0: return False
    return True


def at_most_three(p):
    """Any total size. Input is a nonincreasing tuple of positive integers."""
    n=sum(p)
    if n<=22: return at_most_three_small(p)
    if p[0]>=15: return at_most_three_large(p)
    return any(covers(p,m) for m in FRONT.get(n,()))


def queries(part):
    """Exact answer for N<=33 or S<=25; None with a proven lower bound 4 otherwise."""
    p=tuple(sorted(part,reverse=True))
    q=previous(p)
    if q is not None: return q
    if at_most_three(p): return 3
    if sum(p)<=33 or sum(p[1:])<=25: return 4
    return None


def deletions(p):
    for i,a in enumerate(p):
        if i and a==p[i-1]: continue
        q=p[:i]+p[i+1:]+((a-1,) if a>1 else ())
        yield tuple(sorted(q,reverse=True))


def main():
    if not __debug__: raise SystemExit("Keep Python assertions enabled.")
    assert (143,)+(1,)*14 in YL
    assert len(YES)==35 and len(NO)==90
    for p,cert in YES.items(): certify_yes(p,3,cert)
    values={p:certify_no(p,3,cert) for p,cert in NO.items()}
    print("YES, NO, maximum dual bound:",len(YES),len(NO),max(values.values()))
    for n,rows in [(21,[(5,),(4,3)]),(22,[(6,),(5,5),(5,4,4),(4,)*5])]:
        for p in partitions(n):
            assert at_most_three_small(p)==any(covers(p,row) for row in rows)
    last={p:at_most_three_small(p) for p in partitions(22,14)}
    total=0
    for n in range(23,31):
        ys=[p for p in YES if sum(p)==n]
        zs=[p for p in NO if sum(p)==n]
        current={}
        report=Counter()
        for p in partitions(n,14):
            ok=n-p[0]<=14 or any(merge(p,q) for q in ys)
            fail=any(not last[q] for q in deletions(p)) or any(merge(q,p) for q in zs)
            assert ok!=fail and ok==at_most_three(p),p
            report[ok]+=1
            current[p]=ok
        total+=len(current)
        print(n,len(current),report[True],report[False],len(ys),len(zs))
        if n==29: print("N=29, max<=14:",[p for p in current if current[p]])
        if n==30: assert not any(current.values())
        last=current
        merge.cache_clear()
    print("Total, max<=14, N=23..30:",total)
    for n,rows in FRONT.items():
        for r in rows:
            assert r==tuple(sorted(r,reverse=True)) and 2<=min(r)<=max(r)<=14
            assert sum(r)<=n
            p=r+(1,)*(n-sum(r))
            assert sum(covers(p,m) for m in rows)==1,(p,rows)
    # pi < 22/7. The empty-or-unique search cutoff H4 is above 25.
    for u,minimum in ((18,F(33)),(16,F(26)+F(1,128))):
        x=F(22,7*u)
        assert 0<x<1 and minimum*(x-x**3/6+x**5/120)**2<1
    counts=Counter()
    for n in range(1,34):
        report=Counter(queries(p) for p in partitions(n))
        assert set(report)<=set(range(5))
        counts.update(report)
        if n>22: print(n,sum(report.values()),*[report[q] for q in range(5)])
    print('N<=33',sum(counts.values()),counts)
    print('PASS')


if __name__=='__main__': main()
