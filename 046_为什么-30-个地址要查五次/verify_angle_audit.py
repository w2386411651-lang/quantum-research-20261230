"""Second verifier. Independent full Gram lift, adjoint dual, prefix bitsets."""
import sys
sys.dont_write_bytecode=True
from verify_angle_address import primal,dual
import angle_first_certificates as early
import angle_38_certificates as last
from itertools import accumulate
from collections import Counter
from math import comb
from contextlib import redirect_stdout
from io import StringIO

def ordered(values):
    return tuple(sorted((v for v in values if v),reverse=True))

def grow(parts):
    rows=set()
    for p in parts:
        rows.add(p+(1,))
        for i,a in enumerate(p):
            if i==0 or p[i-1]!=a:
                rows.add(p[:i]+(a+1,)+p[i+1:])
    return rows

def shrink(p):
    for i,a in enumerate(p):
        if i+1==len(p) or p[i+1]!=a:
            yield p[:i]+((a-1,) if a>1 else ())+p[i+1:]

def pairs(yes,no,n):
    """Direct Cartesian comparison. Index by every prefix sum, no cover edges."""
    Y=sorted(yes)
    mask=[[0]*(n+1) for _ in range(n)]
    for i,p in enumerate(Y):
        bit=1<<i
        s=0
        for j in range(n):
            if j<len(p):s+=p[j]
            mask[j][s]|=bit
    for row in mask:
        for k in range(n):row[k+1]|=row[k]
    for q in no:
        cand=(1<<len(Y))-1
        for j,s in enumerate(accumulate(q)):
            cand&=mask[j][s]
            if not cand:break
        while cand:
            b=cand&(-cand)
            p=Y[b.bit_length()-1]
            assert all(sum(q[:i])>=sum(p[:i]) for i in range(1,n+1))
            yield q,p
            cand-=b

def check():
    assert __debug__
    rows={()}
    count=[1]+[0]*38
    for a in range(1,39):
        for n in range(a,39):count[n]+=count[n-a]
    prev=set()
    results=[]
    for n in range(1,39):
        rows=grow(rows)
        assert len(rows)==count[n]
        if n==8:tails={r for r in rows if r[0]<=3}
        if n<34:continue
        source=early if n<38 else last
        yes={p for p in source.YES if sum(p)==n}
        no={p for p in source.NO if sum(p)==n}
        assert yes<=rows and no<=rows
        for p in yes:
            ranks=primal(p,source.YES[p])
            assert len(ranks)==4
        with redirect_stdout(StringIO()):
            limits=[dual(p,source.NO[p])[0] for p in no]
        print("Verified full-address primal and backward dual",n,len(yes),len(no),max(limits),flush=True)
        bylen=sorted(rows,key=len)
        for p in bylen:
            if any(q in prev for q in shrink(p)):no.add(p)
            if p in no:continue
            # Already longer lists are never tested for mergers.
            for i,a in enumerate(p):
                if i and p[i-1]==a:continue
                for j in range(i+1,len(p)):
                    if j>i+1 and p[j]==p[j-1]:continue
                    q=ordered((a+p[j],)+p[:i]+p[i+1:j]+p[j+1:])
                    if q in no:
                        no.add(p)
                        break
                if p in no:break
        for p in reversed(bylen):
            if p in yes:continue
            for i,a in enumerate(p):
                if i and p[i-1]==a:continue
                for u in range(1,1+a//2):
                    q=ordered((u,a-u)+p[:i]+p[i+1:])
                    if q in yes:
                        yes.add(p)
                        break
                if p in yes:break
        assert not (yes&no) and rows==yes|no
        rev=set(pairs(yes,no,n))
        if n<38:assert not rev
        else:
            expected={(h+r,(6,)*5+t) for r in tails for t in tails
                if all(sum(r[:i])>=sum(t[:i]) for i in range(1,9))
                for h in [(7,6,6,6,5),(7,7,6,5,5)]}
            assert rev==expected and len(rev)==104
            assert sum(sum(abs(a-b) for a,b in zip(q+(0,)*38,p+(0,)*38))==2
                       for q,p in rev)==10
        results.append(len(yes)*len(no))
        print("Yes, no, Cartesian pairs, reversals",len(yes),len(no),results[-1],len(rev),flush=True)
        prev=no
    print("Total pairs",sum(results),"PASS")

if __name__=="__main__":check()
