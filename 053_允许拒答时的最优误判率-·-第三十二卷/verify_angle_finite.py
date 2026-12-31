"""Self-contained sweep of Q for every partition of N <= 38, Python 3.11+.
Run python -B verify_angle_finite.py, with assertions enabled.
"""
from fractions import Fraction as F
from collections import Counter
from itertools import accumulate
import sys
sys.dont_write_bytecode=True
from verify_angle_counterexample import certify_yes,certify_no
from angle_small_certificates import Y2,N2,Y3,N3
import angle_first_certificates as early
import angle_38_certificates as last

def pack(values):
    return tuple(sorted((v for v in values if v),reverse=True))

def decrease(p):
    for i,a in enumerate(p):
        if i+1==len(p) or p[i+1]!=a:
            yield p[:i]+((a-1,) if a>1 else ())+p[i+1:]

def increase(p):
    yield p+(1,)
    for i,a in enumerate(p):
        if not i or a!=p[i-1]:
            yield p[:i]+(a+1,)+p[i+1:]

def mergers(p):
    for i,a in enumerate(p):
        if i and a==p[i-1]:continue
        for j in range(i+1,len(p)):
            if j>i+1 and p[j]==p[j-1]:continue
            yield pack((a+p[j],)+p[:i]+p[i+1:j]+p[j+1:])

def splits(p):
    for i,a in enumerate(p):
        if i and a==p[i-1]:continue
        for b in range(1,1+a//2):
            yield pack((b,a-b)+p[:i]+p[i+1:])

def closure(seed,rule):
    s=set(seed)
    work=list(s)
    while work:
        for q in rule(work.pop()):
            if q not in s:
                s.add(q)
                work.append(q)
    return s

def reversals(yes,no):
    """Check all transfers starting in the set with Q<=T."""
    for p in yes:
        for i,a in enumerate(p):
            if i and p[i-1]==a:continue
            for j in range(i+1,len(p)):
                if j+1<len(p) and p[j]==p[j+1]:continue
                q=pack((a+1,p[j]-1)+p[:i]+p[i+1:j]+p[j+1:])
                if q in no:yield p,q

def main():
    if not __debug__:raise SystemExit("Keep assertions enabled.")
    # pi<22/7. Use alternating Taylor bounds for the exact-location algorithm.
    for t,n in [(1,4),(2,10),(3,20),(4,33),(5,38)]:
        if t>1:
            x=F(22,7*(4*t+2))
            assert x<1 and n*(x-x**3/6+x**5/120)**2<1
    numbers=[1]+[0]*38
    for x in range(1,39):
        for j in range(x,39):numbers[j]+=numbers[j-x]
    rows={0:{()}}
    for n in range(1,39):
        rows[n]={p for q in rows[n-1] for p in increase(q)}
        assert len(rows[n])==numbers[n]
        assert all(sum(p)==n and p==pack(p) for p in rows[n])
    def worth(p):
        if len(p)==1:return 0
        if sum(p)<=4 or (len(p)==2 and p[1]<=2):return 1
        return 5
    costs={p:worth(p) for n in range(1,39) for p in rows[n]}
    for T,Y,Z,cut in [(2,Y2,N2,10),(3,Y3,N3,20),
                      (4,{**early.YES,**last.YES},{**early.NO,**last.NO},33)]:
        for p,z in Y.items():certify_yes(p,z,T)
        caps=[certify_no(p,z,T) for p,z in Z.items()]
        print("T, positive, negative, weakest signed bound:",T,len(Y),len(Z),max(caps),flush=True)
        # Delete addresses before merging blocks, and add before splitting.
        feasible=closure(Y,decrease)
        previous=set()
        wrong=set()
        for n in range(1,39):
            if n<=cut:
                yes,no=rows[n],set()
            else:
                yes=closure((p for p in feasible if sum(p)==n),mergers)
                added={p for q in previous for p in increase(q)}
                no=closure(added|{p for p in Z if sum(p)==n},splits)
                assert not (yes&no) and (yes|no)==rows[n], (T,n,len(rows[n]-yes-no))
                wrong.update(reversals(yes,no))
            previous=no
            for p in yes:costs[p]=min(costs[p],T)
            assert all(costs[p]>T for p in no)
        if T==4:
            assert wrong=={((6,)*5+r,(7,6,6,6,5)+r) for r in rows[8] if r[0]<=3}
        else:assert not wrong
        print("Nonmonotone unit transfers",len(wrong),flush=True)
    for r in rows[8]:
        trio=[costs[pack((6+j,6,6,6,6-j)+r)] for j in range(3)]
        assert trio==[4,5 if r[0]<=3 else 4,4]
    assert len(costs)==146784
    assert Counter(costs.values())=={0:38,1:75,2:858,3:12744,4:118327,5:14742}
    print("All",sum(numbers[1:]),"by exact Q",Counter(costs.values()))
    for n in range(34,39):
        print(n,*(sum(costs[p]==v for p in rows[n]) for v in range(6)))
    print("PASS")

if __name__=='__main__':main()
