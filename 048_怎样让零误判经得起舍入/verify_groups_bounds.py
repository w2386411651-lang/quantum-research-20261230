"""Strict integer verification of infeasible T-round cases, no imports outside standard library."""
import csv
from pathlib import Path
from collections import defaultdict

def positive(M):
    # Fraction-free elimination. Determinants of the leading principal blocks.
    d=1
    while M:
        pivot=M[0][0]
        assert pivot>0,(pivot,M)
        M=[[(pivot*M[i][j]-M[i][0]*M[0][j])//d for j in range(1,len(M))] for i in range(1,len(M))]
        d=pivot

def change(F,G,S,K,active):
    # Scale by diag(1,1,sqrt(K-1),sqrt(S-K)) then 2 S^2.
    N,B,Q,Z,P=G
    w=[0,1,K-1,S-K]
    r=[[S*(i==j)-2*w[j]*int(i>0 and active) for j in range(4)] for i in range(4)]
    def one(i,j):
        v=F[4]
        t=2*sum(F[k]*w[k]*r[k][i]*r[k][j] for k in range(1,4))
        t+=v*(r[0][i]*r[1][j]+r[0][j]*r[1][i])
        if i==j:t-=2*S*S*(w[i]*G[i] if i else N-F[0])
        if (i,j) in [(0,1),(1,0)]:t-=S*S*P
        return t
    return [[one(i,j) for j in range(4)] for i in range(4)]

def bounds():
    groups=defaultdict(list)
    with Path(__file__).with_name('groups-bounds.csv').open(newline='',encoding="utf-8") as f:
        rows=csv.reader(f)
        assert next(rows)=='K n T i N B Q Z P'.split()
        for line in rows:
            K,n,T,i,*v=map(int,line)
            a=groups[K,n,T]
            assert i==1+len(a) and len(v)==5
            a.append(v)
    for (K,n,T),a in groups.items():
        S=K*n
        assert len(a)==T and T>=2
        N,B,Q,Z,P=a[-1]
        assert N==Z==0 and B+(K-1)*Q==0 and P==10**16
        for active in (0,1):
            M=change(a[0],[0]*5,S,K,active)
            assert sum(M[i][j] for i in (0,1) for j in (0,1))>0
            for i in range(1,T):
                positive(change(a[i],a[i-1],S,K,active))
    assert len(groups)==22
    print('PASS: 22 strict lower bounds,',sum(2*(T-1) for K,n,T in groups),'matrices')
    return set(groups)

if __name__=='__main__':
    if not __debug__:raise SystemExit("keep assertions enabled")
    bounds()
