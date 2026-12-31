"""Independent verification by a full address lift and a backward dual calculation."""
from collections import Counter
from fractions import Fraction as F
import json
from pathlib import Path

def positive(M):
    """Bareiss congruences; permit zero pivots only for zero rows."""
    n=len(M)
    assert all(M[i][j]==M[j][i] for i in range(n) for j in range(i))
    M=[row[:] for row in M]
    last=1
    rank=0
    for i in range(n):
        a=M[i][i]
        if not a:
            assert all(M[i][i+j]==0 for j in range(n-i))
            continue
        assert a>0
        for j in range(i+1,n):
            for k in range(j,n):
                val,r=divmod(a*M[j][k]-M[i][j]*M[i][k],last)
                assert not r
                M[j][k]=val
        last=a
        rank+=1
    return rank

def data(p):
    g=sorted(Counter(p).items())
    M=[m for n,m in g]
    L=[m*n for n,m in g]
    return range(len(g)),M,L

def dual(p,certificate):
    I,m,L=data(p)
    g=len(I)
    c=iter(certificate)
    w=next(c)
    assert w>=0
    def matrix(n):
        W=[[0]*n for _ in range(n)]
        for i in range(n):
            for j in range(i,n):
                W[i][j]=W[j][i]=next(c)
        rank=positive(W)
        ranks.append((n,rank))
        return W
    ranks=[]
    layers=[(i,z) for i in I for z in (0,1) if (m[i]>1 if z==0 else L[i]>m[i])]
    rows=[(matrix(2*g),{k:matrix(2) for k in layers}) for _ in range(3)]
    assert next(c,None) is None
    upper=F(4*w)
    H=[[F(0)]*g for i in I]
    mass=Counter()
    for step in (2,1,0):
        W,small=rows[step]
        old=Counter()
        d=Counter()
        for (i,z),((a,b),(_,e)) in small.items():
            old[i,z]+=a+b
            mass[i,z]+=e+b
            d[i]-=b
        R=[[W[i][j+g]+H[i][j] for j in I] for i in I]
        for i in I:
            d[i]+=W[i+g][i+g]+H[i][i]-R[i][i]
            upper+=4*max(0,d[i])
        H=[[H[i][j]+W[i][j] for j in I] for i in I]
        if step==2:
            costs=[]
            for i in I:
                if L[i]==m[i]:
                    a=(R[i][i]*(m[i]-1)-mass[i,0])/m[i]
                else:
                    a=F(mass[i,1]*(m[i]-1),L[i]-m[i])-mass[i,0]
                assert m[i]>1 or a==0
                costs.append(abs(a)+sum(abs(R[i][j]+R[j][i])/2 for j in I if i!=j))
            for i in I:
                for j in range(i):upper+=4*abs(R[i][j]-R[j][i])
                b=R[i][i]+mass[i,0]
                if L[i]>m[i]:
                    v=F(mass[i,1],L[i]-m[i])
                    upper+=v+max(0,b-m[i]*v)
                else:upper+=b/m[i]
            H=[[H[i][j]-(R[i][j]+R[j][i])/2 for j in I] for i in I]
        else:
            for i in I:
                for j in I:
                    if i!=j:upper+=4*abs(R[i][j])
                a=R[i][i]
                H[i][i]-=a
                upper+=a+max(0,mass[i,0]-(m[i]-1)*a)
                upper+=max(0,mass[i,1]-(L[i]-m[i])*a)
        mass=old
    for i in I:
        upper+=sum(H[i])
        xi=mass[i,0]+mass[i,1]+H[i][i]-L[i]*sum(H[i])-w*L[i]**2
        upper+=4*max(0,xi)
    assert upper<0,upper
    N=sum(p)
    failure=upper**2/(4*N*sum(a*a/l for a,l in zip(costs,L)))
    refusal=-upper/(N*max(a/l for a,l in zip(costs,L)))
    print('Costs:',costs)
    print('Joint-error lower bound (no rejection):',failure,float(failure))
    print('Zero-error rejection lower bound:',refusal,float(refusal))
    if upper==F(-52437350503,120):
        assert failure==F(173229570849791884239567,324902507929369943052611793768517)
        assert refusal==F(209749402012,4870200117843345)
        assert failure>F(533,10**12) and refusal>F(43,10**6)
    return upper,ranks

def primal(p,certificate):
    I,m,L=data(p)
    groups=sorted(set(p))
    cls=[];blk=[]
    for j,n in enumerate(p):
        cls.extend([groups.index(n)]*n)
        blk.extend([j]*n)
    ci=iter(certificate)
    common=next(ci)
    def take(): return F(next(ci),common)
    x=[take() for i in I]
    y=[take() for i in I]
    b=[take() if L[i]>m[i] else F(1,m[i]) for i in I]
    z=[[F(0)]*len(I) for i in I]
    for i in I:
        for j in range(i):
            z[i][j]=take()
            z[j][i]=-z[i][j]
    N=sum(p)
    T=range(N)
    G=[[F(1)]*N for _ in T]
    ranks=[]
    for t in range(4):
        if t==0 or t==3:
            d=x if t==0 else y
            def X(u,v):
                j=cls[v]
                if t==0:return -L[j]*x[j]/2
                i=cls[u]
                end=0
                if blk[u]==blk[v]:
                    mean=m[i]*b[i]
                    end=1 if u==v else (groups[i]*mean-1)/(groups[i]-1)
                return (end-G[u][v]-(L[i]*d[i] if u==v else 0))/2+z[i][j]
        else:
            d=[take() for i in I]
            q=[take() if m[i]>1 else F(0) for i in I]
            r=[take() if L[i]>m[i] else F(0) for i in I]
            cross={(i,j):take() for i in I for j in I if i!=j}
            def X(u,v):
                i,j=cls[u],cls[v]
                if i!=j:return cross[i,j]
                same=blk[u]==blk[v]
                end=1-m[i]*q[i]*(not same)-((L[i]-m[i])+m[i]*same-L[i]*(u==v))*r[i]
                # An address-diagonal entry has no between-block residual.
                return (end-G[u][v]-(L[i]*d[i] if u==v else 0))/2
        C=[[X(u,v) for v in T] for u in T]
        D=[[L[cls[u]]*d[cls[u]]*(u==v) for v in T] for u in T]
        M=[G[u]+C[u] for u in T]+[[C[v][u] for v in T]+D[u] for u in T]
        from math import lcm
        a=lcm(*(s.denominator for row in M for s in row))
        ranks.append(positive([[int(s*a) for s in row] for row in M]))
        G=[[G[u][v]+C[u][v]+C[v][u]+D[u][v] for v in T] for u in T]
        assert all(G[u][u]==1 for u in T)
    assert next(ci,None) is None
    assert all(G[u][v]==0 for u in T for v in T if blk[u]!=blk[v])
    return ranks

if __name__=='__main__':
    if not __debug__:raise SystemExit("Use assertions.")
    t,x,y,no,yes=json.loads(Path(__file__).with_name('angle_address.json').read_text())
    assert t==4 and x==[7,6,6,6,5]+[1]*8 and y==[6]*5+[1]*8
    rr=primal(y,yes)
    print('Uncompressed joint ranks, dimension 76',rr)
    assert rr==[39,76,76,76]
    score,ranks=dual(x,no)
    print('Dual bound and weight ranks',score,ranks)
    assert score==F(-22931,120)
    stronger=json.loads(Path(__file__).with_name('angle_address_boost.json').read_text())
    bound,weighted=dual(x,stronger)
    print('Stronger dual bound and ranks',bound,weighted)
    assert bound==F(-52437350503,120)
    print("PASS")
