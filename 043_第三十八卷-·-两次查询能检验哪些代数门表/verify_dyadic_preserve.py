"""A one-query example with dependent rows and a non-dyadic basis change.
No floating point, third-party packages or external data are used.
"""
from fractions import Fraction as Q
from math import isqrt, factorial

def dot(u,v):
    return sum(a*b for a,b in zip(u,v,strict=True))

def mv(A,u):
    return [dot(row,u) for row in A]

def determinant(A):
    if not A:
        return 1
    return sum((-1)**j*x*determinant([row[:j]+row[j+1:] for row in A[1:]])
               for j,x in enumerate(A[0]))

def solve(A,b):
    det=determinant(A)
    assert det
    return [Q(determinant([row[:j]+[v]+row[j+1:] for row,v in zip(A,b)]),det)
            for j in range(len(A))]

def dyad(a):
    return a.denominator & (a.denominator-1) == 0

def grid_above(x):
    n=0
    while (1<<n)<x:
        n+=1
    return n

def check(bits):
    states=[[0]*4]+[[int(i!=j) for i in range(4)] for j in range(4)]
    inputs=[x+[y,int(any(x))] for y in (0,1) for x in states]
    chars=[[1]+[(-1)**x for x in t] for t in inputs]
    B=[row[:-1] for row in chars]
    r=6
    D=abs(determinant(B[:r]))
    assert D==96
    chi=[row[-1] for row in chars]
    u=[Q(i,3) for i in (-1,1,1,1,1,0)]
    assert mv(B,u)==chi
    directions=[[1,-1,0,0,0,0],[2,1,1,1,1,0],
                [0,0,1,-1,0,0],[0,1,0,-1,-1,1]]
    rad=[2,3,5,7]
    d=len(rad)
    eps=Q(1,2**bits)
    tau=eps/8
    lam=1-tau
    a=Q(1,2**((grid_above(2*r/tau)+1)//2))
    m=grid_above(64*r*r*factorial(r-1)*d/tau)
    delta=Q(1,2**m)
    s=D*delta*((1-tau)//(D*delta))
    assert lam**2+2*r*a*a<1
    assert tau/(8*r)<a*a<=tau/(2*r)
    assert 1-2*tau<=s<=1-tau and dyad(s/D)
    source=[]; main=[]; target=[]; rounded=[]; corrections=[]
    leaked=zeros=0
    for v,p in zip(directions,rad):
        # The only exact irrational used in this test is sqrt(p)/256.
        coarse=Q(isqrt(p*2**(2*m)),256*2**m)
        assert coarse**2<Q(p,256**2)<(coarse+delta/256)**2
        raw=[coarse*x for x in v]+[delta/16]
        source.append(raw)
        b=mv(chars,raw)
        main.append(b)
        c=solve(B[:r],b[:r])
        assert mv(B,c)==b and not all(dyad(x) for x in c)
        # Find a mesh point along the known integer direction v using
        # only b, v and delta. Validate all tests without knowing p.
        j=next(i for i,x in enumerate(v) if x)
        q=c[j]/v[j]
        for adj in range(5):
            z=max(0,(q//delta-adj)*delta)
            chat=[z*x for x in v]
            y=mv(B,chat)
            if all(h==0 or (1 if h>0 else -1)*(w-h)>=delta/2
                   for w,h in zip(b,y)):
                break
        else:
            raise AssertionError('failed safety test')
        assert max(abs(h-x) for h,x in zip(chat,c))<=3*r*factorial(r-1)*delta
        C=[lam*s*(h-x)/a for h,x in zip(chat,c)]
        assert all(dyad(h) for h in C)
        assert all(dyad(lam*(h-x)/a) for h,x in zip(chat,c)) == (lam.numerator%3==0)
        corrections.append(C)
        probs=[]; actual=[]
        for i,t in enumerate(mv(B,v)):
            assert abs(b[i]-t*coarse)+abs(t)*delta/256<=delta/4
            val=s*lam*b[i]+a*dot(B[i],C)
            assert val==lam*s*y[i]
            exact=Q(p*t*t,256**2)
            assert (1-eps)*exact <= val*val <= exact
            if exact==0:
                zeros+=1
                leaked+=int(b[i]!=0)
                assert val==0
            else:
                assert val*t>0
            probs.append(exact);actual.append(val*val)
        target.append(probs);rounded.append(actual)
    # Seven character pairs with entries 1/4. Two further rejection
    # entries of 1/4 make unit total mass. The first component in each
    # active pair is chi/4. These maps are strict contractions.
    assert 16*sum(dot(row,row) for row in source)<1
    assert 16*sum(Q(p*dot(row,row),256**2) for row,p in zip(directions,rad))<1
    norm=sum(dot(row,row) for row in corrections)
    assert norm<tau/32 and s*s+norm<=1-tau
    err=max(sum(P)-sum(Qp) for P,Qp in zip(zip(*target),zip(*rounded)))
    assert err<=eps and zeros==leaked==22
    assert all(sum(u)<=1 for u in zip(*target))
    print('bits',bits,'rank',r,'abs(det)',D,'false positives before',leaked,
          'after',0,'all losses <= 2^-'+str(bits))
    return rounded

if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions enabled')
    prev=None
    for precision in [1,2,3,4,8,12,16,24,32,48,64,100]:
        current=check(precision)
        if prev is not None:
            assert all(a<=b for row,s in zip(prev,current) for a,b in zip(row,s))
        prev=current
    print('PASS: exact Walsh correction and all output inequalities.')
