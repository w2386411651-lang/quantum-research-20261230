from flint import nmod_poly
from math import isqrt

def pol(A,J,prime):
    def poly(a=()):return nmod_poly([x%prime for x in a],prime)
    S=sum(J)
    F=[poly(),poly([1])]
    terms=[(j*A*J.count(j)**2,j*j*J.count(j)**2) for j in sorted(set(J))]+[((S-2)**2,(S-2)**2)]
    for idxq,(a,b) in enumerate(terms):
        q=poly([a,b])
        n=len(F)-1
        if idxq==len(terms)-1:
            C=A+S-2
            u=v=poly()
            for p in reversed(F):
                u,v=C*u+q*v+p,u+C*v
            return u*u-q*v*v
        qs=[q**k for k in range(n//2+1)]
        H=[[poly() for _ in range(n+1)] for _ in range(2)]
        for i,p in enumerate(F):
            if not p:continue
            u=1
            for k in range(i+1):
                H[k%2][i-k]+=p*qs[k//2]*(u%prime)
                u=(u*(i-k))//(k+1)
        E,O=H
        even=range(0,n+1,2) if n>1 else (1,)
        odd=range(1,n,2) if n>1 else (0,)
        G=[poly() for _ in range(2*n+1)]
        for term,idx,c in [(E,even,1),(O,odd,-q)]:
            for i in idx:
                for j in idx:
                    if j>i:break
                    G[i+j]+=term[i]*term[j]*c*(1 if i==j else 2)
        F=G

def prime(p):return p>1 and all(p%i for i in range(2,isqrt(p)+1))
def motion(typ):
    m=1
    for x in typ:m|=m<<x
    return m

certificates="""
3 1 18 13 23 59
3 0 27 11 23 67
3 2 27 13 31 11
4 1 38 71 107 61
4 0 52 29 43 173
4 2 55 79 251 37
5 1 71 229 233 73
5 0 89 53 67 269
5 2 97 107 229 173
6 1 118 271 389 79
6 0 140 643 347 823
6 2 156 197 157 457
7 1 182 1483 1123 617
7 0 210 823 1481 571
7 2 235 257 2549 127
8 1 266 983 1021 1123
8 0 300 1373 3079 157
8 2 336 773 2213 571
9 1 373 2437 3907 1283
9 0 413 4597 3307 1493
9 2 461 2039 2393 1069
10 1 505 1279 1427
10 0 551 2153 2393
10 2 615 2063 3373 2689
"""

def minimum(J):
    if len(J)==1:return 1+J[0]
    k=10**50
    l=sum(isqrt(j*k*k) for j in J)
    A=l*l//(k*k)+1
    assert (A-1)*k*k<l*l and (l+len(J))**2<A*k*k
    return A

def check(A,J,primes,display=True):
    assert A==minimum(J)
    r=len(set(J))
    degree=2**r-int(J.count(1)==1)
    possible=(1<<(degree+1))-1
    cycle=transposition=jordan=odd=False
    modes=[]
    for p in primes:
        assert prime(p)
        g=pol(A,J,p)
        assert g.degree()==degree
        assert g.gcd(g.derivative()).degree()==0
        unit,fs=g.factor()
        product=nmod_poly([unit],p)
        typ=[]
        for h,k in fs:
            assert k==1
            product*=h
            typ.append(h.degree())
        assert product==g
        typ.sort()
        modes.append((p,typ))
        possible&=motion(typ)
        if degree-1 in typ or (2*typ[-1]>degree and prime(typ[-1])):cycle=True
        if [x for x in typ if x%2==0]==[2]:transposition=True
        if prime(typ[-1]) and 2*typ[-1]>degree and typ[-1]<=degree-3:jordan=True
        if (degree-len(typ))%2:odd=True
    assert possible==(1<<degree)+1
    assert degree==2 or (cycle and transposition) or (jordan and odd)
    if display:print('S',degree,'N',sum(J)+A,'A',A,'small side',J,'factors',modes,flush=True)
    return degree,sum(J)+A

def main():
    if not __debug__:raise SystemExit('Keep assertions enabled')
    # Three lower thresholds
    check(4,[3],[7])
    check(6,[1,2],[11,17])
    check(10,[2,3],[11,17,23])
    seen={}
    for line in certificates.strip().splitlines():
        r,style,A,*primes=map(int,line.split())
        J=list(range(style,style+r)) if style else [1]+list(range(1,r+1))
        d,N=check(A,J,primes)
        seen[r,style]=N
    rmax=max(r for r,_ in seen)
    for r in range(3,rmax+1):
        u,v,w=[seen[r,k] for k in [1,0,2]]
        assert u<v<w<minimum(list(range(1,r+2)))+(r+1)*(r+2)//2
        print('Thresholds',r,u,v,w)
    print('PASS: all exact degrees, symmetry certificates and threshold sizes.')

if __name__=='__main__':main()
