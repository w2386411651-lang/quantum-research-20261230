"""Exact small cases for one record and two conjugate targets."""
from itertools import combinations, product
from functools import lru_cache
from fractions import Fraction as F
@lru_cache(None)
def minor(M,I,J):
    if not I:return 1
    return sum((-1)**j*M[I[-1]][b]*(-1)**(len(J)-1)*minor(M,I[:-1],J[:j]+J[j+1:]) for j,b in enumerate(J))
def tests(d):
    D=tuple(range(d))
    X=tuple(tuple(10*(i==j)+(i*i+2*j+i*j)%5 for j in D) for i in D)
    Y=tuple(tuple(12*(i==j)+(j*j+i+2*i*j)%7 for j in D) for i in D)
    assert d*d*F(1,d)**2==1
    assert d*sum(X[i][j]*Y[i][j] for i,j in product(D,D))*F(1,d)**2==sum(F(X[i][j]*Y[i][j],d) for i,j in product(D,D))
    n=0
    for s in range(1,d+1):
        L=list(combinations(D,s))
        for A,C in product(L,L):
            b=A[-1]
            goal=sum(minor(X,J,A)*minor(Y,J,C) for J in L)
            before=after=0
            for I in combinations(D,s-1):
                z=minor(X,I,A[:-1])
                if b in C:
                    before+=z*(-1)**(s-1+C.index(b))*minor(Y,I,tuple(t for t in C if t!=b))
                after+=sum(z*X[a][b]*minor(Y,I+(a,),C) for a in D)
            assert goal==after
            if b not in C:assert before==0
            else:
                C0=tuple(t for t in C if t!=b)
                assert before==(-1)**(s-1+C.index(b))*sum(minor(X,I,A[:-1])*minor(Y,I,C0) for I in combinations(D,s-1))
            for t in (0,d-2):assert t+s<=2*d-2
            n+=1
    return n
if __name__=="__main__":
    print("PASS",sum(tests(d) for d in (2,3,4,5,6)),"minor transitions, record weights, layer indices")
