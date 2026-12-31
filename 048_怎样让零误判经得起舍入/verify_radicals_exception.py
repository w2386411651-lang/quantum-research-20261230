from verify_twentyseven import Q,Poly,X
from math import gcd
a = 5819-3686*X*X
b = 7372*X-2944
f = a+X*b
e = 4232*f-1843*a-736*b
U = (a*a-b*b)*e*e
V = 6075*6075*a*a*f*f
T = 2*b*e-1472*a*f-(1472*a+5819*b)*a
W = 6*6075*6075*a*a*f*f
def check_cover():
    assert len(U)==len(V)==9 and U.gcd(V)==Poly(1)
    assert len(e.simple())==3 and len((e*(a*a-b*b)).simple())==7
    assert len((a*f).simple())==5
    H,r = (U.derivative()*V-U*V.derivative()).divrem(e*a*f)
    assert not r and len(H)==len(H.simple())==8
    assert H.gcd(U*V)==Poly(1)
    # The eighth simple critical point is m=infinity.
    assert U[-1]*V[-1] and H.gcd(U*V[-1]-V*U[-1])==Poly(1)
    powers=[Poly(1)]
    for _ in range(6):powers.append((powers[-1]*U).divrem(H)[1])
    for j in range(6):
        for k in range(6-j):powers[k]=(powers[k]*V).divrem(H)[1]
    # U^j V^(6-j) modulo H, j=0,..,6
    pivots={}
    for row in powers:
        while row and len(row) in pivots:
            row=row-pivots[len(row)]*row[-1]
        assert row
        pivots[len(row)]=row.monic()
    assert len(pivots)==7
    print('Eight remaining branch values simple and distinct, verified over Q.')

def check_seven():
    from verify_twentyseven import check_factors
    m = Q(-1,3)
    rate = U(m)/V(m)
    assert rate == Q(191244806958001,203674393295970025)
    assert 0 < rate < Q(1,100)
    assert b(m)/a(m) == Q(-48612,48685)
    P,r = (U-rate*V).divrem(X-m)
    assert not r and len(P)==8 and P(m)!=0
    assert P.gcd(W)==Poly(1)
    assert (T*T).divrem(P)[1].monic()!=W.divrem(P)[1].monic()
    facts = {31:(23,[[28,3,1],[2,27,30,18,27,1]]),
             47:(26,[[24,45,5,28,42,27,28,1]])}
    for p,record in facts.items():
        coeffs=[c.numerator*pow(c.denominator,-1,p)%p for c in P]
        check_factors(coeffs,p,record)
    print('Rate',rate,'nonphysical root',m,'remaining group S7 and E nonconstant.')

def check_subgroups():
    from itertools import combinations
    # An orbit of size k gives a map to the k-set curve.
    def index(k,swaps):
        p=list(range(8))
        for a in range(0,2*swaps,2):
            p[a],p[a+1]=a+1,a
        return sum(tuple(sorted(p[z] for z in s))!=s
                   for s in combinations(range(8),k))//2
    for k in range(1,5):
        from math import comb
        d=comb(8,k)
        ram=[index(k,j) for j in [1,2,4]]
        g=1-d+(8*ram[0]+ram[1]+ram[2])//2
        print('subset size, degree, indices and genus',k,d,ram,g)
        assert g==0 if k==1 else g>=2
    # If every component in the transposition graph has size <=5,
    # the maximal number of transpositions is 10+3 = 13.
    def bounds(total,cap):
        if total==0:
            yield 0
        for s in range(1,min(total,cap)+1):
            for n in bounds(total-s,s):
                yield n+s*(s-1)//2
    assert max(bounds(8,5))==13
    assert 8*(28-13)>4*28

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    check_cover()
    check_seven()
    check_subgroups()
    print('PASS: ramification, subgroup bounds and degree-seven certificate.')
