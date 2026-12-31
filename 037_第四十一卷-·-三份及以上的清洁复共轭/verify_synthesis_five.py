"""Exact finite arithmetic checks for capacity-synthesis-five.md. Python >=3.9.

No third-party modules. One memory slice at the center is a 2 by 2 matrix
of quadratic polynomials in a,b,c,d. Keys (q,i,word) record a matrix unit
and a sorted tuple of variable indices 0,1,2,3. Coefficients are rational.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement, permutations, product
from math import comb, factorial


BITS = range(2)
INDEX = range(4)
PAIRS = tuple(product(BITS, repeat=2))
PERMS = tuple(permutations(range(3)))


def finish(d):
    return {k:v for k,v in d.items() if v}


def plus(*terms):
    d = defaultdict(Q)
    for v in terms:
        for k,c in v.items():
            d[k] += c
    return finish(d)


def scale(a, v):
    return finish({k:a*c for k,c in v.items()})


def minus(v, w):
    return plus(v, scale(-1,w))


def mm(v,w):
    d = defaultdict(Q)
    for (q,i,m),a in v.items():
        for (j,k,n),b in w.items():
            if i == j:
                d[q,k,tuple(sorted(m+n))] += a*b
    return finish(d)


def unit(i,j,word=()):
    return {(i,j,word):Q(1)}


def det(v):
    d = defaultdict(Q)
    for (q,i,m),c in v.items():
        d[q,i,tuple(sorted(m+(0,3)))] += c
        d[q,i,tuple(sorted(m+(1,2)))] -= c
    return finish(d)


def divide_det(v):
    # Eliminate terms containing a*d, checking that no remainder survives.
    d = {}
    while v:
        k = next(((q,i,m) for q,i,m in v if (0 in m and 3 in m)), None)
        assert k is not None, "polynomial not divisible by the determinant"
        q,i,m = k
        w = scale(v[k],unit(q,i,m[1:-1]))
        d = plus(d,w)
        v = minus(v,det(w))
    return d


def adj(v):
    return {(1-i,1-q,m):c if q==i else -c for (q,i,m),c in v.items()}


U = {(q,i,(2*q+i,)):Q(1) for q,i in PAIRS}
W = adj(U)
IDENTITY = plus(unit(0,0),unit(1,1))
BASIS = [unit(i,j,m) for i,j in PAIRS
         for m in combinations_with_replacement(INDEX,2)]


def inverse_argument(v):
    """Replace the variable by adj(U)."""
    return {(q,i,tuple(sorted((3,1,2,0)[j] for j in m))):
            c*(-1)**(m.count(1)+m.count(2)) for (q,i,m),c in v.items()}


def reverse(v):
    """If A has no doubly symmetric part, return B in (1), clearing det."""
    return divide_det(mm(mm(W,inverse_argument(v)),W))


@lru_cache(None)
def moment(m):
    # c = -conjugate(b), d = conjugate(a). Integrate both phases, then
    # integrate z^p(1-z)^q on [0,1].
    a,b,c,d = (m.count(j) for j in INDEX)
    if a!=d or b!=c:
        return Q(0)
    return Q((-1)**c*factorial(a)*factorial(b),factorial(a+b+1))


def mean(v):
    d = defaultdict(Q)
    for (q,i,m),a in v.items():
        d[q,i,()] += a*moment(m)
    return finish(d)


@lru_cache(None)
def inner_entry(m,n):
    return Q((-1)**(m.count(1)+m.count(2)),2)*moment(tuple(3-k for k in m)+n)


def inner(v,w):
    return sum((a*b*inner_entry(m,n) for (q,i,m),a in v.items()
                for (s,j,n),b in w.items() if q==s and i==j),Q(0))


def L(v):
    d = defaultdict(Q)
    for (q,i,(a,b)),c in v.items():
        r,s = divmod(a,2)
        h,t = divmod(b,2)
        x = (r,h,i)
        for k,l,m in PERMS:
            d[q,x[m],tuple(sorted((2*x[k]+s,2*x[l]+t)))] += c/6
    return finish(d)


def R(v):
    d = defaultdict(Q)
    for (q,i,(a,b)),c in v.items():
        r,s = divmod(a,2)
        h,t = divmod(b,2)
        y = (s,t,q)
        for k,l,m in PERMS:
            d[y[m],i,tuple(sorted((2*r+y[k],2*h+y[l])))] += c/6
    return finish(d)


def P(v):
    return det(mean(v))


def Qproj(v):
    return mm(mm(W,mean(mm(mm(U,v),U))),W)


def M(v):
    return plus(P(v),Qproj(v))


def sym3(x,y):
    return Q(sum(tuple(x[k] for k in p)==y for p in PERMS),6)


def check_constants():
    for (r,i),(s,j) in product(PAIRS,repeat=2):
        tr = sum(sym3((r,h,i),(s,h,j)) for h in BITS)
        match = int((r,i)==(s,j))+int((r,i)==(j,s))
        assert tr == Q(2,3)*match
    for j in range(3):
        assert Q(1,comb(3,j))+Q(1,comb(3,j+1)) == Q(4,3*comb(2,j))
    assert mm(W,U)==mm(U,W)==det(IDENTITY)
    assert inverse_argument(U)==W
    for q,i in PAIRS:
        c = unit(q,i)
        assert mean(mm(mm(W,c),W))==scale(Q(-1,2),adj(c))
        a = scale(Q(2,3),minus(det(c),mm(mm(W,adj(c)),W)))
        assert mean(a)==c and mean(reverse(a))==scale(-1,adj(c))
        assert M(a)==scale(Q(3,2),a)
        assert not R(a) and not L(a)
        # Evaluate at every matrix unit. Exactly one choice reads the entry.
        values = [v for (row,col,word),v in a.items() if word[0]==word[1]]
        assert len(values)==1 and abs(values[0])==Q(2,3)
    print("PASS partial trace, coefficient norms, adjugate means and 4 denominator tests")


def check_prefix():
    # For one fixed memory coordinate eta, first retain h as the output.
    # Any subsequent isometry preserves the two bilinear forms since neither
    # L nor P acts on the output row. No conditions on H are needed here.
    def projected(x,y,sign):
        return Q(int(x==y)+sign*int(x==y[::-1]),2)
    rows = []
    for (r,i),(s,t) in product(PAIRS,repeat=2):
        f = plus(*(unit(h,i,tuple(sorted((2*r+s,2*h+t)))) for h in BITS))
        rows.append(((r,i),(s,t),P(f),L(f)))
    for (ri,st,p,l),(uv,xy,q,k) in product(rows,repeat=2):
        assert inner(p,q)==Q(1,4)*int(ri==uv)*projected(st,xy,-1)
        assert inner(l,k)==Q(2,9)*projected(ri,uv,1)*projected(st,xy,1)
    print("PASS 256 coefficient pairs for both two-query prefix identities")


def check_center():
    assert len(BASIS)==40
    rows = []
    tr_lr = tr_l = tr_r = tr_p = tr_q = 0
    for f in BASIS:
        l,r = L(f),R(f)
        p,q = P(f),Qproj(f)
        lr = L(r)
        assert lr==R(l)
        assert L(l)==l and R(r)==r and P(p)==p and Qproj(q)==q
        assert not L(p) and not L(q) and not R(p) and not R(q)
        assert P(Qproj(p))==scale(Q(1,4),p)
        assert Qproj(P(q))==scale(Q(1,4),q)
        m = plus(p,q)
        # M(M-I/2)(M-3I/2) = 0.
        assert not minus(M(M(m)),minus(scale(2,M(m)),scale(Q(3,4),m)))
        tr_l += l.get(next(iter(f)),0)
        tr_r += r.get(next(iter(f)),0)
        tr_p += p.get(next(iter(f)),0)
        tr_q += q.get(next(iter(f)),0)
        tr_lr += lr.get(next(iter(f)),0)
        a = minus(f,lr)
        b = reverse(a)
        assert mm(U,a)==mm(inverse_argument(b),W)
        assert reverse(b)==a and not L(R(b))
        assert reverse(R(a))==L(b) and reverse(L(a))==R(b)
        rows.append((f,l,r,p,q,a,b))
    assert (tr_l,tr_r,tr_lr,tr_p,tr_q)==(24,24,16,4,4)
    # Bilinear tests on all basis pairs. The vectors f-LR(f) span ker LR.
    for left,right in product(rows,repeat=2):
        for k in (1,2,3,4):
            assert inner(left[k],right[0])==inner(left[0],right[k])
        assert inner(left[5],right[5])==inner(left[6],right[6])
        assert inner(left[0],right[0])==inner(right[0],left[0])
    print("PASS 40 basis elements, 1600 pairs, ranks L/R/LR/P/Q = 24/24/16/4/4")
    print("PASS reverse isometry, swapped projections, sum spectrum in {0,1/2,3/2}")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Do not disable assertions.")
    check_constants()
    check_prefix()
    check_center()
