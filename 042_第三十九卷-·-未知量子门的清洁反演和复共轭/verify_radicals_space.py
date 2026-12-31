"""Construct a common quadratic extension for all preparation and readout pivots.
Exact field arithmetic, standard library. Certifies the local hypotheses
of the sum-of-two-squares argument. Does not enumerate the unitaries.
"""
from math import lcm
from verify_radicals_input import (K, Q, norm_certificates, check_irreducible,
                                    field_check, signed_gap, signs, sign_poly)

def pivot_list(matrix):
    m = [row[:] for row in matrix]
    out = []
    while m:
        d, vals = m[0][0], m[0][1:]
        if d == 0:
            assert all(v == 0 for v in vals)
            m = [row[1:] for row in m[1:]]
            continue
        out.append(d)
        m = [[y-x*row[0]/d for x,y in zip(vals,row[1:])] for row in m[1:]]
    return out

def check(A, small, prime):
    sizes = sorted(set(small))
    counts = [small.count(i) for i in sizes]
    S, C = sum(small), A+sum(small)-2
    w = [S-2]+[j*m for j,m in zip(sizes,counts)]
    rad = [[Q(A,j), 1] for j in [A]+sizes]
    f, relations = norm_certificates(rad, w, C)
    check_irreducible(f, prime)
    d = len(f)-1
    t, x = field_check(A, sizes, counts, f, rad, w, C, relations)
    G = sum(u/v for u,v in zip(w,t))
    n = [A]+list(small)
    y = [x[0]]+[x[1+sizes.index(j)] for j in small]
    p = [x[0]+(4/G+(t[0]-1)*x[0])/A]
    p.extend((j-1)*v/j for j,v in zip(small,y[1:]))
    assert sum(j*b for j,b in zip(n,p)) == 4*(1+K([0,1])/A)
    F = [[1-p[i] if j==i else 1-(v+u)/2 for j,u in enumerate(y)]
         for i,v in enumerate(y)]
    pivots = pivot_list(F)
    ranks = [len(pivots)]
    for i,b in enumerate(n):
        # H = y I + w J. Each Schur complement has the same form.
        terms = []
        off = p[i]-y[i]
        for step in range(b):
            v = y[i]+off
            if v == 0:
                assert step == b-1
                break
            terms.append(v)
            if step+1 < b:
                off = off*y[i]/v
        ranks.append(len(terms))
        pivots.extend(terms)
    assert ranks == [len(small), A]+[j-1 for j in small]
    assert len(pivots) == sum(n)
    required = pivots + [v/8 for v in x]

    # If f has leading coefficient D (up to sign), Y = D X is integral.
    # M clears every denominator, in powers of Y, for a and a^{-1}.
    assert all(Q(v).denominator == 1 for v in f)
    D = abs(int(f[-1]))
    M = 1
    for a in required:
        for b in (a, a.inverse()):
            for k,c in enumerate(b.a):
                M = lcm(M, Q(c,D**k).denominator)
    # Isolate all signed roots. Choose l,u so u-l*Y > 1 at the
    # physical root, < 0 at all other embeddings.
    I = []
    for s in signs(w):
        lo, hi = Q(0), Q(1)
        assert signed_gap(lo,rad,w,C,s) < 0
        while signed_gap(hi,rad,w,C,s) < 0:
            hi *= 2
        for _ in range(154):
            mid = (lo+hi)/2
            if signed_gap(mid,rad,w,C,s) < 0:
                lo = mid
            else:
                hi = mid
        assert sign_poly(f,lo,lo)*sign_poly(f,hi,hi) == -1
        I.append((lo,hi,s))
    I.sort()
    assert len(I) == d and all(a[1] < b[0] for a,b in zip(I,I[1:]))
    lo,hi,s = I[0]
    assert set(s)=={1}
    assert all(sign_poly(a.a,lo,hi) == 1 for a in required)
    ell = 1
    while (I[1][0]-hi)*D*ell <= 3:
        ell *= 2
    u = int(hi*D*ell)+2
    assert u-hi*D*ell > 1 and u-I[1][0]*D*ell < 0
    h = 8*M*(u-ell*D*K([0,1]))-1
    for i,(lo,hi,_) in enumerate(I):
        assert sign_poly(h.a,lo,hi)==(1 if i==0 else -1)
    assert h+1 == 8*M*(u-ell*D*K([0,1]))
    print('blocks', n, 'd', d, 'Gram ranks', ranks, 'field degree', 2*d)
    print('h = 8*M*(u-ell*D*X)-1, parameters M,u,ell,D:', M,u,ell,D)

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    for A,J,p in [(4,[3],7), (6,[1,2],11), (10,[2,3],11),
                  (18,[1,2,3],13), (27,[1,1,2,3],11), (27,[2,3,4],13)]:
        check(A,J,p)
    print('PASS: exact pivot signs, ranks, common extension and denominator certificates.')
