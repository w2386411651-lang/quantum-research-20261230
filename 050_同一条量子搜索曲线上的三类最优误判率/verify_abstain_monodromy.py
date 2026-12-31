"""Local algebra and permutation checks for capacity-abstain-monodromy.md.

Python 3.11+, standard library.  These finite tests are not used to infer
generic irreducibility or the universal statement in the article.
"""
from fractions import Fraction as Q
from itertools import combinations
from collections import Counter

from abstain import route, saturated, turn
from abstain_decide import X, piece, knots, tests, norm


def check_piece(K, b, T, x, f):
    j, n = f.global_steps, f.local_steps
    assert j >= 1 and n >= 1 and j+n+1 == T and f.kappa is not None
    assert (1-f.kappa*f.kappa).sign() == 1
    assert (f.p*x-f.s).sign() == 1
    m, h = K*(b-1), K-1
    H = m+1
    P, S = turn(K*b, j)
    t = P-S
    cos, y = turn(b, n)
    r, l = (1-cos)/K, (b-1)*y
    assert 0 < r < Q(1,K) and l > r and l*l == m*r*(2-K*r)
    u, V, w, Z, W = piece(K, b, T, x)
    a, d2, c = W
    d = d2/2
    D = a*c-d*d
    assert u == (m*(1-r)-l)*t/H and w == (m*r+l)*t/H
    assert d*H*H/(H-m*t*t) == l*(1-2*r)+(m-2)*r-(m-K)*r*r
    assert d > 0 and D > 0 and c > 0 and u > 0 and u*u > a > 0 and w > 0
    assert V == -a-d*X and Z == d+c*X
    assert V*V+D*X*X == a*W
    assert (f.p.a, f.s.a) == (u, w)
    for g, p in ((f.p, V), (f.s, Z)):
        assert g.b*p(x) > 0 and g.b*g.b*g.d*W(x) == p(x)**2
    _, _, refusal, _ = tests(K, b, T, Q(1, 3), Q(0), x)
    F = norm(refusal, W)
    assert len(F) == 9 and F[-1] == (u*u*c-d*d)**2
    # Check the rational parameter without any irrational coefficients.
    # z = sqrt(D) m0, where m0 denotes the circular parameter of the article.
    z = X
    L = D-z*z-2*d*z
    C = D+z*z
    A = a*2*z
    assert L*L*a+L*A*2*d+A*A*c == a*C*C
    assert L*L-A*A and (L*L-A*A).gcd(C).monic() == type(X)(1)
    assert (a*L+d*A) == a*(D-z*z)
    assert (D-z*z)*(D-z*z)+4*D*z*z == C*C


def examples():
    # Each row must give at least one nondegenerate positive-error bridge.
    cases = [(3, 9, 3), (4, 8, 3), (6, 9, 3), (12, 10, 3),
             (378, 11, 3), (379, 12, 3), (3, 19508, 3),
             (3, 30, 4), (4, 40, 6), (3, 200, 10), (3, 200, 13),
             (9, 50, 10), (30, 100, 17), (3, 1000, 22)]
    pairs = set()
    count = 0
    for K, b, T in cases:
        assert not saturated(K,b,T)
        cuts = knots(K,b,T)
        found = 0
        for left, right in zip(cuts,cuts[1:]):
            x = (left+1023*right)/1024
            f = route(K,b,T,x)
            if not f.local_steps or f.kappa is None or (f.p*x-f.s).sign() <= 0:
                continue
            check_piece(K,b,T,x,f)
            pairs.add((f.global_steps, f.local_steps))
            found += 1
        assert found, (K,b,T)
        count += found
    assert max(n for j,n in pairs) >= 10 and max(j for j,n in pairs) >= 2
    print('Exact identities at', count, 'points for', len(cases), 'instances.')
    print('Global steps, local steps:', sorted(pairs))


def product(u, v):
    return tuple(u[i] for i in v)


def support(u):
    return {i for i, j in enumerate(u) if i != j}


def double_transpositions():
    for a, b, c, d in combinations(range(8), 4):
        for i, j, k in ((b,c,d), (c,b,d), (d,b,c)):
            p = list(range(8))
            p[a], p[i], p[j], p[k] = i, a, k, j
            yield tuple(p)


def groups():
    doubles = list(double_transpositions())
    assert len(set(doubles)) == 210
    counts = Counter()
    for p, q in combinations(doubles, 2):
        t = len(support(p) & support(q))
        if t not in (1, 3):
            continue
        g = product(p,q)
        if t == 1:
            g = product(g,g)
        n = len(support(g))
        assert n == 3 or (t == 3 and n == 5)
        a = min(support(g))
        orbit = set()
        for _ in range(n):
            orbit.add(a)
            a = g[a]
        assert len(orbit) == n
        if n == 5:
            assert all(any(len((orbit-{i}) & set(B)) == 1 for i in orbit)
                       for B in combinations(range(8),4) if len(orbit & set(B)) <= 2)
        counts[t,n] += 1
    assert set(counts) == {(1,3), (3,3), (3,5)}
    # All elementary affine generators in dimension three act evenly.
    vectors = range(8)
    for i in range(3):
        gens = [[x^(1<<i) for x in vectors]]
        for j in range(3):
            if i != j:
                gens.append([x^(((x>>j)&1)<<i) for x in vectors])
        for g in gens:
            assert sorted(g) == list(vectors)
            assert sum(g[x] > g[y] for x,y in combinations(vectors,2)) % 2 == 0
    print('Two double transpositions (intersection, cycle length):', dict(counts))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O so that assertions are checked.')
    examples()
    groups()
    print('PASS: conic coefficients, degree and finite group checks.')
