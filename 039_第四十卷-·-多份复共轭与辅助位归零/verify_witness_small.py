"""Exact checks for one-query, three-bit relations. Standard library only."""
from fractions import Fraction
from itertools import combinations, permutations, product
from collections import Counter

N = range(4)
PAIRS = tuple(combinations(N, 2))
SIGNS = tuple((1, *s) for s in product((1, -1), repeat=3))
EDGES = tuple(tuple(int(i == j) + b*int(i == k) for i in N)
              for j, k in PAIRS for b in (1, -1))
V = EDGES + SIGNS
ALL = (1 << len(V)) - 1

# (trace, direction numbers, multiplicities, a subbasis with dyadic inverse).
FRAMES = (
    (4,  (0, 1), (1, 1), (0, 1)),
    (16, (0, 10, 17, 18), (2, 2, 1, 1), (0, 10, 17, 18)),
    (16, (12, 15, 17, 18), (1, 1, 1, 1), (12, 15, 17, 18)),
    (16, (0, 2, 4, 7, 9, 11, 19), (1,)*7, (0, 2, 4, 19)),
    (20, (0, 2, 7, 18, 19), (2, 2, 2, 1, 1), ()),
    (24, (0, 16, 17, 18, 19), (4, 1, 1, 1, 1), (0, 16, 17, 18)),
    (28, (0, 2, 4, 15, 17, 18, 19), (2, 2, 2, 1, 1, 1, 1), (0, 2, 4, 15)),
)
# (permitted set, coefficients of P, (i, denominator, numerator, coefficients of Q)).
# The second form also has diagonal denominator * E_ii - numerator * I.
Z = (0,)*6
FORBID = (
    ((0, 2, 4, 6, 8, 10, 12, 14, 16, 18, 19), (1, 1, 4, 3, 2, 2), None),
    ((0, 2, 4, 6, 8, 11, 12, 13, 14, 15), (6, 1, 1, 1, 1, -1), None),
    ((0, 2, 4, 6, 8, 11, 12, 13, 14, 17, 18, 19), (1, 1, 1, 3, 3, -2), None),
    ((0, 2, 4, 7, 9, 11, 13, 14, 15, 16, 17, 18), (1, 1, 1, -2, -2, -2), None),
    ((6, 8, 10, 13, 14, 15, 16, 17, 18), Z, (1, 6, 1, (0, 0, 0, 2, 2, 2))),
    ((4, 8, 10, 13, 15, 17, 18), Z, (4, 14, 5, (-2, -2, -4, -2, -4, -4))),
    ((2, 4, 6, 8, 10, 12, 13, 14, 17, 18, 19), (0, 1, 1, 1, 1, 0),
     (1, 6, 1, (0, 1, 1, -1, -1, 2))),
    ((2, 4, 6, 8, 11, 15, 16, 19), Z, (3, 10, 3, (2, -4, 6, -4, 6, 4))),
    ((0, 2, 4, 6, 8, 11, 12, 13, 14, 15, 19), (2, 0, 0, 1, 1, 0),
     (2, 10, 1, (0, 2, 2, 0, 0, -2))),
)
MIX = ((20, 2, 24, 1), (20, 5, 28, 1), (24, 3, 28, 2))


def power2(n):
    return n > 0 and (n & (n-1)) == 0


def mask(ids):
    return sum(1 << i for i in ids)


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def determinant(M):
    if not M:
        return 1
    return sum((-1)**j*x*determinant([r[:j]+r[j+1:] for r in M[1:]])
               for j, x in enumerate(M[0]) if x)


def kernel(M, n):
    """Basis of right nullspace of M with n columns."""
    A = [list(map(Fraction, row)) for row in M]
    piv = []
    for j in range(n):
        k = len(piv)
        i = next((i for i in range(k, len(A)) if A[i][j]), None)
        if i is None:
            continue
        piv.append(j)
        A[k], A[i] = A[i], A[k]
        A[k] = [x/A[k][j] for x in A[k]]
        for i, row in enumerate(A):
            if i != k:
                A[i] = [x-row[j]*y for x, y in zip(row, A[k])]
    basis = []
    for j in range(n):
        if j in piv:
            continue
        v = [Fraction(i == j) for i in range(n)]
        for i, b in enumerate(piv):
            v[b] = -A[i][j]
        assert all(dot(row, v) == 0 for row in M)
        basis.append(v)
    return basis


def canonical(v):
    s = next(x for x in v if x)
    return tuple(s*x for x in v)


def symmetries():
    for perm in permutations(N):
        for signs in SIGNS:
            yield tuple(V.index(canonical(tuple(v[perm[i]]*signs[i] for i in N))) for v in V)


def check_frames():
    for trace, ids, mult, basis in FRAMES:
        assert len(ids) == len(mult) == len(set(ids)) and min(mult) > 0
        D = [[sum(w*V[z][i]*V[z][j] for z, w in zip(ids, mult)) for j in N] for i in N]
        assert all(D[i][j] == 0 for i, j in PAIRS) and sum(D[i][i] for i in N) == trace
        support = [i for i in N if D[i][i]]
        if trace == 20:
            continue
        assert set(basis) <= set(ids) and len(basis) == len(support)
        det = determinant([[V[z][i] for i in support] for z in basis])
        assert power2(abs(det))
        if trace != 4:
            assert len(support) == 4
        if power2(trace):
            assert 256 % (2*trace) == 0
    for m, u, n, v in MIX:
        assert min(u, v) > 0 and 256 % (2*(m*u+n*v)) == 0
    assert {tuple(sorted((a, b))) for a, _, b, _ in MIX} == set(combinations((20, 24, 28), 2))


def restriction(U, cross, diag=(0,)*4):
    """Matrix of twice the given quadratic form in basis U."""
    def entry(x, y):
        return (2*sum(diag[i]*x[i]*y[i] for i in N) +
                sum(a*(x[i]*y[j]+x[j]*y[i]) for (i, j), a in zip(PAIRS, cross)))
    return [[entry(x, y) for y in U] for x in U]


def check_forms():
    counts = [0]*len(FORBID)
    for bits in range(256):
        F = [v for i, v in enumerate(SIGNS) if bits & (1 << i)]
        A = {j for j, v in enumerate(V) if all(dot(v, z) == 0 for z in F)}
        U = kernel(F, 4)
        if not U:
            continue
        for t, (ids, p, eq) in enumerate(FORBID):
            if not A <= set(ids):
                continue
            counts[t] += 1
            P = restriction(U, p)
            for k in range(1, len(U)+1):
                for J in combinations(range(len(U)), k):
                    det = determinant([[P[i][j] for j in J] for i in J])
                    assert det >= 0 and (eq is not None or det > 0)
            if eq is None:
                continue
            i, d, b, q = eq
            assert not power2(Fraction(b, d).denominator)
            K = [[dot(x, col) for col in zip(*U)] for x in kernel(P, len(U))]
            diag = tuple(d*int(j+1 == i) - b for j in N)
            assert not any(any(row) for row in restriction(K, q, diag))
    assert min(counts) > 0
    print('nonzero allowed subspaces checked per form:', *counts)


def submasks(s):
    t = s
    while t:
        yield t
        t = (t-1) & s
    yield 0


def cover():
    G = tuple(symmetries())
    assert len(set(G)) == 192 and all(sorted(g) == list(range(20)) for g in G)
    def orbit(ids):
        return {mask(g[i] for i in ids) for g in G}
    flags = bytearray(ALL+1)
    for t, ids, _, _ in FRAMES:
        bit = {4:1, 16:1, 20:2, 24:4, 28:8}[t]
        for a in orbit(ids):
            for e in submasks(ALL ^ a):
                flags[a | e] |= bit
    for ids, _, eq in FORBID:
        bit = 16 if eq is None else 32
        for a in orbit(ids):
            for e in submasks(a):
                flags[e] |= bit
    # On the full promise a label v may be allowed exactly where v.z != 0.
    for z in SIGNS:
        for s in submasks(mask(i for i, v in enumerate(V) if dot(v, z) == 0)):
            flags[s] |= 64
    for v in V:
        F = [z for z in SIGNS if dot(v, z) == 0]
        assert len(kernel(F, 4)) == 1
    # On one or two bits even real feasibility forces a pair of opposite edges.
    for n in (1, 2):
        X = [(*s, *((1,)*(4-n))) for s in product((1, -1), repeat=n)]
        possible = {0}
        for b in range(1 << len(X)):
            F = [v for i, v in enumerate(X) if b & (1 << i)]
            a = mask(i for i, v in enumerate(V) if all(dot(v, z) == 0 for z in F))
            possible.update(e | a for e in list(possible))
        for a in possible:
            parity = any(((a >> (2*i)) & 3) == 3 for i in range(6))
            assert bool(flags[a] & 15) == parity
        print('bits, sets, real feasible:', n, len(possible), sum(bool(flags[a] & 15) for a in possible))
    ans = Counter()
    for z in flags:
        real = bool(z & 15)
        exact = bool(z & 1) or (z & 14) not in (0, 2, 4, 8)
        assert real == (not (z & 16))
        assert exact == (not (z & 48))
        assert not real or not (z & 64)
        ans[(not bool(z & 64), real, exact)] += 1
    print('all direction sets:', sum(ans.values()), dict(ans))


def classify(allowed):
    """Input {binary string: iterable of legal labels}. Return exact witnesses.

    The four coordinates use (first bit, second bit, third bit, idle);
    unused bit positions are also idle. A frame record (j, label, c)
    contributes c copies of the coordinate V[j].z/sqrt(trace).
    For a dyadic witness use 256 as trace and amplitude divisor 16.
    """
    table = {x: tuple(labels) for x, labels in allowed.items()}
    if (not table or len({len(x) for x in table}) != 1 or
            not all(1 <= len(x) <= 3 and set(x) <= {'0', '1'} for x in table)):
        raise ValueError('nonempty promise on one to three bits required')
    labels = dict.fromkeys(a for row in table.values() for a in row)
    chars = {x: tuple(1-2*int(c) for c in x.ljust(4, '0')) for x in table}
    owner = {}
    for a in labels:
        F = [chars[x] for x in table if a not in table[x]]
        if not F:
            return dict(real=True, dyadic=True, queries=0, constant=a)
        for j, v in enumerate(V):
            if all(dot(v, z) == 0 for z in F):
                owner[j] = a
    frames = {}
    for g in symmetries():
        for t, ids, mult, _ in FRAMES:
            if t not in frames and all(g[i] in owner for i in ids):
                frames[t] = [(g[i], owner[g[i]], c) for i, c in zip(ids, mult)]
    if not frames:
        return dict(real=False, dyadic=False)
    t = min(frames)
    rows = frames[t]
    for a, u, b, w in MIX:
        if a in frames and b in frames and not power2(t):
            rows = [(i, label, c*k) for r, k in ((a, u), (b, w)) for i, label, c in frames[r]]
            t = a*u + b*w
    if power2(t):
        rows = [(i, label, c*(256//t)) for i, label, c in rows]
        t = 256
    weights = [sum(c*V[i][j]**2 for i, _, c in rows) for j in N]
    assert sum(weights) == t and all(sum(c*V[i][j]*V[i][k] for i, _, c in rows) == 0
                                     for j, k in PAIRS)
    if t == 256:
        assert all(w % 2 == 0 for w in weights)
    for x, z in chars.items():
        assert sum(c*dot(V[i], z)**2 for i, a, c in rows if a in table[x]) == t
    return dict(real=True, dyadic=(t == 256), queries=1, trace=t,
                weights=weights, rows=rows)


def test_classifier():
    def model(ids):
        return {format(k, '03b'): [i for i in ids if dot(V[i], (*s, 1))]
                for k, s in enumerate(product((1, -1), repeat=3))}
    for t, ids, _, _ in FRAMES:
        result = classify(model(ids))
        assert result['real'] and result['dyadic'] == power2(t)
    for ids, _, eq in FORBID:
        result = classify(model(ids))
        assert result['real'] == (eq is not None) and not result['dyadic']
    for n in (1, 2, 3):
        assert classify({'0'*n: [1]})['constant'] == 1
        assert classify({'0'*n: [1], '1'*n: [2]})['dyadic']
    for s in ('0', '00', '000'):
        assert not classify({s: []})['real']
    for ids in ((6, 8, 11, 14, 15, 16, 17), (4, 6, 8, 11, 13, 15, 16, 19),
                (4, 8, 10, 13, 15, 17, 18, 19)):
        result = classify(model(ids))
        assert result['dyadic']


def check_prescribed():
    rows = ((1, -1, 0), (1, 2, 1), (1, 2, -1), (1, 2, 3), (1, 2, -3))
    mult = (16, 1, 1, 3, 3)
    X = tuple((*s, 1) for s in product((1, -1), repeat=2))
    D = [[sum(w*v[i]*v[j] for w, v in zip(mult, rows)) for j in range(3)] for i in range(3)]
    assert D == [[24, 0, 0], [0, 48, 0], [0, 0, 56]]
    assert all(v[0] == 1 and (v[0]+v[1]) % 3 == 0 and any(dot(z, v) == 0 for z in X)
               for v in rows)
    assert Fraction(D[0][0], 128).numerator % 9
    probs = [[w*dot(v, z)**2 for v, w in zip(rows, mult)] for z in X]
    assert probs == [[0, 16, 4, 108, 0], [64, 0, 4, 12, 48],
                     [64, 4, 0, 48, 12], [0, 4, 16, 0, 108]]
    allowed = {format(i, '02b'): [j for j, p in enumerate(ps, 1) if p] for i, ps in enumerate(probs)}
    assert all((2 if x[0] == '0' else 3) in a for x, a in allowed.items()) is False
    assert all((3 if x[0] == '0' else 2) in a for x, a in allowed.items())
    assert classify(allowed)['dyadic']


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions are required')
    check_frames()
    test_classifier()
    check_prescribed()
    check_forms()
    cover()
