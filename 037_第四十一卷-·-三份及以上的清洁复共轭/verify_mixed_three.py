"""Exact local checks for capacity-mixed-three.md. No input files required."""

from functools import lru_cache
from itertools import combinations, product
from math import comb, factorial


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def sign(items):
    return (-1)**sum(a > b for i, a in enumerate(items) for b in items[i+1:])


def remove(items, i):
    return items[:i] + items[i+1:]


def accumulate(dst, src, c=1):
    for k, x in src.items():
        y = dst.get(k, 0) + c*x
        if y:
            dst[k] = y
        else:
            dst.pop(k, None)


def F(group, A, labels):
    """Integer exterior coordinates of a single group's F, with three data inputs."""
    z = {}
    for i, x in enumerate(A):
        left = remove(A, i)
        if len(set(left)) != len(left):
            continue
        row = list(labels)
        row[group] = x
        k = (tuple(sorted(left)), tuple(row))
        accumulate(z, {k: (-1)**i * sign(left)})
    return z


def change(labels, a, b):
    row = list(labels)
    row[a], row[b] = row[b], row[a]
    return tuple(row)


def exchange(z, a, b):
    return {(A, change(row, a, b)): x for (A, row), x in z.items()}


def append(dst, v, b, weight):
    for (A, row), x in v.items():
        if b not in A:
            B = A+(b,)
            accumulate(dst, {(tuple(sorted(B)), row): sign(B)*x*weight})


def crossed(h, t, L, p, k, labels):
    """Sum of the two actual order-one cross generators from the query rows."""
    z = {}
    for i, j in ((h, t), (t, h)):
        row = list(labels)
        row[j] = k
        append(z, F(i, L, row), p, 1)
        row[j] = p
        append(z, F(i, L, row), k, -1)
    return z


def twice_sum(h, t, A, labels):
    # R(x,p;k) - R(k,x;p) + R(p,k;x) = 2(F + F Swap_ht).
    B, x, p, k = A[:-2], A[-2], A[-1], labels[t]
    z = crossed(h, t, B+(x,), p, k, labels)
    accumulate(z, crossed(h, t, B+(k,), x, p, labels), -1)
    accumulate(z, crossed(h, t, B+(p,), k, x, labels))
    f = F(h, A, labels)
    rhs = {}
    accumulate(rhs, f, 2)
    accumulate(rhs, exchange(f, h, t), 2)
    require(z == rhs, "two-group signed relation")
    return z


def symmetric_checks(d):
    D = tuple(range(d))
    n = 0
    for s in range(1, d):
        # Exhaust all sets and labels through five dimensions.
        sets = combinations(D, s+1) if d <= 5 else [D[:s+1], D[-s-1:][::-1]]
        for A in sets:
            for j, k in product(D, repeat=2):
                labels = (j, k, 0)
                twice_sum(0, 1, A, labels)
                twice_sum(1, 0, A, labels)
                z = {}
                move = labels
                for h, t, coeff in ((2, 0, 1), (0, 1, -1), (1, 2, 1)):
                    accumulate(z, twice_sum(h, t, A, move), coeff)
                    move = change(move, h, t)
                f = F(2, A, labels)
                rhs = {}
                accumulate(rhs, f, 2)
                accumulate(rhs, exchange(f, 0, 1), 2)
                require(z == rhs, "three-group symmetry")
                n += 1
    return n


def move_sign(L, b):
    return (-1)**sum(x > b for x in L)


def wedge_pair(A, j):
    """Return twice the requested left column selector, before the query."""
    if len(A) == 1:
        return [(2, (), A[0], j)]
    if j in A:
        b = next(x for x in A if x != j)
        L = tuple(i for i in A if i != b)
        return [(2*move_sign(L, b), L, b, j)]
    S = tuple(sorted(A+(j,)))
    p, q = A[:2]
    terms = []
    for c, i, b in ((1, j, p), (1, j, q), (-1, p, q)):
        L = tuple(x for x in S if x not in (i, b))
        weight = c*(-1)**abs(S.index(j)-S.index(i))*move_sign(L, b)
        terms.append((weight, L, b, i))
    return terms


def selector_checks(d):
    D = tuple(range(d))
    n = 0
    for s in range(1, d+1):
        for A in combinations(D, s):
            for j in D:
                result = {}
                for w, L, b, i in wedge_pair(A, j):
                    require(len(L) == s-1 and b not in L, "bad minor size")
                    accumulate(result, {(tuple(sorted(L+(b,))), i): w*move_sign(L, b)})
                    if s > 1:
                        require(i != b, "collision in a data-group query")
                        rest = tuple(x for x in D if x not in (i, b))
                        require((-1)**i * sign((b,)+rest) == -(-1)**b * sign((i,)+rest),
                                "wrong sign for the missing external index")
                        if i not in L:
                            key = tuple(sorted(L+(i,))), b
                            accumulate(result, {key: -w*move_sign(L, i)})
                require(result == {(A, j): 2}, "failed to isolate a single coordinate")
                n += 1
    return n


def transpose(M):
    return tuple(zip(*M))


def mm(A, B):
    cols = transpose(B)
    return tuple(tuple(sum(x*y for x, y in zip(row, col)) for col in cols) for row in A)


def eye(n):
    return tuple(tuple(int(a == b) for a in range(n)) for b in range(n))


def scale(x, M):
    return tuple(tuple(x*y for y in row) for row in M)


def mat_sum(A, B, s=1):
    return tuple(tuple(x+s*y for x, y in zip(r, v)) for r, v in zip(A, B))


@lru_cache(maxsize=None)
def minor(M, I, A):
    if not I:
        return 1
    return sum((-1)**k*M[I[-1]][b]*minor(M, I[:-1], remove(A, len(A)-1-k))
               for k, b in enumerate(reversed(A)))


def hodge(M, holes):
    D = tuple(range(len(M)))
    sets = list(combinations(D, holes))
    other = {A: tuple(x for x in D if x not in A) for A in sets}
    return tuple(tuple((-1)**(sum(A)+sum(B))*minor(M, other[A], other[B])
                       for B in sets) for A in sets)


def exterior_square(M):
    pairs = list(combinations(range(len(M)), 2))
    return tuple(tuple(minor(M, A, B) for B in pairs) for A in pairs)


def tensor2(M, T):
    return tuple(tuple(x*y for x in row for y in col) for row in M for col in T)


def matrices(d):
    # The first is strictly row diagonally dominant, the second is its row
    # reversal with different off-diagonal entries. Both have integer entries.
    D = tuple(range(d))
    for t in (0, 1):
        M = tuple(tuple(5*d if a == b else ((a+3*b+2*t*a*b+t) % 7)-3
                        for b in D) for a in D)
        yield M if not t else M[::-1]


def minor_pairings(X, Y):
    d = len(X)
    D = tuple(range(d))
    n = 0
    for s in range(1, d+1):
        lists = list(combinations(D, s))
        rows = list(combinations(D, s-1))
        for A, B in product(lists, repeat=2):
            target = sum(minor(X, J, A)*minor(Y, J, B) for J in lists)
            for b in A:
                L = tuple(v for v in A if v != b)
                got = sum(X[a][b]*minor(X, I, L)*minor(Y, I+(a,), B)
                          for I in rows for a in D)
                require(got == target*move_sign(L, b), "last-column expansion")
                n += 1
    return n


def endpoint_checks(d, X, Y):
    D = tuple(range(d))
    pairs = list(combinations(D, 2))
    labels = list(product(D, repeat=2))
    L = tuple(tuple(int(u == (i, j))-int(u == (j, i)) for u in labels)
              for i, j in pairs)
    S = tuple(tuple(int((i, j) == (b, a)) for i, j in labels) for a, b in labels)
    # Twice each projector, keeping all computations integral.
    Id = eye(d*d)
    plus = mat_sum(Id, S)
    minus = mat_sum(Id, S, -1)
    LT = transpose(L)
    require(mm(L, LT) == scale(2, eye(len(pairs))), "normalization LL^T")
    require(mm(LT, L) == minus and mm(L, minus) == scale(2, L), "antisymmetric rows")
    require(mat_sum(plus, minus) == scale(2, Id), "endpoint row generation")
    require(mm(plus, plus) == scale(2, plus) and mm(plus, minus) == scale(0, Id),
            "exchange projections")
    tests = []
    for M in (X, Y):
        delta = minor(M, D, D)
        require(delta != 0, "singular test matrix")
        C, B = hodge(M, 1), hodge(M, 2)
        require(exterior_square(C) == scale(delta, B), "complementary minor formula")
        CC = tensor2(C, C)
        require(mm(L, CC) == scale(delta, mm(B, L)), "exterior intertwining")
        require(mm(plus, CC) == mm(CC, plus), "symmetric intertwining")
        require(mm(LT, mm(L, CC)) == mm(minus, CC), "restoration by L^T/2")
        # C(M^{-1}) = M^T/delta. Its action on the second copy of the
        # complete target removes that copy, with no commutation at the cut.
        require(mm(transpose(M), C) == scale(delta, eye(d)), "reverse of one factor")
        cut = tensor2(C, eye(d))
        require(mm(tensor2(eye(d), transpose(M)), CC) == scale(delta, cut),
                "symmetric middle cut")
        require(mm(tensor2(eye(d), transpose(M)), mm(plus, CC)) ==
                scale(delta, mm(cut, plus)), "projected reversed cut")
        tests.append((C, B, CC, delta))
    # The projected output kernels add to the full one. Cancel the common
    # unprojected third-group Gram factor on both sides symbolically.
    (_, Bx, Cx, dx), (_, By, Cy, dy) = tests
    raw = mm(transpose(Cx), Cy)
    positive = mm(transpose(Cx), mm(plus, Cy))
    negative = scale(dx*dy, mm(LT, mm(mm(transpose(Bx), By), L)))
    require(mat_sum(positive, negative) == scale(2, raw), "sum of endpoint kernels")
    # Use adj(M) as delta*M^{-1}. This checks both the reversed
    # determinant segment and the full antipodal identity without division.
    for C, B, _, delta in tests:
        undo = transpose(C)
        backward_scalar = minor(undo, D, D)
        cut = tensor2(B, C)
        require(backward_scalar == delta**(d-1), "inverse determinant")
        require(mm(hodge(undo, 2), B) == scale(delta**(d-2), eye(len(pairs))),
                "complementary inverse")
        require(mm(hodge(undo, 1), C) == scale(delta**(d-1), eye(d)),
                "cofactor inverse")
        require(tensor2(scale(backward_scalar*delta, B), C) == scale(delta**d, cut),
                "alternating middle cut")
    n = 3*(d-1)
    for lengths in ((d-1,)*3, (d, d-2, d-1)):
        require(sum(lengths) == n, "layer count")
        for q in range(1, n+1):
            require(comb(n, q-1)*(n-q+1) == q*comb(n, q), "interleaving count")
    # A column of E2 has one entry per permutation of the complement.
    if d <= 5:
        from itertools import permutations
        coords = {}
        for A in pairs:
            others = tuple(x for x in D if x not in A)
            for p in permutations(others):
                require(p not in coords, "overlapping support")
                coords[p] = (A, sign(p)*(-1)**sum(A))
        require(len(coords) == len(pairs)*factorial(d-2), "E2 column count")
        for A, B in product(pairs, repeat=2):
            I = tuple(x for x in D if x not in A)
            v = 0
            for p, (label, coeff) in coords.items():
                if label == B:
                    x = coeff
                    for i, j in zip(I, p):
                        x *= X[i][j]
                    v += x
            require(v == (-1)**sum(A)*hodge(X, 2)[pairs.index(A)][pairs.index(B)],
                    "raw E2 action")


def verify():
    results = []
    for d in (2, 3, 4, 5, 8):
        X, Y = matrices(d)
        sym = symmetric_checks(d)
        selector = selector_checks(d)
        pairings = minor_pairings(X, Y) if d <= 5 else None
        endpoint_checks(d, X, Y)
        results.append((d, sym, selector, pairings))
        minor.cache_clear()
    return results


if __name__ == "__main__":
    print("d  exchange-cases  selectors  minor-pairings  endpoints")
    for d, sym, selectors, count in verify():
        print(d, sym, selectors, count if count is not None else "skipped", "OK")
