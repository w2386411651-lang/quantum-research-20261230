"""Integer and rational checks for capacity-batch-parallel.md.

Run with Python 3.9+ and assertions enabled. No files are read or written.
All indices in this verifier start at 0. In the two-group checks an exterior
term has key (sorted column set, input of group 0, input of group 1).
Untouched spectator groups never enter a two-group identity.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, permutations, product
from math import prod


def sign(xs):
    return (-1)**sum(x > y for i, x in enumerate(xs) for y in xs[i+1:])


def delete(xs, i):
    return xs[:i] + xs[i+1:]


def clean(d):
    return {k: v for k, v in d.items() if v}


def linear(*terms):
    result = defaultdict(int)
    for scale, vec in terms:
        for k, v in vec.items():
            result[k] += scale*v
    return clean(result)


def key(A, h, j, k):
    return (A, j, k) if h == 0 else (A, k, j)


@lru_cache(None)
def form(h, A, k):
    """Equation (5), with k the fixed index of the other group."""
    if len(set(A)) != len(A):
        return {}
    result = {}
    for i, j in enumerate(A):
        B = delete(A, i)
        result[key(tuple(sorted(B)), h, j, k)] = (-1)**i*sign(B)
    return result


def same(h, A, k):
    """Pre-query row b -> (coefficient, generator in degree s-1)."""
    return {b: ((-1)**(len(A)-1-i), (h, delete(A, i), k))
            for i, b in enumerate(A)}


def cross(h, L, p, k):
    if p == k:
        return {}
    return {p: (1, (h, L, k)), k: (-1, (h, L, p))}


def wedge(rows):
    """Append the free query index to the exterior factor, then sort."""
    out = defaultdict(int)
    for b, (u, g) in rows.items():
        for (A, i, j), v in form(*g).items():
            if b not in A:
                B = A + (b,)
                out[tuple(sorted(B)), i, j] += u*v*sign(B)
    return clean(out)


def check_exchange(s):
    """Test identities before passing to the quotient, including collisions."""
    A = tuple(range(s+1))
    for h in (0, 1):
        for k in range(s+2):
            F = form(h, A, k)
            G = form(1-h, A, k)
            assert wedge(same(h, A, k)) == linear((s, F))
            terms, switched = [], []
            for i, p in enumerate(A):
                L = delete(A, i)
                eps = (-1)**(s-i)
                z = wedge(cross(h, L, p, k))
                zt = wedge(cross(1-h, L, p, k))
                # Both input orders, including the sign on the final term of (8).
                alt = linear((1, {key(L, h, p, k): 1}),
                             (-1, {key(L, h, k, p): 1}))
                R = form(h, L+(k,), p)
                Rt = form(1-h, L+(k,), p)
                assert z == linear((eps, F), (-1, R), ((-1)**(s+1), alt))
                assert linear((1, z), (1, zt)) == linear(
                    (eps, F), (eps, G), (-1, R), (-1, Rt))
                terms.append((eps, z))
                switched.append((eps, R))
            assert linear(*terms, *switched) == linear((s, F), (1, G))
            if k in A:
                assert linear(*switched) == F
            else:
                # Test the signed relabeling leading to 2 v_i - sum_j v_j.
                D = A+(k,)
                v = [linear(((-1)**(s+1-i), form(h, delete(D, i), x)))
                     for i, x in enumerate(D)]
                for j, x in enumerate(D):
                    C = delete(D, j)
                    expr = [(1, form(h, C, x))]
                    for i, p in enumerate(C):
                        expr.append(((-1)**(s-i), form(h, delete(C, i)+(x,), p)))
                    assert linear(((-1)**(s+1-j), linear(*expr))) == linear(
                        (2, v[j]), *((-1, w) for w in v))


@lru_cache(None)
def minor(I, A):
    """Leibniz expansion on independent variables, even with repeated rows."""
    assert len(I) == len(A)
    out = defaultdict(int)
    for perm in permutations(range(len(A))):
        m = tuple(sorted((row, A[b]) for row, b in zip(I, perm)))
        out[m] += sign(perm)
    return clean(out)


@lru_cache(None)
def encoding(D):
    # E e_j = (-1)^(j+1) w_[d]\{j} under zero-based indexing.
    return tuple((word, j, (-1)**(j+1)*sign(word))
                 for j in D for word in permutations(delete(D, j)))


def raw(D, I, suffix):
    """Expand the unnormalized physical row directly from all terms of E."""
    out = defaultdict(int)
    for word, j, u in encoding(D):
        if word[len(I):] == suffix:
            out[tuple(sorted(zip(I, word))), j] += u
    return clean(out)


def row_form(I, A):
    out = defaultdict(int)
    for i, j in enumerate(A):
        for m, u in minor(I, delete(A, i)).items():
            out[m, j] += (-1)**i*u
    return clean(out)


def check_rows(D):
    """Check the post-query forms and the same signs for every free input b."""
    checks = 0
    for s in range(len(D)):
        for C in combinations(D, s+1):
            for A in (C, C[::-1]):
                tail = tuple(i for i in D if i not in A)
                correction = -sign(A+tail)
                if s == 0:
                    assert raw(D, (), tail) == linear((correction, row_form((), A)))
                    continue
                for I in combinations(D, s-1):
                    for b in D:
                        expected = {}
                        if b in A:
                            i = A.index(b)
                            expected = linear((correction*(-1)**(s-i),
                                               row_form(I, delete(A, i))))
                        assert raw(D, I, (b,)+tail) == expected
                        assert raw(D, I+(b,), tail) == linear(
                            (correction, row_form(I+(b,), A)))
                        checks += 1
    return checks


def check_pairings(D):
    """Equation (6) on all exterior basis terms. Monomial keys separate X,Y."""
    count = 0
    for s in range(1, len(D)):
        for L in combinations(D, s-1):
            for b in D:
                for B in combinations(D, s):
                    lhs = defaultdict(int)
                    rhs = defaultdict(int)
                    for I in combinations(D, s-1):
                        for u in D:
                            for x, v in minor(I, L).items():
                                for y, w in minor(I+(u,), B).items():
                                    lhs[tuple(sorted(x+((u, b),))), y] += v*w
                    for J in combinations(D, s):
                        for x, v in minor(J, L+(b,)).items():
                            for y, w in minor(J, B).items():
                                rhs[x, y] += v*w
                    assert clean(lhs) == clean(rhs)
                    count += 1
    return count


def choices(g):
    """A concrete dyadic expansion of F_h, equation (11) at s=3."""
    h, A, k = g
    s = len(A)-1
    if s < 3:
        return [(Q(1, s), same(*g))]
    assert s == 3 and k in A
    j = next(i for i, b in enumerate(A) if b != k)
    terms = [(Q(1, 2), same(*g))]
    for i, b in enumerate(A):
        if b == k:
            continue
        eps = (-1)**(s-i)
        # For i=j the -Z_j and +Z_j terms cancel. Only Z'_j remains.
        if i == j:
            terms.append((Q(eps, 2), cross(1-h, delete(A, i), b, k)))
        else:
            terms.append((Q(-eps, 2), cross(h, delete(A, i), b, k)))
    return terms


def check_descent(D, h):
    """Generate all signed kernel weights back to K_0 for one half."""
    kernel = {((h, D, k), (h, D, k)): Q(1) for k in D}
    lengths = []
    for s in (3, 2, 1):
        new = defaultdict(Q)
        for (g, t), scale in kernel.items():
            left = choices(g)
            right = same(*t)
            assert linear(*((a, wedge(p)) for a, p in left)) == form(*g)
            assert wedge(right) == linear((s, form(*t)))
            for a, rows in left:
                w = a*scale
                assert w.denominator & (w.denominator-1) == 0
                for b in rows.keys() & right.keys():
                    x, u = rows[b]
                    y, v = right[b]
                    new[u, v] += x*y*w
        kernel = clean(new)
        lengths.append(len(kernel))
    result = defaultdict(Q)
    for (g, t), w in kernel.items():
        for (A, i, j), x in form(*g).items():
            for (B, k, l), y in form(*t).items():
                assert not A and not B
                result[(i, j), (k, l)] += w*x*y
    assert clean(result) == {(ij, ij): Q(1) for ij in product(D, repeat=2)}
    return lengths


def value(X, A, B):
    return sum(v*prod(X[i][j] for i, j in m) for m, v in minor(A, B).items())


def check_reverse(D, X):
    """Test the complement map for every local position set and output row.

    Checking the identity for each E implies it on both tensor factors.
    Use a nonunitary matrix and its exact rational inverse.
    """
    det = value(X, D, D)
    assert det
    C = [[(-1)**(i+j)*value(X, delete(D, i), delete(D, j)) for j in D] for i in D]
    inv = [[Q(C[j][i], det) for j in D] for i in D]
    for i, j in product(D, repeat=2):
        assert sum(inv[i][k]*X[k][j] for k in D) == int(i == j)
        assert sum((-1)**(i+k)*value(inv, delete(D, i), delete(D, k))*C[k][j]
                   for k in D) == int(i == j)

    def acted(Y, mask, eta):
        result = [0]*len(D)
        for word, j, u in encoding(D):
            result[j] += u*prod(Y[b][a] if mask[i] else int(a == b)
                                for i, (b, a) in enumerate(zip(eta, word)))
        return result

    m = len(D)-1
    for mask in product((False, True), repeat=m):
        for eta in product(D, repeat=m):
            u = acted(inv, mask, eta)
            v = acted(X, tuple(not b for b in mask), eta)
            assert all(sum(u[i]*C[i][j] for i in D) == v[j] for j in D)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are enabled.")
    for s in range(1, 11):
        check_exchange(s)
    print("PASS exterior signs, repeated indices and relabeling, s=1,...,10")
    D = tuple(range(4))
    rows = check_rows(D)
    pairs = check_pairings(D)
    print(f"PASS d=4: {rows} pre/post row tests, {pairs} symbolic minor pairings")
    for h in (0, 1):
        lengths = check_descent(D, h)
        print(f"PASS group {h}: nonzero generator pairs at degrees 2,1,0 = {lengths}")
    check_reverse(D, ((2, 1, 1, -1), (3, -2, 0, 2), (0, 2, 1, 1), (1, 0, -1, 2)))
    check_reverse(D, ((1, 0, -1, 1), (2, 1, 1, 3), (0, 3, 2, 1), (1, 2, 0, 4)))
    print("PASS complementary position sets and cofactor inverse at two rational tests")
    print("PASS d=4, r=2: both three-step signed descents end at the 16x16 identity")


if __name__ == '__main__':
    main()
