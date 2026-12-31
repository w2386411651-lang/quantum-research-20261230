"""Exact row modules of real dyadic factorizations G = A.T A.

Python 3.10+ standard library and verify_dyadic_contraction.py.
candidates(G) returns a tuple of canonical bases, zero rank -> ((),).
basis(A) accepts redundant dyadic rows; equal(A,B) also accepts rational
rows. realize(G,P) constructs a factor with the specified row module.
Matrices are row-major with int or Fraction entries. No floating point.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import isqrt, lcm, prod

from verify_dyadic_contraction import (
    exact, exponent, gram, identity, inverse, merge_gcd, multiply,
    pivots, positive_factor, scale, sub, transpose, triangular,
)


def _rows(A):
    a = tuple(tuple(map(exact, row)) for row in A)
    if a and any(len(row) != len(a[0]) for row in a):
        raise ValueError("Inconsistent row lengths")
    return a


def _odd(z):
    return z // (z & -z)  # positive z


def _mod(x, m):
    return x.numerator * pow(x.denominator, -1, m) % m


def basis(A):
    """Dyadic row echelon basis with odd pivots and canonical upper residues."""
    a = [list(row) for row in _rows(A)]
    exponent(a)
    if not a:
        return ()
    i = 0
    for j in range(len(a[0])):
        if i == len(a):
            break
        den = max(row[j].denominator for row in a[i:])
        v = [int(den * row[j]) if k >= i else 0 for k, row in enumerate(a)]
        if not any(v):
            continue
        for k in range(i+1, len(a)):
            merge_gcd(a, v, i, k)
        d = _odd(abs(v[i]))
        unit = Q(den*d, v[i])
        a[i] = [unit*x for x in a[i]]
        for k in range(i):
            x = a[k][j]
            q = (x - _mod(x, d)) / d
            if q:
                a[k] = [z - q*y for z, y in zip(a[k], a[i])]
        i += 1
    return _rows(a[:i])


def equal(A, B):
    """Compare D = Z[1/2] row spans. Any empty or all-zero group means zero."""
    a, b = _rows(A), _rows(B)
    if not any(map(any, a)) or not any(map(any, b)):
        return not any(map(any, a+b))
    if len(a[0]) != len(b[0]):
        return False
    den = lcm(*(x.denominator for row in a+b for x in row))
    return basis(scale(a, den)) == basis(scale(b, den))


def _check(G):
    n = len(G)
    if n and (len(G[0]) != n or tuple(transpose(G)) != G):
        raise ValueError("Expected a symmetric square matrix")
    exponent(G)
    return tuple(i for i, _, _ in pivots(G))


def _saturated(G, idx):
    """Intersect the rational row space with Z^n, then localize at 2."""
    Z = [[G[i][j] for j in idx] for i in idx]
    R = multiply(inverse(Z), [G[i] for i in idx])
    # B generates all integral coefficient rows passing the columns so far.
    B = identity(len(idx))
    for col in transpose(R):
        v = [sum(x*y for x, y in zip(row, col)) for row in B]
        den = lcm(*(x.denominator for x in v))
        if den > 1:
            w = [int(x*den) for x in v]
            for i in range(1, len(B)):
                merge_gcd(B, w, 0, i)
            B[0] = [x*den for x in B[0]]
            triangular(B)
    return basis(multiply(B, R))


def _form(G, P, idx):
    # The canonical row basis has the same pivot columns as the PSD matrix.
    if len(P) != len(idx) or not P or len(P[0]) != len(G):
        raise ValueError("Wrong basis dimensions")
    if tuple(next(i for i, x in enumerate(row) if x) for row in P) != idx:
        raise ValueError("Wrong pivot columns")
    H = inverse([[row[i] for i in idx] for row in P])
    Z = [[G[i][j] for j in idx] for i in idx]
    C = multiply(transpose(H), multiply(Z, H))
    exponent(C)
    if _rows(multiply(transpose(P), multiply(C, P))) != G:
        raise ValueError("Wrong rational row space")
    return C


def saturated(G):
    """Largest candidate for a dyadic symmetric PSD matrix, no prime factoring."""
    G = _rows(G)
    idx = _check(G)
    return _saturated(G, idx) if idx else ()


def admissible(G, P):
    """Is the span of the dyadic rows P a candidate for G? No enumeration."""
    G, P = _rows(G), basis(P)
    idx = _check(G)
    if not idx:
        return not P
    try:
        _form(G, P, idx)
    except ValueError:
        return False
    return True


def _square_primes(z):
    """Odd primes appearing at least twice. Finite trial division."""
    p = 3
    while p*p <= z:
        if z % p == 0:
            z //= p
            if z % p == 0:
                yield p
                while z % p == 0:
                    z //= p
        p += 2


def _null_lines(C, p):
    """All lines in ker(C mod p), normalized at the first nonzero entry."""
    r = len(C)
    a = [[_mod(x, p) for x in row] for row in C]
    leading, free = [], []
    for j in range(r):
        k = len(leading)
        i = next((i for i in range(k, r) if a[i][j]), None)
        if i is None:
            free.append(j)
            continue
        leading.append(j)
        a[k], a[i] = a[i], a[k]
        t = pow(a[k][j], -1, p)
        a[k] = [x*t % p for x in a[k]]
        for i in range(r):
            if i != k:
                t = a[i][j]
                a[i] = [(x-t*y) % p for x, y in zip(a[i], a[k])]
    for s in range(len(free)):
        for tail in product(range(p), repeat=len(free)-s-1):
            w = [0]*r
            for j, x in zip(free[s:], (1, *tail)):
                w[j] = x
            for j, row in zip(leading, a):
                w[j] = -sum(row[l]*w[l] for l in free) % p
            t = next(i for i, x in enumerate(w) if x)
            a0 = pow(w[t], -1, p)
            yield t, tuple(x*a0 % p for x in w)


def _children(P, C, p):
    for t, w in _null_lines(C, p):
        norm = sum(w[i]*w[j]*x for i, row in enumerate(C)
                   for j, x in enumerate(row))
        if _mod(norm, p*p):
            continue
        # H has rows p e_t and e_i - w_i e_t for i != t.
        L = identity(len(P))
        for i, row in enumerate(L):
            row[t] = p if i == t else -w[i]
        yield basis(multiply(L, P))


@lru_cache(maxsize=64)
def _enumerate(G):
    idx = _check(G)
    if not idx:
        return ((),)
    S = _saturated(G, idx)
    C0 = _form(G, S, idx)
    det = prod(w for _, w, _ in pivots(C0))
    disc = _odd(det.numerator)
    primes = tuple(_square_primes(disc))
    found = {S: disc}
    queue = [S]
    for P in queue:  # append-only breadth-first traversal
        z = found[P]
        C = C0 if P == S else _form(G, P, idx)
        for p in primes:
            if z % (p*p):
                continue
            for B in _children(P, C, p):
                if B not in found:
                    found[B] = z // (p*p)
                    queue.append(B)
    return tuple(queue)


def candidates(G):
    """Return all realizable row-module bases, with saturation first."""
    return _enumerate(_rows(G))


def realize(G, P):
    """Dyadic factor with Gram G and rows generating D-span(P), or ValueError."""
    G, P = _rows(G), basis(P)
    idx = _check(G)
    if not idx and not P:
        return ((Q(0),)*len(G),) if G else ()
    C = _form(G, P, idx)
    r = len(P)
    ell = 0
    trace = sum(row[i] for i, row in enumerate(C))
    while 4**ell < trace:
        ell += 1
    U = scale(C, Q(1, 4**ell))
    I = identity(r)
    h = 1
    while True:
        eps = Q(1, 4**h)
        try:
            pivots(sub(U, scale(I, 2*eps)))
            break
        except ValueError:
            h += 1
    W = sub(U, scale(I, eps))
    d = (exponent(W)+1)//2
    R = positive_factor(W, eps, d)
    R.extend(scale(I, Q(1, 1 << h)))
    return _rows(scale(multiply(R, P), 1 << ell))


def _binary_direct(a, u, b):
    """Exhaust odd triangular bases for [[a,u],[u,b]] by explicit division."""
    out = set()
    for s in range(1, isqrt(a)+1, 2):
        if a % (s*s):
            continue
        for v in range(1, isqrt(a*b-u*u)//s+1, 2):
            for t in range(v):
                if (s*u-a*t) % (s*s*v) == 0 and (a*t*t-2*s*u*t+b*s*s) % (s*s*v*v) == 0:
                    out.add(((s, t), (0, v)))
    return out


def _grid():
    tested = 0
    for a, u, b in product(range(1, 11), range(-3, 4), range(1, 11)):
        if a*b <= u*u:
            continue
        G = scale([[a, u], [u, b]], Q(1, 1 << ((a+b) % 4)))
        direct = _binary_direct(a, u, b)
        found = candidates(G)
        assert len(found) == len(direct) and set(found) == direct
        assert all(isinstance(x, Q) for P in found for row in P for x in row)
        tested += 1
    print("Independent binary comparisons:", tested)


def _examples():
    assert equal((), [[0, 0]]) and not equal([], [[0, 1]])
    assert equal([[Q(1, 3)]], [[Q(2, 3)], [Q(-1, 6)]])
    assert not equal([[Q(1, 3)]], [[1]])
    assert equal([[3, 2], [0, 5]], [[0, 10], [-6, -9], [Q(3, 2), 1]])
    assert not equal([[3, 2], [0, 5]], [[3, 3], [0, 5]])
    assert candidates([]) == candidates([[0, 0], [0, 0]]) == ((),)
    assert not admissible([[0]], [[1]])
    # Concrete factors with the same Gram matrix of two unit columns.
    examples = [[[int(i == 0), Q(t, 8)] for i, t in enumerate(v)]
                for v in ((1, 6, 3, 3, 3), (1, 7, 3, 2, 1))]
    G = gram(examples[0])
    assert G == gram(examples[1])
    assert set(candidates(G)) == set(map(basis, examples)) == {
        ((1, 0), (0, 1)), ((1, 2), (0, 3))}
    # Primitive embedding with nonunit pivots and an extra zero column.
    L = [[0, 3, 0, 1, 0], [0, 0, 5, 0, 1]]
    singular = multiply(transpose(L), multiply(G, L))
    assert set(candidates(singular)) == {basis(multiply(P, L)) for P in candidates(G)}
    assert not admissible(singular, [[0, 3, 0, 2, 0], L[1]])
    count = 0
    tests = [(G, 2), (singular, 2), ([[0, 0], [0, 0]], 1),
             (scale(gram([[3, 5, 0]]), Q(9, 4)), 2),
             ([[Q(3**2 * 5**4, 16)]], 6)]
    tests.extend((scale(identity(n), a), length) for n, a, length in
                 ((2, 3, 1), (2, 5, 3), (2, 9, 6), (3, 3, 5), (4, 3, 25)))
    for matrix, size in tests:
        found = candidates(matrix)
        assert len(set(found)) == len(found) == size
        assert found[0] == saturated(matrix)
        for P in found:
            assert P == basis(P)
            assert admissible(matrix, P+P)
            assert equal(P, P+_rows(matrix))
            R = realize(matrix, P)
            assert gram(R) == matrix and equal(R, P)
            exponent(R)
            assert len(R) <= max(1, 2*len(P)*(len(P)+2))
            count += 1
    print("Explicit factors replayed:", count)
    for bad in ([[1, 0]], [[1, 0], [2, 1]], [[0, 1], [1, 0]],
                [[1, 2], [2, 1]], [[Q(1, 3)]], [[1.0]]):
        try:
            candidates(bad)
        except (ValueError, TypeError):
            continue
        raise AssertionError("Invalid matrix accepted")
    assert not admissible([[3]], [[3]])
    try:
        realize([[3]], [[3]])
    except ValueError:
        pass
    else:
        raise AssertionError("Nondyadic coordinate form accepted")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O for verification.")
    _grid()
    _examples()
    print("PASS: dyadic Gram factors and candidate row modules.")
