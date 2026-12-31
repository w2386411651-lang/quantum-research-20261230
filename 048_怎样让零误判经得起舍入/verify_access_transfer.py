"""Exact checks for capacity-access-transfer.md. Python 3.10+ standard library.

Run python -B verify_access_transfer.py from any working directory. No files
or external packages are needed. These are finite tests of the algebra, not
a substitute for the general proof. No trigonometry or floating point.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import isqrt


def matrix(rows, cols, entry):
    return [[entry(i, j) for j in range(cols)] for i in range(rows)]


def transpose(A):
    return [list(row) for row in zip(*A)]


def mul(A, B):
    columns = transpose(B)
    return [[sum(a*b for a, b in zip(row, col)) for col in columns] for row in A]


def form(A, L):
    """Return L^T A L, so the check applies also to complex coefficient columns."""
    return mul(transpose(L), mul(A, L))


def identity(n):
    return matrix(n, n, lambda i, j: int(i == j))


def psd(A):
    """Exact Schur complements, including all zero-pivot cases."""
    assert A == transpose(A)
    while A:
        p = A[0][0]
        assert p >= 0
        if p == 0:
            assert not any(A[0])
            A = [r[1:] for r in A[1:]]
        else:
            A = [[a-Q(r[0]*b, p) for a, b in zip(r[1:], A[0][1:])] for r in A[1:]]


def sign(q):
    return int(q > 0)-int(q < 0)


def signed_radicals_cancel(terms):
    """Test a sum of sign(t)*sqrt(abs(t)); group by rational-square ratios.

    Exact cancellation inside each group suffices. No approximation or
    assumption about the separation between distinct radicals is used.
    """
    groups = {}
    for t in terms:
        if not t:
            continue
        for base in groups:
            q = abs(t)/base
            a, b = isqrt(q.numerator), isqrt(q.denominator)
            if a*a == q.numerator and b*b == q.denominator:
                groups[base] += sign(t)*Q(a, b)
                break
        else:
            groups[abs(t)] = Q(sign(t))
    assert not any(groups.values()), groups


def signed_projection(w):
    """Return Z_ij = sign(P_ij)*P_ij^2 as rationals, with P a real projection.

    A rotation uses a pair with old diagonal (A,B) where A=1 or B=0.
    One of its old rows is decoupled, so squaring needs no mixed radicals.
    """
    n = len(w)
    frac = [i for i, t in enumerate(w) if 0 < t < 1]
    if not frac:
        assert all(t in (0, 1) for t in w)
        return matrix(n, n, lambda i, j: w[i] if i == j else Q(0))
    assert len(frac) >= 2
    i, j = frac[:2]
    s = w[i]+w[j]
    A = min(Q(1), s)
    B = s-A
    changed = list(w)
    changed[i], changed[j] = A, B
    Z = signed_projection(changed)
    C = (w[i]-B)/(A-B)  # cosine squared
    assert 0 < C < 1
    for k in range(n):
        if k in (i, j):
            continue
        if B == 0:
            assert not Z[j][k]
            left, right = C*Z[i][k], (1-C)*Z[i][k]
        else:
            assert A == 1 and not Z[i][k]
            left, right = -(1-C)*Z[j][k], C*Z[j][k]
        Z[i][k] = Z[k][i] = left
        Z[j][k] = Z[k][j] = right
    Z[i][i], Z[j][j] = w[i]**2, w[j]**2
    Z[i][j] = Z[j][i] = C*(1-C)*(A-B)**2
    return Z


def upper_H(parts, R, block):
    S = sum(parts)
    assert min(parts)*R >= S

    def entry(i, j):
        if i == j:
            return R/S
        if block[i] != block[j]:
            return Q(0)
        return (1-R/S)/(parts[block[i]]-1)

    return matrix(S, S, entry)


def lower_H(parts, R, block):
    S, n = sum(parts), len(parts)
    assert R.denominator == 1 and max(parts)*R <= S
    w = [R*t/S for t in parts]
    Z = signed_projection(w)
    assert Z == transpose(Z)
    for i in range(n):
        assert Z[i][i] == w[i]**2 and sum(map(abs, Z[i])) == w[i]
        for j in range(i+1):
            # The signed square of a product is the product of signed squares.
            # This checks P^2=P before discarding the signs.
            terms = [Z[i][k]*Z[k][j] for k in range(n)]
            signed_radicals_cancel(terms+[-Z[i][j]])

    def entry(i, j):
        u, v = block[i], block[j]
        return S*abs(Z[u][v])/(R*parts[u]*parts[v])

    return matrix(S, S, entry)


def weights(S, R):
    """The final coordinate is an external input (fixed by an internal query)."""
    return (Q(1, S), (R-1)/S, 1-R/S, Q(0))


def reflection(w):
    """Rescale b,q,z by dividing by h,d,c. Delete vanishing layers.

    In these coordinates the metric is diagonal with entries h^2,d^2,c^2.
    The reflection subtracts twice the same weighted sum in each live layer.
    """
    L = matrix(4, 4, lambda i, j: int(i == j) - 2*w[j]*int(w[i] != 0))
    metric = matrix(4, 4, lambda i, j: (w[i] if i < 3 else Q(1)) if i == j else Q(0))
    assert mul(L, L) == identity(4)
    assert form(metric, L) == metric
    return L


@lru_cache(None)
def check_H(parts, R, upper):
    S = sum(parts)
    block = tuple(i for i, n in enumerate(parts) for _ in range(n))
    H = (upper_H if upper else lower_H)(parts, R, block)
    P = matrix(S, S, lambda i, j: Q(1, S))
    F = matrix(S, S, lambda i, j: H[i][j]-P[i][j])
    G = matrix(S, S, lambda i, j: int(i == j)-H[i][j])
    w = weights(S, R)
    layers = [P, F, G]
    for l, A in enumerate(layers):
        psd(A)
        for j in range(S):
            assert A[j][j] == w[l]
            assert sum(A[j]) == int(l == 0)
            if not w[l]:
                assert not any(A[j])

    for i in range(S):
        for j in range(S):
            # Gram matrix of the directions v_j of (4), and terminal (5)/(7).
            assert P[i][j]+F[i][j]+G[i][j] == int(i == j)
            if upper and block[i] != block[j]:
                assert R > 1 and G[i][j] == 0 and F[i][j] == -P[i][j]
            if not upper and block[i] == block[j]:
                assert H[i][j] == R*P[i][j]

    # For each possible marked query address, B extracts its three rescaled
    # coefficients from a label vector, keeping the external coordinate intact.
    L = reflection(w)
    for i in range(S):
        B = [[a/w[l] if w[l] else Q(0) for a in A[i]]+[Q(0)]
             for l, A in enumerate(layers)]
        B.append([Q(0)]*S+[Q(1)])
        assert [sum(w[l]*B[l][j] for l in range(3)) for j in range(S+1)] == [
            int(j == i) for j in range(S+1)]
        # B D_i = L B. A query outside the region commutes with extraction.
        assert mul(L, B) == [[(-a if j == i else a) for j, a in enumerate(r)] for r in B]
        assert B[3][-1] == 1 and all(row[-1] == 0 for row in B[:3])
        for l, A in enumerate(layers):
            idle = matrix(S, S, lambda j, k: A[j][k]-w[l]*B[l][j]*B[l][k])
            assert not any(idle[i]) and not any(transpose(idle)[i])
            if l == 0:
                assert not any(map(any, idle))
            # By block permutations, one representative per block suffices
            # for the PSD test. The zero row/column check ran for every i.
            elif not i or block[i] != block[i-1]:
                psd(idle)


def check_continuous(S, low, high):
    """Verify section 6 for a pair of real parameters represented by rationals."""
    assert 1 <= low < high <= S
    old, new = weights(S, high), weights(S, low)
    a, b, c, _ = old
    _, f, g, _ = new
    delta = b-f
    assert g == c+delta > 0 and b > 0
    M, N = reflection(old), reflection(new)
    # Orthogonal splitting in rescaled coordinates; the idle component has
    # squared length delta*c/g times the squared difference of q/d and z/c.
    A = [[1, 0, 0, 0], [0, int(f > 0), 0, 0],
         [0, delta/g, c/g, 0], [0, 0, 0, 1]]
    line = [0, 1, -1, 0]
    idle = matrix(4, 4, lambda i, j: delta*c/g*line[i]*line[j])
    psd(idle)
    assert mul(A, M) == mul(N, A)
    assert form(idle, M) == idle
    for i, j in ((i, j) for i in range(4) for j in range(4)):
        assert f*A[1][i]*A[1][j] == f*int(i == j == 1)
        assert g*A[2][i]*A[2][j]+idle[i][j] == (
            delta*int(i == j == 1)+c*int(i == j == 2))
    # Joint Gram of the uniform and external rows and the terminal ratio.
    assert A[0] == [1, 0, 0, 0] and A[3] == [0, 0, 0, 1]
    assert a == new[0] and (high-1)*f/b == low-1


def partitions(n, minimum=1):
    if n == 0:
        yield ()
    else:
        for k in range(minimum, n+1):
            for rest in partitions(n-k, k):
                yield (k,)+rest


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    examples = [
        # Source, target, extraction parameter, synthesis parameter.
        ((3,)*4, (4,)*3, 4, 3),            # 3 does not divide 4
        ((2, 2, 3, 3), (4, 6), 3, 3),      # 3 does not divide 10
        ((1, 3, 4, 4), (5, 7), 3, Q(12, 5)),
        ((1, 2, 2, 2, 2, 3), (4, 8), 4, 3),
        ((2, 3, 3, 4, 4, 4), (6, 7, 7), 5, Q(10, 3)),
        ((1,)*7, (7,), 7, 1),              # both degenerate endpoints
    ]
    for fine, coarse, high, low in examples:
        S = sum(fine)
        assert S == sum(coarse) and high >= low
        check_H(fine, Q(high), False)
        check_H(coarse, Q(low), True)
        if high != low:
            check_continuous(S, Q(low), Q(high))
        print("PASS:", fine, "->", coarse, "via", high, low)

    count = pairs = 0
    for S in range(2, 9):
        parameters = {Q(i) for i in range(1, S+1)}
        for parts in partitions(S):
            count += 1
            for k in range(1, S//max(parts)+1):
                check_H(parts, Q(k), False)
            endpoint = Q(S, min(parts))
            parameters.add(endpoint)
            for R in {endpoint, (endpoint+S)/2, Q(S)}:
                check_H(parts, R, True)
        for low, high in combinations(sorted(parameters), 2):
            check_continuous(S, low, high)
            pairs += 1
    print("PASS:", count, "unordered partitions for 2 <= S <= 8,",
          check_H.cache_info().currsize, "operator tests including examples,",
          pairs, "parameter pairs in the small grid.")


if __name__ == "__main__":
    main()
