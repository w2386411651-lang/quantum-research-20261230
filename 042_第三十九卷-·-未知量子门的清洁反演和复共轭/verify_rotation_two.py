"""Exact spot checks for capacity-rotation-two.md. Standard library only."""
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, isqrt
from random import Random

# Coefficients in increasing order for the minimal polynomials of r and t.
CASES = (
    ("4/3", (-4, 3), (9, -25)),
    ("1+sqrt(3)", (-2, -2, 1), (1, -10, 13)),
    ("r^3+r=1", (-1, 1, 0, 1), (-1, 1, 0, 1)),
)


def eye(d):
    return [[F(i == j) for j in range(d)] for i in range(d)]


def tr(A):
    return list(map(list, zip(*A)))


def mv(A, x):
    return [sum(a*b for a, b in zip(row, x)) for row in A]


def mul(A, B):
    return tr([mv(A, col) for col in tr(B)])


def add(A, B, k=1):
    return [[a+k*b for a, b in zip(x, y)] for x, y in zip(A, B)]


def inv(A):
    d = len(A)
    C = [a+b for a, b in zip(A, eye(d))]
    for i in range(d):
        j = next(j for j in range(i, d) if C[j][i])
        C[i], C[j] = C[j], C[i]
        C[i] = [u/C[i][i] for u in C[i]]
        for j in range(d):
            if j != i:
                C[j] = [x-C[j][i]*y for x, y in zip(C[j], C[i])]
    assert [row[:d] for row in C] == eye(d)
    return [row[d:] for row in C]


def poly(A, coeff):
    I = eye(len(A))
    B = add(I, I, -1)
    for c in reversed(coeff):
        B = add(mul(A, B), I, c)
    return B


def verify_projections(p, q):
    d = len(p)-1
    I = eye(d)
    # S acts on the dual of Q[r], in the power basis.
    S = I[1:]+[[-F(x, p[-1]) for x in p[:-1]]]
    assert not any(any(row) for row in poly(S, p))
    T = inv(add(I, mul(S, S)))
    assert not any(any(row) for row in poly(T, q))
    P = [[F(i == j and i < d) for j in range(2*d)] for i in range(2*d)]
    # Columns of J are bases for the two label graphs.
    J = [a+b for a, b in zip(I, S)]+[[-x for x in b]+a for a, b in zip(I, S)]
    Q = mul(mul(J, P), inv(J))
    assert mul(P, P) == P and mul(Q, Q) == Q
    assert mul(mul(P, Q), P) == [r+[F(0)]*d for r in T]+[[F(0)]*(2*d) for _ in range(d)]
    assert gcd(*q) == 1
    if d == 1:
        assert T == [[F(9, 25)]]
    elif d == 2:
        for c in (p, q):
            delta = c[1]**2-4*c[0]*c[2]
            assert delta > 0 and isqrt(delta)**2 != delta
        assert q == (1, -10, 13) and gcd(q[1], q[2]) == 1
    else:
        assert p == q == (-1, 1, 0, 1) and T == S
        assert all(sum(c*x**j for j, c in enumerate(q)) for x in (1, -1))
    return S


def groups(p):
    d = len(p)-1
    L = 1 << (2*max(map(abs, p))-1).bit_length()
    M = (1 << d)*L
    G = [[i for i in range(M) if (i//L).bit_count() == k] for k in range(d+1)]
    assert all(len(g) >= 2*abs(a) and len(g) % 2 == 0 for g, a in zip(G, p))
    return G, L, M


def by_sums(G, sums):
    x = [0]*sum(map(len, G))
    for group, m in zip(G, sums):
        assert abs(m) <= len(group) and (m+len(group)) % 2 == 0
        for j, i in enumerate(group):
            x[i] = 1 if 2*j < len(group)+m else -1
    assert all(x)
    return tuple(x)


def flip(x, indices):
    z = list(x)
    for i in indices:
        z[i] *= -1
    return tuple(z)


def zero_samples(G, p, a):
    # h=w=0, so the two active Y-forms use sums. Omit all free Y-signs.
    M = sum(map(len, G))
    ones = (1,)*M
    balanced = by_sums(G, [0]*len(G))
    for k in range(3):
        for I in combinations(range(2*M), k):
            x = flip(ones+ones, I)
            for s, t in product((1, -1), repeat=2):
                yield x+(s, -s, t, -t)
    for y in product((1, -1), repeat=4):
        yield balanced+balanced+y
    zeros = [balanced, by_sums(G, [2*m for m in p])]
    for group in G:
        plus = [i for i in group if balanced[i] == 1]
        minus = [i for i in group if balanced[i] == -1]
        for i in plus:
            zeros.append(flip(balanced, (i, minus[0])))
        for j in minus[1:]:
            zeros.append(flip(balanced, (plus[0], j)))
    for z in zeros:
        yield z+ones+(1, 1, 1, -1)
        yield ones+z+(1, -1, 1, 1)
    for i in range(M):
        x = flip(ones, [i])
        yield balanced+x+(1, 1, 1, -1)
        yield x+balanced+(1, -1, 1, 1)
    for j in range(len(p)-1):
        v = by_sums(G, [2*int(i == j) for i in range(len(p))])
        u = by_sums(G, [2*int(i == j+1) for i in range(len(p))])
        yield (u+v if a == 0 else v+tuple(-b for b in u))+(1, 1, 1, 1)


def check_zero(z, G, p, a):
    # F is a polynomial in r with integer coefficients. Divide by p over Q.
    M = sum(map(len, G))
    u = [sum(z[i] for i in group)*sum(z[-4:-2]) for group in G]
    v = [sum(z[i+M] for i in group)*sum(z[-2:]) for group in G]
    if a == 0:
        f = [x-y for x, y in zip(u+[0], [0]+v)]
    else:
        f = [x+y for x, y in zip([0]+u, v+[0])]
    for j in (1, 0):
        m = f[j+len(p)-1]
        f = [x*p[-1] for x in f]
        for i, c in enumerate(p):
            f[i+j] -= m*c
    assert not any(f)


def signs_to_row(x):
    # Bit i is one when the i-th Walsh monomial (degree <= 2) is negative.
    n = len(x)
    neg = sum(1 << i for i, s in enumerate(x) if s < 0)
    row = neg << 1
    pos = n+1
    for i, s in enumerate(x):
        block = neg >> (i+1)
        if s < 0:
            block ^= (1 << (n-1-i))-1
        row |= block << pos
        pos += n-1-i
    return ((1 << pos)-1) ^ row, row


def insert_mod3(basis, plus, minus):
    # Two disjoint bitsets per row, representing coefficients +1 and -1.
    while plus | minus:
        bit = (plus | minus) & -(plus | minus)
        if minus & bit:
            plus, minus = minus, plus
        if bit not in basis:
            basis[bit] = (plus, minus)
            return
        a, b = basis[bit]
        nz, nz2 = plus | minus, a | b
        # (plus - minus) - (a - b), reduced in F_3.
        plus, minus = ((plus & ~nz2) | (b & ~nz) | (minus & a),
                       (minus & ~nz2) | (a & ~nz) | (plus & b))


def check_rank(G, p, a):
    n = 2*sum(map(len, G))+4
    cols = 1+n+n*(n-1)//2
    basis = {}
    count = 0
    for z in zero_samples(G, p, a):
        assert len(z) == n
        check_zero(z, G, p, a)
        insert_mod3(basis, *signs_to_row(z))
        count += 1
    assert len(basis) == cols-(len(p)-1), (len(basis), cols, len(p)-1)
    return count, len(basis), cols


def check_norm(G, L, M, S):
    """Recompute the exact squared norm on sample 6M-bit inputs in Q[r]."""
    d = len(S)
    I = eye(d)
    norm = poly(add(I, mul(S, S)), [0]*(d+1)+[8*L*M])
    H = [[(-1)**((i & j).bit_count()) for j in range(M)] for i in range(M)]
    assert mul(H, tr(H)) == [[M*int(i == j) for i in range(M)] for j in range(M)]
    rng = Random(20261230)
    samples = [[1]*(6*M), [-1]*(6*M)]+[
        [rng.choice((1, -1)) for _ in range(6*M)] for _ in range(6)]
    for inputs in samples:
        acc = add(I, I, -1)
        for h in range(M):
            U = [poly(S, [sum(H[h][j]*inputs[b*M+j] for j in g) for g in G]) for b in (0, 1)]
            for w in (0, 1):
                B = []
                for b in (0, 1):
                    y = 2*M+2*(b*M+h)
                    v = inputs[y]+(-1)**w*inputs[y+1]
                    B.append(poly(U[b], (0, v)))
                F0, F1 = add(B[0], mul(S, B[1]), -1), add(mul(S, B[0]), B[1])
                acc = add(acc, add(mul(F0, F0), mul(F1, F1)))
        assert acc == norm


def main():
    for n in range(1, 8):
        for x in product((1, -1), repeat=n):
            z = [1, *x, *(a*b for a, b in combinations(x, 2))]
            signs = tuple(sum(1 << i for i, t in enumerate(z) if t == s) for s in (1, -1))
            assert signs_to_row(x) == signs
    for name, p, q in CASES:
        S = verify_projections(p, q)
        G, L, M = groups(p)
        check_norm(G, L, M, S)
        ranks = [check_rank(G, p, a) for a in (0, 1)]
        print("r =", name, "L =", L, "bits =", 6*M, "labels =", 4*M,
              "zero samples/rank/columns =", ranks)
    print("Projection identities, polynomial divisibility, ranks and norm checks passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions are required")
    main()
