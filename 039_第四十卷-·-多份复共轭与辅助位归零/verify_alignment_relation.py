"""One-query alignment obstruction for a four-bit output relation.

Python 3.10+ standard library. All arithmetic exact. Vectors z use
(-1)^x_1,...,(-1)^x_4,1. Matrix columns are stored as integer lists.
"""
from fractions import Fraction
from itertools import product
from math import gcd


V = (
    (1, 0, -1, 0, 0),
    (1, 1, 1, -1, 0),
    (1, -1, 0, -1, 1),
    (1, -1, 0, 1, -1),
    (0, 1, -1, -1, -1),
    (0, 1, -1, 1, 1),
    (1, 1, 1, 1, -2),
    (1, 1, 1, 1, 2),
)
WEIGHTS = (4, 2, 2, 2, 2, 2, 1, 1)
DIAG = (12, 12, 12, 12, 16)
Z = tuple(z+(1,) for z in product((1, -1), repeat=4))
LABELS = tuple(j for j, m in enumerate(WEIGHTS) for _ in range(m))
SIZE = 128


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def rank(rows):
    data = [list(map(Fraction, row)) for row in rows]
    k = 0
    for col in range(len(data[0])):
        hit = next((i for i in range(k, len(data)) if data[i][col]), None)
        if hit is None:
            continue
        data[hit], data[k] = data[k], data[hit]
        for i in range(k+1, len(data)):
            if data[i][col]:
                t = data[i][col]/data[k][col]
                data[i] = [x-t*y for x, y in zip(data[i], data[k], strict=True)]
        k += 1
    return k


def relation():
    forbidden = [[z for z in Z if not dot(v, z)] for v in V]
    assert all(rank(rows) == 4 for rows in forbidden)
    norm = [[dot(v, z)**2 for v in V] for z in Z]
    assert rank(norm) == 8
    assert all(dot(row, WEIGHTS) == 64 for row in norm)
    assert all(sum(m*v[i]*v[j] for m, v in zip(WEIGHTS, V, strict=True)) ==
               (DIAG[i] if i == j else 0) for i in range(5) for j in range(5))
    assert all(sum(v[:3]) == 3*v[0]*int(j in (2, 7, 8))
               for j, v in enumerate(V, 1))
    for z in Z:
        reported = 1 if z[0] != z[2] else (8 if z[0] > 0 else 7)
        assert dot(V[reported-1], z)
    # No deterministic one-bit protocol works, even with a different label
    # for each answer. A zero-error classical mixture would fix to one.
    for i in range(4):
        for bit in (-1, 1):
            assert all(any(z[i] == bit for z in rows) for rows in forbidden)
    print('Forbidden counts:', [len(rows) for rows in forbidden])
    print('Each forbidden rank 4. Squared-value rank 8.')
    print('Forced label coefficients /64:', WEIGHTS)
    print('Forced character masses /64:', DIAG)
    print('Classical decision tree: exactly 2 queries.')


def gram(cols):
    return [[dot(x, y) for y in cols] for x in cols]


def combine(cols, z):
    return [dot(row, z) for row in zip(*cols, strict=True)]


def query(state, z):
    # Address i, work register w in 0..15, answer bit b at coordinate
    # 64*(w//8)+16*i+2*(w%8)+b. One oracle acts on the entire state.
    return [state[k ^ int(z[(k % 64)//16] < 0)] for k in range(SIZE)]


def matvec(matrix, v):
    return [dot(row, v) for row in matrix]


def aligned_columns():
    # All vectors here are stored after multiplication by 8.
    a = [[0]*SIZE for _ in range(5)]
    b = [[0]*SIZE for _ in range(5)]
    for i in range(4):
        for w in range(8):
            k = 16*i+2*w
            if w < 6:
                a[i][k:k+2] = [1, -1]
            else:
                a[4][k:k+2] = [1, 1]
    for j, label in enumerate(LABELS):
        for i in range(5):
            b[i][64+j] = V[label][i]
    target = [[DIAG[i] if i == j else 0 for j in range(5)] for i in range(5)]
    assert gram(a) == gram(b) == target
    assert all(not dot(u, v) for u in a for v in b)
    return a, b


def check_exact_circuit():
    a, b = aligned_columns()
    diff = [[u-v for u, v in zip(x, y, strict=True)] for x, y in zip(a, b, strict=True)]
    # M is 48 times the real alignment. Rows and columns are symmetric.
    M = [[48*(i == j)-sum((48//d)*v[i]*v[j]
                           for v, d in zip(diff, DIAG, strict=True))
          for j in range(SIZE)] for i in range(SIZE)]
    assert all(48 % d == 0 for d in DIAG)
    assert all(M[i][j] == M[j][i] and dot(M[i], M[j]) == 48**2*(i == j)
               for i in range(SIZE) for j in range(i+1))
    assert gcd(48, *(v for row in M for v in row)) == 1
    for i in range(5):
        assert matvec(M, a[i]) == [48*x for x in b[i]]
    start = combine(a, (1,)*5)
    assert all(abs(v) == 1 for v in start[:64]) and not any(start[64:])
    pre, post = [], []
    for z in Z:
        state = query(start, z)
        assert state == combine(a, z)
        aligned = matvec(M, state)
        assert not any(v % 48 for v in aligned)
        out = [v//48 for v in aligned]
        assert out == combine(b, z) and dot(out, out) == 64
        assert not any(out[:64]+out[64+len(LABELS):])
        pre.append(state)
        post.append(out)
        for j, v in enumerate(V):
            assert sum(out[64+k]**2 for k, label in enumerate(LABELS)
                       if label == j) == WEIGHTS[j]*dot(v, z)**2
    assert gram(pre) == gram(post)
    for i, z in enumerate(Z):
        for j, w in enumerate(Z):
            assert dot(pre[i], pre[j]) == sum(d*x*y for d, x, y in
                                               zip(DIAG, z, w, strict=True))
            assert sum(m*dot(v, z)*dot(v, w) for m, v in
                       zip(WEIGHTS, V, strict=True)) == dot(pre[i], pre[j])
    # With P the first address's negative phase projector and E the sum
    # of effects of labels 2,7,8, verify 3 P E P a_1 = a_1.
    which = {64+k for k, j in enumerate(LABELS) if j+1 in (2, 7, 8)}
    ma = matvec(M, a[0])
    eme = matvec(M, [v if k in which else 0 for k, v in enumerate(ma)])
    twice_p = [0]*SIZE
    for w in range(16):
        k = 64*(w//8) + 2*(w % 8)
        twice_p[k:k+2] = [eme[k]-eme[k+1], eme[k+1]-eme[k]]
    assert [3*v for v in twice_p] == [2*48**2*v for v in a[0]]
    print('Dyadic input and output coordinates /8, equal Gram matrices /64.')
    print('Real alignment: dimension 128, least common denominator 48.')
    print('The compressed effect has a nonzero eigenvector at eigenvalue 1/3.')
    print('PASS: all 16 inputs, no refusal and no forbidden outcomes.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O so that all assertions are checked.')
    relation()
    check_exact_circuit()
