"""Independent exact checks for capacity-alignment-obstruction.md.
Standard library only. No floating point, no files needed.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd


def det(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum((-1)**i*a*det([v[:i]+v[i+1:] for v in rows[1:]])
               for i, a in enumerate(rows[0]) if a)


def rank(rows):
    a = [list(map(Q, row)) for row in rows]
    m = 0
    for i in range(len(a[0])):
        j = next((j for j in range(m, len(a)) if a[j][i]), None)
        if j is None:
            continue
        a[j], a[m] = a[m], a[j]
        a[m] = [x/a[m][i] for x in a[m]]
        for h in range(m+1, len(a)):
            a[h] = [x-a[h][i]*v for x, v in zip(a[h], a[m])]
        m += 1
    return m


def dot(u, v):
    return sum(x*y for x, y in zip(u, v, strict=True))


def primitive(v):
    g = gcd(*v)
    if not g:
        return None
    if next(x for x in v if x) < 0:
        g = -g
    return tuple(x//g for x in v)


def directions(n):
    columns = [x+(1,) for x in product([-1, 1], repeat=n)]
    out = set()
    for b in combinations(columns, n):
        v = primitive([(-1)**i*det([u[:i]+u[i+1:] for u in b]) for i in range(n+1)])
        if v:
            assert all(dot(v, x) == 0 for x in b)
            assert max(map(abs, v)) == 1
            assert dot(v, v) in (2, 4)
            out.add(v)
    return out


def gram(dirs, coeff):
    n = len(dirs[0])
    return [[sum(c*v[i]*v[j] for c, v in zip(coeff, dirs, strict=True))
             for j in range(n)] for i in range(n)]


def diagonal(v):
    return [[w if i == j else 0 for j in range(len(v))] for i, w in enumerate(v)]


def small():
    # Signs on a row may be normalized. Repetitions only add determinant zero.
    for h, expect in enumerate([{1}, {2}, {4}, {8, 16}], 1):
        vals = {abs(det(b)) for b in combinations(
            [(1,)+u for u in product([-1, 1], repeat=h-1)], h)}
        assert vals-{0} == expect
        if h < 4:
            other = {abs(det(b)) for b in combinations(product([-1, 0, 1], repeat=h), h)}
            assert max(other) == max(expect)
    assert [len(directions(n)) for n in range(1, 4)] == [2, 6, 20]
    exceptional = [(1,-1,0,0), (1,0,-1,0), (0,1,-1,0), (1,1,1,1), (1,1,1,-1)]
    assert set(exceptional) == {v for v in directions(3) if sum(v[:3]) % 3 == 0}
    system = [[v[i]*v[j] for v in exceptional] for i, j in combinations(range(4), 2)]
    system.append([dot(v, v) for v in exceptional])
    assert rank(system) == 5
    weights = [Q(1, 10)]*3+[Q(1, 20)]*2
    assert [dot(row, weights) for row in system] == [0]*6+[1]
    assert gram(exceptional, weights) == diagonal([Q(3, 10)]*3+[Q(1, 10)])
    print("PASS dimensions 2..4: 2, 6, 20 directions. Only odd obstruction needs 1/10.")


def four():
    # Eight-label relation of capacity-alignment-relation.md.
    v = [(1,0,-1,0,0), (1,1,1,-1,0), (1,-1,0,-1,1), (1,-1,0,1,-1),
         (0,1,-1,-1,-1), (0,1,-1,1,1), (1,1,1,1,-2), (1,1,1,1,2)]
    columns = [x+(1,) for x in product([-1,1], repeat=4)]
    for a in v:
        assert rank([x for x in columns if dot(a,x) == 0]) == 4
        assert sum(a[:3]) % 3 == 0
    m = [4,2,2,2,2,2,1,1]
    squared = [[dot(x,a)**2 for a in v] for x in columns]
    assert rank(squared) == len(m)
    assert all(dot(row, m) == 64 for row in squared)
    assert gram(v, m) == diagonal([12,12,12,12,16])
    mins = [det(b) for b in combinations(v,5)]
    assert gcd(*mins) % 3 == 0 and gcd(*mins) % 9 != 0
    assert 12 % 9 != 0
    print("PASS four-bit example: 8 forced lines, unique weights, order-3 discrepancy.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    small()
    four()
