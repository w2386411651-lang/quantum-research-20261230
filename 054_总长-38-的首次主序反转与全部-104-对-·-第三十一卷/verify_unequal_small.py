"""Exact certificates for unequal-block search, smaller side 1 through 12.

Standard Python 3.11+. All checks use integers or fractions. No optimiser,
other verifier, external file or numerical tolerance is needed.
"""
from fractions import Fraction as Q
from itertools import product
from collections import Counter


def positive(m):
    """Symmetric fraction-free elimination. The pivots are leading minors."""
    assert m == [list(v) for v in zip(*m)]
    d = 1
    for i in range(len(m)):
        pivot = m[i][i]
        assert pivot > 0
        for j in range(i+1, len(m)):
            for k in range(i+1, len(m)):
                n = pivot*m[j][k] - m[j][i]*m[i][k]
                assert n % d == 0
                m[j][k] = n//d
        d = pivot


def matrix(cells, template, repeated):
    """Expand four or three cells. 'repeated' gives within-cell off-diagonals."""
    assert sorted(sum(cells, [])) == list(range(sum(map(len, cells))))
    group = {x: g for g, cell in enumerate(cells) for x in cell}
    n = range(len(group))
    def entry(x, y):
        i, j = group[x], group[y]
        if i == j and x != y:
            return repeated[i]
        return template[i][j]
    return [[entry(x,y) for y in n] for x in n]


def primal(scale, blocks, weights, sectors):
    """First query, one PSD matrix per second-query sector, exact readout."""
    n = range(len(blocks))
    idle = scale-sum(weights)
    assert idle >= 0 and min(weights) >= 0
    assert set(sectors) == {-1} | {i for i in n if weights[i] > 0}
    for i, j in product(n, repeat=2):
        initial = scale if i == j else scale-2*(weights[i]+weights[j])
        assert sum(M[i][j] for M in sectors.values()) == initial
        result = sum((-1 if (i == k) != (j == k) else 1)*M[i][j]
                     for k, M in sectors.items())
        assert i != j or result == scale
        assert blocks[i] == blocks[j] or result == 0
    for M in sectors.values():
        positive(M)
    return idle


def diagonal(values):
    return [[value if i == j else 0 for j in range(len(values))]
            for i, value in enumerate(values)]


def null_four():
    # Input 0 is null. The block of four uses addresses 1,...,4.
    B, C = list(range(1,5)), [5,6]
    sectors = {-1: diagonal([2]+[1]*6)}
    for k in B:
        sectors[k] = matrix([[k], [0], [x for x in B if x!=k], C],
            [[4005,2047,1100,424],
             [2047,1049,565,220],
             [1100,565,306,120],
             [424,220,120,191]], {2:305, 3:-93})
    for k in C:
        sectors[k] = matrix([[k], [0], B, [x for x in C if x!=k]],
            [[3926,1102,149,-186],
             [1102,477,176,222],
             [149,176,114,213],
             [-186,222,213,461]], {2:113})
    assert primal(5152, [0,1,1,1,1,2,3], [0]+[529]*4+[1474]*2, sectors) == 88


def all_singletons():
    # A=27, S=6. All 33 inputs here represent actual marked addresses.
    A, B = list(range(27)), list(range(27,33))
    sectors = {-1: diagonal([1]*33)}
    for k in A:
        sectors[k] = matrix([[k], [x for x in A if x!=k], B],
            [[35595,17217,15348],
             [17217,8331,7426],
             [15348,7426,6621]], {1:8330, 2:6620})
    for k in B:
        sectors[k] = matrix([[k], A, [x for x in B if x!=k]],
            [[1015739,413143,115754],
             [413143,168045,47083],
             [115754,47083,13193]], {1:168044, 2:13192})
    assert primal(1260472, [0]*27+list(range(1,7)),
                  [2381]*27+[199364]*6, sectors) == 1


def dual(size, row):
    # A=28, S=6. Either two triples or three pairs.
    a,b,c,d,e,f,g,h = row
    blocks = [0]*28 + [1+i//size for i in range(6)]
    indices = list(range(34))
    def pair(i,j):
        x,y = sorted((blocks[i],blocks[j]))
        if i == j:
            return (a if x==0 else b), 0
        if x == y:
            return (c if x==0 else e), 0
        if x == 0:
            return d,g
        return f,h
    col = [[pair(i,j) for j in indices] for i in indices]
    assert all(col[i][j][1]==0 for i,j in product(indices,repeat=2)
               if blocks[i] == blocks[j])
    scores = []
    for k in [-1]+indices:
        sign = [-1 if k==i else 1 for i in indices]
        score = sum(sign[i]*sign[j]*col[i][j][0] for i,j in product(indices,repeat=2))
        scores.append(score)
        assert score < 0
        M = [[col[i][j][0]+sign[i]*sign[j]*col[i][j][1] for j in indices]
             for i in indices]
        positive(M)
    return scores

def cheb(k, x):
    a,b = Q(1), x
    for _ in range(k):
        a,b = b, 2*x*b-a
    return a


def locate(S,T,l,u):
    """The sign test from capacity-unequal-locate.md, section 3."""
    assert T in (2,3)
    c = 1-Q(2,S)
    assert cheb(T-1,c)>0 and cheb(T,c)<0
    # u < 1/(2T) <= sin(pi/(4T)).
    assert 0 < l < u < Q(1,2*T)
    def equation(x):
        return (S-1)*x - (-1)**T*cheb(2*T,x)
    assert equation(l)<0<equation(u)
    def y(x):
        return 2*(1-Q(1,S))*(1-x*x)-1
    assert Q(1,2)<y(u)<y(l)<1
    v = cheb(T,y(l))
    assert v < 0
    margin = S*v*v-1+(S-1)**2*l*l
    assert margin > 0
    return margin


def partitions(n,bound):
    if n == 0:
        yield ()
    for t in range(min(n,bound),0,-1):
        for tail in partitions(n-t,t):
            yield (t,)+tail


def coarsens(p, target):
    """Does assigning entire parts of p to the bins of target work?"""
    for labels in product(range(len(target)), repeat=len(p)):
        sums = [0]*len(target)
        for x,i in zip(p,labels):
            sums[i] += x
        if tuple(sums) == target:
            return True
    return False


def exhaustive():
    counts = Counter()
    sizes = []
    for S in range(1,13):
        parts = list(partitions(S,S))
        assert len(parts)==len(set(parts))
        sizes.append(len(parts))
        for p in parts:
            assert sum(p)==S and tuple(sorted(p,reverse=True))==p
            if S == 1 or p==(2,):
                counts["always 1"] += 1
            elif p==(1,1):
                counts["1 then 2"] += 1
            elif S<=5:
                counts["always 2"] += 1
            elif S==6:
                two = coarsens((4,1,1),p)
                three = coarsens(p,(3,3)) or coarsens(p,(2,2,2))
                assert two == (p[0]>=4)
                assert three == (p[0]<=3)
                counts["always 2" if two else "2 then 3"] += 1
            else:
                counts["always 3"] += 1
    assert sizes==[1,2,3,5,7,11,15,22,30,42,56,77]
    assert sum(sizes)==271
    assert counts=={"always 1":2, "1 then 2":1, "always 2":19,
                    "2 then 3":7, "always 3":242}
    print("All 271 partitions:", dict(counts))


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    # Endpoints of the detection-depth ranges used in the proof.
    assert cheb(1, 1-Q(2,3)) > 0
    assert cheb(2, 1-Q(2,7)) > 0
    print("Null localisation margins:", locate(5,2,Q(1,6),Q(1,5)),
          locate(12,3,Q(3,40),Q(1,12)))
    null_four()
    all_singletons()
    print("Two-query constructions: null+(4,1,1) and (27,1,1,1,1,1,1).")
    assert dual(3,[404,1912,13,-185,1236,647,40,-455]) == [-3070]+[-34]*28+[-2]*6
    assert dual(2,[469,2356,17,-228,1538,984,49,-418]) == [-3644]+[-8]*28+[-4]*6
    print("Two-query exclusions: (28,3,3) and (28,2,2,2).")
    exhaustive()
    print("PASS: exact classification for every A >= S and 1 <= S <= 12.")


if __name__ == "__main__":
    main()
