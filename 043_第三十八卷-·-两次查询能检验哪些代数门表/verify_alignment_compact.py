"""Exact arithmetic for capacity-alignment-compact.md. Python 3.10+."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd


def dyadic(x):
    d = x.denominator
    return (d & (d-1)) == 0


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def eliminate(rows):
    a = [list(map(Q, row)) for row in rows]
    used = []
    for h in range(len(a[0])):
        i = len(used)
        j = next((j for j in range(i, len(a)) if a[j][h]), None)
        if j is None:
            continue
        a[i], a[j] = a[j], a[i]
        a[i] = [x/a[i][h] for x in a[i]]
        for j in range(len(a)):
            if i != j and a[j][h]:
                a[j] = [x-a[j][h]*y for x, y in zip(a[j], a[i])]
        used.append(h)
    return a, used


def rank(rows):
    return len(eliminate(rows)[1])


def gram(rows, masses):
    return [[dot((a*b for a, b in zip(x, y)), masses) for y in rows] for x in rows]


def check_inverse(rows, masses):
    selected = []
    for z in rows:
        if rank(gram(selected+[z], masses)) > len(selected):
            selected.append(z)
    n = len(selected)
    a, pivots = eliminate([row+[int(j == i) for j in range(n)]
                           for i, row in enumerate(gram(selected, masses))])
    assert pivots == list(range(n))
    assert all(dyadic(z) for row in a for z in row[n:])


def negatives(p):
    return [[a]*p+[b]*p+[c, 1] for a, b, c in
            [(1, -1, -1), (-1, 1, -1), (-1, -1, 1)]]


def cases(p):
    R = 1 << p.bit_length()
    t = R-p
    k = (p-t)//2
    # Base has first sign minus and second sign plus.
    base = [-1, 1]+[-1]*(k-1)+[1]*(p-k-1)
    minus = [i for i, v in enumerate(base) if v < 0]
    plus = [i for i, v in enumerate(base) if v > 0]
    edges = [(0, j) for j in plus]+[(j, plus[1]) for j in minus[1:]]
    rows = [base]
    for i, j in edges:
        z = base[:]
        z[i], z[j] = z[j], z[i]
        rows.append(z)
    assert len(rows) == p and rank(rows) == p
    assert all(sum(z) == t and z[:2] != [-1, -1] for z in rows)
    return t, [u+base+[1, 1] for u in rows]+[base+u+[1, 1] for u in rows[1:]], negatives(p)


def character_projection(p, t):
    # On the 2p+2t positions after copying each singleton t times.
    D = 2*(p+t)
    def entry(i, j):
        if i < 2*p and j < 2*p:
            dev = int(i == j)-Q(int(i//p == j//p), p)
            return dev + Q(t, p*D)
        if i >= 2*p and j >= 2*p:
            return Q(int((i-j) % t == 0), 2)-Q(1, D)
        return Q(1, D)
    return [[entry(i, j) for j in range(D)] for i in range(D)]


def check_instance(p, verbose=False):
    t, pos, neg = cases(p)
    D = 2*(p+t)
    n = 2*p+1
    assert D & (D-1) == 0 and 0 < t < p
    all_rows = pos+neg
    assert len(all_rows) == n+1 and rank(all_rows) == n+1
    cross = [[a*b for a, b in zip(x, y)] for x, y in product(pos, neg)]
    masses = [Q(i, D) for i in [1]*(2*p)+[t, t]]
    assert rank(cross) == n and sum(masses) == 1
    assert all(dot(w, masses) == 0 for w in cross)
    # Balanced norm of a single dyadic coordinate. Each position uses
    # one or two copies of a pair (a,-a), or (a,a) for the idle position.
    b = D.bit_length()-1
    copies = 1 if b % 2 else 2
    unit = Q(1, 1 << ((b+2)//2))
    assert 2*copies*unit**2 == Q(1, D)
    assert all(dyadic(x) for row in gram(all_rows, masses) for x in row)
    P = character_projection(p, t)
    L = 2*p*D
    assert all((L*x).denominator == 1 for row in P for x in row)
    A = [[int(L*x) for x in row] for row in P]
    assert all(A[i][j] == A[j][i] and dot(A[i], A[j]) == L*A[i][j]
               for i in range(D) for j in range(i+1))
    diag = 1-Q(2*p+t, p*D)
    assert P[0][0] == diag and diag.denominator == p*D//gcd(p*D, 2*p+t)
    assert gcd(t, p) == 1 and diag.denominator % p == 0
    for idx, z in enumerate(all_rows):
        label = int(idx < len(pos))
        expanded = z[:-2]+[z[-2]]*t+[1]*t
        assert [dot(row, expanded) for row in A] == [L*label*w for w in expanded]
        second = 1 if z[0] == -1 else 2*p
        assert (z[second] == 1) == bool(label)
        assert (z[0] != z[1] or z[p] != z[p+1]) == bool(label)
        if verbose:
            print(''.join(str(int(v < 0)) for v in z[:-1]), label)
    print('p', p, 'bits', n, 'inputs', len(all_rows), 't', t, 'diagonal', diag)
    if p == 3:
        assert diag == Q(17,24) and 6-8*diag == Q(1,3)


def det(rows):
    if not rows:
        return 1
    return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in rows[1:]])
               for j, x in enumerate(rows[0]))


def check_minors():
    # By signs any first row and first column can be made all positive.
    for n in range(1,5):
        values = set()
        for bits in product((1,-1), repeat=(n-1)**2):
            a = [[1]*n]+[[1]+list(bits[j*(n-1):(j+1)*(n-1)]) for j in range(n-1)]
            values.add(abs(det(a)))
        assert all(not v or v & (v-1) == 0 for v in values)
        print('Order', n, 'absolute determinants', sorted(values))
    assert all(2*s > 2**(s-1) for s in (1,2,3))


def check_family(size, family, tail):
    # The first group has size 3 or 4. Other group lengths are
    # (1,1,1) or (2,1,1). The sign in the size-two group is fixed.
    y = []
    for a,b,c in [(1,-1,-1),(-1,1,-1),(-1,-1,1)]:
        y.append([a]*size+[b]*len(tail)+[c,1])
    x = [[-1 if j in S else 1 for j in range(size)]+tail+[1,1] for S in family]
    n = len(x[0])
    cross = [[u*v for u,v in zip(g,h)] for g,h in product(x,y)]
    assert rank(x) == len(x) and rank(y) == 3
    single = [next(iter(S)) for S in family if len(S)==1]
    k = len(single)
    if (size == 3 and -1 not in tail) or (size == 4 and k in (2,4)):
        rows, cols = eliminate([w+[0] for w in cross]+[[1]*(n+1)])
        assert n not in cols
        fixed = [row[-1] for row in rows if sum(bool(x) for x in row[:-1])==1]
        assert (Q(1,10) if k==4 else Q(1,6)) in fixed
        return 'forced odd denominator'
    if size == 3:
        assert k == 3 and sum(tail) == 0
        weights = [1]*3+[2 if v == 1 else 1 for v in tail]+[1,1]
        selected = x
    elif k == 0:
        weights = [1]*4+[0]*3
        selected = y
    elif k == 1:
        weights = [1+int(i in single) for i in range(4)]+[1]*3
        selected = y
    else:
        assert k == 3
        weights = [1+int(i in single) for i in range(4)]+[3]*3
        selected = x
    masses = [Q(w, sum(weights)) for w in weights]
    assert all(dyadic(z) for z in masses)
    assert all(dot(row, masses) == 0 for row in cross)
    check_inverse(selected, masses)
    return 'dyadic strategy'


def check_small_groups():
    totals = Counter()
    # Distinct negative sets of equal positive weight are incomparable.
    # Two cannot cover their group, since each weighs less than one half.
    for size in (3,4):
        universe = set(range(size))
        choices = [set(c) for k in range(1,size) for c in combinations(universe,k)]
        allowed = []
        for n in range(3,size+1):
            for fam in combinations(choices,n):
                if all(not (a<=b or b<=a or a|b==universe) for a,b in combinations(fam,2)):
                    allowed.append(fam)
        # No larger family obeys the pair conditions.
        assert all(not all(not (a<=b or b<=a or a|b==universe)
                           for a,b in combinations(fam,2))
                   for fam in combinations(choices,size+1))
        tails = [[1]] if size == 4 else [[1],[1,1],[1,-1],[-1,1]]
        for fam, tail in product(allowed,tails):
            key = check_family(size, fam, tail)
            totals[key] += 1
    print('Residual sign families with fixed tails:', dict(totals))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O so that assertions remain enabled.')
    for p in [3,5,7,11,13,17,19,31]:
        check_instance(p, p==3)
    check_minors()
    check_small_groups()
    print('PASS: compact Boolean promises, projections, query protocols and small cases.')
