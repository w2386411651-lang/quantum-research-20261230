"""Exact checks for the five-call qubit certificate in capacity-dirty-qubit.md.

Run with Python 3.9+ from any working directory. No local imports, input files,
floating point arithmetic, or third-party packages. The six coefficient Grams
are generated here. A monomial is a sorted tuple of indices 2*i+j of U[i,j].
The first five matrices are indexed by (port bit, data column, monomial).
The final matrix is indexed by scalar fourth-degree monomials.

This verifies the finite certificate. The conversion to a fixed gate circuit
and the four-call impossibility proof are separate arguments in the text.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import comb, lcm


BITS = range(2)
BLOCKS = [
    ([(1, 1, 0, 10000)], []),
    ([(0, 0, 1, 100), (0, 2, 1, 2400), (2, 0, 1, 7410), (2, 2, 1, 90)], []),
    ([(1, 3, 2, 300), (3, 1, 2, 48), (3, 3, 2, 32)], [(1, 7510, 2110, 2820)]),
    ([(0, 0, 1, 50), (0, 2, 1, 6750), (2, 0, 1, 2668), (2, 4, 3, 272),
      (4, 2, 3, 5), (4, 4, 3, 25)], [(2, 200, 30, 170)]),
    ([(1, 3, 2, 500), (3, 1, 2, 100), (3, 5, 4, 180), (5, 3, 4, 24)],
     [(1, 2718, 6310, 186), (3, 75, 93, 96)]),
]
# Order, rank, nonzero entries, least common denominator.
EXPECTED = [
    (4, 4, 4, 2),
    (16, 16, 36, 4194304),
    (40, 40, 136, 8388608),
    (80, 80, 360, 16777216),
    (140, 104, 776, 8388608),
    (35, 35, 57, 8388608),
]


def word(a, b):
    return tuple(sorted(a + b))


def clean(values):
    return {k: x for k, x in values.items() if x}


@lru_cache(None)
def polynomial(t, j, a, b):
    """Sum over words with row/column weights a,b; then multiply by det powers."""
    assert 0 <= j <= t and (t-j) % 2 == 0
    terms = defaultdict(int)
    for rows in product(BITS, repeat=j):
        if sum(rows) != a:
            continue
        for cols in product(BITS, repeat=j):
            if sum(cols) == b:
                m = tuple(sorted(2*x+y for x, y in zip(rows, cols)))
                terms[m] += 1
    for _ in range((t-j)//2):
        out = defaultdict(int)
        for m, c in terms.items():
            out[word(m, (0, 3))] += c
            out[word(m, (1, 2))] -= c
        terms = out
    return clean(terms)


def vector(t, j, left, right, m, n):
    v = {}
    for q, i in product(BITS, repeat=2):
        a = m + (left < j) - i
        b = n + (right < j) - q
        x = 1 if j < left else (j-m if i else -m-1)
        y = 1 if j < right else (j-n if q else -n-1)
        for z, c in polynomial(t, j, a, b).items():
            v[q, i, z] = c*x*y
    return v


def outer_add(gram, v, w, weight):
    for key1, x in v.items():
        for key2, y in w.items():
            gram[key1, key2] += weight*x*y


def positive(t, spec):
    """Build B_t by outer products. All weights in add() are Fractions."""
    gram = defaultdict(Q)

    def add(left, right, j, y, weight):
        for m, n in product(range(left+1), range(right+1)):
            v = vector(t, j, left, right, m, n)
            w = vector(t, y, left, right, m, n)
            c = weight / (10000*(left+1)*(right+1)*comb(left, m)*comb(right, n))
            outer_add(gram, v, w, c)
            if j != y:
                outer_add(gram, w, v, c)

    for left, right, j, a in spec[0]:
        assert abs(left-j) == abs(right-j) == 1 and a > 0
        power = int(left < j) + int(right < j)
        add(left, right, j, j, Q(2*(j+1)*a, (j*(j+1))**power))
    for h, a, b, u in spec[1]:
        p = h*(h+2)
        d = (h+1)**2*u - p*a - b
        assert d*d < 4*p*a*b
        add(h, h, h-1, h-1, Q(2*h*a))
        add(h, h, h+1, h+1, Q(2*b, (h+1)**2*(h+2)))
        add(h, h, h-1, h+1, Q(d, (h+1)*(h+2)))
    return clean(gram)


def record_gram():
    gram = defaultdict(Q)
    for j, p in [(0, 8842), (2, 858), (4, 300)]:
        for m, n in product(range(j+1), repeat=2):
            v = polynomial(4, j, m, n)
            outer_add(gram, v, v, Q(p, 10000*(j+1)*comb(j, m)*comb(j, n)))
    return clean(gram)


def signed():
    """Build the signed solution N_t of Section 6, using independent X and Y."""
    w = {(a, b): [((2*h+a,), (2*h+b,), Q(1)) for h in BITS]
         for a, b in product(BITS, repeat=2)}
    half_trace = [(u, v, c/2) for i in BITS for u, v, c in w[i, i]]
    adj_gram = {(i, j): [((3-2*i-h,), (3-2*j-h,), Q((-1)**(i+j))) for h in BITS]
                for i, j in product(BITS, repeat=2)}
    det = polynomial(2, 0, 0, 0)
    assert det == {(0, 3): 1, (1, 2): -1}

    def lift(terms):
        return [(word(p, a), word(q, b), u*x*y) for p, q, u in terms
                for a, x in det.items() for b, y in det.items()]

    grams = [defaultdict(Q) for _ in range(6)]
    for a, b, i, j in product(BITS, repeat=4):
        def add(t, terms, weight):
            for p, q, c in terms:
                grams[t][(a, i, p), (b, j, q)] += c*weight

        add(0, [((), (), Q(1))], Q((a == b)*(i == j), 2))
        # Coefficient of Q_ab in the traceless part Q' at position d,e.
        for d, e in product(BITS, repeat=2):
            x = Q((d == a)*(e == b)) - Q((a == b)*(d == e), 2)
            add(1, [((2*j+e,), (2*i+d,), Q(1))], -x)
            add(1, w[e, d], x*Q(i == j, 2))
        add(1, half_trace, Q((a == b)*(i == j), 2))
        inv = [(word(p, r), word(q, s), u*v*Q((-1)**(a+b), 2))
               for p, q, u in w[1-a, 1-b] for r, s, v in adj_gram[i, j]]
        add(2, inv, 1)
        add(3, lift(adj_gram[i, j]), Q(a == b, 2))
        add(4, lift(inv), 1)
    det2 = polynomial(4, 0, 0, 0)
    outer_add(grams[5], det2, det2, Q(1))
    return [clean(g) for g in grams]


def combine(b, n):
    assert 1040625 + 7951 == 2**20 and 1040625 == 111*9375
    return clean({k: Q(1040625*b.get(k, 0) + 7951*n.get(k, 0), 2**20)
                  for k in b.keys() | n.keys()})


def sides(gram):
    """L_t(I), L_t(X^T Y). The pair of monomials is never multiplied together."""
    before, after = defaultdict(Q), defaultdict(Q)
    for ((q, i, a), (r, j, b)), v in gram.items():
        if q == r:
            before[(i, a), (j, b)] += v
        for h in BITS:
            after[(i, word(a, (2*h+q,))), (j, word(b, (2*h+r,)))] += v
    return clean(before), clean(after)


def goal(gram):
    out = defaultdict(Q)
    for (a, b), v in gram.items():
        for h, i, j in product(BITS, repeat=3):
            x = word(a, (3-2*i-h,))
            y = word(b, (3-2*j-h,))
            out[(i, x), (j, y)] += (-1)**(i+j)*v
    return clean(out)


def check_links(grams):
    assert len(grams) == 6
    prev = {((i, ()), (i, ())): Q(1) for i in BITS}
    for t, gram in enumerate(grams[:5]):
        before, after = sides(gram)
        assert prev == before, f"incompatible input for stage {t}"
        prev = after
    assert prev == goal(grams[5]), "wrong terminal kernel"


def labels(t):
    terms = list(combinations_with_replacement(range(4), min(t, 4)))
    return terms if t == 5 else list(product(BITS, BITS, terms))


def support(gram, ids):
    # The map F -> y^T F(xy^T) x takes each basis element to exactly one
    # bidegree (5,5) monomial, here indexed by its two exponents of bit 1.
    groups = {(q, i, m): (i+sum(u//2 for u in m), q+sum(u % 2 for u in m))
              for q, i, m in ids}
    assert set(groups.values()) == set(product(range(6), repeat=2))
    sums = defaultdict(Q)
    for (row, col), value in gram.items():
        sums[row, groups[col]] += value
    assert not any(sums.values())
    return len(ids) - len(set(groups.values()))


def certify(gram, ids):
    """Fraction-free symmetric elimination. Every positive pivot counts once."""
    allowed = set(ids)
    assert all(i in allowed and j in allowed for i, j in gram)
    assert all(isinstance(x, Q) and x for x in gram.values())
    den = lcm(*(x.denominator for x in gram.values()))
    assert den > 0 and (den & (den-1)) == 0, "non-dyadic denominator"
    a = [[int(gram.get((i, j), 0)*den) for j in ids] for i in ids]
    assert a == list(map(list, zip(*a))), "asymmetry"
    rank, previous = 0, 1
    for j in range(len(ids)):
        pivot = a[j][j]
        if not pivot:
            assert not any(a[j][j:]), "nonzero row with zero diagonal"
            continue
        assert pivot > 0, "negative pivot"
        for r in range(j+1, len(ids)):
            for c in range(j+1, len(ids)):
                num = pivot*a[r][c] - a[r][j]*a[j][c]
                a[r][c], remainder = divmod(num, previous)
                assert remainder == 0
        rank += 1
        previous = pivot
    return rank, den


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to keep all exact assertions enabled.")
    b = [positive(t, block) for t, block in enumerate(BLOCKS)] + [record_gram()]
    n = signed()
    check_links(b)
    check_links(n)
    assert lcm(*(v.denominator for g in b for v in g.values())) == 150000
    grams = [combine(g, s) for g, s in zip(b, n)]
    check_links(grams)
    print("t  order  rank  nonzero  denominator")
    for t, g in enumerate(grams):
        ids = labels(t)
        rank, den = certify(g, ids)
        required = support(g, ids) if t == 4 else len(ids)
        assert rank == required
        result = len(ids), rank, len(g), den
        assert result == EXPECTED[t], (t, result)
        print(t, *result)
    print("PASS five-call qubit Grams, kernel identities, dyadic PSD and exact supports")


if __name__ == "__main__":
    main()
