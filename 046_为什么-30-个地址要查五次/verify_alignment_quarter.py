"""Exact checks for the two Boolean layers in de Graaf--Valiant, Section 5.

The upper certificate is an elementary symmetric polynomial minus a
constant. The lower certificates apply to all multilinear polynomials.
The last tests use the complete monomial
evaluation matrices on the small cubes, independently of the count proof.

Python 3.10+ standard library. No input files. Run without -O.
"""
from collections import Counter
from functools import cache
from itertools import combinations
from math import comb, gcd, prod


def vp(x, p):
    assert x > 0
    k = 0
    while x % p == 0:
        x //= p
        k += 1
    return k


@cache
def factors(m):
    assert m >= 2
    p = 2
    rest = m
    parts = []
    while p*p <= rest:
        if rest % p == 0:
            a = vp(rest, p)
            parts.append((p, a))
            rest //= p**a
        p += 1
    if rest > 1:
        parts.append((rest, 1))
    assert prod(p**a for p, a in parts) == m
    return tuple(parts)


def local_degree(h, p, a):
    return p**max(0, vp(2*h, p)-a+1)


def degree(h, m):
    return min(local_degree(h, p, a) for p, a in factors(m))


@cache
def delta(h, d):
    return comb(3*h, d)-comb(h, d)


def first_symmetric(h, m):
    # No factorization or degree prediction here.
    return next(d for d in range(1, 3*h+1) if delta(h, d) % m)


@cache
def lower_count(h, p, a, r):
    # Freeze h ones. In M available free positions add exactly 2h ones.
    # r can be the local prime-power degree OR the smaller global minimum.
    assert 1 <= r <= min(h, local_degree(h, p, a))
    M = 2*h+r-1
    assert M <= 3*h
    assert comb(M, 2*h) % p
    for d in range(1, r):
        count = comb(M-d, 2*h-d)
        # When r is not a power of p the last valuation need not vanish.
        loss = vp(comb(r-1, d), p)
        total_loss = vp(d, p)+loss
        assert p**total_loss <= r-1
        assert vp(count, p) == vp(2*h, p)-total_loss
        if r == local_degree(h, p, a):
            assert loss == 0
        assert count % (p**a) == 0


@cache
def binary_exception(h):
    # Here the weak condition forces 1 throughout the lower layer.
    assert h > 0 and h & (h-1) == 0
    N = 4*h-1
    for d in range(2*h):
        small = comb(N-d, h-d) if d <= h else 0
        large = comb(N-d, 3*h-d)
        assert small % 2 == large % 2 == int(d in (0, h))
    assert delta(h, 2*h) % 2 == 1


@cache
def prime_power(h, p, a):
    r = local_degree(h, p, a)
    modulus = p**a
    assert 1 <= r <= 2*h
    # Verify the Vandermonde congruence using independent integer binomials.
    assert (delta(h, r)-comb(2*h, r)) % modulus == 0
    assert vp(comb(2*h, r), p) == min(a-1, vp(2*h, p))
    assert delta(h, r) % modulus != 0
    if r <= h:
        lower_count(h, p, a, r)
    else:
        assert (p, a, r) == (2, 1, 2*h)
        binary_exception(h)
    return r


def certify(h, m):
    powers = factors(m)
    r, p, a = min((prime_power(h, p, a), p, a) for p, a in powers)
    assert first_symmetric(h, m) == r
    assert ((m//(p**a))*delta(h, r)) % m != 0
    if r > h:
        assert m == 2
        binary_exception(h)
    else:
        for prime, exponent in powers:
            lower_count(h, prime, exponent, r)
    assert r**len(powers) <= 2*h
    return r


def threshold(m, d):
    # d >= 2: degree(h,m) >= d iff threshold(m,d) divides h.
    if d <= 1:
        return 1
    value = 1
    for p, a in factors(m):
        t = 1
        while t < d:
            t *= p
        value *= t*p**(a-1)
    return value//gcd(m, 2)


def grid():
    H = 256
    for m in range(2, 257):
        freq = Counter(certify(h, m) for h in range(1, H+1))
        total = 0
        for d in range(2*H+1, 0, -1):
            total += freq[d]
            step = threshold(m, d)
            assert total == H//step
            if d > 1:
                k = len(factors(m))
                assert d**k <= gcd(m, 2)*step < m*d**k
            if total:
                assert degree(step, m) >= d
    # Stress non-squarefree moduli and many prime factors at larger h.
    for h in (270, 360, 420, 540, 729, 1024, 1155):
        for m in (2, 4, 8, 9, 12, 18, 27, 30, 36, 60, 72, 210, 2310, 29400):
            certify(h, m)
    # A shared r=3 is not locally a power of 2, but still works.
    assert degree(6, 6) == 3 and local_degree(6, 2, 1) == 4
    assert vp(comb(13, 11), 2) == 1 < vp(12, 2)
    print('Multiplicity, endpoint, upper bound and exact degree frequencies: '
          '1 <= h <= 256, 2 <= m <= 256, plus 98 stress cases.')


def level(n, k):
    for subset in combinations(range(n), k):
        yield sum(1 << i for i in subset)


def all_monomials(n, d):
    for k in range(d+1):
        yield from level(n, k)


def integer_row_span(h, d, m):
    """Verify a dual certificate over Z/m without treating it as a field.

    Take every row on the upper layer. Over Z, start from mI and adjoin
    those rows by Euclid's algorithm, using only invertible row operations.
    If a lower row belongs to this lattice, every degree-d polynomial
    vanishing on the whole upper layer vanishes on that input as well.
    """
    n = 4*h
    columns = list(all_monomials(n, d))
    size = len(columns)
    B = [[m*int(i == j) for j in range(size)] for i in range(size)]

    def evaluate(mask):
        return [int(mask & c == c) for c in columns]

    for upper in level(n, 3*h):
        v = evaluate(upper)
        for j in range(size):
            while v[j]:
                v, B[j] = B[j], v
                quotient = v[j]//B[j][j]
                v = [x-quotient*y for x, y in zip(v, B[j])]
            if B[j][j] < 0:
                B[j] = [-x for x in B[j]]
    v = evaluate((1 << h)-1)
    for j in range(size):
        q, r = divmod(v[j], B[j][j])
        if r:
            return False
        v = [x-q*y for x, y in zip(v, B[j])]
    return not any(v)


def binary_exact(h):
    """Unrestricted GF(2) column span, with each column packed as bits."""
    n = 4*h
    low = list(level(n, h))
    width = 2*len(low)
    target = (1 << len(low))-1
    ones = (1 << width)-1
    cols = [0]*n
    for j, bits in enumerate(low):
        for i in range(n):
            cols[i] |= 1 << (j if (bits >> i)&1 else len(low)+j)
    basis = {}

    def reduce(v):
        while v:
            row = basis.get(v.bit_length())
            if row is None:
                break
            v ^= row
        return v

    for d in range(n+1):
        layer = []
        aggregate = 0
        for S in combinations(cols, d):
            v = ones
            for z in S:
                v &= z
            layer.append(v)
            aggregate ^= v
        # Try the sum of the whole layer before the individual columns.
        # Failure triggers elimination against every degree-d monomial.
        if not reduce(target ^ aggregate):
            return d
        for v in layer:
            v = reduce(v)
            if v:
                basis[v.bit_length()] = v
        target = reduce(target)
        if not target:
            return d
    raise AssertionError('binary span failed')


def mod_four(h, d):
    """Full row-span test modulo four, using two bit planes per row."""
    n = 4*h
    cols = [0]*n
    count = 0
    for deg in range(d+1):
        for ids in combinations(range(n), deg):
            for j in ids:
                cols[j] |= 1 << count
            count += 1
    allones = (1 << count)-1

    def row(zeros):
        v = allones
        for i in zeros:
            v &= ~cols[i]
        return v

    # Each unit pivot is stored as (lo,hi), i.e. lo+2*hi, coordinatewise.
    # All twice-pivots and the purely even remainders generate a binary
    # subspace after division by two. Odd pivot planes are independent.
    pivots, doubled = {}, {}

    def insert_even(x, insert):
        while x:
            i = x.bit_length()
            if i not in doubled:
                if insert:
                    doubled[i] = x
                return False
            x ^= doubled[i]
        return True

    def reduce(lo, insert):
        hi = 0
        while lo:
            i = lo.bit_length()
            if i not in pivots:
                if insert:
                    pivots[i] = (lo, hi)
                    insert_even(lo, True)
                return False
            a, b = pivots[i]
            # Subtract a+2*b, including the binary borrow.
            hi ^= b ^ a ^ (a & lo)
            lo ^= a
        return insert_even(hi, insert)

    for zeros in combinations(range(n), h):
        reduce(row(zeros), True)
    return reduce(row(range(h, n)), False)


def independent():
    for h in range(1, 5):
        d = binary_exact(h)
        assert d == degree(h, 2)
        print('Unrestricted GF(2) degree, N =', 4*h, 'is', d)
        d4 = next(k for k in range(4*h+1) if not mod_four(h, k))
        assert d4 == first_symmetric(h, 4) == degree(h, 4)
        print('Full row test and matching upper bound, N =', 4*h, 'mod 4:', d4)
        for m in range(3, 33):
            if h == 4 and m == 4:
                continue  # handled by the bit-plane test
            upper = first_symmetric(h, m)
            assert integer_row_span(h, upper-1, m)
            assert upper == degree(h, m)
    print('Full-layer checks: N = 4, 8, 12, 16 and 2 <= m <= 32.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Use Python without -O so that all checks run.')
    grid()
    independent()
    print('PASS: exact quarter-layer weak degrees.')
