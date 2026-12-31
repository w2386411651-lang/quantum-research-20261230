"""Exact examples for affine tests of D[i,sqrt(2)] query probabilities.

Python 3.10+ standard library and verify_dyadic_contraction.py.
By default replay the preparation as exact coordinate gates and compile its
local gate list. Pass --full-local to simulate these local gates as well.
No floating point and no numerical linear algebra package.
"""
import argparse
from fractions import Fraction as Q
from math import isqrt, lcm
from itertools import product

from verify_dyadic_contraction import (
    apply, compile_local, exact, exponent, gram, identity, scale, simulate_local,
    synthesize, vector_reduction,
)


def parameters(gates, height, tests):
    """Uniform precision from gate count, denominator exponent and test rows.

    A test row contains its constant coefficient, then its linear coefficients.
    """
    C = 1
    for row in tests:
        row = tuple(map(exact, row))
        d = lcm(*(z.denominator for z in row))
        C = max(C, sum(abs(int(d*z)) for z in row))
    s = 4*gates*height + 2*(C-1).bit_length() + 1
    t = Q(isqrt(2 << (2*s)), 1 << s)
    return s, t


def density(t):
    return [[Q(1, 2)+t/4, t/4], [t/4, Q(1, 2)-t/4]]


def purifier(t):
    """Unit vector with reduced state I/2+tJ/4, padded to a power of two.

    Wire 0 is the field bit. Higher wires record a row of the Gram factor.
    Binary integers of O(s+1) bits suffice. No search for four squares.
    """
    t = exact(t)
    s = exponent([[t]])
    if t*t >= 2:
        raise ValueError("t must be strictly between -sqrt(2) and sqrt(2)")
    m = 2*s+9
    delta = Q(1, 1 << (2*s+3))
    target = density(t)
    a, b = target[0]
    c = target[1][1]
    a, c = a-delta/2, c-delta/2

    def truncate(x, weight):
        y = x*x*weight*(1 << (2*m))
        r = isqrt(y.numerator // y.denominator)
        return Q(-r if x < 0 else r, 1 << m)

    rows = [(truncate(1, a), truncate(b/a, a)),
            (Q(0), truncate(1, c-b*b/a))]
    tmp = gram(rows)
    v = b-tmp[0][1]
    e0 = target[0][0]-tmp[0][0]-abs(v)
    e1 = target[1][1]-tmp[1][1]-abs(v)
    assert e0 > 0 and e1 > 0
    for weight, direction in [(abs(v), (1, -1 if v < 0 else 1)),
                              (e0, (1, 0)), (e1, (0, 1))]:
        z = weight * (1 << (2*m))
        assert z.denominator == 1 and 0 <= z <= 1 << (2*m)
        u = int(z)
        for j in range(m+1):
            u, digit = divmod(u, 4)
            row = tuple(Q(a0, 1 << (m-j)) for a0 in direction)
            rows.extend([row]*digit)
        assert not u
    assert len(rows) <= 2+9*(m+1) and gram(rows) == target
    vector = tuple(x for row in rows for x in row)
    return vector + (Q(0),)*((1 << (len(vector)-1).bit_length())-len(vector))


def prep_check(t, local=False):
    chi = purifier(t)
    word = tuple(reversed(vector_reduction(chi, 0)))
    q = (len(chi)-1).bit_length()
    assert apply(word, (1,)+(0,)*(len(chi)-1)) == chi
    gates = compile_local(word, q)
    if local:
        sparse = {i: z for i, z in enumerate(chi) if z}
        assert simulate_local(gates, {0: 1}) == sparse
        assert simulate_local(reversed(gates), sparse) == {0: 1}
    assert len(gates) <= 60*q*len(word)
    return q, len(word), len(gates)


def tensor(a, b):
    return [[x*y for x in ar for y in br] for ar in a for br in b]


J = [[1, 1], [1, -1]]
# Three low-to-high wires in one lifted gate: field, imaginary, data.
H = scale(tensor(J, tensor(identity(2), J)), Q(1, 2))
T = scale(tensor([[1, -1], [1, 1]], J), Q(1, 2))
T = [r+[0]*4 for r in identity(4)] + [[0]*4+r for r in T]


def gate_check(A):
    assert gram(A) == identity(8)
    # synthesize uses coordinates 8,...,15 for output. Move back to 0,...,7.
    word = synthesize(A)+[("swap", j, j+8) for j in range(8)]
    gates = compile_local(word, 4)
    for j in range(8):
        target = {i: row[j] for i, row in enumerate(A) if row[j]}
        assert simulate_local(gates, {j: 1}) == target
        assert simulate_local(reversed(gates), target) == {j: 1}
    return len(gates)


def run(chi, x):
    """Exact real simulation for a two-address standard bit oracle.

    Low-to-high bits are field, imaginary, answer, address, purification tag.
    """
    a = [Q(0)]*(8*len(chi))
    for i, z in enumerate(chi):
        a[(i//2)*16+4+(i%2)] = z  # answer starts in |1>

    def gate(U, bit):
        for offset in range(0, len(a), 4):
            if offset & (1 << bit):
                continue
            idx = [offset+(j % 4)+((j//4) << bit) for j in range(8)]
            values = [a[i] for i in idx]
            if any(values):
                for row, i in zip(U, idx):
                    a[i] = sum(z*v for z, v in zip(row, values))

    gate(H, 2)
    gate(H, 3)
    for i in range(len(a)):
        if not i & 4 and x[(i >> 3) & 1]:
            a[i], a[i+4] = a[i+4], a[i]
    gate(T, 3)
    gate(H, 3)
    assert sum(z*z for z in a) == 1
    return sum(z*z for i, z in enumerate(a) if not i & 8)


def sign(x):
    return int(x > 0)-int(x < 0)


def radical_sign(a, b):
    if a*b >= 0:
        return sign(a+b)
    return sign(a)*sign(a*a-2*b*b)


TESTS = ((-1, 1, 1, 0, 0), (0, 1, 0, 0, -1), (0, 0, 1, -1, 0),
         (Q(-17, 20), 1, 0, 0, 0), (Q(-3, 20), 0, 1, 0, 0),
         (-6, 0, 0, 0, 7), (Q(-7, 10), 0, -1, 0, 1))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full-local", action="store_true",
                        help="also replay the 316501 local preparation gates in both directions (slow)")
    args = parser.parse_args()
    samples = 0
    for s in range(6):
        bound = isqrt(2 << (2*s))
        for a in range(-bound, bound+1):
            purifier(Q(a, 1 << s))
            samples += 1
    print("Purifications verified:", samples)
    local_counts = gate_check(H), gate_check(T)
    assert local_counts == (2170, 1288)
    print("Local gate counts for lifted H and T:", *local_counts)
    s, t = parameters(4, 1, TESTS)
    assert s == 29
    print("s =", s, "t =", t)
    stats = prep_check(t, args.full_local)
    assert stats == (9, 2536, 316501)
    print("Prep (data bits, coordinate gates, local gates):", stats)
    if args.full_local:
        print("Full local preparation replayed in both directions.")
    inputs = list(product((0, 1), repeat=2))
    chi = purifier(t)
    y = [run(chi, x) for x in inputs]
    assert y == [(2+(-1)**sum(x)*t)/4 for x in inputs]
    assert [run(purifier(0), x) for x in inputs] == [Q(1, 2)]*4
    signs = []
    for c, *row in TESTS:
        a = c+Q(sum(row), 2)
        b = Q(sum(z*(-1)**sum(x) for z, x in zip(row, inputs)), 4)
        actual = c+sum(z*w for z, w in zip(row, y))
        assert actual == a+b*t and sign(actual) == radical_sign(a, b)
        signs.append(sign(actual))
    assert signs == [0, 0, 0, 1, -1, -1, 1]
    print("Four output probabilities:", *y)
    print("Affine signs:", *signs)
    print("PASS: one standard bit query, exact affine comparisons.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O for verification.")
    main()
