"""Exact finite checks for capacity-dyadic-lower.md. Python standard library.

Run python -B verify_dyadic_lower.py from any directory. The symbolic
norm bounds, quantifier elimination and limiting arguments are in the text.
"""
from fractions import Fraction as Q
from math import isqrt
from itertools import combinations_with_replacement


def seven():
    # 224Y = 209 - 5 sqrt(201).  Primitive polynomial and scaling.
    a, b, c = 784, -1463, 604
    assert (64*a, 64*b, 64*c) == (224**2, -2*209*224, 209**2-25*201)
    delta = b*b-4*a*c
    assert delta == 25*49*201 and isqrt(delta)**2 < delta
    assert max(abs(b), abs(2*a+b)) == 1463
    assert a == 7**2*16 and b == -7*209
    for g in range(6):
        for u in range(7*4**g+1):
            v = Q(u, 7*4**g)
            scaled = 16**g*(a*v*v+b*v+c)
            assert scaled == 16*u*u-209*4**g*u+604*16**g
            assert abs(scaled) >= 1


# W is the normalized 4 x 4 Sylvester matrix.
def walsh(state, indices):
    a, b, c, d = (state[i] for i in indices)
    for j, v in zip(indices, [a+b+c+d, a-b+c-d, a+b-c-d, a-b-c+d]):
        state[j] = v*Q(1, 2)


def uniform16(state):
    for j in range(4):
        walsh(state, list(range(4*j, 4*j+4)))
    for j in range(4):
        walsh(state, list(range(j, 16, 4)))


def reflect8(state, idx):
    original = [state[i] for i in idx]
    a, b = idx[:4], idx[4:]
    walsh(state, a)
    walsh(state, b)
    state[a[0]], state[b[0]] = -state[b[0]], -state[a[0]]
    walsh(state, a)
    walsh(state, b)
    assert [state[i] for i in idx] == [x-sum(original)*Q(1, 4) for x in original]


def squared(vec):
    return sum(q*q for q in vec)


def query_and_read(real, imag, expected):
    assert squared(real)+squared(imag) == 1
    assert len(real) == len(imag) == 24
    assert all(s[2*i] == -s[2*i+1] for i in range(6) for s in (real, imag))
    for mark in range(6):
        r, t = real.copy(), imag.copy()
        for vec in (r, t):
            # Response flip in BOTH work sectors. Coordinates 12..15 are
            # only for failure. 16..19 supply the four zero positions.
            for work in range(2):
                j = 12*work+2*mark
                vec[j], vec[j+1] = vec[j+1], vec[j]
            assert not any(vec[16:])
            for bit in range(2):
                reflect8(vec, list(range(bit, 12, 2))+[16+bit, 18+bit])
        assert squared(r)+squared(t) == 1
        labels = [squared(r[2*i:2*i+2])+squared(t[2*i:2*i+2]) for i in range(6)]
        assert labels[mark] == expected and sum(labels) == expected


def four_squares(n):
    entries = {}
    for i, j in combinations_with_replacement(range(isqrt(n)+1), 2):
        m = i*i+j*j
        if m <= n:
            if n-m in entries:
                return (i, j, *entries[n-m])
            if n == 2*m:
                return (i, j, i, j)
            entries[m] = (i, j)
    raise AssertionError("four squares")


def prepare(b):
    den = 2**b
    u = isqrt(den**2//12)
    assert 12*u*u < den**2 < 12*(u+1)**2
    coords = [u, -u]*6 + list(four_squares(den**2-12*u*u))
    assert len(coords) == 16 and squared(coords) == den**2
    # Reduce by signed four-coordinate transforms, then run the
    # inverse sequence as an actual state preparation.
    goal = [Q(n, den) for n in coords]
    vec = goal.copy()
    circuit = []
    for j in range(b, 0, -1):
        nums = [x*2**j for x in vec]
        assert all(x.denominator == 1 for x in nums)
        odd = [i for i in range(16) if nums[i] % 2]
        assert len(odd) % 4 == 0
        for k in range(0, len(odd), 4):
            idx = odd[k:k+4]
            neg = [i for i in idx if nums[i] % 4 == 3]
            for i in neg:
                vec[i] = -vec[i]
            walsh(vec, idx)
            circuit.append((idx, neg))
        assert all(2**(j-1) % x.denominator == 0 for x in vec)
    assert len(circuit) <= 4*b
    assert sum(bool(q) for q in vec) == 1 and squared(vec) == 1
    for idx, neg in reversed(circuit):
        walsh(vec, idx)
        for i in neg:
            vec[i] = -vec[i]
    assert vec == goal
    p = Q(8*u*u, den*den)
    assert Q(1, 6*4**(len(circuit)+8)) <= Q(2, 3)-p < Q(5, den)
    query_and_read(vec+[Q(0)]*8, [Q(0)]*24, p)
    return len(circuit)+8


def phase(t, k):
    """Use a rational rotation as a test value, no transcendental numerics."""
    c, s = (1-t*t)/(1+t*t), 2*t/(1+t*t)
    assert c*c+s*s == 1
    r, h = [Q(0)]*24, [Q(0)]*24
    r[0] = Q(1)
    uniform16(r)
    assert all(x == Q(1, 4) for x in r[:16])

    def rotate(indices):
        for _ in range(k):
            for i in indices:
                r[i], h[i] = c*r[i]-s*h[i], s*r[i]+c*h[i]

    rotate(range(12))
    uniform16(r)
    uniform16(h)
    rotate([0])
    uniform16(r)
    uniform16(h)
    for vec in (r, h):
        assert len(set(vec[:12])) == len(set(vec[12:16])) == 1
        for i in range(1, 12, 2):
            vec[i] = -vec[i]
    prev, ck = Q(1), c
    for _ in range(1, k):
        prev, ck = ck, 2*c*ck-prev
    gap = (3*ck-1)**2/24
    assert squared(r[12:])+squared(h[12:]) == (3*ck-1)**2/16
    query_and_read(r, h, Q(2, 3)-gap)


def arctan_factor_bounds(n, terms):
    # atan(x)/x = sum_j (-1)^j x^(2j)/(2j+1), x = 1/sqrt(n).
    assert terms % 2 == 0
    lo = sum(Q((-1)**j, n**j*(2*j+1)) for j in range(terms))
    return lo, lo+Q(1, n**terms*(2*terms+1))


def angle_digits():
    # gamma = atan(1/sqrt(2))/pi. Machin's formula for pi.
    a, b = arctan_factor_bounds(25, 246)
    c, d = arctan_factor_bounds(239**2, 78)
    pi_lo, pi_hi = 16*a/5-4*d/239, 16*b/5-4*c/239
    assert 3 < pi_lo < pi_hi < Q(22, 7)
    den = 1 << 1120
    root = isqrt(den*den//2)
    a, b = arctan_factor_bounds(2, 1120)
    lo, hi = a*root/den/pi_hi, b*(root+1)/den/pi_lo
    assert 0 < lo < hi < 1 and (hi-lo)*2**1100 < 1
    digits, k, partial = [], 1, Q(0)
    for _ in range(2):
        scale = 1 << (k*k+4)
        digit = int(scale*lo)
        assert digit == int(scale*hi) and 0 < digit < scale
        assert (partial*k).denominator == 1
        # Bound all completions of this digit by the mixed-radix tail.
        left, right = Q(digit, scale), Q(digit+1, scale)
        assert left <= lo < hi <= right
        bound = 2*pi_hi*max(hi-left, right-lo)
        assert bound < Q(1, 1 << (k*k+1))
        assert Q(3, 8)*bound**2 < Q(1, 1 << (2*k*k+3))
        partial += Q(digit, k*scale)
        digits.append(digit)
        k *= scale
    assert digits[0] == 6 and k == 2**1033
    assert digits[1].bit_length() == 1026
    return digits


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    seven()
    print("PASS seven addresses: primitive polynomial, derivative, denominators")
    gates = [prepare(b) for b in range(1, 17)]
    print("PASS six addresses: exact Walsh counts (including readout)", gates)
    pairs = [(Q(a, b), k) for a, b in [(0, 1), (1, 2), (-3, 7), (4, 3), (1, 1)]
             for k in [1, 2, 3, 7, 32]]
    for t, k in pairs:
        phase(t, k)
    print("PASS rational phase checks: %d circuits, all six marks" % len(pairs))
    digits = angle_digits()
    print("PASS fixed angle: first two digits b1=%d, b2=%s...%s (hex)" %
          (digits[0], hex(digits[1])[:18], hex(digits[1])[-16:]))


if __name__ == "__main__":
    main()
