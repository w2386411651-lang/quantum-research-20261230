"""One-query mean rejection and its Galois group. Standard library only.

By default check the two minimum-size instances, both exact radical signs
and all displayed coefficient and Frobenius data. --density additionally
enumerates residue classes modulo the primes 11..293, using rational CRT
products. No numerical roots and no symbolic algebra package are used.
"""
import argparse
from fractions import Fraction as Q
from math import isqrt


CASES = (
    (18, (1, 2, 3), 65536, 136539625323968, 83206907754329,
     [462866950368513, -3574710347533560, 1376462425210848,
      -173623783140360, 9060707031840, -210953537856, 2064615184, -6969600],
     {13: ([7], [0, 0, 0, 0, 0, 0, 7]),
      59: ([2, 5], [0, 2, 0, 2, 5, 2, 0])}),
    (27, (2, 3, 4), 256, 51894528102109, 88867533116007,
     [56339859533542886673, -1109766355737901721352,
      468080880442398255960, -69058618528328210592, 4354579050058131984,
      -118401805225575936, 1342485794787328, -5859446685696, 8493465600],
     {11: ([2, 3, 3], [0, 2, 6, 2, 0, 8, 0, 2]),
      13: ([8], [0, 0, 0, 0, 0, 0, 0, 8]),
      31: ([1, 7], [1, 1, 1, 1, 1, 1, 8, 1])})
)


def sqrt_bounds(x):
    scale = 10**30
    s = isqrt(x.numerator*scale**2//x.denominator)
    return Q(s, scale), Q(s+1, scale)


def bracket(A, tail, xfloor, rfloor):
    S, N = sum(tail), A+sum(tail)
    lo, hi = [sum(sqrt_bounds(Q(t))[i] for t in tail) for i in (0, 1)]
    assert A-1 < lo*lo < hi*hi < A
    for j in (0, 1):
        x = Q(xfloor+j, 10**15)
        total = (sum(sqrt_bounds(n*n*x+n*A)[1-j] for n in tail)
                 + (S-2)*sqrt_bounds(1+x)[1-j])
        assert total < N-2 if not j else total > N-2
        R = 1-4*(1+x/A)/N
        assert rfloor < 10**14*R < rfloor+1


# Polynomials in ascending order.
def trim(a):
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def add(x, y, scale=1):
    a = x+[0]*max(0, len(y)-len(x))
    for i, v in enumerate(y):
        a[i] += scale*v
    return trim(a)


def prod(x, y):
    a = [0]*(len(x)+len(y)-1)
    for i, u in enumerate(x):
        for j, v in enumerate(y):
            a[i+j] += u*v
    return trim(a)


def norm(A, tail):
    """Four sign pairs; first eliminate sqrt(x), sqrt(y), then sqrt(d), sqrt(c)."""
    S = sum(tail)
    x, y, c, d = [[A*j, j*j] for j in tail]+[[(S-2)**2]*2]
    C = A+S-2
    U = add(add([C*C], add(c, d)), add(x, y), -1)
    # The first pair leaves F+G sqrt(c)+H sqrt(d)+I sqrt(c*d).
    F = add(add(prod(U, U), add(c, d), 4*C*C), add(prod(c, d), prod(x, y), -1), 4)
    G = prod([4*C], add(U, d, 2))
    H = prod([4*C], add(U, c, 2))
    I = add([8*C*C], U, 4)
    M = add(add(prod(F, F), prod(c, prod(G, G))),
            prod(d, add(prod(H, H), prod(c, prod(I, I)))), -1)
    V = prod([2], add(prod(F, G), prod(d, prod(H, I)), -1))
    return add(prod(M, M), prod(c, prod(V, V)), -1)


def remainder(a, f, p):
    a = trim([x % p for x in a])
    inv = pow(f[-1], -1, p)
    while a != [0] and len(a) >= len(f):
        c = a[-1]*inv % p
        for j, x in enumerate(f):
            a[j-len(f)] = (a[j-len(f)]-c*x) % p
        trim(a)
    return a


def gcdpoly(a, b, p):
    while b != [0]:
        a, b = b, remainder(a, b, p)
    return a


def powmod(a, n, f, p):
    s = [1]
    while n:
        if n % 2:
            s = remainder(prod(s, a), f, p)
        n //= 2
        if n:
            a = remainder(prod(a, a), f, p)
    return s


def cycles(poly, p, full=False):
    """Degree profile via gcd(X^(p^j)-X, f); reject bad reduction."""
    f = [x % p for x in poly]
    df = trim([(j*x) % p for j, x in enumerate(f)][1:])
    if not f[-1] or len(gcdpoly(f, df, p)) > 1:
        return [], []
    a, C, profile = [0, 1], [], []
    for j in range(1, len(f)):
        a = powmod(a, p, f, p)
        g = gcdpoly(f, trim([x % p for x in add(a, [0, 1], -1)]), p)
        profile.append(len(g)-1)
        if full and (p, j) in {(59, 2), (11, 2), (31, 1)}:
            monic = [v*pow(g[-1], -1, p) % p for v in g]
            assert monic == {59: [38, 19, 1], 11: [2, 5, 1], 31: [22, 1]}[p]
        new = profile[-1]-sum(v for v in C if j % v == 0)
        assert new >= 0 and new % j == 0
        C.extend([j]*(new//j))
        left = len(f)-1-sum(C)
        if not full and left < 2*(j+1):
            if left:
                C.append(left)
            break
    assert sum(C) == len(f)-1
    return C, profile


def primes():
    for p in range(11, 294):
        if all(p % i for i in range(2, isqrt(p)+1)):
            yield p


def density(tail, degree, leading):
    # Every positive A is sieved in its residue classes. For the degree-seven
    # family the leading coefficient may vanish at A = -4 (mod p).
    missed = [Q(1), Q(1), Q(1)]
    tested = 0
    for p in primes():
        counts = [0, 0, 0]
        for A in range(p):
            F = norm(A, tail)
            assert len(F)-1 == degree
            assert F[-1] == leading*((A+4)**2 if degree == 7 else 1)
            C, _ = cycles(F, p)
            tested += 1
            if C:
                counts[0] += 7 in C
                counts[1] += 1 not in C
                counts[2] += 2 in C and sum(v % 2 == 0 for v in C) == 1
        missed = [z*Q(p-h, p) for z, h in zip(missed, counts)]
    total = sum(missed)
    bound = 126 if degree == 7 else 751
    assert bound-1 < total*10**6 < bound
    units = [1+int(x*10**12) for x in missed]
    assert tested == 8258
    assert units == {7: [68567958, 4, 56698459], 8: [282491432, 19, 468246490]}[degree]
    print("degree", degree, "| residues", tested, "| missed upper bound",
          units, "units of 1e-12")
    return total


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--density", action="store_true")
    args = parser.parse_args()
    joint = Q(0)
    for A, tail, scale, xf, rf, target, checks in CASES:
        bracket(A, tail, xf, rf)
        F = norm(A, tail)
        assert F == [scale*u for u in target]
        degree = len(F)-1
        leading = F[-1]//((A+4)**2 if degree == 7 else 1)
        for p, expected in checks.items():
            assert p in primes()
            assert cycles(F, p, True) == expected
        print((A,)+tail, "| degree", degree, "| leading factor", leading,
              "| cycles", [(p, c) for p, (c, _) in checks.items()])
        if args.density:
            joint += density(tail, degree, leading)
    if args.density:
        assert joint < Q(1, 1000)
        print("Simultaneous CRT lower bound > 999/1000.")
    print("PASS: exact coefficients, root intervals and squarefree modular types.")


if __name__ == "__main__":
    main()
