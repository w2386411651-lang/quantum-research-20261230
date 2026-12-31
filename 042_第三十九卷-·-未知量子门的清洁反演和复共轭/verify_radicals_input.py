"""Exact certificates for capacity-abstain-input.md. Python standard library.

Compute the eliminant from the signed equation. Work in Q[Y]/(F) to check
the weight formulas, the dual kernel and field degrees. Independently
bracket every signed radical crossing and the signs of the coordinate
classes. No files read and no floating point or computer algebra packages.
"""
from fractions import Fraction as Q
from itertools import product
from math import isqrt
import argparse


# Polynomial coefficients in increasing order. [] represents zero.
def trim(a):
    while a and a[-1] == 0:
        a.pop()
    return a


def add(a, b, factor=1):
    c = a+[0]*max(0, len(b)-len(a))
    for i, y in enumerate(b):
        c[i] += factor*y
    return trim(c)


def mul(a, b):
    c = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return trim(c)


def division(a, b, prime=0):
    r = trim([int(x) % prime for x in a] if prime else a.copy())
    inv = pow(int(b[-1]), -1, prime) if prime else Q(1, b[-1])
    q = [0]*max(0, len(r)-len(b)+1)
    while len(r) >= len(b):
        k = len(r)-len(b)
        u = r[-1]*inv
        q[k] = u % prime if prime else u
        for j, x in enumerate(b):
            t = r[k+j]-u*x
            r[k+j] = t % prime if prime else t
        trim(r)
    return trim(q), r


def check_irreducible(f, p):
    # In the residue field no factor of degree <= floor(d/2) can occur.
    assert p >= 2 and all(p % j for j in range(2, isqrt(p)+1))
    h = [int(x) % p for x in f]
    assert h[-1] and all(Q(x).denominator == 1 for x in f)
    Y = [0, 1]
    s = Y
    for _ in range((len(h)-1)//2):
        base = s
        for _ in range(p-1):
            s = division(mul(s, base), h, p)[1]
        a, b = h, trim([x % p for x in add(s, Y, -1)])
        while b:
            a, b = b, division(a, b, p)[1]
        assert len(a) == 1


def square(expr, rad):
    # Each mask encodes a squarefree product of formal radical symbols.
    ans = {}
    for i, a in expr.items():
        for j, b in expr.items():
            c = mul(a, b)
            for k in range(len(rad)):
                if (i & j) >> k & 1:
                    c = mul(c, rad[k])
            ans[i ^ j] = add(ans.get(i ^ j, []), c)
    return {k: v for k, v in ans.items() if v}


def eliminate(expr, rad, i):
    # (P + t_i Q)(P - t_i Q) = P^2 - rad[i] Q^2.
    e = 1 << i
    P = square({k: v for k, v in expr.items() if not k & e}, rad)
    T = square({k ^ e: v for k, v in expr.items() if k & e}, rad)
    for k, v in T.items():
        P[k] = add(P.get(k, []), mul(rad[i], v), -1)
    return {k: v for k, v in P.items() if v}


def norm_certificates(rad, w, C):
    # Leave each t_i until last. A_i(Y)+B_i(Y)t_i=0 yields t_i in Q[Y]/F.
    start = {0: [C]}
    start.update({1 << j: [-v] for j, v in enumerate(w)})
    f, relations = None, []
    for i in range(len(w)):
        t = start
        for j in range(len(w)):
            if j != i:
                t = eliminate(t, rad, j)
        assert set(t) == {0, 1 << i}
        relations.append((t[0], t[1 << i]))
        g = eliminate(t, rad, i)
        assert set(g) == {0}
        if f is None:
            f = g[0]
        assert f == g[0]
    return f, relations


class K:
    """A field element reconstructed from a reduced polynomial."""

    modulus = None

    def __init__(self, x):
        if isinstance(x, K):
            self.a = x.a
        else:
            a = x if isinstance(x, list) else [Q(x)]
            self.a = division(a, self.modulus)[1]

    def __add__(self, other):
        return K(add(self.a, K(other).a))

    __radd__ = __add__

    def __neg__(self):
        return K([-x for x in self.a])

    def __sub__(self, other):
        return self+-K(other)

    def __rsub__(self, other):
        return K(other)+-self

    def __mul__(self, other):
        return K(mul(self.a, K(other).a))

    __rmul__ = __mul__

    def inverse(self):
        a, b = self.modulus, self.a
        s, t = [], [1]
        while b:
            q, r = division(a, b)
            a, b, s, t = b, r, t, add(s, mul(q, t), -1)
        assert len(a) == 1 and a[0]
        return K([Q(v, a[0]) for v in s])

    def __truediv__(self, other):
        return self*K(other).inverse()

    def __rtruediv__(self, other):
        return K(other)*self.inverse()

    def __eq__(self, other):
        return self.a == K(other).a

    def degree(self):
        # Incremental rational row reduction of 1, x, x^2, ...
        pivots = {}
        power = K(1)
        for i in range(len(self.modulus)):
            row = power.a
            while row and len(row) in pivots:
                row = add(row, pivots[len(row)], -row[-1])
            if not row:
                return i
            pivots[len(row)] = [Q(v, row[-1]) for v in row]
            power *= self
        raise ArithmeticError("power basis")


def field_check(A, small, counts, f, rad, w, C, relations):
    K.modulus = f
    X = K([0, 1])
    t = [-K(a)/K(b) for a, b in relations]
    assert all(v*v == K(q) for v, q in zip(t, rad))
    assert sum(u*v for u, v in zip(w, t)) == C
    G = sum(u/v for u, v in zip(w, t))  # Twice g'(X).
    x = [4*w[0]/(A*t[0]*G)]+[4/(v*G) for v in t[1:]]
    assert A*x[0]+sum(n*v for n, v in zip(w[1:], x[1:])) == 4
    assert x[0].degree() == len(f)-1
    # Restore the actual blocks, without merging repeated sizes.
    ix = [0]+[i+1 for i, m in enumerate(counts) for _ in range(m)]
    n = [([A]+list(small))[i] for i in ix]
    raw = [x[i] for i in ix]
    success = [x[0]+(4/G+(t[0]-1)*x[0])/A]
    success += [(n[j]-1)*raw[j]/n[j] for j in range(1, len(ix))]
    dual = [K(A)]+[-n[j]*(t[0]-1+t[ix[j]]) for j in range(1, len(ix))]
    assert sum(dual) == -2*(t[0]-1)
    for i, value in enumerate(raw):
        row = [1-(value+q)/2 for q in raw]
        row[i] = 1-success[i]
        assert sum(v*u for v, u in zip(dual, row)) == 0
    assert sum(v*u for v, u in zip(n, success)) == 4*(1+X/A)
    return t, x


def signs(w):
    return [s for s in product((1, -1), repeat=len(w))
            if sum(v*u for v, u in zip(w, s)) > 0]


def sign_counts(w, sig):
    r = len(w)-1
    d = 2**r-(1 in w[1:])
    assert len(sig) == d
    negative = [sum(s[i] < 0 for s in sig) for i in range(len(w))]
    assert negative[0] == 1
    for i in range(1, r+1):
        assert negative[i] == 2**(r-1)-1-int(1 in w[1:] and w[i] > 1)
    for i in range(r+1):
        single = tuple(-1 if i == j else 1 for j in range(r+1))
        assert single in sig
    return negative


def sqrt_interval(q):
    D = 10**90
    v = isqrt(q.numerator*D*D//q.denominator)
    return Q(v, D), Q(v+1, D)


def signed_gap(q, rad, w, C, sigma):
    lo = hi = -C
    for b, v, s in zip(rad, w, sigma):
        l, h = sqrt_interval(q+b[0])
        lo += v*(l if s == 1 else -h)
        hi += v*(h if s == 1 else -l)
    assert lo > 0 or hi < 0
    return 1 if lo > 0 else -1


def sign_poly(coeff, lo, hi):
    a = b = Q(0)
    for v in reversed(coeff):
        # Horner interval enclosure on [lo,hi] with lo >= 0.
        a, b = v+min(a*lo, a*hi), v+max(b*lo, b*hi)
    assert a > 0 or b < 0
    return 1 if a > 0 else -1


def brackets(rad, w, C, f, t, x, sig):
    intervals = []
    for s in sig:
        lo, hi = Q(0), Q(1)
        assert signed_gap(lo, rad, w, C, s) < 0
        while signed_gap(hi, rad, w, C, s) < 0:
            hi *= 2
        for _ in range(144):
            mid = (lo+hi)/2
            if signed_gap(mid, rad, w, C, s) < 0:
                lo = mid
            else:
                hi = mid
        assert sign_poly(f, lo, lo)*sign_poly(f, hi, hi) == -1
        assert hi-lo < Q(1, 10**30)
        intervals.append((lo, hi))
        for i, v in enumerate(t):
            assert sign_poly(v.a, lo, hi) == s[i]
            assert sign_poly(x[i].a, lo, hi) == s[i]
        slope = Q(0)
        for b, v, eps in zip(rad, w, s):
            l, h = sqrt_interval((hi if eps > 0 else lo)+b[0])
            slope += v/h if eps > 0 else -v/l
        assert slope > 0
    intervals.sort()
    assert all(v[1] < z[0] for v, z in zip(intervals, intervals[1:]))
    for mask in range(1, 1 << len(w)):
        assert any(sum(1 for j, eps in enumerate(s) if mask >> j & 1 and eps < 0) % 2
                   for s in sig)


def certify(A, small, counts, prime):
    S = sum(j*m for j, m in zip(small, counts))
    w = [S-2]+[j*m for j, m in zip(small, counts)]
    C = A+S-2
    rad = [[Q(A, j), 1] for j in [A]+list(small)]
    f, relations = norm_certificates(rad, w, C)
    check_irreducible(f, prime)
    d = len(f)-1
    t, x = field_check(A, small, counts, f, rad, w, C, relations)
    sig = signs(w)
    negative = sign_counts(w, sig)
    assert len(sig) == d
    brackets(rad, w, C, f, t, x, sig)
    print("A", A, "lengths", small, "counts", counts, "prime", prime)
    print("negative embeddings", negative, "| individual degrees", [q.degree() for q in x])
    print("K degree", d, "| ancillary divisor", 2*d, "| direct real degree", d*(2**len(w)))


def partitions(N, mx):
    if not N:
        yield ()
    for j in range(1, min(mx, N)+1):
        for rest in partitions(N-j, j):
            yield (j,)+rest


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    certify(18, (1, 2, 3), (1, 1, 1), 13)
    certify(27, (2, 3, 4), (1, 1, 1), 13)
    certify(35, (1, 2, 3), (2, 1, 1), 173)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended", action="store_true")
    if parser.parse_args().extended:
        certify(50, (1, 2, 3, 4), (1, 1, 1, 1), 11)
        certify(75, (1, 2, 3, 4), (2, 1, 1, 1), 107)
    samples = 0
    for S in range(6, 25):
        for tail in partitions(S, S):
            if len(set(tail)) < 3:
                continue
            weights = [S-2]+[j*tail.count(j) for j in sorted(set(tail))]
            sign_counts(weights, signs(weights))
            samples += 1
    assert samples == 6268
    print("Small-side partitions for sign counts", samples)
    print("PASS: exact field identities, signed crossings and square-class witnesses.")


if __name__ == "__main__":
    main()
