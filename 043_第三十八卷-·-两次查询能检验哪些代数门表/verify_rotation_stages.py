"""Earliest separating query budget for one algebraic real rotation.

Python 3.9+, standard library. Read capacity-rotation-check.md for the model.
No arguments: run exact self-tests. With --poly: coefficients of the primitive
minimal polynomial of t=cos^2, highest degree first. Example:
  python -B verify_rotation_stages.py --poly 13 -10 1 --interval 0 1/4
Finite rational affine probability tests; "minimum": null means no separation.
"""
import argparse
from fractions import Fraction as Q
from itertools import product
import json
from math import comb, gcd, isqrt, lcm
from random import Random


# Only internal polynomial routines use ascending coefficient order.
def trim(a):
    a = list(a)
    while a and not a[-1]:
        a.pop()
    return tuple(a)


def evaluate(f, x):
    v = 0
    for a in reversed(f):
        v = x*v+a
    return v


def primitive(f):
    """Clear denominators using only positive scaling (Sturm signs)."""
    f = tuple(f)
    den = lcm(*(x.denominator for x in f))
    v = trim(int(x*den) for x in f)
    g = gcd(*v)
    return tuple(x//g for x in v)


def multiply(f, g, p=0):
    v = [0]*(len(f)+len(g)-1)
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            v[i+j] += a*b
    return trim((x % p for x in v) if p else v)


def remainder(f, g, p=0):
    """Remainder over Q, or F_p for p prime."""
    a = list(f)
    inv = pow(g[-1], -1, p) if p else Q(1, g[-1])
    while len(a) >= len(g):
        k = len(a)-len(g)
        v = a[-1]*inv
        for j, b in enumerate(g):
            a[k+j] -= v*b
            if p:
                a[k+j] %= p
        while a and a[-1] == 0:
            a.pop()
    return tuple(a)


def irreducible_mod(f, p):
    """No factor of degree <= floor(d/2) modulo p, with degree preserved."""
    if f[-1] % p == 0:
        return False
    m = tuple(a % p for a in f)
    power = (0, 1)
    for _ in range((len(m)-1)//2):
        base, e, power = power, p, (1,)
        while e:
            if e & 1:
                power = remainder(multiply(power, base, p), m, p)
            e //= 2
            if e:
                base = remainder(multiply(base, base, p), m, p)
        u = list(power) + [0, 0]
        u[1] = (u[1]-1) % p
        a, b = m, trim(u)
        while b:
            a, b = b, remainder(a, b, p)
        if len(a) > 1:
            return False
    return True


def divisors(n):
    """All signed divisors, for deliberately small Kronecker fallback cases."""
    assert n
    n = abs(n)
    for j in range(1, isqrt(n)+1):
        if n % j == 0:
            yield j
            yield -j
            if j*j != n:
                yield n//j
                yield -(n//j)


def kronecker_factor(f):
    """Search all candidate integer factors of degree at most floor(d/2)."""
    k = (len(f)-1)//2
    nodes = []
    for i in range(k+1):
        x = (i+1)//2 if i % 2 else -(i//2)
        y = evaluate(f, x)
        if not y:
            return (-x, 1)
        nodes.append((x, y))
    nodes.sort(key=lambda v: abs(v[1]))
    stack = [((), (1,))]
    for step, (x, y) in enumerate(nodes):
        options = list(divisors(y))
        # The first value fixes the overall sign.
        if step == 0:
            options = [v for v in options if v > 0]
        nxt = []
        for h, prod in stack:
            hx, px = evaluate(h, x), evaluate(prod, x)
            new_prod = multiply(prod, (-x, 1))
            for t in options:
                c, rem = divmod(t-hx, px)
                if rem:
                    continue
                v = trim(c*b+(h[i] if i < len(h) else 0)
                         for i, b in enumerate(prod))
                if step < k:
                    nxt.append((v, new_prod))
                elif (len(v)>1 and f[-1] % v[-1] == 0 and gcd(*v)==1
                      and not remainder(f, v)):
                    return v
        stack = nxt
    return None


def certify_irreducible(f):
    n = len(f)-1
    if n == 1:
        return "linear"
    if not f[0] or not sum(f):
        raise ValueError("reducible: endpoint factor")
    if n == 2:
        c, b, a = f
        det = b*b-4*a*c
        if det >= 0 and isqrt(det)**2 == det:
            raise ValueError("reducible quadratic")
        return "nonsquare discriminant"
    for p in (2, 3, 5, 7, 11, 13, 17, 19):
        if irreducible_mod(f, p):
            return "irreducible modulo %d" % p
    v = kronecker_factor(f)
    if v:
        raise ValueError("reducible: integer factor %s" % (v[::-1],))
    return "exhaustive Kronecker interpolation"


def sturm(f):
    chain = [f, primitive(i*a for i, a in enumerate(f) if i)]
    while True:
        r = remainder(chain[-2], chain[-1])
        if not r:
            if len(chain[-1]) != 1:
                raise ValueError("repeated root")
            return chain
        chain.append(primitive(-a for a in r))


def variation(chain, x):
    signs = []
    for f in chain:
        if x == "-inf":
            v = f[-1]*(-1)**(len(f)-1)
        elif x == "+inf":
            v = f[-1]
        else:
            v = evaluate(f, x)
        if v:
            signs.append(v > 0)
    return sum(a != b for a, b in zip(signs, signs[1:]))


def count_roots(chain):
    f = chain[0]
    at0, at1 = int(f[0] == 0), int(sum(f) == 0)
    v = [variation(chain, x) for x in ("-inf", 0, 1, "+inf")]
    left, middle, right = v[0]-v[1]-at0, v[1]-v[2]+at0, v[2]-v[3]
    complex_count = len(f)-1-left-middle-right
    assert min(left, middle-at0-at1, right, complex_count) >= 0
    assert complex_count % 2 == 0
    return v, dict(below_zero=left, closed_unit=middle, above_one=right,
                   nonreal=complex_count, at_zero=at0, at_one=at1)


def odd_part(n):
    assert n > 0
    return n//(n & -n)


def phase_polynomial(f):
    """Primitive minimum of the projective eigenvalue ratio (c+i*s)^2."""
    if not f[0]:
        return (1, 1)
    if not sum(f):
        return (-1, 1)
    n = len(f)-1
    # (4Z)^n F((Z+1)^2 / (4Z))
    r = [0]*(2*n+1)
    for j, a in enumerate(f):
        for k in range(2*j+1):
            r[n-j+k] += a*4**(n-j)*comb(2*j, k)
    z = primitive(r)
    assert len(z) == 2*n+1 and z == z[::-1]
    assert odd_part(z[-1]) == odd_part(f[-1])
    return z


def classify(coefficients, interval=None):
    """Classify a primitive irreducible integer polynomial, descending order.

    If interval is provided it must have rational endpoints (ints, Fractions or
    exact strings), lie in [0,1], and select exactly one root. No floats.
    """
    coeffs = tuple(coefficients)
    if len(coeffs) < 2 or any(type(x) is not int for x in coeffs):
        raise ValueError("need a nonconstant integer polynomial")
    if not coeffs[0] or gcd(*coeffs) != 1:
        raise ValueError("leading coefficient must be nonzero and content must be 1")
    f = tuple(a if coeffs[0] > 0 else -a for a in reversed(coeffs))
    chain = sturm(f)
    variations, counts = count_roots(chain)
    if not counts["closed_unit"]:
        raise ValueError("no physical root in [0,1]")
    proof = certify_irreducible(f)
    if interval is not None:
        if len(interval) != 2 or any(type(x) not in (int, Q, str) for x in interval):
            raise ValueError("interval requires two exact rational endpoints")
        a, b = map(Q, interval)
        if not 0 <= a <= b <= 1:
            raise ValueError("need 0 <= left <= right <= 1")
        if variation(chain, a)-variation(chain, b)+(evaluate(f, a)==0) != 1:
            raise ValueError("interval must contain exactly one root")
    m = odd_part(gcd(*f[1:]))
    integral = odd_part(f[-1]) == 1
    good = counts["closed_unit"] == len(f)-1
    if m > 1:
        stage, reason = 0, "extra rational denominator"
    elif not good:
        stage, reason = 1, "conjugates outside the real unit interval"
    elif not integral:
        stage, reason = 2, "not integral over Z[1/2]"
    else:
        stage, reason = None, "equivalent for every finite query budget"
    record = dict(minimum=stage, reason=reason, polynomial=f[::-1],
                  irreducibility=proof, variations=variations, roots=counts,
                  denominator_test=m, all_conjugates_admissible=good,
                  integral_over_dyadics=integral,
                  phase_ratio_polynomial=phase_polynomial(f)[::-1])
    if interval is not None:
        record["selected_interval"] = [str(a), str(b)]
    if m > 1:
        b0 = pow(f[0], -1, m)
        v = ((1-b0*f[0])//m,)+tuple(-b0*(a//m) for a in f[1:])
        assert [m*x+b0*y for x,y in zip(v, f)] == [1]+[0]*(len(f)-1)
        record["inverse_witness"] = {"b":b0, "R":v[::-1]}
    return record


def signature(H):
    """Positive inertia minus negative inertia by exact rational congruences."""
    A = [list(map(Q, row)) for row in H]
    s = 0
    while A:
        n = len(A)
        pivot = next((i for i in range(n) if A[i][i]), None)
        if pivot is None:
            off = next(((i,j) for i in range(n) for j in range(i) if A[i][j]), None)
            if off is None:
                return s
            pivot, j = off
            A[pivot] = [x+y for x,y in zip(A[pivot], A[j])]
            for row in A:
                row[pivot] += row[j]
        h = A[pivot][pivot]
        assert h
        s += 1 if h > 0 else -1
        idx = [i for i in range(n) if i != pivot]
        A = [[A[i][j]-A[i][pivot]*A[pivot][j]/h for j in idx] for i in idx]
    return s


def hermite_counts(f):
    """Independent check with Newton sums, no Sturm divisions."""
    n = len(f)-1
    a = [Q(x, f[-1]) for x in reversed(f)]
    s = [Q(n)]
    for k in range(1, 2*n):
        term = sum(a[i]*s[k-i] for i in range(1, min(n,k-1)+1))
        s.append(-term-(k*a[k] if k <= n else 0))

    def sig(u, v):
        return signature([[u*s[i+j]+v*s[i+j+1] for i in range(n)] for j in range(n)])

    count = sig(1, 0)
    at0, at1 = int(f[0] == 0), int(sum(f) == 0)
    lo = (count-at0-sig(0,1))//2
    hi = (count-at1-sig(1,-1))//2
    return dict(below_zero=lo, closed_unit=count-lo-hi, above_one=hi,
                nonreal=n-count, at_zero=at0, at_one=at1)


def check_record(record):
    f = record["polynomial"][::-1]
    n = len(f)-1
    roots = hermite_counts(f)
    assert roots == record["roots"]
    # Independent direct scan of small odd primes, only used in built-in cases.
    primes = [p for p in range(3, f[-1]+1, 2)
              if all(p % j for j in range(2, isqrt(p)+1))]
    extra = any(f[0] % p != 0 and all(a % p == 0 for a in f[1:]) for p in primes)
    integ = not any(f[-1] % p == 0 for p in primes)
    feasible = roots["closed_unit"] == n
    assert extra == (record["denominator_test"] > 1)
    assert integ == record["integral_over_dyadics"]
    assert feasible == record["all_conjugates_admissible"]
    expected = 0 if extra else 1 if not feasible else 2 if not integ else None
    assert record["minimum"] == expected
    if extra:
        m = record["denominator_test"]
        witness = record["inverse_witness"]
        for k in range(n+1):
            assert m*witness["R"][n-k]+witness["b"]*f[k] == (k == 0)
    # Verify the polynomial transformation at 2n+1 distinct, nonzero points.
    if not (roots["at_zero"] or roots["at_one"]):
        z = record["phase_ratio_polynomial"][::-1]
        for j in range(1, 2*n+2):
            assert (f[-1]*evaluate(z,j) ==
                    z[-1]*(4*j)**n * evaluate(f, Q((j+1)**2,4*j)))


def must_reject(coeffs, interval=None):
    try:
        classify(coeffs, interval)
    except (ValueError, ZeroDivisionError):
        return
    raise AssertionError(("invalid input accepted", coeffs, interval))


def self_test():
    cases = [
        ((25,-9), 0, ("9/25","9/25")),
        ((9,-1), 0, None),
        ((15,-15,1), 0, (0,"1/2")),
        ((3,3,-1), 0, None),
        ((8,0,-1), 1, None),
        ((1,0,1,-1), 1, None),
        ((1,-3,1), 1, None),
        ((3,1,-1), 1, None),
        ((13,-10,1), 2, (0,"1/4")),
        ((13,-10,1), 2, ("1/2",1)),
        ((17,-9,1), 2, None),
        ((1,0), None, (0,0)),
        ((1,-1), None, (1,1)),
        ((2,-1), None, ("1/2",1)),
        ((8,-8,1), None, None),
        ((16,-12,1), None, None),
        ((4096,-8192,5504,-1408,97), None, None)
    ]
    for h, expected, interval in cases:
        r = classify(h, interval)
        assert r["minimum"] == expected
        check_record(r)
        assert r == classify(tuple(-x for x in h), interval)
    assert classify((8,-8,1))["phase_ratio_polynomial"] == (1,0,0,0,1)
    assert classify((13,-10,1))["phase_ratio_polynomial"] == (13,12,14,12,13)
    assert classify(cases[-1][0])["irreducibility"].startswith("exhaustive")
    for h in [(), (1,), (0,1,-1), (4,-2), (1,0,1), (1,0,-2),
              (1,-1,0), (2,-3,1), (4,-4,1), (4,0,-1),
              (1,0,0,0,-1), (1,0,1,-1,0), (1, 0.5), (1,True)]:
        must_reject(h)
    for interval in [(0,1), ("1/4","1/2"), ("1/4",0), (-1,1), (0.0,"1/4")]:
        must_reject((13,-10,1), interval)

    # Independent quartic tests: products without rational roots versus
    # irreducible examples with the same leading coefficient.
    for h in ((13,-10,1), (8,-8,1), (1,-3,1)):
        must_reject(multiply(h,(1,0,1)))
    print("PASS 17 fixed cases, sign reversals, invalid polynomials and intervals")

    # Compare modular test with trial monic factors over small finite fields.
    count = 0
    for p in (2,3):
        for n in range(2,6):
            trial = [tuple(g)+(1,) for j in range(1,n//2+1)
                     for g in product(range(p),repeat=j)]
            for coeffs in product(range(p), repeat=n):
                f = coeffs+(1,)
                # Dividing by monic factors over the integers commutes with reduction.
                brute = all(any(int(a) % p for a in remainder(f,h)) for h in trial)
                assert brute == irreducible_mod(f,p)
                count += 1
    print("PASS %d exhaustive finite-field comparisons" % count)

    # Small reproducible random irreducible inputs.  All degrees >2 are
    # independently guaranteed irreducible by Eisenstein at p.
    rng = Random(20261230)
    histogram = {0:0, 1:0, 2:0, None:0}
    for n in range(1,8):
        accepted = 0
        while accepted < 48:
            if n == 1:
                a = rng.randrange(1,80)
                h = (a, -rng.randrange(0, a+1))
            elif n == 2:
                a = rng.randrange(2,90)
                b = -rng.randrange(1,2*a)
                c = rng.randrange(1,a)
                disc = b*b-4*a*c
                if disc <= 0 or isqrt(disc)**2 == disc:
                    continue
                # Vertex strictly inside (0,1), positive value at 0.
                h = (a,b,c)
            else:
                p = rng.choice((2,3,5))
                a = rng.randrange(1,14)
                if not a % p:
                    continue
                h = (a,)+tuple(p*rng.randrange(-2,4) for _ in range(n-1))+(-p,)
                if sum(h) <= 0:
                    continue
            if gcd(*h) != 1:
                continue
            r = classify(h)
            check_record(r)
            if n <= 3:
                assert kronecker_factor(h[::-1]) is None
            histogram[r["minimum"]] += 1
            accepted += 1
    print("PASS 336 random cases with Hermite signatures and direct prime tests", histogram)
    assert all(histogram.values())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--poly", type=int, nargs="+", metavar="A",
                        help="polynomial of t, descending coefficients, include zeros")
    parser.add_argument("--interval", nargs=2, metavar=("LEFT","RIGHT"),
                        help="optional closed rational isolating interval")
    args = parser.parse_args()
    if not __debug__:
        parser.error("do not disable assertions")
    if args.poly is None:
        if args.interval is not None:
            parser.error("--interval requires --poly")
        self_test()
    else:
        try:
            result = classify(args.poly, args.interval)
        except (ValueError, ZeroDivisionError) as ex:
            parser.error(str(ex))
        print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
