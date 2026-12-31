"""Cross-check exact two-round slot decisions against earlier certificates.

Python 3.9+, standard library and sibling research modules. No output files.
  python -B test_two_slots.py
  python -B test_two_slots.py --stress
  python -B test_two_slots.py --records
"""
import argparse
import json
from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import combinations_with_replacement
from math import isqrt
from pathlib import Path
from random import Random

from two_slots import minimum_slots, feasible

MIXED = {19: (2, 3026, 1), 27: (3, 6438, 3),
         42: (5, 5091, 3), 57: (7, 327812, 5)}
COUNTS = Counter()


def label(x):
    # A diagnostic should work even with Python's decimal-string limit enabled.
    if type(x) is int and x.bit_length() > 200:
        return f'{x.bit_length()} bits, ending {x % 10**12:012d}'
    return str(x)


def decide(K, n, m, expected, group):
    actual = feasible(K, n, m)
    if type(actual) is not bool or actual != expected:
        raise AssertionError((group, 'feasible', *map(label, (K, n, m, expected, actual))))
    COUNTS[group + ' decisions'] += 1


def minimum(K, n, lo, group, hi=None):
    if hi is None:
        hi = lo
    actual = minimum_slots(K, n)
    if type(actual) is not int or not lo <= actual <= hi:
        raise AssertionError((group, 'minimum_slots', *map(label, (K, n, lo, hi, actual))))
    COUNTS[group + (' exact' if lo == hi else ' bracketed')] += 1
    decide(K, n, actual-1, False, group)
    decide(K, n, actual, True, group)
    return actual


def inputs():
    for fn, args in ((minimum_slots, (1, 1)), (minimum_slots, (2, 0)),
                     (minimum_slots, (True, 1)), (minimum_slots, (3, 1.0)),
                     (minimum_slots, (5, True)), (minimum_slots, ('5', 8)),
                     (feasible, (0, 8, 3)), (feasible, (5, -1, 3)),
                     (feasible, (4, 3, -1)), (feasible, (4, 3, True)),
                     (feasible, (4, 3, 1.5))):
        try:
            fn(*args)
        except (ValueError, TypeError):
            COUNTS['rejected invalid inputs'] += 1
        else:
            raise AssertionError((fn.__name__, args, 'invalid input accepted'))
    for K, n in ((2, 1), (2, 31), (10, 13), (11, 4), (19, 1),
                 (57, 35), (64, 4), (108, 99), (170, 7)):
        decide(K, n, 0, False, 'endpoints')
        decide(K, n, K*n+1, True, 'endpoints')


def root_cases(stress):
    """Known root sets, including repeated roots and degenerate degrees."""
    from two_slots import _root

    def multiply(p, q):
        out = [0]*(len(p)+len(q)-1)
        for j, y in enumerate(q):
            for i, x in enumerate(p):
                out[i+j] += x*y
        return out

    def pair(x):
        return x.numerator, x.denominator

    # Cubic/quartic polynomials built with the following labelled factors.
    # None is a strictly positive quadratic. 'irr' represents 2*x*x-1.
    d = 1 << 220
    left, mid, right = (Fraction(d+i, 2*d) for i in (-1, 0, 1))
    pts = [-1, 0, mid, 1, 2]
    if stress:
        pts.extend([left, right, Fraction(1, 3), Fraction(2, 3)])
    factors = [([-x.numerator, x.denominator], x) for x in pts]
    factors += [([1, -2, 2], None), ([-1, 0, 2], 'irr')]
    spans = [(0, 1), (0, mid), (mid, mid), (mid, 1),
             (Fraction(2, 3), Fraction(3, 4)), (1, 1)]
    if stress:
        spans.extend([(left, right), (0, left), (right, 1)])
    total = 0
    for length in range(5):
        for index, selected in enumerate(combinations_with_replacement(factors, length)):
            if sum(len(p)-1 for p, _ in selected) > 4:
                continue
            coeff = [1 if index % 2 == 0 else -7]
            for factor, _ in selected:
                coeff = multiply(coeff, factor)
            for a, b in spans:
                expected = any((2*a*a <= 1 <= 2*b*b if x == 'irr' else a <= x <= b)
                               for _, x in selected if x is not None)
                padded = coeff+[0]*(5-len(coeff))
                assert _root(padded, pair(a), pair(b)) == expected, (coeff, a, b)
                total += 1
    assert _root([0]*5, (0, 1), (0, 1))
    print('PASS polynomial sign tests', total+1, flush=True)


def narrow(stress):
    import exact
    import two_exact
    # exact.py uses sequential queries. One slot per round must agree.
    for K in (*range(2, 19), 19, 27, 42, 57, 64, 79, 108, 170):
        for n in range(1, 41 if stress else 10):
            ok = exact.solve(K, n, 2).meets(1)
            decide(K, n, 1, ok, 'single')
            if ok:
                minimum(K, n, 1, 'single')
    # Direct two-round forward probabilities, including nondivisible budgets.
    for K in (*range(2, 15), 19, 27, 42, 57, 58):
        for n in range(1, 30 if stress else 8):
            first = None
            for m in range(1, n+1):
                ok = two_exact.meets(K, n, m, 1)
                decide(K, n, m, ok, 'narrow')
                if ok and first is None:
                    first = m
                assert ok == (first is not None)
            if first is not None:
                minimum(K, n, first, 'narrow')
            else:
                assert K >= 11
    # Nontrivial huge rational m/n without a decimal approximation.
    for K in range(2, 11):
        n = 10**(210 if stress else 32)+K+1
        lo, hi = 0, n
        while hi-lo > 1:
            m = (lo+hi)//2
            if two_exact.meets(K, n, m, 1):
                hi = m
            else:
                lo = m
        minimum(K, n, hi, 'large narrow')


def wide(stress):
    from verify_wide_relax import DEVELOPMENT, CROSS_CHECK, thresholds, verify_saturated_pair
    count = 0
    for K in DEVELOPMENT+CROSS_CHECK:
        for n in range(2, 13):
            last = K*n//2
            budgets = range(n+1, last+1)
            if not stress:
                # Independently probe near the transition and both endpoints.
                a = angle_ceiling(K, n)
                budgets = sorted({n+1, last, *(m for m in range(a-1, a+3) if n < m <= last)})
            for m in budgets:
                certificate = thresholds(K, n, m)
                rounds = certificate.guaranteed()
                if rounds is None:
                    assert (K, n, m) == (12, 9, 11)
                    rounds = verify_saturated_pair()
                decide(K, n, m, rounds <= 2, 'wide')
                count += 1
    if stress:
        assert count == 6109
    minimum(12, 9, 11, 'explicit witness')


def bounds(stress):
    from verify_capacity_many import bracket
    random = Random(572026)
    cases = {(K, n) for K in (2, 5, 10, 11, 12, 19, 27, 42, 57, 58, 79, 108,
                               144, 169, 170, 171, 4095, 4096, 4097, 10007)
             for n in (1, 3, 17, 128)}
    for _ in range(450 if stress else 28):
        cases.add((random.randint(2, 20000), random.randint(1, 1000)))
    for K, n in sorted(cases):
        lo, hi = bracket(K, 2, n)
        minimum(K, n, lo, 'angle bounds', hi)


def angle_ceiling(K, n):
    """ceil(n a), via floors of nested square roots (no cancellation)."""
    b = isqrt((K*K*n*n+isqrt(K**3*n**4))//2)
    return (K*n-b+1)//2


def angular(stress):
    # At n=1 all the selected blocks are full.
    for K in (*range(2, 200 if stress else 30), 4096, 4097, 10**24+13, 10**80+19):
        minimum(K, 1, angle_ceiling(K, 1), 'whole blocks')
    # k(k+1)=2v^2; p_a=v/k. Force exact equality at an integer cap.
    u, v = 3, 1
    for i in range(28 if stress else 5):
        u, v = 3*u+8*v, u+3*v
        k = (u-1)//2
        assert k*(k+1) == 2*v*v and k*(k-v) % 2 == 0
        K, L = k*k, k*(k-v)//2
        n = 10**((80 if stress else 8)+i)+1
        minimum(K, n, L*n, 'integer angle')
    # A half-slot margin above the lower angle bound covers n J_0.
    for exp in ((28, 94, 190) if stress else (28,)):
        n, K = 10**(exp//3)+1, 10**exp+1
        for _ in range(100):
            b = isqrt((K*K*n*n+isqrt(K**3*n**4))//2)
            if (K*n-b) % 2:
                break
            K += 1
        assert (K*n-b) % 2 and n*n <= K-1
        minimum(K, n, angle_ceiling(K, n), 'wide large integers')


def unique_ceiling(lo, hi, den, n):
    a, b = -(-lo*n//den), -(-hi*n//den)
    assert a == b, ('reference interval crosses an integer', label(n))
    return a


def isolated(stress):
    # Separate two-variable interval certificate, independent of the test
    # subject's polynomial sign decisions. Special boxes are much narrower.
    from verify_capacity_two import guess, enclosure, potential, sqrt
    from verify_capacity_108 import isolate
    from verify_wide import U
    sizes = range(12, 170) if stress else (12, 13, 14, 18, 20, 26, 28, 34, 41,
                                          43, 56, 58, 63, 65, 79, 108, 144, 169)
    for K in sizes:
        if K in MIXED or K == 64:
            continue
        a = K*(1-sqrt((1+1/sqrt(K))/2))/2
        L, x, y, active = guess(K, a)
        X, Y = enclosure(K, L, x, y, active)
        potential(K, L, X, Y, active)
        if K in (79, 108):
            _, X, _ = isolate(K)
        lengths = (1, 2, 7, 59, 101, 977, 7919) if stress else (2, 37, 1009)
        for n in lengths:
            cap = unique_ceiling(X.lo, X.hi, U, n)
            minimum(K, n, cap, 'active root' if active else 'free root')
        if K in (79, 108):
            for exp in (12, 24, 36):
                n = X.midpoint().limit_denominator(10**exp).denominator
                cap = unique_ceiling(X.lo, X.hi, U, n)
                minimum(K, n, cap, 'near critical')


def residuals(K, L, t, y, active, sqrt):
    """Two simultaneous equations, quadratic in the single square root."""
    p = 1-2*t/K
    v2, f = 1-p*p, t-L
    r2 = 4*f*(1-f)/(K*v2)
    G, J = 1-r2, 1-2*f-p*r2
    if active:
        b = r2+sqrt(G*G-r2*(G-J)*(G+J)*y*y)
        x = (1-b+J*y)/G
    else:
        b = sqrt(1-r2*G*y*y)
        x = 0
    P = p*p-v2*b
    o = p*(1+b)+J*x-G*y
    return K*P*P+v2*r2*o*o-1, o*(b-r2*x+p*r2*y)-y*K*P


def sharp_root(K, places):
    """High-precision reference using a rational residual and an interval Jacobian."""
    from verify_capacity_two import model, guess, sqrt, enclosure, potential
    from verify_wide import U, AD, box, dot, inverse
    a = K*(1-sqrt((1+1/sqrt(K))/2))/2
    L, t, y, active = guess(K, a)
    X, Y = enclosure(K, L, t, y, active)
    potential(K, L, X, Y, active)
    z = model(K, L, AD(X, [box(1), box(0)]), AD(Y, [box(0), box(1)]), active)
    J = [z['gap'].d, z['eq'].d]
    A = inverse(J)
    for i, row in enumerate(A):
        assert 2*sum((int(i == j)-dot(row, col)).absmax()
                     for j, col in enumerate(zip(*J))) < U
    norm = Fraction(max(sum(c.absmax() for c in row) for row in A), U)

    # Decimal arithmetic only proposes a rational point. No API value is
    # used to locate the point or to choose which side of a slot it is on.
    precision = places+28
    scale = 10**precision
    with localcontext() as ctx:
        ctx.prec = 2*precision+20
        t, y = Decimal(str(t)), Decimal(str(y))
        h = Decimal(1)/scale
        for _ in range(precision.bit_length()):
            def value(r, s):
                return residuals(K, L, r, s, active, Decimal.sqrt)
            g, e = value(t, y)
            j, k = value(t+h, y), value(t, y+h)
            a, b, c, d = j[0]-g, k[0]-g, j[1]-e, k[1]-e
            dt = h*(b*e-g*d)/(a*d-b*c)
            dy = h*(c*g-a*e)/(a*d-b*c)
            t, y = t+dt, y+dy
            if max(abs(dt), abs(dy)) <= h:
                break
        t, y = Fraction(int(t*scale), scale), Fraction(int(y*scale), scale)
    assert X.lo <= t*U <= X.hi and Y.lo <= y*U <= Y.hi

    # Enclose the radical between two successive multiples of 1/scale.
    # For each quadratic in this radical, all values are convex combinations
    # of the three Bernstein coefficients on that interval.
    values = []
    for j in range(3):
        def radical(z):
            k = isqrt((z.numerator*scale*scale)//z.denominator)
            return Fraction(2*k+j, 2*scale)
        values.append(residuals(K, L, t, y, active, radical))
    bound = max(max(abs(a), abs(c), abs(2*b-(a+c)/2)) for a, b, c in zip(*values))
    # Both the exact root and the point belong to X x Y. Integrate the
    # Jacobian along their segment and use ||I-AJ||_inf < 1/2.
    error = 2*norm*bound
    assert error*10**(places+10) < 1
    return t, error


def high_precision(stress, records):
    from math import ceil
    cases = (12, 14, 34, 58, 79, 108, 144, 169, 170, 4096) if stress else (12, 14)
    for K in cases:
        digits = 1000 if records and K in (12, 14) else 60
        center, error = sharp_root(K, digits)
        for exp in sorted({15, 32, 60, digits}):
            n = 10**exp+K
            cap = ceil((center-error)*n)
            assert cap == ceil((center+error)*n)
            minimum(K, n, cap, 'refined root')
            if K == 12 and exp == 15:
                # Only replace the in-memory speed hint for these calls.
                # The answer must survive wrong, absent and out-of-range hints.
                from unittest.mock import patch
                import two_slots
                for trial in (cap-17, cap+17, 0, ArithmeticError()):
                    kw = {'side_effect': trial} if isinstance(trial, Exception) else {'return_value': trial}
                    with patch.object(two_slots, '_proposal', **kw) as hint:
                        minimum(K, n, cap, 'hint fallback')
                        hint.assert_called_once_with(K, n)
    print('PASS interval refinements', flush=True)


def eleven(stress):
    table = Path(__file__).with_name('capacity-census.json')
    data = json.loads(table.read_text(encoding='utf-8'))
    e = int(data['epsilon_floor_2080'])
    rows = {int(row['n']): int(row['slots']) for row in data['candidates']}
    extra = {int(row['n']) for row in data['candidates'] if row['extra']}
    assert len(rows) == 52 and len(extra) == 24

    def expected(n):
        return n+unique_ceiling(e, e+1, 10**2080, n)+int(n in extra)

    for n, cap in rows.items():
        assert expected(n) == cap
        minimum(11, n, cap, '11 candidates')
        for adj in (n-1, n+1):
            minimum(11, adj, expected(adj), '11 neighbors')
    for i in (range(1001) if stress else (0, 1, 50, 500, 999, 1000)):
        minimum(11, 10**i, expected(10**i), '11 powers')


def mixed(stress):
    from verify_capacity_57 import certify as seven
    from verify_capacity_mixed import certify as others
    from verify_wide import U
    for K, (L, _, _) in MIXED.items():
        f = (seven() if K == 57 else others(K))[3]
        lengths = set(range(1, 128 if stress else 12))
        lengths.update([32, 33, 34, 38, 47, 48, 49, 10**39, 10**40-1])
        # Exercise very close rational approximations below 10^40.
        for exp in (10, 22, 39):
            lengths.add(f.midpoint().limit_denominator(10**exp).denominator)
        for n in sorted(lengths):
            cap = L*n+unique_ceiling(f.lo, f.hi, U, n)
            minimum(K, n, cap, 'mixed small')


def integer(text):
    """Divide and conquer, without changing the process-wide string limit."""
    if len(text) <= 256:
        return int(text)
    h = len(text)//2
    return integer(text[:-h])*10**h+integer(text[-h:])


def records():
    for K, (L, digits, residue) in MIXED.items():
        path = Path(__file__).with_name(f'threshold-{K}.txt')
        with path.open('r', encoding='ascii') as fh:
            k, _, ns, ds = (fh.readline().strip() for _ in range(4))
        assert int(k) == K and len(ns) == digits
        n, d = integer(ns), integer(ds)
        m = L*n+d
        assert m % (L+1) == residue
        minimum(K, n, m+1, 'mixed record')
        # (m-1)/n < c <= m/n gives the ceiling below the first exception
        # whenever both endpoints round to the same slot count.
        short = n//13
        cap = -(-(m-1)*short//n)
        if cap != -(-m*short//n):
            short = n//31
            cap = -(-(m-1)*short//n)
        assert short > 0 and cap == -(-m*short//n)
        minimum(K, short, cap, 'mixed before record')
        print('PASS mixed record and smaller length', K, digits, 'digits', flush=True)


def main():
    if not __debug__:
        raise SystemExit('Keep assertions enabled.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--stress', action='store_true', help='larger grids and integer cases')
    parser.add_argument('--records', action='store_true', help='include the four full mixed records')
    args = parser.parse_args()
    inputs()
    root_cases(args.stress)
    for check in (narrow, wide, bounds, angular, isolated, eleven, mixed):
        check(args.stress)
        print('PASS', check.__name__, flush=True)
    high_precision(args.stress, args.records)
    if args.records:
        records()
    for key in sorted(COUNTS):
        print(key, COUNTS[key])
    print('PASS total API checks', sum(COUNTS.values()))


if __name__ == '__main__':
    main()
