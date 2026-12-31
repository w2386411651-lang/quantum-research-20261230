"""Primitive norm and odd denominator witnesses, using only Python's standard library.

Run with no options for the checks. For custom data:
  python verify_rotation_norm.py --input data.json [--divisor 13]
The JSON keys are "matrices" (one rational multiplication matrix per
generator) and "one" (column coordinates of 1). Use integers or rational
strings, never floating point. Matrices act on columns.
"""
import argparse
from fractions import Fraction
from itertools import permutations
import json
from math import comb, gcd, lcm


def require(test, message):
    if not test:
        raise ValueError(message)


def rational(x):
    require(type(x) in (str, int, Fraction), 'coordinates must be exact rational numbers')
    return Fraction(x)


def eye(n, c=1):
    return [[c if i == j else 0 for j in range(n)] for i in range(n)]


def mul(A, B):
    cols = list(zip(*B))
    return [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in A]


def plus(A, B, c=1):
    return [[a+c*b for a, b in zip(x, y)] for x, y in zip(A, B)]


def checked_data(matrices, one):
    u = [rational(x) for x in one]
    n = len(u)
    require(n > 0 and any(u), 'one must be a nonzero vector')
    T = [[[rational(x) for x in row] for row in A] for A in matrices]
    for i, A in enumerate(T):
        require(len(A) == n and all(len(row) == n for row in A),
                'all multiplication matrices must be square of the indicated size')
        for B in T[:i]:
            require(mul(A, B) == mul(B, A), 'the matrices must commute')
    return T, u


def bump(e, i):
    return e[:i]+(e[i]+1,)+e[i+1:]


def primitive(P):
    c = lcm(*(x.denominator for x in P.values()))
    out = {e: int(c*x) for e, x in P.items() if x}
    require(gcd(*out.values()) == 1, 'unexpected common content')
    return out


def norm(T, n):
    """Return the sparse primitive determinant of I + sum(Z_i T_i)."""
    r = len(T)
    zero = (0,)*r
    H = lcm(*(x.denominator for A in T for row in A for x in row))
    W = [[[int(x*H) for x in row] for row in A] for A in T]
    P, prev = {zero: Fraction(1)}, {zero: eye(n)}
    for k in range(1, n+1):
        # prev contains the homogeneous part of degree k-1 of adj(I+sum Z_i W_i).
        B = {}
        for e, A in prev.items():
            for i, U in enumerate(W):
                f = bump(e, i)
                term = mul(U, A)
                B[f] = plus(B[f], term) if f in B else term
        prev = {}
        for f, A in B.items():
            v, rem = divmod(sum(A[i][i] for i in range(n)), k)
            require(rem == 0, 'nonintegral determinant coefficient before rescaling')
            if v:
                P[f] = Fraction(v, H**k)
            M = plus(eye(n, v), A, -1)
            if any(any(row) for row in M):
                prev[f] = M
        if not prev:
            break
    require(not prev, 'the degree-n adjugate coefficient did not vanish')
    return primitive(P)


def odd_part(g):
    return g // (g & -g)


def bezout(a, b):
    x, y, z, w = 1, 0, 0, 1
    while b:
        k = a // b
        a, b = b, a-k*b
        x, z, y, w = z, x-k*z, w, y-k*w
    if a < 0:
        return -a, -x, -y
    return a, x, y


def multinomial(e):
    size, c = 0, 1
    for i in e:
        c *= comb(size+i, i)
        size += i
    return c


def reciprocal(P, n, m):
    """Integral polynomial for 1/m when m divides every coefficient below n."""
    require(type(m) is int and m > 1, 'a divisor must be an integer greater than one')
    low = [(e, x) for e, x in P.items() if sum(e) < n]
    require(all(x % m == 0 for _, x in low), 'divisor does not divide the low coefficients')
    # g = const*m + sum scale[e] P[e] with |e|=n.
    g, const, scale = m, 1, {}
    for e, x in P.items():
        if sum(e) < n:
            continue
        new_g, a, b = bezout(g, x)
        if new_g == g:
            continue
        const *= a
        scale = {f: a*v for f, v in scale.items()}
        scale[e] = b
        g = new_g
        if g == 1:
            break
    require(g == 1 and const*m + sum(v*P[e] for e, v in scale.items()) == 1,
            'Bezout check failed')
    W = {(0,)*len(next(iter(P))): const}
    for e, u in scale.items():
        for f, c in low:
            delta = tuple(a-b for a, b in zip(e, f))
            if min(delta, default=0) < 0:
                continue
            sign = 1 if sum(delta) % 2 else -1
            W[delta] = W.get(delta, 0) + sign*u*(c//m)*multinomial(delta)
    return {e: c for e, c in W.items() if c}


def check_reciprocal(T, u, W, m):
    n = len(u)
    Z = eye(n, 0)
    for e, c in W.items():
        require(type(c) is int and len(e) == len(T), 'invalid witness')
        B = eye(n, c)
        for U, k in zip(T, e):
            for _ in range(k):
                B = mul(U, B)
        Z = plus(Z, B)
    require(mul(Z, [[x] for x in u]) == [[x/m] for x in u], 'witness failed on 1')
    require(Z == eye(n, Fraction(1, m)), 'witness failed on full multiplication matrices')


def analyze(matrices, one, divisor=None):
    """Norm P, gcd g below top degree, odd part b, chosen divisor m and witness."""
    T, u = checked_data(matrices, one)
    n = len(u)
    P = norm(T, n)
    g = gcd(*(x for e, x in P.items() if sum(e) < n))
    b = odd_part(g)
    m = divisor if divisor is not None else b
    if divisor is not None:
        require(type(m) is int and m > 1 and b % m == 0,
                'the requested divisor must divide the odd part of the gcd')
    W = None
    if m != 1:
        W = reciprocal(P, n, m)
        check_reciprocal(T, u, W, m)
    return dict(norm=P, low_gcd=g, odd=b, divisor=m, witness=W)


def pretty(P, variable):
    result = ''
    for e in sorted(P, key=lambda z: (sum(z), tuple(-x for x in z))):
        c = P[e]
        terms = [variable+str(i+1)+('^'+str(k) if k > 1 else '')
                 for i, k in enumerate(e) if k]
        if not terms or abs(c) != 1:
            terms.insert(0, str(abs(c)))
        sign = (' - ' if c < 0 else ' + ') if result else ('-' if c < 0 else '')
        result += sign + '*'.join(terms)
    return result or '0'


def show(data):
    print('  P =', pretty(data['norm'], 'Z'))
    print('  low gcd =', data['low_gcd'], ' odd part =', data['odd'])
    if data['witness'] is None:
        print('  no new rational denominator')
    else:
        print('  1/'+str(data['divisor']), '=', pretty(data['witness'], 'b'), ' [checked]')


def leibniz(T, n):
    """Independent small-size check, expanding each permutation term."""
    zero = (0,)*len(T)
    P = {}
    for s in permutations(range(n)):
        parity = sum(v > w for i, v in enumerate(s) for w in s[i+1:])
        product = {zero: Fraction((-1)**parity)}
        for i, j in enumerate(s):
            out = dict(product) if i == j else {}
            for e, x in product.items():
                for k, A in enumerate(T):
                    f = bump(e, k)
                    out[f] = out.get(f, 0) + x*A[i][j]
            product = out
        for e, c in product.items():
            P[e] = P.get(e, 0) + c
    return primitive(P)


def family(size, p):
    """Construction for any size>=2 and any odd prime p>=size (primality assumed)."""
    require(type(size) is int and size >= 2 and p >= size and p % 2, 'invalid family parameters')
    M = 3*p+1
    co = [1]
    for j in range(size):
        co = [x-j*M*y for x, y in zip([0]+co, co+[0])]
    co[0] += 2*p
    require(co[0] % 4 == 2 and all(c % 2 == 0 for c in co[:-1]), 'Eisenstein check')
    def f(x):
        return sum(c*x**i for i, c in enumerate(co))
    for j in range(size):
        require(f(j*M-1)*f(j*M+1) < 0 and f(j) % p == 0, 'root check')
    # Companion matrix in the column power basis.
    T = [[int(i == j+1) if j+1 < size else -co[i]
          for j in range(size)] for i in range(size)]
    I = eye(size)
    rest = I
    numerators = []
    for j in range(size-1):
        E, den = I, 1
        for k in range(size):
            if k != j:
                E = mul(E, plus(T, I, -k))
                den *= j-k
        a = pow(den, -1, p)
        E = [[a*x for x in row] for row in E]
        numerators.append(E)
        rest = plus(rest, E, -1)
    numerators.append(rest)
    for j, E in enumerate(numerators):
        for k in range(size):
            require(sum(row[0]*k**i for i, row in enumerate(E)) % p == int(j == k),
                    'bad indicator polynomial')
    return [[[Fraction(x, p) for x in row] for row in E] for E in numerators]


def check_family():
    size, p = 4, 5
    T = family(size, p)
    u = [1]+[0]*(size-1)
    for j in range(1 << size):
        sub = [A for i, A in enumerate(T) if j & (1 << i)]
        test = analyze(sub, u)
        if len(sub) < size:
            require(test['odd'] == 1, 'proper subfamily has a new denominator')
        else:
            require(test['odd'] % p == 0, 'whole family missed 1/p')
            check_reciprocal(T, list(map(Fraction, u)), {tuple(row): 1 for row in eye(size)}, p)
            print('degree', size, 'proper subsets:', j, 'whole family odd gcd:', test['odd'])


def examples():
    def example(name, matrices, one, expected, divisor=None, quiet=False):
        T, u = checked_data(matrices, one)
        result = analyze(T, u, divisor)
        require(result['norm'] == leibniz(T, len(u)), 'independent determinant disagreement')
        require(result['odd'] == expected, 'unexpected odd gcd')
        if not quiet:
            print(name)
            show(result)
        return result

    example('dyadic', [[['3/8']]], [1], 1)
    example('rational 9/25', [[['9/25']]], [1], 25, 5)
    example('two distinct primes', [[['1/9']], [['1/25']]], [1], 225)
    # Column basis (1,sqrt(3)).
    U = [['5/13', '-6/13'], ['-2/13', '5/13']]
    V = [['5/13', '6/13'], ['2/13', '5/13']]
    for i, A in enumerate((U, V)):
        result = example('quadratic root '+str(i+1), [A], [1, 0], 1)
        require(result['norm'] == {(0,): 13, (1,): 10, (2,): 1}, 'wrong single norm')
    result = example('quadratic pair', [U, V], [1, 0], 13)
    require(result['norm'] == {(0, 0): 169, (1, 0): 130, (0, 1): 130,
                               (2, 0): 13, (1, 1): 74, (0, 2): 13}, 'wrong pair norm')
    T, u = checked_data([U, V], [1, 0])
    check_reciprocal(T, u, {(1, 1): 1}, 13)
    print('  shorter witness: 1/13 = b1*b2  [checked]')
    # The two cross entries of the rotation matrices are already in D[t].
    for A, s in zip(T, (1, -1)):
        cross = [[Fraction(x*s, 2) for x in row] for row in plus(eye(2), A, -3)]
        require(mul(cross, cross) == mul(A, plus(eye(2), A, -1)), 'rotation cross term')
        example('full single-rotation generators', [A, cross], [1, 0], 1, quiet=True)
    # Same example in the basis (sqrt(3),1), including a different unit vector.
    new_T = [[row[::-1] for row in A[::-1]] for A in T]
    other = example('permuted basis', new_T, [0, 1], 13, quiet=True)
    require(other == result, 'basis permutation changed the result')
    # theta^3-7 theta-3=0; each pair passes, the triple has an odd denominator.
    C = [[0, 0, 3], [1, 0, 7], [0, 1, 0]]
    I, C2 = eye(3), mul(C, C)
    J = [plus(I, C2, -1), plus(C2, C), plus(C2, C, -1)]
    J = [[[Fraction(x, d) for x in row] for row in A] for A, d in zip(J, (3, 6, 6))]
    for b in range(7):
        example('proper subfamily', [A for i, A in enumerate(J) if b & (1 << i)],
                [1, 0, 0], 1, quiet=True)
    example('cubic triple', J, [1, 0, 0], 3)
    check_reciprocal(J, [Fraction(1), Fraction(0), Fraction(0)],
                     {(1, 0, 0): 1, (0, 1, 0): 1, (0, 0, 1): 1}, 3)
    print('  shorter witness: 1/3 = b1+b2+b3  [checked]')
    # A caution about evaluation on points of a small finite field.
    H = [[0, 0, '1/3'], [1, 0, 0], [0, 1, '-1/3']]
    one = example('formal reduction', [H], [1, 0, 0], 1)
    require(one['norm'] == {(0,): 3, (1,): -1, (3,): 1}, 'wrong cubic norm')
    require(all((x**3-x) % 3 == 0 for x in range(3)), 'unexpected evaluations')
    # Zero generator, larger ambient field and an integral cubic.
    example('zero', [eye(2, 0)], [1, 0], 1, quiet=True)
    example('rational generator in a larger field', [eye(2, Fraction(1, 3))],
            [1, 0], 3, quiet=True)
    example('integral cubic', [[[0, 0, 1], [1, 0, -1], [0, 1, 0]]],
            [1, 0, 0], 1, quiet=True)
    check_family()
    print('All exact checks passed.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', help='JSON file with matrices and one')
    parser.add_argument('--divisor', type=int, help='odd divisor > 1 of the low-degree gcd')
    args = parser.parse_args()
    if args.input:
        with open(args.input, encoding='utf-8-sig') as src:
            obj = json.load(src)
        show(analyze(obj['matrices'], obj['one'], args.divisor))
    elif args.divisor is not None:
        parser.error('--divisor requires --input')
    else:
        examples()


if __name__ == '__main__':
    main()
