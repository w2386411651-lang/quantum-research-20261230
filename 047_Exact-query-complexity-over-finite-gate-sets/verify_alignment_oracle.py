"""Small exact examples for capacity-alignment-oracle.md. Python 3.10+.
No input or third-party libraries. This does not construct the infinite oracle.
"""
from fractions import Fraction
from itertools import combinations, product
from math import comb


def factors(n):
    p = 2
    while p <= n:
        a = 0
        while n % p == 0:
            a += 1
            n //= p
        if a:
            yield p, a
        p += 1


def degree(b, k):
    def local(p, a):
        v, t = 0, b
        while t % p == 0:
            t //= p
            v += 1
        return p ** max(0, v - a + 1)
    return min(local(p, a) for p, a in factors(k))


def clocks():
    # Start from a single fresh length and keep all earlier lengths frozen.
    # k=0 denotes an NP task; the remaining clocks are for modular tasks.
    frozen = 0
    stages = []
    for m, k, c, e in [(2, 8, 2, 1), (6, 12, 1, 2), (3, 0, 3, 1),
                        (12, 72, 2, 1), (6, 12, 1, 2)]:
        for n in range(1, 401):
            b, time = m**n, c * (n+1)**e
            length = m+n+2+(2*b-1).bit_length()
            cap = degree(b, k) if k else b
            if length > frozen and time < cap:
                break
        else:
            raise AssertionError("test schedule too short")
        assert cap <= b and (k == 0 or all(m % p == 0 for p, _ in factors(k)))
        frozen = max(time, length)
        stages.append((n, time, frozen))
    print("Fresh stages (n, clock, frozen length):", stages)


def layers():
    for k in range(2, 49):
        for b in range(1, 65):
            r = degree(b, k)
            # One extension set of b+r-1 positions works simultaneously
            # modulo all prime-power factors, including repeated primes.
            assert 1 <= r <= b
            for d in range(r):
                assert comb(b+r-1-d, b-d) % k == int(d == 0)
            for s in (0, 1, 5):
                first = next(d for d in range(1, b+1)
                             if (comb(s+b, d)-comb(s, d)) % k)
                assert first == r
    # Count directly for all monomials after fixing s ones and a trailing zero.
    for s, b, k in [(2, 6, 6), (1, 8, 4), (1, 12, 12), (0, 5, 5)]:
        r = degree(b, k)
        base = (1 << s)-1
        n = s+b+r
        ys = [base + sum(1 << i for i in ext)
              for ext in combinations(range(s, n-1), b)]
        for d in range(r):
            for support in combinations(range(n), d):
                u = sum(1 << i for i in support)
                assert sum(x & u == u for x in ys) % k == int(base & u == u)
    print("Two-layer identities: 3008 parameter pairs and 4 full monomial examples.")


def counts():
    # Check fixed-width block addresses (including the power-of-two endpoint).
    seen = set()
    for m in range(2, 9):
        for n in range(1, 4):
            b = m**n
            prefix = "1"*m+"0"+"1"*n+"0"
            ell = (2*b-1).bit_length()
            for i in range(2*b):
                z = prefix + format(i, f"0{ell}b")
                assert len(z) == m+n+2+ell and z not in seen
                seen.add(z)
            for k in range(2, 33):
                extra = (-b) % k
                assert (b+extra) % k == 0
                if any(m % p for p, _ in factors(k)):
                    assert extra % k != 0
                elif n >= max(a for _, a in factors(k)):
                    assert extra == 0
    print("Block addresses:", len(seen), "modular counting examples:", 7*3*31)


def pairs():
    # Eq. (2), F_9 = F_3[i]. Two uses of V = [[1+i,1-i],[1-i,1+i]]/2
    # separated by a phase oracle. First measure a fresh uniform 4-state
    # register, applying a global i^record so different records must not mix.
    def mul(a, b):
        x, y = a
        u, v = b
        return ((x*u-y*v) % 3, (x*v+y*u) % 3)

    def conj(a):
        return a[0], (-a[1]) % 3

    for signs in product((1, -1), repeat=2):
        for out in (0, 1):
            terms = []
            for phase in [(1, 0), (0, 1), (-1, 0), (0, -1)]:
                paths = []
                for j in (0, 1):
                    a = mul((1, (-1)**j), (1, (-1)**(out+j)))
                    # Three factors of 1/2, including the measured register.
                    paths.append(mul(mul(a, phase), (signs[j]*pow(8, -1, 3), 0)))
                terms.extend(mul(x, conj(y)) for x, y in product(paths, repeat=2))
            assert sum(v for _, v in terms) % 3 == 0
            assert sum(u for u, _ in terms) % 3 == int(out == (signs[0] == signs[1]))
    print("Ordered path pairs over F_9: 4 inputs and both outputs.")


def dilution():
    tested = 0
    for b in range(2, 7):
        N, M = 2*b, 1
        while M < N:
            M *= 4
        assert M < 4*N
        for ones in [()] + list(combinations(range(N), b)):
            x = [int(i in ones) for i in range(N)]
            # Conditional projection followed by inverse preparation, and
            # uniform ordered pairs, including invalid/repeated samples.
            p0 = Fraction(sum(1-2*t for t in x)**2, M*M)
            p1 = Fraction(sum(i < N and j < N and x[i] != x[j]
                              for i, j in product(range(M), repeat=2)), M*M)
            assert p0 == (0 if ones else Fraction(N*N, M*M))
            assert p1 == (Fraction(N*N, 2*M*M) if ones else 0)
            success = (p0+p1)/2
            assert success > Fraction(1, 64) and (1-success)**64 < Fraction(1, 2)
            tested += 1
    print("Dilution: all", tested, "promised examples, N=4,6,8,10,12.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable all assertions.")
    clocks()
    layers()
    counts()
    pairs()
    dilution()
    print("PASS: finite oracle checks.")
