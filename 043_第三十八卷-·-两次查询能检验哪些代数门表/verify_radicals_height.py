"""Exact checks for capacity-abstain-height.md. Python 3.11+, standard library.

Use alongside abstain.py, abstain_decide.py and exact.py. Counting is by
projective preimage, except when the physical arc is used. The 27-address
example includes rigorous enclosures of all factors of the leading term.
"""
from fractions import Fraction as Q
from math import comb, gcd, isqrt, lcm, prod

from abstain import route, saturated, turn
from abstain_decide import knots, piece


# Binary forms in increasing powers of the first variable. Keep all zeros
# at either end so the homogeneous degree never depends on the chosen chart.
def add(a, b, scale=1):
    assert len(a) == len(b)
    return [x+scale*y for x, y in zip(a, b)]


def scale(a, s):
    return [s*x for x in a]


def mul(a, b):
    out = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return out


def sq(a):
    return mul(a, a)


def evaluate(a, s, t=1):
    return sum(c*s**j*t**(len(a)-1-j) for j, c in enumerate(a))


def resultant(f, g):
    # Absolute determinant of the homogeneous Sylvester matrix.
    n = len(f)-1
    assert len(g) == n+1
    mat = [[0]*i+h+[0]*(n-1-i) for h in (f, g) for i in range(n)]
    prev = 1
    for j in range(len(mat)-1):
        k = next(i for i in range(j, len(mat)) if mat[i][j])
        mat[k], mat[j] = mat[j], mat[k]
        pivot = mat[j][j]
        for i in range(j+1, len(mat)):
            for k in range(j+1, len(mat)):
                value = mat[i][k]*pivot-mat[i][j]*mat[j][k]
                mat[i][k], rem = divmod(value, prev)
                assert rem == 0
        prev = pivot
    return abs(mat[-1][-1])


def primitive_pair(f, g):
    den = lcm(*(x.denominator for x in f+g))
    nums = [int(den*x) for x in f+g]
    common = gcd(*nums)
    out = [v//common for v in nums]
    return out[:len(f)], out[len(f):]


def test_conic(K, b, T, x, alg):
    m, h, N = K*(b-1), K-1, K*b
    H, q = m+1, (m+1)*h
    j, n = alg.global_steps, alg.local_steps
    pg, sg = turn(N, j)
    t = pg-sg
    D0 = H-m*t*t
    U0, V0 = pg+m*sg, sg
    assert U0*U0+q*V0*V0 == D0 > 0
    for kappa in (-1, 1):
        g = 2*(pg+(m+h*kappa)*sg)/N
        edge1, edge2 = pg-g-m*(g-sg), sg-kappa*g
        assert edge1**2+q*edge2**2 == D0
    co, si = turn(b, n)
    r, l = (1-co)/K, (b-1)*si
    L0, L1, C0, C1 = 1+l-r, l-r, h*r, h*r-1
    det = L0*C1-L1*C0
    assert det < 0
    u, _, w, _, poly = piece(K, b, T, x)
    a, d2, c = poly
    d = d2/2
    assert a > 0 and c > 0 and a*c > d*d and u*u > a and u > 0
    assert (n > 0 and w > 0 and d > 0) or (n == w == d == 0)
    U = [U0, -2*q*V0, -q*U0]
    V = [V0, 2*U0, -q*V0]
    Y = [D0/H, 0, D0*q/H]
    X = scale(add(scale(V, h*L0), U, -C0), 1/det)
    Z = scale(add(scale(U, C1), V, -h*L1), 1/det)
    assert add(scale(Z, L0), X, L1) == U
    assert add(scale(Z, C0), X, C1) == scale(V, h)
    assert sq(Y) == add(add(scale(sq(Z), a), mul(X, Z), 2*d), sq(X), c)
    P = add(add(scale(Y, u), Z, -a), X, -d)
    S = add(add(scale(Y, w), Z, d), X, c)
    f, g = primitive_pair(mul(add(sq(Z), sq(X), -1), sq(P)), sq(mul(Z, Y)))
    M = resultant(f, g)
    assert len(f) == len(g) == 9 and M
    for i, k in ((1, 0), (0, 1), (2, 3), (-3, 2), (5, 6)):
        F, G = evaluate(f, i, k), evaluate(g, i, k)
        assert M % gcd(F, G) == 0
        z0, y0 = evaluate(Z, i, k), evaluate(Y, i, k)
        if z0 == 0:
            assert F and not G
            continue
        xx, y = evaluate(X, i, k)/z0, y0/z0
        p, s = evaluate(P, i, k)/y0, evaluate(S, i, k)/y0
        assert p == u-(a+d*xx)/y and s == w+(d+c*xx)/y
        R, E = (1-xx**2)*p*p, Q(h, K)*(xx*p-s)**2
        assert R == Q(F, G)
        if n == 0:
            assert R == (a+c-y*y)*(u-a/y)**2/c
            assert E == h*(y*y-a)*(u-(a+c)/y)**2/(K*c)
            assert R+K*E/h == u*u+2*a+c-2*u*y-a*(a+c)/(y*y)
    return n


def conics():
    cases = [(3, 9, 3), (4, 8, 3), (6, 9, 3), (12, 10, 3),
             (378, 11, 3), (379, 12, 3), (3, 19508, 3),
             (3, 30, 4), (4, 40, 6), (3, 200, 10), (3, 200, 13),
             (9, 50, 10), (30, 100, 17), (3, 1000, 22)]
    cases.extend((K, b, 2) for K in range(3, 9) for b in range(3, 15))
    counts = [0, 0]
    for K, b, T in cases:
        if saturated(K, b, T):
            continue
        cuts = knots(K, b, T)
        for left, right in zip(cuts, cuts[1:]):
            x = (left+1023*right)/1024
            alg = route(K, b, T, x)
            if alg.kappa is None or (alg.p*x-alg.s).sign() <= 0:
                continue
            assert (1-alg.kappa*alg.kappa).sign() == 1
            n = test_conic(K, b, T, x, alg)
            counts[int(n > 0)] += 1
    assert counts[0] and counts[1] == 29
    print("Rational parametrization checks: n=0 and n>=1", counts)


def substitute(form, r, p):
    # The affine polynomial form(r+p*z, 1) in ascending powers of z.
    return [p**i*sum(c*comb(j, i)*r**(j-i)
                     for j, c in enumerate(form) if j >= i)
            for i in range(len(form))]


def local_counts(f, g, p, e):
    """Count projective common zeros modulo every p**j, j<=e.

    At depth a we have fixed a digits of the coordinate. t powers of p
    have already been divided out. An additional common factor p detects
    p**(t+1-a) solutions modulo p**(t+1) in this cylinder.
    """
    counts = [0]*(e+1)

    def node(F, G, t, a):
        while t < e and not any(z % p for z in F+G):
            t += 1
            assert t >= a
            counts[t] += p**(t-a)
            F = [z//p for z in F]
            G = [z//p for z in G]
        if t == e:
            return
        for r in range(p):
            if evaluate(F, r) % p == evaluate(G, r) % p == 0:
                node(substitute(F, r, p), substitute(G, r, p), t, a+1)

    for F, G, chart in ((f, g, range(p)), (f[::-1], g[::-1], (0,))):
        for r in chart:
            if evaluate(F, r) % p == evaluate(G, r) % p == 0:
                node(substitute(F, r, p), substitute(G, r, p), 0, 1)
    for j in range(1, e+1):
        assert 0 <= counts[j] <= (p+1)*p**(j-1)
        if j > 1:
            assert counts[j] <= p*counts[j-1]
        if p**j <= 12000:
            mod = p**j
            direct = sum(evaluate(f, t) % mod == evaluate(g, t) % mod == 0
                         for t in range(mod))
            direct += sum(evaluate(f, 1, t) % mod == evaluate(g, 1, t) % mod == 0
                          for t in range(0, mod, p))
            assert counts[j] == direct
    while counts and counts[-1] == 0:
        counts.pop()
    return counts[1:]


def local_factor(p, hits):
    den = 10**24
    lo = hi = prev_l = prev_h = Q(1)
    for j, count in enumerate(hits, 1):
        root = isqrt(isqrt(p**j*den**4))
        l, h = Q(root, den), Q(root+1, den)
        ratio = Q(count, p**(j-1)*(p+1))
        lo += ratio*(l-prev_h)
        hi += ratio*(h-prev_l)
        prev_l, prev_h = l, h
    return lo, hi


def local_product(f, g):
    # prime, valuation of resultant, last nonzero index, last multiplicity
    data = [(2, 92, 4, 8), (3, 76, 24, 6561), (5, 16, 8, 50),
            (7, 4, 2, 7), (19, 24, 6, 130321), (23, 48, 8, 444107667),
            (59, 2, 1, 1), (71, 4, 2, 71), (97, 24, 6, 88529281),
            (211, 2, 1, 1)]
    M = resultant(f, g)
    assert prod(p**e for p, e, _, _ in data) == M
    a = b = Q(1)
    for p, e, last, count in data:
        assert p >= 2 and all(p % n for n in range(2, isqrt(p)+1))
        hits = local_counts(f, g, p, e)
        assert len(hits) == last and hits[-1] == count
        l, h = local_factor(p, hits)
        a *= l
        b *= h
    assert Q("227.13997989197476855") < a <= b < Q("227.13997989197476856")
    return a, b


def zero(poly, a, b):
    assert evaluate(poly, a) < 0 < evaluate(poly, b)
    for _ in range(90):
        m = (a+b)/2
        if evaluate(poly, m) < 0:
            a = m
        else:
            b = m
    return a, b


def area(X, Z, Y, P, S):
    f = add(mul(X, P), mul(Z, S), -1)
    g = add(X, Z, -1)
    l, u = Q(82, 100), Q(84, 100)
    assert 0 < evaluate(Z, u) < evaluate(Z, l)
    assert 0 < evaluate(Y, l) < evaluate(Y, u)
    assert 0 < evaluate(X, l) < evaluate(X, u)
    assert X[1] > 0 and Z[1] == 0 and Z[2] < 0 and Y[1]+2*Y[2]*l > 0
    assert evaluate(X, Q(828, 1000))/evaluate(Z, Q(828, 1000)) > Q(19, 20)
    assert 7*4350**2 < 8*evaluate(Z, u)*evaluate(Y, l)
    assert 8*evaluate(Z, l)*evaluate(Y, u) < 9*4350**2
    a1, a2 = zero(f, Q(828, 1000), Q(829, 1000))
    b1, b2 = zero(g, Q(837, 1000), Q(838, 1000))
    eps = Q(1, 8)
    center = 4350**2
    diff = mul(Z, Y)
    diff[0] -= center

    def partial(a, b):
        total = Q(0)
        poly = [1]
        for k in range(19):
            integ = sum(Q(z, j+1)*(b**(j+1)-a**(j+1))
                        for j, z in enumerate(poly))
            total += Q((-1)**k*comb(2*k, k), (4*center)**k)*integ
            poly = mul(poly, diff)
        err = (b-a)*eps**19/(1-eps)
        return (total-err)/4350, (total+err)/4350

    lo, hi = partial(a2, b1)[0], partial(a1, b2)[1]
    assert Q("2.1537538622594866e-6") < lo <= hi < Q("2.1537538622594867e-6")
    return lo, hi


def pi_bounds():
    def atan_inverse(x):
        v = sum(Q((-1)**k, (2*k+1)*x**(2*k+1)) for k in range(24))
        return v, v+Q(1, 49*x**49)
    a, b = atan_inverse(5)
    c, d = atan_inverse(239)
    return 16*a-4*d, 16*b-4*c


def example():
    X = [-2944, 7372, 0]
    Z = [5819, 0, -3686]
    Y = [5819, -2944, 3686]
    P, S = [2645, -2944, 3686], [0, 3174, 0]
    assert scale(sq(Y), 3686) == add(add(scale(sq(Z), 3686), mul(Z, X), 2944),
                                     sq(X), 5819)
    assert scale(P, 6075) == add(add(scale(Y, 4232), Z, -1843), X, -736)
    assert scale(S, 12150) == add(add(scale(Y, 1472), Z, 1472), X, 5819)
    f = mul(add(sq(Z), sq(X), -1), sq(P))
    g = sq(mul(Z, Y))
    assert gcd(*f, *g) == 1
    v, w = evaluate(f, 5, 6), evaluate(g, 5, 6)
    assert gcd(v, w) == 784
    assert Q(v, w) == Q(6278934802440625, 799043474391628489)
    a, b = area(X, Z, Y, P, S)
    l, h = local_product(f, g)
    p, q = pi_bounds()
    lower, upper = 3*a*l/(q*q), 3*b*h/(p*p)
    assert Q("0.0001487000661075798") < lower <= upper < Q("0.0001487000661075799")
    print("27-address example | 10 local factors | area and product enclosed.")
    print("0.0001487000661075798 < C < 0.0001487000661075799")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    conics()
    example()
    print("PASS: exact conic, height and counting-constant checks.")
