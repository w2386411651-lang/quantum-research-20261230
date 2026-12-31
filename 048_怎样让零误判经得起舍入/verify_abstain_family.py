"""Exact three-query bridge thresholds and a nonradical family.

Use Python 3.11+ without -O. All decisions are rational or quadratic.
See capacity-abstain-family.md for proofs, including the degree bounds
that let finitely many differences certify two unbounded integer ranges.
"""
from fractions import Fraction as Q

from abstain import Quad, route, saturated
from abstain_decide import X, Poly, transition, norm, piece, tests
from verify_abstain_degree import check_factors, facts, relation


def cuts(K, b):
    q, h = Q(1, K*b), K-1
    G = 9 - 8*(K+2)*q + 16*K*q*q
    return 2*h*q*G/(3-4*q), 2*h*q*(5-4*K*q), G


def right_branch(K, b, u):
    """Return the refusal probability on the positive part of the bridge."""
    t = u/(1-u)
    f = route(K, b, 3, t)
    assert (f.global_steps, f.local_steps) == (1, 1)
    assert (1-f.kappa*f.kappa).sign() > 0 and (t*f.p-f.s).sign() > 0
    return (1-t*t)*f.p*f.p


def same_quadratic(x, y):
    return x.a == y.a and x.b*y.b >= 0 and x.b*x.b*x.d == y.b*y.b*y.d


def thresholds():
    for b in (2, 6):
        assert 2*cuts(3, b)[0] > 1
    for b, k in enumerate((3, 4, 6, 12, 378), 7):
        assert 2*cuts(k, b)[0] < 1 <= 2*cuts(k+1, b)[0]
    assert 4*Q(1, 12)*(9-Q(8, 12)) < 3
    assert all(saturated(3, b, 3) for b in (7, 8))
    for b in (9, 10):
        lo, hi, _ = cuts(3, b)
        u = Q(99, 200)
        assert lo < u < Q(1, 2) < hi
        assert right_branch(3, b, u).sign() > 0
    x = X
    I, J = 1-8*x+48*x*x, 9-40*x+48*x*x
    a, c = 3*(1-3*x)*(1-4*x), 1-13*x+4*x*x
    assert a*a*I-c*c*J == Poly([0, 76, -584, -3552, 32128, -77312, 61440])
    assert 76*33**4 > 584*33**3 + 3552*33**2 + 77312
    print('Strict beta < 1/2 cutoffs and positive K=3 subintervals PASS.')


def cross_checks():
    """Compare the symbolic formulas to the original route at exact samples."""
    pairs = [(k, b) for k in (3, 4, 5, 6, 7, 12, 13, 378, 379, 1000)
             for b in range(2, 32)] + [(3, 19508)]
    count = 0
    for K, b in pairs:
        h, q = K-1, Q(1, K*b)
        beta, alpha, G = cuts(K, b)
        assert alpha-beta == 2*h*q*(6-4*(K+1)*q)/(3-4*q)
        for u in (Q(0), Q(1, 2)):
            a, c = transition(K, b, 3, 1, u/(1-u))
            assert a*(1-u) == (3-4*q)*(beta-u)
            assert c*(1-u) == (3-4*K*q)*(alpha-u)
        if 2*beta >= 1 or saturated(K, b, 3):
            continue
        count += 1
        f = route(K, b, 3, beta/(1-beta))
        assert (f.p-(1-2*q*G)).sign() == (f.s-2*q*(G-2)).sign() == 0
        assert (beta*(f.p+f.s)-f.s).sign() == (-1 if K == 3 else 1)
        if 2*alpha <= 1:
            f = route(K, b, 3, alpha/(1-alpha))
            assert (f.p+f.s-1).sign() == (f.s-2*q*(3-4*K*q)**2).sign() == 0
        if K == 3 and b >= 11:
            u = 16*q
            p, _, _, _ = special(q)
            assert beta < u < min(alpha, Q(1, 2))
            assert same_quadratic(p, route(3, b, 3, u/(1-u)).p)
            assert right_branch(3, b, u).sign() > 0
        elif K >= 4:
            u = beta
        else:
            u = Q(99, 200)
        assert right_branch(K, b, (u+min(alpha, Q(1, 2)))/2).sign() > 0
    print('Route cross-checks:', len(pairs), 'pairs,', count, 'open bridges.')


def target(K, b):
    h, N = K-1, K*b
    return 100*(N**3-36*N**2+(420-4*h-81*h*(h-1))*N)+783


def polynomials(K, b):
    h, N = K-1, K*b
    G = 9*N*N-8*(K+2)*N+16*K
    A, D = 2*h*(5*N-4*K), N*N
    B, C = 2*h*G, N*N*(3*N-4)
    T = target(K, b)
    U = (D-A)**2*T*N**3-100*(D-2*A)*D*(N**3-2*(3*N-4*K)**2)**2
    V = 100*(C-2*B)*C*(N**3-2*G)**2-(C-B)**2*T*N**3
    return U, V


def differences(rows):
    while rows:
        yield rows[0]
        rows = [[a-b for a,b in zip(x,y)] for x,y in zip(rows[1:],rows)]


def special(q):
    """p at u=16q for K=3, and the two sign tests in section 5."""
    I, J = 1-8*q+48*q*q, 9-40*q+48*q*q
    A, B = (1-3*q)*(1-4*q)**2, q*(3-40*q+80*q*q)
    R = 1-36*q+250*q*q+Q(783, 100)*q**3
    L = 100*(1-32*q)*(A*A*I+B*B*J)-100*R*(1-16*q)**2*(1-2*q)**2*I
    D = 40000*(1-32*q)**2*A*A*B*B*I*J
    return (A-B*Quad(Q(0), Q(1), J/I))/(1-2*q), R, L, L*L-D


def rational_family():
    assert Q(target(3,9), 100*27**3) == Q(1, 100)
    for i, k in ((0, 3), (1, 4)):
        grid = [[polynomials(K, b)[i] for b in range(30, 43)] for K in range(k, k+13)]
        coeff = list(differences(list(zip(*differences(grid)))))
        assert len(coeff) == 13 and all(len(row) == 13 for row in coeff)
        assert coeff[0][0] > 0 and min(map(min, coeff)) >= 0
        positive = sum(a > 0 for row in coeff for a in row)
        print('UV'[i], 'constant', coeff[0][0], 'positive differences', positive)
    for i, d in enumerate((9, 18)):
        rows = [[special(Q(1, N))[2+i]*N**d] for N in range(90, 91+d)]
        coeff = [row[0] for row in differences(rows)]
        assert len(coeff) == d+1 and all(x.denominator == 1 for x in coeff)
        assert coeff[0] > 0 and min(coeff) >= 0
        print('K=3 degree bound', d, 'constant', coeff[0],
              'positive differences', sum(x > 0 for x in coeff))
    for K, b in ((3, 30), (4, 30), (3, 19508)):
        N = K*b
        R = Q(target(K,b), 100*N**3)
        beta, alpha, _ = cuts(K,b)
        u = Q(16,N) if K == 3 else beta
        lower = route(K, b, 3, alpha/(1-alpha)).p
        upper = route(K, b, 3, u/(1-u)).p
        assert ((1-2*alpha)*lower*lower/(1-alpha)**2-R).sign() < 0
        assert ((1-2*u)*upper*upper/(1-u)**2-R).sign() > 0


def rank_mod(columns, p):
    basis = {}
    for v in columns:
        a = [int(x.numerator)*pow(x.denominator, -1, p) % p for x in v]
        for k in range(len(a)-1, -1, -1):
            if not a[k]:
                continue
            if k not in basis:
                basis[k] = a[:k+1]
                break
            z = a[k]*pow(basis[k][k], -1, p)
            for j in range(k+1):
                a[j] = (a[j]-z*basis[k][j]) % p
    return len(basis)


def congruence():
    K, b, R, t = 3, 9, Q(1, 100), Q(9, 10)
    u, v, w, z, W = piece(K, b, 3, t)
    W2, _, refusal, _ = tests(K, b, 3, R, Q(0), t)
    assert W == W2
    A, B = refusal
    F = norm(refusal, W)
    assert len(F) == 9
    Z = X*(A*u-B*v)-(A*w-B*z)
    P, L = Z*Z*(K-1), A*A*K
    columns = []
    for j in range(9):
        y = Poly(1)
        for i in range(8):
            y = (y*(P if i<j else L)).divrem(F)[1]
        columns.append(y)
    Y = relation(F.monic(), P, L)
    assert len(Y) == 9 and not sum((y*c for y,c in zip(Y, columns)), Poly())
    assert set(facts[0]) == {17, 31, 37} and 17*31*37 == 19499
    for p, record in facts[0].items():
        assert (2*100*K*b*27*25*(K-1)) % p
        assert all(x.denominator % p for f in (W, A, B, F, P, L) for x in f)
        a = F[-1].numerator*pow(F[-1].denominator, -1, p) % p
        assert a and rank_mod(columns[:8], p) == 8
        check_factors(Y, p, record)
        deg = sorted(len(v)-1 for v in record[1])
        assert deg == {37:[8], 17:[1,7], 31:[1,2,5]}[p]
        print('mod', p, 'leading coefficient of F', a, 'rank 8, degrees', deg)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O so that all assertions are checked.')
    thresholds()
    cross_checks()
    rational_family()
    congruence()
    print('PASS: three-query bridge, integer ranges, refusal, S8 transfer.')
