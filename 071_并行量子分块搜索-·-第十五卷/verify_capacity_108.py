"""Critical two-round potentials for K=79 and 108, including nonconcentrated sectors.

Run python -B verify_capacity_108.py. The two local modules require only the
standard library. All checks use rational / outward-rounded interval bounds.
"""
from fractions import Fraction as Q
from verify_wide import I, AD, U, box, dot, inverse
from verify_capacity_two import model


def compression(K, L, rho, Z, mu):
    """Sufficient conditions in capacity-108.md, section 3. L=floor(rho)."""
    assert 1 <= L < K and L*U < rho.lo <= rho.hi < (L+1)*U
    assert mu.lo > 0 and (Z-mu).lo > 0
    a = (Z-mu)*(Z+1)
    D = Z+1-mu
    assert (a-6*mu).lo > 0
    p = 1-2*rho/K
    B = 4*mu*rho/(K*a)
    l = (p-B)/(1+Z/K+(Z+1)*B)
    h = (p+B)/(1+Z/K)
    assert 0 < l.lo and l.hi < h.lo and h.hi < U

    def bound(g):
        return (Z-mu-mu*(Z+1)*g*g).absmax()

    assert (l*(a-mu)).lo > max(bound(l), bound(box(1)))
    q = max(bound(l), bound(h))
    q = I(q, q)
    m = 96*D*mu*(l*(a*a-6*a*mu)-2*q*a)/((a+mu)*(a+mu)*(a+mu)*(a+mu))
    M = 96*D*mu*(h*(a*a+mu*mu)+2*q*a)/(a*a*a*a)
    C = 8*mu*(3*D*a+h*(a+Z+1)*a)/(a*a*a)
    margin = m/2-M/(2*L)-2*C*C/(1+K/Z)
    assert margin.lo > 0
    return l, h, m, M, C, margin


def sector(K, terms, Z, mu):
    """terms gives pairs of (fraction of block, multiplicity)."""
    assert sum(c for _, c in terms) == K
    D = Z+1-mu
    F = G = H = 0
    for x, count in terms:
        t = 1-2*x
        d = 1-t*t
        w = Q(count, K)/(Z*D-mu*d)
        F += w*(D-d)
        G += w*(D+mu*d)
        H += w*t*D
    g = H/(G+Q(1, K))
    return F-H*g, g, G+Q(1, K)


def system(K, L, X):
    z = model(K, L, *X, True)
    return [z['gap'], z['eq']]


def jacobian(K, L, X):
    V = [AD(x, [box(int(i == j)) for j in range(2)]) for i, x in enumerate(X)]
    return [u.d for u in system(K, L, V)]


def exact_center(u):
    t = (u.lo+u.hi)//2
    return I(t, t)


def contract(K, L, X, radius):
    """Prove existence and uniqueness for the closed square, in sup norm."""
    box_X = [u+I(-radius, radius) for u in X]
    M = inverse(jacobian(K, L, X))
    J = jacobian(K, L, box_X)
    F = system(K, L, X)
    for i, row in enumerate(M):
        assert 100*dot(row, F).absmax() < radius
        assert 100*sum((int(i == j)-dot(row, col)).absmax()
                       for j, col in enumerate(zip(*J))) < U
    return box_X


def isolate(K):
    L, rho0, y0 = {
        79: (10, '10.0433466051', '.1651132824'),
        108: (14, '14.0228843516', '.1413878096'),
    }[K]
    X = [box(Q(rho0)), box(Q(y0))]
    outer = contract(K, L, X, U//10**8)
    for _ in range(4):
        M = inverse(jacobian(K, L, X))
        F = system(K, L, X)
        X = [exact_center(t-dot(row, F)) for t, row in zip(X, M)]
    inner = contract(K, L, X, U//10**80)
    assert all(a.lo < b.lo <= b.hi < a.hi for a, b in zip(outer, inner))
    return L, inner[0], inner[1]


def truncated(x, digits=20):
    unit = U//10**digits
    assert x.lo >= 0 and x.lo//unit == x.hi//unit
    s = str(x.lo//unit).zfill(digits+1)
    return s[:-digits]+'.'+s[-digits:]


def check(K):
    L, rho, y = isolate(K)
    z = model(K, L, rho, y, True)
    p, R, P, b, x, o, i = [z[n] for n in 'p r P b x o i'.split()]
    assert min(p.lo, R.lo, P.lo, b.lo, x.lo, o.lo, y.lo) > 0
    assert i.lo <= U <= i.hi and R.hi < U
    Z = o/y
    mu = Z*x
    nu = (Z*p+p*K*P+(1-p*p)*R*o)/p
    assert (nu*p-mu).lo > 0 and nu.lo > 0
    bounds = compression(K, L, rho, Z, mu)
    assert (bounds[-1]-Q(1, 40)).lo > 0
    E = [(1, L), (rho-L, 1), (0, K-L-1)]
    phi, gamma, _ = sector(K, E, Z, mu)
    # The kernel identity is proved in the notes. Check numerical consistency.
    for u in (1-nu*phi, nu*p*p+mu*(1-p*p)*R-Z-1, nu*p*gamma-K*P):
        assert u.lo <= 0 <= u.hi
    for j in range(L+1, K+1):
        alt, g, w = sector(K, [(rho/j, j), (0, K-j)], Z, mu)
        diff = (phi-alt)*10**6
        assert (diff-Q(47, 100)).lo > 0
        if j == L+1:
            smallest = diff
            frozen = (w*(g-gamma)*(g-gamma))*10**6-diff
            assert frozen.lo > 0
        else:
            assert diff.lo > smallest.hi
    print('K =', K, 'rho =', truncated(rho, 55), 'y =', truncated(y, 35))
    print('Z, mu, nu:', *(truncated(v) for v in (Z, mu, nu)))
    print('l, h, m, M, C, margin:', *(truncated(v, 10) for v in bounds))
    print('10^6 times (smallest Phi gap, gain with frozen g):',
          truncated(smallest, 14), truncated(frozen, 14))
    print('PASS:', K-L, 'equal allocations, unique concentrated maximizer')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    for case in (79, 108):
        check(case)
