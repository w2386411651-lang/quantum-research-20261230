"""Exact checks of the long-prefix change of variables, Python standard library."""
from fractions import Fraction as Q
from itertools import product

f = Q(1, 12)
rho = 1 + f
counts = (1024, 10007, 10**8 + 39, 10**30 + 17)


def linear(*terms):
    return tuple(sum(c * a for (c, _), a in zip(terms, row))
                 for row in zip(*(x for _, x in terms)))


def solve(op, rhs):
    """Solve a small rational system by columns of the original operator."""
    n = len(rhs)
    columns = [op(tuple(Q(i == j) for i in range(n))) for j in range(n)]
    m = [list(row) for row in zip(*columns, rhs)]
    for i in range(n):
        j = next(j for j in range(i, n) if m[j][i])
        m[i], m[j] = m[j], m[i]
        m[i] = [a / m[i][i] for a in m[i]]
        for j in range(n):
            if j != i:
                m[j] = [a - m[j][i] * b for a, b in zip(m[j], m[i])]
    x = tuple(row[-1] for row in m)
    assert op(x) == rhs
    return x


def reflect(w):
    # Full block, queried and untouched parts of block 2, then other blocks.
    return (-w[0], -w[1], *w[2:])


def block(w):
    mean = f*w[1] + (1-f)*w[2]
    return (Q(0), w[1]-mean, w[2]-mean, *([Q(0)]*(len(w)-3)))


class Model:
    def __init__(self, K):
        self.K = K
        self.weights = (1/Q(K), f/K, (1-f)/K, Q(K-2, K))
        self.e = (Q(1),) * 4
        self.A = self.mean(reflect(self.e))
        self.S2 = 1 - self.A**2
        self.b2 = f*(1-f)/K  # b0 squared, b0 = d*S/2
        self.d2 = 4*self.b2/self.S2
        self.k = 1 - self.d2
        self.lam = (1-2*f-self.A*self.d2)/self.k
        assert self.A == 1 - 2*rho/K
        self.F0 = linear((1, reflect(self.e)), (-self.A, self.e))
        self.bp0 = linear((1, (Q(0), f-1, f, Q(0))),
                          (-2*self.b2/self.S2, self.F0))
        assert self.dot(self.bp0, self.bp0) == self.k*self.b2
        assert self.dot(self.bp0, reflect(self.bp0)) == -self.lam*self.k*self.b2

    def dot(self, x, y):
        return sum(a*b*c for a, b, c in zip(self.weights, x, y))

    def mean(self, x):
        return self.dot(self.e, x)

    def project(self, x):
        return (self.mean(x),) * 4

    def operator(self, s, v, u):
        return lambda w: linear((1, w), (s, self.project(w)), (v, block(w)),
                                (-u, reflect(block(reflect(w)))))

    def check_coordinates(self, s, v, u):
        # Fix Z=1, s' p'=1 before normalizing the raw vector.
        W = solve(self.operator(s, v, u), reflect(self.e))
        Y = reflect(W)
        p, pp = self.mean(W), self.mean(Y)
        sp = 1/pp
        assert p > 0 and pp > 0
        lhs = linear((1, W), (s, self.project(W)), (v, block(W)))
        rhs = reflect(linear((sp, self.project(Y)), (u, block(Y))))
        assert lhs == rhs
        norm2 = self.dot(W, W)
        C2, Cp2 = norm2 - p*p, norm2 - pp*pp
        assert C2 > 0 and Cp2 >= 0
        A, S2, k, lam, b2 = self.A, self.S2, self.k, self.lam, self.b2
        r, rp = W[2]-W[1], Y[1]-Y[2]     # r/b0, r'/b0
        m, n = v*r, u*rp                   # Cm/b0, Cn/b0
        X, Y0 = self.dot(self.F0, W), -self.dot(self.F0, Y)
        L, H = S2*s*p, S2*sp*pp            # SC times L,H
        assert X == H + 2*b2*(A*n-m)
        assert Y0 == A*X-S2*p == L + 2*b2*(n-A*m)
        assert pp == A*p+X
        assert X > 0 and H > 0 and r > 0
        U = linear((1, W), (-p, self.e), (-X/S2, self.F0))
        assert U == linear((-m, self.bp0), (-n, reflect(self.bp0)))
        T0 = self.dot(U, U)
        assert T0 == k*b2*(m*m+n*n-2*lam*m*n)
        assert C2 == X*X/S2+T0 and Cp2 == Y0*Y0/S2+T0
        assert r == 2*X/S2-k*(m-lam*n)
        assert rp == 2*Y0/S2+k*(n-lam*m)
        R2 = r*r*b2/C2
        assert 0 < R2 < 1 and 0 <= rp*rp*b2 <= Cp2
        ell2 = S2*p*p/C2
        if s:
            a2 = rho*C2*v*v/(S2*(s*p)**2)
            ap2 = rho*Cp2*u*u/(S2*(sp*pp)**2)
            assert v*s > 0 and 0 < a2 < Q(232, 1000)**2
            assert ap2 <= Q(56, 100)**2*a2
            assert L*L*a2/(S2*C2*rho) == v*v
            assert v*v == ell2*a2*s*s/rho
            if Cp2:
                assert H*H*ap2/(S2*Cp2*rho) == u*u
            if u:
                assert ell2 < Q(3, 5)**2 and rp > 0
                assert 0 < u < v and 0 < v/s < 1
        if s > 0:
            assert Y0 > 0 and Cp2 > 0 and L > 0
            if not u:
                assert C2 > norm2*S2 and R2 < self.d2
            return 0
        # Formal first-step root only. Never interpret negative s as a bound.
        assert not u and ell2 <= Q(13, 10)**2
        if s < 0:
            assert Y0 < 0 and L < 0
            assert C2 < norm2*S2 and self.d2 < R2 < Q(1, 4)
        else:
            assert Y0 == L == v == 0
            assert C2 == norm2*S2 and R2 == self.d2
        for q in (1, 2, 11, 10**100+1):
            self.test_mixture(q, C2/norm2, R2)
        return 4

    def test_mixture(self, q, C2, R2):
        # Recompute the three masses by reflecting a constant on raw cells.
        def masses(sizes):
            assert sum(sizes) == 13*q
            x, y = (Q(count, 12*q) for count in sizes)
            mean = (self.K-2 + (1-2*x) + (1-2*y))/self.K
            bmass = sum(z*(-1-(1-2*z))**2 + (1-z)*(1-(1-2*z))**2
                        for z in (x, y))/self.K
            return (mean**2, 1-mean**2-bmass, bmass)
        E = masses((12*q, q))
        F = masses((13*q//2, 13*q-13*q//2))
        assert E[2] == self.S2*self.d2 and F[2] >= Q(5, 12)*self.S2
        full = C2/self.S2
        split = (self.S2*R2-E[2])/(F[2]-E[2])
        assert 0 <= split < 1 and 0 < full <= 1
        mixed = linear((1-full, (1, 0, 0)), (full*(1-split), E), (full*split, F))
        assert mixed == (1-C2, C2*(1-R2), C2*R2)

    def gradient(self, ell):
        """Differentiate the original matrix, first in v and u (Z=1)."""
        s = self.A/ell - 1
        op = self.operator(s, Q(0), Q(0))
        W = solve(op, reflect(self.e))
        D = self.A - ell
        assert self.mean(W) == ell
        assert self.dot(W, W)-self.mean(W)**2 == self.S2

        def ratio_derivative(x, dx):
            b, db = block(x), block(dx)
            den = self.dot(x, x) - self.mean(x)**2
            assert self.dot(b, b) == self.d2*den and den > 0
            return 2*(self.dot(b, db)-self.d2*(
                self.dot(x, dx)-self.mean(x)*self.mean(dx)))/den

        dv = solve(op, linear((-1, block(W))))
        du = solve(op, reflect(block(reflect(W))))
        ds = solve(op, linear((-1, self.project(W))))
        assert ratio_derivative(W, ds) == 0
        c = 2*self.d2*self.k
        # Derivatives in a/sqrt(rho), a'/sqrt(rho). When D=0 the
        # first-step branch is constant at ell=A and a'=0.
        rv = D*ratio_derivative(W, dv)
        assert rv == -c*D
        if D <= 0:
            return rv, None, None, None
        ru = ratio_derivative(W, du)/D
        assert ru == c*self.lam
        Y = reflect(W)
        assert self.dot(Y, Y)-self.mean(Y)**2 == self.S2*D*D
        assert ratio_derivative(Y, reflect(ds)) == 0
        ov = D*ratio_derivative(Y, reflect(dv))
        ou = ratio_derivative(Y, reflect(du))/D
        assert ov == -c*self.lam and ou == c/D
        return rv, ru, ov, ou

    def check_adjacent(self, ell):
        A = self.A
        nxt = A - 1/(A+ell)
        assert 0 < nxt < Q(3, 5)
        assert (A*nxt+self.S2)/(A-nxt) == ell
        assert (A-ell)+1/(A-nxt) == 2*A
        rv, ru, _, _ = self.gradient(ell)
        _, _, ov, ou = self.gradient(nxt)
        c = 2*self.d2*self.k
        assert ou - rv == 2*A*c
        assert ov == -c*self.lam
        if ru is not None:
            assert -ru == ov


def check_limit(Z, v, u):
    # Limit cell masses. sqrt(rho) F = (-1,-1,0) and D0 is diagonal.
    def sq(w):
        return w[0]**2 + f*w[1]**2 + (1-f)*w[2]**2
    def op(w):
        return linear((Z, w), (v, block(w)), (-u, reflect(block(reflect(w)))))
    w = solve(op, (-1, -1, 0))
    c = f*(1-f)
    delta = Z*(Z+v-u)-4*c*u*v
    p = f*(Z+f*(v-u))/delta
    assert sq(w) == 1/(Z*Z) + (p*(2*Z+v-u)-f)/delta
    assert sq(block(w)) == c*(Z-2*f*u)**2/delta**2
    assert sq(block(reflect(w))) == c*(Z+2*f*v)**2/delta**2
    if Z == Q(102, 100):
        assert sq(w) > 1
    if Z == Q(106, 100):
        assert sq(w) < 1


def uniform_bounds():
    # Constants for the two estimates in capacity-joint-tests.md.
    A_min = 1-2*rho/100
    assert 1-A_min**2 < Q(1, 20)
    assert A_min-Q(3, 5) > Q(3, 8)
    assert Q(8, 3)+Q(8, 3)**3*Q(21, 20) < 23
    dmax, amax, Lmax = Q(3, 10), Q(232, 1000), Q(7, 5)
    assert f*(1-f)/(rho*(1-rho/100)) < dmax**2
    assert 1-dmax*amax > Q(93, 100)
    assert Q(13, 10)/Q(93, 100) < Lmax
    assert dmax/(1-Lmax*amax) < Q(1, 2)
    assert Lmax*amax**2 < Q(93, 100)
    assert dmax*Lmax*amax < 1


def main():
    uniform_bounds()
    finite = limit = adjacent = first = mixtures = 0
    for K in counts:
        model = Model(K)
        for s, scale, ratio in product((Q(1), Q(3), Q(99), Q(K)),
                                         (Q(1, 8), Q(1, 128), Q(1, 2**120)),
                                         (Q(1, 20), Q(1, 6), Q(1, 3))):
            v = s/(1+s)*scale
            model.check_coordinates(s, v, ratio*v)
            finite += 1
        for ell in (Q(1, 200), Q(1, 2), Q(4, 5), model.A-Q(1, 2**60),
                    model.A, model.A+Q(1, 2**60), Q(6, 5)):
            model.check_adjacent(ell)
            adjacent += 1
        for offset, scale, sign in product((3, 40, 160), (16, 60, 250), (-1, 1)):
            s = Q(sign, 2**offset)
            mixtures += model.check_coordinates(s, s/2**scale, Q(0))
            first += 1
        mixtures += model.check_coordinates(Q(0), Q(0), Q(0))
        first += 1
    for Z, v, ratio in product((Q(102, 100), Q(104, 100), Q(106, 100)),
                               (Q(0), Q(1, 2**120), Q(1, 10), Q(232, 1000)),
                               (Q(0), Q(1, 4), Q(56, 100))):
        if not v and ratio:
            continue
        check_limit(Z, v, ratio*v)
        limit += 1
    print('PASS exact rational checks:', finite, 'finite steps,', limit, 'limit systems,',
          adjacent, 'gradient pairs,', first, 'first steps,', mixtures, 'mixtures')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled.')
    main()
