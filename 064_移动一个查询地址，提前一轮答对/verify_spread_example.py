"""Five explicit finite spread constructions. Python 3.11+, python-flint 0.9.0.

The inherited Newton proposal and interval contraction test call Spread.system.
For mix=False the terminal sector is G_d alone, not E. For mix=True it is
E and G_d. Prefixes and the rotation always use the original E sector.
"""
from verify_saving_example import Instance, B, Mat, branch, ctx, sh, sqrt

ctx.prec = 320
# J, K, n, m, d, mix
CONSTRUCTIONS = (
    (7, 99, 3434, 3751, 318, False),
    (7, 99, 3499, 3822, 324, False),
    (22, 894, 6332, 6917, 1899, True),
    (27, 1336, 26843, 29321, 6947, True),
    (27, 1336, 38033, 41544, 14414, True),
)


def column(xs):
    return Mat([[x] for x in xs])


def diag(xs):
    return Mat([[x if i == j else 0 for j in range(len(xs))]
                for i, x in enumerate(xs)])


def dot(x, y):
    return (x.transpose()*y)[0, 0]


def outer(x):
    return x*x.transpose()


def unit(x):
    return x*(1/sqrt(dot(x, x)))


def small(x):
    assert abs(x) < B("1e-37"), x


def groups(K, n, m, d):
    """Five cells. For E remove the empty unqueried cell of the first block."""
    a, b = m-d, d
    assert n >= a >= b > 0
    cells = [(0, a, -1), (0, n-a, 1), (1, b, -1), (1, n-b, 1),
             (2, (K-2)*n, 1)]
    if n == a:
        del cells[1]
    e = column([sqrt(s/(K*n)) for _, s, _ in cells])
    D = diag([sign for _, _, sign in cells])
    I = diag([1]*len(cells))
    W = I
    for i in range(3):
        w = column([sqrt(B(s)) if owner == i else 0 for owner, s, _ in cells])
        W = W-outer(unit(w))
    return e, D, I, W


class Spread(Instance):
    def __init__(self, j, K, n, m, d):
        super().__init__(j, K, n, m)
        self.outside = d
        self.z = (m-2*d)**2*B(1)/(4*n*n)

    def system(self, U, mix, full=False):
        sh.f, sh.rho, sh.H = self.f, self.rho, self.rho/2
        if mix:
            return super().system(U, True, full)
        # One terminal sector G_d, with no stationarity or tie condition
        # comparing its value to E. All the reverse prefix sectors are E.
        N = self.j-1
        A, S, d, k, lam = self.A, self.S, self.d, self.k, self.lam
        Z, u, v = U[-3:]
        V, c2, X, RY, Q = branch(Z, u, v, self.t, 1/v, self.z)
        p = sqrt(self.t)*V/2
        C = sqrt(1-p*p)
        eq = [1-X, 1-Q-c2/(4*v*v)]
        trace = []
        for i in range(N, 0, -1):
            x = U[N+i-1]
            r, rp = U[i-1], U[i-2] if i > 1 else 0
            l = S*p/C
            y = A*x-l
            det = (1-A*d*r)*(1+A*d*rp)+d*d*r*rp
            L = ((1+A*d*rp)*y-d*rp*x)/det
            H = ((1-A*d*r)*x+d*r*y)/det
            mu, nu = L*r, H*rp
            T = k*(mu*mu+nu*nu-2*lam*mu*nu)
            R = d*x-k*(mu-lam*nu)
            eq.append(x*x+T-1)
            if i == N:
                eq.extend([r-u*C*R/sqrt(self.rho*(1-self.rho*self.t)),
                           RY-C*C*R*R])
            else:
                eq.append(W-R)
            trace.append((p, C, x, y, l, L, H, mu, nu, R, T, det))
            if i > 1:
                norm = sqrt(y*y+T)
                W = (d*y+k*(nu-lam*mu))/norm
                p, C = A*p+S*C*x, C*norm
        assert len(U) == len(eq)
        return trace if full else eq

    def checked(self, mix):
        Y = self.enclose(mix)
        trace = self.system(Y, mix, True)
        assert all(x > 0 for x in Y[:self.j-1])
        for i, row in zip(range(self.j-1, 0, -1), trace):
            p, C, x, y, l, L, H, mu, nu, R, T, det = row
            assert 0 < p < 1 and 0 < C < 1 and 0 < R < 1
            assert x > 0 and H > 0 and det > 0
            if i == 1:
                assert L < 0 and R > self.d and C < self.S
                continue
            assert y > 0 and L > 0 and mu > 0 and nu > 0
            assert self.d*y+self.k*(nu-self.lam*mu) > 0
        Z, u, v = Y[2*(self.j-1):2*(self.j-1)+3]
        assert Z > u > 0 and v > 0
        tau = Y[-1] if mix else B(1)
        if mix:
            assert 0 < tau < 1
        return Y, trace, (Z, u, v), tau

    def sector(self, d, Z, u, v):
        """Independent group matrix evaluation of all five branch outputs."""
        K, n, m = self.K, self.n, self.m
        e, D, I, W = groups(K, n, m, d)
        M = I*Z-W*u+(D*W*D)*v
        de = D*e
        a, b = M.solve(e), M.solve(de)
        c = K*dot(de, a)/(1/v+K*dot(de, b))
        assert 0 < c < 1
        Y = (a-b*c)*(sqrt(K)/2)
        V = c*c/v+K*dot(e-de*c, a-b*c)
        X, R, Q = dot(Y, Y), dot(Y, W*Y), dot(D*Y, W*D*Y)
        exact = branch(Z, u, v, self.t, 1/v, self.z if d == self.outside else None)
        for x, y in zip((V, c*c, X, R, Q), exact):
            small(x-y)
        return X, dot(e, Y)**2, R, dot(de, Y)**2, Q

    def rotation(self, trace):
        """Directly evaluate the signed matching gap in the four E cells."""
        e, D, I, W = groups(self.K, self.n, self.m, self.m-self.n)
        a = (D*e-e*self.A)*(1/self.S)
        b = W*a*(1/self.d)
        bp = b-a*self.d
        q = unit(D*bp+bp*self.lam)
        p, C, x, _, _, _, _, mu, nu, R, _, _ = trace[-2]
        w = a*x-bp*mu-D*bp*nu
        eta = sqrt(1-R*R)
        n0 = (w-b*R)*(1/eta)
        xi = dot(q, n0)
        assert abs(xi) < 1
        q0 = unit(q-n0*xi)
        nonuniform = I-outer(e)

        def gap(s):
            ws = b*R+(n0*(1-s*s)+q0*(2*s))*(eta/(1+s*s))
            v = D*(e*p+ws*C)
            r = nonuniform*v
            return -dot(b, v)-self.d*sqrt(dot(r, r)), dot(r, r)/(self.S*self.S)

        C1 = trace[-1][1]
        lo, hi = B(0), ((self.S-C1)/(4*C)).mid()
        assert 0 < hi < B("1e-6") and x > 2*hi
        assert 0 < C1-2*C*hi and C1+2*C*hi < self.S
        first, last = gap(lo)[0]/C, gap(hi)[0]/C
        assert first > 0 > last
        print("  H(0), H(sb)", first.str(13), last.str(13))
        for _ in range(66):
            s = (lo+hi)/2
            g = gap(s)[0]
            if g > 0:
                lo = s
            else:
                assert g < 0
                hi = s
        assert gap(lo)[0] > 0 > gap(hi)[0]
        s = (lo+hi)/2+B(0, (hi-lo)/2)
        g, prob = gap(s)
        assert g.contains(0) and 0 < prob < 1
        print("  rotation", s.str(12), "first idle mass", (1-prob).str(12))

    def construct(self, mix):
        assert self.m-self.n < self.outside <= self.m//2
        Y, trace, params, tau = self.checked(mix)
        G = self.sector(self.outside, *params)
        E = self.sector(self.m-self.n, *params)
        X, P, R, Pend, Q = [tau*g+(1-tau)*e for g, e in zip(G, E)]
        p, C, *_, ratio, T, det = trace[0]
        small(X-1)
        small(P-p*p)
        small(R-C*C*ratio*ratio)
        small(self.K*Pend+Q-1)
        if mix:
            assert 0 < tau*G[0] < 1
            small(G[1]-E[1])
        print("  tau", tau.str(13), "actual mass of G", (tau*G[0]).str(14))
        print("  L1", trace[-1][5].str(13), "C1-S", (trace[-1][1]-self.S).str(13))
        self.rotation(trace)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    for j, K, n, m, d, mix in CONSTRUCTIONS:
        print("J K n m d =", j, K, n, m, d, flush=True)
        Spread(j, K, n, m, d).construct(mix)
    print("PASS: all five constructions, relaxing the last round only.")
