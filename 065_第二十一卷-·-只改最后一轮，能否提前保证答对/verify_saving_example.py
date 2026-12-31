"""Rigorous finite round savings for capacity-saving-example.md.

Python 3.11+ with python-flint 0.9.0, assertions enabled. The only local
dependency is verify_analytic_short.py for the finite terminal equations.
"""
import verify_analytic_short as sh
from verify_analytic_short import A as B, Jet, Mat, branch, ctx

ctx.prec = 320

# J, K, n, m, e, a.  The failure with concentrated queries lies strictly
# between a*10**(-e) and (a+1)*10**(-e).
CASES = [
    (7, 99, 3434, 3751, 26, 39778700536),
    (7, 99, 3499, 3822, 25, 55049087475),
    (22, 894, 6332, 6917, 28, 17677099313),
    (27, 1336, 26843, 29321, 30, 20834520819),
    (27, 1336, 38033, 41544, 29, 68950680096),
]


def sqrt(a):
    if isinstance(a, Jet):
        y = a.b.sqrt()
        return Jet(y, [x/(2*y) for x in a.d])
    return a.sqrt()


class Instance:
    def __init__(self, j, K, n, m):
        self.j, self.K, self.n, self.m = j, B(K), n, m
        assert n < m < 2*n and K >= 3 and j > 2
        t, f = B(1)/K, B(m-n)/n
        assert B(".09230") < f < B(".09242")
        self.t, self.f, self.z = t, f, B(m % 2)/(4*n*n)
        self.rho = rho = 1+f
        self.A = 1-2*rho*t
        self.S = 2*sqrt(rho*t*(1-rho*t))
        self.d = sqrt(f*(1-f)/(rho*(1-rho*t)))
        self.k = 1-self.d*self.d
        self.lam = (1-2*f-self.A*self.d*self.d)/self.k
        assert 0 < self.d < 1 and 0 < self.lam < 1
        sh.f, sh.rho, sh.H = f, rho, rho/2

    def system(self, U, mix, full=False):
        """Unknowns b[1..N], x[1..N], Z,u,v and, if mixed, tau."""
        N = self.j-1
        A, S, d, k, lam = self.A, self.S, self.d, self.k, self.lam
        t, rho = self.t, self.rho
        b = [0]+list(U[:N])
        xs = [0]+list(U[N:2*N])
        Z, u, v = U[2*N:2*N+3]
        w = U[-1] if mix else 0
        E = branch(Z, u, v, t, 1/v)
        F = branch(Z, u, v, t, 1/v, self.z)
        ve = E[0]
        avg = [a+w*(q-a) for a, q in zip(E, F)]
        p = sqrt(t)*ve/2
        C = sqrt(1-p*p)
        eq = [1-avg[2], 1-avg[4]-avg[1]/(4*v*v)]
        if mix:
            eq.append((F[0]-ve)/4)
        trace = []
        for i in range(N, 0, -1):
            x, a, ap = xs[i], b[i], b[i-1]
            l = S*p/C
            y = A*x-l
            det = (1-A*d*a)*(1+A*d*ap)+d*d*a*ap
            L = ((1+A*d*ap)*y-d*ap*x)/det
            H = ((1-A*d*a)*x+d*a*y)/det
            mu, nu = L*a, H*ap
            T = k*(mu*mu+nu*nu-2*lam*mu*nu)
            eq.append(x*x+T-1)
            R = d*x-k*(mu-lam*nu)
            if i == N:
                eq.extend([a-u*C*R/sqrt(rho*(1-rho*t)), avg[3]-C*C*R*R])
            else:
                eq.append(W-R)
            trace.append((p, C, x, y, l, L, H, mu, nu, R, T, det))
            if i > 1:
                D = sqrt(y*y+T)
                W = (d*y+k*(nu-lam*mu))/D
                p, C = A*p+S*C*x, C*D
        assert len(eq) == len(U)
        return trace if full else eq

    def derive(self, a, mix):
        variables = [Jet(v, [B(int(l == i)) for i in range(len(a))])
                     for l, v in enumerate(a)]
        vals = self.system(variables, mix)
        return Mat([[v.b] for v in vals]), Mat([v.d for v in vals])

    def center(self, mix):
        n = self.j-1
        a = [B(".051")*B(".5")**(n-i) for i in range(1, n+1)]
        a += [B(1)]*n + [B("1.03238"), B(".22718"), B(".512213")]
        if mix:
            a.append(B(".001"))
        for _ in range(20):
            E, H = self.derive(a, mix)
            step = H.solve(E).entries()
            a = [(x-dx).mid() for x, dx in zip(a, step)]
            if all(abs(q) < B("1e-65") for q in step):
                return a
        raise AssertionError("Newton proposal failed")

    def enclose(self, mix):
        a = self.center(mix)
        assert all(x.is_exact() for x in a)
        r = B("1e-45").upper()
        Y = [v+B(0, r) for v in a]
        E, H = self.derive(a, mix)
        C = Mat([[x.mid() for x in row] for row in H.inv().tolist()])
        assert not C.det().contains(0)
        _, H = self.derive(Y, mix)
        for i, (e, row) in enumerate(zip((C*E).entries(), (C*H).tolist())):
            assert abs(e)+sum(abs(b-int(i == l))*r for l,b in enumerate(row)) < r
        return Y

    def matched(self, mix):
        Y = self.enclose(mix)
        N = self.j-1
        Z, u, v = Y[2*N:2*N+3]
        assert Z > u > 0 and v > 0
        E = branch(Z, u, v, self.t, 1/v)
        assert E[0] > 0 and E[1] > 0
        if mix:
            F = branch(Z, u, v, self.t, 1/v, self.z)
            assert F[0] > 0 and F[1] > 0 and 0 < Y[-1] < 1
        else:
            assert Z+self.K*v > self.K/E[0]
        assert all(b > 0 for b in Y[:N])
        trace = self.system(Y, mix, True)
        for i, row in zip(range(N, 0, -1), trace):
            p, C, x, y, l, L, H, mu, nu, R, T, det = row
            assert 0 < p < 1 and 0 < C < 1 and 0 < R < 1
            assert det > 0 and H > 0 and x > 0
            if mix and i == 1:
                assert L < 0 and C < self.S and self.d < R < B(".5")
                continue
            assert y > 0 and L > 0 and mu > 0
            if i > 1:
                assert self.d*y+self.k*(nu-self.lam*mu) > nu > 0
            if not mix:
                pp = self.A*p+self.S*C*x
                assert (l+L)*pp > H*p    # idle allocation inequality
        return Y, trace

    def concentrated(self, exponent, integer):
        Y, trace = self.matched(False)
        z, u, v = Y[-3:]
        ve = branch(z, u, v, self.t, 1/v)[0]
        # Fresh dual certificate at dyadic test coefficients. It gives
        # a strict upper bound without relying on equality at the root.
        pairs = [(z.mid(), v.mid())]
        s = self.K/ve
        for p, C, x, y, l, L, H, mu, nu, R, T, det in trace:
            Z = l*s/L
            pairs.append((Z.mid(), (Z*mu/R).mid()))
            pp = self.A*p+self.S*C*x
            s = (H*p)/(L*pp)*s
        g = 1/pairs[0][1]
        for i, (z, v) in enumerate(pairs):
            u = pairs[i+1][1] if i+1 < self.j else B(0)
            assert z.is_exact() and v.is_exact() and z > u >= 0 and v > 0
            ge = branch(z, u, v, self.t, g)[0]
            assert ge > g/(1+z*g/self.K) > 0
            g = ge
        bd = g*(sum(a for a, _ in pairs)+pairs[0][1])/self.K
        assert 0 < bd < 1
        failure = C*C*(y*y+T)
        assert integer < (1-bd)*10**exponent
        assert failure*10**exponent < integer+1
        assert integer < failure*10**exponent
        print("  E only: L1", L.str(12), "failure", failure.str(15))
        print("  independent lower bound on failure", (1-bd).str(15))

    def save(self):
        Y, trace = self.matched(True)
        d, k, lam = self.d, self.k, self.lam
        C1 = trace[-1][1]
        p, C, x, y, l, L, H, mu, nu, R, T, det = trace[-2]
        sigma = sqrt(k*(1-lam*lam))
        eta = sqrt(1-R*R)
        xi = -nu*sigma/eta
        assert abs(xi) < 1
        norm = sqrt(1-xi*xi)

        def val(s):
            g = (1-s*s-2*s*xi/norm)/(1+s*s)
            q = 2*s*eta/(norm*(1+s*s))
            X = d*R+g*(x-d*R)
            Yb = -R*k*lam+g*(k*lam*(mu+R)-k*nu)+q*sigma
            return d*(self.A*X-l)-Yb-d*sqrt((self.A*X-l)*(self.A*X-l)+1-X*X)

        s = ((self.S-C1)/(4*C)).mid()
        assert s.is_exact() and 0 < s < B("1e-6")
        assert 0 < C1-2*C*s and C1+2*C*s < self.S
        assert x > 2*s
        assert val(B(0)) > 0 > val(s)
        print("  last-step mixture: tau", Y[-1].str(12), "L1", trace[-1][5].str(12))
        print("  rotation test", val(B(0)).str(10), val(s).str(10))

    def verify(self, exponent, integer):
        h = sqrt(self.t)
        beta = 2*sqrt(self.rho*self.t).asin()
        assert h.asin()+(self.j-1)*beta < B.pi()/2
        assert (self.j+1)*beta > B.pi()/2
        self.concentrated(exponent, integer)
        self.save()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    for j, K, n, m, e, a in CASES:
        print("K, n, m, J =", K, n, m, j, flush=True)
        Instance(j, K, n, m).verify(e, a)
    print("PASS: five finite zero-error savings and all positive multiples.")
