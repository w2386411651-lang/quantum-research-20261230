"""Exact zero-error weighted outside-block cost, five fixed integer grids.

Use Python 3.11+ with python-flint 0.9.0. Run with -B and assertions enabled.
All tests of signs, roots, and reported digits use outward-rounded balls.
"""
from verify_spread_prefix import fixed_c, prefix
from verify_saving_example import B, CASES, Instance, branch, sqrt, ctx


# Number of addresses outside the main block in the second active sector.
# The second column encloses the increase in expected address count, in
# units of 10**(-32). These data are checked, not assumed by the root test.
SUPPORT = (
    (318,   "02206191679985130745313377468028"),
    (324,   "08508590948785232565264237823194"),
    (2809,  "15427811251996171741062900202315"),
    (12128, "10899772678625650585596691838479"),
    (18241, "108560753380533499959731486813072"),
)
TRADE = (9, 10, 90, 82, 129)


class Mean(Instance):
    """The equality chain has a separate diagonal price for each last sector."""

    def __init__(self, j, K, n, m, other):
        super().__init__(j, K, n, m)
        self.base, self.other = m-n, other
        assert self.base < other < m//2
        self.z = B((m-2*other)**2)/(4*n*n)

    def system(self, U, mix=True, full=False):
        assert mix
        N = self.j-1
        xi = [0]+list(U[:N])
        xs = [0]+list(U[N:2*N])
        Z, u, v, tau, Zg = U[2*N:]
        A, S, d, k, lam = self.A, self.S, self.d, self.k, self.lam
        E = branch(Z, u, v, self.t, 1/v)
        G = branch(Zg, u, v, self.t, 1/v, self.z)
        avg = [a+tau*(b-a) for a, b in zip(E, G)]
        eq = [1-avg[2], 1-avg[4]-avg[1]/(4*v*v), (G[0]-E[0])/4]
        p = sqrt(self.t)*E[0]/2
        C = sqrt(1-p*p)
        trace = []
        for i in range(N, 0, -1):
            x, a, ap = xs[i], xi[i], xi[i-1]
            ell = S*p/C
            y = A*x-ell
            det = (1-A*d*a)*(1+A*d*ap)+d*d*a*ap
            L = ((1+A*d*ap)*y-d*ap*x)/det
            H = ((1-A*d*a)*x+d*a*y)/det
            mu, nu = L*a, H*ap
            T = k*(mu*mu+nu*nu-2*lam*mu*nu)
            R = d*x-k*(mu-lam*nu)
            eq.append(x*x+T-1)
            if i == N:
                scale = sqrt(self.rho*(1-self.rho*self.t))
                eq.extend((a-u*C*R/scale, avg[3]-C*C*R*R))
            else:
                eq.append(target-R)
            trace.append((p, C, x, y, ell, L, H, mu, nu, R, T, det))
            if i > 1:
                delta = sqrt(y*y+T)
                target = (d*y+k*(nu-lam*mu))/delta
                p, C = A*p+S*C*x, C*delta
        eq.append(L)  # L_1 = 0
        assert len(eq) == len(U)
        return (trace, E, G) if full else eq

    def center(self, mix):
        # Start on the small-tau branch. Only enclose() certifies the result.
        assert mix
        a = Instance(self.j, int(self.K.unique_fmpz()), self.n, self.m).center(False)
        a += [B(0), a[-3]]
        for _ in range(25):
            val, jac = self.derive(a, mix)
            step = jac.solve(val).entries()
            a = [(x-q).mid() for x, q in zip(a, step)]
            if all(abs(q) < B("1e-60") for q in step):
                return a
        raise ArithmeticError("Newton proposal failed")


def prefix_loss(c, Y, tr):
    """Unrestricted E-only maximizer and quantitative loss per deficit."""
    stats = prefix(c, Y, tr, skip_first=True)
    s = 1/(2*sqrt(c.t)*tr[0][0])
    losses = []
    for row, (ce, lam, w_over_lam) in zip(tr[:-1], stats, strict=True):
        p, C, x, y, ell, L, H, mu, nu, R, T, det = row
        Z = ell*s/L
        u = Z*nu/(c.d*y+c.k*(nu-c.lam*mu))
        v = Z*mu/R
        g = c.K/s
        w = w_over_lam*lam
        assert 0 < w < lam < 1 and lam-w > w*c.f*(1+lam-w)
        value = branch(Z, u, v, c.t, g)[0]
        assert value > 0
        loss = 4*ce*(1-lam)*(Z-u)/(Z*value)
        assert loss > B(".10")
        losses.append(loss.lower())
        s = H*p*s/(L*(c.A*p+c.S*C*x))
    v1 = s*tr[-1][4]*Y[0]/tr[-1][9]
    assert 4*c.t*(s*c.A-v1) > B(".91")
    assert len(losses) == c.j-2
    return min(losses)


def terminal(c, Y, E):
    """Under-budget and many-block comparisons, then all two-block pairs."""
    Z, u, v, tau, Zg = Y[-5:]
    eta = (Zg-Z)*c.n/(c.other-c.base)
    assert 0 < eta < B(".030")
    assert 0 < tau < 1 and Z-eta*c.f > u > 0 and v > 0
    g = 1/v
    ce, lam, w = fixed_c(c.t, c.f, Z, u, v, g)
    # At Z, compare (1,d) with E for d <= f. This gives a matrix
    # margin at least eta*(f-d) even before introducing the sector price.
    assert 0 < lam < 1 and 0 < w < 1 and E[0] > 0
    loss = 4*ce*(1-lam)*(Z-u)/(Z*E[0])
    assert loss > B(".30") and eta < loss

    # c is continuous and positive at d=f. A positive lower bound on c^2
    # suffices to select its sign on the whole interval.
    d = c.f.union(c.rho/2)
    z = Z+eta*(d-c.f)
    h = c.rho/2-d
    c2 = branch(z, u, v, c.t, g, h*h)[1]
    assert c2 > 0
    cm = sqrt(c2)
    a = z+v-u
    w = 4*u*v/(z*a)
    lam = (v-u*c2-u*v*(1-cm)**2/z)/(a*cm)
    limit = c.rho/2+1/(2*B(c.n))
    assert 0 < lam < 1 and 0 < w < 1
    assert lam*(1-w*limit*limit) > w*(1-lam)*(2*limit-1)

    # E and G are tied by an equation. Test strict signs at every other
    # full-budget pair. The last pair also covers larger outside counts.
    smallest = B(1)
    count = 0
    for j in range(c.base+1, c.m//2+1):
        if j == c.other:
            continue
        zz = Z+eta*(j-c.base)/c.n
        shape = B((c.m-2*j)**2)/(4*c.n*c.n)
        gap = E[0]-branch(zz, u, v, c.t, g, shape)[0]
        assert gap > B("1e-11"), (j, gap)
        smallest = min(smallest, gap.lower())
        count += 1
    assert count == c.m//2-c.base-1
    return eta, count, smallest


def check(index):
    args = CASES[index][:4]
    other, digits = SUPPORT[index]
    c = Mean(*args, other)
    Y = c.enclose(True)
    tr, E, G = c.system(Y, full=True)
    assert all(x > 0 for x in Y[:c.j-1])
    assert 0 < E[2] < 1 < G[2] and G[0] > 0
    assert E[1] > 0 and G[1] > 0
    loss = prefix_loss(c, Y, tr)
    eta, count, gap = terminal(c, Y, E)
    assert loss > TRADE[index]*eta and B(".91") > TRADE[index]*eta
    weight = Y[-2]*G[2]
    assert 0 < weight < 1
    excess = (other-c.base)*weight
    assert int(digits) < excess*10**32 < int(digits)+1
    print("J,K,n,m", *args, "active outside", c.base, other)
    print("  eta", eta.str(10), "prefix loss bound", loss.str(9),
          "strict pairs", count, "gap bound", gap.str(8))
    print("  G mass", weight.str(17), "last", (c.base+excess).str(38),
          "sum", (c.j*c.base+excess).str(38), flush=True)
    return count


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    assert ctx.prec >= 320 and len(CASES) == len(SUPPORT) == 5
    total = sum(check(i) for i in range(len(CASES)))
    assert total == 35457
    print("PASS: 5 exact weighted optima,", total, "strict pair comparisons.")
