"""Numerical identity checks for capacity-arbitrary-direct.md, equations (5)-(13).

Python 3.11+, python-flint 0.9.0.  No files or input data needed.
These are regression tests on explicit real vectors, not an asymptotic proof.
Basis: N, Y, W, two spare axes, then two +/- pairs per block.  We keep
two representative addresses per non-singleton block (one for singletons).
"""
from pathlib import Path
import sys

try:
    from flint import arb as R, ctx
except ImportError:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / ".research-deps"))
    from flint import arb as R, ctx

S, T = 4053, 50
DIM = 13
IDX = (0, 1)


def check(x, y=0):
    diff = R(x) - y
    assert diff.contains(0) and abs(diff) < R("1e-45"), diff


def check_vec(x, y):
    for a, b in zip(x, y, strict=True):
        check(a, b)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def scale(k, x):
    return [k*a for a in x]


def add(x, y):
    return [a+b for a, b in zip(x, y, strict=True)]


def linear(x, cols):
    return add(scale(x[0], cols[0]), scale(x[1], cols[1]))


def unit(i):
    return [R(int(j == i)) for j in range(DIM)]


def positive_root(v):
    assert v > 0, v
    return v.sqrt()


def prefix(h, beta, p, eta, lam):
    """Rotate the two means and full simplex components up to T-2."""
    cb, sb = beta.cos(), beta.sin()
    ca, sa = (lam*beta).cos(), (lam*beta).sin()
    x, y, z, v, w, k = map(R, (1, 0, 0, 1, 0, 0))
    for i in range(T-2):
        mid = beta*(2*i+1)/2
        f = mid if lam == 0 else (
            (lam*p).sin()-(1-lam*lam)*(lam*(p-mid)).sin()
        )/lam
        angle = h*eta*f
        C, D = angle.cos(), angle.sin()
        small, large = C*x+D*y, C*w-D*v
        a, b = (cb-1)*small-sb*z, (ca-1)*large-sa*k
        x, y, z = x+C*a, y+D*a, sb*small+cb*z
        v, w, k = v-D*b, w+C*b, sa*large+ca*k
    check(x*x+y*y+z*z, 1)
    check(v*v+w*w+k*k, 1)
    den = h*positive_root(v*v+w*w)
    P = (v*x+w*y)/den
    eta0 = abs(v*y-w*x)/den
    c = z/positive_root(1-h*h)
    check(h*h*(P*P+eta0*eta0)+(1-h*h)*c*c, 1)
    assert P > 0 and eta0 > 0 and c > 0
    return P, eta0, c


def first_means(u, r, P, eta0, c, F1, F2, M1):
    """Construct M0, U explicitly, without assuming a feasible completion.

    On N-perp let J be M1 and B the sought M0. In the (u,r) basis
    impose <Ju,Br>=0. The other three mixed products then follow
    from the polarization of ||(B-J)z||^2 in (12). Two spare axes
    suffice to complete Bu and Br with the exact Gram of (5).
    """
    N = unit(0)
    J = [add(m, scale(-m[0], N)) for m in M1]
    Ju, Jr = linear(u, J), linear(r, J)
    f = [(P-F2[i])*u[i] for i in IDX]
    s = [f[i]/F1[i] for i in IDX]
    assert dot(s, s) < 1

    def cross(x, y):
        A = c*c*dot(r, x)*dot(r, y)+eta0*eta0*dot(u, x)*dot(u, y)
        B = dot(linear(x, J), linear(y, J))
        L = sum(F1[i]**2*x[i]*y[i] for i in IDX)-dot(f, x)*dot(f, y)
        return (A+B-L)/2

    norm = positive_root(dot(Ju, Ju))
    e0 = scale(1/norm, Ju)
    proj = dot(Jr, e0)
    orth = add(Jr, scale(-proj, e0))
    length = positive_root(dot(orth, orth))
    e1 = scale(1/length, orth)
    a = cross(u, u)/norm
    b = (2*cross(u, r)-a*proj)/length
    z = positive_root(eta0**2-a*a-b*b)
    Bu = add(add(scale(a, e0), scale(b, e1)), scale(z, unit(3)))
    d = cross(r, r)/length
    q = -b*d/z
    v = positive_root(c*c-d*d-q*q)
    Br = add(add(scale(d, e1), scale(q, unit(3))), scale(v, unit(4)))
    check(dot(Ju, Br))
    check(dot(Bu, Br))
    M0 = [add(scale(P*u[i], N), linear([u[i], r[i]], [Bu, Br])) for i in IDX]
    U = [scale(1/F1[i], add(M0[i], scale(-1, M1[i]))) for i in IDX]
    for i in IDX:
        check(dot(U[i], N), s[i])
        check(dot(M0[i], N), P*u[i])
        check_vec(M0[i], add(M1[i], scale(F1[i], U[i])))
        for j in IDX:
            check(dot(U[i], U[j]), int(i == j))
            check(dot(M0[i], M0[j]), c*c*r[i]*r[j]+(P*P+eta0**2)*u[i]*u[j])
    return M0, U


def response(e, c, g0, g1, F, at_max):
    """Check both forms of (11), and test against the old sign."""
    chi = positive_root((1-e*g1)/(1-e))
    nu = (F*F-e*(g0-g1)/(1-e))/(2*c*F)
    check(nu, (F*F+c*c-chi*chi)/(2*c*F))
    X = (g0+F*F-g1)/(2*F)
    check(2*(e*X+(1-e)*c*nu), F)
    wrong = (F*F+e*(g0-g1)/(1-e))/(2*c*F)
    assert abs(2*(e*X+(1-e)*c*wrong)-F) > R("1e-12")
    if at_max:
        check(nu, 1)
        return R(1), R(0)
    assert 0 < nu < 1
    return nu, positive_root(1-nu*nu)


def internal(n, i):
    """Realize the two-address Gram inside a block, with both response signs."""
    if n == 1:
        yield unit(-1), unit(-1)
        return
    e = R(1)/n
    root = positive_root(1-e)
    second = R(0) if n == 2 else positive_root((1-2*e)/(1-e))
    for x, y in [(root, R(0)), (-e/root, second)]:
        start = 5+4*i
        yield (add(scale(x, unit(start)), scale(y, unit(start+2))),
               add(scale(x, unit(start+1)), scale(y, unit(start+3))))


def reflect(x, direction, expected):
    """One actual Householder reflection. No prescribed amplitude in update."""
    check(dot(x, x), 1)
    check(dot(direction, direction), 1)
    amp = 2*dot(direction, x)
    check(amp, expected)
    y = add(x, scale(-amp, direction))
    check(dot(y, y), 1)
    return y


def run(n1, A, reduce):
    h, p = 1/R(S).sqrt(), R.pi()/2
    beta = 2*h.asin()
    assert 0 < S*(T*beta-p) < 2
    if A == 0:
        lam, E = R(0), p/2
    elif A == S:
        lam, E = R(1), R(0)
    else:
        lam = 2*(1/R(A).sqrt()).asin()/beta
        E = p*(1-lam*lam)/4+(1+lam*lam)*(2*p*lam).sin()/(8*lam)
    ns = [n1, S-n1]
    e = [R(1)/n for n in ns]
    u = [(R(n)/S).sqrt() for n in ns]
    r = [u[1], -u[0]]
    check(dot(r, u))
    check(dot(u, u), 1)
    # Equation (3), with Lambda=1 as a numerical test parameter.
    a = [max(h.sqrt(), min(R(1), 4/(3+2*E*h*n))) for n in ns]
    eta = positive_root(sum((a[i]*u[i])**2 for i in IDX))
    g = [a[i]**2*u[i]/eta for i in IDX]
    # With two blocks, Phi = phi r r^T, since its kernel contains u.
    phi = a[0]*a[1]/eta
    P, eta0, c = prefix(h, beta, p, eta, lam)
    N, Y, W = unit(0), unit(1), unit(2)
    V = [add(scale(u[i], N), scale(-r[i], W)) for i in IDX]
    M2 = [add(scale(g[i], Y), scale(phi*r[i], W)) for i in IDX]
    F2, M1, F1, g0, g1, red = [], [], [], [], [], []
    for i in IDX:
        check(dot(M2[i], N))
        for j in IDX:
            check(dot(M2[i], M2[j]), a[i]**2*int(i == j))
            check(dot(V[i], V[j]), int(i == j))
            check(dot(V[i], M2[j]), -phi*r[i]*r[j])
        f2 = 2*e[i]*phi*r[i]*r[i]
        if ns[i] > 1:
            f2 += 2*positive_root((1-e[i])*(1-e[i]*a[i]**2))
        F2.append(f2)
        m = add(M2[i], scale(f2, V[i]))
        M1.append(m)
        check(dot(m, N), u[i]*f2)
        g0.append(c*c*r[i]**2+(P*P+eta0**2)*u[i]**2)
        g1.append(dot(m, m))
        check(e[i]*g0[i]+(1-e[i])*c*c, 1)
        cut = reduce and a[i] >= R(3)/4
        red.append(cut)
        if ns[i] == 1:
            check(g0[i], 1)
            check(g1[i], 1)
            maximum = R(2)
            # With F=2, two unit mean columns would have to be opposite,
            # contradicting their strictly positive projections on N.
            assert P*u[i] > 0 and dot(m, N) > 0 and cut
        else:
            maximum = c+positive_root((1-e[i]*g1[i])/(1-e[i]))
            response(e[i], c, g0[i], g1[i], maximum, True)
        F1.append(maximum-(1/(S*eta*eta) if cut else R(0)))
    M0, U = first_means(u, r, P, eta0, c, F1, F2, M1)

    records = []
    for i in IDX:
        factor = e[i].sqrt()
        X = dot(U[i], M0[i])
        check(2*F1[i]*X, g0[i]+F1[i]**2-g1[i])
        if ns[i] == 1:
            check(2*X, F1[i])
            nu, mu, target = R(0), R(0), R(0)
        else:
            nu, mu = response(e[i], c, g0[i], g1[i], F1[i], not red[i])
            target = positive_root((1-e[i]*a[i]**2)/(1-e[i]))
        for minus, plus in internal(ns[i], i):
            query1 = add(scale(factor, U[i]), minus)
            query2 = add(scale(factor, V[i]), minus)
            original = add(scale(factor, M0[i]),
                           add(scale(c*nu, minus), scale(c*mu, plus)))
            middle = reflect(original, query1, F1[i])
            # Rotate the two response signs coherently on this entire block.
            if ns[i] > 1:
                k = F2[i]-target
                assert abs(k) > R("1e-5")
                co, si = (c*nu-F1[i])/k, c*mu/k
                check(co**2+si**2, 1)
                for index in [5+4*i, 7+4*i]:
                    x, y = middle[index:index+2]
                    middle[index:index+2] = [co*x+si*y, co*y-si*x]
            check_vec(middle, add(scale(factor, M1[i]), scale(F2[i]-target, minus)))
            output = reflect(middle, query2, F2[i])
            check_vec(output, add(scale(factor, M2[i]), scale(-target, minus)))
            check(dot(output, N))
            for j, before, p1, p2, after in records:
                check(dot(query1, p1))
                check(dot(query2, p2))
                check(dot(original, before), (1-c*c))
                check(dot(output, after), 1-target**2 if i == j else 0)
            records.append((i, original, query1, query2, output))
    assert sum(red) == (sum(x >= R(3)/4 for x in a) if reduce else 0)
    print("blocks", tuple(ns), "external", A or "empty",
          "trimmed", red, "vectors", len(records))
    return len(records)


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    ctx.prec = 320
    # Extremal F1 with no trimming, then the same data with trimming.
    cases = [(2, 0, False), (2, 0, True), (57, 0, False), (57, 0, True),
             (1, 0, True), (1, 2*S, True), (57, 2*S, True), (2, S, True)]
    total = sum(run(*case) for case in cases)
    print("PASS:", len(cases), "tests,", 2*total,
          "explicit reflections, residuals below 1e-45.")


if __name__ == "__main__":
    main()
