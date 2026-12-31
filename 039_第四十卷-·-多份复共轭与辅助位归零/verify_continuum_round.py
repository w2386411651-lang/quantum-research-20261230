"""Offline checks of capacity-continuum-{approx,triangle,lower,round}.md.

Python 3.11+ and python-flint 0.9.0. No optimizer or external input.
These finite examples exercise the estimates, not the universal quantifiers.
"""
from math import isqrt
from pathlib import Path
from random import Random
import sys

try:
    from flint import arb as R, ctx
except ImportError:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / ".research-deps"))
    from flint import arb as R, ctx


def close(a, b=0):
    """Check the interval residual and prevent vacuous, very wide overlaps."""
    residual = a-b
    assert residual.contains(0) and abs(residual) < R("1e-30"), residual


def ceil_int(x):
    k = x.ceil().unique_fmpz()
    assert k is not None, x
    return int(k)


def beta(n):
    return 2*(1/R(n).sqrt()).asin()


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def pulse_samples():
    """Reproduce the original 2,000 scalar trials with ball arithmetic."""
    rng = Random(1234)
    for _ in range(2000):
        n = rng.randrange(100, 10**8)
        M = rng.randint(1, isqrt(n)//2)
        # Use the sampled binary64 weight as an exact rational input.
        num, den = rng.uniform(1e-8, 0.4).as_integer_ratio()
        weight = R(num)/den
        theta = M*beta(n)
        assert 0 < theta < R.pi()/2
        t = 1-theta.cos()
        delta = weight.sqrt()*t
        y = weight.sqrt()*theta.sin()
        x = -t*delta*(1-2*weight)/theta.sin()
        projection = -weight.sqrt()-delta*(1-2*weight)
        assert abs(x) < y
        close(-t*projection+theta.sin()*x, delta)
        close(2*weight.sqrt()*delta, 2*weight*t)
    print("Two-pulse scalar trials", 2000)


def pulse_vectors(ns, H):
    """Both pulses, the shared reflection, and the final diagonal correction."""
    k = len(ns)
    M = ceil_int(2*H*R(k).sqrt())
    assert min(ns) >= 4*M*M
    eps = [2*H/R(n).sqrt() for n in ns]
    a = [(1-e*e).sqrt() for e in eps]
    theta = [M*beta(n) for n in ns]
    t = [1-z.cos() for z in theta]
    weights = [(1-a[i])/(2*t[i]) for i in range(k)]
    assert all(x > 0 for x in weights) and sum(weights) < R.pi()**2/32
    e = [x.sqrt() for x in weights]+[(1-sum(weights)).sqrt()]
    close(dot(e, e), 1)
    axes = [[R(int(i == j))-2*e[i]*e[j] for j in range(k+1)] for i in range(k)]
    for i in range(k):
        for j in range(k):
            close(dot(axes[i], axes[j]), int(i == j))

    def rotate(s, x, n):
        # Repeated one-query rotations, independent of the M-angle formula.
        co, si = 1-R(2)/n, 2*R(n-1).sqrt()/n
        for _ in range(M):
            s, x = co*s+si*x, -si*s+co*x
        return s, x

    prepared = []
    for i, n in enumerate(ns):
        s1, x1 = rotate(e[i], R(0), n)
        delta = e[i]-s1
        close(delta, e[i]*t[i])
        b = e.copy()
        b[i] = s1
        close(dot(b, b)+x1*x1, 1)
        x = -t[i]*delta*(1-2*weights[i])/theta[i].sin()
        assert abs(x) < abs(x1)
        s = dot(axes[i], b)
        s2, x2 = rotate(s, x, n)
        close(s2-s, delta)
        final = [b[j]+(s2-s)*axes[i][j] for j in range(k+1)]
        for j in range(k+1):
            close(final[j], a[i]*e[j])
        close(x2*x2+x1*x1-x*x, eps[i]**2)
        extra = R(2).sqrt()*eps[i]/R(n-1).sqrt()
        assert extra/beta(n).sin() < eps[i]
        prepared.append(final+[extra*int(i == j) for j in range(k)])
    for i in range(k):
        for j in range(k):
            correction = 2*eps[i]**2/(ns[i]-1) if i == j else 0
            close(dot(prepared[i], prepared[j]), a[i]*a[j]+correction)
    return M


def positive_pivots(matrix):
    """Interval Schur elimination certifies strict positive definiteness."""
    A = [row.copy() for row in matrix]
    pivots = []
    for i in range(len(A)):
        p = A[i][i]
        assert p > 0, (i, p)
        pivots.append(p)
        for j in range(i+1, len(A)):
            for l in range(i+1, len(A)):
                A[j][l] -= A[j][i]*A[i][l]/p
    return pivots


def sample_path(ns, ratios):
    """Integrate an explicit rank-one path, including both constant extensions.

    g_i(t)=cos(ratios[i]*omega*t), B=g g^T, with all ratios odd.
    The exact identity sum_i (ratios[i]*omega/v_i)^2=1 gives feasibility.
    """
    k = len(ns)
    assert k == len(ratios) and all(r > 0 and r % 2 for r in ratios)
    v = [2/R(n).sqrt() for n in ns]
    omega = 2/R(sum(n*r*r for n, r in zip(ns, ratios, strict=True))).sqrt()
    T = R.pi()/(2*omega)
    close(sum((ratios[i]*omega/v[i])**2 for i in range(k)), 1)
    w, sigma = R(8), R(1)/8
    d = 1-sigma
    H = (4+1/(sigma*w*w)).sqrt()
    M = pulse_vectors(ns, H)
    eps = [H*z for z in v]
    a = [(1-e*e).sqrt() for e in eps]
    tau = [1/R(n-1).sqrt() for n in ns]
    assert T > d

    def integral_cos(r, phase, lo, hi):
        if r == 0:
            return (hi-lo)*phase.cos()
        c = r*omega
        return ((c*hi+phase).sin()-(c*lo+phase).sin())/c

    def product(i, j, t, lag):
        # Average of g_i(s) g_j(s+lag), s from t-w to t.
        # Both components equal one for negative arguments and zero past T.
        lo = t-w
        total = (t.min(-lag)-lo).max(0)
        r, q = ratios[i], ratios[j]
        phase = q*omega*lag
        left, right = lo.max(-lag), t.min(0)
        if right > left:
            total += integral_cos(q, phase, left, right)
        else:
            assert right <= left
        left, right = lo.max(0), t.min(T-lag)
        if right > left:
            total += (integral_cos(r-q, -phase, left, right)
                      +integral_cos(r+q, phase, left, right))/2
        else:
            assert right <= left
        return total/w

    def primitive2(i, t):
        # Second antiderivative of 1-g_i^2. The extension before zero vanishes.
        c = ratios[i]*omega
        if t <= 0:
            return R(0)
        if t > T:
            return T*T/4-1/(4*c*c)+(t-T)*t/2
        assert t < T
        return t*t/4+((2*c*t).cos()-1)/(8*c*c)

    def state(t):
        B = [[product(i, j, t, R(0)) for j in range(k)] for i in range(k)]
        f = [1-B[i][i] for i in range(k)]
        u = [z.sqrt() for z in f]
        R2 = [eps[i]**2+a[i]**2*f[i] for i in range(k)]
        y = [((1-2*tau[i]**2)*R2[i]).sqrt() for i in range(k)]
        modified = [[a[i]*a[j]*B[i][j]+(2*tau[i]**2*R2[i] if i == j else 0)
                     for j in range(k)] for i in range(k)]
        for i in range(k):
            close(y[i]**2, 1-modified[i][i])
        return modified, u, y, R2

    steps = ceil_int((T+w)/d)
    minimum = R(1)
    A, u, y, R2 = state(R(0))
    for step in range(steps):
        t = d*step
        B, un, yn, Sn2 = state(t+d)
        q = [tau[i]*(y[i]+yn[i]) for i in range(k)]
        C = [[product(i, j, t, d) for j in range(k)] for i in range(k)]
        Z = [[(B[i][j]-A[i][j]+a[i]*a[j]*(C[i][j]-C[j][i]))/2
              for j in range(k)] for i in range(k)]
        schur = [[(A[i][j]+B[i][j])/2-(q[i]**2/4 if i == j else 0)
                  -sum(Z[i][l]*Z[j][l]/q[l]**2 for l in range(k))
                  for j in range(k)] for i in range(k)]
        # This checks a single joint Gram witness for all directions at once.
        for pivot in positive_pivots(schur):
            minimum = minimum.min(pivot)
        for i, n in enumerate(ns):
            m = (u[i]+un[i])/2
            avg = (primitive2(i, t+d)-primitive2(i, t+d-w)
                   -primitive2(i, t)+primitive2(i, t-w))/(w*d)
            bound = m*m+v[i]*m/(3*w)+3*v[i]**2/4
            assert avg < bound and q[i] > tau[i]*abs(y[i]-yn[i])
            assert a[i]**2*d*d*bound+v[i]**2 < q[i]**2/(4*tau[i]**2)
            assert abs(Sn2[i].sqrt()-R2[i].sqrt()) < v[i]*d
            # Convert the midpoint witness to the input-increment Gram.
            Xii = Z[i][i]-q[i]**2/2
            close(4*(n-1)*y[i]**2*q[i]**2, (n*q[i]**2+2*Xii)**2)
            move = (beta(n).cos()-1)*Xii/q[i]+beta(n).sin()*y[i]
            close(move, q[i])
        A, u, y, R2 = B, un, yn, Sn2
    for i in range(k):
        assert A[i][i] < R(4)/ns[i]
        for j in range(i):
            close(A[i][j])
    print("Path", ns, "ratios", ratios, "queries", 2*M+1+steps,
          "minimum Schur pivot", minimum.str(9))


def group_check(rows):
    """Combine orthogonal unit terminal columns and recover all addresses.

    rows stores (length, multiplicity). Every expression uses only these counts.
    """
    s = sum(z*r for z, r in rows)
    largest = max(z for z, _ in rows)
    square = sum(r*z*z for z, r in rows)
    assert square <= largest*s
    prefix2 = R(0)
    for n, count in rows:
        v = 2/R(n).sqrt()
        theta = (v/beta(n)).acos()
        assert 0 < theta < beta(n)/2
        prefix2 += count*(theta/v)**2
    assert prefix2.sqrt() < R.pi()*R(sum(r for _, r in rows)).sqrt()/4
    if s == 1:
        return
    # The extremal terminal norm is sqrt(sum n_i^2)/s for these lengths.
    amp = R(square).sqrt()/s
    remaining = amp.asin()
    assert remaining*R(s).sqrt()/2 < R.pi()*R(largest).sqrt()/4
    b = beta(s)
    turns = ceil_int(remaining/b)
    angle = amp.acos()+(turns-1)*b
    signed = b.cos()*angle.cos()/b.sin()
    assert abs(signed) < angle.sin()
    close(b.cos()*angle.cos()-b.sin()*signed)
    final = 1/(R(s).sqrt()*b.sin())
    assert 0 < final < 1
    result = b.sin()*final
    close(result**2-(1-result**2)/(s-1))
    assert turns+1 < R.pi()*R(largest).sqrt()/4+3
    print("Group", s, "addresses, largest member", largest, "recovery", turns+1)


def estimate_case(rows, uniform):
    """Exercise both choices of w and all three grouping branches.

    T is the explicit common-axis feasible duration, not a numerical optimum.
    """
    K = sum(r for _, r in rows)
    N = sum(z*r for z, r in rows)
    assert K >= 2 and N >= K
    T = R.pi()*R(N).sqrt()/4
    w = R(N).root(4) if uniform else R(K).sqrt().max((K*T).root(5))
    sigma = (w/T).min(R(1)/4)
    H2 = 4+1/(sigma*w*w)
    if uniform:
        assert H2 < 8
        L = ceil_int(400*R(N).sqrt())
    else:
        assert K*H2 < 9*w*w
        Mstar = ceil_int(2*(K*H2).sqrt())
        assert Mstar < 7*w
        L = 4*Mstar**2
    small = sum(r*z for z, r in rows if z < L)
    left = sum(r for z, r in rows if z >= L)
    k = left+int(small >= L)
    if small == 0:
        mode = "none"
        recovery = R(0)
    elif small < L:
        mode = "early"
        recovery = R.pi()*R(L).sqrt()/4+2
    else:
        mode = "merged"
        recovery = R.pi()*R(L+4).sqrt()/4+3
        square = sum(r*z*z for z, r in rows if z < L)
        assert square < L*small
        # Maximal final length after diagonal correction, round (4).
        correction = R(square)/(small*small)+R(2)/(small-1)
        assert correction < R(L+4)/small
    if uniform:
        assert k*L <= N+L
        reverse = R.pi()/4*((R(N)/L+1).sqrt()+R(L).sqrt())
        assert reverse < 20*w
    if k:
        M = ceil_int(2*(k*H2).sqrt())
        assert M < 7*w and 4*M*M <= L
        assert (T+w)/(1-sigma) < T+R(8)*w/3
        total = 2*M+1+ceil_int((T+w)/(1-sigma))+recovery
    else:
        total = recovery
    assert total < T+40*w
    return mode


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    ctx.prec = 256
    pulse_samples()
    sample_path((256, 391, 1024), (1, 3, 5))
    sample_path((300, 500, 650), (1, 1, 1))
    sample_path((1100, 1400, 2500, 3600), (3, 1, 1, 3))
    # The last instance represents 10^8 singleton blocks without expanding them.
    for group in (
        ((1, 1),), ((1, 2),), ((1, 5),), ((2, 4), (5, 2), (17, 3)),
        ((1, 777), (200, 37), (600, 23)), ((1, 10**8),),
    ):
        group_check(group)
    cases = (
        ((1, 2),), ((1, 999),), ((1, 10**8),),
        ((1, 2), (3, 4), (10**8, 1), (2*10**8, 1)),
        ((10**8, 1), (2*10**8, 1)),
        ((9000, 1500), (10**7, 3)), ((6, 5000), (992, 25000), (10**7, 5)),
    )
    for uniform in (False, True):
        modes = [estimate_case(case, uniform) for case in cases]
        assert set(modes) == {"none", "early", "merged"}
        print("Uniform" if uniform else "K-dependent", "group decisions", modes)
    print("PASS: two pulses, one-step Gram witnesses, regrouping and error estimates.")


if __name__ == "__main__":
    main()
