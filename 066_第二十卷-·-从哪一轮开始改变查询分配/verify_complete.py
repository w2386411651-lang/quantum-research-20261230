"""Independent numerical audit of complete.md. Only Python's standard library.

python verify_complete.py               # n <= 150, plus stress cases
python verify_complete.py --limit 300   # enlarge both rectangular scans

The cutoff and H_- > H_* selection use integers. The construction and dual
checks use binary64; these checks are diagnostics, not proofs. Sampled exact
comparisons call the local full_curve.py, single_rational.py and two_exact.py.
There are no output files.
"""
import argparse
from collections import Counter
from fractions import Fraction
from math import acos, asin, atan2, ceil, copysign, cos, hypot, pi, sin, sqrt

DEV = (3, 4, 8, 16)
CHECK = (5, 6, 7, 11, 32, 64)
NINE = ((16,31,2,11), (6,65,2,9), (7,54,2,9), (11,63,5,8),
        (32,27,7,8), (32,54,14,8), (32,63,2,23), (10,7,2,4), (10,63,2,13))
EPS = 1e-10
worst = 0.0


def close(a, b, scale=1.0):
    global worst
    error = abs(a-b)/max(scale, abs(a), abs(b))
    assert error < EPS, (a, b, scale, error)
    if error > worst:
        worst = error


def cutoff(K, n, m):
    """Exact local cutoff, sign of C, and comparison of the three ratios.

    x/d = cos(l*delta), y/d = sin(l*delta)/sqrt(m*(n-m)).
    Test the first upper half-integer crossing, including a tie.
    """
    k = K-1
    x, y, d, ell = 1, 0, 1, 0
    while 2*k*(x-m*y) > (K-2)*d:
        x, y = (n-2*m)*x-2*m*(n-m)*y, 2*x+(n-2*m)*y
        d *= n
        ell += 1
    Cnum = (K-2)*d-2*k*x
    den = Cnum*Cnum+4*k*K*m*(n-m)*y*y
    j = m % K
    assert Cnum*Cnum*(K*n-m) <= den*k*m
    sign = den*j*(K-j)-Cnum*Cnum*m*(K*n-m)
    return ell, Cnum, sign


def layer_masses(groups):
    """Explicit projection on full address space, compressed by equal entries.

    Entries are amplitudes in units of the uniform address amplitude. Each
    tuple gives fraction of blocks, fraction hit in each, and the two values
    at hit and unhit addresses. No three-dimensional invariance is used.
    """
    means = [t*x+(1-t)*y for _, t, x, y in groups]
    mean = sum(w*a for (w, _, _, _), a in zip(groups, means))
    between = sum(w*(a-mean)**2 for (w, _, _, _), a in zip(groups, means))
    within = sum(w*t*(1-t)*(x-y)**2 for w, t, x, y in groups)
    return mean, between, within


def balanced(K, n, m, p, u, r, M, low, high, f):
    """Build v1,v2, reflect the chosen f, and check Sec. 3 independently."""
    q, j = divmod(m, K)
    counts = [((K-j)/K, q/n), (j/K, (q+1)/n)]
    uniform = [(w, t, -1, 1) for w, t in counts]
    a, u2, r2 = layer_masses(uniform)
    close(a, p)
    close(u2, u*u)
    close(r2, r*r)
    close(u2/(u2+r2), low)
    a0, a1, a2 = f
    groups = []
    for w, t in counts:
        ti = 1-2*t
        assert ti >= 0
        base = a0+a1*(ti-p)/u
        groups.append((w, t, -(base+a2*(-1-ti)/r), base+a2*(1-ti)/r))
    d, between, within = layer_masses(groups)
    close(d, p*a0+u*a1+r*a2)
    close(d*d+between+within, a0*a0+a1*a1+a2*a2)
    assert within > 0
    H = between/(between+within)
    b0, b1 = a0-a1*p/u, a1/u-a2/r
    Q0 = 2-2*(2*q+1)/n
    assert b0 > 0 and b1 > 0 and b1/b0 <= 1/(M*r)+EPS

    def odds(x):
        var = sum(4*w*t*(1-t)*(1+x*(1-2*t))**2 for w, t in counts)
        return u*u*(1+x*Q0)**2/var

    close(between/within, odds(b1/b0))
    close(odds(0), low/(1-low))
    top = odds(1/(M*r))
    assert low-EPS <= H <= top/(1+top)+EPS <= high+2*EPS
    ratio = sqrt(top*(1-high)/high)
    if m < K:
        x = sqrt((n-m)/(n-1))
        bound = sqrt((K-m)/((K-1)*m))*x*(1+1/(2*sqrt((n-m)*(n-1))/n+1-2/n))
        close(ratio, bound)
        assert ratio <= 4/(3*sqrt(2))+EPS
    else:
        L = K*n/m
        bound = sqrt(low/high)*(1+L/(2*(L-1)*(1-low)))
        assert ratio <= bound+EPS and bound < 1
    return groups, H, d, sqrt(between+within)


def splice(groups, H, gamma, delta, beta, P0, Y0, R0):
    """Apply the diagonal sign flip to every address class in (7)."""
    pre = [(w, t, gamma-delta*x, gamma-delta*y) for w, t, x, y in groups]
    a, b, c = layer_masses(pre)
    close(a, cos(beta))
    close(b, H*sin(beta)**2)
    close(c, (1-H)*sin(beta)**2)
    a, b, c = layer_masses([(w, t, -x, y) for w, t, x, y in pre])
    close(a, P0)
    close(b, Y0*Y0)
    close(c, R0*R0)
    close(P0*P0+Y0*Y0+R0*R0, 1)


def switch_continuity(k, L, M, S, p, u, A, B, C, F, G, R, Q):
    """Synthetic equality test, not an extra instance of the search problem.

    At a strict partial point with C != 0 move the length u continuously
    downwards, keeping p fixed and the vector normalized. At Gu = cP the
    passive mass vanishes, and both formulas for d0 must coincide.
    """
    c = abs(C)/sqrt(k)
    lo, hi = 0.0, u
    for _ in range(55):
        mid = (lo+hi)/2
        if G*mid > c*(p+M*sqrt(1-p*p-mid*mid)):
            hi = mid
        else:
            lo = mid
    r = sqrt(1-p*p-mid*mid)
    P, J = p+M*r, M*p-r
    D = hypot(P, sqrt(S)*mid)
    x = ((k-S)*P+L*D*R/Q)/(2*S*sqrt(k))
    close(G*mid, c*P)
    close(x, copysign(mid, C))
    close(Q*D, G*P+S*c*mid)
    close(A*p-c*mid-B*r, (F*J-Q*D)/S)


def step(K, k, M, L, start, end, before, after, g, v, first=False):
    """Full local reflection: potential, adjoint identities, square completion."""
    p, s, r = start
    a, b, c = end
    A, B, C = before
    U, V, W = after
    old = A/p, C/(k*s), -B/r
    new = U/a, W/(k*b), -V/c
    assert p > abs(s) and r > 0 and min(a, b, c, g) > 0
    if first:
        assert old[0] > old[1] > old[2]
    else:
        assert s > 0 and old[2] >= old[1]-EPS
    assert new[2] >= new[1]-EPS
    close(A*p+C*s-B*r, v)
    close(U*a+W*b-V*c, v)
    close(a+b, p+s)
    close(a*a+k*b*b+c*c, 1)
    eta = 2*(A-C-M*B)/(L*g)
    assert eta < 0
    z = (eta*p-A)/g, (C/k-eta*s)/g, (eta*r+B)/(M*g)
    assert z[0] < z[1] and z[1] <= z[2]+EPS and z[2] > 0
    close(z[0]+k*z[1]+M*M*z[2], 0, 1+abs(z[0])+abs(k*z[1])+abs(M*M*z[2]))
    close(z[1]-z[0], ((K-2)/k-eta*(p+s))/g)
    close(z[2]-z[1], ((eta-old[2])*r/M+(eta-old[1])*s)/g)
    for i, val in enumerate((p, -s, r/M)):
        inc = new[i]-old[i]
        assert inc >= -EPS
        close(inc*val, (new[i]-eta)*g)
        close(inc*z[i], (new[i]-eta)*(eta-old[i]))
        if inc == 0:
            close(old[i], eta)
            close(z[i], 0)
    return eta


def cross_check(key, T, probability, branch, stats):
    """Compare with external local implementations only after reconstruction."""
    from full_curve import Curve
    from single_rational import solve as one
    from two_exact import solve as two

    K, n, m = key
    answer = Curve(*key).at(T)
    assert answer.branch == branch, (answer.branch, branch)
    close(float(answer.value()), probability)
    scale = 10**10
    lo = Fraction(max(0, round(probability*scale)-2), scale)
    hi = Fraction(round(probability*scale)+2, scale)
    assert answer.meets(lo) and (hi > 1 or not answer.meets(hi))
    restricted = one(K, n, m, T)
    assert hi > 1 or not restricted.meets(hi)
    stats["single"] += 1
    if T == 2:
        direct = two(*key)
        assert direct.meets(lo) and (hi > 1 or not direct.meets(hi))
        assert direct.meets(1) == answer.meets(1)
        stats["two"] += 1


def check(key, stats, pinned=None):
    K, n, m = key
    stats["triples"] += 1
    ell, Cnum, test = cutoff(*key)
    if test <= 0:
        stats["H_equal" if test == 0 else "H_below"] += 1
        return
    k, N, L = K-1, K*n, K*n/m
    theta, delta = asin(sqrt(1/L)), 2*asin(sqrt(m/n))
    limit = ceil(pi/(4*theta)-.5)
    # Stable at the only rational L giving an integral global cutoff (L=4).
    if K*n == 4*m:
        limit = 1
    if ell+1 >= limit:
        stats["empty"] += 1
        return
    stats["active"] += 1
    if m > K:
        stats["m>K"] += 1
    stats["max_m"] = max(stats["max_m"], m)
    M, sk, sk0 = sqrt(L-K), sqrt(k), sqrt(K)
    S = L-k
    j = m % K
    low, high = j*(K-j)/(m*(N-m)), k/(L-1)

    def coeff(t):
        angle = t*delta
        return (K-2+2*cos(angle))/K, 2*sin(angle)/sk0, (K-2-2*k*cos(angle))/K

    functions = [coeff(i) for i in range(ell+1)]
    A, B, C = functions[ell]
    A1, B1, C1 = functions[ell-1]
    c = abs(C)/sk
    Hstar = c*c/(c*c+B*B)
    assert 0 <= Hstar <= low+EPS and low <= high/2+EPS
    assert (ell-.5)*delta-EPS <= acos((K-2)/(2*k)*cos(delta/2)) <= (ell+.5)*delta+EPS
    assert 0 < ell*delta < pi and C1 < 0 and A1 > 0 and B1 >= 0
    if Cnum == 0:
        close(C, 0)
        C = c = 0.0
    else:
        assert C*Cnum > 0
    close(A*A+B*B+c*c, K/k)
    p, u = 1-2/L, 2*sqrt(j*(K-j))/N
    r = sqrt(4*(L-1)/L**2-u*u)
    close(u*u/(1-p*p), low)
    F, G, R = M*A+B, M*B-A, A1+M*B1
    J, P = M*p-r, p+M*r
    Q, D = hypot(G, sqrt(S)*c), hypot(P, sqrt(S)*u)
    close(D*D, S-J*J)
    close(F, M*A1-B1)
    close(Q*Q, R*R+S*C1*C1/k)
    close(F*F+Q*Q, S*K/k)
    close(R, ((S-k)*G+2*S*C)/L)
    assert L > max(10, 1.5*k) and min(p, u, r, A, G, F, J, R) > 0
    assert abs(S-k)*u < sk*P
    assert u <= 2*sk/L+EPS and r >= 2*M/L-EPS
    close(S*(A*p-c*u-B*r), F*J-G*P-S*c*u)

    full = G*u <= c*P
    branch = "complete" if full else "partial"
    stats[branch] += 1
    if abs(G*u-c*P) < 1e-11:
        stats["near_switch"] += 1
    if full:
        assert c > 0
        f = A, -c, -B
        d0 = A*p-c*u-B*r
    else:
        f = M, 0, -1
        d0 = (F*J-Q*D)/S
        lam, mu = atan2(D, J), atan2(Q, F)
        close(d0, sqrt(K/k)*cos(lam+mu))
        t0 = D*C/(sk*Q)
        x = ((k-S)*P+L*D*R/Q)/(2*S*sk)
        close(u*u-t0*t0, (G*G*u*u-c*c*P*P)/(Q*Q))
        close((D*G/Q)**2-P*P, S*(u*u-t0*t0))
        close(x, t0+(S-k)*(u*u-t0*t0)/(2*sk*(D*G/Q+P)))
        assert abs(t0) < u and abs(x) < u
        assert abs(x-t0) <= u-abs(t0)+EPS
        if c > 0:
            switch_continuity(k,L,M,S,p,u,A,B,C,F,G,R,Q)
            stats["synthetic_switch"] += 1
    groups, H, d, df = balanced(K, n, m, p, u, r, M, low, high, f)
    B0 = sqrt(K/k-d0*d0)
    close(d, d0 if full else J)
    close(df, B0 if full else D)
    if d0 <= 0:
        stats[branch+"_nonpositive_d0"] += 1
    prev = 1-k/K*max(0.0, A)**2
    first_success = None
    sample = (K*17+n*31+m*13) % 19 == 0
    for T in range(ell+1, limit):
        stats["budgets"] += 1
        alpha = 2*(T-ell-1)*theta
        v = d0*cos(alpha)-B0*sin(alpha)
        prob = 1-k/K*max(v, 0)**2
        assert prev-EPS <= prob <= 1
        prev = prob
        envelope = A*cos(alpha+2*theta)-hypot(B,c)*sin(alpha+2*theta)
        assert max(v, 0)+EPS >= max(envelope, 0)
        if v > 0:
            beta = alpha
            stats[branch+"_positive"] += 1
        elif d0 > 0:
            beta = atan2(d0, B0)
            stats[branch+"_reduced"] += 1
        else:
            beta = 0.0
            stats[branch+"_idle"] += 1
        if v <= 0 and first_success is None:
            first_success = T
        assert 0 <= beta <= alpha+EPS
        target_v = d0*cos(beta)-B0*sin(beta)
        close(max(target_v, 0), max(v, 0))
        if v <= 0:
            close(target_v, min(d0, 0))
        delta0 = sin(beta)/df
        gamma = cos(beta)+d*delta0
        P0, Y0, R0 = (gamma*p-delta0*f[0], gamma*u-delta0*f[1], gamma*r-delta0*f[2])
        splice(groups, H, gamma, delta0, beta, P0, Y0, R0)
        assert min(P0, Y0, R0) > 0
        assert gamma > 0
        close(p*P0+u*Y0+r*R0, cos(beta))
        if full:
            s = -copysign(Y0/sk, C)
            assert P0+s > 0
            close(A*P0+C*s-B*R0, target_v)
            active, passive = -sk*s, 0.0
            if d0 > 0:
                assert P0 > abs(s)
            if v > 0:
                assert c/B < Y0/R0 <= u/r+EPS and u/r <= sk/M+EPS
                if delta0 > 0:
                    Z0 = 1/delta0
                    inverse = 0
                    for orig, end, coeff0 in zip((p,u,r),(P0,Y0,R0),f):
                        weight = coeff0/end+Z0
                        assert weight > 0
                        close(weight*end, Z0*gamma*orig)
                        inverse += orig*orig/weight
                    close(inverse, cos(alpha)/(Z0*gamma))
                    close(Z0*gamma*cos(alpha)-Z0, v)
        else:
            Z, W = J*cos(beta)-D*sin(beta), D*cos(beta)+J*sin(beta)
            close(v, sqrt(K/k)*cos(lam+mu+alpha))
            close(target_v, (F*Z-Q*W)/S)
            close(W, gamma*D)
            close(P0+M*R0, gamma*P)
            close(M*P0-R0, Z)
            close(Z*Z+W*W, S)
            assert Z > 0 and W > 0
            active, passive = gamma*x, gamma*gamma*(u*u-x*x)
            assert passive > 0
        # Apply the actual single-block reflection and add the inactive mass.
        close(active*active+passive, Y0*Y0)
        g = 2*(P0+sk*active+M*R0)/L
        p1 = P0-g
        s1 = sqrt((active-sk*g)**2+passive)/sk
        r1 = M*g-R0
        close(p1*p1+k*s1*s1+r1*r1, 1)
        if full:
            close(abs(s+g), s1)
            if d0 <= 0:
                s1 = s+g
            else:
                assert s+g > 0
                close(s+g, s1)
            if v > 0:
                eta = step(K,k,M,L,(P0,s,R0),(p1,s1,r1),functions[ell],functions[ell-1],g,v,True)
                assert eta >= -c/Y0-EPS
                close((eta+c/Y0)*Y0*L*g/2, gamma*(c*P-G*u))
        else:
            close(p1, (M*Z-R*W/Q)/S)
            close(s1, -C1*W/(k*Q))
            close(r1, (Z+M*R*W/Q)/S)
            close(M*p1+r1, Z)
            close(p1-M*r1, -R*W/Q)
            if v > 0:
                h = (F+Q*Z/W)/S
                assert h > 0
                close(C1/(k*s1), -Q/W)
                close(A1+Q*p1/W, M*h)
                close(-B1+Q*r1/W, h)
                close(-Q/W+h*Z, v)
            elif d0 <= 0:
                assert p1+s1 >= p-x/sk-EPS > 0
        assert p1+s1 > 0
        if d0 > 0:
            assert min(p1,s1,r1) > 0
            assert -B1/r1 >= C1/(k*s1)-EPS
        close(A1*p1+C1*s1-B1*r1, target_v)
        # Run every remaining local step. In the d0 <= 0 case all signs
        # are retained, regardless of whether an amplitude crosses zero.
        a, b, c0 = p1, s1, r1
        for i in range(ell-1, 0, -1):
            g = 2*(a-k*b+M*c0)/L
            end = (a-g, b+g, M*g-c0)
            if v > 0:
                step(K,k,M,L,(a,b,c0),end,functions[i],functions[i-1],g,v)
            a,b,c0 = end
        close(a+b, p1+s1)
        close(a-b, target_v)
        close(a*a+k*b*b+c0*c0, 1)
        close(c0, r1*cos((ell-1)*delta)+(p1-k*s1)*B1/2)
        if v > 0:
            assert min(a,b,c0) > 0
            assert c0+EPS >= (r1*A1+p1*B1)/2
            close(1-k/K*(a-b)**2, prob)
        elif d0 > 0:
            close(a, b)
            assert min(a,b,c0) > 0
        else:
            assert a+b > 0 and a*a <= b*b+EPS
            mix = 1/(1+b*b-a*a)
            assert 0 < mix <= 1+EPS
            close(mix*a*a+1-mix, mix*b*b)
        if ((sample and T in (ell+1, limit-1)) or
                (pinned and T in (pinned, pinned-1))):
            cross_check(key, T, prob, branch, stats)
    if pinned is not None:
        assert (first_success or limit) == pinned
        stats["pinned"] += 1


def grid(blocks, limit):
    for K in blocks:
        for n in range(3, limit+1):
            for m in range(2, n):
                yield (K,n,m), None


def stress():
    for K in (67, 101, 257, 1024):
        for n in (7, 19, 37, 63, 89, 113, 147, 151, 167, 189, 227, 257, 300):
            for m in range(2, n):
                yield (K,n,m), None
    # C = 0 at the center of each triple. The offsets exercise small
    # H_- with many active slots per block, without constructing N entries.
    for K, z in ((16,251), (64,63), (256,63), (1024,15)):
        for offset in (-1,0,1):
            yield (K, (K-1)*z+offset, (K//4)*z), None


def run(label, sequence):
    stats = Counter()
    for key, pinned in sequence:
        try:
            check(key, stats, pinned)
        except Exception as exc:
            raise AssertionError((label, key)) from exc
    print(label, dict(sorted(stats.items())), flush=True)
    return stats


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=150, help="maximum n for both full grids")
    args = parser.parse_args()
    if not 3 <= args.limit <= 300:
        parser.error("--limit must be between 3 and 300")
    dev = run("development", grid(DEV, args.limit))
    other = run("cross-check", grid(CHECK, args.limit))
    extra = run("stress", stress())
    nine = run("prior nine", ((row[:3], row[3]) for row in NINE))
    assert nine["pinned"] == 9
    assert extra["max_m"] >= 1000
    assert dev["triples"]+other["triples"] == 5*(args.limit-1)*(args.limit-2)
    print("PASS binary64 diagnostics. Largest scaled equality residual %.4g, tolerance %.4g."
          % (worst, EPS))


if __name__ == "__main__":
    main()
