"""Reproduce para-gap.md with the Python standard library.

python verify_gap.py          exact arithmetic for section 6
python verify_gap.py --scan   also run the floating-point checks in section 7

No external data, third-party packages, or output files are needed.
"""

import argparse
import math
from fractions import Fraction as Q


def depth(K, n, m, local):
    """Find the first angle crossing with exact integer arithmetic.

    At round j, (X,Y)/D = (cos(2ja), tan(a) sin(2ja)), sin(a)^2=m/size.
    The local test is cos((2j+1)a)/cos(a) <= cos(phi_c).
    The global test is cos((2j+1)a)/cos(a) <= 0.
    """
    size = n if local else K*n
    j, X, Y, D = 0, 1, 0, 1
    threshold = K-2 if local else 0
    while 2*(K-1)*(X-Y) > threshold*D:
        X, Y = (size-2*m)*X - 2*(size-m)*Y, 2*m*X + (size-2*m)*Y
        D *= size
        j += 1
    return j


def ten_blocks():
    """All radicals are represented by their rational coefficients."""
    K, n, m, T = 10, 18, 5, 4
    k, N = K-1, K*n
    L, a2 = Q(N, m), Q(k, K)
    M2 = L-K
    assert L == 36 and M2 == 26
    ell, G = depth(K, n, m, True), depth(K, n, m, False)
    assert (ell, G) == (1, 5)
    # Pair j stores cos(2j theta) and sin(2j theta)/sqrt(35).
    c, y = 1-2/L, 2/L
    pairs = [(Q(1), Q(0))]
    for _ in range(G):
        x, z = pairs[-1]
        pairs.append((c*x - (L-1)*y*z, y*x + c*z))
    assert all(x*x+(L-1)*z*z == 1 for x, z in pairs)
    assert pairs[4][0] == Q(3007, 13122) > Q(1, 6)
    assert -Q(1, 6) < pairs[5][0] == -Q(12223, 118098) < Q(1, 6)
    t = T-ell
    ca, sa = pairs[t]
    cprev, sprev = pairs[t-1]
    assert (ca, sa) == (Q(391, 729), Q(104, 729))
    assert cprev == Q(127, 162)

    cd = 1-2*Q(m, n)
    assert cd == Q(4, 9) == Q(K-2, 2*k)
    A, C = (K-2+2*cd)/K, (K-2-2*k*cd)/K
    B2 = 4*(1-cd**2)/K
    W2 = B2 + C**2/k
    j = m % K
    H_low = Q(j*(K-j), m*(N-m))
    assert A == Q(8, 9) and C == 0 and B2 == W2 == Q(26, 81)
    assert C**2/(k*W2) == 0 and H_low == Q(1, 35)

    # At alpha_0, p is a multiple of sqrt(65), r of sqrt(10), and s=0.
    p, r = Q(1, 15), Q(4, 15)
    p2, r2 = 65*p**2, 10*r**2
    assert p2 == a2*W2 and r2 == a2*A**2 and p2+r2 == 1
    assert cprev**2 > p2 > ca**2 > 0 and cprev > ca > 0
    correction = p2-ca**2
    assert correction == Q(3232, 2657205)
    # sqrt(26)*sqrt(10) = 2 sqrt(65), sqrt(26)*sqrt(65) = 13 sqrt(10).
    g = 2*(p+2*r)/L
    pf, sf, rf = p-g, g, 13*g-r
    assert pf == sf == p/2 and rf > 0
    assert 65*(pf**2+k*sf**2)+10*rf**2 == 1

    # D, Dplus, eta, lambda, F, Cg, Bg, epsilon below omit sqrt(65).
    D0, D1 = A/(65*p), -Q(1, 12)
    assert D1 < 0 and 65*D1**2*r2 == W2
    D0plus, D1plus = 1/(65*pf), -1/(65*k*sf)
    deltas = D0plus-D0, D1plus-D1, -D1
    eta = 2*(A-C-Q(26, 9))/(65*L*g)
    assert min(deltas) > 0 and eta == D1plus < 0
    assert Q(K-2, k) - 65*eta*p > 0
    gap = D0-D1
    assert gap == Q(15, 52) and deltas[1] == Q(5, 156)
    U = 2*sprev/y
    assert H_low*(L-1) == 1
    Dg = sa  # h_- = sa when the factor sqrt(H_low)*sqrt(35) cancels.
    V = N*Dg/(2*cprev)
    lam = 2*ca*gap
    F = 1/(65*deltas[1])  # h=s=0
    Cg, Bg = U/(65*lam)+F, V/(65*lam)
    assert (U, V, F) == (Q(34, 9), Q(2080, 127), Q(12, 25))
    assert (Cg, Bg) == (Q(384, 575), Q(202176, 248285))
    assert Dg == Q(104, 729) < Cg/(2*Bg) == Q(2159, 5265)
    eps = Dg**2/(65*Cg)
    eps0 = eps-gap*correction
    assert eps0 == Q(4891, 41452398) > 0
    loss = a2**2 * (65*pf**2) * (65*eps0**2)
    assert loss == Q(23921881, 451887258369600) > Q(529, 10**10)

    # Scaling n and m by q preserves the angles. The two residue classes
    # give H_-(q) = 0 or H_low/q^2. For odd q>=3 the latter is <= H_low/9.
    assert 2*m == K and j == m
    cutoff = 1-A**2*ca**2/(B2*(1-ca**2))
    assert H_low > cutoff == Q(909, 153790) > H_low/9 == Q(1, 315)
    print(f"Exact: ell={ell}, G={G}, epsilon_0=({eps0})*sqrt(65)")
    print(f"Exact: 1-P_4 >= {loss} > 5.29e-8, H_- cutoff={cutoff}")
    print("PASS section 6: 5 rounds at q=1, 4 rounds for all integer q>=2")


def coefficients(K, phi):
    z = math.cos(phi)
    return ((K-2+2*z)/K, 2*math.sin(phi)/math.sqrt(K),
            (K-2-2*(K-1)*z)/K)


def rotate(K, L, M, p, s, r):
    g = 2*(p-(K-1)*s+M*r)/L
    return p-g, s+g, M*g-r


def scan(label, blocks, expected):
    """Check the positive-gap bound against an attainable path, not an optimum."""
    tol = 1e-11
    count = longer = linear = near_zero = 0
    for K in blocks:
        k = K-1
        a = math.sqrt(k/K)
        for n in range(2, 76):
            N = K*n
            for m in range(1, n):
                L = N/m
                M = math.sqrt(L-K)
                delta = 2*math.asin(math.sqrt(m/n))
                d = 2*math.asin(math.sqrt(m/N))
                ell = depth(K, n, m, True)
                G = depth(K, n, m, False)
                A, B, C = coefficients(K, ell*delta)
                Ap, Bp, Cp = coefficients(K, (ell-1)*delta)
                W = math.sqrt(B**2+C**2/k)
                j = m % K
                H_low = j*(K-j)/(m*(N-m))
                H_star = C**2/(k*W**2)
                if H_low-H_star <= tol:
                    continue
                for T in range(ell+1, G):
                    case = K, n, m, T
                    t = T-ell
                    alpha = t*d
                    p, sa = math.cos(alpha), math.sin(alpha)
                    v = A*p-W*sa
                    near_zero += abs(v) < tol
                    if v < 0:
                        continue
                    count += 1
                    longer += t > 1
                    s, r = -C*sa/(k*W), B*sa/W
                    h, h_low = math.sqrt(k)*abs(s), math.sqrt(H_low)*sa
                    pf, sf = (p+s+v)/2, (p+s-v)/2
                    pp, sp, rp = rotate(K, L, M, p, s, r)
                    g = p-pp
                    assert min(pp, sp, rp, g, pf, sf) > 0, case
                    D0, D1 = A/p, -W/sa
                    D0p, D1p, D2p = Ap/pp, Cp/(k*sp), -Bp/rp
                    d0, d1, d2 = D0p-D0, D1p-D1, D2p-D1
                    eta = 2*(A-C-M*B)/(L*g)
                    b10 = ((K-2)/k-eta*(p+s))/g
                    assert min(d0, d1, d2, b10, -eta) > 0, case

                    lam = 2*p*(D0-D1)
                    U = 2*math.sin((t-1)*d)/math.sin(d)
                    V = N*h_low/(2*math.cos((t-1)*d))
                    F = ((1-h*h)**2/d1 + h*h*(1-h*h)/min(d0, d2)
                         + ((1-h*h)*s*s+h*h*p*p)/(g*g*b10))
                    Cg, Bg, Dg = U/lam+F, V/lam, h_low-h
                    assert min(Cg, Bg, Dg, lam) > 0, case
                    u = min(Dg, Cg/(2*Bg))
                    linear += u < Dg
                    eps = u**2/Cg + (Dg-u)/Bg
                    assert eps > 0, case
                    bound = a*a*max(v*v+v*eps, (v+pf*eps/(1/a+v))**2)
                    assert bound > a*a*v*v-tol, case

                    # Use the most balanced allocation in the global prefix.
                    # Choose the sign minimizing the signed endpoint difference.
                    x = p
                    y = -math.copysign(h_low/math.sqrt(k), C)
                    z = math.sqrt(1-H_low)*sa
                    predicted = A*x+C*y-B*z
                    for _ in range(ell):
                        x, y, z = rotate(K, L, M, x, y, z)
                    assert abs(x-y-predicted) < tol, case
                    assert abs(x*x+k*y*y+z*z-1) < tol, case
                    # If x^2<=y^2 a coherent mixture with the idle path works.
                    feasible_loss = a*a*max(0, abs(x)-abs(y))**2
                    assert bound <= feasible_loss+tol, (case, bound, feasible_loss)

    print(f"{label}: selected={count}, t>1={longer}, u<D_g={linear}, "
          f"abs(v)<1e-11={near_zero}")
    assert (count, longer, near_zero) == expected, label
    return linear


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scan", action="store_true",
                        help="also reproduce the two floating-point scans in section 7")
    args = parser.parse_args()
    if not __debug__:
        parser.error("keep assertions enabled (do not use -O)")
    ten_blocks()
    if args.scan:
        scan("development", (3, 4, 8, 16), (4673, 3620, 0))
        linear = scan("check", (5, 6, 7, 11, 32, 64), (18060, 15839, 0))
        assert linear == 991
        print("PASS section 7: floating-point diagnostic only")


if __name__ == "__main__":
    main()
