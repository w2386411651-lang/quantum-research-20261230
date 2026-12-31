"""Finite lower certificate for one queryable large block and K equal small blocks.

See capacity-access-lower.md, (9). Run with Python 3.11+ and python-flint
0.9.0. No input files, optimisation or floating-point search required.
"""
from math import isqrt
from pathlib import Path
import sys

try:
    from flint import arb as R, ctx
except ImportError:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / ".research-deps"))
    from flint import arb as R, ctx


def certificate(S, A, K0, T, r):
    """Evaluate both sides of (9) for d0^2=(K0-1)/S."""
    assert A > S >= K0 >= 2 and r > 0 and 2*r < T
    p = R.pi()/2
    h = 1/R(S).sqrt()
    beta = 2*h.asin()
    L = T*beta
    delta = L-p
    assert L-beta < p < L and 0 < delta < beta/2
    lam = 2*(1/R(A).sqrt()).asin()/beta
    assert 0 < lam < 1
    E = p*(1-lam**2)/4 + (1+lam**2)*(2*p*lam).sin()/(8*lam)
    Vp = (p*lam).sin()/lam - 2*E
    assert E > 0 and 0 < Vp < p

    # Terminal estimates and full small-side residual, (4)-(6).
    bstar = (delta/E).sqrt()
    X = (bstar+delta)*(Vp*bstar+(2*p*delta).sqrt()+lam*delta)
    Gamma = (X+delta.sin())/delta.cos()
    hs = (beta-delta)/2
    d02 = R(K0-1)/S
    budget = (delta+E*delta*(2*bstar+delta))/(hs*d02)
    Z = E*h*h/(hs*d02)
    assert X > 0 and Gamma > 0 and budget > 0 and Z > 0

    # Collect coefficients of q_0^2,...,q_{2r}^2 in the weighted sum.
    ell = h/(1-h*h).sqrt()
    a = [R(0) for _ in range(2*r+1)]
    a[0] = Z
    mid = []
    lhs = R(0)
    for i in range(1, 2*r+1):
        j = (i-1)//2
        v = R((r-j)*(r-j+1))/(r*(r+1))
        t = L - R(2*i-1)*beta/2
        assert beta/2 < t < p
        s = t.sin()
        zeta = ell*t.cos()/s
        assert s > 0 and 0 < zeta < 1
        mid.append(s)
        a[i-1] += v*(1-zeta)/2
        a[i] += v*(1+zeta)/2
        lhs -= v*(1-zeta*zeta)*s*s

    assert a[-1] > 0
    for j in range(r):
        u, v = a[2*j], a[2*j+1]
        assert u > 0 and v > 0
        P = 4*u*v/(u+v)
        assert 0 < P < 4
        lhs += P*mid[2*j]**2

    H = ell*(2*Gamma/beta).sqrt()/mid[-1]
    rhs = budget + 2*H*budget.sqrt() + H**2 + 4*(X+delta.sin())/h
    print("S*Delta", (S*delta).str(14), "lambda", lam.str(14), "E", E.str(14))
    print("X", X.str(14), "budget", budget.str(14), "Z", Z.str(14), "H", H.str(14))
    print("left", lhs.str(14), "right", rhs.str(14), "gap", (lhs-rhs).str(14))
    return lhs, rhs


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    ctx.prec = 192
    S, A, K0, T, r = 98_301_600, 147_452_400, 3936, 7787, 1000
    assert S == K0*24_975 and 2*A == 3*S
    lhs, rhs = certificate(S, A, K0, T, r)
    assert lhs > R(66486)/100000
    assert rhs < R(66158)/100000
    assert lhs-rhs > R(328)/100000

    # For every K >= K0 dividing S, d^2=(K-1)/S is at least d0^2.
    divisors = sorted({k for j in range(1, isqrt(S)+1) if S % j == 0
                       for k in (j, S // j) if k >= 2})
    excluded = [k for k in divisors if k >= K0]
    assert len(divisors) == 359 and divisors[142:144] == [3700, K0]
    assert len(excluded) == 216 and excluded[-1] == S
    print(f"PASS: S={S}, A>={A}, K>={K0} dividing S, "
          f"{len(excluded)} cases, exact depth={T+1}")


if __name__ == "__main__":
    main()
