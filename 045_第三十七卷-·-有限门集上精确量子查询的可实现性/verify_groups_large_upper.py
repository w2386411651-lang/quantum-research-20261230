"""Explicit T-query upper certificates for S = 98,301,600 and K <= 1,312.

See capacity-groups-crossover.md, equations (3), (4), (5).
Requires Python 3.11+ and python-flint 0.9.0. No optimisation or input files.
"""
from math import isqrt
from pathlib import Path
import sys

try:
    from flint import arb as R, ctx
except ImportError:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / ".research-deps"))
    from flint import arb as R, ctx


S = 98_301_600
T = 7787
LIMIT = 1312


def prove(K, h, g, p):
    """Enclose the two strict margins -x and G of equation (4)."""
    assert 2 <= K <= LIMIT and S % K == 0 and S // K >= 2
    d = R(K - 1).sqrt() * h
    c = (1 - R(K) / S).sqrt()
    kappa = (K - 1) * h
    a = 4 * kappa / (p + 3 * kappa)
    assert 0 < kappa < p and 0 < a < 1
    omega = a / S  # eta = a exactly
    xi = (5 - (2 - a)**2) / 4
    assert R(1)/4 < xi < 1

    # Equation (5) at i = T-2. The sine of i*gamma stays positive
    # throughout the prefix, so the closed form uses unsigned lengths.
    gamma = 2 * (g * omega.cos()).acos()
    assert 0 < T * gamma < 2 * p
    mu = (gamma / 2).sin()
    rho = g * omega.sin() / mu
    phi = 2 * (T - 2) * omega
    angle = (T - 2) * gamma
    x = phi.cos() * angle.cos() + rho * phi.sin() * angle.sin()
    y = phi.sin() * angle.cos() - rho * phi.cos() * angle.sin()
    length = h * angle.sin() / (g * mu)
    q, z = d * length, c * length
    assert q > 0 and z > 0
    assert (x*x + y*y + q*q + z*z).contains(1)

    # Equation (3), with the modified coefficient only at i = T-1.
    for i, coeff in ((T-1, xi), (T, R(1))):
        theta = (2*i - 1) * omega
        u, v = theta.cos(), theta.sin()
        amp = h*(u*x + v*y) + d*coeff*q + c*z
        x -= 2*h*amp*u
        y -= 2*h*amp*v
        q = ((coeff*q - 2*d*amp)**2 + (1 - coeff**2)*q*q).sqrt()
        z = abs(z - 2*c*amp)
        assert q >= 0 and z >= 0
        assert (x*x + y*y + q*q + z*z).contains(1)

    G = (K - 1)*(x*x + y*y - x) - q*q
    assert -x > R(2838)/10**14 and G > R(2665)/10**12, (K, x, G)

    # Exact finishing weights for mixing with idling, then with
    # the zero-mean decision algorithm. The identities are algebraic,
    # not inferred from interval overlap. Intervals certify the signs.
    alpha = 1 / (1 - x)
    overlap = alpha * G / (K - 1)
    weight = 1 / (1 + (S - 1)*overlap)
    assert 0 < alpha < 1 and 0 < weight < 1
    assert (alpha*x + (1-alpha)).contains(0)
    direct = alpha * (x*x + y*y - q*q/(K-1)) + (1-alpha)
    assert (direct - overlap).contains(0)
    assert (weight*overlap - (1-weight)/(S-1)).contains(0)
    return -x, G


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    ctx.prec = 256
    h = 1 / R(S).sqrt()
    g = (1 - R(1)/S).sqrt()
    p = R.pi() / 2
    beta = 2 * h.asin()
    assert (T-1)*beta < p < T*beta
    # Final dilution for the zero-mean decision algorithm
    # in capacity-unequal-locate.md, section 3.
    last = (T-1)*beta
    lam = beta.cos()*last.cos() / (beta.sin()*last.sin())
    assert 0 < lam < 1
    assert (beta.cos()*last.cos() - lam*beta.sin()*last.sin()).contains(0)

    divisors = sorted({k for j in range(1, isqrt(S)+1) if S % j == 0
                       for k in (j, S // j) if k >= 2})
    cases = [k for k in divisors if k <= LIMIT]
    assert len(cases) == 104 and len(divisors) == 359
    assert cases[-1] == LIMIT and divisors[len(cases)] == 1332
    results = {k: prove(k, h, g, p) for k in cases}
    print(f"S={S} T={T} count={len(results)} total={len(divisors)}")
    print("S*delta", (S * (T*beta - p)).str(20))
    for j, name in enumerate(("-x", "G")):
        key = min(cases, key=lambda k: results[k][j])
        val = results[key][j]
        assert all(val < results[k][j] for k in cases if k != key)
        print(f"minimum {name} at K={key}, n={S//key}", val.str(20))
    print(f"PASS: exact depth {T} for all divisors 2 <= K <= {LIMIT}")


if __name__ == "__main__":
    main()
