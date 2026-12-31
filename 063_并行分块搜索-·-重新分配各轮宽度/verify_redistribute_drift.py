"""Strict interval checks for the finite examples in capacity-redistribute-drift.md."""
from pathlib import Path
import sys
try:
    from flint import arb as R, ctx
except ImportError:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / ".research-deps"))
    from flint import arb as R, ctx

# k, n, sign, K, J, b, M, floor(10^6 e), floor(10^6 B)
CASES = (
    (1, 6, -1, 108,  8, 4,  44, 12255, 34159),
    (1, 6,  1, 233, 11, 6,  72, 18931, 25696),
    (2, 6, -1, 220,  8, 3,  93,  9095, 23044),
    (2, 6,  1, 802, 15, 9, 189,  6297, 23887),
    (3, 6, -1, 326,  8, 4, 140, 24298, 29835),
    (3, 6,  1, 344,  8, 4, 148, 12755, 27973),
    (1, 2, -1, 154, 11, 6,  16, 14900, 26178),
    (1, 2,  1, 211, 10, 4,  24,  6124, 10251),
)


def check_case(k, n, sign, K, J, b, M, e_floor, bound_floor):
    m = k * n
    assert k >= 1 and n >= 2 and K >= 3 and abs(sign) == 1
    assert 0 < b < J and M == J * m + b * sign and 2 * M < n * K
    low = min(m, m + sign)
    assert low >= 1 and 2 * (low + 2) <= n * K
    t = R(1) / K
    h, half_pi = t.sqrt(), R.pi() / 2
    omega = h.asin()
    y = R(m + sign) / n

    def beta(x):
        return 2 * (t * x).sqrt().asin()

    def slope(w):
        return (beta(R(w + 1) / n) - beta(R(w) / n)) / h

    s = slope(low)
    L = J - b
    e = (omega + L * beta(k) + b * beta(y) - half_pi) / (h * s)
    assert s > 0 and 0 < e < 1 and 0 < b - sign * e < J
    assert e_floor < 10**6 * e < e_floor + 1
    assert e * s < slope(low - 1) - s and e * s < s - slope(low + 1)
    end = omega + L * beta(k) + beta(y)
    assert end < half_pi
    c = end.cos()
    A, S, Ss = 1 - 2 * t * k, beta(k).sin(), beta(y).sin()
    assert c > 0 and A > 0 and 1 - 2 * t * y > 0
    d2 = (n - 1) / (n * n * y * (1 - t * y))
    D2 = 2 * h * (4 * (1 + S / c) / S + S**2 / (A * c))
    E2 = 4 * h * (1 + h * s * e / c) / Ss
    cost = 2 * A**(-2 * L) / (1 - t)
    cost += D2 * sum(A**(-2 * j) for j in range(L)) + E2
    bound = d2 / (s * cost)
    assert bound_floor < 10**6 * bound < bound_floor + 1
    assert 0 < e < bound
    # Feasibility with one extra reserved slot.
    bp = b + sign
    assert 0 <= bp <= J and J * m + sign * bp == M + 1
    assert m <= K and 0 < d2 < 1 and d2 < (1 - R(1) / n) / (1 - t * k)
    theta = (h * ((1 - d2) / (1 - t * d2)).sqrt()).asin()
    assert theta + (J - bp) * beta(k) + bp * beta(y) > half_pi
    print(f"K={K}, J={J}, n={n}, k={k}, sign={sign:+d}: "
          f"e=0.{e_floor:06d}..., B=0.{bound_floor:06d}..., C_var={M + 1}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Please run with assertions enabled.")
    ctx.prec = 256
    assert (1 + (R(3) / 2).sqrt()) / 24 > R(9) / 100
    for case in CASES:
        check_case(*case)
