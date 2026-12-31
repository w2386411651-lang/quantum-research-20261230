"""Explicit last-query rounding without continuation. Keep assertions enabled.

Python 3.11+, python-flint 0.9.0. Reuse only the root system and the five
instances of verify_spread_threshold, never its continuation or dual tests.
"""
from pathlib import Path
import sys

try:
    from flint import arb as B, ctx
except ImportError:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / ".research-deps"))
    from flint import arb as B, ctx

from verify_spread_threshold import create


# n, lower bound on W, bounds on D''/2, chord slope multiplied by 10^9
# (integer lower and upper bounds), upper bound on Taylor slope times 10^6.
BOUNDS = (
    (3434,  ".0570", "88.38",  "90.21",  -33616009, -33616008, -33300),
    (3499,  ".0570", "88.35",  "90.14",  -32049597, -32049596, -31750),
    (6332,  ".2345", "15.335", "15.365",   -701960,   -701959,   -699),
    (26843, ".1990", "19.282", "19.294",  -2378228,  -2378227,  -2378),
    (38033, ".3022", "11.034", "11.037",  -2459633,  -2459632,  -2459),
)


def terminal_input(K, Z, u, v, x1, x2, branch_data):
    """Recover the signed minimizer and the two active block coordinates."""
    assert Z > u > 0 and v > 0
    rows = []
    for x in (x1, x2):
        assert 0 < x < 1
        a = 1-2*x
        b = 2*(x*(1-x)).sqrt()
        det = Z*(Z+v-u)-u*v*b*b
        assert b > 0 and det > 0
        rows.append((a, b, det))
    numerator = (K-2)/Z + sum(a*(Z+v-u)/det for a, b, det in rows)
    denominator = 1/v + (K-2)/Z + sum((Z+v-u*a*a)/det for a, b, det in rows)
    assert denominator > 0
    c = numerator/denominator
    assert v/(Z+v) < c < 1
    p0 = (1-c)/(2*Z)
    p, q, g, r = [], [], [], []
    for a, b, det in rows:
        p.append((Z-u+v*a*a-c*a*(Z+v-u))/(2*det))
        q.append(b*(v*a-c*(Z+v))/(2*det))
        assert q[-1] < 0
        g.append(a*p[-1]+b*q[-1])
        r.append(b*p[-1]-a*q[-1])

    # Algebraic identities proved in the note. Check for transcription
    # errors independently of the rational formula for branch_data.
    V, c2, X, R, Q = branch_data
    A = (K-2)*p0
    R0 = sum(w*w for w in q)
    X0 = (K-2)*p0*p0 + sum(w*w for w in p) + R0
    assert all(err.contains(0) for err in (
        c*c-c2, X0-X, R0-R, sum(w*w for w in r)-Q,
        A+sum(p)-V/2, A+sum(g)-c/(2*v),
    ))
    assert V > 2 and R0 > 0
    return A, p[0], p[1], q[0]/rows[0][1], R0


def verify(i):
    n, low_w, low_h, high_h, low_s, high_s, high_t = BOUNDS[i]
    cap, mixed = create(i)
    assert cap.n == n and mixed == (i >= 2)
    root = cap.enclose(mixed)
    _, trace, E, F = cap.residual(root[:-1], root[-1], mixed)
    Z, u, v = root[2*cap.j-2:2*cap.j+1]
    s = root[-1]
    delta = B(1)/n
    assert 0 < cap.f < s < s+delta < cap.rho/2
    if mixed:
        assert 0 < root[-2] < 1 and E[0] > 2 and E[1] > 0
    for j, row in zip(range(cap.j-1, 0, -1), trace):
        p, C, x, y, ell, L, H, mu, nu, R, T, det = row
        assert 0 < p < 1 and 0 < C < 1 and 0 < R < 1
        assert x > 0 and H > 0 and det > 0 and ell > 0
        if j > 1:
            assert y > 0 and L > 0 and mu > 0 and nu > 0 and T > 0
    # L_1=0 is an equation in cap.enclose, not inferred from a ball.
    A, p1, p2, L, R0 = terminal_input(cap.K, Z, u, v, cap.rho-s, s, F)

    def path(w):
        a, b = 1-2*(cap.rho-w), 1-2*w
        T, U = 1-a*a, 1-b*b
        W = R0-L*L*T
        assert T > 0 and U > 0 and W > B(low_w)
        H = (U*W).sqrt()
        P, Q = A+a*p1+L*T, A+b*p2-H
        # The omitted additive constant is independent of w.
        Up, Wp = 4*b, 4*a*L*L
        Hp = (Up*W+U*Wp)/(2*H)
        Hpp = (-8*W+2*Up*Wp+8*L*L*U-2*Hp*Hp)/(2*H)
        Pp, Qp = 2*p1-4*a*L, -2*p2-Hp
        slope = 2*(Pp*Q+P*Qp)
        half_curvature = -8*L*Q+2*Pp*Qp-P*Hpp
        return 2*P*Q, slope, half_curvature

    start, slope0, _ = path(s)
    finish, slope1, _ = path(s+delta)
    _, _, h = path(s.union(s+delta))
    assert B(low_h) < h < B(high_h)
    chord = n*(finish-start)
    assert low_s < 10**9*chord < high_s
    assert chord < -B(".00070195")
    assert slope0 < 0
    if i == 2:
        assert B(".00172") < slope1 < B(".00173")
    else:
        assert slope1 < 0
    # Independent Taylor estimate for all 0 < displacement <= 1/n.
    taylor = slope0+h*delta
    assert 10**6*taylor < high_t <= -699
    print("n", n, "half curvature", h.lower().str(8), h.upper().str(8),
          "chord", chord.str(16), "Taylor upper", taylor.upper().str(9))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    with ctx.workprec(320):
        for i in range(5):
            verify(i)
    print("PASS: all five explicit rounding paths, convexity and Taylor bounds.")
