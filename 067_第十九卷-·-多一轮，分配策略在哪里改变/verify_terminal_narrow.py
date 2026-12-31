"""Terminal gains for fixed m/n <= 1. Python standard library + local full_curve.

python -B verify_terminal_narrow.py

Finite slot decisions and the displayed quarter-density brackets are exact.
The convergence screen uses floating point and is only a numerical check.
"""
from collections import Counter
from fractions import Fraction as Q
from math import asin, ceil, cos, hypot, isqrt, pi, sin, sqrt, tan
from full_curve import Curve
from parallel_curve import turn


def cutoff(n, m):
    """Limiting local length. Equality at a half-integer selects the larger index."""
    j = 1
    while True:
        x, y = turn(n, m, j)
        if 2*(x-y) < 1:
            return j
        j += 1


def single_gain(n):
    r = 1/n
    s, e = sqrt(r), sqrt(1-r)
    zeta = s/e
    candidates = []
    j = 0
    while True:
        x, y = turn(n, 1, j)
        if 2*x < 1:
            break
        b = 2*float(y)*sqrt(n-1)
        c = float(2*x-1)
        a = b+zeta
        z = max(1-4*r, min(1, a/hypot(a, c)/e))
        w = sqrt(1-e*e*z*z)
        kappa = 1+(z-1)/(2*r)
        t = s*(1+z)+c*w+b*e*z
        v = (2*r+2*float(1-x)+0.5
             +c*2*r*s*(1+z-kappa)/w+2*b*s*e)
        B = t-2*s*(j+1)
        D = v-t*t/2
        if z <= 1-4*r+1e-12 or z >= 1-1e-12:
            cut = j+int(z < 1-1e-12)
            x1, y1 = turn(n, 1, cut)
            simplified = float(Q(n-1,2*n)*(2*y1-2*x1+1)**2)
        else:
            simplified = r*r/(2*(1-r))
        assert abs(D-simplified) < 1e-11
        candidates.append((B, simplified))
        j += 1
    best = max(x[0] for x in candidates)
    return best, max(d for b, d in candidates if abs(b-best) < 1e-12)


def gain(n, m):
    """Return (B, D) where D is the second-order cot(lambda) coefficient."""
    assert 1 <= m <= n
    if m == n:
        return 1.0, 0.0
    if m == 1:
        return single_gain(n)
    r = m/n
    j = cutoff(n, m)
    x, y = turn(n, m, j)
    b, c = 2*float(y)*sqrt((n-m)/m), abs(float(1-2*x))
    q, z = 2*sqrt(r), sqrt(r/(1-r))
    U, R = q/sqrt(n), q*sqrt(1-1/n)
    s = max(0, min(z, (b*U-c*R)/(U+c)))
    return hypot(b-s, c)+hypot(R+s, U)-q*(j+1), 0.0


def root(x):
    scale = 10**50
    y = isqrt(x.numerator*scale**2//x.denominator)
    return Q(y, scale), Q(y+1, scale)


def quarter(n):
    """Outward rational brackets for the 1/4 family, avoiding trig functions."""
    a, b = root(Q(3))
    if n == 4:
        return 2/b-Q(1, 2), 2/a-Q(1, 2)
    u, v = root(3*(1-Q(1, n)))
    return (2+root(4+2*u)[0])/b-2, (2+root(4+2*v)[1])/a-2


def exact_examples():
    assert cutoff(8, 1) == 2 and cutoff(16, 2) == 2
    L, M, H = [quarter(n) for n in (4, 8, 12)]
    assert Q('0.6547005') < L[0] < L[1] < Q('0.6547006')
    assert Q('0.7082309') < M[0] < M[1] < Q('0.7082310')
    assert Q('0.7163903') < H[0] < H[1] < Q('0.7163904')
    assert Q('0.008159') < H[0]-M[1] <= H[1]-M[0] < Q('0.008160')
    for n in (4, 8, 12, 16, 20, 40, 400):
        assert abs(gain(n, n//4)[0]-float(quarter(n)[0])) < 1e-12
    for K, n, n2, goal, T in (
        (9, 4, 8, 1, 4), (142, 8, 12, 1, 18), (142, 8, 16, 1, 18),
        (358, 12, 16, 1, 29),
        (22, 4, 8, Q(1, 2), 3), (53, 8, 12, Q(1, 2), 5),
        (430, 8, 12, Q(3, 4), 21),
    ):
        c1, c2 = (Curve(K, x, x//4) for x in (n, n2))
        assert c1.first(goal) == T+1 and c2.first(goal) == T
        assert not c1.at(T).meets(goal) and c2.at(T).meets(goal)
    print('PASS exact: seven pairs of thresholds, quarter gain and density bounds')


def screen():
    count, worst = Counter(), 0
    for K in (500, 1100, 2500):
        h = 1/sqrt(K)
        cases = [(n, 1) for n in (1, 2, 3, 4, 6, 7, 8, 9, 10, 16, 22, 25, 50)]
        cases += [(4*j, j) for j in (2, 3, 5, 100, K-1, K, K+1, 2*K+9)]
        cases += [(16, 2), (18, 2), (26, 2), (17, 4), (15, 7), (8, 4),
                  (11, 9), (17, 16), (42, 27), (62, 2), (K, K)]
        for n, m in cases:
            c = Curve(K, n, m)
            beta = 2*asin(h*sqrt(m/n))
            B, D = gain(n, m)
            for goal in (Q(1, 2), Q(9, 10), Q(1)):
                lam = asin(sqrt(float(goal)))
                T = c.first(goal)
                assert c.at(T).meets(goal) and not c.at(T-1).meets(goal)
                forecast = B+h*D/tan(lam)
                count[c.at(T-1).branch] += 1
                # Use the unsaturated side of the crossing for a smooth angle.
                angle = asin(sqrt(float(c.at(T-1).value(30))))
                error = abs((angle-(T-1)*beta)/h-forecast)
                worst = max(worst, error*K)
                assert error*K < 10, (K, n, m, goal, error*K)
                assert -10/K <= (lam-(T-1)*beta)/h-forecast <= beta/h+10/K
    assert set(count) == {'single', 'envelope', 'complete', 'partial'}
    print('PASS numerical screen:', sum(count.values()), dict(count))
    print('largest scaled residual in screen:', format(worst, '.8g'))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled.')
    exact_examples()
    screen()
