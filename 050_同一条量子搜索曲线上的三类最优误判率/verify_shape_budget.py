"""Budget certificates for capacity-shape-budget.md and capacity-shape-table.md.

Run with Python 3.11+ and python-flint 0.9.0, assertions enabled.
The finite primal and dual tests use exact fractions and integer arithmetic.
Only numerical tables and the inverse u(e) use Arb. No optimizer or data file.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import comb, lcm
from pathlib import Path
import sys

try:
    from flint import arb as R, ctx
except ImportError:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / ".research-deps"))
    from flint import arb as R, ctx


def B(e, k):
    """Evaluate the original quadratic at its constrained minimizer."""
    x = min(F(1), 4*k/(2*e + 3*k))
    return e*x*x + k*(1-x)*(5-3*x)/2


def deriv(e, k):
    x = min(F(1), 4*k/(2*e + 3*k))
    return (1-x)*(5-3*x)/2


def nonnegative(poly, left, right, cut, depth=0):
    """Prove a polynomial of degree <=3 nonnegative on a rational interval.

    Each callback returns value and derivative after clearing denominators.
    Split at the candidate point of contact, then use cubic Bernstein
    coefficients; their nonnegativity implies a nonnegative polynomial.
    """
    if left < cut < right:
        return (nonnegative(poly, left, cut, cut) +
                nonnegative(poly, cut, right, cut))
    f0, d0 = poly(left)
    f1, d1 = poly(right)
    assert min(f0, f1) >= 0
    third = (right-left)/3
    if min(f0 + third*d0, f1 - third*d1) >= 0:
        return 1
    assert depth < 30
    mid = (left+right)/2
    return (nonnegative(poly, left, mid, cut, depth+1) +
            nonnegative(poly, mid, right, cut, depth+1))


def dual(e, theta, slope, offset, k):
    """Certify theta*G(z)-H(z) <= offset+slope*z for every real z>=0."""
    assert e <= theta <= 1 and slope >= 0 and offset >= 0

    def low(z):
        # (4+6z)(4e+6z) times the dual slack on [0,2e].
        a, b, t = 4+6*z, 4*e+6*z, offset+slope*z
        g, h = z*(10-z), z*(10*e-z)
        value = t*a*b - theta*g*b + h*a
        derivative = (slope*a*b + 6*t*(a+b)
                      - theta*((10-2*z)*b+6*g) + (10*e-2*z)*a+6*h)
        return value, derivative

    def middle(z):
        # (4+6z) times the slack on [2e,2].
        a, t = 4+6*z, offset+slope*z+e
        return t*a-theta*z*(10-z), slope*a+6*t-theta*(10-2*z)

    assert offset+2*slope >= theta-e  # Constant G,H on [2,infinity).
    return (nonnegative(low, F(0), 2*e, k) +
            nonnegative(middle, 2*e, F(2), k))


def certificate(r, m):
    """Exact atom at zero plus fraction q at k; r is sqrt(e)."""
    e = r*r
    a = 2*r/(4-3*r) if r <= F(1,3) else 2*r/3
    ga = B(F(1), a)
    assert (ga >= e) == (9*r*r+10*r <= 15)
    assert (a >= 2*e) == (r <= F(1,3))
    if m <= a and m*ga <= e*a:
        mode = "line"
        k, q, theta = a, m/a, F(1)
        slope = (5-8*r+3*r*r)/2 if r <= F(1,3) else 8*(1-r)/(3*(1+r))
        offset = F(0)
    elif a <= m <= 2 and B(F(1), m) <= e:
        mode = "single"
        k, q, theta = m, F(1), F(1)
        slope = deriv(F(1), m)-deriv(e, m)
        offset = B(F(1), m)-B(e, m)-slope*m
    elif m < 2*e:
        k = (10*m-4*e)/(m+6*e)
        q = m/k
        assert a <= k <= 2 and q*B(F(1), k) == e
        mode = "mixed-low" if k < 2*e else "mixed-high"
        theta = (e*(2+3*k)**2/(2*e+3*k)**2 if k <= 2*e
                 else e*(2+3*k)**2/(16*k*k))
        slope = (theta*B(F(1), k)-B(e,k))/k
        offset = F(0)
    else:
        mode = "plateau"
        k, q, theta, slope, offset = F(2), e, e, F(0), F(0)
    assert 0 <= q <= 1 and k > 0 and q*k == min(m, 2*e)
    value = min(e, q*B(F(1), k))-q*B(e, k)
    assert value == (1-theta)*e + offset + slope*m
    intervals = dual(e, theta, slope, offset, k)
    return value, q, k, mode, intervals


def exact_tests():
    # One mass of 1/4 at each of four possibly repeated scales j/12.
    # Each distribution has mean (j1+...+j4)/48, so it is compared
    # with the optimum at its own budget, not a coarser upper bound.
    scales = [F(i, 12) for i in range(33)]
    first = [B(F(1), k) for k in scales]
    modes = {}
    count = intervals = cases = 0
    for i in range(1, 24):
        r = F(i, 24)
        e = r*r
        vals = []
        for j in range(129):
            v, q, k, mode, n = certificate(r, F(j, 48))
            modes[mode] = modes.get(mode, 0) + 1
            vals.append(v)
            cases += 1
            intervals += n
        assert all(x <= y for x, y in zip(vals, vals[1:]))
        assert all(x+z <= 2*y for x, y, z in zip(vals, vals[1:], vals[2:]))
        other = [B(e, k) for k in scales]
        # Scale all fractions to exact integers once per value of e.
        den = lcm(*(z.denominator for z in first + other + [e] + vals))
        g = [int(den*z) for z in first]
        h = [int(den*z) for z in other]
        cap = int(den*4*e)
        upper = [int(den*4*z) for z in vals]
        for a, b, c, d in combinations_with_replacement(range(33), 4):
            score = min(cap, g[a]+g[b]+g[c]+g[d])-h[a]-h[b]-h[c]-h[d]
            assert 0 <= score <= upper[a+b+c+d]
            count += 1
    assert cases == 23*129 and count == 23*comb(36,4) and len(modes) == 5
    print("rational certificates", cases, "Bernstein intervals", intervals)
    print("modes", modes, "four-atom tests", count)


def fixed_examples():
    print("fixed e: e, budget, q, k, V, mode")
    for r, m, expected in (
        (F(1,2), F(1,10), F(4,45)),
        (F(1,2), F(9,58), F(4,29)),
        (F(1,2), F(1,6), F(5,34)),
        (F(1,2), F(7,38), F(3,19)),
        (F(1,2), F(1,4), F(17,96)),
        (F(1,2), F(1,2), F(3,16)),
        (F(9,10), F(2,3), F(152,1629)),
        (F(1,3), F(2,81), F(8,243)),
    ):
        value, q, k, mode, _ = certificate(r,m)
        assert value == expected, (r,m,value,expected)
        print(r*r,m,q,k,value,mode)

def joint_exact():
    """Equation (9) inverted at prescribed rational positive scales."""
    for j in range(1,129):
        k = F(j,64)
        m = 32*k*k/(20+60*k-3*k*k)
        q = m/k
        e = q*B(F(1),k)
        assert 0 < q < 1 and k > 2*e and 0 < m <= 1
        theta = e*(2+3*k)**2/(16*k*k)
        assert theta == 1-q
        slope = (theta*B(F(1),k)-B(e,k))/k
        dual(e, theta, slope, F(0), k)
        assert (1-theta)*e + m*slope == e*(1-q)
        if k == 1:
            assert (m,e,q,e*(1-q)) == (F(32,77), F(144,385), F(32,77), F(1296,5929))
    print("additional joint-budget certificates at rational k: 128")


def ratio(u):
    s = 1/u
    z = R.pi()*s.sqrt()
    return (1-s+(1+s)*z.sin()/z)/2


def inverse(e):
    lo, hi = R(1), R(2)
    while ratio(hi) < e:
        hi *= 2
    for _ in range(100):
        mid = (lo+hi)/2
        if ratio(mid) < e:
            lo = mid
        else:
            assert ratio(mid) > e
            hi = mid
    assert ratio(lo) < e < ratio(hi) and hi-lo < R("1e-26")
    return lo.union(hi)


def dec(x, digits=8):
    scale = 10**digits
    n = (scale*x + R(1)/2).floor().unique_fmpz()
    assert n is not None and abs(scale*x-R(n)) < R(1)/2
    whole, rem = divmod(int(n),scale)
    return f"{whole}.{rem:0{digits}d}"


def eq(x,y):
    assert (x-y).contains(0) and abs(x-y) < R("1e-56")


def transitions():
    # At e=1/9 both formulas for a, alpha and m1 agree.
    r = R(1)/3
    eq(2*r/(4-3*r),2*r/3)
    eq((5-8*r+3*r*r)/2,8*(1-r)/(3*(1+r)))
    r0 = (4*R(10).sqrt()-5)/9
    e0 = r0*r0
    eq(9*r0*r0+10*r0,15)
    assert 0 < e0 < 1
    print("boundaries: e, u, a, b, m1, 2e")
    for j,e in enumerate((R(1)/9,R(1)/4,e0,R(81)/100,R(1)/2)):
        r = e.sqrt()
        a = 2*r/3
        b = 5-3*e-((1-e)*(25-9*e)).sqrt()
        eq(b*(10-b)/(4+6*b),e)
        assert b > 0 and 2*e > b
        if j == 2:
            eq(a,b)
            k = a
        elif j == 3:
            assert a < b
            k = b
        else:
            assert a > b
            k = a
        m1 = e*(4+6*k)/(10-k)
        m2 = 2*e*(1+3*e)/(5-e)
        eq((10*m1-4*e)/(m1+6*e), k)
        eq((10*m2-4*e)/(m2+6*e), 2*e)
        if j == 0:
            eq(m1,m2)
            eq(a,2*e)
        else:
            assert m1 < m2 < 2*e
        print(*(dec(x) for x in (e,inverse(e),a,b,m1,2*e)))


def joint_table():
    print("joint optimum: m, e, u, k, q, V, 100*V")
    for num,den in ((1,20),(1,10),(1,4),(32,77),(1,2),(3,4),(9,10),(1,1)):
        m = R(num)/den
        k = (30*m+8*(5*m*(2+3*m)).sqrt())/(32+3*m)
        q = m/k
        e = m*(10-k)/(4+6*k)
        value = e*(1-q)
        eq(m*(20+60*k-3*k*k),32*k*k)
        eq(e*(2+3*k)**2/(16*k*k)+q,1)
        assert k>2*e and 0<q<1 and 0<e<1
        if num == den:
            eq(k,2)
            eq(value,R(1)/4)
        else:
            assert k<2 and 0<value<R(1)/4
        if (num,den) == (32,77):
            eq(k,1)
            eq(value,R(1296)/5929)
        u = inverse(e)
        print(F(num,den), *(dec(x) for x in (e,u,k,q,value)), dec(value*100,4))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    ctx.prec = 256
    fixed_examples()
    exact_tests()
    joint_exact()
    transitions()
    joint_table()
    print("PASS")
