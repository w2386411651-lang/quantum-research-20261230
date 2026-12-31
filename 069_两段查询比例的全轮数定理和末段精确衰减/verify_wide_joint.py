"""Exact checks for wide-joint.md. Run python -B verify_wide_joint.py.

Rebuilds both elimination polynomials and verifies the degree certificates.
The frequency decimals use interval arithmetic, not samples of integer q.
Python 3.9+, sibling scripts and standard library only.
"""
from contextlib import redirect_stdout
from fractions import Fraction as Q
from io import StringIO
from math import gcd
from pathlib import Path
import re

from verify_wide import C, I, RAD, U
from verify_wide_degree import check
from verify_wide_hessian import details
from verify_wide_irrational import test
from verify_wide_scale import CENTERS, certify


def leading(K, b, h, p):
    with redirect_stdout(StringIO()):
        coeffs = test(K, b, h)
    assert len(coeffs) == 31 and gcd(*coeffs) == 1
    check(K, b, p, coeffs)
    # F(X)=H(X^2). The three entries are [X^60], [X^58], [X^56].
    a, r, s = coeffs[30], coeffs[29], coeffs[28]
    assert a*r*s and r % 19
    mod = (a % 19, r % 19, s % 19, a*s*pow(r, -2, 19) % 19)
    print((K, b), "sign(s/a)", 1 if a*s > 0 else -1, "mod 19", mod)
    return a, r, s, mod


def independent():
    a, r, s, first = leading(12, 10, 19, 349)
    c, u, v, second = leading(11, 13, 59, 397)
    assert a*s > 0 > c*v
    assert a*s*u*u != c*v*r*r
    assert first == (3, 6, 4, 13) and second == (16, 13, 8, 12)
    print("PASS: no rational affine equivalence")


def constants(case):
    with redirect_stdout(StringIO()):
        certify(case)
        A, B, tau = details(case)
    center = CENTERS[case][-1]*(U//C)
    x = I(center-RAD, center+RAD)
    assert 0 < 2*tau.lo <= 2*tau.hi < x.lo <= x.hi < U//40
    assert A.lo > 0 and B.lo > 0
    return x, tau


def masses(x, t, ell):
    assert isinstance(ell, int) and ell >= 2
    # Equality, single with gain, other peaks, other drops, valleys, other rises.
    half = Q(1, 2)
    m = (2*t/ell, 2*t*(1-Q(1, ell)), x-2*t, half-x, x, half-x)
    assert min(a.lo for a in m) > 0
    assert sum(m).lo <= U <= sum(m).hi
    return m


def densities():
    x, t = constants(5)
    y, u = constants(11)
    for ell, other in ((2, 2), (2, 3), (17, 19), (10**12, 10**12+1)):
        a, b = masses(x, t, ell), masses(y, u, other)
        products = [s*r for s in a for r in b]
        assert min(z.lo for z in products) > 0
        assert sum(products).lo <= U <= sum(products).hi
    rows = [
        ("peak / peak", x*y),
        ("single / single", 4*t*u),
        ("equal x2 / equal x2", t*u),
        ("gain x2 / gain x2", (1-t)*(1-u)),
        ("equal x2 / gain x2", t*(1-u)),
        ("gain x2 / equal x2", (1-t)*u),
    ]
    for name, val in rows:
        assert 0 < val.lo <= val.hi < U
        print(name, val.digits(18))
    manuscript = Path(__file__).with_name("wide-joint.md")
    if manuscript.exists():
        values = re.findall(r"\| (0\.\d{18}) \|", manuscript.read_text(encoding="utf8"))
        assert values == [val.digits(18) for name, val in rows]
        print("PASS: all six decimal entries in wide-joint.md")
    print("PASS: phase thresholds and joint-density intervals")
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep Python assertions enabled.")
    independent()
    densities()
