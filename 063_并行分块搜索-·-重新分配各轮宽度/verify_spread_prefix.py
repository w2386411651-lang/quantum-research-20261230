"""Finite prefix and restricted-sector tests for capacity-spread-prefix.md.
Python 3.11+, python-flint 0.9.0. Retain assertions and run with -B.
"""
from fractions import Fraction as Q
from pathlib import Path
import sys

try:
    import flint
except ImportError:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]/".research-deps"))
    import flint

from verify_saving_example import B, CASES, Instance


EXTRA = {
    (22, 894, 6332, 6917): 1898,
    (27, 1336, 26843, 29321): 6946,
    (27, 1336, 38033, 41544): 14413,
}


def fixed_c(t, f, Z, u, v, g):
    """Minimizer at E and shape parameters."""
    assert 0 < t and 0 < f < B(".5") and Z > u >= 0 and v > 0 and g > 0
    a = Z+v-u
    chi = f*(1-f)
    D = Z*a-4*u*v*chi
    assert D > 0
    Y = 1/Z+(a*f+2*u*chi)/D
    c = 1-t*Z*(g+2*Y)/(1+t*(Z*g+4*u*(Z+v)*chi/D))
    assert c > 0
    w = 4*u*v/(Z*a)
    lam = (v-u*c*c-u*v*(1-c)**2/Z)/(a*c)
    assert 0 < lam < 1 and 0 <= w < 1
    return c, lam, w


def global_step(t, f, Z, u, v, g):
    """Sufficient conditions for the strict E maximum over every allocation."""
    c, lam, w = fixed_c(t, f, Z, u, v, g)
    assert lam-w > w*f*(1+lam-w)
    return c, lam, w


def prefix(c, Y, trace, *, skip_first=False):
    """Verify an already certified stationary prefix using the trace at its input.

    The trace is ordered N to 1, as in Instance.system(Y,mix,True).
    Only Y[0]=xi1 is needed. Terminal allocation and V_E are never used.
    If skip_first=True only steps 2..N reconstruct Z. At step 1 check
    the condition on v1/s1 for every positive trial Z. In that mode
    there is no assumption on the sign of L1.
    """
    assert len(trace) == c.j-1
    assert B(".09230") < c.f < B(".09242")
    assert 0 < 2*c.t*(1+c.f) < c.f
    s = 1/(2*c.t.sqrt()*trace[0][0])
    stats = []
    for i, row in zip(range(c.j-1, 0, -1), trace):
        p, C, x, y, ell, L, H, mu, nu, R, T, det = row
        assert s > 0 and 0 < p < 1 and C > 0 and 0 < R < 1
        assert x > 0 and H > 0 and det > 0 and ell > 0
        if i == 1:
            assert 0 < ell*Y[0]/R < B(".006")  # v1/s1. No division by L1.
            if skip_first:
                break
        assert L > 0 and y > 0 and mu > 0
        Z = ell*s/L
        v = Z*mu/R
        if i > 1:
            den = c.d*y+c.k*(nu-c.lam*mu)
            assert den > nu > 0
            u = Z*nu/den
        else:
            u = B(0)
        ce, lam, w = global_step(c.t, c.f, Z, u, v, c.K/s)
        assert B("1e-12") < ce < B(".994")
        assert B("4e-9") < lam < B(".107")
        assert w < B(".905")*lam
        stats.append((ce, lam, w/lam))
        pp = c.A*p+c.S*C*x
        assert pp > 0
        s = H*p*s/(L*pp)
    assert len(stats) == c.j-1-int(skip_first)
    return stats


def verify(row, mix, outside=None):
    j, K, n, m = row[:4]
    c = Instance(j, K, n, m)
    signed = mix and outside is None
    if outside is None:
        Y, trace = c.matched(mix)
    else:
        assert mix and m-n < outside < m//2
        c.z = B((m-2*outside)**2)/(4*n*n)
        Y = c.enclose(True)
        trace = c.system(Y, True, True)
        assert trace[-1][5] > B("1e-12")
    if mix:
        assert 0 < Y[-1] < 1
    else:
        Z, u, v = Y[-3:]
        ce, lam, w = fixed_c(c.t, c.f, Z, u, v, 1/v)
        assert B(".956") < ce < B(".997")
        assert B(".215") < lam < B(".217")
        assert B(".344") < w < B(".372")
        print("  restricted last: c, lambda, w", *(x.str(8) for x in (ce, lam, w)))
        assert 0 < c.A*trace[-1][0]+c.S*trace[-1][1]*trace[-1][2] < 1
        nonuniform = trace[-1][1]**2*(trace[-1][3]**2+trace[-1][10])
        assert row[5] < nonuniform*10**row[4] < row[5]+1
    stats = prefix(c, Y, trace, skip_first=signed)
    print("  sector", "E" if not mix else outside or "near-balanced",
          "L1", trace[-1][5].str(10), "positive steps", len(stats),
          "max w/lambda", max(r.upper() for _, _, r in stats).str(8), flush=True)
    return len(stats)


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    assert Q(".905")*Q(".093")*Q("1.107") < 1-Q(".905")
    counts = [0, 0, 0]
    assert len(CASES) == 5
    for row in CASES:
        print("J,K,n,m", *row[:4])
        counts[0] += verify(row, False)
        counts[1] += verify(row, True)
        if row[:4] in EXTRA:
            counts[2] += verify(row, True, EXTRA[row[:4]])
    assert counts == [85, 80, 73]
    # The two single-sector terminal constructions start at V_G, not V_E.
    from verify_spread_example import Spread, CONSTRUCTIONS
    count = 0
    for *args, mix in CONSTRUCTIONS:
        c = Spread(*args)
        Y, trace, _, _ = c.checked(mix)
        stats = prefix(c, Y, trace, skip_first=True)
        print("  saturated spread", args[-1], "positive steps", len(stats),
              "max w/lambda", max(x.upper() for _, _, x in stats).str(8))
        count += len(stats)
    assert len(CONSTRUCTIONS) == 5 and count == 80
    print("PASS: 5 restricted final steps, 85 + 80 + 73 + 80 unrestricted prefix steps,")
    print("      and the all-positive-Z first-step test for 10 saturated solutions.")


if __name__ == "__main__":
    main()
