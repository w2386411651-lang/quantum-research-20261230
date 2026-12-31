"""Finite checks for the mean and between-block inequalities (python-flint).

Every row is a strict exclusion in the model with an allowed empty input.
No list of candidates, numerical optimiser, or other certificate is needed.
"""
import sys
from pathlib import Path
try:
    from flint import arb as R, ctx
except ImportError:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / ".research-deps"))
    from flint import arb as R, ctx


# (K, n, T, r) with 2r < T.
CASES = (
    (2,13,4,1), (2,52,8,1), (2,159,14,2), (2,1430,42,4), (2,3531,66,5),
    (3,106,14,2), (3,394,27,3), (3,822,39,4), (3,2354,66,5),
    (4,26,8,1), (4,715,42,4), (4,2341,76,6), (4,2403,77,6),
    (8,13,8,1), (8,137,26,3), (8,2452,110,7), (8,2774,117,7),
)


def prove(K, n, T, r):
    assert K >= 2 and n >= 2 and 0 < 2*r < T
    h = 1/R(K*n).sqrt()
    d2 = (K-1)*h*h
    assert 0 < d2 < 1
    beta = 2*h.asin()
    p = R.pi()/2
    L = T*beta
    assert L-beta < p < L < 2*p
    delta = L-p
    C = L/(2*L.sin()*(L.sin()-L*L.cos()))
    B = beta*d2/(2*(1-d2))
    assert C > 0 and B > 0

    def cot(x):
        return x.cos()/x.sin()

    # v[0] and v[2*r+1] are boundary zeros.
    v = [R(0)]
    for i in range(1, 2*r+1):
        j = (i-1)//2
        weight = R((r-j)*(r-j+1))/(r*(r+1))
        t = (T-i)*beta
        assert 0 < t < L
        vi = weight*(cot(t)-cot(t+beta))/beta
        assert vi > 0
        v.append(vi)
    v.append(R(0))
    a = [(v[i]+v[i+1])/2 for i in range(2*r+1)]
    a[0] += C*h*h/B
    bound = -sum(v)
    for j in range(r):
        i = 2*j+1
        u = ((i*beta-delta).sin()-((i-1)*beta).sin())/h
        x,y = a[i-1],a[i]
        assert x > 0 and y > 0 and u > 0
        bound += x*y*u*u/(x+y)
    margin = bound-(-cot(L)-C*L.cos()**2)/B
    assert margin > R(3)/100
    print(f"K={K} n={n} T={T} r={r} margin={margin.str(8)} exact depth={T+1}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    ctx.prec = 192
    for example in CASES:
        prove(*example)
    print("PASS:",len(CASES),"strict exclusions using explicit weights.")
