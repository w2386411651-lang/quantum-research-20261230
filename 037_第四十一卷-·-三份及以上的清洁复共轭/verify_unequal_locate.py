"""Arb checks for capacity-unequal-locate.md. Run without -O (python-flint)."""
import sys
from pathlib import Path
try:
    from flint import arb as R, ctx
except ImportError:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / ".research-deps"))
    from flint import arb as R, ctx


def angle_test(S, T):
    """Sign of Phi at the unique turning parameter, outward-rounded."""
    pi = R.pi()
    h = 1 / R(S).sqrt()
    a = pi / (4*T)
    lo, hi = R(0), a
    for _ in range(70):
        d = (lo+hi)/2
        residual = (S-1)*d.sin() - (2*T*d).cos()
        if residual > 0:
            hi = d
        else:
            assert residual < 0
            lo = d
    d = lo.union(hi)
    assert 0 < d < a
    tau = 2*T*d
    mu = ((1-h*h).sqrt()*d.cos()).acos()
    assert pi/2 < 2*T*mu < pi
    value = (2*T*mu).cos()+h*tau.sin()
    assert value > 0 or value < 0
    return value


def integer_case(S):
    if S == 1:
        return 1, 0, 1
    if S == 2:
        return 1, 1, 2
    pi = R.pi()
    q = pi/(4*(1/R(S).sqrt()).asin())
    T = int(q.ceil().unique_fmpz())
    known = 1 if S == 4 else int((q-R(1)/2).ceil().unique_fmpz())
    assert T-1 < q < T and T >= 2
    if S != 4:
        assert known-1 < q-R(1)/2 < known
    value = angle_test(R(S), T)
    actual = T + int(value > 0)
    U = 1/(pi/(4*T)).sin()**2
    assert (actual == T+1) == (U-1 < S)
    assert T <= actual <= known+1 <= T+1
    return T, known, actual


def integers():
    print("S  decision  known_one  known_plus_check  null_locate")
    for S in range(1, 13):
        T, known, actual = integer_case(S)
        assert T == (1 if S<=2 else 2 if S<=6 else 3)
        assert known == (0 if S==1 else 1 if S<=4 else 2 if S<=10 else 3)
        assert actual == T + int(S in (2, 6))
        print(f"{S:2d} {T:6d} {known:10d} {known+1:14d} {actual:13d}")
    counts = [0, 0, 0]
    for S in range(1, 10001):
        T, known, actual = integer_case(S)
        counts[0] += actual == T
        counts[1] += actual == T+1
        counts[2] += actual < known+1
    assert counts == [9922, 78, 4895]
    print("S=1..10000: at T, at T+1, below known+check:", counts)


def real_endpoints():
    pi = R.pi()
    for T in range(2, 2500):
        U = 1/(pi/(4*T)).sin()**2
        low = U - 1 - R(1)/(8*T*T)
        high = U - 1 - R(1)/(10*T*T)
        assert 3 < low < high < U
        if T >= 3:
            assert low > 1/(pi/(4*(T-1))).sin()**2
        assert angle_test(low,T) < 0 < angle_test(high,T)
    print("T=2..2499: strict brackets for every real threshold.")


def tail_constants():
    pi = R.pi()
    z = (pi/(4*2500))**2
    assert z < R(1)/10**7
    # Simple majorants on the complex disk |z| <= 1/16.
    radius = R(1)/16
    W = R(11)/8
    sinc = radius.sqrt().sinh()/radius.sqrt()
    assert sinc < R("1.02") and radius*W < radius.sqrt()
    A = (1+2*radius/pi**2)*radius*sinc**2
    H = sinc**2/(1-A)
    Hdev = (sinc**2-1+A)/(1-A)
    Mdev = Hdev + (1+radius*H)*radius*W**2*sinc**2
    assert H < R("1.12") and Hdev < R("0.116") and Mdev < R("0.26")
    ratio = (1+Mdev).sqrt()/(1-radius*(1+Mdev))
    phi_abs = (pi*ratio/2).exp()+pi/2*radius*H.sqrt()*W*(pi/2*radius.sqrt()*W).exp()
    assert phi_abs < 10
    error = 10*16**3*z/(1-16*z)
    coeff = pi*(12-pi**2)/48
    assert error < R("0.0041") and coeff-4/(10*pi) > error and coeff-4/(8*pi) < -error
    print("T>=2500: Cauchy remainder and coefficient signs checked.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Do not disable assertions.")
    ctx.prec = 192
    integers()
    real_endpoints()
    tail_constants()
