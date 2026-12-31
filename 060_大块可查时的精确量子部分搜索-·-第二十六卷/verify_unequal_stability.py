"""Finite majority-versus-remainder certificates. Python 3.11+, python-flint."""
import sys
from pathlib import Path

try:
    from flint import arb as R, ctx
except ImportError:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / ".research-deps"))
    from flint import arb as R, ctx

# m, S, T, A_good, A_bad, 100 z, floor(1000 * obstruction_threshold).
CASES = (
    (1,   6, 2,  18,  40, 47,   5973),
    (1,  14, 3,  59, 243, 66,  13998),
    (1,  26, 4,  34,  37, 64,  25639),
    (1, 104, 8, 113, 115, 69, 102761),
    (2,  13, 2,  30,  40, 45,  12955),
    (3,  20, 2,  35,  40, 42,  19861),
    (5,  34, 2,  39,  40, 35,  32869),
    (7, 286, 5, 299, 300, 53, 285552),
    (11,289, 4, 293, 294, 45, 273822),
)


def angle(m, n):
    return 2 * (R(m)/n).sqrt().asin()


def obstruction(m, S, T, A, z100, floor_value):
    assert A > S > 2*m > 0 and T >= 2
    p = R.pi()/2
    beta = angle(m, S)
    L = T*beta
    assert L-beta < p < L < 2*p
    theta = angle(m, A)
    assert 0 < theta < beta and T*theta < p
    d = (T*theta).cos()
    assert d > 0
    mu = (beta/theta)**2-1
    assert mu > 0
    sb, cb, s, c = beta.sin(), beta.cos(), L.sin(), L.cos()
    rho = R(S)/A
    H = sb*(1-cb)*(1+rho*cb)**2/(1-rho)
    z = R(z100)/100
    a = s*z/(L-beta)
    b = s-a*L

    def primitive(t):
        st, ct = t.sin(), t.cos()
        s2, c2 = (2*t).sin(), (2*t).cos()
        I = t*st**2+t**3/6+t**2*s2/4+t*c2/4-s2/8
        J = st**2/2+t**2/4+t*s2/4+c2/8
        W = t/2+s2/4
        return 2*(a*a*t-(a*t+b)**2*ct/st+(I*a*a+2*J*a*b+W*b*b)/mu)

    C = H*((a*beta+b)/sb)**2 + primitive(L)-primitive(beta)
    assert C > 0
    X = S*S*((-c/s)*C-c*c*d*d)
    assert floor_value < X*1000 < floor_value+1
    r = floor_value//1000+1
    assert X < r <= S
    print(f"m={m} S={S} T={T} A>={A}: R>={r} requires {T+1} rounds.")
    return r


def check_case(m, S, T, good, bad, z100, floor_value):
    assert S < good < bad
    c = -(T*angle(m, S)).cos()
    d = (T*angle(m, good)).cos()
    assert c > 0 and d > 0
    assert (S-1)*c > d*(1-S*c*c)
    print(f"m={m} S={S} T={T} S<=A<={good}: {T} rounds suffice.")
    return obstruction(m, S, T, bad, z100, floor_value)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    ctx.prec = 256
    complete = []
    for case in CASES:
        r = check_case(*case)
        m, S, T, good, bad = case[:5]
        if good+1 == bad:
            complete.append((m, S, T, bad, r))
    assert complete == [(5,34,2,40,33), (7,286,5,300,286), (11,289,4,294,274)]
    assert obstruction(1, 26, 4, 52, 69, 15138) == 16
    assert obstruction(1, 104, 8, 208, 84, 19420) == 20
    print("PASS: all finite certificates, including three contiguous thresholds.")


if __name__ == "__main__":
    main()
