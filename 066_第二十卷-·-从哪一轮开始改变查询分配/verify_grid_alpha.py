"""Recompute and check grid-alpha.csv using verify_grid_oscillation.py.

python -B verify_grid_alpha.py                 # read-only verification
python -B verify_grid_alpha.py --create        # create a missing table, then verify

The numeric check uses python-flint 0.9.0. Importing neighbors() from this file
requires only the standard library. For a verified alpha_floor from the CSV,
neighbors(alpha_floor, q) returns the two consecutive integers bracketing q*alpha.
Divide each integer by q to get the two arguments of D(x).
"""
from argparse import ArgumentParser
from pathlib import Path

DIGITS = 215
SCALE = 10**DIGITS
CAP = 10**100
TABLE = Path(__file__).with_name("grid-alpha.csv")
HEADER = "J,K,alpha_floor,lower_num,lower_den,upper_num,upper_den"
CASES = ((2, 12, 17), (3, 22, 68), (4, 36, 68))


def neighbors(alpha_floor, q):
    """Return floor(q*alpha), ceil(q*alpha) for a verified table entry."""
    if type(q) is not int or not 1 <= q <= CAP:
        raise ValueError("q must be an integer between 1 and 10^100 inclusive")
    if not (len(alpha_floor) == DIGITS + 2 and alpha_floor.startswith("0.")
            and alpha_floor.isascii() and alpha_floor[2:].isdigit()):
        raise ValueError("Expected a string with 215 decimal places")
    n = int(alpha_floor[2:])
    lo = q*n // SCALE
    if lo != (q*(n+1)-1) // SCALE:
        raise ValueError("Decimal interval straddles a grid point")
    return lo, lo+1


def farey_pair(n):
    """Propose consecutive order-CAP fractions around the decimal midpoint."""
    a, b = 2*n+1, 2*SCALE
    p0, q0, p1, q1 = 0, 1, 1, 0
    while b:
        v, r = divmod(a, b)
        if q0 + v*q1 > CAP:
            break
        p0, p1 = p1, p0 + v*p1
        q0, q1 = q1, q0 + v*q1
        a, b = b, r
    assert b and q1
    k = (CAP-q0)//q1
    p0, q0 = p0+k*p1, q0+k*q1
    if p0*q1 > p1*q0:
        p0, q0, p1, q1 = p1, q1, p0, q0
    return p0, q0, p1, q1


def row(J, K, alpha):
    # The exact rational midpoint proposes a floor. Strict Arb comparisons
    # certify the entire root enclosure lies inside the open decimal interval.
    mid = alpha.mid().fmpq()
    n = int(mid.numerator)*SCALE // int(mid.denominator)
    assert 0 < n < SCALE
    assert n < SCALE*alpha < n+1
    s = f"0.{n:0{DIGITS}d}"
    a, b, c, d = farey_pair(n)
    # For any j/q strictly between a/b and c/d,
    # q = d*(b*j-a*q) + b*(c*q-d*j) >= b+d > CAP.
    # Hence no grid point j/q with q <= CAP lies in the decimal interval.
    assert 0 <= a < b <= CAP and 0 < c <= d <= CAP
    assert b*c-a*d == 1 and b+d > CAP
    assert a*SCALE < b*n and d*(n+1) < c*SCALE
    for q in (1, b, d, CAP):
        left, right = neighbors(s, q)
        assert left < q*alpha < right
    return f"{J},{K},{s},{a},{b},{c},{d}"


def rebuild():
    import verify_grid_oscillation as osc
    A, Q, short, low = osc.A, osc.Q, osc.short, osc.low
    saved = (osc.ctx.prec, short.rho, short.f, short.H, low.rho, low.f, osc.rho)
    rows = {}
    try:
        # Rebuild all shared rational constants at the precision of osc.checks().
        osc.ctx.prec = 900
        short.rho = low.rho = osc.rho = A(13)/12
        short.f = low.f = A(1)/12
        short.H = osc.rho/2
        for J, first, last in CASES:
            y = osc.locate(J, A(1)/last, osc.asball((Q(11,24)-Q(1,12))**2))
            for K in range(last, first-1, -1):
                t = A(1)/K
                y = osc.solve(y, t)
                alpha, _, _ = osc.verify(y, t)
                rows[J, K] = row(J, K, alpha)
    finally:
        osc.ctx.prec, short.rho, short.f, short.H, low.rho, low.f, osc.rho = saved
    assert len(rows) == 86
    return ("\n".join([HEADER] + [rows[key] for key in sorted(rows)]) + "\n").encode("ascii")


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    parser = ArgumentParser(description="Verify 86 certified grid parameters.")
    parser.add_argument("--create", action="store_true",
                        help="create the CSV without overwriting an existing file")
    args = parser.parse_args()
    expected = rebuild()
    if args.create:
        with TABLE.open("xb") as out:
            out.write(expected)
    if TABLE.read_bytes() != expected:
        raise SystemExit("The CSV does not match the newly certified table.")
    print("PASS 86 roots, 215 decimal places, Farey order 10^100, exact CSV match")


if __name__ == "__main__":
    main()
