"""Replay K=99, n=3434, m=3751 in grouped Gram coordinates.

By default, regenerate the design with the existing certified solver and
compare the complete replay against the CSV beside this file. --csv-only
uses the saved vectors without importing the solver. --export PATH creates
a new CSV with exclusive creation. Python 3.11+, python-flint 0.9.0.
"""
import argparse
import csv
from pathlib import Path

from flint import arb as B, arb_mat as M, ctx

ctx.prec = 320
K, N, MQUERY, J = 99, 3434, 3751, 7
TABLE = Path(__file__).resolve().with_name("saving-replay.csv")
HALF = B(1)/2


def col(lst):
    return M([[x] for x in lst])


def diag(xs):
    return M([[x if i == j else 0 for j in range(len(xs))]
              for i, x in enumerate(xs)])


def eye(n):
    return diag([1]*n)


def dot(a, b):
    return (a.transpose()*b)[0, 0]


def square(v):
    return dot(v, v)


def length(v):
    x = square(v)
    if abs(x) < B("1e-110"):
        return B(0, B("1e-55"))
    return x.sqrt()


def unit(v):
    return v*(1/length(v))


def outer(v):
    return v*v.transpose()


def small(A, eps="1e-65"):
    assert all(abs(x) < B(eps) for x in A.entries())


def direct_sum(blocks):
    n = sum(b.nrows() for b in blocks)
    result = M(n, n)
    offset = 0
    for block in blocks:
        assert block.nrows() == block.ncols()
        for i in range(block.nrows()):
            for j in range(block.ncols()):
                result[offset+i, offset+j] = block[i, j]
        offset += block.nrows()
    return result


def rounded(x, places=30):
    d = 10**places
    n = (x*d+HALF).floor().unique_fmpz()
    assert n is not None, ("ambiguous rounding", x, places)
    n = int(n)
    return ("-" if n < 0 else "")+str(abs(n)//d)+"."+str(abs(n)%d).zfill(places)


class Sector:
    """One orthonormal coordinate for each nonempty cell."""
    def __init__(self, name, left, right):
        self.name = name
        self.left, self.right = left, right
        if left+right == 0:
            cells = [(0, K*N, 1, "all")]
        else:
            assert left+right == MQUERY
            cells = [(1, left, -1, "1q"), (1, N-left, 1, "1u"),
                     (2, right, -1, "2q"), (2, N-right, 1, "2u"),
                     (3, (K-2)*N, 1, "rest")]
        cells = [a for a in cells if a[1]]
        assert sum(size for _, size, _, _ in cells) == K*N
        self.labels = [name+"_"+c[-1] for c in cells]
        self.size = len(cells)
        self.e = col([(B(s)/(K*N)).sqrt() for _, s, _, _ in cells])
        self.D = diag([d for _, _, d, _ in cells])
        P = outer(self.e)
        H = M(self.size, self.size)
        for i in sorted({c[0] for c in cells}):
            m = col([B(s).sqrt() if b == i else 0 for b, s, _, _ in cells])
            H += outer(unit(m))
        self.P, self.B = P, eye(self.size)-H
        self.layers = (P, H-P, self.B)
        for p in self.layers:
            small(p*p-p)
        small(self.D*self.D-eye(self.size))

    def terminal(self, Z, u, v):
        # Solve the original group-space minimization, not its rational
        # simplification in verify_analytic_short.branch().
        de = self.D*self.e
        op = eye(self.size)*Z-self.B*u+(self.D*self.B*self.D)*v
        a, b = op.solve(self.e), op.solve(de)
        c = K*dot(de, a)/(1/v+K*dot(de, b))
        result = (a-b*c)*(B(K).sqrt()/2)
        assert 0 < c < 1
        small(op*result-(self.e-de*c)*(B(K).sqrt()/2), "1e-38")
        return result


E = Sector("E", 3434, 317)
ES = Sector("Es", 317, 3434)
F = Sector("F", 1876, 1875)
FS = Sector("Fs", 1875, 1876)
IDLE = Sector("I", 0, 0)
SECTORS = (E, ES, F, FS, IDLE)
D = direct_sum([s.D for s in SECTORS])
PROJ = [direct_sum([s.layers[i] for s in SECTORS]) for i in range(3)]
SIZE = D.nrows()
NAMES = [label for sector in SECTORS for label in sector.labels]
assert SIZE == len(NAMES) == 19
small(sum(PROJ[1:], PROJ[0])-eye(SIZE))


def pack(vectors):
    return col([a for sector in SECTORS
                for a in vectors.get(sector, M(sector.size, 1)).entries()])


def masses(v):
    result = []
    offset = 0
    for sector in SECTORS:
        vals = v.entries()[offset:offset+sector.size]
        result.append(sum(a*a for a in vals))
        offset += sector.size
    return result


def layers(v):
    return [length(p*v) for p in PROJ]


def prefix(sector, trace):
    """Build steps 2..6, taking step 2 through the one-parameter rotation."""
    e, D0 = sector.e, sector.D
    de = D0*e
    S = length(de-e*dot(de, e))
    a = unit(de-e*dot(de, e))
    d, b = length(sector.B*a), unit(sector.B*a)
    bp = b-a*d
    q = unit(D0*bp-bp*(dot(bp, D0*bp)/square(bp)))
    assert 0 < d < 1 and 0 < S < 1
    for direction in (e, a, b):
        assert abs(dot(direction, q)) < B("1e-75")

    def build(i, s=None):
        p, C, x, _, _, _, _, mu, nu, R, _, _ = trace[J-1-i]
        w = a*x-bp*mu-D0*bp*nu
        if i == 2:
            eta = (1-R*R).sqrt()
            n0 = (w-b*R)*(1/eta)
            q0 = unit(q-n0*dot(q, n0))
            w = b*R+(n0*(1-s*s)+q0*(2*s))*(eta/(1+s*s))
        return D0*(e*p+w*C)

    def nonuniform(v):
        return v-sector.P*v

    def gap(s):
        u = build(2, s)
        return -dot(b, u)-d*length(nonuniform(u))

    lo, hi = B(0), B(1)/(2**23)
    assert gap(lo) > 0 > gap(hi)
    for _ in range(100):
        mid = (lo+hi)/2
        g = gap(mid)
        if g > 0:
            lo = mid
        else:
            assert g < 0
            hi = mid
    assert lo.is_exact() and hi.is_exact() and gap(lo) > 0 > gap(hi)
    s = (lo+hi)/2+B(0, (hi-lo)/2)
    assert 0 < s < B("1e-7") and gap(s).contains(0)
    steps = [build(i, s) for i in range(2, J)]
    weight = square(nonuniform(steps[0]))/(S*S)
    assert 0 < weight < 1
    return s, weight, steps


def design():
    from verify_saving_example import Instance
    Y, trace = Instance(J, K, N, MQUERY).matched(True)
    Z, u, v, tau = Y[-4:]
    s, w, steps = prefix(E, trace)
    ss, ww, swapped = prefix(ES, trace)
    assert abs(ss-s) < B("1e-35") and abs(ww-w) < B("1e-35")
    inputs = [pack({E: E.e*(w/2).sqrt(), ES: ES.e*(w/2).sqrt(),
                    IDLE: IDLE.e*(1-w).sqrt()})]
    inputs += [pack({E: left, ES: right})*HALF.sqrt()
               for left, right in zip(steps, swapped)]
    terminal = {sec: sec.terminal(Z, u, v) for sec in (E, ES, F, FS)}
    inputs += [pack({sec: vec*((1-tau if sec in (E, ES) else tau)/2).sqrt()
                     for sec, vec in terminal.items()})]
    assert len(inputs) == J
    tol = B("1e-33")
    for a in inputs:
        assert abs(square(a)-1) < tol
    for a, b in zip(inputs, inputs[1:]):
        for ki, kj in zip(layers(D*a), layers(b)):
            assert abs(ki-kj) < tol
    p, a, b = layers(D*inputs[-1])
    assert abs(a-B(K-1).sqrt()*p) < tol
    assert abs(K*p*p+b*b-1) < tol
    me, mes, mf, mfs, idle = masses(inputs[-1])
    assert abs(me-mes) < tol and abs(mf-mfs) < tol and idle == 0
    assert abs(mf+mfs-tau*square(terminal[F])) < tol
    assert abs(me+mes-(1-tau)*square(terminal[E])) < tol
    print("First E weight", rounded(w), "rotation", rounded(s))
    print("Terminal tau", rounded(tau), "actual F weight", rounded(mf+mfs))
    return [[rounded(x) for x in a.entries()] for a in inputs], rounded(s), rounded(tau)


def transport(out, target):
    # Each Householder block sends a unit direction to the requested one.
    U = M(SIZE, SIZE)
    for P in PROJ:
        src, dst = unit(P*out), unit(P*target)
        sign = -1 if dot(src, dst) > 0 else 1
        d = src-dst*sign
        assert square(d) > 1
        U += (P-outer(d)*(2/square(d)))*sign
    small(U.transpose()*U-eye(SIZE))
    for P in PROJ:
        small(P*U-U*P)
    return U


LENGTHS = [f"{side}_{layer}" for side in ("in", "out")
           for layer in ("uniform", "between", "within")]
WEIGHTS = ["prob_E", "prob_F", "prob_idle", "prob_E_3434_317",
           "prob_E_317_3434", "prob_F_1876_1875", "prob_F_1875_1876"]
HEAD = ["round"]+LENGTHS+WEIGHTS+["rotation_s", "terminal_tau"]+NAMES


def summaries(state, out):
    me, mes, mf, mfs, idle = masses(state)
    weights = [me+mes, mf+mfs, idle, me, mes, mf, mfs]
    return [rounded(x, 24) for x in layers(state)+layers(out)+weights]


def correct(initial, out, maps, rows):
    """Exact final readout via a quadratic, with the six nominal maps fixed."""
    idle = pack({IDLE: IDLE.e})
    aux = D*idle
    for U in maps:
        aux = D*(U*aux)
    Q = PROJ[0]*(K-1)-PROJ[1]
    c0, c1, c2 = dot(out, Q*out), 2*dot(out, Q*aux), dot(aux, Q*aux)
    assert B("-3.13e-33") < c0 < B("-3.12e-33")
    assert B(".01193") < c1 < B(".01194")
    assert B("97.99") < c2 < B("98")
    delta = -2*c0/(c1+(c1*c1-4*c0*c2).sqrt())
    assert B("2.61e-31") < delta < B("2.62e-31")
    print("Readout quadratic", *(c.str(15) for c in (c0, c1, c2)))
    print("Initial idle amplitude correction before renormalizing", delta.str(15))
    state = unit(initial+idle*delta)
    small(state-initial, "1e-30")
    small(PROJ[0]*state-state)
    for i, row in enumerate(rows):
        end = D*state
        assert summaries(state, end) == row[1:1+len(LENGTHS)+len(WEIGHTS)]
        me, mes, mf, mfs, mi = masses(state)
        if i:
            assert abs(mi) < B("1e-59")
        if i < J-1:
            assert abs(mf)+abs(mfs) < B("1e-65")
            state = maps[i]*end
    small(end-unit(out+aux*delta))
    check = dot(end, Q*end)
    assert check.contains(0) and abs(check) < B("1e-65")
    print("Corrected readout: exact zero by the quadratic identity.")


def replay(saved, s, tau):
    """Use only the rounded input directions, independently of the solver."""
    assert len(saved) == J and all(len(v) == SIZE for v in saved)
    targets = [col([B(x) for x in row]) for row in saved]
    initial = unit(PROJ[0]*targets[0])
    state = initial
    maps, rows = [], []
    for i, target in enumerate(targets, 1):
        small(state-target, "1e-27")
        out = D*state
        lout = layers(out)
        assert abs(square(state)-1) < B("1e-65")
        assert abs(square(out)-1) < B("1e-65")
        me, mes, mf, mfs, idle = masses(state)
        assert abs(me-mes)+abs(mf-mfs) < B("1e-65")
        if i != 1:
            assert abs(idle) < B("1e-65")
        if i != J:
            assert abs(mf)+abs(mfs) < B("1e-65")
        rows.append([str(i)]+summaries(state, out)
                    +[s if i == 2 else "", tau if i == J else ""]+saved[i-1])
        print(i, *(rounded(x, 15) for x in lout))
        if i < J:
            U = transport(out, targets[i])
            maps.append(U)
            state = U*out
            for a, b in zip(lout, layers(state)):
                assert abs(a-b) < B("1e-65")

    p, a, b = lout
    root = B(K-1).sqrt()
    gap = root*p-a
    failure = gap*gap/K
    success = b*b+(p+root*a)**2/K
    print("Rounded replay: signed readout gap", gap.str(15))
    print("Rounded replay: failure", failure.str(15))
    assert abs(gap) < B("1e-27")
    assert B("2.61e-68") < failure < B("2.62e-68")
    assert abs(failure+success-1) < B("1e-65")
    back = D*out
    for U in reversed(maps):
        back = D*(U.transpose()*back)
    small(back-initial, "1e-60")
    correct(initial, out, maps, rows)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--csv-only", action="store_true",
                       help="take the signed directions from the CSV without the solver")
    group.add_argument("--export", type=Path, help="write a new table, never overwrite")
    args = parser.parse_args()
    if args.export is None:
        with TABLE.open(encoding="utf-8", newline="") as f:
            header, *expected = csv.reader(f)
        assert header == HEAD and len(expected) == J
        assert all(len(row) == len(HEAD) for row in expected)
    if args.csv_only:
        source = ([row[-SIZE:] for row in expected],
                  expected[1][HEAD.index("rotation_s")],
                  expected[-1][HEAD.index("terminal_tau")])
    else:
        source = design()
    rows = replay(*source)
    if args.export is not None:
        with args.export.open("x", encoding="utf-8", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows([HEAD]+rows)
        print("Created", args.export)
        return
    for i, (got, saved) in enumerate(zip(rows, expected), 1):
        for name, x, y in zip(HEAD, got, saved):
            assert x == y, (i, name, x, y)
    print("PASS:", "CSV-only replay" if args.csv_only else "regenerated design and replay")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    main()
