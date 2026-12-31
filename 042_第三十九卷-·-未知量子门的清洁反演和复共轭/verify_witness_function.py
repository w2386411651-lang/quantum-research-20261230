"""Check the one-query decision criterion on explicit partial functions.

Python >=3.9, standard library only.  This reference implementation enumerates
LP bases on small examples.  Use polynomial LP and normal-form routines for the
bit-complexity bound in capacity-witness-function.md.  Do not run with -O.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt, lcm


def odd(a):
    assert a > 0
    return a // (a & -a)


def scale(a, row):
    return [a * x for x in row]


def sum_rows(c, rows):
    return [sum(a * x for a, x in zip(c, col)) for col in zip(*rows)]


class Lattice:
    """Integer generators as rows; Euclidean row operations with multipliers."""

    def __init__(self, rows):
        self.s = len(rows)
        width = len(rows[0])
        v = [list(r) + [int(i == j) for j in range(self.s)]
             for i, r in enumerate(rows)]
        self.basis = []
        k = 0
        for j in range(width):
            if k == len(v):
                break
            for i in range(k + 1, len(v)):
                while v[i][j]:
                    q = v[k][j] // v[i][j]
                    v[k], v[i] = v[i], [a - q*b for a, b in zip(v[k], v[i])]
            if v[k][j]:
                self.basis.append((j, v[k][:width], v[k][width:]))
                k += 1
        self.kernel = [v[i][width:] for i in range(k, len(v))]
        assert all(not any(row[:width]) for row in v[k:])

    def solve(self, rhs):
        """Return odd order modulo D-span (0 for no rational solution), lift."""
        rem = list(map(F, rhs))
        sol = [F(0)] * self.s
        order = 1
        for j, row, lift in self.basis:
            t = rem[j] / row[j]
            if t:
                order = lcm(order, odd(t.denominator))
                rem = [x - t*y for x, y in zip(rem, row)]
                sol = [x + t*y for x, y in zip(sol, lift)]
        if any(rem):
            return 0, None
        return order, sol


def relative_interior(A, b):
    """A is stored as a list of columns. Average all feasible LP bases."""
    rank = len(Lattice(list(zip(*A))).basis)
    total = [F(0)] * len(A)
    count = 0
    for support in combinations(range(len(A)), rank):
        tab = Lattice([A[i] for i in support])
        if tab.kernel:
            continue
        _, x = tab.solve(b)
        if x is not None and min(x) >= 0:
            count += 1
            for j, y in zip(support, x):
                total[j] += y
    if count:
        return [x / count for x in total]
    return None


def make_positive(tab, sol, target):
    """Correct signs by dyadic approximation in the integral kernel."""
    if min(sol) > 0:
        return sol
    ker = tab.kernel
    diff = [x - y for x, y in zip(target, sol)]
    _, coeff = Lattice(ker).solve(diff)
    assert coeff is not None and min(target) > 0
    norm = max(sum(map(abs, col)) for col in zip(*ker))
    N = 1
    while norm >= N * min(target):
        N *= 2
    move = sum_rows([F((N * x) // 1, N) for x in coeff], ker)
    return [x + y for x, y in zip(sol, move)]


def matrices(table):
    assert table and len(set(map(len, table))) == 1
    assert all(set(x) <= set("01") for x in table)
    rows = [[1] + [1-2*int(c) for c in x] for x in table]
    Z = list(zip(*rows))
    labels = list(table.values())
    classes = list(dict.fromkeys(labels))
    masks = [[int(y == answer) for y in labels] for answer in classes]
    eq = {tuple(x*y for x, y in zip(rows[i], rows[j]))
          for i, j in combinations(range(len(rows)), 2) if labels[i] != labels[j]}
    eq = [tuple([1]*len(Z))] + sorted(eq)
    return Z, masks, list(zip(*eq)), [1] + [0]*(len(eq)-1)


def check_yes(table, d, q):
    Z, masks, A, b = matrices(table)
    assert sum_rows(q, A) == b
    assert all(t >= 0 and c >= 0 and bool(c) == bool(t) for c, t in zip(d, q))
    assert all(not c or (odd(c) == c and odd((t/(c*c)).denominator) == 1)
               for c, t in zip(d, q))
    rows = [scale(c, z) for c, z in zip(d, Z) if c]
    tab = Lattice(rows)
    for row in rows:
        for mask in masks:
            proj = [x*y for x, y in zip(row, mask)]
            u, coeff = tab.solve(proj)
            assert u == 1 and sum_rows(coeff, rows) == proj
            assert all(odd(x.denominator) == 1 for x in coeff)


def decide(table):
    """Mapping bit strings -> labels. Return status, d trajectory and q."""
    Z, masks, A, b = matrices(table)
    s = len(Z)
    K = max(isqrt(r**r) >> (r-1) for r in range(1, s+1))
    L = K.bit_length()
    bound = 1 << (s*L*L)
    d = [1]*s
    history = []
    last_support = None
    while True:
        S = [i for i in range(s) if d[i]]
        if S != last_support:
            target = relative_interior([A[i] for i in S], b) if S else None
            if target is None:
                return "LP", history, None
            for i, x in zip(S, target):
                if not x:
                    d[i] = 0
            S = [i for i in S if d[i]]
            target = [x for x in target if x]
            last_support = S
        history.append(tuple(d))
        assert len(history) <= 1 + s*(1 + s*L*L)
        wt = Lattice([scale(d[i]**2, A[i]) for i in S])
        u, sol = wt.solve(b)
        if u != 1:
            return "weight", history, None
        tab = Lattice([scale(d[i], Z[i]) for i in S])
        new = d.copy()
        for i in S:
            for mask in masks:
                m, _ = tab.solve([x*y for x, y in zip(Z[i], mask)])
                assert m  # rational span follows from a positive solution
                new[i] = lcm(new[i], m)
            if new[i] > bound:
                new[i] = 0
        if new == d:
            t = make_positive(wt, sol, [x/d[i]**2 for i, x in zip(S, target)])
            q = [F(0)] * s
            for i, x in zip(S, t):
                q[i] = x * d[i]**2
            check_yes(table, d, q)
            return "YES", history, q
        d = new


def compact():
    return {x: int(i < 5) for i, x in enumerate(
        "1001000 0101000 0011000 1000100 1000010 0001111 1110001 1111110".split())}


def walsh_example(m):
    """Rows of (J-2I, +/- H_m); move the constant to index 0."""
    assert m >= 4 and odd(m) == 1
    table = {}
    for i in range(m):
        a = [1 - 2*(i == j) for j in range(m)]
        b = [(-1)**bin(i & j).count("1") for j in range(m)]
        for sign in [1, -1]:
            # The first X coordinate becomes idle after a row sign change.
            row = a + scale(sign, b)
            table["".join(str(int(x != row[0])) for x in row[1:])] = int(sign > 0)
    assert len(table) == 2*m
    return table


def tests():
    status, hist, q = decide(compact())
    assert (status, hist, q) == ("weight", [(1,)*8, (1,) + (3,)*6 + (1,)], None)
    _, _, A, b = matrices(compact())
    assert not Lattice(A).kernel and sum_rows([F(1, 8)]*8, A) == b
    Z, masks, _, _ = matrices(compact())
    tab = Lattice(Z)
    assert not tab.kernel
    for i, z in enumerate(Z):
        _, v = tab.solve([x*y for x, y in zip(z, masks[0])])
        for j, x in enumerate(v):
            if i in (0, 7) or j in (0, 7):
                e = 9 if i in (0, 7) and j in (0, 7) else 3
            elif (i <= 3) == (j <= 3):
                e = 24*(i == j) - 7
            else:
                e = 1
            assert 24*x == e
    five = {x: int(i < 3) for i, x in enumerate(
        "10000 01000 00100 00011 11101 11110".split())}
    _, _, A, b = matrices(five)
    assert not Lattice(A).kernel and sum_rows([F(1, 6)]*6, A) == b
    assert decide(five) == ("weight", [(1,)*6], None)
    print("NO: five bits at d=1, seven bits after six factors 3.")

    extended = {x+str(y): y for x, y in compact().items()}
    status, hist, q = decide(extended)
    assert status == "YES" and q == [F(1, 2)] + [0]*7 + [F(1, 2)]
    assert hist[-1] == (1,) + (0,)*7 + (1,)
    assert len(hist) > 2
    for j, d in enumerate(hist[:-1]):
        assert d == (1,) + (3**j,)*6 + (1, 1)
    print("YES: extended example; %d rounds, final support {0,8}." % len(hist))

    for m in (4, 8, 16):
        table = walsh_example(m)
        status, hist, q = decide(table)
        c = m//2 - 1
        assert status == "YES" and len(hist) == 1 + (m > 4)
        assert hist[-1] == (1,)*m + (c,) + (1,)*(m-1)
        assert q == [F(1, 2*m)]*m + [F(2*c*c, m*m)] + [F(2, m*m)]*(m-1)
        assert not Lattice(matrices(table)[2]).kernel
        print("YES: Walsh pair m=%d, forced odd divisor %d." % (m, c))

    inputs = [format(i, "02b") for i in range(4)]
    yes = 0
    for y in product(range(4), repeat=4):
        table = {x: label for x, label in zip(inputs, y) if label}
        if not table:
            continue
        # Independent brute check of all half-integer distributions.
        feasible = any(
            sum(q) == 2 and all(
                sum(q[j+1] for j in range(2) if a[j] != b[j]) == 1
                for a, b in combinations(table, 2) if table[a] != table[b])
            for q in product(range(3), repeat=3))
        assert (decide(table)[0] == "YES") == feasible
        yes += feasible
    print("Two-bit partial functions, up to three labels: %d/255 YES." % yes)

    inputs = [format(i, "03b") for i in range(8)]
    yes = 0
    for y in product(range(2), repeat=8):
        table = dict(zip(inputs, y))
        parity = any(all((bin(mask & i).count("1") % 2) == (y[i] ^ y[0])
                         for i in range(8)) for mask in range(7))
        assert (decide(table)[0] == "YES") == parity
        yes += parity
    assert yes == 14
    print("Three-bit total Boolean functions: 14/256 YES.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions.")
    tests()
