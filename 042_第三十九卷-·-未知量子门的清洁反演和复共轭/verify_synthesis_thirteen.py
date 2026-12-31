"""Two exact circuits for [[5,-12],[12,5]]/13. Python standard library.

All primitive gates are X, CX, CCX, K=H tensor H, A=R_minus and B=R_plus.
--gates prints the two forward-only circuits in execution order.
"""
import argparse
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache

# Coordinates in Q[x,y,z]/(x^2-3,y^2-13,13 z^2-5+2x).
# Basis index i+2*j+4*k represents x^i y^j z^k with i,j,k in {0,1}.
cache = lru_cache(maxsize=None)


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def basis(i):
    return tuple(F(j == i) for j in range(8))


def scale(v, k):
    return tuple(a*k for a in v)


ZERO = (F(0),)*8
ONE, X, Y, Z = map(basis, (0, 1, 2, 4))


def value(q):
    return scale(ONE, F(q))


def add(*vectors):
    return tuple(sum(col) for col in zip(*vectors))


def reduce_pair(i, j):
    k = i ^ j
    common = i & j
    factor = (3 if common & 1 else 1)*(13 if common & 2 else 1)
    if not common & 4:
        return ((k, F(factor)),)
    # z^2 = (5 - 2x)/13. If k already contains x, reduce another x^2 to 3.
    return ((k, F(5*factor, 13)), (k ^ 1, F((-6 if k & 1 else -2)*factor, 13)))


TABLE = [[reduce_pair(i, j) for j in range(8)] for i in range(8)]


@cache
def mul(u, v):
    out = [F(0)]*8
    for i, a in enumerate(u):
        if a:
            for j, b in enumerate(v):
                if b:
                    for k, c in TABLE[i][j]:
                        out[k] += a*b*c
    return tuple(out)


C0 = Z
C1 = scale(mul(mul(Y, Z), add(value(5), scale(X, 2))), F(1, 13))
S0 = mul(C0, add(ONE, X))
S1 = mul(C1, add(X, value(-1)))
ROTATIONS = {'A': (C0, S0), 'B': (C1, S1)}
HIT = F(1, 13)
TARGET = ((F(5, 13), F(-12, 13)), (F(12, 13), F(5, 13)))


def constants():
    check(mul(X, X) == value(3) and mul(Y, Y) == value(13), 'integer roots')
    for (c, s), sig in zip(ROTATIONS.values(), (-1, 1)):
        check(mul(c, c) == scale(add(value(5), scale(X, 2*sig)), HIT), 'cosine')
        check(add(mul(c, c), mul(s, s)) == ONE, 'unit norm')
    check(mul(C0, C1) == scale(Y, HIT), 'joint cosine product')
    check(mul(S0, S1) == scale(Y, 2*HIT), 'joint sine product')


# Wire numbers, least significant first. Q0..Q4 are the signal register.
D, Q0, Q1, Q2, Q3, Q4, H, T = range(8)
SIGNAL = (Q0, Q1, Q2, Q3, Q4)
WORK_MASK = (1 << H) | (1 << T)


def inverse(gates):
    out = []
    for gate in reversed(gates):
        op, *wires = gate
        if op in ROTATIONS:
            q, = wires
            out.extend([('X', q), gate, ('X', q)])
        else:
            check(op in ('X', 'CX', 'CCX', 'K'), 'unknown primitive')
            out.append(gate)
    return out


def phase(*wires, spare=Q0):
    check(spare not in wires and 1 <= len(wires) <= 3, 'phase wires')
    k = ('K', wires[-1], spare)
    return [k, (('X', 'CX', 'CCX')[len(wires)-1], *wires), k]


def prepare():
    # Complement Q0 and Q1, so Q0=Q1=1 denotes the original joint 00 event.
    return [('A', Q0), ('B', Q1), ('X', Q0), ('X', Q1), ('K', Q2, Q3)]


def select():
    # H=hit, T=both coins one, Q3=coin parity.
    flags = [('CCX', Q0, Q1, H), ('CCX', Q2, Q3, T), ('CX', Q2, Q3)]
    # On hit, negate for all nonzero coin words.
    g = flags + phase(H, Q3) + phase(H, T)
    # On miss with odd parity use J=XZ; on miss with T=1 flip Q4.
    g += [('X', H)] + phase(H, Q3, D)
    g += [('CCX', H, Q3, D), ('CCX', H, T, Q4), ('X', H)]
    return g + inverse(flags)


def reflection():
    flip = [('X', q) for q in SIGNAL]
    flags = [('CCX', Q0, Q1, H), ('CCX', Q2, Q3, T)]
    return flip + flags + phase(H, T, Q4, spare=D) + inverse(flags) + inverse(flip)


def minus_identity():
    return [('X', D)] + phase(D) + [('X', D)] + phase(D)


def direct():
    return (inverse([('B', D)]) + [('A', D)])*2


def compiled():
    v = prepare()
    w = v + select() + inverse(v)
    r = reflection()
    return w, w + r + inverse(w) + r + w + minus_identity()


@cache
def local(op, items):
    if op == 'K':
        return tuple(scale(add(*(scale(x, (-1)**((i & j).bit_count()))
                                   for j, x in enumerate(items))), F(1, 2)) for i in range(4))
    c, s = ROTATIONS[op]
    x, y = items
    return (add(mul(c, x), scale(mul(s, y), -1)), add(mul(s, x), mul(c, y)))


def run(gates, inp, wires=8):
    # Every nonzero coordinate is retained, including work qubits.
    state = {inp: ONE}
    for op, *ids in gates:
        check(len(set(ids)) == len(ids) and all(0 <= q < wires for q in ids), 'invalid wires')
        if op in ('X', 'CX', 'CCX'):
            check(len(op) == len(ids), 'incorrect controlled-X')
            mask = sum(1 << q for q in ids[:-1])
            x = 1 << ids[-1]
            state = {k ^ x if k & mask == mask else k: v for k, v in state.items()}
        else:
            check((op == 'K' and len(ids) == 2) or (op in ROTATIONS and len(ids) == 1),
                  'incorrect local gate')
            offsets = [0]
            for q in ids:
                offsets += [x | (1 << q) for x in offsets]
            keys = {k & ~offsets[-1] for k in state}
            out = {}
            for start in keys:
                chunk = tuple(state.get(start | x, ZERO) for x in offsets)
                for x, a in zip(offsets, local(op, chunk)):
                    if a != ZERO:
                        out[start | x] = a
            state = out
    return state


def verify_selector():
    # Complete computational basis, including both values of Q4.
    for inp in range(64):
        hit = inp & 6 == 6
        coins = (inp >> Q2) & 3
        out = inp
        sign = 1
        if hit:
            if coins:
                sign = -1
        elif coins in (1, 2):
            sign = -1 if inp & 1 else 1
            out ^= 1
        elif coins == 3:
            out ^= 1 << Q4
        check(run(select(), inp) == {out: value(sign)}, 'selected action')
        check(run(reflection(), inp) == {inp: value(-1 if inp < 2 else 1)}, 'reflection')
        check(run(minus_identity(), inp) == {inp: value(-1)}, 'global minus')


def describe(label, gates, verbose):
    print(label, 'gates:', len(gates), dict(Counter(gate[0] for gate in gates)))
    if verbose:
        for i, gate in enumerate(gates, 1):
            print(label, i, *gate)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--gates', action='store_true', help='list the direct and amplified gates')
    args = parser.parse_args()
    constants()
    verify_selector()
    w, circuit = compiled()
    short = direct()
    for column in (0, 1):
        expected = {i: value(TARGET[i][column]) for i in range(2)}
        check(run(short, column, wires=1) == expected, 'direct synthesis')
        trial = run(prepare(), column)
        hit = [mul(v, v) for k, v in trial.items() if k & 6 == 6]
        check(add(*hit) == value(HIT), 'joint probability')
        state = run(w, column)
        check(not any(k & WORK_MASK for k in state), 'work leakage')
        block = {i: x for i, x in state.items() if i < 2}
        check(block == {i: scale(x, F(1, 2)) for i, x in expected.items()}, 'LCU block')
        check(add(*(mul(v, v) for v in block.values())) == value(F(1, 4)), 'block probability')
        check(run(circuit, column) == expected, 'amplified synthesis and clean work')
    describe('direct', short, args.gates)
    describe('block', w, False)
    describe('amplified', circuit, args.gates)
    print('Verified both columns, joint event 1/13, block R/2, and all ancillas returned to zero.')


if __name__ == '__main__':
    main()
