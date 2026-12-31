"""Seven-address partial search, one bit query and no false labels.

Standalone, Python 3.10+. Run with --gates to emit the actual coordinate
operations in time order (indices 0..55). No floating-point arithmetic.
"""
import sys
from collections import Counter
from fractions import Fraction as F
from math import isqrt


N = 56
M = 36
L = 22
W = 13
U = 1 << M
lam = 1 - F(1, 1 << L)
a = F(1, 1 << W)


def squares(q):
    # Exact squares of g,h,c,d,e,f,r,t at q=sqrt(201).
    return ((45-q)/(64*q), (3*q-15)/(16*q), (q-5)/320, (45-q)/240,
            F(1, 8), F(1, 4), F(1, 12), (250*q-2130)/(256*q))


def approximate():
    scale = 10**80
    n = isqrt(201 * scale**2)
    low, high = F(n, scale), F(n+1, scale)
    assert low**2 < 201 < high**2
    out = []
    # These functions are monotone or constant on [low,high].
    for x, y in zip(squares(low), squares(high)):
        left, right = sorted((x, y))
        j = isqrt((U*U*left)//1)
        assert F(j, U)**2 <= left <= right < F(j+1, U)**2
        out.append(F(j, U))
    return low, high, out


low, high, (g, h, c, d, e, f, r, t) = approximate()
x = 2*(2*g*c - 3*h*d)    # unscaled first row for a marked A address
y = 2*(4*g*c - h*d)      # unscaled first row for a marked B address
ea, eb = -t-x, -y
k1 = lam**2*(eb-ea)/(2*a)
k0 = lam**2*(2*ea-eb)/a

# Four-square witnesses. Each tuple is divided by the corresponding power.
PAD = (
    (58, (71905278787057, 64206017244110, 59375920619985, 120079479518806)),
    (36, (206193, 17460, 65357, 478132)),
    (36, (64350, 239180, 312662, 393888)),
    (36, (0, 0, 0, 0)),
    (36, (57232, 45968, 33616, 131320)),
    (104, (3446477922336200253174016444, 1681634698686797348226287092,
           290668680196803229564502476, 13467322228317751649572561616))
)


def fresh():
    return [F(0)]*N


def dot(v, w):
    return sum(b*c for b, c in zip(v, w))


def pad(v, start, index):
    bits, nums = PAD[index]
    assert not any(v[start:start+4])
    v[start:start+4] = [F(n, 1 << bits) for n in nums]
    assert len(v) == N and dot(v, v) == 1


def pairs(values):
    state = fresh()
    assert len(values) == 7
    for j, u in enumerate(values):
        state[2*j:2*j+2] = (F(u), -F(u))
    return state


def vectors():
    initial = pairs([lam*g]*4 + [lam*h]*3)
    initial[42:52] = [a, -a]*4 + [a, a]
    pad(initial, 52, 0)
    read = [
        pairs([c]*4 + [-d]*3),
        pairs([e, e, -e, -e, 0, 0, 0]),
        pairs([e, -e, e, -e, 0, 0, 0]),
        pairs([e, -e, -e, e, 0, 0, 0]),
        pairs([0, 0, 0, 0, f, -f, 0]),
        pairs([0, 0, 0, 0, r, r, -2*r]),
    ]
    for i, p in enumerate((1, 2, 2, 2, 3, 4)):
        pad(read[i], 14+4*i, p)
    correct = fresh()
    correct[0] = lam
    correct[42:52:2] = [k1]*4 + [k0]
    pad(correct, 38, 5)
    return initial, read, correct


def apply(v, gate, mark=None):
    op, *idx = gate
    if op == 'Z':
        i, = idx
        v[i] = -v[i]
    elif op == 'X':
        i, j = idx
        v[i], v[j] = v[j], v[i]
    elif op == 'H':
        i, j, l, m = idx
        b, c, d, e = (v[t] for t in idx)
        v[i], v[j], v[l], v[m] = ((b+c+d+e)/2, (b-c+d-e)/2,
                                    (b+c-d-e)/2, (b-c-d+e)/2)
    else:
        assert gate == ('O',) and mark in range(7)
        # One invocation on the entire workspace, not four branch queries.
        for block in range(4):
            i = block*14 + 2*mark
            v[i], v[i+1] = v[i+1], v[i]


def run(state, gates, mark=None):
    for op in gates:
        apply(state, op, mark)


def replay_integer(circuit, mark):
    # Independent replay with one common denominator; Walsh signs come
    # from parity of the binary dot product of local row and column.
    nums = [1] + [0]*(N-1)
    den = 1
    for op, *idx in circuit:
        if op == 'H':
            old = [nums[j] for j in idx]
            den *= 2
            nums = [2*v for v in nums]
            for j, target in enumerate(idx):
                nums[target] = sum((-1)**((j & i).bit_count())*old[i]
                                   for i in range(4))
        elif op == 'O':
            nums = [nums[i ^ int((i//2) % 7 == mark)] for i in range(N)]
        elif op == 'Z':
            nums[idx[0]] *= -1
        else:
            assert op == 'X'
            i, j = idx
            nums[i], nums[j] = nums[j], nums[i]
    assert sum(n*n for n in nums) == den*den
    return [F(n, den) for n in nums]


def align(rows):
    # Column action maps row i (transposed) to basis vector i.
    # Thus applying the same operations to a state reads its inner products.
    assert all(dot(v, w) == (i == j) for i, v in enumerate(rows)
               for j, w in enumerate(rows))
    vectors = [row[:] for row in rows]
    gates = []

    def emit(op, *idx):
        assert len(set(idx)) == len(idx) and all(0 <= j < N for j in idx)
        gate = (op,) + idx
        gates.append(gate)
        for v in vectors:
            apply(v, gate)

    for j, v in enumerate(vectors):
        while (den := max(q.denominator for q in v)) > 1:
            assert den & (den-1) == 0
            odd = [i for i, q in enumerate(v) if q.denominator == den]
            assert len(odd) % 4 == 0
            for i in odd:
                if v[i].numerator % 4 != 1:
                    emit('Z', i)
            for i in range(0, len(odd), 4):
                emit('H', *odd[i:i+4])
            assert max(q.denominator for q in v) <= den//2
        i, = [i for i, q in enumerate(v) if q]
        if v[i] < 0:
            emit('Z', i)
        if i != j:
            emit('X', i, j)
    assert all(row[i] == (i == j) for j, row in enumerate(vectors)
               for i in range(N))
    return gates


def bracket(q, n=15):
    scale = 10**n
    k = (q*scale)//1
    assert F(k, scale) < q < F(k+1, scale)
    return f'{k//scale}.{k%scale:0{n}d}'


def ideal(q, mark):
    return (113*q-525)/(128*q) if mark < 4 else (q-5)/q


def main():
    initial, read, correct = vectors()
    prepare = align([initial])[::-1]
    detect = align(read)
    repair = align([correct])
    assert all(i < 38 for gate in detect for i in gate[1:])
    assert all(i == 0 or 38 <= i <= 51 for gate in repair for i in gate[1:])
    circuit = prepare + [('O',)] + detect + repair
    assert Counter(g[0] for g in circuit) == dict(O=1, X=7, Z=772, H=372)
    assert y == -F(31613948223, 1 << 71)
    wrong = (lam*y)**2
    assert F(179, 10**24) < wrong < F(180, 10**24)
    values = []
    for mark in range(7):
        v = fresh()
        v[0] = F(1)
        run(v, prepare)
        assert v == initial
        apply(v, ('O',), mark)
        assert all(v[42+2*j] == (a if j != mark else -a) for j in range(4))
        assert v[50] == a and not any(v[14:42])
        before = v[:]
        run(v, detect)
        assert v[:6] == [dot(before, row) for row in read]
        assert v[0] == lam*(x if mark < 4 else y)
        assert not any(v[38:42])
        if mark < 4:
            assert not any(v[4:6])
        else:
            assert dot(v[:4], v[:4]) == wrong > 0
        before = v[:]
        run(v, repair)
        assert v[0] == dot(before, correct)
        assert v[0] == (-lam**2*t if mark < 4 else 0)
        assert v[1:6] == before[1:6] and dot(v, v) == 1
        assert not any(v[4:6] if mark < 4 else v[:4])
        if mark < 4:
            expected = lam**4*t*t + 3*(4*lam*g*e)**2
        elif mark < 6:
            expected = (4*lam*h)**2*(f*f+r*r)
        else:
            expected = (8*lam*h*r)**2
        success = dot(v[:6], v[:6])
        assert success == expected == 1-dot(v[6:], v[6:])
        # Both ideal block probabilities increase with q=sqrt(201).
        assert (1-F(1, 10**6))*ideal(high, mark) < success < ideal(low, mark)
        values.append(success)
        assert v == replay_integer(circuit, mark)

    average = sum(values)/7
    assert average > F(4, 7)
    assert 0 < (209-5*high)/224-average < (209-5*low)/224-average < F(1, 2000000)
    if '--gates' in sys.argv:
        for gate in circuit:
            print(*gate)
        return
    print('Scaled floors g h c d e f r t:', *[int(U*v) for v in (g,h,c,d,e,f,r,t)])
    for label, gates in [('Prepare', prepare), ('Read', detect), ('Repair', repair),
                         ('Total', circuit)]:
        print(label, len(gates), dict(Counter(g[0] for g in gates)))
    print('Pre-repair wrong probability for marks 5,6,7:', wrong)
    print('Post-repair wrong probability: 0 on all seven marks')
    print('Success strict lower endpoints, interval width 1e-15:')
    for j, q in enumerate(values, start=1):
        print(j, bracket(q))
    print('Average', bracket(average))
    print('PASS: all gates, one bit query, exact zeros and relative error < 1e-6.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O to enable assertions.')
    main()
