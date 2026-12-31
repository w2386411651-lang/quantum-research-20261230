"""Seven forward calls to a symbolic qubit U. No external packages.

The simulator applies X, CX, CCX, H tensor H and U, one gate at a time.
--gates     print all elementary gates on numbered wires
--routing   print the source, destination, Pauli and coefficients of each block
--branches  print both symbolic amplitudes on every branch before/after each U
The two input basis columns are tagged by the formal variables v0 and v1.
"""
import argparse
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache

BRANCH = tuple(range(8))
DATA = 8
SCRATCH = tuple(range(9, 16))
SPARE = 16
LABELS = range(256)
NAMES = ('a', 'b', 'c', 'd', 'v0', 'v1')
CACHE = lru_cache(maxsize=None)


def require(b, s):
    if not b:
        raise ValueError(s)


# A polynomial is stored as a canonical list of (exponent tuple, rational)
# pairs, interned to an integer id. A zero amplitude is id 0.
polys, ids = [], {}


def intern(d):
    key = tuple(sorted((m, F(c)) for m, c in d.items() if c))
    if key not in ids:
        ids[key] = len(polys)
        polys.append(key)
    return ids[key]


def variable(i):
    return intern({tuple(int(k == i) for k in range(6)): 1})


ZERO = intern({})
ONE = intern({(0,)*6: 1})
A, B, C, D, V0, V1 = map(variable, range(6))


@CACHE
def add(x, y):
    d = dict(polys[x])
    for m, v in polys[y]:
        d[m] = d.get(m, 0)+v
    return intern(d)


@CACHE
def scale(x, k):
    return intern({m: k*v for m, v in polys[x]})


@CACHE
def times(x, y):
    d = {}
    for e, c in polys[x]:
        for f, b in polys[y]:
            g = tuple(i+j for i, j in zip(e, f))
            d[g] = d.get(g, 0)+c*b
    return intern(d)


def pretty(x):
    terms = []
    for m, c in polys[x]:
        powers = [s+('^'+str(k) if k > 1 else '') for k, s in zip(m, NAMES) if k]
        terms.append(str(c)+'*'+'*'.join(powers))
    return '+'.join(terms).replace('+-', '-') if terms else '0'


@CACHE
def walsh(x, y, z, w):
    # Local K gate, first argument is the less significant bit.
    u, v = add(x, y), add(x, scale(y, -1))
    r, s = add(z, w), add(z, scale(w, -1))
    return tuple(scale(t, F(1, 2)) for t in
                 (add(u, r), add(v, s), add(u, scale(r, -1)), add(v, scale(s, -1))))


@CACHE
def unknown(x, y):
    return add(times(A, x), times(B, y)), add(times(C, x), times(D, y))


def mix_gate(state, i, j=None):
    # Group amplitudes by the unaffected wires. Neither the ancillas nor
    # the branch coordinates are projected out at any time.
    a = 1 << i
    if j is None:
        mask, offsets, transform = a, (0, a), unknown
    else:
        b = 1 << j
        mask, offsets, transform = a | b, (0, a, b, a | b), walsh
    out = {}
    for k in {s & ~mask for s in state}:
        vector = transform(*(state.get(k | d, ZERO) for d in offsets))
        for d, v in zip(offsets, vector):
            if v != ZERO:
                out[k | d] = v
    return out


class Circuit:
    def __init__(self, args):
        self.args = args
        self.state = {0: V0, 1 << DATA: V1}
        self.count = Counter()
        self.size = 0
        self.calls = 0

    def gate(self, op, *p):
        require(len(set(p)) == len(p) and all(0 <= i <= SPARE for i in p),
                'illegal gate wires')
        self.size += 1
        self.count[op] += 1
        if self.args.gates:
            print('gate', self.size, op, *p)
        if op == 'K':
            self.state = mix_gate(self.state, *p)
        elif op == 'U':
            require(p == (DATA,), 'wrong unknown target')
            self.calls += 1
            self.snapshot('before')
            self.state = mix_gate(self.state, DATA)
            self.snapshot('after')
        else:
            require(op in ('X', 'CX', 'CCX') and len(p) == len(op), 'illegal fixed gate')
            flip = 1 << p[-1]
            controls = sum(1 << i for i in p[:-1])
            self.state = {(k ^ flip if k & controls == controls else k): v
                          for k, v in self.state.items()}

    def clear(self):
        require(all(k < (1 << (DATA+1)) for k in self.state), 'scratch leakage')

    def snapshot(self, title):
        self.clear()
        if self.args.branches:
            for k in LABELS:
                print('U', self.calls, title, k,
                      pretty(self.state.get(k, 0)), pretty(self.state.get(k | (1 << DATA), 0)))

    def phase(self, *wires):
        # Z, CZ and CCZ via conjugating X, CX and CCX on their target by K.
        gates = ('X', 'CX', 'CCX')
        self.gate('K', wires[-1], SPARE)
        self.gate(gates[len(wires)-1], *wires)
        self.gate('K', wires[-1], SPARE)

    def flag(self, wires, number):
        # Compute an equality predicate into a clean flag. Return its uncompute list.
        seq = [('X', i) for i in wires if not ((number >> i) & 1)]
        f = wires[0]
        for i, q in enumerate(wires[1:]):
            seq.append(('CCX', f, q, SCRATCH[i]))
            f = SCRATCH[i]
        for gate in seq:
            self.gate(*gate)
        return f, seq[::-1]

    def undo(self, seq):
        for g in seq:
            self.gate(*g)
        self.clear()

    def sign(self, k):
        f, seq = self.flag(BRANCH, k)
        self.phase(f)
        self.undo(seq)

    def swap(self, k, l):
        if k == l:
            return
        # Make the addresses differ at only the pivot bit; test the other seven.
        diff = k ^ l
        pivot = diff & -diff
        bit = pivot.bit_length()-1
        seq = [('CX', bit, i) for i in BRANCH if i != bit and diff & (1 << i)]
        for gate in seq:
            self.gate(*gate)
        target = k ^ (diff ^ pivot) if k & pivot else k
        f, back = self.flag(tuple(i for i in BRANCH if i != bit), target)
        self.gate('CX', f, bit)
        self.undo(back+seq[::-1])

    def arrange(self, sources):
        # Place the listed sources into consecutive slots, starting at zero.
        require(len(sources) == len(set(sources)), 'reused source')
        order = list(LABELS)
        swaps = []
        for i, k in enumerate(sources):
            j = order.index(k)
            if i != j:
                swaps.append((i, j))
                self.swap(i, j)
                order[i], order[j] = order[j], order[i]
        return swaps

    def four(self, slots):
        require(len(slots) == 4, 'need four distinct branches')
        swaps = self.arrange(slots)
        f, back = self.flag(BRANCH[2:], 0)
        # Controlled K. Control 0 leaves K K = I. Control 1 gives SWAP Z2 K Z2 K Z2.
        for _ in range(2):
            self.phase(f, 0, 1)
            self.gate('K', 0, 1)
        self.phase(f, 0, 1)
        self.gate('CX', 0, 1)
        self.gate('CCX', f, 1, 0)
        self.gate('CX', 0, 1)
        self.undo(back)
        for i, j in reversed(swaps):
            self.swap(i, j)

    def reflect(self):
        # O = (1/2) J - I on the low two bits, in all blocks.
        self.gate('K', 0, 1)
        self.phase(0)
        self.phase(1)
        self.phase(0, 1)
        self.gate('K', 0, 1)

    def flip_first(self):
        # S = diag(-1,1,1,1).
        self.gate('X', 0)
        self.gate('X', 1)
        self.phase(0, 1)
        self.gate('X', 1)
        self.gate('X', 0)

    def pauli_layer(self, overrides, bit):
        # All blocks normally use j = k mod 4. Only reset slots may differ.
        if bit == 0:
            self.gate('CX', 0, DATA)
        else:
            self.phase(1, DATA)
        for k, j in sorted(overrides.items()):
            if ((k ^ j) >> bit) & 1:
                f, back = self.flag(BRANCH, k)
                if bit == 0:
                    self.gate('CX', f, DATA)
                else:
                    self.phase(f, DATA)
                self.undo(back)

    def call(self, overrides=None):
        overrides = overrides or {}
        # P_j = X^(j mod 2) Z^floor(j/2), so apply X then Z before U.
        self.pauli_layer(overrides, 0)
        self.pauli_layer(overrides, 1)
        self.gate('U', DATA)
        self.pauli_layer(overrides, 1)
        self.pauli_layer(overrides, 0)
        self.clear()

    def check(self, expected, label):
        self.clear()
        exact = {k + (i << DATA): v for k, vs in expected.items()
                 for i, v in enumerate(vs) if v != ZERO}
        require(self.state == exact, 'polynomial disagreement at '+label)
        print(label, 'verified. Calls:', self.calls, 'nonzero branches:',
              len(set(k & 255 for k in exact)))


# Independent polynomial oracle for the scheduled checks. There is no
# determinant=1 assumption and no conjugation of variables.
DELTA = add(times(A, D), scale(times(B, C), -1))
PAULIS = ((A, B, C, D), (D, C, B, A),
          (A, scale(B, -1), scale(C, -1), D),
          (D, scale(C, -1), scale(B, -1), A))


def matvec(M, v):
    a, b, c, d = M
    x, y = v
    return add(times(a, x), times(b, y)), add(times(c, x), times(d, y))


def adj(M):
    a, b, c, d = M
    return d, scale(b, -1), scale(c, -1), a


ADJV = tuple(matvec(adj(M), (V0, V1)) for M in PAULIS)


def expected(v, level, value):
    factor = scale(ONE, value)
    for _ in range(level):
        factor = times(factor, DELTA)
    return tuple(times(factor, x) for x in v)


def check_odd(circuit, level, weights, stage):
    circuit.check({k: expected(ADJV[k % 4], level, value)
                   for k, value in weights.items()}, stage)


def redistribute(circuit, stage, weights):
    """Use K on actual coordinates to equalize all A_0 coefficients."""
    den = 1 << (stage+1)
    bucket = {}
    failures = []
    for k, weight in weights.items():
        value = weight*den
        require(value.denominator == 1, 'nonintegral numerator')
        if k % 4:
            failures.append((k, int(value)))
        else:
            bucket[k] = int(value)
    forbidden = {k for k, _ in failures}

    def least(v, count):
        slots = [k for k in LABELS if k not in forbidden and bucket.get(k, 0) == v]
        require(len(slots) >= count, 'not enough available branches')
        return slots[:count]

    def four(slots, result):
        circuit.four(slots)
        for k, v in zip(slots, result):
            bucket[k] = v

    if stage == 2:
        require([bucket[k] for k in (0, 4, 8, 12)] == [5, 2, 2, 1], 'stage 2 input')
        circuit.sign(12)
        four((0, 4, 8, 12), (4, 3, 3, 0))

    while True:
        even = [v for v in bucket.values() if v and v % 2 == 0]
        if even:
            v = max(even)
            four(least(v, 1)+least(0, 3), (v//2,)*4)
            continue
        odd = [v for v in bucket.values() if v > 1]
        if not odd:
            break
        v = max(odd)
        four(least(v, 2)+least(1, 2), (v+1, 0, v-1, 0))
    success = sorted(k for k, v in bucket.items() if v)
    require(len(success) == (4, 34, 232)[stage-1], 'wrong equalization count')
    require(all(bucket[k] == 1 for k in success), 'unequal amplitudes')
    level = stage-1
    checkpoint = {k: expected(ADJV[0], level, F(1, den)) for k in success}
    checkpoint.update({k: expected(ADJV[k % 4], level, F(v, den)) for k, v in failures})
    circuit.check(checkpoint, 'stage '+str(stage)+' equalization')
    failures.sort(key=lambda x: (-x[1], x[0]))
    return den, success, failures


def pair(circuit, stage, weights):
    den, success, failures = redistribute(circuit, stage, weights)
    active = (1, 11, 64)[stage-1]
    resets = [(k, v, k % 4) for k, v in failures]
    resets.extend((k, 1, 0) for k in success[3*active:])
    require(len(resets) == (4, 13, 64)[stage-1], 'wrong number of blocks')
    slot = {}
    overrides = {}
    intermediate, end = {}, {}
    for i, (k, v, j) in enumerate(resets):
        pos = 4*i
        overrides[pos] = j
        slot[pos] = k
        b = int(i < active)
        if b:
            for h in (1, 2, 3):
                slot[pos+h] = success[3*i+h-1]
        intermediate[pos] = expected((V0, V1), stage, F(v, den))
        end[pos] = F(v+3*b, 2*den)
        for h in (1, 2, 3):
            intermediate[pos+h] = expected(matvec(PAULIS[h], ADJV[0]), stage-1, F(b, den))
            end[pos+h] = F(v-b, 2*den)
    free = [k for k in LABELS if k not in set(slot.values())]
    holes = [k for k in LABELS if k not in slot]
    require(len(free) == len(holes), 'a source occurs more than once')
    slot.update(zip(holes, free))
    if circuit.args.routing:
        for i in range(64):
            amp = resets[i][1] if i < len(resets) else 0
            print('route', stage, 'dest', 4*i, 'sources', *(slot[4*i+h] for h in range(4)),
                  'conjugations', overrides.get(4*i, 0), 1, 2, 3,
                  'a', F(amp, den), 'b', F(int(i < active), den))
    circuit.arrange([slot[k] for k in LABELS])
    circuit.call(overrides)
    circuit.check(intermediate, 'stage '+str(stage)+' first forward call')
    circuit.reflect()
    circuit.call()
    circuit.flip_first()
    circuit.reflect()
    end = {k: v for k, v in end.items() if v}
    check_odd(circuit, stage, end, 'stage '+str(stage)+' second forward call')
    have = Counter((bool(k % 4), w) for k, w in end.items())
    print('A0 and other adjugates:', [(int(b), str(w), n) for (b, w), n in sorted(have.items())])
    return end


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--gates', action='store_true')
    parser.add_argument('--routing', action='store_true')
    parser.add_argument('--branches', action='store_true')
    circuit = Circuit(parser.parse_args())
    circuit.gate('K', 0, 1)
    circuit.call()
    circuit.reflect()
    weights = {k: F(1, 2) for k in range(4)}
    check_odd(circuit, 0, weights, 'initial four branches')
    for stage in (1, 2, 3):
        weights = pair(circuit, stage, weights)
    require(weights == {4*k: F(1, 8) for k in range(64)}, 'wrong final support')
    for i in (2, 4, 6):
        circuit.gate('K', i, i+1)
    circuit.check({0: expected(ADJV[0], 3, F(1))}, 'clean final identity')
    require(circuit.calls == 7, 'wrong number of calls')
    print('Matrix U = [[a,b],[c,d]]. Verified (ad-bc)^3 adj(U) on both columns, auxiliaries zero.')
    print('Wires:', SPARE+1, 'counts:', dict(circuit.count), 'total:', circuit.size)


if __name__ == '__main__':
    main()
