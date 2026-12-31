"""Exact checks for DJ_30. Standard library only, no file access.

The forward reversible loader is list(loader(bits)). A gate is (name, *wires)
with its last wire the target. Wires 0,...,bits-1 encode the index (LSB first).
Next come five 5-bit address registers, then bits-2 zero ancillas. Append
five answer qubits, plus one |+> spectator if bits is even. Run the loader
in reverse after the five oracle calls and undo the X, H tensor H preparation.
"""

from collections import Counter
from itertools import combinations
from math import comb


def check(ok):
    if not ok:
        raise AssertionError("integer verification failed")


def lower_bound(p, q=15):
    """Exhaust the restricted cube layer and count monomial incidences."""
    r = 1
    check(p in (3, 5) and q > 0)
    while q % (r * p) == 0:
        r *= p
    check(r > 1)
    counts = Counter()
    for support in combinations(range(2 * r - 1), r):
        reduced = tuple(int(i in support) for i in range(2 * r))
        # The final coordinate is fixed to zero, each bit appears q/r times.
        repeated = reduced * (q // r)
        check(len(repeated) == 2 * q and sum(repeated) == q and repeated[-1] == 0)
        for d in range(r + 1):
            counts.update(combinations(support, d))
    row = []
    for d in range(r + 1):
        n = comb(2 * r - 1 - d, r - d)
        check(all(counts[c] == n for c in combinations(range(2 * r - 1), d)))
        check(n % p == int(d == 0 or d == r))
        row.append(n)
    return row


def solutions(bits, half):
    """All nonnegative integer triples, equal multiplicities within each order."""
    groups, size = (2, 15) if half else (1, 30)
    a, b = (groups * comb(size, d) for d in (3, 5))
    total = 1 << bits
    for k in range(total // b + 1):
        for j in range((total - k * b) // a + 1):
            i, extra = divmod(total - k * b - j * a, 30)
            if extra == 0:
                yield i, j, k


COPIES = {15: (67, 14, 3), 16: (43, 64, 1)}


def shortest():
    for bits, choice in COPIES.items():
        check(choice in solutions(bits, True))
    for half, first, target in ((True, 15, {15: (67, 14, 3), 16: (43, 31, 6)}),
                                (False, 19, {19: (113, 23, 3), 20: (23, 223, 1)})):
        for bits in range(first):
            check(not list(solutions(bits, half)))
        for bits, triple in target.items():
            triples = list(solutions(bits, half))
            check(triple in triples)
            for score in (sum, max):
                check(score(triple) == min(map(score, triples)))
    crossing = {(d - a, a): 2 * comb(15, d - a) * comb(15, a)
              for d in (1, 3, 5) for a in range(d // 2 + 1)}
    check([k for k, size in crossing.items() if size % 5] == [(5, 0)])
    check(crossing[5, 0] == 6006)
    for bits in range(15):
        check(6006 * (pow(2, bits, 5)) > 1 << bits)


def turn(i, step):
    """Permutation with cycles 8,4,2,1 on the local addresses."""
    for start, width in ((0, 8), (8, 4), (12, 2), (14, 1)):
        if i < start + width:
            return start + (i - start + step) % width
    raise ValueError("not an address")


def orbits(j):
    for subset in combinations(range(15), j):
        orbit = {tuple(sorted(turn(a, w) for a in subset)) for w in range(8)}
        if subset == min(orbit):
            yield len(orbit), subset


def bases(bits):
    table = []
    rows = [(c * d, rep + (0,) * (5 - j)) for j, c in zip((1, 3, 5), COPIES[bits])
            for d, rep in orbits(j)]
    for length, item in sorted(rows, key=lambda z: (-(z[0] & -z[0]), z[1])):
        table.extend([item] * length)
    check(len(table) == 1 << (bits - 1))
    return table


def mcx(controls, target, flag):
    """Multi-control X via clean ladder beginning at flag."""
    ladder = []
    last = controls[0]
    for k, x in enumerate(controls[1:-1]):
        ladder.append(("CCX", last, x, flag + k))
        last = flag + k
    yield from ladder
    yield "CCX", last, controls[-1], target
    yield from reversed(ladder)


def ones(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def loader(bits):
    """Depth-first prefix flags, cyclic shifts and controlled addition of 15."""
    words = [sum(i << (5 * j) for j, i in enumerate(local)) for local in bases(bits)]
    flag = bits + 25
    # Each padded orbit representative occupies one contiguous interval.
    # The orders are disjoint, so endpoint equality implies a constant interval.
    def visit(lo, d, parent):
        if words[lo] == words[lo + (1 << (d + 1)) - 1]:
            return
        mid = lo + (1 << d)
        child = flag + d
        # Parent is true on this node's interval. The right child has bit d = 1.
        if parent is None:
            child = d
            toggle = ("X", d)
        else:
            yield "CCX", parent, d, child
            toggle = ("CX", parent, child)
        for b in ones(words[mid] ^ words[lo]):
            yield "CX", child, bits + b
        yield from visit(mid, d - 1, child)
        yield toggle
        yield from visit(lo, d - 1, child)
        yield toggle
        if parent is not None:
            yield "CCX", parent, d, child

    for b in ones(words[0]):
        yield "X", bits + b
    yield from visit(0, bits - 2, None)
    # +15 mod 32 is a decrement followed by toggling the leading bit.
    h = bits - 1
    for j in range(5):
        a = bits + 5 * j
        # Apply the permutation turn(_, w), preserving each cycle prefix.
        for length in (3, 2, 1):
            guard = a + length
            yield "X", guard
            for k in range(length):
                for i in reversed(range(k, length)):
                    yield from mcx([*range(guard, a + 4), k, *range(a + k, a + i)],
                                   a + i, flag)
            yield "X", guard
        # Complement the register, add h, complement again.
        for i in range(5):
            yield "X", a + i
        for i in reversed(range(1, 5)):
            yield from mcx([h, *range(a, a + i)], a + i, flag)
        yield "CX", h, a
        for i in range(5):
            yield "X", a + i
        yield "CX", h, a + 4


def replay(bits):
    """Each Python integer simultaneously holds a truth table on the full index."""
    gates = list(loader(bits))
    count = 1 << bits
    full = (1 << count) - 1
    size = 2 * bits + 23
    # Alternating runs of length 2^i: 0...01...1, low-index values in low bits.
    index = [full // ((1 << (1 << i)) + 1) << (1 << i) for i in range(bits)]
    initial = index + [0] * (size - bits)
    state = initial.copy()

    def step(g):
        name, *wires = g
        check(len(set(wires)) == len(wires) and min(wires) >= 0 and max(wires) < size)
        check(len(wires) == {"X": 1, "CX": 2, "CCX": 3}[name])
        mask = full
        for c in wires[:-1]:
            mask &= state[c]
        state[wires[-1]] ^= mask

    for g in gates:
        step(g)
    check(state[:bits] == index and not any(state[bits + 25:]))
    outputs = [x.to_bytes(count // 8, "little") for x in state[bits:bits + 25]]
    for g in reversed(gates):
        step(g)
    check(state == initial)
    table = bases(bits)
    actual = Counter()
    for t in range(count):
        byte, bit = divmod(t, 8)
        add = 15 * (t >> (bits - 1))
        local = table[t % (count // 2)]
        parity = 0
        for j, expected in enumerate(local):
            addr = sum(((outputs[5 * j + i][byte] >> bit) & 1) << i for i in range(5))
            check(addr == turn(expected, t) + add and 0 <= addr < 30)
            parity ^= 1 << addr
        actual[tuple(ones(parity))] += 1
    expected = {s: c for h in (0, 15) for j, c in zip((1, 3, 5), COPIES[bits])
                for s in combinations(range(h, h + 15), j)}
    check(actual == expected and len(actual) == 6946)
    # Confirm each promised weight class with a representative AND its orbit
    # size. Equal multiplicities certify invariance within and across halves.
    covered = 0
    for w, v in [(i, 15 - i) for i in range(16)] + [(0, 0), (15, 15)]:
        negatives = set(range(w)) | set(range(15, 15 + v))
        phase_sum = sum(c * (-1) ** len(negatives.intersection(s)) for s, c in actual.items())
        target = {0: count, 15: 0, 30: -count}[w + v]
        check(phase_sum == target)
        if w + v == 15:
            covered += comb(15, w) * comb(15, v)
    check(covered == comb(30, 15))
    # Five negative answers prepared jointly with the index, one extra
    # positive spectator if necessary. Undo the preparation after uncomputing.
    stats = Counter(g[0] for g in gates)
    pair_count = (bits + 5 + 1) // 2
    qubits = size + 2 * pair_count - bits
    total = {k: 2 * v for k, v in stats.items()}
    total["X"] += 10
    total["HH"] = 2 * pair_count
    print(f"index={bits} branches={count} copies={COPIES[bits]} covered={covered}+2")
    print(f"  loader={dict(stats)} qubits={qubits} gates={total} sum={sum(total.values())}")
    return qubits, total


def main():
    for p in (3, 5):
        print(f"p={p} incidences={lower_bound(p)}")
    shortest()
    for j, expected in ((1, (1, 1, 1, 1)), (3, (49, 14, 3, 1)), (5, (350, 48, 5, 1))):
        dist = Counter(d for d, _ in orbits(j))
        check(tuple(dist[d] for d in (8, 4, 2, 1)) == expected)
    check(replay(15) == (58, {"X": 178, "CX": 9174, "CCX": 4564, "HH": 20}))
    check(replay(16) == (61, {"X": 178, "CX": 4940, "CCX": 2404, "HH": 22}))
    print("DJ_30 verified with exact integer operations.")


if __name__ == "__main__":
    main()
