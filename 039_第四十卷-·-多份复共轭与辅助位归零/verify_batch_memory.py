"""Exact F_3 rank obstruction for capacity-synthesis-memory.md, sections 5-8.

No files or external packages are needed.  Run this module from any directory
or import verify() to obtain the checked dimensions and ranks.  Each run also
recovers a separating linear functional and tests it on the unmodified rows.
"""

from itertools import combinations_with_replacement, permutations, product


D = tuple(range(4))
# (dim R_t, dim W_t, dim R_{t-1}, generators, cumulative rank, coordinates)
EXPECTED = {
    1: (64, 16, 4, 22, 22, 92),
    2: (344, 176, 64, 384, 370, 1268),
    3: (364, 336, 344, 834, 1026, 10172),
    4: (64, 112, 364, 208, 1150, 31892),
}


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def put(row, key, value):
    x = (row.get(key, 0) + value) % 3
    if x:
        row[key] = x
    else:
        row.pop(key, None)


def reduce_vec(row, basis, history=None, pivot=False):
    """Destructive reduction. Full remainders give a linear quotient map."""
    remainder = {}
    while row:
        z = max(row)
        if z not in basis:
            if pivot:
                return row
            remainder[z] = row.pop(z)
            continue
        a = row[z]
        v, h = basis[z]
        for i, x in v.items():
            put(row, i, -a * x)
        if history is not None:
            for i, x in h.items():
                put(history, i, -a * x)
    return remainder


def add(basis, row, history=None):
    """Insert an independent row, transforming its history in parallel."""
    out = reduce_vec(row, basis, history, pivot=True)
    if not out:
        return False
    z = max(out)
    if out[z] == 2:
        for i in out:
            out[i] = 3 - out[i]
        if history is not None:
            for i in history:
                history[i] = 3 - history[i]
    require(out[z] == 1 and z not in basis, "invalid pivot")
    basis[z] = out, history
    return True


def mul(z, a, b):
    j, factors = z
    return j, tuple(sorted(factors + ((a, b),)))


def grade(z):
    j, factors = z
    return (tuple(sorted(a for a, b in factors)),
            tuple(sorted([j] + [b for a, b in factors])))


def cofactor(i):
    """Row i of det(X) X^(-T), with the input label included."""
    rows = [a for a in D if a != i]
    result = {}
    for perm in permutations(D):
        j = perm[0]
        inversions = sum(a > b for k, a in enumerate(perm) for b in perm[k+1:])
        result[j, tuple(zip(rows, perm[1:]))] = (-1)**(inversions + i) % 3
    require(len(result) == 24, "incorrect cofactor support")
    return result


def terminal_groups():
    base = [cofactor(i) for i in D]
    # Independently check Q(X) X^T = det(X) I by collecting like monomials.
    det = {}
    for p in permutations(D):
        inversions = sum(a > b for k, a in enumerate(p) for b in p[k+1:])
        det[tuple(zip(D, p))] = (-1)**inversions % 3
    for i, a in product(D, repeat=2):
        entry = {}
        for (j, monomial), x in base[i].items():
            put(entry, tuple(sorted(monomial + ((a, j),))), x)
        require(entry == (det if i == a else {}), "cofactor identity failed")
    groups = [base]
    for a, b in product(D, repeat=2):
        groups.append([{mul(z, a, b): x for z, x in row.items()} for row in base])
    return groups


def pre(f):
    rows = [{} for _ in D]
    for (b, z), x in f.items():
        rows[b][z] = x
    return rows


def post(f):
    rows = [{} for _ in D]
    for (b, z), x in f.items():
        for a in D:
            put(rows[a], mul(z, a, b), x)
    return rows


def kernel(out_space, indices, columns):
    """Basis for one block of W_t, as the kernel of four quotient maps."""
    pivots = {}
    vectors = []
    variables = 0
    for b in sorted(set(columns)):
        remaining = list(columns)
        remaining.remove(b)
        for j in sorted(set(remaining)):
            other = remaining.copy()
            other.remove(j)
            monomials = {tuple(sorted(zip(indices, p))) for p in permutations(other)}
            for factors in sorted(monomials):
                variables += 1
                z = j, factors
                image = {}
                for a in D:
                    remainder = reduce_vec({mul(z, a, b): 1}, out_space)
                    for i, x in remainder.items():
                        image[a, i] = x
                h = {(b, z): 1}
                if not add(pivots, image, h):
                    require(h.get((b, z)) == 1, "missing free coordinate")
                    vectors.append(h)
    require(len(pivots) + len(vectors) == variables, "rank-nullity mismatch")
    return vectors


def query_blocks(terminal):
    space = {}
    blocks = {}
    dimensions = {}
    for group in terminal[1:]:
        for row in group:
            add(space, row.copy())
    for t in (4, 3, 2, 1):
        if t == 3:
            for row in terminal[0]:
                add(space, row.copy())
        previous = {}
        n = 0
        blocks[t] = []
        for indices, columns in product(
                combinations_with_replacement(D, t-1),
                combinations_with_replacement(D, t+1)):
            vectors = kernel(space, indices, columns)
            if not vectors:
                continue
            n += len(vectors)
            pairs = [(pre(w), post(w)) for w in vectors]
            for f, g in pairs:
                for row in g:
                    require(not reduce_vec(row.copy(), space), "post row outside R_t")
                for row in f:
                    add(previous, row.copy())
            blocks[t].append(pairs)
        dimensions[t] = len(space), n, len(previous)
        require(dimensions[t] == EXPECTED[t][:3], f"wrong dimensions at t={t}")
        space = previous
    return blocks, dimensions


def gram(out, lhs, rhs, sign, coordinates):
    """One grade per row pair. Unordered pairs keep the diagonal once."""
    for f, g in zip(lhs, rhs):
        grades = {grade(z) for z in f} | {grade(z) for z in g}
        require(len(grades) <= 1, "nonhomogeneous pairing")
        for i, x in f.items():
            for j, y in g.items():
                pair = (i, j) if i <= j else (j, i)
                put(out, coordinates.setdefault(pair, len(coordinates)), sign * x * y)


def dot(a, b):
    return sum(x * b.get(z, 0) for z, x in a.items()) % 3


def dual_check(basis, generators, initial, new_pivot):
    """Fix one free variable and back-substitute in the old homogeneous system."""
    witness = {new_pivot: 1}
    for i in sorted(basis):
        if i == new_pivot:
            continue
        row, _ = basis[i]
        put(witness, i, -dot(row, witness))
    # Rescale so the certificate takes value 1 on the actual initial row.
    value = dot(initial, witness)
    require(value in (1, 2), "dual certificate misses the initial row")
    witness = {i: value * x % 3 for i, x in witness.items()}
    require(dot(initial, witness) == 1, "incorrect dual normalization")
    require(all(dot(g, witness) == 0 for g in generators),
            "dual certificate does not annihilate every original generator")
    return len(witness)


def verify():
    """Return a fresh summary only after all exact checks succeed."""
    terminal = terminal_groups()
    blocks, dimensions = query_blocks(terminal)
    basis = {}
    coordinates = {}
    generators = []
    levels = {}
    for t in (1, 2, 3, 4):
        start = len(generators)
        for pairs in blocks[t]:
            for k, (f, g) in enumerate(pairs):
                for x, y in pairs[:k+1]:
                    row = {}
                    gram(row, f, x, 1, coordinates)
                    gram(row, g, y, -1, coordinates)
                    generators.append(row)
                    add(basis, row.copy())
        counts = (len(generators) - start, len(basis), len(coordinates))
        levels[t] = dimensions[t] + counts
        require(levels[t] == EXPECTED[t], f"incorrect ranks at t={t}")
    for group in terminal:
        row = {}
        gram(row, group, group, 1, coordinates)
        generators.append(row)
        add(basis, row.copy())
    require(len(terminal) == 17 and len(generators) == 1465,
            "incorrect total number of generators")
    initial = {}
    identity = [{(j, ()): 1} for j in D]
    gram(initial, identity, identity, 1, coordinates)
    old_pivots = set(basis)
    before = len(old_pivots)
    changed = add(basis, initial.copy())
    after = len(basis)
    require((before, changed, after) == (1160, True, 1161), "final rank test failed")
    new_pivot, = set(basis) - old_pivots
    support = dual_check(basis, generators, initial, new_pivot)
    return {"levels": levels, "rank_before": before, "rank_after": after,
            "generators": len(generators), "dual_support": support}


def main():
    result = verify()
    print("t  dim_Rt  dim_Wt  dim_Rprev  generators  cumulative_rank  coordinates")
    for t, counts in result["levels"].items():
        print(t, *counts)
    print("Ranks with terminal terms and after adding identity:",
          result["rank_before"], result["rank_after"])
    print("Dual verified on all", result["generators"], "generators; support",
          result["dual_support"])


if __name__ == "__main__":
    main()
