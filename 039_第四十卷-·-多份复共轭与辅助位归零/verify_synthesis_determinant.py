"""Exact checks for capacity-synthesis-determinant.md and -minors.md.

Python 3.9+, standard library. No input files. Indices below start at 0.
A monomial is a sorted tuple of (row, column) pairs. X and Y are kept
independent by using a pair of monomials. No numerical substitution, random
sampling, or quantum gate simulator is used.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, permutations
from math import comb, factorial


def sign(xs):
    return (-1) ** sum(x > y for i, x in enumerate(xs) for y in xs[i+1:])


def omit(xs, *skip):
    return tuple(i for i in xs if i not in skip)


def insert(monomial, row, col):
    return tuple(sorted(monomial + ((row, col),)))


def nonzero(table):
    return {key: c for key, c in table.items() if c}


@lru_cache(None)
def minor(rows, cols):
    """Leibniz expansion, including cancellation for repeated indices."""
    assert len(rows) == len(cols)
    out = defaultdict(int)
    for perm in permutations(range(len(cols))):
        out[tuple(sorted((r, cols[p]) for r, p in zip(rows, perm)))] += sign(perm)
    return tuple(nonzero(out).items())


def coordinate(alphabet, rows, fixed):
    """Raw antisymmetric tensor with a fixed suffix, queried on its prefix."""
    assert len(rows) + len(fixed) == len(alphabet)
    out = defaultdict(int)
    for word in permutations(alphabet):
        if word[len(rows):] == fixed:
            out[tuple(sorted(zip(rows, word)))] += sign(word)
    return nonzero(out)


def gamma(D, A, B):
    out = defaultdict(int)
    for I in combinations(D, len(A)):
        for x, u in minor(I, A):
            for y, v in minor(I, B):
                out[x, y] += u*v
    return nonzero(out)


def check_determinant(d):
    """Equations (4)-(7). Keep the original 8+224 choices of (B,L,b)."""
    D = tuple(range(d))
    count = isolated = 0
    for s in range(1, d+1):
        # The two external rows of (6) differ by a sign, including (-1)^j.
        if s >= 2:
            for b, j in permutations(D, 2):
                fixed = omit(D, b, j)
                alpha = (-1)**(j+1) * sign((b,) + fixed)
                for u in D:
                    for k in D:
                        raw = coordinate(omit(D, k), (), (u,) + fixed).get((), 0)
                        target = int((u, k) == (b, j)) - int((u, k) == (j, b))
                        assert alpha * (-1)**(k+1) * raw == target
        for B in combinations(D, s):
            right = {}
            before = {}
            for I in combinations(D, s-1):
                # Construct the pre-query right row from w_[d] itself.
                pre = {}
                for b in D:
                    tail = omit(D, *B)
                    pre[b] = coordinate(D, I, (b,) + tail)
                    correction = sign(B + tail)
                    pre[b] = {m: correction*v for m, v in pre[b].items()}
                    expected = {}
                    if b in B:
                        coef = (-1)**(s + 1 + B.index(b))
                        expected = {m: coef*v for m, v in minor(I, omit(B, b))}
                    assert pre[b] == expected
                    before[I, b] = pre[b]
                for a in D:
                    post = defaultdict(int)
                    for b, poly in pre.items():
                        for m, v in poly.items():
                            post[insert(m, a, b)] += v
                    right[I, a] = nonzero(post)
                    assert right[I, a] == dict(minor(I + (a,), B))

            pairs = {}
            for L in combinations(D, s-1):
                left = {}
                for I in combinations(D, s-1):
                    tail = omit(D, *L)
                    left[I] = {x: sign(L + tail)*u
                               for x, u in coordinate(D, I, tail).items()}
                    assert left[I] == dict(minor(I, L))
                for b in D:
                    # Check that the pre-query contraction lands in H_(s-1).
                    old = defaultdict(int)
                    for I, poly in left.items():
                        for x, u in poly.items():
                            for y, v in before[I, b].items():
                                old[x, y] += u*v
                    target = {}
                    if b in B:
                        k = (-1)**(s + 1 + B.index(b))
                        target = {m: k*w for m, w in gamma(D, L, omit(B, b)).items()}
                    assert nonzero(old) == target
                    out = defaultdict(int)
                    for (I, a), poly in right.items():
                        for x, u in left[I].items():
                            for y, v in poly.items():
                                out[insert(x, a, b), y] += u*v
                    pairs[L, b] = nonzero(out)
                    assert pairs[L, b] == gamma(D, L + (b,), B)
                    if b in L:
                        assert not pairs[L, b]
                    count += 1

            # Equation (7) with j outside A. Fix the right data index k.
            # Represent e_i e_k^T by the index i, then isolate each v_j.
            if s < 2:
                continue
            # If j belongs to A the unwanted term has a repeated column.
            for A in combinations(D, s):
                for j in A:
                    b = omit(A, j)[0]
                    L = omit(A, b)
                    assert not pairs[L, j]
                    assert pairs[L, b] == {m: sign(L+(b,))*w
                                           for m, w in gamma(D, A, B).items()}
            for C in combinations(D, s+1):
                v = {i: {(i, m): (-1)**(C.index(i)+1)*w
                         for m, w in gamma(D, omit(C, i), B).items()} for i in C}
                sums = {}
                for i, b in combinations(C, 2):
                    L = omit(C, i, b)
                    parity = (-1)**(s - C.index(b) + C.index(i) + 1)
                    pair = {(i, m): parity*w for m, w in pairs[L, b].items()}
                    pair.update({(b, m): -parity*w for m, w in pairs[L, i].items()})
                    assert pair == {**v[i], **v[b]}
                    sums[i, b] = sums[b, i] = pair
                for j in C:
                    b, c = omit(C, j)[:2]
                    total = defaultdict(int)
                    for p, k in ((sums[j, b], 1), (sums[j, c], 1), (sums[b, c], -1)):
                        for m, w in p.items():
                            total[m] += k*w
                    assert nonzero(total) == {m: 2*w for m, w in v[j].items()}
                    isolated += 1
    assert count == d * comb(2*d, d+1)
    print(f"d={d}: {count} integer minor pairings, {isolated} triple isolations")
    return count


def check_alternation(D, s):
    """Kernel of (6) in -minors.md, using rows 0,...,s-1 by relabeling."""
    slots = [(a, I) for a in D for I in combinations(D, s)]
    rows = defaultdict(lambda: [0]*len(slots))
    for i, (a, I) in enumerate(slots):
        for m, v in minor(D[:s], I):
            rows[insert(m, 0, a)][i] += v
    # The proposed alternating columns have disjoint supports. Test them
    # directly, then eliminate over Q to rule out any additional direction.
    for H in combinations(D, s+1):
        col = [(slots.index((a, omit(H, a))), (-1)**H.index(a)) for a in H]
        assert all(sum(row[i]*v for i, v in col) == 0 for row in rows.values())
    pivots = {}
    for row in rows.values():
        row = list(map(Q, row))
        for i, a in enumerate(row):
            if not a:
                continue
            if i not in pivots:
                pivots[i] = [v/a for v in row]
                break
            row[:] = [v-a*w for v, w in zip(row, pivots[i])]
    assert len(slots) - len(pivots) == comb(len(D), s+1)


def read_coefficients(K, D, s):
    """Read (4) from monomials, then regenerate every term for every j."""
    coeff = {}
    for (eta, j, m), val in K.items():
        rows = dict(m)
        I = tuple(sorted(rows.values()))
        assert len(m) == len(rows) == len(set(I)) == s and j in rows
        B = omit(tuple(sorted(rows)), j)
        c = val * sign(tuple(rows[b] for b in B + (j,)))
        assert coeff.setdefault((eta, I, B), c) == c
    rebuilt = {}
    for (eta, I, B), c in coeff.items():
        for j in omit(D, *B):
            for m, k in minor(B + (j,), I):
                assert (eta, j, m) not in rebuilt
                rebuilt[eta, j, m] = c*k
    assert K == rebuilt
    return coeff


def norms(coeff, multiplicity):
    # The M copies of the register r in the rational encoding E are identical.
    out = defaultdict(Q)
    for (_, _, B), v in coeff.items():
        out[B] += multiplicity * v*v
    return dict(out)


def check_minors(d):
    """Reverse the explicit E of section 6, testing (4)-(7) in every order."""
    D = tuple(range(d))
    M = factorial(d-1)
    for s in range(1, d):
        check_alternation(D, s)
    E = {(eta, k): Q((-1)**(k+1)*sign(eta), M)
         for k in D for eta in permutations(omit(D, k))}
    assert len({eta for eta, k in E}) == len(E)
    for j in D:
        assert M * sum(v*v for (eta, k), v in E.items() if k == j) == 1
    for order in permutations(range(d-1)):
        # Immediately after reversing the decoder the polynomial is E Z^T.
        K = {(eta, j, ((j, k),)): v for (eta, k), v in E.items() for j in D}
        c = read_coefficients(K, D, 1)
        T = norms(c, M)
        assert T == {(): Q(d)}
        for s, slot in enumerate(order, 1):
            # Obtain u directly from the physical coefficient rows.
            u = {}
            for (eta, I, B), v in c.items():
                a = eta[slot]
                assert a not in I
                H = tuple(sorted(I + (a,)))
                mu = eta[:slot] + eta[slot+1:]
                value = (-1)**H.index(a)*v
                assert u.setdefault((mu, H, B), value) == value
            assert len(c) == (s+1)*len(u)
            W = norms(u, M)
            assert W == {B: Q(d, s*(s+1)) for B in combinations(D, s-1)}
            assert T == {B: (s+1)*w for B, w in W.items()}

            # Independently apply one Z to the chosen physical register.
            new = defaultdict(Q)
            for (eta, j, m), v in K.items():
                for b in D:
                    dest = eta[:slot] + (b,) + eta[slot+1:]
                    new[dest, j, insert(m, b, eta[slot])] += v
            K = nonzero(new)
            c = read_coefficients(K, D, s+1)
            predicted = {}
            for (mu, H, B), v in u.items():
                for b in omit(D, *B):
                    eta = mu[:slot] + (b,) + mu[slot:]
                    Bnew = tuple(sorted((b,) + B))
                    predicted[eta, H, Bnew] = sign((b,) + B)*v
            assert c == predicted
            T = norms(c, M)
            assert T == {B: sum(W[omit(B, b)] for b in B) for B in combinations(D, s)}
            assert T == {B: Q(d, s+1) for B in combinations(D, s)}
        assert K == {(eta, j, m): v*w for (eta, j), v in E.items()
                     for m, w in minor(D, D)}
    values = ', '.join(str(Q(d, s*(s+1))) for s in range(1, d))
    print(f"d={d}: exact kernel ranks and {M} reverse orders, W_2,...,W_d = {values}")


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are enabled.")
    assert sum(check_determinant(d) for d in (2, 4)) == 232
    for d in (2, 4):
        check_minors(d)
    print("PASS 232 symbolic pairings, alternating kernels and rational norm recurrences")


if __name__ == '__main__':
    main()
