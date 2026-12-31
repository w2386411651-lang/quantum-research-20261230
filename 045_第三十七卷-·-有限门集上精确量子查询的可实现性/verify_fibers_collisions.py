"""Integer polynomial and permutation checks for capacity-abstain-collisions.md.

Python 3.10+, standard library only. No input files, no numerical sampling.
The interpolation boxes cover the stated degree bounds of the resultants.
"""
from collections import Counter, defaultdict
from itertools import combinations, product
from math import comb, factorial


def exact(a, b):
    q, r = divmod(a, b)
    assert r == 0
    return q


def determinant(matrix):
    """Fraction-free Bareiss determinant, with row swaps."""
    n = len(matrix)
    sign = prev = 1
    for j in range(n - 1):
        if not matrix[j][j]:
            i = next((i for i in range(j+1, n) if matrix[i][j]), None)
            if i is None:
                return 0
            matrix[i], matrix[j] = matrix[j], matrix[i]
            sign = -sign
        row = matrix[j]
        pivot = row[j]
        for i in range(j+1, n):
            target = matrix[i]
            for l in range(j+1, n):
                target[l] = exact(pivot*target[l] - target[j]*row[l], prev)
        prev = pivot
    return sign*matrix[-1][-1]


def convolution(a, b):
    out = [0]*(len(a)+len(b)-1)
    for i, v in enumerate(a):
        for j, w in enumerate(b):
            out[i+j] += v*w
    return out


def interpolate_line(values, start):
    """Coefficients in ascending order from consecutive integer values."""
    out = [0]*len(values)
    base = [1]
    for i in range(len(values)):
        coeff = exact(values[0], factorial(i))
        for j, v in enumerate(base):
            out[j] += coeff*v
        base = convolution(base, [-start-i, 1])
        values = [b-a for a, b in zip(values, values[1:])]
    return out


def reconstruct(func, degrees):
    """Full tensor grid for (first argument, c, k), starting at (0,1,1)."""
    sizes = [d+1 for d in degrees]
    ranges = tuple(map(range, sizes))
    data = {(i,j,l): func(i,j+1,l+1) for i,j,l in product(*ranges)}
    for axis, start in enumerate((0,1,1)):
        # Convert one independent line at a time, reusing the same dictionary.
        lines = list(ranges)
        lines[axis] = range(1)
        for idx in product(*lines):
            keys = [idx[:axis]+(i,)+idx[axis+1:] for i in ranges[axis]]
            values = [data[key] for key in keys]
            data.update(zip(keys, interpolate_line(values, start)))
    return {key:v for key,v in data.items() if v}


def coefficients(U, c, k):
    """P(v), in ascending order."""
    G, H, L = (c-1)**2+4*k, c*(c-1)+2*k, (c-1)**2+k*(3-c)
    a = [k*(1-c+k), 3*k, 3*k, c]
    b = [k*L, 3*k*(1-c+2*k), 3*k*(c+1), H]
    p = convolution(a, a)
    for i, value in enumerate(b):
        p[i] -= 2*k*U*value
    p[0] += k*k*U*U*G
    return p


def check_elimination():
    # Difference has separate degree bounds (8,8,6,2) in alpha,beta,v,U.
    for a,b in product(range(1,10), repeat=2):
        k, c = a*b, 1+b-a
        for U in range(3):
            p = coefficients(U,c,k)
            for v in range(7):
                x = (1+b)*b*(v+a)**3
                y = (1-a)*a*(b-v)**3
                lhs = (a+b)**2 * sum(w*v**i for i,w in enumerate(p))
                assert lhs == (x-y)**2-2*k*U*(a+b)**2*(x+y)+(k*U)**2*(a+b)**4
    print('Sextic elimination identity: PASS')


def raw_Z(U, c, k):
    # P mod (v^2+rv+r^2) = -3k X(r) v + Y(r), using v^3=r^3.
    p0,p1,p2,p3,p4,p5,p6 = coefficients(U,c,k)
    x = [exact(h, -3*k) for h in (-p5, p4, 0, -p2, p1)]
    y = [p6, -p5, 0, p3, -p2, 0, p0]
    matrix = [[0]*i+x+[0]*(5-i) for i in range(6)]
    matrix += [[0]*i+y+[0]*(3-i) for i in range(4)]
    return determinant(matrix)


def raw_J(u, c, k):
    # Norm of a+bv+dv^2 modulo v^3-q, q=k(u-1)^2.
    p0,p1,p2,p3,p4,p5,p6 = coefficients(u*u,c,k)
    q = k*(u-1)**2
    a, b, d = p0+p3*q+p6*q*q, p1+p4*q, p2+p5*q
    return a**3 + q*b**3 + q*q*d**3 - 3*q*a*b*d


def cancel_monomial(poly, c_exp, k_exp):
    assert all(j >= c_exp and l >= k_exp for i,j,l in poly)
    return {(i,j-c_exp,l-k_exp):h for (i,j,l),h in poly.items()}


def cancel_linear(poly):
    """Exact polynomial division by u-(1+k)."""
    work, out = defaultdict(int,poly), {}
    for d in range(max(i for i,j,l in poly),0,-1):
        row = [(j,l) for i,j,l in work if i==d]
        for j,l in row:
            v = work.pop((d,j,l))
            if v:
                out[d-1,j,l] = v
                work[d-1,j,l] += v
                work[d-1,j,l+1] += v
    assert not any(work.values())
    return out


def degrees(poly):
    return tuple(map(max,zip(*poly)))


def change_k(poly):
    """Replace k by c-s."""
    out = defaultdict(int)
    for (i,j,l),h in poly.items():
        for v in range(l+1):
            out[i,j+l-v,v] += h*comb(l,v)*(-1)**v
    return {key:v for key,v in out.items() if v}


def shift(poly, mode, den):
    """Input variables are (U or u, c, s). Output variables are (z,C,D).

    c=1+C, s=1/(4+D); multiply by (4+D)^den. Modes use U=1+z,
    U=(c+2)^2 or u=c+2+z, respectively.
    """
    stage1 = defaultdict(int)
    for (i,j,l),h in poly.items():
        assert 0 <= l <= den
        if mode == 'Z':
            for g in range(i+1):
                stage1[g,j,l] += h*comb(i,g)
        elif mode == 'cut':
            for g in range(2*i+1):
                stage1[0,j+g,l] += h*comb(2*i,g)*2**(2*i-g)
        else:
            assert mode == 'J'
            for g in range(i+1):
                for v in range(i-g+1):
                    stage1[g,j+v,l] += h*comb(i,g)*comb(i-g,v)*2**(i-g-v)
    stage2 = defaultdict(int)
    for (i,j,l),h in stage1.items():
        for v in range(j+1):
            stage2[i,v,l] += h*comb(j,v)
    out = defaultdict(int)
    for (i,j,l),h in stage2.items():
        for v in range(den-l+1):
            out[i,j,v] += h*comb(den-l,v)*4**(den-l-v)
    return {key:v for key,v in out.items() if v}


def signs(poly, counts, negative_until=0):
    assert all((h<0) == (i<negative_until) for (i,j,l),h in poly.items())
    assert Counter(i for i,j,l in poly) == Counter(dict(enumerate(counts)))


def check_Z():
    # X and Y have degrees <= (1,1,2) and (2,2,4) in (U,c,k);
    # the Sylvester determinant uses 6 X entries and 4 Y entries.
    z = cancel_monomial(reconstruct(raw_Z,(14,14,28)),2,6)
    assert degrees(z)==(8,12,12)
    z = change_k(z)
    signs(shift(z,'Z',12), [169]*7+[99,60], negative_until=7)
    signs(shift(z,'cut',12), [325], negative_until=1)
    print('Z: signs for U=1+z and U=(c+2)^2 PASS')


def check_J():
    # Raw determinant uses 3 P entries and 6 entries from v^3-k(u-1)^2.
    j = cancel_monomial(reconstruct(raw_J,(24,6,18)),0,6)
    for _ in range(3):
        j = cancel_linear(j)
    assert degrees(j)==(9,3,3)
    j = change_k(j)
    signs(shift(j,'J',3), [36,36,32,28,24,20,16,12,8,4])
    # J(-u,c,c-s) = J0 + J1*s + J2*s^2 + s^3.
    assert all(a<=3-l for i,a,l in j)
    discriminants = [[],[]]
    for u in range(3,22):
        parts = [[0]*(4-l) for l in range(4)]
        for (i,a,l),v in j.items():
            parts[l][a] += v*(-u)**i
        f,g = (u-1)**3*(u+1), (2*u+1)**3
        square = convolution([f,-g],[f,-g])
        assert parts[0]==convolution([-u-1,-1],square)
        assert parts[1][2]==3*(2*u+1)**4
        assert parts[2]==[-3*(90*u**4+208*u**3+152*u**2+35*u+1),-3*(2*u+1)**2]
        assert parts[3]==[1]
        c0,b0,a0 = [-(u+2)*v for v in square]
        c1,b1,a1 = parts[1]
        assert b0*b0==4*a0*c0
        d0 = 4*(a0*c1+a1*c0)-2*b0*b1
        d1 = 4*a1*c1-b1*b1
        discriminants[0].append(d0)
        discriminants[1].append(4*d0+d1)
    for values in discriminants:
        # u=3+z. Degree <= 18 suffices including prior identities in u.
        coeffs = interpolate_line(values,0)
        assert all(v>0 for v in coeffs[:16]) and not any(coeffs[16:])
    print('J: signs for u=c+2+z and discriminant bound at -u PASS')


def quotient_actions():
    vertices = set(range(8))
    expected = {
        2: (28,6,10,12,12,2),
        3: (56,15,22,28,30,15),
        4: (70,20,28,32,40,21),
        '4+4': (35,10,14,12,20,9)
    }
    for kind, row in expected.items():
        parts = set(combinations(range(8),4 if kind=='4+4' else kind))
        if kind=='4+4':
            parts = {a for a in parts if 0 in a}
        n = len(parts)

        def action(p):
            images = {}
            for a in parts:
                b = {p[i] for i in a}
                if kind=='4+4' and 0 not in b:
                    b = vertices-b
                images[a] = tuple(sorted(b))
            assert set(images.values())==parts
            seen, cycles = set(), 0
            for a in parts:
                if a in seen:
                    continue
                cycles += 1
                while a not in seen:
                    seen.add(a)
                    a = images[a]
            return n-cycles

        indices = [action([i^1 if i<2*t else i for i in range(8)]) for t in (1,2,4)]
        idx3 = action([1,2,0,3,4,5,6,7])
        a,b,d = indices
        lower = 1-n+exact(6*a+b+d,2)
        assert (n,a,b,d,idx3,lower)==row
        assert lower>1 and min(2*a,b,idx3)>0
        print('Quotient',kind,':',row)
    # At most three vertices per component.
    def max_edges(n, cap):
        if not n:
            return 0
        return max(comb(i,2)+max_edges(n-i,i) for i in range(1,min(n,cap)+1))
    assert max_edges(8,3)==7 and 6*(28-7)>4*28


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O so that assertions are checked.')
    check_elimination()
    check_Z()
    check_J()
    quotient_actions()
    print('PASS: exact polynomial and subgroup quotient checks.')
