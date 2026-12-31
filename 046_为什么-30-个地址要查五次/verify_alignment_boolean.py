"""Integer verification for the one-query Boolean promise family.

Run with Python 3.10+, standard library, no other files. Bit strings list
x[1:] followed by y in Python notation, with +1 encoded as 0. The virtual
sign x[0]=+1 is the idle query sector, not a physical input bit.
"""
from itertools import combinations, product
from math import gcd, isqrt, prod


def geometry(p):
    if p < 3 or p%2==0 or any(p%j==0 for j in range(2,isqrt(p)+1)):
        raise ValueError("Expected an odd prime")
    h = 2*p
    m = 1 << h.bit_length()
    t = m-h
    assert t>=2 and t%2==0 and h-t>=4
    groups = [(h-t+i,h-t+i+1,h+i,h+i+1) for i in range(0,t,2)]
    return m,h,groups


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def mv(a,v):
    return tuple(dot(row,v) for row in a)


def transpose(a):
    return list(zip(*a))


def scalar_identity(a,s):
    return all(v==s*(i==j) for i,row in enumerate(a) for j,v in enumerate(row))


def rank(rows):
    """Exact row rank with primitive integer representatives."""
    basis = {}
    for row in rows:
        row = list(row)
        for j,val in enumerate(row):
            if not val:
                continue
            if j not in basis:
                basis[j] = row
                break
            b = basis[j]
            u,v = b[j],val
            tail = [u*a-v*c for a,c in zip(row[j:],b[j:])]
            d = gcd(*tail)
            if not d:
                break
            row[j:] = [x//d for x in tail]
    return len(basis)


def det(a):
    """Bareiss determinant on integer entries."""
    n = len(a)
    a = [list(row) for row in a]
    sign = prev = 1
    for i in range(n-1):
        j = next(j for j in range(i,n) if a[j][i])
        if i!=j:
            a[i],a[j] = a[j],a[i]
            sign = -sign
        for j in range(i+1,n):
            for k in range(i+1,n):
                x = a[j][k]*a[i][i]-a[j][i]*a[i][k]
                assert x%prev==0
                a[j][k] = x//prev
        prev = a[i][i]
    return sign*a[-1][-1]


def scaled_reflection(p):
    """Return 2p R, with disjoint four-coordinate groups in the second step."""
    m,h,groups = geometry(p)
    left = [[p*(i==j)-(i<h and j<h) for j in range(m)] for i in range(m)]
    out = [[2*x for x in row] for row in left]
    for group in groups:
        sums = [sum(left[i][j] for i in group) for j in range(m)]
        for i in group:
            out[i] = [x-y for x,y in zip(out[i],sums)]
    return out


def basis_signs(p):
    """m independent x vectors, first coordinate positive."""
    m,h,groups = geometry(p)
    uniform = [1]*h
    alternating = [(-1)**i for i in range(h)]
    cores = [uniform,alternating]
    # Tree of opposite-sign swaps on the last h-1 coordinates.
    edges = [(2,j) for j in range(1,h,2)]+[(j,1) for j in range(4,h,2)]
    for i,j in edges:
        x = alternating[:]
        x[i],x[j] = x[j],x[i]
        cores.append(x)
    assert len(cores)==h

    def extend(core, toggle=None):
        x = list(core)
        for i,(a,b,c,d) in enumerate(groups):
            s = -1 if i==toggle else 1
            assert len(x)==c
            x.extend((s,s*core[a]*core[b]))
        return tuple(x)

    xs = [extend(row) for row in cores]
    xs += [extend(row,i) for i in range(len(groups)) for row in cores[:2]]
    assert len(xs)==m and all(x[0]==1 for x in xs)
    return xs


def encode(x,y):
    return ''.join('0' if v==1 else '1' for v in (*x[1:],*y))


def promise(p):
    """List of (x, Rx), each providing a positive and a negative input."""
    S = scaled_reflection(p)
    pairs = []
    for x in basis_signs(p):
        z = mv(S,x)
        assert set(map(abs,z))=={2*p}
        pairs.append((x,tuple(v//(2*p) for v in z)))
    return pairs


def graph_test(S,p):
    m = len(S)
    assert S[0][1]==-2  # R_{1,2}=-1/p in the article's notation
    assert scalar_identity([mv(S,row) for row in S],4*p*p)
    left,right = {0},set()
    while True:
        a = {j for i in left for j,v in enumerate(S[i]) if v}
        b = {i for j in a for i in range(m) if S[i][j]}
        if (b,a)==(left,right):
            break
        left,right = b,a
    assert len(left)==len(right)==m


def orthogonality_rows(pairs):
    for x,y in pairs:
        for v,w in pairs:
            yield [a*b for a,b in zip(x,v)]+[-a*b for a,b in zip(y,w)]


def parity(u,v):
    """One bit query in the two-address circuit K |01>; output is +/-1."""
    # Unnormalised sign states after querying, factor 1/2. Apply 2K via dot.
    data = (u,-u,v,-v)
    K2 = ((1,1,1,1),(1,-1,1,-1),(1,1,-1,-1),(1,-1,-1,1))
    z = mv(K2,data)
    assert z==(0,2*(u+v),0,2*(u-v))
    assert sum(x*x for x in z)==16
    return 1 if z[1] else -1


def two_queries(x,y,group):
    a,b,c,d = group
    signed = (y[c],-y[a],-y[b],-y[d])
    assert abs(sum(signed))==2
    eq = parity(signed[0],signed[1])
    # Only the sign comparison is read. Known minus signs are classical flips.
    if eq==-1:
        assert signed[2]==signed[3]
    return parity(signed[0] if eq==1 else signed[2],x[c])


def projection(S,p):
    """Return 4p E in the abstract query-sector basis."""
    m = len(S)
    top = [[2*p*(i==j) for j in range(m)]+list(col)
           for i,col in enumerate(transpose(S))]
    bottom = [row+[2*p*(i==j) for j in range(m)] for i,row in enumerate(S)]
    return top+bottom


def inspect(p):
    m,h,groups = geometry(p)
    S = scaled_reflection(p)
    graph_test(S,p)
    pairs = promise(p)
    X,Y = map(list,zip(*pairs))
    assert abs(det(X))==abs(det(Y))==2**(m-1)*p*2**len(groups)
    assert len({encode(x,[f*t for t in y]) for x,y in pairs for f in (1,-1)})==2*m
    assert all(sum(row)==0 for row in orthogonality_rows(pairs))
    if m<=32:
        rows = list(orthogonality_rows(pairs))
        assert rank(rows)==2*m-1
        assert rank(rows+[[1]*(2*m)])==2*m
    E = projection(S,p)
    assert transpose(E)==list(map(tuple,E))
    assert all(mv(E,row)==tuple(4*p*v for v in row) for row in E)
    assert E[1][m]==E[m][1]==-2
    for x,y in pairs:
        for label in (1,-1):
            z = tuple(label*v for v in y)
            q = x+z
            assert mv(E,q)==tuple((4*p if label==1 else 0)*v for v in q)
            assert all(two_queries(x,z,g)==label for g in groups)
            assert (z[0] if x[1]==-1 else -z[3])==label
    print(f'p={p}, m={m}, four-coordinate groups={len(groups)}, inputs={2*m}: PASS')


def labels15():
    rows = [
        ("000000011111100","000000000000011"),
        ("101010101010101","101010110101010"),
        ("011010100110101","011010111001010"),
        ("110010101100101","110010110011010"),
        ("111000001111111","111000010000000"),
        ("001110000011100","001110011100011"),
        ("000001111110000","000001100001111"),
        ("101011001010110","101011010101001"),
    ]
    assert rows==[(encode(x,y),encode(x,[-a for a in y])) for x,y in promise(3)]
    return {w:f for row in rows for w,f in zip(row,(1,-1))}


def full_promise_15():
    """Exhaust 2^15 words and verify the 44-word full promise."""
    S = scaled_reflection(3)
    labels = {}
    for head in product((1,-1),repeat=7):
        x = (1,)+head
        v = mv(S,x)
        valid = sum(x[:6]) in (-6,0,6) and prod(x[4:])==1
        assert valid==(set(map(abs,v))=={6})
        for y in product((1,-1),repeat=8):
            if all(t==6*w for t,w in zip(v,y)):
                label = 1
            elif all(t==-6*w for t,w in zip(v,y)):
                label = -1
            else:
                continue
            labels[encode(x,y)] = label
            assert two_queries(x,y,(4,5,6,7))==label
    assert len(labels)==44
    table = labels15()
    assert len(table)==16 and table.items()<=labels.items()
    # Nonadaptive deterministic complexity is three on the sparse promise.
    def works(indices):
        seen = {}
        for word,f in table.items():
            key = tuple(word[i] for i in indices)
            if seen.setdefault(key,f)!=f:
                return False
        return True

    assert not any(works(pair) for pair in combinations(range(15),2))
    assert works((0,7,10))
    for word,f in table.items():
        reported = 1-2*int(word[7]) if word[0]=='1' else 2*int(word[10])-1
        assert reported==f
    return table


def bit_query_15():
    """64-dimensional computational implementation, scaled by 8 for states.

    Index 4*i+2*h+b encodes sector i, copy h and answer b. The idle sector
    uses the same queried bit as i=1 with a positive-phase answer pair.
    """
    words = full_promise_15()
    E = projection(scaled_reflection(3),3)  # 12 times the readout on 16 sectors
    init = tuple(1 if i//4==0 or i%2==0 else -1 for i in range(64))
    assert dot(init,init)==64
    # Conjugate by the fixed answer-sign cleanup. This is 12 times the
    # positive-label projection in the 64-dimensional computational space.
    H = [[init[i]*init[j]*E[i//4][j//4]*(i%4==j%4)
          for j in range(64)] for i in range(64)]
    assert transpose(H)==list(map(tuple,H))
    assert all(mv(H,row)==tuple(12*v for v in row) for row in H)

    def address(i):
        return max(i//4-1,0)

    def sector(s,v):
        # 2 P_s v, s=0 idle, s=1..15 physical indices.
        return tuple((v[i]+v[i^1]) if s==0 else
                     (v[i]-v[i^1] if address(i)==s-1 else 0) for i in range(64))

    vi = [tuple(x//2 for x in sector(s,init)) for s in range(16)]
    assert all(sector(s,init)==tuple(2*x for x in vi[s]) for s in range(16))
    assert scalar_identity([mv(vi,row) for row in vi],4)
    assert tuple(map(sum,transpose(vi)))==init
    # W=(2 P_x2)(12 E)(2 P_y1), so W=24 U and R_{1,2}=-1/3.
    def scaled_block(i,j,v):
        return sector(i,mv(H,sector(j,v)))

    assert scaled_block(1,8,vi[8])==tuple(-8*v for v in vi[1])
    assert scaled_block(8,1,vi[1])==tuple(-8*v for v in vi[8])
    assert scaled_block(1,8,scaled_block(8,1,vi[1]))==tuple(64*v for v in vi[1])

    columns,out = [],[]
    for word,f in words.items():
        signs = (1,)+tuple(1-2*int(bit) for bit in word)
        psi = tuple(init[i^int(word[address(i)])] for i in range(64))
        assert psi==mv(transpose(vi),signs)
        accepted = mv(H,psi)
        rejected = tuple(12*x-y for x,y in zip(psi,accepted))
        expected = (psi+(0,)*64 if f==1 else (0,)*64+psi)
        assert accepted+rejected==tuple(12*x for x in expected)
        columns.append(psi)
        out.append(expected)
    for i,j in product(range(16),repeat=2):
        assert dot(columns[i],columns[j])==dot(out[i],out[j])
    print('All 32768 words checked: full promise 44, restricted promise 16.')
    print('64-dimensional bit query, Gram, projection and eigenvalue 1/9 PASS.')
    print('label +1       | label -1')
    for x,y in promise(3):
        print(encode(x,y),'|',encode(x,[-v for v in y]))


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to keep assertions enabled.")
    for prime in (3,5,7,11,13,17,23,31):
        inspect(prime)
    bit_query_15()
