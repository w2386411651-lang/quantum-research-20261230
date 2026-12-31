"""Exact synthesis for two aligned real dyadic state families.

Standard library + verify_dyadic_contraction.py. Call build(A,B) with
row-major int/Fraction matrices, one state per column. Inputs and outputs
occupy the low coordinates, zero-padded. Invalid pairs raise ValueError.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import product
from math import gcd

from verify_dyadic_contraction import (
    matrix, identity, transpose, gram, multiply, sub, scale, exponent, pivots,
    positive_factor, ceil_log2, synthesize, apply, compile_local, simulate_local,
)


def integral(x):
    if Q(x).denominator != 1:
        raise ArithmeticError("Integer coefficient expected")
    return int(x)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def independent(a):
    """Index a maximal independent set of columns by exact elimination."""
    m,n = len(a),len(a[0])
    w = [list(map(Q,row)) for row in a]
    indices = []
    for j in range(n):
        k = len(indices)
        i = next((i for i in range(k,m) if w[i][j]),None)
        if i is None:
            continue
        w[k],w[i] = w[i],w[k]
        indices.append(j)
        for h in range(k+1,m):
            c = w[h][j]/w[k][j]
            w[h] = [x-c*y for x,y in zip(w[h],w[k])]
    return indices


def invert(a):
    """Absolute determinant and rational inverse of a nonsingular integer matrix."""
    n = len(a)
    w = [list(map(Q,row))+z for row,z in zip(a,identity(n))]
    det = 1
    for j in range(n):
        i = next(i for i in range(j,n) if w[i][j])
        w[j],w[i] = w[i],w[j]
        z = w[j][j]
        det *= z
        w[j] = [x/z for x in w[j]]
        for l in range(n):
            if l!=j:
                f = w[l][j]
                w[l] = [x-f*y for x,y in zip(w[l],w[j])]
    return abs(integral(det)), [row[n:] for row in w]


def split(a):
    """Return determinant, scaled left inverse, scaled kernel rows and free indices."""
    m,r = len(a),len(a[0])
    piv = independent(transpose(a))
    assert len(piv)==r
    free = [i for i in range(m) if i not in piv]
    det, inv = invert([a[i] for i in piv])
    left = [[0]*m for _ in range(r)]
    for i,row in enumerate(inv):
        for j,x in zip(piv,row):
            left[i][j] = integral(det*x)
    proj = sub(scale(identity(m),det),multiply(a,left))
    ker = [proj[i] for i in free]
    assert multiply(left,a)==scale(identity(r),det)
    assert not ker or not any(map(any,multiply(ker,a)))
    return det,left,ker,free


def congruences(count, equations, mod):
    """All solutions modulo mod as y + columns(P)*s for unrestricted s.

    equations is an iterable of (row, rhs). No factorization is required.
    """
    assert mod>=1
    y = [0]*count
    cols = identity(count)  # list of columns
    if mod==1:
        return y,cols
    for row,rhs in equations:
        beta = (rhs-dot(row,y))%mod
        w = [dot(row,col)%mod for col in cols]
        if not any(w):
            if beta:
                raise ValueError("Incompatible odd-part congruence")
            continue
        for j in range(1,count):
            while w[j]:
                q,r = divmod(w[0],w[j])
                w[0],w[j] = w[j],r
                cols[0],cols[j] = cols[j],[(x-q*z)%mod for x,z in zip(cols[0],cols[j])]
        d = gcd(w[0],mod)
        if beta%d:
            raise ValueError("Incompatible odd-part congruence")
        step = mod//d
        shift = ((beta//d)*pow(w[0]//d,-1,step))%step
        y = [(u+shift*x)%mod for u,x in zip(y,cols[0])]
        cols[0] = [(x*step)%mod for x in cols[0]]
    return y,cols


def lattice(ker, det):
    """Lower triangular basis H of {x integral : x ker = 0 (mod det)}."""
    k = len(ker)
    eqs = ((col,0) for col in transpose(ker))
    _,work = congruences(k,eqs,det)
    H = [None]*k
    for j in reversed(range(k)):
        v = [int(i==j)*det for i in range(k)]
        for i,row in enumerate(work):
            while row[j]:
                quotient = v[j]//row[j]
                z = [a-quotient*b for a,b in zip(v,row)]
                z[:j] = [x%det for x in z[:j]]
                v,row = row,z
            work[i] = row
        H[j] = v
        for i in range(j+1,k):
            quotient = H[i][j]//v[j]
            z = [a-quotient*b for a,b in zip(H[i],v)]
            z[:j] = [x%det for x in z[:j]]
            H[i] = z
    assert not any(map(any,work))
    assert all(0 < H[i][i] <= det and all(0 <= H[i][j] < H[j][j] for j in range(i))
               for i in range(k))
    assert not any(x%det for row in multiply(H,ker) for x in row)
    return H


def extension(u,v,bound):
    """Solve TU=V, T^t V=U and round only in the orthogonal directions."""
    m,n = len(u),len(v)
    da,la,ka,ia = split(u)
    db,lb,kb,ib = split(v)
    dv = da*db
    e = (dv & -dv).bit_length()-1
    mod = dv >> e
    h,k = len(ib),len(ia)
    f = k*h
    assert dv<=bound
    # DT(0)=db V La + da Lb^t U^t - Lb^t(U^t U)La.
    constant = sub(scale(multiply(v,la),db),
                   multiply(transpose(lb),sub(multiply(gram(u),la),scale(transpose(u),da))))
    assert all(abs(x)<=(1+f)*bound for row in constant for x in row)
    _,inv = invert(gram(u))
    ideal = multiply(multiply(v,inv),transpose(u))
    P = (ceil_log2(bound**2 * max(1,f)**2*m*n)+1)//2 if f else e
    p = P-e
    assert p>=0

    def equations():
        for i in range(n):
            for j in range(m):
                co = [b[i]*a[j] for b in kb for a in ka]
                yield co,-(1<<p)*constant[i][j]

    y0,_ = congruences(f,equations(),mod)
    y = []
    for i in ib:
        row = []
        for j in ia:
            c = y0[len(y)*k+len(row)]
            t = ideal[i][j]*(1<<p)
            z = c+mod*round((t-c)/mod)
            assert 2*abs(t-z)<=mod
            row.append(z)
        y.append(row)
    num = scale(constant,1<<p)
    if f:
        num = sub(num,scale(multiply(transpose(kb),multiply(y,ka)),-1))
    assert all(z%mod==0 for row in num for z in row)
    T = [[Q(z//mod,1<<P) for z in row] for row in num]
    assert exponent(T)<=P
    assert multiply(T,u)==v and multiply(transpose(T),v)==u
    M = sub(identity(m),gram(T))
    projector = sub(identity(m),gram(ideal))
    pivots(sub(M,scale(projector,Q(3,4))))
    assert len(pivots(M))==k
    return T,da,ka,ia,P,mod


def fill(T,da,ka,ia,P,bound):
    """Use the input nullspace lattice, retaining a small denominator bound."""
    m,k = len(T[0]),len(ia)
    if not k:
        return T,P
    H = lattice(ka,da)
    index,Hi = invert(H)
    assert da%index==0
    g = min(k,ceil_log2(k*da))
    W = [[integral(Q(x,da)) for x in row] for row in multiply(H,ka)]
    M = sub(identity(m),gram(T))
    principal = [[M[i][j] for j in ia] for i in ia]
    G = multiply(multiply(transpose(Hi),principal),Hi)
    assert multiply(transpose(W),multiply(G,W))==M
    assert exponent(G)<=2*exponent(T)
    unit = scale(G,Q(1,4**g))
    delta = Q(1,4*4**g*k*k*(1+(m-k)*k)*bound)
    pivots(sub(identity(k),unit))
    pivots(sub(unit,scale(identity(k),delta)))
    # A larger exact lower bound can save gates on small instances.
    probe = Q(1)
    while probe>delta:
        try:
            pivots(sub(unit,scale(identity(k),probe)))
        except ValueError:
            probe /= 2
            continue
        delta = probe
        break
    R = positive_factor(unit,delta,exponent(T)+g)
    V = T+scale(multiply(R,W),1<<g)
    L = max(P+g,ceil_log2(64*4**g*k**4*(1+(m-k)*k)*bound))
    assert exponent(V)<=L
    return V,L


@dataclass
class Alignment:
    """T = exact contraction, V = row extension, q = data qubits."""
    T: tuple
    V: tuple
    rank: int
    odd_part: int
    P: int
    L: int
    q: int
    word: list

    def local(self):
        return compile_local(self.word,self.q)

    def act(self, x):
        if len(x) > (1<<self.q):
            raise ValueError("Input too long")
        return apply(self.word,tuple(x)+(0,)*((1<<self.q)-len(x)))


def build(A,B):
    """Compute a padded orthogonal alignment or raise ValueError on failure."""
    A,B = matrix(A),matrix(B)
    if len(A[0])!=len(B[0]) or gram(A)!=gram(B):
        raise ValueError("Incompatible Gram matrices")
    d = max(exponent(A),exponent(B))
    m,n = len(A),len(B)
    columns = independent(A)
    r = len(columns)
    if r:
        u,v = [[[integral(row[i]*(1<<d)) for i in columns] for row in a] for a in (A,B)]
        height = max(abs(x) for row in u+v for x in row)
        bound = (r*height**2)**r
        T,da,ka,ia,P,mod = extension(u,v,bound)
        V,L = fill(T,da,ka,ia,P,bound)
    else:
        T = [[Q(0)]*m for _ in range(n)]
        V = T+identity(m)
        P,L,mod = 0,0,1
    assert matrix(multiply(T,A))==B and matrix(multiply(transpose(T),B))==A
    assert gram(V)==identity(m)
    assert matrix(multiply(V,A))==B+tuple((0,)*len(A[0]) for _ in range(len(V)-n))
    k = m-r
    assert len(V)<=n+k+2*k*(k+1)
    q = max(2,(m+len(V)-1).bit_length())
    word = synthesize(V)
    word.extend(('swap',m+i,i) for i in range(n))
    assert len(word)<=m*(2*L*(len(V)+len(V)//4)+5)+n
    return Alignment(matrix(T),matrix(V),r,mod,P,L,q,word)

def replay(a,b,local=False):
    z = build(a,b)
    circ = z.local() if local else None
    for x,y in zip(transpose(a),transpose(b)):
        target = tuple(y)+(0,)*((1<<z.q)-len(y))
        assert z.act(x)==target
        assert apply(reversed(z.word),target)==tuple(x)+(0,)*((1<<z.q)-len(x))
        if local:
            sx = {i:t for i,t in enumerate(x) if t}
            sy = {i:t for i,t in enumerate(y) if t}
            assert simulate_local(circ,sx)==sy
            assert simulate_local(reversed(circ),sy)==sx
    return z


def test_modular():
    count = 0
    for mod in (1,2,3,4,6,9,15):
        for a,b,c in product(range(3),repeat=3):
            eqs = [([a,b],c),([c,2*a],b+1)]
            vectors = list(product(range(mod), repeat=2))
            direct = {v for v in vectors if all((dot(row,v)-y)%mod==0 for row,y in eqs)}
            try:
                y,cols = congruences(2,eqs,mod)
            except ValueError:
                assert not direct
            else:
                sol = {tuple((yi+dot(row,v))%mod for yi,row in zip(y,transpose(cols)))
                       for v in vectors}
                assert sol==direct
            count += 1
    print('Finite modular systems checked exhaustively:',count)


def tests():
    test_modular()
    # Two unit columns, with scalar product 1/2. The ideal partial isometry
    # contains -1/12, and the principal determinant product has odd part 3.
    A = [[1,Q(1,2)],[0,Q(1,2)],[0,Q(1,2)],[0,Q(1,2)]]
    B = [[Q(3,4),0],[Q(2,4),1],[Q(1,4),0],[Q(1,4),0],[Q(1,4),0]]
    z = replay(A,B,True)
    assert (z.rank,z.odd_part,z.P,z.L,z.q)==(2,3,15,27,5)
    assert (len(z.V),exponent(z.T),exponent(z.V))==(17,10,10)
    assert scale(z.T,1024)==[[768,-254,-257,-257],[512,512,512,512],
                             [256,-88,-84,-84],[256,-88,-84,-84],[256,-86,-85,-85]]
    assert (len(z.word),len(z.local()))==(309,17377)
    print('Example: D_odd=3, denominator exponents 10 and 10, '
          '17 output rows, 309 coordinate / 17377 local gates, 5+5 qubits.')
    replay(B,A)
    # Dependent extra columns, full rank, zero rank, all-free or no-free directions.
    extra = [[1,0,-1,Q(1,2)],[0,1,1,0]]
    replay(multiply(A,extra),multiply(B,extra))
    replay([[0,0]],[[0,0],[0,0]],True)
    replay([[1,0],[0,1]],[[1,0],[0,0],[0,1]],True)
    replay([[1],[0],[0]],[[1]],True)
    replay([[Q(3,4)],[Q(1,4)]],[[Q(1,4)],[Q(3,4)]])
    # Scaled examples with nontrivial odd moduli and nonunit input lattice.
    for a,b in product((1,3,4,7),repeat=2):
        replay([[a],[b]],[[b],[-a]])
    # A change of basis by a Walsh matrix. Nontrivial lattice and odd part.
    U = [[-1,-7],[-3,1],[0,-1],[7,5]]
    K = scale([[1,1,1,1],[1,-1,1,-1],[1,1,-1,-1],[1,-1,-1,1]],Q(1,2))
    assert replay(U,multiply(K,U)).odd_part==143
    # A normalized pair whose two Gram matrices agree, but modules differ at 3.
    C,D = [[[int(i==0),Q(x,8)] for i,x in enumerate(v)]
           for v in ((1,6,3,3,3),(1,7,3,2,1))]
    assert gram(C)==gram(D)
    for a,b in ((C,D),(D,C),([[1]],[[2]]),([[Q(1,3)]],[[Q(1,3)]])):
        try:
            build(a,b)
        except ValueError as err:
            if a is C or a is D:
                assert "odd-part" in str(err)
            continue
        raise AssertionError("An incompatible or nondyadic pair was accepted")
    print('PASS: exact dyadic alignment, local replay and rejection cases.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Run without -O to keep all assertions enabled")
    tests()
