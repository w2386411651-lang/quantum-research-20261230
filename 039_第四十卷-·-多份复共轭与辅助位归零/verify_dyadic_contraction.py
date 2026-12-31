"""Exact dyadic contractions, rectangular isometries and local real gates.

Python 3.10+, standard library only. Matrices are row-major lists or tuples
of int or Fraction. Public entry points:
  V = complete(A, delta)       # rational 0 < delta <= lambda_min(I-A^T A)
  V = complete(A)              # also handles singular positive semidefinite defect
  gates = synthesize(V)        # coordinate gates in chronological order
  local = compile_local(gates, q)  # q data and q clean work qubits
  y = apply(gates, x)          # exact dense vector
  b = simulate_local(local, {0: 1})  # sparse vector indexed by basis integer
"""
from fractions import Fraction as Q
from math import isqrt, lcm
from itertools import permutations, product


def exact(x):
    if not isinstance(x, (int, Q)):
        raise TypeError("Pass integers or fractions, not approximate entries")
    return Q(x)


def matrix(a):
    rows = tuple(tuple(map(exact, row)) for row in a)
    if not rows or not rows[0] or len({len(r) for r in rows}) != 1:
        raise ValueError("Expected a nonempty rectangular matrix")
    return rows


def exponent(a):
    d = 0
    for row in a:
        for x in row:
            den = exact(x).denominator
            if den & (den-1):
                raise ValueError("Matrix is not dyadic")
            d = max(d, den.bit_length()-1)
    return d


def identity(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]


def transpose(a):
    return list(zip(*a))


def multiply(a, b):
    cols = transpose(b)
    if len(a[0]) != len(b):
        raise ValueError("Incompatible dimensions")
    return [[sum(x*y for x,y in zip(row,col)) for col in cols] for row in a]


def gram(a):
    return multiply(transpose(a),a)


def scale(a, c):
    return [[c*x for x in row] for row in a]


def sub(a, b):
    return [[x-y for x,y in zip(r,s)] for r,s in zip(a,b)]


def pivots(a):
    """Return (index, positive weight, row) in a rational LDL factorization."""
    a = [list(map(Q,row)) for row in a]
    indices = range(len(a))
    out = []
    for i in indices:
        d = a[i][i]
        if d < 0 or (not d and any(a[i])):
            raise ValueError("Defect or claimed margin is not positive semidefinite")
        if not d:
            continue
        row = [x/d for x in a[i]]
        out.append((i,d,row))
        for j in range(i,len(a)):
            for k in range(i,len(a)):
                a[j][k] -= d*row[j]*row[k]
    return out


def four_squares(N):
    """Finite deterministic search. Fast trials are checked by exact squaring.

    This deliberately simple verifier makes no polynomial runtime claim for
    finding four squares. The final three loops are the guaranteed fallback.
    """
    if not isinstance(N,int) or N < 0:
        raise ValueError("Expected nonnegative integer")
    if not N:
        return (0,0,0,0)
    f = 1
    while N%4 == 0:
        N //= 4
        f *= 2

    def pair(r):
        y = isqrt(r)
        if y*y==r:
            return y,0
        if r%4==1:
            # Candidate decompositions from modular square roots of -1.
            for base in (2,3,5,7):
                t = pow(base,(r-1)//4,r)
                if (t*t+1)%r:
                    continue
                v = r
                while t*t>r:
                    v,t = t,v%t
                z = isqrt(r-t*t)
                if t*t+z*z==r:
                    return t,z
        return None

    a = int(N%4==3)
    for b in range((N-a*a-1)%2, min(8192,isqrt(N-a*a)+1),2):
        hit = pair(N-a*a-b*b)
        if hit is not None:
            return tuple(f*x for x in (a,b,*hit))
    for a in range(isqrt(N),-1,-1):
        for b in range(isqrt(N-a*a),-1,-1):
            rem = N-a*a-b*b
            for c in range(isqrt(rem),-1,-1):
                d = isqrt(rem-c*c)
                if d*d+c*c==rem:
                    return f*a,f*b,f*c,f*d
    raise AssertionError("Contradicts Lagrange's theorem")


def ceil_log2(x):
    x = Q(x)
    if x < 1:
        raise ValueError("Expected x >= 1")
    return ((x.numerator-1)//x.denominator).bit_length()


def positive_factor(m, delta, d):
    """Input satisfies delta I <= m <= I and 2^(2d) m integral."""
    n = len(m)
    pivots(sub(m,scale(identity(n),delta)))
    parts = pivots(sub(m,scale(identity(n),delta/2)))
    assert len(parts)==n
    L = max(d,ceil_log2(16*n*n/delta))
    g = 1 << L

    def quantize(x,w):
        y = x*x*w*g*g
        t = isqrt(y.numerator//y.denominator)
        return Q(-t if x<0 else t,g)

    rows = [[quantize(x,w) for x in v] for _,w,v in parts]
    residual = sub(m,gram(rows))
    assert all(sum(abs(v-(i==j)*delta/2) for j,v in enumerate(row)) < delta/8
               for i,row in enumerate(residual))

    def add(weight, i, j=None, sign=1):
        z = weight*g*g
        assert 0 <= z <= g*g and z.denominator==1
        nums = four_squares(z.numerator)
        assert sum(x*x for x in nums)==z
        for x in nums:
            if x:
                row = [Q(0)]*n
                row[i] = Q(x,g)
                if j is not None:
                    row[j] = sign*row[i]
                rows.append(row)

    for i in range(n):
        for j in range(i):
            c = residual[i][j]
            add(abs(c),i,j,1 if c>=0 else -1)
        slack = residual[i][i]-sum(abs(c) for j,c in enumerate(residual[i]) if j!=i)
        assert slack > 3*delta/8
        add(slack,i)
    assert len(rows) <= n+2*n*(n+1) and exponent(rows)<=L
    assert gram(rows)==m
    return rows


def merge_gcd(rows, values, i, j):
    """Invertible integer row operations making values[j]=0."""
    while values[j]:
        q = values[i]//values[j]
        values[i],values[j] = values[j],values[i]-q*values[j]
        rows[i],rows[j] = rows[j],[x-q*y for x,y in zip(rows[i],rows[j])]
    if values[i]<0:
        values[i] *= -1
        rows[i] = [-x for x in rows[i]]


def triangular(rows):
    k = len(rows)
    for i in reversed(range(k)):
        v = [row[i] for row in rows]
        for j in range(i):
            merge_gcd(rows,v,i,j)
        if rows[i][i] < 0:
            rows[i] = [-x for x in rows[i]]
        assert rows[i][i] > 0
        for j in range(i+1,k):
            q = rows[j][i]//rows[i][i]
            rows[j] = [x-q*y for x,y in zip(rows[j],rows[i])]
    return rows


def inverse(a):
    n = len(a)
    rows = [list(map(Q,x))+y for x,y in zip(a,identity(n))]
    # Leading principal minors are nonzero for the two matrices used below.
    for i in range(n):
        z = rows[i][i]
        assert z
        rows[i] = [x/z for x in rows[i]]
        for j in range(n):
            if i!=j:
                rows[j] = [x-rows[j][i]*y for x,y in zip(rows[j],rows[i])]
    return [row[n:] for row in rows]


def semidefinite_factor(m,d):
    """Factor any dyadic PSD matrix m <= I. Work on its saturated row lattice."""
    n = len(m)
    indices = [i for i,_,_ in pivots(m)]
    k = len(indices)
    if k==0:
        return []
    if k==n:
        return positive_factor(m,Q(1,4**(d*n)),d)
    principal = [[m[i][j] for j in indices] for i in indices]
    R = multiply(inverse(principal),[m[i] for i in indices])
    B = identity(k)
    for col in transpose(R):
        v = [sum(x*y for x,y in zip(row,col)) for row in B]
        den = lcm(*(x.denominator for x in v))
        if den==1:
            continue
        w = [int(x*den) for x in v]
        for i in range(1,k):
            merge_gcd(B,w,0,i)
        B[0] = [x*den for x in B[0]]  # gcd(w[0],den)=1 by choice of den
        triangular(B)
    W = multiply(B,R)
    assert all(x.denominator==1 for row in W for x in row)
    Bi = inverse(B)
    G = multiply(multiply(transpose(Bi),principal),Bi)
    assert multiply(transpose(W),multiply(G,W))==m and exponent(G)<=2*d
    unit = scale(G,Q(1,4**k))
    pivots(sub(identity(k),unit))
    delta = Q(1,k*k*(1 << (4*d*k+2*k)))
    rows = positive_factor(unit,delta,d+k)
    return scale(multiply(rows,W),1<<k)


def complete(A, delta=None):
    """Extend A downwards to a dyadic isometry. Exact rationals only."""
    a = matrix(A)
    n = len(a[0])
    d = exponent(a)
    m = sub(identity(n),gram(a))
    if delta is not None:
        delta = exact(delta)
        if not 0 < delta <= 1:
            raise ValueError("Expected 0 < delta <= 1")
        rows = positive_factor(m,delta,d)
    else:
        rows = semidefinite_factor(m,d)
    V = a+tuple(tuple(row) for row in rows)
    assert gram(V)==identity(n)
    return V


def walsh4(x):
    a,b,c,d = x
    return (a+b+c+d,a-b+c-d,a+b-c-d,a-b-c+d)


def vector_reduction(v, offset):
    """Reduce one unit vector to its first coordinate, touching no other bank."""
    gates = []
    level = exponent([v])
    num = [int(x*(1<<level)) for x in v]
    assert sum(x*x for x in num)==1<<(2*level)
    for _ in range(level):
        odd = [i for i,x in enumerate(num) if x%2]
        assert len(odd)%4==0
        for i in odd:
            if num[i]%4==3:
                num[i] = -num[i]
                gates.append(('sign',offset+i))
        for i in range(0,len(odd),4):
            group = odd[i:i+4]
            sums = walsh4([num[j] for j in group])
            assert all(x%4==0 for x in sums)
            for j,x in zip(group,sums):
                num[j] = x//2
            gates.append(('walsh',*(offset+j for j in group)))
        assert all(x%2==0 for x in num)
        num = [x//2 for x in num]
    assert sum(x*x for x in num)==1
    j = next(i for i,x in enumerate(num) if x)
    if num[j]<0:
        gates.append(('sign',offset+j))
    if j:
        gates.append(('swap',offset+j,offset))
    support = sum(bool(x) for x in v)
    assert len(gates)<=level*(support+support//4)+2
    return gates


def synthesize(V):
    """For r x n V, map input coordinates 0..n-1 onto columns in n..n+r-1."""
    V = matrix(V)
    r,n = len(V),len(V[0])
    if gram(V)!=identity(n):
        raise ValueError("Expected an isometry")
    gates = []
    for j,v in enumerate(transpose(V)):
        reduce = vector_reduction(v,n)
        gates.extend(reduce)
        gates.append(('swap',j,n))
        gates.extend(reversed(reduce))
    support = max(sum(bool(x) for x in col) for col in transpose(V))
    assert len(gates)<=n*(2*exponent(V)*(support+support//4)+5)
    return gates


def apply(gates, x):
    data = list(map(exact,x))
    for kind,*idx in gates:
        if kind=='sign':
            data[idx[0]] *= -1
        elif kind=='swap':
            i,j = idx
            data[i],data[j] = data[j],data[i]
        else:
            assert kind=='walsh'
            for i,v in zip(idx,walsh4([data[i] for i in idx])):
                data[i] = v/2
    return tuple(data)


def compile_local(gates,q):
    """Compile on q data bits [0,q) and q clean work bits [q,2q).

    The low bit has index 0. K is the two-qubit gate H tensor H.
    """
    if q<2:
        raise ValueError("Pad to at least two data qubits")
    out = []

    def controlled(mask, value, targets):
        # Test equality on selected bits, do one local operation, uncompute.
        bits = [j for j in range(q) if (mask>>j)&1]
        pre = [('X',j) for j in bits if not ((value>>j)&1)]
        flag = bits[0] if bits else None
        for i,j in enumerate(bits[1:]):
            pre.append(('CCX',flag,j,q+i))
            flag = q+i
        out.extend(pre)
        work = 2*q-1
        if not targets:
            assert flag is not None
            out.extend([('K',flag,work),('X',flag),('K',flag,work)])
        elif len(targets)==1:
            t, = targets
            out.append(('CX',flag,t) if flag is not None else ('X',t))
        else:
            a,b = targets
            if flag is None:
                out.append(('K',a,b))
            else:
                def ccz():
                    out.extend([('K',b,work),('CCX',flag,a,b),('K',b,work)])
                ccz()
                out.append(('K',a,b))
                ccz()
                out.append(('K',a,b))
                ccz()
                out.extend([('CX',a,b),('CCX',flag,b,a),('CX',a,b)])
        out.extend(reversed(pre))

    mask = (1<<q)-1

    def swap(x,y):
        diff = x^y
        t = (diff&-diff).bit_length()-1
        other = diff^(1<<t)
        pre = [('CX',t,j) for j in range(q) if (other>>j)&1]
        out.extend(pre)
        controlled(mask^(1<<t),x^(other if (x>>t)&1 else 0),(t,))
        out.extend(reversed(pre))

    for kind,*idx in gates:
        if len(set(idx))!=len(idx) or not all(0<=v<=mask for v in idx):
            raise ValueError("Invalid coordinate or insufficient register")
        start = len(out)
        if kind=='sign':
            controlled(mask,idx[0],())
        elif kind=='swap':
            swap(*idx)
        else:
            assert kind=='walsh' and len(idx)==4
            for j in range(4):
                t = idx[j]
                if t!=j:
                    swap(t,j)
                    idx = [t if v==j else j if v==t else v for v in idx]
            prep = out[start:]
            controlled(mask^3,0,(0,1))
            out.extend(reversed(prep))
        assert len(out)-start <= 60*q
    return out


def simulate_local(local,state):
    """Sparse, exact simulation. A state is {basis_index: amplitude}."""
    state = {i:exact(v) for i,v in state.items() if v}
    for kind,*bits in local:
        assert len(bits)==len(set(bits))
        if kind=='K':
            a,b = (1<<i for i in bits)
            group = (0,a,b,a|b)
            out = {}
            for base in {i&~(a|b) for i in state}:
                ys = walsh4([state.get(base|j,Q(0)) for j in group])
                for j,v in zip(group,ys):
                    if v:
                        out[base|j] = v/2
            state = out
        else:
            assert kind==('X','CX','CCX')[len(bits)-1]
            controls = sum(1<<j for j in bits[:-1])
            flip = 1<<bits[-1]
            state = {i^flip if i&controls==controls else i:v for i,v in state.items()}
    return state


def check_example(A, delta=None, local_test=True, verbose=True):
    m,n = len(A),len(A[0])
    V = complete(A,delta)
    r = len(V)
    assert matrix(A)==V[:m] and gram(V)==identity(n)
    k = len(pivots(sub(identity(n),gram(A))))
    assert r <= m+k+2*k*(k+1)
    d = exponent(A)
    if delta is not None:
        assert exponent(V) <= max(d,ceil_log2(Q(16*n*n)/delta))
        assert max(sum(bool(x) for x in col) for col in transpose(V))<=m+5*n
    elif k:
        assert exponent(V) <= 4*d*k+2*k+ceil_log2(16*k**4)
    gates = synthesize(V)
    q = max(2,(r+n-1).bit_length())
    if local_test:
        local = compile_local(gates,q)
        assert all(0<=j<2*q for _,*bits in local for j in bits)
        # A superposition checks all signs relative to one another.
        inp = {i:Q((-1)**i,i+1) for i in range(n)}
        out = simulate_local(local,inp)
        y = multiply(V,[[x] for x in inp.values()])
        assert out=={n+i:v for i,(v,) in enumerate(y) if v}
        assert simulate_local(reversed(local),out)==inp
    for j,col in enumerate(transpose(V)):
        basis = tuple(int(j==i) for i in range(r+n))
        target = (0,)*n+col
        assert apply(gates,basis)==target
        assert apply(gates,target)==basis
    if verbose:
        print(f'{m}x{n}, rank {k}, r={r}, exponent={exponent(V)}, '
              f'coordinate gates={len(gates)}, q={q}, '
              f'local gates={len(local) if local_test else "skipped"}')


def tests():
    for N in list(range(1000))+[(1<<95)+123,(1<<131)-7,7<<250]:
        assert sum(x*x for x in four_squares(N))==N
    # Arbitrary permutations of the four Walsh coordinates and control values.
    for q in range(2,6):
        dim = 1<<q
        x = tuple(Q(1+i*i,7) for i in range(dim))
        ops = [('sign',i) for i in range(dim)]
        ops += [('swap',i,j) for i,j in permutations(range(dim),2) if i<j]
        ops += [('walsh',*a) for a in permutations((0,dim-1,2,dim//2-1))]
        for op in ops:
            if len(set(op[1:])) != len(op)-1:
                continue
            output = simulate_local(compile_local([op],q),dict(enumerate(x)))
            assert output=={i:v for i,v in enumerate(apply([op],x)) if v}
    print('Four-square checks and coordinate gate circuits PASS')
    check_example([[Q(1,2),Q(1,4)],[-Q(1,4),Q(3,8)]],Q(1,2))
    check_example([[Q(7,16),-Q(3,4)],[-Q(3,4),0]])
    check_example(sub(identity(3),scale(gram([[5,2,1],[1,3,2]]),Q(1,32))))
    check_example([[0,0]],Q(1))
    check_example([[1,0]])
    check_example([[Q(1,2),Q(1,2)]]*2+[[Q(1,2),-Q(1,2)]]*2)
    check_example([[Q(1,2**61)]],Q(1,2))
    check_example([[1-Q(1,1<<33)]],Q(1,1<<33))
    for entries in product((-1,0,1),repeat=4):
        A = [[Q(z,4) for z in entries[i:i+2]] for i in (0,2)]
        check_example(A,Q(3,4),False,False)
    for bad,delta in (([[Q(1,3)]],None), ([[2]],None), ([[Q(1,2)]],Q(7,8)),
                      ([[1]],Q(1,10)), ([[1,1]],None)):
        try:
            complete(bad,delta)
        except ValueError:
            continue
        raise AssertionError("Expected rejection of bad input")
    print('PASS: rectangular, singular and strict cases, including 81 grid matrices.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Run without -O to keep all checks enabled")
    tests()
