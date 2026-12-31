"""Exact local checks for capacity-abstain-real.md. Python standard library.

The general existence step uses the local-global theorem quoted in the
chapter. No enumeration substitutes for it. The exceptional (4,3) circuit,
including all state alignments, is checked over the full degree-eight field.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import isqrt


def dot(v, w):
    assert len(v) == len(w)
    return sum(a*b for a, b in zip(v, w))


def columns(B):
    return list(zip(*B))


def gram(cols):
    return [[dot(a,b) for a in cols] for b in cols]


def small_success(n):
    """Columns with Gram 8(I-J/n). The caller multiplies by z_i."""
    if n == 1:
        return [[]]
    rows = [[int(i == j)-Q(1,n) for j in range(n)]
            for i in range(n)]
    if n % 2:
        rows.append([Q(0)]*n)
    out = []
    for i in range(0,len(rows),2):
        out.append([2*(x+y) for x,y in zip(rows[i],rows[i+1])])
        out.append([2*(x-y) for x,y in zip(rows[i],rows[i+1])])
    return columns(out)


def width(A, tail):
    length = A+3+len(tail)+3+sum((n+n%2 if n>1 else 0) for n in tail)
    return length


def partitions(n, limit):
    if not n:
        yield ()
        return
    for j in range(1,min(n,limit)+1):
        for p in partitions(n-j,j):
            yield (j,)+p


def dimensions():
    for n in range(1,26):
        cols = small_success(n)
        assert len(cols) == n and len(cols[0]) == (n+n%2 if n>1 else 0)
        assert gram(cols) == [[8*(int(i==j)-Q(1,n)) for j in range(n)]
                              for i in range(n)]
    count = 0
    for S in range(3,21):
        for tail in partitions(S,S):
            k = len(tail)
            # Weak lower bound even when strict improvement requires a larger A.
            A = max(S,k*k)+1
            if A+k < 6:
                assert (A,tail) == (4,(3,))
                assert width(A,tail) == 2*(A+S)+1
                A += 1
            assert width(A,tail) <= 2*(A+S)
            count += 1
    print('Small-block Gram checks through size 25. Width checks:',count)


# In Q(r,z0,z1), r^2=201, z0^2=(45-r)/(64r), z1^2=3(r-5)/(16r).
# Mask bits 1,2,4 denote r,z0,z1 in a multilinear monomial.
def collect(items):
    v = [Q(0)]*8
    for i,x in items:
        v[i] += x
    return tuple((i,x) for i,x in enumerate(v) if x)


@lru_cache(None)
def monomial(i,j):
    repeated = i & j
    k = i ^ j
    v = ((k, Q(201 if repeated&1 else 1)),)
    for bit,a,b in ((2,-Q(1,64),Q(15,4288)),(4,Q(3,16),-Q(5,1072))):
        if repeated & bit:
            v = collect([(t,a*u) for t,u in v]+
                        [(t^1,b*u*(201 if t&1 else 1)) for t,u in v])
    return v


class Elem:
    def __init__(self,x=0):
        if isinstance(x,Elem):
            self.data = x.data
        elif isinstance(x,tuple):
            self.data = x
        else:
            self.data = ((0,Q(x)),) if x else ()

    def __eq__(self,x):
        return self.data == Elem(x).data

    def __neg__(self):
        return Elem(tuple((i,-u) for i,u in self.data))

    def __add__(self,x):
        return Elem(collect(self.data+Elem(x).data))

    __radd__ = __add__

    def __sub__(self,x):
        return self+-Elem(x)

    def __rsub__(self,x):
        return -self+x

    def __mul__(self,x):
        x = Elem(x)
        return Elem(collect((k,(u*v)*w) for i,u in self.data
                            for j,v in x.data for k,w in monomial(i,j)))

    __rmul__ = __mul__

    def inverse(self):
        # Conjugate top two quadratic steps before flipping r in Q(r).
        acc,cur = Elem(1),self
        for mask in (4,2,1):
            v = Elem(tuple((i, -u if i & mask else u) for i,u in cur.data))
            acc,cur = acc*v,cur*v
        assert len(cur.data) == 1 and cur.data[0][0] == 0
        return acc*(1/cur.data[0][1])

    def __truediv__(self,x):
        return self*Elem(x).inverse()

    def __rtruediv__(self,x):
        return Elem(x)*self.inverse()


def switches_43():
    r,z0,z1 = [Elem(((i,Q(1)),)) for i in (1,2,4)]
    assert 14**2 < 201 < 15**2 and r*r == 201
    assert 64*r*z0*z0 == 45-r and 16*r*z1*z1 == 3*(r-5)
    X = (81-5*r)/32
    t0,t1 = (r-5)/8,(45-r)/24
    assert t0*t0 == X+1 and t1*t1 == X+Q(4,3) and t0+3*t1 == 5
    x0,x1 = 8*z0*z0,8*z1*z1
    assert 4*x0+3*x1 == 4
    G = 1/t0+3/t1
    assert x0 == 1/(t0*G) and x1 == 4/(t1*G)
    norm1 = Q(9,256)*(1-Q(25,201))
    assert norm1 == Q(33,1072)
    assert isqrt(norm1.numerator)**2 != norm1.numerator
    R = (15+5*r)/224
    assert R == 1-(4+X)/7

    v = [c for z in (z0,)*4+(z1,)*3 for c in (z,-z)]
    assert dot(v,v) == 1
    after = []
    for j in range(7):
        col = v.copy()
        col[2*j],col[2*j+1] = col[2*j+1],col[2*j]
        after.append(col)

    means = ([z0+z1,z0-z1,2*z1],
             [2*z0+z1/3,2*z0-z1/3,2*z1/3])
    g = dot(means[1],means[1])
    q = dot(*means)/g
    assert g == 1-Q(2,3)*x1 and dot(*means) == 1-(x0+x1)/2
    residual = [a-q*b for a,b in zip(*means)]
    assert dot(residual,means[1]) == 0
    B = ((0,-1,1),(1,0,-1),(-1,1,0))
    s = [[2*z1*(4*z0*(int(i==j)-Q(1,3))+2*z1*B[i][j])
          for i in range(3)] for j in range(3)]
    assert gram(s) == [[x1*(int(i==j)-Q(1,3)) for j in range(3)]
                       for i in range(3)]

    # Coordinates 0..2 reject, 3..9 report the big block, 10..12 the small.
    # The last coordinate is unused by the target states.
    targets = [[q*a for a in means[1]]+[z0*a for a in column]+residual+[0]*4
               for column in small_success(4)]
    targets.extend([means[1]+[0]*7+column+[0] for column in s])
    assert gram(after) == gram(targets)
    assert sum(dot(t[:3],t[:3]) for t in targets) == 7*R
    for j,t in enumerate(targets):
        assert len(t) == 14 and t[-1] == 0
        assert all(a == 0 for a in (t[10:13] if j<4 else t[3:10]))
    return v,after,targets


def reflect(a,b,cols):
    d = [u-v for u,v in zip(a,b)]
    if all(x==0 for x in d):
        return cols
    c = Elem(2)/dot(d,d)
    assert c*dot(d,a) == 1
    def apply(v):
        t = c*dot(d,v)
        return [x-t*y for x,y in zip(v,d)]
    return [apply(col) for col in cols]


def circuit_43():
    v,after,targets = switches_43()
    basis = [Elem(1)]+[Elem(0)]*13
    assert reflect(basis,v,[basis]) == [v]
    for i,b in enumerate(targets):
        after = reflect(after[i],b,after)
        assert after[:i+1] == targets[:i+1]
    assert after == targets
    print('(4,3): full 14-coordinate real circuit, degree 8, all seven inputs PASS.')


# Independent modulo-13 certificate for the other two examples.
# F_169 = F_13[e]/(e^2-2). Every element of F_13 has a square root there.
p = 13


def product_value(t, A, tail):
    assert all(x*x%p != 2 for x in range(p))
    def root(v):
        for x in range(p):
            if x*x%p == v:
                return x,0
            if 2*x*x%p == v:
                return 0,x
        raise ArithmeticError('no root in quadratic extension')
    c = sum(tail)-2
    weights = (c,)+tail
    roots = [root((t+A*pow(j,-1,p))%p) for j in (A,)+tail]
    a,b = 1,0
    for eps in product((1,-1),repeat=len(weights)):
        u,v = A+c,0
        for s,w,(x,y) in zip(eps,weights,roots):
            u -= s*w*x
            v -= s*w*y
        a,b = (a*u+2*b*v)%p,(a*v+b*u)%p
    assert b==0
    return a


def trim(v):
    while v and not v[-1]:
        v.pop()
    return v


def interpolate(values):
    # Successive forward differences in the binomial basis.
    result = [0]*len(values)
    v = [1]
    for k in range(len(values)):
        for i,u in enumerate(v):
            result[i] = (result[i]+values[0]*u)%p
        values = [(b-a)%p for a,b in zip(values,values[1:])]
        if values:
            v = [((a-k*b)*pow(k+1,-1,p))%p for a,b in zip([0]+v,v+[0])]
    return trim(result)


def remainder(a,b):
    a = list(a)
    assert b and b[-1]
    while len(a) >= len(b):
        v = a[-1]*pow(b[-1],-1,p)
        k = len(a)-len(b)
        for i,t in enumerate(b):
            a[k+i] = (a[k+i]-v*t)%p
        trim(a)
    return a


def multiply(a,b,f):
    s = [0]*(len(a)+len(b)-1)
    for i,u in enumerate(a):
        for j,v in enumerate(b):
            s[i+j] = (s[i+j]+u*v)%p
    return remainder(trim(s),f)


def irreducible(f):
    y = [0,1]
    for _ in range((len(f)-1)//2):
        z = [1]
        for _ in range(p):
            z = multiply(z,y,f)
        y = z
        r = list(y)+[0,0]
        r[1] = (r[1]-1)%p
        a,b = f,trim(r)
        while b:
            a,b = b,remainder(a,b)
        assert len(a) == 1


def large_examples():
    for A,tail,d,coord in ((18,(1,2,3),7,33),(27,(2,3,4),8,46)):
        N = A+sum(tail)
        den = 10**6
        upper = sum(isqrt(j*den*den)+1 for j in tail)
        assert upper*upper < A*den*den
        w = (sum(tail)-2,)+tail
        good = [s for s in product((1,-1),repeat=len(w)) if dot(w,s)>0]
        assert len(good) == d < p
        assert sum(s.count(-1)==1 for s in good) == 4
        values = [product_value(t,A,tail) for t in range(p)]
        f = interpolate(values)
        assert len(f)==d+1
        for i,v in enumerate(values):
            assert sum(c*pow(i,j,p) for j,c in enumerate(f))%p == v
        irreducible(f)
        assert width(A,tail)==coord <= 2*N
        print((A,)+tail,'mod 13, ascending coefficients:',f)
        print('degree',d,'real degree',d*2**len(w),'coordinates at most',coord,'of',2*N)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O to keep all assertions enabled.')
    circuit_43()
    large_examples()
    dimensions()
    print('PASS: exact example, field degrees, and coordinate accounting.')
