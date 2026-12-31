"""Exact degree of the two-round critical ratio in capacity-eleven-degree.md.
Use Python 3.9+ without -O. Uses the standard library and adjacent certificates.
All coefficient lists are in ascending order.
"""
from math import gcd
from verify_wide_irrational import determinant, interpolate
from verify_wide_degree import rank
from verify_capacity_eleven import certify
from verify_wide import U


def primitive(f):
    d = gcd(*f)
    assert d
    return [x//d for x in f]


def trim(f):
    while f and not f[-1]:
        f.pop()
    return f


def divide(f,g):
    """Exact division over the integers."""
    f = f[:]
    out = []
    for j in range(len(f)-len(g),-1,-1):
        y,r = divmod(f[-1],g[-1])
        assert not r
        for i,c in enumerate(g):
            f[i+j] -= y*c
        assert not f.pop()
        out.append(y)
    assert not any(f)
    return out[::-1]


def repeated(f):
    """Generate a candidate square factor. Its divisions are checked separately."""
    g = [i*x for i,x in enumerate(f)][1:]
    base = 1<<1024
    d = gcd(evaluate(f,base),evaluate(g,base))
    candidate = []
    while d:
        d,x = divmod(d+base//2,base)
        candidate.append(x-base//2)
    return primitive(candidate)


def point(t,R):
    """Values of the two bivariate polynomial numerators at an integer pair."""
    m = 2-R
    u = 20-9*m*m
    B = 20+u
    C = 2+9*R
    P = 9+2*t
    r = -4*t*(1+t)
    def three(W):
        T = 40*t-B*W
        D = 1-t*t+W*W
        g = 20*R*D-(40*t+B*W)+(t+W)*T
        z = 9*m*(R*W-2*t)
        mean = 40*C+z*(20*t+W*u)
        odd = 20*z*(t+W)-40*C
        empty = 2*m*T
        S = 2*mean+9*empty
        assert odd%20==0
        J = 2*(mean*mean+u*(odd//20)*odd)+9*empty*empty
        Y = 2*z*z*(B*(20*(1-t*t)-W*W*u)-80*t*W*u)
        return (11-r)*Y-r*J, P*P*Y-r*S*S, g
    e1,e2,g = zip(*(three(w) for w in range(5)))
    c,b,a = interpolate(g[:3])

    def prem(seq):
        f = interpolate(seq)
        for j in range(2,-1,-1):
            top = f.pop()
            f = [a*x for x in f]
            f[j] -= top*c
            f[j+1] -= top*b
        return f

    c1,l1 = prem(e1)
    c2,l2 = prem(e2)
    return a*c1*c1-b*c1*l1+c*l1*l1, l1*c2-l2*c1


def forms():
    """Reconstruct bivariate forms; verify and remove factors coefficientwise."""
    samples = [[point(t,r) for r in range(31)] for t in range(10)]

    def form(i,tdeg,rdeg,tdiv):
        rows = []
        for sample in samples[:tdeg+1]:
            row = interpolate([pair[i] for pair in sample[:rdeg+1]])
            for g,n in (([-2,1],5),([2,9],3)):
                for _ in range(n):
                    row = divide(row,g)
            rows.append(row)
        cols = [divide(interpolate(col),tdiv) for col in zip(*rows)]
        content = gcd(*(x for col in cols for x in col))
        return [[x//content for x in col] for col in cols]

    f = form(0,8,30,[1])
    g = form(1,9,28,[0,1,1])
    assert not any(any(r) for r in f[19:]+g[17:])
    assert any(f[18]) and any(g[16])
    return f[:19],g[:17]


def evaluate(f,t):
    s = 0
    for x in reversed(f):
        s = t*s+x
    return s


def bezout(f,g,t):
    """Determinant of the 18 by 18 coefficient matrix in the proof."""
    a = [evaluate(h,t) for h in f]
    b = [evaluate(h,t) for h in g]+[0,0]
    rows = [[0]*18 for _ in range(18)]
    for i in range(1,19):
        for j in range(i):
            v = a[i]*b[j]-b[i]*a[j]
            for h in range(i-j):
                rows[i-1-h][j+h] += v
    return determinant(rows)


def nonzero(f,t):
    # Horner interval evaluation, with the actual target t = 1 - c.
    a = evaluate(f,t)
    assert a.lo*a.hi>0


def univariate(f,g,t):
    values = [bezout(f,g,s) for s in range(271)]
    poly = primitive(trim(interpolate(values)))
    print("Bezout determinant degree",len(poly)-1)
    assert len(poly)==227
    factors = (([0,1],20),([1,1],26),([1,10],20),([-1,1],6),
               ([-19,10],2),([1,8],4),([-31900,12324,-8571,445],2),
               ([224550225,4072223160,-5958798696,-2498854176,5396200720,
                  -1112721408,-245433344,14561280,471040],1))
    for h,n in factors:
        nonzero(h,t)
        for _ in range(n):
            poly = divide(poly,h)
    assert len(poly)==135
    a = repeated(poly)
    nonzero(a,t)
    b = divide(divide(poly,a),a)
    assert len(b)==43 and len(a)==47 and gcd(*b)==1
    if b[-1]<0:
        b = [-x for x in b]
    # Independent sign and isolation check for the selected real root.
    y = evaluate(b,t)
    assert y.lo<=0<=y.hi
    db = [i*x for i,x in enumerate(b)][1:]
    nonzero(db,t)
    # Horner at t.lo/U and t.hi/U, multiplied by positive U^42.
    def endpoint(x):
        v = b[-1]
        for j,z in enumerate(reversed(b[:-1]),1):
            v = x*v+z*U**j
        return v
    assert endpoint(t.lo)*endpoint(t.hi)<0
    print("PASS: removed factors nonzero; degrees",len(a)-1,len(b)-1)
    return b


def irreducible(F):
    p = 409
    n = len(F)-1
    assert all(p%j for j in range(2,p))
    assert n==42 and F[n]%p
    inv = pow(F[n],-1,p)
    last = [-x*inv%p for x in F[:n]]
    row = [1]+[0]*(n-1)
    cols = []
    for _ in range(n):
        cols.append(row)
        for _ in range(p):
            row = [(x+row[-1]*y)%p for x,y in zip([0]+row[:-1],last)]
    diff = [[(x-int(i==j))%p for j,x in enumerate(col)]
            for i,col in enumerate(cols)]
    a,b = rank(cols,p),rank(diff,p)
    assert (a,b)==(42,41)
    print("F mod",p,"in ascending order",[x%p for x in F])
    print("PASS: Frobenius ranks",a,b,"degree of critical ratio 42")


def verify():
    t = -certify()[3]
    f,g = forms()
    F = univariate(f,g,t)
    irreducible(F)
    return F


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    verify()
