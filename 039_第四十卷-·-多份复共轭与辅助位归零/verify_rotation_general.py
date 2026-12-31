"""Exact finite tests used in the two-query classification.

Q(i) for the unitary examples.  For a phase with Re(z)=1-sqrt(2)
we compute in Q(sqrt(2)) and use z+z^-1=2 Re(z).
No floating point values.
"""
from fractions import Fraction as Q
from itertools import product
from random import Random

# A pair either denotes a complex rational (d=-1) or a quadratic
# real (d=2). All products state which algebra is being used.
one=(Q(1),Q(0))
zero=(Q(0),Q(0))
def add(*args):
    return tuple(map(sum,zip(*args)))
def scale(q,x):
    return tuple(q*t for t in x)
def mul(a,b,d=-1):
    r,s=a
    u,v=b
    return r*u+d*s*v,r*v+s*u
def bar(a):
    return a[0],-a[1]
def absolute2(a):
    return sum(u*u for u in a)
def inner(a,b):
    return add(*(mul(bar(u),v) for u,v in zip(a,b)))
def matrix_product(a,b):
    return [[add(*(mul(x,y) for x,y in zip(row,col))) for col in zip(*b)] for row in a]
def hh(v):
    signs=((1,1,1,1),(1,-1,1,-1),(1,1,-1,-1),(1,-1,-1,1))
    return [scale(Q(1,2),add(*(scale(a,x) for a,x in zip(s,v)))) for s in signs]
def mix(v):
    orig=v[0]
    v=list(v)+[zero]*(3*len(v))
    places=[i for i,x in enumerate(v) if i and x==zero]
    nonzero=next(i for i,x in enumerate(v) if i and x!=zero)
    groups=[]
    def step(locs):
        old=[v[i] for i in locs]
        new=hh(old)
        assert all(x!=zero for x in new) and hh(new)==old
        for i,x in zip(locs,new):
            v[i]=x
    while len(places)>=3:
        t=[nonzero]+[places.pop() for _ in range(3)]
        step(t)
        nonzero=t[0]
        groups.append(t[1:])
    assert len(groups)>=2
    while places:
        step([places.pop()]+groups.pop())
    assert all(x!=zero for x in v) and v[0]==orig
    return v

def probes(u):
    m=len(u)
    for j,col in enumerate(zip(*u)):
        for k,col2 in enumerate(zip(*u)):
            assert inner(col,col2)==(one if j==k else zero)
    a=sum(u,[])
    b=[[mul(x,bar(y))[0] for y in a] for x in a]
    eta=1 if (m.bit_length()-1)%2==0 else 2
    q=[absolute2(x)/(4*m*eta) for x in a]
    for i,j in product(range(m*m),repeat=2):
        if i==j:
            assert 4*m*eta*q[i]==b[i][j]
            continue
        p=absolute2(add(a[i],a[j]))/(4*m*eta)
        assert 0<=p<=1
        assert 2*m*eta*(p-q[i]-q[j])==b[i][j]
    t=absolute2(add(*(mul(x,x) for x in a)))/(m*m)
    e2=(m*m-sum(v*v for r in b for v in r))/2
    assert t==1-4*e2/(m*m) and 0<=t<=1
    # A common phase drops out of all matrix entries.
    if a[0]!=zero and absolute2(a[0])!=1:
        col=[r[0] for r in u]
        assert sum(map(absolute2,mix(col)))==1
    return b,t

def phase_example():
    # Relative phase z with real part a. All individual and pair
    # tests have legal conjugates. The entangled test detects failure.
    a=(Q(1),Q(-1))
    bp=bar(a)
    t=mul(a,a,2)
    assert t==(3,-2) and bar(t)==(3,2)
    assert bp[0]>0 and bp[1]>0
    # 1 < 1+sqrt(2) < 3, so (2+2*a')/16 < 1/2.
    assert scale(Q(1,8),add(one,bp))==(Q(1,4),Q(1,8))
    assert mul(t,bar(t),2)==one and add(t,bar(t))==(6,0)
    # t has irreducible polynomial X^2-6X+1 and a conjugate > 1.

def tests():
    if not __debug__:
        raise SystemExit("Enable assertions")
    rng=Random(38041)
    phases=[one,scale(-1,one),(Q(3,5),Q(4,5)),(Q(5,13),Q(-12,13)),(Q(0),Q(1))]
    count=0
    for m in (2,4,8):
        rots=[(Q(3,5),Q(4,5)),(Q(-5,13),Q(12,13)),(Q(7,25),Q(-24,25))]
        for _ in range(6):
            u=[[one if j==k else zero for k in range(m)] for j in range(m)]
            for _ in range(m*2):
                i,j=rng.sample(range(m),2)
                c,s=rng.choice(rots)
                u[i],u[j]=([add(scale(c,b),scale(-s,d)) for b,d in zip(u[i],u[j])],
                           [add(scale(s,b),scale(c,d)) for b,d in zip(u[i],u[j])])
                p=rng.choice(phases)
                u[i]=[mul(p,b) for b in u[i]]
            b,t=probes(u)
            p=phases[2]
            assert probes([[mul(p,x) for x in row] for row in u])==(b,t)
            count+=1
    for n in range(2,35):
        for k in range(1,n):
            v=[one]+[(Q(0),Q(1))]*k+[zero]*(n-1-k)
            assert sum(map(absolute2,mix(v)))==1+k
    phase_example()
    print('PASS',count,'rational complex unitaries paired under rephasing; 561 support fillings; one bad phase')

if __name__=='__main__':
    tests()
