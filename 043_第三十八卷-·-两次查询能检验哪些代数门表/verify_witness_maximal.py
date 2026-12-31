"""Exact realizability of a fixed real dyadic bit-query witness.

Use decide(inputs, layers, outputs). Inputs are rows of bits. A layer
lists n+1 PSD matrices (idle first). Outputs are PSD label matrices.
The return value contains a verdict and a trace of the finite calculation.
Invalid witnesses raise ValueError. No floats or third-party packages.
"""
from fractions import Fraction as Q
from math import gcd, lcm, prod
from itertools import product

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def bezout(a,b):
    r,s,t,u,v,w=a,1,0,b,0,1
    while u:
        q=r//u
        r,s,t,u,v,w=u,v,w,r-q*u,s-q*v,t-q*w
    return r,s,t

def orth(rows,n,d):
    """Generators of the annihilator over Z/d, including composite d."""
    if d==1:
        return ()
    z=[tuple(int(i==j) for i in range(n)) for j in range(n)]
    for a in rows:
        g=dot(a,z[0])%d
        for j in range(1,n):
            h=dot(a,z[j])%d
            if not h:
                continue
            f,s,t=bezout(g,h)
            b,c=z[0],z[j]
            z[0]=tuple((s*x+t*y)%d for x,y in zip(b,c))
            z[j]=tuple(((g//f)*y-(h//f)*x)%d for x,y in zip(b,c))
            g=f
        k=d//gcd(g,d)
        z[0]=tuple(k*x%d for x in z[0])
    return tuple(a for a in z if any(a))

def subset(rows,dual,d):
    return all(dot(x,y)%d==0 for x in rows for y in dual)

def intersect(old,other,n,d):
    test=orth(other,n,d)
    if subset(old,test,d):
        return old
    return orth(orth(old,n,d)+test,n,d)

def analyzed(matrix,n):
    """Check PSD, clear denominators and return an odd annihilating index."""
    if len(matrix)!=n or any(len(r)!=n for r in matrix):
        raise ValueError("matrix shape")
    if any(not isinstance(x,(Q,int)) for r in matrix for x in r):
        raise ValueError("Use exact Fraction or int entries")
    a=tuple(tuple(map(Q,r)) for r in matrix)
    if a!=tuple(zip(*a)):
        raise ValueError("not symmetric")
    scale=max(x.denominator for r in a for x in r)
    if any(scale%x.denominator for r in a for x in r) or scale&(scale-1):
        raise ValueError("not dyadic")
    k=tuple(tuple(int(x*scale) for x in r) for r in a)
    z=[list(map(Q,r)) for r in k]
    determinant=Q(1)
    for i in range(n):
        w=z[i][i]
        if w<0 or not w and any(z[i][j] for j in range(i+1,n)):
            raise ValueError("not positive semidefinite")
        if not w:
            continue
        determinant*=w
        for j in range(i+1,n):
            for h in range(i+1,n):
                z[j][h]-=z[j][i]*z[i][h]/w
    assert determinant.denominator==1
    v=int(determinant)
    return a,k,v//(v&-v)

def sat_residue(k,n,d):
    """Compute residues of sat(row K) without a lattice basis."""
    if d==1:
        return ()
    result=[]
    # The scalar d kills sat(row K)/row K, up to powers of two.
    for y in orth(k,n,d):
        w=[dot(y,r) for r in k]
        assert all(x%d==0 for x in w)
        result.append(tuple(x//d%d for x in w))
    # Coefficients congruent to zero give the original rows too.
    result+=list(k)
    return orth(orth(result,n,d),n,d)

def feasible(k,rows,n,d):
    z=orth(rows,n,d)
    if not subset(k,z,d):
        return False
    for y in z:
        u=tuple(dot(y,r) for r in k)
        if any(dot(u,x)%(d*d) for x in z):
            return False
    return True

def change(rows,signs):
    return tuple(tuple(s*x for s,x in zip(signs,r)) for r in rows)

def plus(blocks):
    return tuple(tuple(map(sum,zip(*rs))) for rs in zip(*blocks))

def prepare(inputs,layers,outputs):
    if not inputs or not inputs[0] or not outputs:
        raise ValueError("empty input, bit string or label set")
    n=len(inputs)
    length=len(inputs[0])
    if any(len(r)!=length or not set(r)<=set([0,1]) for r in inputs):
        raise ValueError("bad input")
    if len(set(map(tuple,inputs)))!=n:
        raise ValueError("duplicate input")
    one=(1,)*n
    signs=(one,)+tuple(tuple(1-2*x for x in r) for r in zip(*inputs))
    state=(one,)*n
    nodes=[analyzed(state,n)]
    prev=[(0,one)]
    edges=[]
    for t,layer in enumerate(list(layers)+[outputs]):
        if t<len(layers) and len(layer)!=length+1:
            raise ValueError("sector count")
        ids=list(range(len(nodes),len(nodes)+len(layer)))
        nodes.extend(analyzed(g,n) for g in layer)
        if plus([nodes[i][0] for i in ids])!=state:
            raise ValueError("inconsistent Gram sum at layer "+str(t))
        edges.append((prev,[(i,one) for i in ids]))
        if t<len(layers):
            prev=list(zip(ids,signs))
            state=plus([tuple(tuple(x*y for y in r) for x,r in
                              zip(s,change(nodes[i][0],s))) for i,s in prev])
    # Include the full interface sums to lift residue inclusions to D.
    totals=[analyzed(plus([nodes[i][0] for i,_ in right]),n)
            for left,right in edges]
    d=1
    for _,_,q in nodes+totals:
        d=lcm(d,q)
    return n,nodes,edges,d

def decide(inputs,layers,outputs):
    """Return 'ok', common odd modulus 'd', update count, and a trace."""
    n,nodes,edges,d=prepare(inputs,layers,outputs)
    modules=[sat_residue(K,n,d) for _,K,_ in nodes]
    updates=[]
    def join(side):
        return tuple(v for i,s in side for v in change(modules[i],s))
    while True:
        before=len(updates)
        for e,(left,right) in enumerate(edges):
            for side,other in ((left,right),(right,left)):
                target=join(other)
                for i,s in side:
                    old=modules[i]
                    new=intersect(old,change(target,s),n,d)
                    if new is old:
                        continue
                    assert not subset(old,orth(new,n,d),d)
                    updates.append((e,i))
                    modules[i]=new
                    if not feasible(nodes[i][1],new,n,d):
                        return dict(ok=False,d=d,updates=updates,failed=i,
                                    generators=modules)
        if len(updates)==before:
            break
        assert len(updates)<=n*len(nodes)*d.bit_length()
    assert all(feasible(K,current,n,d) for (_,K,_),current in zip(nodes,modules))
    for left,right in edges:
        l,r=join(left),join(right)
        assert subset(l,orth(r,n,d),d) and subset(r,orth(l,n,d),d)
    return dict(ok=True,d=d,updates=updates,failed=None,generators=modules)

def rank_one(v,weight):
    return tuple(tuple(weight*a*b for b in v) for a in v)

def examples():
    inputs=((0,0),(0,1),(1,0),(1,1))
    one=(1,1,1,1)
    a=(1,1,-1,-1)
    b=(1,-1,1,-1)
    ps=tuple(x+y for x,y in zip(a,b))
    dif=tuple(x-2*y for x,y in zip(a,b))
    zero=rank_one(one,0)
    core=rank_one(one,Q(7,16))
    shots=[core,rank_one(a,Q(3,16)),rank_one(b,Q(6,16))]
    split=[core,rank_one(ps,Q(2,16)),rank_one(dif,Q(1,16))]
    start=[rank_one(one,Q(x,16)) for x in [7,3,6]]
    # At readout the two nonconstant directions agree mod 3,
    # although they have to span both query directions.
    bad=decide(inputs,[start],split)
    assert not bad['ok']
    assert decide(inputs,[start],shots)['ok']
    assert plus(shots)==plus(split)
    assert decide(inputs,[start],[plus(split)])['ok']
    assert decide(inputs,[],[rank_one(one,1),zero])['ok']
    print("two-bit obstruction",bad["d"],bad["updates"])
    # Add identity queries (all amplitude in the idle sector).
    # An impossible readout has to propagate back over every idle cut.
    for h in [1,2,5,12]:
        layers=[start]+[[plus(shots),zero,zero] for _ in range(h)]
        bad=decide(inputs,layers,split)
        assert not bad['ok'] and len(bad['updates'])>=h+1
        assert decide(inputs,layers,shots)['ok']
        print("idle layers",h,"propagated updates",bad["updates"])
    # Replace the two weights by multiples of 9, retain the same directions.
    # Check arithmetic before interpreting the residue obstruction.
    core2=rank_one(one,Q(5,32))
    start2=[rank_one(one,Q(x,32)) for x in [5,9,18]]
    split2=[core2,rank_one(ps,Q(6,32)),rank_one(dif,Q(3,32))]
    good=decide(inputs,[start2],split2)
    assert not good["ok"] and len(good["updates"])>=3
    print("modified weights",good['ok'],good['d'],good['updates'])
    for t in range(1,7):
        w=3**t
        d=1<<(3*w).bit_length()
        P=lambda j:rank_one(one,Q(j,d))
        I=[P(d-3*w),P(w),P(2*w)]
        F=[P(d-3*w),rank_one(ps,Q(2*w//3,d)),rank_one(dif,Q(w//3,d))]
        z=decide(inputs,[I],F)
        assert not z["ok"]
        print(t,z["ok"],z["updates"])
    return good

def exhaustive(inputs,layers,outputs):
    from verify_witness_candidates import candidates,equal
    n,nodes,edges,d=prepare(inputs,layers,outputs)
    options=[candidates(g) for g,k,q in nodes]
    # All witnesses here have small rank and small odd parts.
    def valid(modules):
        def side(g):
            return tuple(v for i,s in g for v in change(modules[i],s))
        return all(equal(side(l),side(r)) for l,r in edges)
    return any(valid(c) for c in product(*options))

def grid():
    from verify_witness_candidates import saturated,admissible
    inputs=((0,0),(0,1),(1,0),(1,1))
    one=(1,1,1,1)
    a=(1,1,-1,-1)
    b=(1,-1,1,-1)
    checked=pos=0
    for u,v in product(range(1,10),repeat=2):
        for w in [1,3,9]:
            mass=(u+v)*(1+u*v)*w
            den=1<<mass.bit_length()
            base=rank_one(one,Q(den-mass,den))
            start=[base,rank_one(one,Q((u+v)*w,den)),
                   rank_one(one,Q((u+v)*u*v*w,den))]
            end=[base,rank_one(tuple(x+u*y for x,y in zip(a,b)),Q(v*w,den)),
                 rank_one(tuple(x-v*y for x,y in zip(a,b)),Q(u*w,den))]
            r=decide(inputs,[start],end)
            s=(u+v)//gcd(u,v)
            assert r['ok']==(s&(s-1)==0),(u,v,w,r)
            pos+=int(r['ok'])
            if u<=4 and v<=4:
                assert exhaustive(inputs,[start],end)==r['ok'],(u,v,w)
                checked+=1
            assert decide(inputs,[start],[plus(end)])['ok']
    print("two-direction grid 243, feasible",pos,"exhaustive overlaps",checked)

def finite_test():
    # Check orthogonal complements and intersections via finite point sets.
    from random import Random
    rng=Random(3701)
    for d,n in [(3,3),(5,3),(9,2),(15,2),(25,2),(27,2)]:
        points=list(product(range(d),repeat=n))
        def elems(A):
            zero=(0,)*n
            out={zero}
            for row in A:
                out={tuple((a+r*b)%d for a,b in zip(x,row))
                     for r in range(d) for x in out}
            return out
        for _ in range(7):
            a=tuple(rng.choice(points) for _ in range(2))
            b=tuple(rng.choice(points) for _ in range(2))
            assert elems(orth(a,n,d))=={x for x in points if subset([x],a,d)}
            assert elems(intersect(a,b,n,d))==elems(a)&elems(b)
    print("42 finite module tests by point enumeration")

def tests():
    if not __debug__:
        raise SystemExit("leave assertions on")
    examples()
    finite_test()
    grid()
    for mat in (((1,0),(0,-1)),((1,2),(2,1)),((0,1),(1,1)),
                ((1,1),(0,1)),((1,Q(1,3)),(Q(1,3),1))):
        try:
            analyzed(mat,2)
        except ValueError:
            continue
        raise AssertionError(mat)
    print("PASS fixed witness tests")

if __name__=="__main__":
    tests()
