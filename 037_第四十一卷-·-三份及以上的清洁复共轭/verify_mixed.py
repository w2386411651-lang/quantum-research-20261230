"""Exact arithmetic tests for three unqueried groups. No numerical libraries."""
from itertools import combinations, permutations, product
from fractions import Fraction as F
from math import prod

def sign(a):
    return (-1)**sum(i>j for k,i in enumerate(a) for j in a[k+1:])

def add(v,w,weight=1):
    for i,x in w.items():
        t=v.get(i,0)+weight*x
        if t:v[i]=t
        elif i in v:del v[i]
    return v

def combine(*args):
    y={}
    for a,u in args:
        add(y,u,a)
    return y

def exterior(groups):
    out={}
    for positions in product(*(range(len(g)) for g in groups)):
        ext=tuple(g[p] for g,p in zip(groups,positions))
        rem=tuple(x for g,p in zip(groups,positions) for i,x in enumerate(g) if i!=p)
        if len(set(rem))<len(rem):continue
        add(out,{(tuple(sorted(rem)),ext):(-1)**sum(positions)*sign(rem)})
    return out

def box(groups):
    T=sorted(sum((list(g) for g in groups),[]))
    assert len(T)==len(set(T))
    out={}
    for ext in product(*groups):
        R=tuple(x for x in T if x not in ext)
        out[R,ext]=sign(R+ext)
    return out

def check_boxes(s):
    T=tuple(range(s+3))
    n=0
    for split in ((s+1,1,1),(s,2,1),(s-1,2,2)):
        for a,b,c in sorted(set(permutations(split))):
            for x in (T,T[::-1],T[2:]+T[:2]):
                groups=x[:a],x[a:a+b],x[a+b:]
                g=exterior(groups)
                y=box(groups)
                assert g==y or g=={i:-v for i,v in y.items()}
                # Relabeling commutes with the signed exterior identity, including collisions.
                for d in (2,4,8):
                    mapped=tuple(tuple(v%d for v in h) for h in groups)
                    lhs=exterior(mapped)
                    rhs={}
                    for (R,ext),v in g.items():
                        r=tuple(i%d for i in R)
                        if len(set(r))<len(r):continue
                        j=tuple(i%d for i in ext)
                        add(rhs,{(tuple(sorted(r)),j):v*sign(r)})
                    assert lhs==rhs
                n+=1
    return n
def prove(s):
    T=tuple(range(s+3))
    # Represent formal vectors and their witnesses independently.
    generators={}
    def insert(sets,scale=1):
        key=tuple(tuple(sorted(x)) for x in sets)
        sizes=sorted(map(len,key))
        if scale==s:
            assert sizes==[1,1,s+1]
        else:assert sizes in (sorted((1,2,s)),sorted((2,2,s-1)))
        assert sorted(sum(key,()))==list(T)
        generators[key]={x:scale for x in product(*key)}
        return {key:1}
    def expand(w):
        v={}
        for i,z in w.items():
            assert z.denominator&(z.denominator-1)==0
            add(v,generators[i],z)
        return v
    def col(j,k):
        return {(i,j,k):1 for i in T if i not in (j,k)}
    def diff(j,l,k,swap):
        # Derive C_j-C_l at common k. In the transposed version k is the middle slot.
        A=set(T)-{k}
        def gen(first,second,a=1):
            g=[first,second,{k}]
            if swap:g[1],g[2]=g[2],g[1]
            return insert(g,a)
        def pair(u,v):
            z={u,v}
            return combine((1,gen(A-z,z)),(-1,gen(z,A-z)))
        def skew(u):
            # C_u - R_u.
            x,y=sorted(A-{u})[:2]
            return combine((F(1,2),pair(u,x)),(F(1,2),pair(u,y)),(-F(1,2),pair(x,y)))
        def summed(u):
            # Sum over v of C_u+C_v-y_uv-y_vu minus s C_u minus (C_u-R_u)
            # equals Total-2 C_u.
            w={}
            for v in sorted(A-{u}):
                add(w,gen(A-{u,v},{u,v}))
            add(w,gen(A-{u},{u},s),-1)
            add(w,skew(u),-1)
            return w
        cert=combine((F(1,2),summed(l)),(-F(1,2),summed(j)))
        a,b=(col(k,j),col(k,l)) if swap else (col(j,k),col(l,k))
        assert expand(cert)==combine((1,a),(-1,b))
        return cert

    B={0,1}
    C={2,3}
    w=insert((set(T)-B-C,B,C))
    for k in C:
        add(w,insert((set(T)-B-{k},B,{k})),-1)
    for j in B:
        add(w,insert((set(T)-C-{j},{j},C)),-1)
    # w is the negative sum of the four column vectors.
    for j in B:
        for k in C:
            add(w,diff(j,0,k,False))
            add(w,diff(k,2,0,True))
    w=combine((-F(1,4),w))
    assert expand(w)==col(0,2)
    return len(w),max(x.denominator for x in w.values())

if __name__=="__main__":
    tests=0
    for s in range(3,23):
        tests+=check_boxes(s)
        z,b=prove(s)
        print("s=%d terms=%d max denominator=%d"%(s,z,b))
    print("PASS %d signed boxes with collisions and 20 formal witnesses"%tests)
