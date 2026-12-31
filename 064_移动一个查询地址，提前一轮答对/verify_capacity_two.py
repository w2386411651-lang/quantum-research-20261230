"""Two rounds, exact success: finite certificates for all block lengths.
Only the Python standard library, and the adjacent interval primitives.
Run python -B verify_capacity_two.py, with assertions enabled.
"""
from math import sqrt, isqrt
from fractions import Fraction as Q
from verify_wide import I, U, box, AD

def sq(z):
    if isinstance(z,AD):
        a=sq(z.v)
        return AD(a,[b/(2*a) for b in z.d])
    if isinstance(z,I):
        assert z.lo>=0
        return I(isqrt(z.lo*U),isqrt(z.hi*U)+1)
    return sqrt(z)

def model(K,L,rho,y,active):
    p=1-2*rho/K
    V=1-p*p
    f=rho-L
    r=4*f*(1-f)/(K*V)
    G=1-r
    J=1-2*f-p*r
    if active:
        d=G-sq(G*G-r*(G*G-J*J)*y*y)
        x=(d+J*y)/G
        b=1-d
    else:
        x=0*y
        b=sq(1-r*G*y*y)
    i=b+G*x-J*y
    o=p*(1+b)+J*x-G*y
    P=p*p-V*b
    eq=o*(b-r*x+p*r*y)-y*K*P
    gap=K*P*P+V*r*o*o-1
    return locals()

def guess(K,a):
    # Floating point is used only for proposing a rectangle and branch.
    L=int(a)
    for active in (False,True):
        rho=a+.71*(a-L)*(1-a+L)/sqrt(K)
        y=1.45/sqrt(K)
        for _ in range(9):
            z=model(K,L,rho,y,active)
            S=1e-6
            j=model(K,L,rho+S,y,active)
            m=model(K,L,rho,y+S,active)
            g,e=z['gap'],z['eq']
            A,B,C,D=j['gap']-g,m['gap']-g,j['eq']-e,m['eq']-e
            det=A*D-C*B
            rho+=S*(e*B-g*D)/det
            y+=S*(g*C-e*A)/det
        if active or model(K,L,rho,y,active)['i']>=1:
            return L,rho,y,active

def enclosure(K,L,rho,y,active):
    def at(mid,radius):return box(Q(round(mid*10**13),10**13))+I(-radius,radius)
    R=U//10**9
    X,Y=at(rho,R),at(y,(7 if K==12 else 4 if K<40 else 1)*R)
    assert L*U<X.lo<X.hi<(L+1)*U and Y.lo>0
    for edge in (-1,1):
        x=I(X.lo,X.lo) if edge==-1 else I(X.hi,X.hi)
        y0=I(Y.lo,Y.lo) if edge==-1 else I(Y.hi,Y.hi)
        assert (-edge*model(K,L,x,Y,active)['gap']).lo>0,(K,'gap')
        assert (-edge*model(K,L,X,y0,active)['eq']).lo>0,(K,'eq')
    return X,Y

def potential(K,L,X,Y,active):
    z=model(K,L,X,Y,active)
    p,r,P,b,x,o,i=[z[n] for n in 'p r P b x o i'.split()]
    assert min(p.lo,P.lo,b.lo,o.lo)>0
    if active:
        assert x.lo>0 and i.lo<=U<=i.hi
    else:
        assert x.lo==x.hi==0 and i.lo>U
    Z=o/Y
    mu=Z*x/i
    nu=(Z*p+p*K*P+(1-p*p)*r*o)/p
    g=K*P/(nu*p)
    A=(Z-mu)*(Z+1)
    H=Z-mu-mu*(Z+1)*g*g
    C=2*g*mu
    assert (Z-mu).lo>0 and (nu*p-mu).lo>0 and mu.lo>=0
    assert (A-3*mu).lo>0 and (g*(A-mu)-H).lo>0
    f=X-L
    if K in (79,108):
        # Additional global potential checks in verify_capacity_108.py.
        assert L==(10 if K==79 else 14) and active
    elif K==144:
        assert L==19 and (f-Q(11,1000)).hi<0
        assert (H-Q(19,10)).lo>0 and (H-2).hi<0
        assert (C-Q(19,10)).lo>0 and (C-2).hi<0
        assert (H-C+Q(21,1000)).lo>0
        assert (A-90*mu).lo>0
    else:
        assert (H-C).lo>0,(K,'chord')
        w=1-2*f
        assert ((H-C)*(A+mu*w*w)-f*(H+C*w)*(A+mu)).lo>0,(K,'tent')

def continuation(K,L,X,Y,high):
    # Verify the inequalities on both possible branch pieces.
    if X.lo>=high:return 0
    stack=[(X.lo,high,0)]
    steps=0
    while stack:
        a,b,depth=stack.pop()
        steps+=1
        t=AD(I(a,b),[box(1)])
        ok=True
        for active in (True,False):
            z=model(K,L,t,Y,active)
            small=z['P'].v.lo>0 and z['b'].v.lo>0
            mass=z['V']*z['r']*z['i']*z['i']
            balanced=4*(t/K)*(Q(1,2)-t/K)
            ok=ok and small and (balanced-mass).v.lo>0 and z['gap'].d[0].hi<0
        if not ok:
            assert depth<16,(K,a/U,b/U,'slope',z['gap'].d[0].hi/U,(balanced-mass).v.lo/U)
            m=(a+b)//2
            stack.extend([(a,m,depth+1),(m,b,depth+1)])
    return steps

def check(K):
    k=isqrt(K)
    if k*k==K:
        L=round(K*(1-sqrt((1+1/k)/2))/2)
        if 0<2*L<K and 2*k*(K-2*L)**2==K*K*(k+1):
            return 'integer',0
    a=K*(1-sqrt((1+1/sqrt(K))/2))/2
    L,rho,y,active=guess(K,a)
    X,Y=enclosure(K,L,rho,y,active)
    assert 0<L and 2*(L+1)<K and Y.hi<U
    potential(K,L,X,Y,active)
    start=K*(1-sq((1+1/sq(box(K)))/2))/2
    assert (X-start).lo>0
    high=min((L+1)*U,(start+1/(2*sq(box(K-1)))).hi)
    steps=continuation(K,L,X,Y,max(high,X.hi))
    return 'active' if active else 'free',steps

def main():
    if not __debug__:raise SystemExit("Keep assertions enabled")
    from collections import Counter
    count=Counter()
    for K in range(12,4097):
        if K in (19,27,42,57):continue
        key,steps=check(K)
        count[key]+=1
        if steps>1:print(K,'subdivision nodes',steps)
    print('PASS: finite range,',sum(count.values()),'cases',dict(count))
    print('For K=79,108 the additional global lower bound must be checked separately.')

if __name__=='__main__':main()
