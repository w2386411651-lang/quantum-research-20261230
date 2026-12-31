"""Exact elimination, value-polynomial degrees, and the first nonradical size."""
from abstain_decide import Q,Poly,X,norm,piece,tests,knots,transition,route
from math import gcd,lcm
def primitive(q):
    d=lcm(*(a.denominator for a in q))
    p=[int(a*d) for a in q]
    g=gcd(*p)
    return [a//g for a in p]

def relation(f,num,den):
    # linear dependence among reduced powers with a common denominator
    n=len(f)-1
    base={}
    def mod(q):return q.divrem(f)[1]
    pp=Poly(1)
    for j in range(n+1):
        v=pp
        for _ in range(n-j):v=mod(v*den)
        x=Poly([0]*j+[1])
        while v and len(v) in base:
            r,s=base[len(v)]
            t=v[-1]/r[-1]
            v,x=v-r*t,x-s*t
        if not v:
            assert j==n and x[-1]==1
            return primitive(x)
        base[len(v)]=v,x
        pp=mod(pp*num)

def eliminate(case):
    K,b,T,R,lo=case
    x=(lo+1)/2
    W,zero,refusal,_=tests(K,b,T,R,Q(0),x)
    u,v,w,z,_=piece(K,b,T,x)
    equation=zero if R==1 else refusal
    F=norm(equation,W).monic()
    A,B=equation
    P=A*u-B*v
    S=A*w-B*z
    Y=X*P-S
    if R==1:num,den=P*P-S*S,A*A
    else:num,den=Y*Y*(K-1),A*A*K
    assert F.gcd(den)==Poly(1)
    return primitive(F),relation(F,num,den)
cases=[(3,9,3,Q(1,100),Q(7372,11339)),(4,11,4,Q(1),Q(1587,3011))]
# Coefficients are in ascending order, and all stated factors are monic.
facts=[{17:(1,[[14,1],[11,3,11,12,1,5,0,1]]),
        31:(5,[[4,1],[4,21,1],[5,17,30,1,11,1]]),
        37:(1,[[7,14,1,10,6,18,22,14,1]])},
       {19:(1,[[10,14,9,5,1]])}]

def check_factors(Y,q,record):
    from math import isqrt
    assert all(q%i for i in range(2,isqrt(q)+1))
    scale,fs=record
    assert len({tuple(f) for f in fs})==len(fs)
    def trim(a):
        a=[i%q for i in a]
        while a and not a[-1]:a.pop()
        return a
    def sub(a,b):
        c=list(a)+[0]*max(0,len(b)-len(a))
        for i,y in enumerate(b):c[i]-=y
        return trim(c)
    def mul(a,b):
        c=[0]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b):c[i+j]+=x*y
        return trim(c)
    def rem(a,b):
        assert b
        while len(a)>=len(b):
            v=a[-1]*pow(b[-1],-1,q)
            a=sub(a,[0]*(len(a)-len(b))+[v*x for x in b])
        return a
    prod=[scale]
    for f in fs:
        assert len(f)>=2 and f[-1]==1
        prod=mul(prod,f)
        d=len(f)-1
        x=[0,1]
        a=x
        for _ in range(d//2):
            v=[1]
            for _ in range(q):v=rem(mul(v,a),f)
            a=v
            g,h=f,sub(a,x)
            while h:g,h=h,rem(g,h)
            assert len(g)==1
    assert prod==trim(Y) and len(prod)==len(Y)

def direct(F,Y):
    # Alternative expressions in the manuscript's 27-address example.
    D=3686+2944*X+5819*X*X
    a,b,q=4232,1843+736*X,6075
    A=100*(1-X*X)*(a*a*D+3686*b*b)-q*q*D
    B=200*(1-X*X)*a*b*D
    w,r=(B*B).divrem(D)
    assert not r and primitive(A*A-3686*w)==F
    P=2*(a*B-b*A)
    S=1472*B+(1472+5819*X)*A
    U=X*P-S
    assert relation(Poly(F).monic(),U*U*2,B*B*(3*4*q*q))==Y
    for t in (Q(97,100),Q(98,100),Q(1)):
        d=3686/D(t)
        f=route(3,9,3,t)
        for h,v,u in [(f.p,Q(a,q),-b(t)/q),
                      (f.s,Q(1472,2*q),(1472+5819*t)/(2*q)),
                      (f.kappa,Q(-1679,200),27*(73+46*t)/200)]:
            assert h.a==v and h.b*u>0 and h.b*h.b*h.d==u*u*d
    print('Alternate three-step coefficients and value polynomial PASS.')

def check_scales():
    from exact import query_count,full_depth
    assert full_depth(20)==3 and full_depth(26)==4
    small=[(a,b) for a in range(3,14) for b in range(2,9) if 21<=a*b<=26]
    late=[]
    for K,b in small:
        if query_count(K,b)<=3:continue
        late.append((K,b))
        assert transition(K,b,3,0,Q(0))[1]>0
        assert transition(K,b,3,0,Q(1))[1]>0
    assert late==[(5,5),(6,4),(7,3),(8,3),(11,2),(12,2),(13,2)]
    print("Ranges up to N=26 and arbitrary rational refusal covered.")

def main():
    from abstain import show,minimize,zero_error
    from exact import query_count
    for i,c in enumerate(cases):
        K,b,T,R,lo=c
        assert query_count(K,b)==T+1
        assert knots(K,b,T)[-2]==lo
        t=(lo+1)/2
        f=route(K,b,T,t)
        assert f.kappa is not None and f.local_steps==1
        low,high=(Q(97,100),Q(98,100)) if i==0 else (Q(95,100),Q(96,100))
        assert lo<low<high<1
        for t,expected in [(low,-1),(high,1)]:
            f=route(K,b,T,t)
            a=(t*f.p-f.s).sign()
            d=(R-(1-t*t)*f.p*f.p).sign()
            assert (a,d)==((1,expected) if i==0 else (expected,1))
        F,Y=eliminate(c)
        if not i:direct(F,Y)
        print('K b T',K,b,T)
        print('Parameter polynomial, ascending',F)
        print('Value polynomial, ascending',Y)
        for q,record in facts[i].items():
            check_factors(Y,q,record)
            print('mod',q,'factor degrees',[len(x)-1 for x in record[1]])
        v=minimize(K,b,T,R,85)[:2] if i==0 else zero_error(K,b,T,85)
        print('Value',show(v,20))
        n=10**20
        j=3320991714439648 if i==0 else 1679109381458440297
        assert Q(j,n)<v[0]<=v[1]<Q(j+1,n)
    check_scales()
    print('PASS: degree eight, degree four, factorization types, small sizes.')

if __name__=='__main__':main()
