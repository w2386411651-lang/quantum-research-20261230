"""Rigorous upper constructions and exhaustive coverage of the four fixed ranges."""
from verify_unequal_nullparallel import decide
from verify_groups_bounds import bounds
from flint import arb as R,ctx
ctx.prec=384
P=R.pi()/2

def formula(s,D,x):
    one=R(1)
    g=(one-s).sqrt()
    c=(one-s-D).sqrt()
    u0=4*g*(1-2*s)
    u=u0-D*x
    L0=(one-8*s+8*s*s)/g
    L=((1-s*u*u)/(1-s)).sqrt()
    r=u/2-c
    X=(1/(g+c)-x*(one/2-s)+L-s*x*(u0+u)/(L+L0))/L
    F=L*L+4*(r*r-c*c)-4*r*X*L
    return F,X,u,r

def check(K,n,info=False):
    S=K*n
    s=R(1)/S
    h=s.sqrt()
    D=(K-1)*s
    beta=2*h.asin()
    T=int((P/beta).ceil().unique_fmpz())
    if T<3:return False
    lo,hi=R('0.1'),R('3.1')
    if not formula(s,D,lo)[0]<0< formula(s,D,hi)[0]:
        return False
    for _ in range(40):
        mid=(lo+hi)/2
        val=formula(s,D,mid)[0]
        if val<0:lo=mid
        else:
            assert val>0
            hi=mid
    F,X,u,r=formula(s,D,lo.union(hi))
    if not 0<u*h<1 or not -1<X<1 or not r>0:return False
    theta=(h*u).acos()
    if info:print(K,n,T,((T-2)*beta-theta).str(8),X.str(6))
    if 0<theta<(T-2)*beta:
        assert F.contains(0)
        return True
    return False
trials={(2,7):(56928,30098),(3,54):(24548,50136),(4,10):(65162,74475),
        (4,49):(38199,57700),(8,81):(0,77154),(8,613):(12605,45075)}

def rotate(K,n,T):
    S=K*n
    h=1/R(S).sqrt()
    d=(R(K-1)/S).sqrt()
    c=(1-R(K)/S).sqrt()
    t,X=trials[K,n]
    x,y,q,w=map(R,(1,0,0,0))
    for i in range(1,T+1):
        theta=R((2*i-1)*t)/(100000*S)
        a,b=theta.cos(),theta.sin()
        z=R(X)/100000 if i==T-1 else R(1)
        r=h*(a*x+b*y)+d*q*z+c*w
        x-=2*h*r*a
        y-=2*h*r*b
        q=((q*z-2*d*r)**2+(1-z*z)*q*q).sqrt()
        w=abs(w-2*c*r)
        assert (x*x+y*y+q*q+w*w).contains(1)
    gap=(K-1)*(x*x+y*y-x)-q*q
    assert x<0 and gap>0
    print(K,n,T,(-x).str(9),gap.str(9))

def main():
    if not __debug__:raise SystemExit("keep assertions enabled")
    s=R(0).union(R(1)/200)
    assert formula(s,s,R(2))[0]<0<formula(s,s,R(3))[0]
    _,X,u,r=formula(s,s,R(2).union(3))
    assert -1<X<1 and 0<u<5 and r>0 and 1-s*u*u>R("0.91")
    lower=bounds()
    unresolved=set(trials)
    for K in [2,3,4,8]:
        plain=turn=split=0
        extra=[]
        for n in range(2,5001):
            S=K*n
            T,Q=decide(1,S)
            if Q==T:
                plain+=1
            elif check(K,n):
                split+=1
            elif (K,n) in trials:
                rotate(K,n,T)
                unresolved.remove((K,n))
                turn+=1
            else:
                lower.remove((K,n,T))
                extra.append(n)
        print(K,plain,split,turn,len(extra),extra,flush=True)
    assert not unresolved and not lower
    print("PASS: four complete ranges; 19996 cases.")
if __name__=='__main__':main()
