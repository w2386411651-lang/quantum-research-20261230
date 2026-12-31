"""Prove the least exception to the simple ceiling in eleven blocks."""
from fractions import Fraction as Q
from verify_capacity_eleven import K,CENTER,SCALE,N_BLOCK,EXTRA,U,box,I,AD,certify
from verify_wide_hessian import seed

def data(Z,mu,e,v):
    p=1-2*(1+e)/K
    r=4*e*(1-e)/K
    F=G=H=0
    terms=[]
    for t,count in [(1-2*(e+v),1),(2*v-1,1),(1,K-2)]:
        m=Q(count,K)
        h=1-t*t
        D=Z*(Z+1-mu)-mu*h
        F+=m*(Z+1-mu-h)/D
        G+=m*(Z+1-mu+mu*h)/D
        H+=m*t*(Z+1-mu)/D
        terms.append((m,t,h,D))
    g=H/(G+Q(1,K))
    phi=F-H*g
    n1=n2=0
    for m,t,h,D in terms:
        b=p*((Z-mu+t*t-g*t*(Z+1-mu))/D)/phi-p
        c=p*((t-g*(Z+1))/D)/phi
        n1+=m*b*b
        n2+=m*h*c*c
    return p*p/phi-Z-1+mu*r,n1-(1-p*p-r),n2-r

def small(n,d,v,Z,mu):
    e=Q(d,n)
    r=4*e*(1-e)/K
    p=1-2*(1+e)/K
    j=int(n*v)
    w=n*v-j
    if d+2*(j+1)>n:
        assert j==0
        w=0
    a=data(Z,mu,e,Q(j,n))
    b=data(Z,mu,e,Q(j+1,n)) if w else a
    s,g,h=[(1-w)*x+w*y for x,y in zip(a,b)]
    assert 0<=d<=n and d+2*j<=n
    assert 1-p*p-r+g>0 and r+h>0
    val=s+15*(g*g/(1-p*p-r)+(h*h/r if r else 0))
    return val,s,g,h


def d2(a):
    Z,mu,_,e,x=a
    v=e*x
    # nested interval differentiation, two variables e,v 
    def constant(z):
        return AD(AD(z,[box(0)]*2),[AD(box(0),[box(0)]*2)]*2)
    step=U//512+1
    E=e+I(0,step)
    V=v+I(-step,step)
    X=[AD(t,[AD(u,[box(0)]*2) for u in t.d]) for t in seed([E,V])]
    f,g,h=data(constant(Z),constant(mu),*X)
    p=1-2*(1+E)/K
    r=4*E*(1-E)/K
    assert (1-p*p-r-Q(3,10)).lo>0 and (r-Q(1,40)).lo>0
    assert (E+2*V).hi<U
    assert (f.v.d[0]+Q(306,100)).hi<0
    assert (f.d[1].d[1]-Q(65,100)).hi<0
    for j,dx,dv in [(g,Q(64,100),Q(264,100)),(h,Q(25,1000),Q(376,100))]:
        assert j.v.d[0].absmax()<dx*U
        assert j.d[1].d[1].absmax()<dv*U
    assert 2*(50*Q(64,100)**2+600*Q(25,1000)**2)<42
    assert 2*(50*Q(33,100)**2+600*Q(47,100)**2)<277
    B=Q(306,100)-Q(42,512)
    C=Q(65,800)+Q(277,512**2)
    assert Q(3,100)*B>C
    print('PASS: scaled gap >= 0.03 suffices for n >= 512')

def check_short(a):
    e=a[3]
    Z,mu,_,z,x=[Q(v,SCALE).limit_denominator(10**10) for v in CENTER]
    v=z*x
    assert 0<v<Q(1,512) and Q(16,5)<Z<Q(17,5) and Q(28,25)<mu<Q(117,100)
    worst,bad=None,None
    for n in range(1,512):
        d=(e*n).lo//U+1
        assert (e*n).hi<d*U and (e*n).lo>(d-1)*U
        if n<=3:
            rho=1+Q(d,n)
            p=1-2*rho/K
            t=2*p*p-1
            b=1-4*(rho-1)*(2-rho)/(K*(1-p*p))
            assert t<=0 or 10*t*t<b*(1-t*t)
        else:
            assert d<n
            ans=small(n,d,v,Z,mu)[0]
            assert ans<0
            if worst is None or ans>worst:worst,bad=ans,n
    assert bad==213 and worst<-Q(34,10**8)
    print('PASS: 1..511, largest corrected bound on 4..511 at',bad)


def check_long(a):
    # Exact rational center. Endpoints of a[3] enclose the true value.
    z=Q(CENTER[3],SCALE)
    assert (a[3]-z).absmax()*N_BLOCK**2 < U//10**10
    p,u,q,v=0,1,1,0
    h=1/z
    near=[]
    count=0
    while q<N_BLOCK:
        H=q*(p-q*z)
        if -Q(1,10000)<H<Q(31,1000):
            near.append((p,q))
            assert H>Q(23,1000)
        t=h//1
        h=1/(h-t)
        p,u=t*p+u,p
        q,v=t*q+v,q
        assert abs(p*v-q*u)==1 and q>v
        assert (p-q*z)*(u-v*z)<0
        count+=1
    assert count==81 and q==N_BLOCK and p==EXTRA
    assert near==[(17,213)]
    print('PASS: 81 adjacent fractions cover every denominator below',N_BLOCK)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions enabled')
    from verify_capacity_eleven import check_lower,check_upper
    a=certify()
    d2(a)
    check_short(a)
    check_long(a)
    check_upper(*check_lower(a))
    print('PASS: least ceiling exception is',N_BLOCK)
