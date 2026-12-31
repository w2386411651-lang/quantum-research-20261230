"""Exact examples and arithmetic checks for capacity-terminal-one.md.

Run python -B verify_terminal_one.py. Only the Python standard library.
No numerical equality tests on floating-point values.
"""
from fractions import Fraction as Q
from math import isqrt


def sign(a):
    return (a>0)-(a<0)


def surd(a,b,d):
    """Sign of a+b*sqrt(d) for rational d>=0."""
    assert d>=0
    if not d or not b:
        return sign(a)
    if not a or sign(a)==sign(b):
        return sign(b)
    return sign(a)*sign(a*a-b*b*d)


def gate(L,f):
    S=L+f*f
    return surd(4*(L+f)*f*f-S,4*(L*(2*f-1)+f*f),S)


def parts(L,f):
    rho=L+f
    S=L+f*f
    tau=f*(1-f)/S
    D=(1-2*f)**2+4*f*f*tau
    cut=(1-4*f*f*(1+tau))/D
    return rho,S,tau,D,cut,4*rho*(1+f*f/S),8*rho*f/S,1+4*rho


def z1cmp(L,f,x):
    """Compare z_1=sqrt(R*/r_-) with nonnegative x."""
    assert x>=0 and 0<f<1
    rho,S,tau,D,cut,a,b,c=parts(L,f)
    return surd(a-c*x*x,b-4*x*x,S)


def mode(m,n,continuous=False):
    """Classify the limiting free-last-step condition; rho=m/n."""
    if type(m)!=int or type(n)!=int or min(m,n)<=0:
        raise ValueError("positive integers required")
    L,r=divmod(m,n)
    f=Q(r,n)
    if r==0:
        return "integer"
    if L==0:
        if 8*m<n:
            return "below"
        if not continuous and (4*m-n)**2<n+8*m:
            return "above"
        return "one"
    if gate(L,f)>=0:
        return "one"
    if L*(2*f-1)+f*f<=0:
        return "strict"
    return "finite"


def upper_steps(m,n):
    """Sufficient length from the squared-deficit estimate, not always minimal."""
    key=mode(m,n)
    if key in ("integer","one"):
        return 1
    if key!="finite":
        return None
    L,r=divmod(m,n)
    f=Q(r,n)
    cut=parts(L,f)[4]
    if cut<=0 or z1cmp(L,f,cut)>=0:
        return 2
    assert z1cmp(L,f,Q(1,2))>0
    lo,hi=Q(1,2),Q(1)
    for _ in range(32):
        mid=(lo+hi)/2
        if z1cmp(L,f,mid)>=0:
            lo=mid
        else:
            hi=mid
    count=2
    bound=1-lo
    while bound>1-cut:
        count+=1
        bound*=bound
    return count


def bracket(L,digits=14):
    """Floor(eta*10^digits) and floor(xi*10^digits)."""
    N=10**digits
    a=isqrt(L*(L+1)*N*N)-L*N
    lo,hi=0,N//2
    while hi-lo>1:
        mid=(lo+hi)//2
        if gate(L,Q(mid,N))<0:
            lo=mid
        else:
            hi=mid
    assert gate(L,Q(lo,N))<0<gate(L,Q(hi,N))
    assert (a+L*N)**2<L*(L+1)*N*N<(a+1+L*N)**2
    return str(a).zfill(digits),str(lo).zfill(digits)


def checks():
    assert gate(1,Q(17,40))<0<gate(1,Q(18,40))
    assert Q(25,144)>Q(16*3+10,3*128)
    for L in range(1,1001):
        r=4*L+1
        u=Q(1,2)-Q(3,8*r)
        v=Q(1,2)-Q(4,8*r)
        assert L*(2*v-1)+v*v<0
        assert L*(2*u-1)+u*u==Q((2*r-3)**2,64*r*r)
        assert 4*(L+u)*u*u-L-u*u==Q(-16*r**3-30*r*r+72*r-27,128*r**3)
        assert gate(L,u)==(1 if L>=2 else -1)
    count=0
    kinds={}
    for L in (1,2,3,10,100):
        a,b=bracket(L)
        print(f"L={L}: eta=0.{a}... xi=0.{b}...")
        for n in range(2,50):
            for r in range(1,n):
                f=Q(r,n)
                m=L*n+r
                rho,S,tau,D,cut,a,b,c=parts(L,f)
                g=gate(L,f)
                assert g==z1cmp(L,f,Q(1)) and g!=0
                assert cut!=1
                assert sign(1-cut)==sign(L*(2*f-1)+f*f)
                # 4*w^2*(1+f/sqrt(S))^2/J^2 < 1/2
                assert surd(8*f*(1-f)*(1+f*f/S)-c,16*f*f*(1-f)/S-4,S)<0
                key=mode(m,n)
                kinds[key]=kinds.get(key,0)+1
                if key=="finite":
                    assert 0<f<Q(1,2) and D<4*f
                    assert upper_steps(m,n)>=2
                for z in (Q(0),Q(1,3),Q(4,5),Q(1)):
                    diff=4*f*f*(1+tau*(1-z*z))-(1-(1-2*f)*z)**2
                    assert diff==(1-z)*D*(z-cut)
                count+=1
    print("PASS: wide fractions",count,kinds)
    for n in range(2,150):
        for m in range(1,n):
            f=Q(m,n)
            R=16*f*(1-f)/(1+8*f)
            assert (1-f<=R<=1-Q(1,n))==(mode(m,n)=="one")
            assert (1-f<=R<=1)==(mode(m,n,True)=="one")
    assert mode(1,8)=="one" and mode(1,4)=="above"
    assert mode(1,9)=="below" and mode(50,10)=="integer"
    assert mode(7,5)=="strict" and mode(10,7)=="one"
    assert parts(1,Q(5,12))[4]==Q(82,87)
    assert z1cmp(1,Q(5,12),Q(82,87))>0
    for m,n in ((17,12),(99,70),(577,408),(3363,2378),(19601,13860)):
        assert m*m-2*n*n==1 and mode(m,n)=="finite"
        print(f"{m}/{n}: exact tail length <= {upper_steps(m,n)}")
    print("PASS: narrow fractions",149*148//2,"and explicit examples")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    checks()
