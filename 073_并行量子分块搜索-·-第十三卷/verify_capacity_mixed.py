"""K=19, 27, 42: exact two-round mixed roots and a uniform grid maximum.

Python 3.9+ with adjacent verify_wide.py. Run with assertions enabled:
    python -B verify_capacity_mixed.py
Each row of DATA is (floor(c), [Z, mu, nu, f, weight]) with the five
integers in the list scaled by 10^100. The weight is a normalized mass.
"""
from fractions import Fraction as Q
from math import comb
from verify_wide import box, I, U, AD, inverse, dot

DATA = {
    42: (5, [
        64497665923933514085126964458582648929130778563581590050356744242494716333031872590846676503889512130,
        12412205256123812663877871162888960446794476583767778391973314942880588665134445595666457324500945777,
        129068144356601109839009506266181253016944593555287072876008014269241850317826142587783171332446399791,
        517951868608761779854268517972224306444446363296310632702200651565725474484904687396853915501995283,
        9457804020218859188516061193543879787178129320209131893402221619759814746389463790280896298946610,
    ]),
    27: (3, [
        51344275247694318206935619939394693052144118905582958671320818587023308730782695605557821670056195377,
        11641962575114402031615579261654068549141507008581001296777688814907836479179958479410440707506312187,
        102878833125569383728021897658364617844676178600801213212587628526107310682685603241762606290855521811,
        870977375976998958218306427583988467056165535551189292307994443312256064834335568242137942637730627,
        10923341536146017720705538003340648893360954235949188780647590454885241704985971726830218810184687,
    ]),
    19: (2, [
        43037611493092019780751620483963244534646377054961874071426762608884703883061903247781043929500086703,
        11710260075425639057374698539247497326093111933045117935591261029267625190455594180288474749036304553,
        86278932959199306219771934462074283234700424934051108623747196787830285949228673405299036020536234883,
        616115907612898542261517390575550628276090977542187878828516049654914841902301064433621228720595641,
        32691475294028422371315340146742107805364314630609984197455685048304498932052857054689551527785975,
    ]),
}
SCALE=10**100
RADIUS=U//10**95
N_MIN=10**15
LAM=Q(1,10**5)


def floor_string(x,places):
    """Decimal lower bound for any nonnegative interval."""
    assert x.lo>=0
    s=str(x.lo//(U//10**places)).zfill(places+1)
    return s[:-places]+'.'+s[-places:]


def digits(x,places=40):
    unit=U//10**places
    assert x.lo//unit==x.hi//unit
    return floor_string(x,places)


def sector(K,Z,mu,nu,parts,full=True):
    """parts contains pairs (multiplicity, fraction of block)."""
    assert sum(c for c,_ in parts)==K
    F=G=H=0
    terms=[]
    for count,f in parts:
        t=1-2*f
        d=1-t*t
        det=Z*(Z+1-mu)-mu*d
        F+=count*(Z+1-mu-d)/det
        G+=count*(Z+1-mu+mu*d)/det
        H+=count*t*(Z+1-mu)/det
        terms.append((count,t,d,det))
    g=H/(G+1)
    slack=1-nu*(F-H*g)/K
    if not full:
        return slack
    A=B=C=S=Y=0
    for count,t,d,det in terms:
        a=(Z-mu+t*t-g*t*(Z+1-mu))/det
        b=(t-g*(Z+1))/det
        l=t*a+d*b
        A+=count*a
        B+=count*a*a
        C+=count*d*b*b
        S+=count*l
        Y+=count*l*l
    N=B+C
    return slack,[A*A/(K*N),C/N,S*S/(K*N),(Y-S*S/K)/N],g

def equations(K,vals,details=False):
    L=DATA[K][0]
    Z,mu,nu,f,w=vals
    E,x,g=sector(K,Z,mu,nu,[(L,1),(1,f),(K-L-1,0)])
    F,y,l=sector(K,Z,mu,nu,[(L+1,(L+f)/(L+1)),(K-L-1,0)])
    p=1-2*(L+f)/K
    r=4*f*(1-f)/K
    u,v,s,b=[i+w*(j-i) for i,j in zip(x,y)]
    if details:
        return p,r,g,l,x,y
    return [E,F,u-p*p,v-r,b-(K-1)*s]


def jac(K,vals):
    X=[AD(t,[box(int(j==i)) for j in range(5)]) for i,t in enumerate(vals)]
    return [t.d for t in equations(K,X)]


def isolate(K):
    L,center=DATA[K]
    assert U==10**110 and SCALE==10**100
    u=[box(Q(x,SCALE)) for x in center]
    X=[v+I(-RADIUS,RADIUS) for v in u]
    J=jac(K,X)
    M=inverse(J)
    err=equations(K,u)
    for i,row in enumerate(M):
        assert 100*dot(row,err).absmax()<RADIUS
        assert 100*sum((int(i==j)-dot(row,col)).absmax()
                       for j,col in enumerate(zip(*J)))<U
    Z,mu,nu,f,w=X
    p,r,g,l,x,y=equations(K,X,True)
    assert (100*f-5).lo>0 and (9-100*f).lo>0
    assert (10000*w-9).lo>0 and (34-10000*w).lo>0
    assert (nu*p-mu-5).lo>0 and (Z-mu-3).lo>0
    assert nu.lo>0 and mu.lo>0 and r.lo>0
    assert (1-p*p-r).lo>0
    for u,v,s,b in [x,y]:
        assert min(i.lo for i in [u,v,s,b,1-u-v,1-s-b])>0
    assert (r-x[1]).lo>0 and (y[1]-r).lo>0
    end=nu*p*p+mu*r-Z-1
    # Exact cancellation follows from the two kernel equations.
    assert end.lo<=0<=end.hi
    return X


def bounds(K,L,Z,mu,f):
    a=(Z-mu)*(Z+1)
    D=Z+1-mu
    p=1-2*(L+f)/K
    B=4*mu*(L+f)/(K*a)
    lo=(p-B)/(1+Z/K+(Z+1)*B)
    hi=(p+B)/(1+Z/K)
    def absQ(g):return (Z-mu-mu*(Z+1)*g*g).absmax()
    q=max(absQ(lo),absQ(hi));q=I(q,q)
    m=96*D*mu*(lo*(a*a-6*a*mu)-2*q*a)/((a+mu)*(a+mu)*(a+mu)*(a+mu))
    assert mu.lo>0 and (Z-mu).lo>0 and (a-6*mu).lo>0
    assert 0<lo.lo<=lo.hi<hi.lo<=hi.hi<U
    q1=max(absQ(lo),absQ(box(1)))
    h1=4*D*(lo*(a-mu)-I(q1,q1))/((a+mu)*(a+mu))
    assert (h1-6*LAM).lo>0 and (m-120*LAM-Q(15,100)).lo>0
    return lo,hi,m



class Poly:
    """Power basis in s, with outward-rounded interval coefficients."""
    def __init__(self,v):
        self.c=v if isinstance(v,list) else [v]
    def __add__(self,u):
        if not isinstance(u,Poly):u=Poly(u)
        a=self.c[:]
        a.extend([0]*(len(u.c)-len(a)))
        for j,c in enumerate(u.c):
            a[j]=a[j]+c
        return Poly(a)
    __radd__=__add__
    def __neg__(self):
        return Poly([-x for x in self.c])
    def __sub__(self,u):
        return self+(-u)
    def __rsub__(self,u):
        return -self+u
    def __mul__(self,u):
        if not isinstance(u,Poly):u=Poly(u)
        a=[0]*(len(self.c)+len(u.c)-1)
        for j,c in enumerate(self.c):
            for k,d in enumerate(u.c):
                a[j+k]=a[j+k]+c*d
        return Poly(a)
    __rmul__=__mul__

    def bern(self,N=14):
        assert len(self.c)<=N+1
        return [sum(a*Q(comb(k,i),comb(N,i)) for i,a in enumerate(self.c[:k+1]))
                for k in range(N+1)]

def profile(K,L,Z,mu,f,m,phiE,phiF,lam=LAM):
    a=(Z-mu)*(Z+1)
    D=Z+1-mu
    rho=L+f
    q=rho/(L+1)
    start=f if m==L else box(0)
    step=rho/(m+1)-start
    x=Poly([start,step])
    y=Poly([(rho-start)/m,-step/m])
    def block(z):
        t=1-z*2
        t2=t*t
        return t2*mu+a,[t2+(Z-mu), -t2*mu+(Z+1),t*D]
    def psi(z):
        return z*(1-z)*(z-f)*(z-f)*(z-q)*(z-q)
    dx,a1=block(x)
    dy,a2=block(y)
    T=dx*dy
    f0,g,h=[b*dy+c*dx*m+T*((K-m-1)/Z) for b,c in zip(a1,a2)]
    den=T*(g+T)
    num=f0*(g+T)-h*h
    bound=Poly(phiF)
    if m==L:
        bound=bound+Poly([1,-2,1])*(phiE-phiF)
    rem=(bound*K-(psi(x)+psi(y)*m)*lam)*den-num
    return rem.bern()

def global_bounds(K,Z,mu,f):
    L=DATA[K][0]
    lo,hi,m3=bounds(K,L,Z,mu,f)
    q=(L+f)/(L+1)
    phiE=1-sector(K,Z,mu,1,[(L,1),(1,f),(K-L-1,0)],False)
    phiF=1-sector(K,Z,mu,1,[(L+1,q),(K-L-1,0)],False)
    count=0
    smallest=None
    for m in range(L,K):
        b=profile(K,L,Z,mu,f,m,phiE,phiF)
        # The excluded coefficients vanish identically by the two endpoint
        # identities and zero derivative at the balanced endpoint m=L,s=1.
        zero={0,13,14} if m==L else {0} if m==L+1 else set()
        assert len(b)==15
        for j,v in enumerate(b):
            if j in zero:
                assert v.lo<=0<=v.hi
            else:
                count+=1
                assert v.lo>100*U,(K,m,j)
                if smallest is None or smallest.lo>v.lo:
                    smallest=v
    assert count==15*(K-L)-4
    assert 100*smallest.lo>{19:13521,27:68076,42:476644}[K]*U
    return I(lo.lo,hi.hi),m3,count,smallest


def certify(K,verbose=False):
    """Enclose [Z, mu, nu, f, F mass] and prove the continuous global result."""
    X=isolate(K)
    Z,mu,nu,f,w=X
    L=DATA[K][0]
    global_bounds(K,Z,mu,f)
    if verbose:
        print("K =",K,"L =",L)
        p,r,g,l,x,y=equations(K,X,True)
        for key,t in zip(("Z","mu","nu","c","F mass","R_E","r","R_F"),
                         [Z,mu,nu,L+f,w,x[1],r,y[1]]):
            print(key,digits(t,50))
    return X


def curvature(K,Z,mu,g,x):
    t=1-2*x
    A=(Z-mu)*(Z+1)
    L=Z+1-mu
    q=Z-mu-mu*(Z+1)*g*g
    D=A+mu*t*t
    return -4*L*(2*g*mu*t*(3*A-mu*t*t)+q*(A-3*mu*t*t))/(K*D*D*D)

def grid(K,verbose=False):
    """Verify grid maximization for nearby Z, mu, f and n>=10^15."""
    X=certify(K,verbose)
    L=DATA[K][0]
    Z,mu,f=[X[i]+I(-U//10**12,U//10**12) for i in (0,1,3)]
    g,m3,count,smallest=global_bounds(K,Z,mu,f)
    rho=L+f
    q=rho/(L+1)
    assert (100*f-5).lo>0 and (9-100*f).lo>0
    assert (100*q-68).lo>0 and (85-100*q).lo>0
    width=U//10**8
    C=curvature(K,Z,mu,g,q+I(-width,width))
    assert (C-Q(3,10000)).lo>0 and (Q(5,1000)-C).lo>0

    n=N_MIN
    assert 2<=L<=5 and K<=42
    assert (L+1)*Q(5,4000)<Q(1,100)
    assert 42000*LAM>=Q(K,100)
    assert 42000*10**12<n*n
    assert 42000*10**10<n
    assert 42000*10**8<(3*10**6)**2
    assert 3*10**6*10**8<n and K*3*10**6*1000<n
    best=U
    for u in range(L+1):
        for v in range(K+1-u):
            for w in range(K+1-u-v):
                if (u,v,w) in ((L,1,0),(0,0,L+1)):
                    continue
                residual=u+v*f+w*q-rho
                best=min(best,max(residual.lo,-residual.hi))
    assert 1000*best>2*U
    if verbose:
        print("PASS: profiles",K-L,"positive Bernstein coefficients",count)
        print("strict coefficient floor",floor_string(smallest,4))
        print("lower bound on -h'''",floor_string(m3,6))
        print("mismatch lower bound",floor_string(I(best,best),6))
        print("PASS: two grid candidates for all n >=",N_MIN)
    return Z,mu,f


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    for k in (19,27,42):
        grid(k,True)
