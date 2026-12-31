"""Offline fixed-point certificates for three finite parallel-search examples.
All arithmetic is integer interval arithmetic or exact fractions. Python 3.9+.
Use python verify_wide.py (do not disable assertions).
"""
from fractions import Fraction as Q
from collections import Counter

CENTERS = [[1333736936341256286148920875478823463225101498092736246728114400917366,
    -4577790063264381223310966107549911757300353638909348511582387704879323,
    -4461163752176583667943592943842546073161371524646019391518733792225599,
    2597638793062905774203437294696931772192239678318777292759746337975015,
    -1635315338261628765380348817456585564599052593194298652617798925121256,
    -1482134819964040298347621723177580614884004681393637673050349100467711,
    4279398927444496449579138762455192968729323840301303810534290181555362],
[2599591369554357502833488774783992961902493590805544567392688211079059,
    -1644306846784720652881580870760294750485902171065290081876114014599033,
    -1443883398258379397789274416411834680798743415549784879079217889145780,
    4274654190899831684207115409697808207386379555587203170963166954090977],
[490761325176147594283838339049954744046878906356335300453253165625099,
    -890256105404774984294976136127761313929164869679587998034214259949302,
    -653269050745087634774218989793832508695739033969783423946666664830970,
    8161557053714379752989138880859733929025911267673858068146586445818971,
    62142302140510002004842882691294919625935054875724755660611296322780],
[11942348844978132995078242984120119924531083367851798730910006501628,
    -22234546984306158617598868157298896261222325806502448237862931642842,
    -16231030451595486061110300973013292710521077915082474011427197245422,
    9947682498308830593667697235200025628512576812090825867135766269725037,
    200892828053001404610659222416323987589726663141084763703894285260979]]
C = 10**70
U = 10**110
RAD = U//10**55

class I:
    """Closed interval [lo,hi] / U."""
    __slots__ = ('lo','hi')
    def __init__(self,lo,hi):
        assert type(lo) is type(hi) is int and lo<=hi
        self.lo,self.hi=lo,hi
    def __neg__(self):
        return I(-self.hi,-self.lo)
    def __add__(self,v):
        if isinstance(v,AD):return NotImplemented
        v=box(v)
        return I(self.lo+v.lo,self.hi+v.hi)
    __radd__=__add__
    def __sub__(self,v):return self+(-v)
    def __rsub__(self,v):return -self+v
    def __mul__(self,v):
        if isinstance(v,AD):return NotImplemented
        v=box(v)
        a,b,c,d=self.lo,self.hi,v.lo,v.hi
        t=(a*c,a*d,b*c,b*d)
        return I(min(t)//U,-((-max(t))//U))
    __rmul__=__mul__
    def inv(self):
        assert self.lo*self.hi>0
        return I(U*U//self.hi,-((-U*U)//self.lo))
    def __truediv__(self,v):
        if isinstance(v,AD):return NotImplemented
        return self*box(v).inv()
    def __rtruediv__(self,v):return v*self.inv()
    def absmax(self):return max(abs(self.lo),abs(self.hi))
    def midpoint(self):return Q(self.lo+self.hi,2*U)
    def digits(self,L):
        v=U//(10**L)
        assert self.lo//v == self.hi//v and self.lo>=0
        return '0.'+str(self.lo//v).zfill(L)

def box(v):
    if isinstance(v,I):return v
    assert type(v) in (int,Q)
    v=U*v
    return I(v//1,-((-v)//1))

class AD:
    """Value and simultaneous enclosures for every partial derivative."""
    __slots__=('v','d')
    def __init__(self,v,d):
        self.v,self.d=v,d
    def __neg__(self):return AD(-self.v,[-u for u in self.d])
    def __add__(self,y):
        if isinstance(y,AD):
            return AD(self.v+y.v,[a+b for a,b in zip(self.d,y.d)])
        return AD(self.v+y,self.d)
    __radd__=__add__
    def __sub__(self,y):return self+(-y)
    def __rsub__(self,y):return -self+y
    def __mul__(self,y):
        if isinstance(y,AD):
            return AD(self.v*y.v,[a*y.v+b*self.v for a,b in zip(self.d,y.d)])
        return AD(self.v*y,[a*y for a in self.d])
    __rmul__=__mul__
    def inv(self):
        v=self.v.inv()
        return AD(v,[-v*v*u for u in self.d])
    def __truediv__(self,y):
        return self*(y.inv() if isinstance(y,AD) else box(y).inv())
    def __rtruediv__(self,y):return y*self.inv()

def partitions(total,cap,count,low=1):
    if total==0:
        yield ()
    elif count:
        for j in range(low,min(cap,total)+1):
            for tail in partitions(total-j,cap,count-1,j):
                yield (j,)+tail

def pattern(K,n,E):
    ns=Counter(E);ns[0]=K-len(E)
    assert ns[0]>=0
    for j,cnt in ns.items():
        t=1-Q(2*j,n)
        yield t,1-t*t,Q(cnt,K)

def first(K,n,E):
    p=1-Q(2*sum(E),K*n)
    c=sum(d*w for t,d,w in pattern(K,n,E))
    return (p*p,1-p*p-c,c)

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def sector(K,n,E,z,mu,nu,kappa,full):
    terms=[]
    F=G=H=0
    for t,d,w in pattern(K,n,E):
        det=z*(z+1-mu)-mu*d
        F+=w*(z+1-mu-d)/det
        G+=w*(z+1-mu+mu*d)/det
        H+=w*t*(z+1-mu)/det
        terms.append((t,d,w,det))
    gamma=H/(G+1/kappa)
    slack=1-nu*(F-H*gamma)
    if not full:return slack
    a=b=c=e=f=0
    for t,d,w,det in terms:
        x=(z-mu+t*t-gamma*t*(z+1-mu))/det
        y=(t-gamma*(z+1))/det
        if isinstance(x,I) and w:
            for sig in (-1,1):
                if sig*t!=-1:
                    entry=x+y*(sig-t)
                    assert entry.lo*entry.hi>0
        q=t*x+d*y
        a+=w*x
        b+=w*x*x
        c+=w*d*y*y
        e+=w*q
        f+=w*q*q
    norm=b+c
    return slack,[a*a/norm,(b-a*a)/norm,c/norm,e*e/norm,(f-e*e)/norm]
def equations(case,X,audit=False):
    K,n,m=[(32,4,5),(32,4,5),(12,10,11),(11,13,14)][case]
    patterns=[part for i in range(m+1) for part in partitions(i,n,K)]
    assert len(patterns)==[18,18,194,500][case],len(patterns)
    rounds=2 if case==0 else 1
    k=K-1
    D=[X[3*i:3*i+3] for i in range(rounds)]
    L=X[3*rounds]
    D.append((1-L,(1-1/L)/k,0))
    E=(1,n)
    init=first(K,n,E)
    if case==1:
        p,u,r=init
        init=((2*p-1)**2,4*p*u,4*p*r)
    if audit:
        assert 0<L.lo<=L.hi<U
        if case==1:
            assert (D[0][2]-D[0][1]).lo>0
        else:
            for part in patterns:
                if part!=E:
                    assert (dot(D[0],first(K,n,part))-dot(D[0],init)).lo>0,part
    eq=[]
    cur=init
    for step in range(rounds):
        a,b,c=D[step];A,B,C2=D[step+1]
        w=C2-B
        z=(B-b)/w
        mu=(c-b)/w
        nu=(a-b)/w
        kap=(A-B)/w
        active=[E,(2,n-1)] if case>=2 else [E]
        rows=[]
        if audit:
            assert w.lo>0 and z.lo>mu.hi and mu.lo>0 and nu.lo>0 and kap.lo>0
            margins=[sector(K,n,part,z,mu,nu,kap,False).lo
                     for part in patterns if part not in active]
            assert min(margins)>U//10000
        for part in active:
            r,row=sector(K,n,part,z,mu,nu,kap,True)
            eq.append(r);rows.append(row)
        row=rows[0]
        if case>=2:
            t=X[-1]
            if audit:
                assert 0<t.lo<=t.hi<U
                assert (rows[0][2]-rows[1][2]).absmax()>0
                assert rows[0][2].hi<rows[1][2].lo or rows[1][2].hi<rows[0][2].lo
            row=[(1-t)*i+t*j for i,j in zip(*rows)]
        eq.extend((row[0]-cur[0],row[2]-cur[2]))
        cur=row[3],row[4],1-row[3]-row[4]
    eq.append(cur[1]-k*L*L*cur[0])
    if audit:
        assert cur[0].lo>0
        succ=1-Q(k,K)*dot(D[0],init)
        other=1-Q(k,K)*(1-L)*(1-L)*cur[0]
        assert succ.digits(42)==other.digits(42)
        print('Case',case,'partitions',len(patterns),'P =',succ.digits(42)+'...')
        if case>=2:print('mass of',(2,n-1),'=',X[-1].digits(42)+'...')
        return succ
    assert len(eq)==len(X)
    return eq

def inverse(J):
    n=len(J)
    mat=[[u.midpoint() for u in J[i]]+[Q(i==j) for j in range(n)] for i in range(n)]
    for j in range(n):
        p=next(i for i in range(j,n) if mat[i][j])
        mat[j],mat[p]=mat[p],mat[j]
        pivot=mat[j][j]
        mat[j]=[t/pivot for t in mat[j]]
        for i in range(n):
            if i!=j:
                mat[i]=[u-mat[i][j]*v for u,v in zip(mat[i],mat[j])]
    return [[box(u) for u in row[n:]] for row in mat]

def certify(case):
    c=[x*(U//C) for x in CENTERS[case]]
    N=len(c)
    X=[I(x-RAD,x+RAD) for x in c]
    Y=[AD(x,[box(int(i==j)) for j in range(N)]) for i,x in enumerate(X)]
    J=[r.d for r in equations(case,Y)]
    M=inverse(J)
    residual=equations(case,[I(x,x) for x in c])
    err=max(dot(row,residual).absmax() for row in M)
    slope=max(sum((int(i==j)-dot(row,col)).absmax()
                  for j,col in enumerate(zip(*J))) for i,row in enumerate(M))
    assert err<RAD//100 and slope<U//100,(err,slope)
    return equations(case,X,True)

def main():
    if not __debug__:raise SystemExit("Keep Python assertions enabled.")
    a,b,c,d=map(certify,range(4))
    print('advantage =',(a-b).digits(42)+'...')
    assert (a-b).lo>53*U//10**6
    print('PASS: four isolated real roots, primal constructions and universal dual bounds')

if __name__=='__main__':main()
