"""Uniform bounds and consecutive zero-error block cutoffs, rho=13/12."""
from verify_parity_finite import *
from verify_wide import AD
class Jet(AD):
    """a + t*b + t^2*c, with 0 <= t <= X.hi/U; c may depend on t."""
    __slots__=('a','b','c')
    def __init__(self,a,b=0,c=0):
        self.a,self.b,self.c=box(a),box(b),box(c)
    def span(self):
        return self.a+X*(self.b+X*self.c)
    def __neg__(self):return Jet(-self.a,-self.b,-self.c)
    def __add__(self,o):
        if isinstance(o,Jet):return Jet(self.a+o.a,self.b+o.b,self.c+o.c)
        return Jet(self.a+o,self.b,self.c)
    __radd__=__add__
    def __sub__(self,o):return self+(-o)
    def __rsub__(self,o):return -self+o
    def __mul__(self,o):
        if not isinstance(o,Jet):return Jet(self.a*o,self.b*o,self.c*o)
        a,b,c=self.a,self.b,self.c
        d,e,g=o.a,o.b,o.c
        return Jet(a*d,a*e+b*d,a*g+b*(e+X*g)+c*o.span())
    __rmul__=__mul__
    def inv(self):
        z=1/self.a
        w=-z*z*self.b
        return Jet(z,w,-(z*self.c+w*(self.b+X*self.c))/self.span())
    def __truediv__(self,o):
        return self*(o.inv() if isinstance(o,Jet) else 1/box(o))
    def __rtruediv__(self,o):return self.inv()*o
def root(v):
    if not isinstance(v,Jet):return sqrtI(v)
    z=sqrtI(v.a)
    w=v.b/(2*z)
    return Jet(z,w,(v.c-w*w)/(sqrtI(v.span())+z+X*w))
t=Jet(0,1)
def angle(x):
    # arcsin(x sqrt(t))/sqrt(t)
    y=x*x*t
    v=y.span()
    assert v.hi<U//2 and x.span().lo>0
    tail=I(0,(x.span()/(1-v)*x.span()*x.span()*x.span()*x.span()*v).hi)
    return x*(1+y/6+3*y*y/40)+Jet(0,0,tail)
def small_beta():
    return 2*angle(Jet(S))
def jet_drive(p,R,rows):
    # p is the uniform amplitude divided by h. R is the normalized internal mass.
    x0,x1=lens(rows)
    a=root((1-p*p*t)*(1-R)/x0)
    b=root((1-p*p*t)*R/x1)
    delta=(root(1-2*t)-1)/2
    out=inner=box(0)
    for w,pair in rows:
        da=delta*a*sum(r[2] for r in pair)
        # uniform input coefficients -p/sqrt(K)
        new=(1-2*rho*t)*p
        for x,c,r,s in pair:
            A=a*r+da
            B=b*s
            new+=2*(x*A-c*B)
            W=2*c*(A-p*t)+(2*x-1)*B
            inner+=w*W*W
        out+=w*new*new
    return root(out),inner/(1-out*t)
def feasible(q,J,tilt):
    Z,V,tau=data(q)
    r=box(f*(1-f)/rho)/(1-rho*t)
    for i in range(29,29-J,-1):
        v=V[i]
        u=V[i-1] if i>0 else box(0)
        rows=sectors(q,Z[i],u,v,tau if i==29 else box(0))
        if i==29:
            x,y=lens(rows)
            R=y/(x+y)
            p=root((1-R)/(1-R*t))
        if i==30-J and tilt:
            assert J>1
            pr=rows[0][1]
            x,c,r0,s=pr[1]
            pr[1]=(x,c,r0+tilt,s)
        p,R=jet_drive(p,R,rows)
    return angle(p)-J*small_beta(),R-r,p,R

def continuous(Z,u,v,c):
    H=c*(Z+v-u)
    B=u*c*c-v+(1-c)*(1-c)*u*v/Z
    def cost(x):
        return x*(H+(1-x)*B)/denom(x,Z,u,v)
    top=top_pair(H,B,Z,u,v,cost)
    return I(top,top)
def bound(q,J,K0):
    Z,V,_=data(q)
    g=Jet(1/V[-1])
    for i in range(29,29-J,-1):
        v=V[i]
        u=V[i-1] if i>30-J else box(0)
        z=Z[i]
        assert z.lo>u.hi and v.lo>0
        L=f*(1-f)/denom(f,z,u,v)
        R=1/(z*(z+v-u))+f/denom(f,z,u,v)
        b=z*(g.a+4*u*L+2*(z+v-u)*R)
        c=1-b*t
        d0=continuous(z,u,v,box(1))
        d1=continuous(z,u,v,1-b/K0)
        g=c*c*g+t*b*b/z+4*(d0+t*K0*(d1-d0))
        assert g.span().lo>0
    return angle(root((sum(Z[30-J:])+V[-1])*g))-J*small_beta()
configs=[
(10**8,19,18,Q(2,10**6)),
(10**7,17,15,Q(4,10**6)),
(10**6,16,11,Q(1,10**5)),
(10**5,12,8,Q(1,20000)),
(10**4,8,6,Q(6,10000))]
def bands():
    global X
    z=[]
    for k,l,u,b in configs:
        X=I(0,box(Q(1,k)).hi)
        a,e,p,R=feasible(1,l,b)
        assert p.span().lo>0
        assert e.span().lo>0 and R.span().hi<U//4
        g=bound(2,u,k)
        z.append((k,a,g))
    return z
from math import sqrt,pi
from collections import Counter
from two_slots import minimum_slots
def need(T,K):
    return PI*sqrtI(K)/2-T*(2*scaled_asin(S,K) if K<10000 else beta_scale(K))
def lower_jet(a,k):
    return a.a.lo+(a.b.lo+a.c.lo//k)//k
def upper_jet(g,k):
    return g.a.hi-((-g.b.hi+(-g.c.hi)//k)//k)
def classify(T,K,spans):
    d=need(T,K)
    if K>=10000:
        assert T>=30
        for k,a,g in spans:
            if K>=k:
                if d.hi<lower_jet(a,K):return '+band'
                if d.lo>upper_jet(g,K):return '-band'
                break
    if d.lo>scaled_asin(box(1),K).hi:return '-global'
    if d.hi<96*U//100 and K>=21:return '+global'
    for J in (1,2,3,4,6,8,12,16,20,24,30):
        if J>T or (21*J+11)**2>45*K:continue
        u=upper(K,2,J,True)
        if d.lo>u.hi:return '-'+str(J)
        if J<2:continue
        tilt={2:Q(3,100),3:Q(2,100),4:Q(1,100),6:Q(1,400),
              8:Q(1,1600),12:Q(1,20000),16:Q(1,10**5),
              20:Q(1,10**6),24:Q(1,10**7),30:0}[J]
        a,e,p,R=lower(K,1,J,tilt)
        if e.lo<0 or R.hi>U//4:continue
        if d.hi<a.lo:return '+'+str(J)
    raise ArithmeticError((T,K,d.lo/U))
def three(K,delta):
    Z,V,_=data(2)
    V[-2]=V[-2]+delta
    Z=[a*(1+Q((60-2*i)**2,K)*rho) for i,a in enumerate(Z)]
    g=1/V[-1]
    for i in range(29,-1,-1):
        v=V[i]
        u=V[i-1] if i else box(0)
        assert Z[i].lo>u.hi>=0 and v.lo>0
        g=next_g(K,36,Z[i],u,v,g)
    return scaled_asin(sqrtI((sum(Z)+V[-1])*g),K)-30*beta_scale(K)


def alt_lo(K,s):
    Z,V,tau=data(2)
    r=box(f*(1-f)/rho)/(1-rho/K)
    for i in range(29,-1,-1):
        v=V[i]
        u=V[i-1] if i>0 else box(0)
        rows=sectors(2,Z[i],u,v,tau if i==29 else box(0),s,root)
        if i==29:
            x,y=lens(rows)
            R=y/(x+y)
            p=root((1-R)/(1-R/K))
        if i==0:
            row=rows[0][1]
            x,c,w,b=row[1]
            row[1]=(x,c,w+Q(1,10**7),b)
        p,R=drive(K,p,R,rows,root)
    return scaled_asin(p.span(),K)-30*beta_scale(K),R-r,p,R

def all_amplifications(T,K,spans):
    global X
    assert classify(T,K-1,spans).startswith('+')
    assert classify(T,K+1,spans).startswith('-')
    assert classify(T-1,K,spans).startswith('-')
    assert classify(T+1,K,spans).startswith('+')
    d=need(T,K)
    assert upper(K,1).hi<d.lo
    start=3
    if K==800116017:
        up=three(K,Q('0.00000126536796713436'))
        assert d.lo-up.hi>U//10**10
        print('K',K,'q=3 upper',up.digits(18),'d',d.digits(18))
        start=5
    X=I(0,box(Q(1,984)).hi)
    m=U
    for s in [Jet(Q(1,24*q)) for q in range(start,41,2)]+[t]:
        a,b,p,R=alt_lo(K,s)
        assert b.span().lo>0 and R.span().hi<U//4
        m=min(m,a.lo-d.hi)
    assert m>5*U//10**10
    print('K',K,'minimum lower margin (1e-12)',m*10**12//U)

def first():
    spans=bands()
    assert need(1,5).lo>scaled_asin(box(1),5).hi
    assert minimum_slots(11,12)<=13 and need(2,12).lo>scaled_asin(box(1),12).hi
    results=[(1,4,'whole','global'),(2,11,'two','two')]
    count=Counter()
    for T in range(3,21344):
        if T==17538:continue
        k=round(((2*T*sqrt(13/12)+.971724342)/(pi/2))**2+13/18-.5)
        x=classify(T,k,spans)
        if x.startswith('-'):
            y=x
            k-=1
            x=classify(T,k,spans)
        else:
            y=classify(T,k+1,spans)
        assert x.startswith('+') and y.startswith('-'),(T,k,x,y)
        count[x]+=1
        count[y]+=1
        results.append((T,k,x,y))
        if k>=10000 and (x!='+band' or y!='-band'):print('Direct check',results[-1])
    all_amplifications(17538,540213700,spans)
    all_amplifications(21344,800116017,spans)
    example()
    print(count,results[-1],len(results))
    return results

def csv_text(rows):
    return 'rounds,last_all,feasible_certificate,impossible_next_certificate\n'+''.join(
        ','.join(map(str,row))+'\n' for row in rows)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions on.')
    rows=first()
    assert csv_text(rows)==Path(__file__).with_name('parity-common.csv').read_text('ascii')
    print('PASS 21342 common zero-error thresholds and two first changes')
