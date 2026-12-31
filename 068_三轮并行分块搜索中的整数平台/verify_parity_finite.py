"""Finite round bounds from real query sectors. Standard library, Python 3.9+."""
from verify_parity_example import Q,PI,I,U,box,rho,S,beta_scale,sqrtI,offset,Path
f=Q(1,12)
def data(q):
    row=Path(__file__).with_name('terminal-grid-data.txt').read_text('ascii').splitlines()[q-1]
    a=[box(Q(int(w),10**17)) for w in row.split()]
    assert len(a)==61 and q in (1,2) and 0<a[-1].lo<=a[-1].hi<U
    return a[:30],a[30:60],a[-1]
def denom(x,Z,u,v):
    return Z*(Z+v-u)-4*u*v*x*(1-x)
def top_pair(H,B,Z,u,v,cost,s=0):
    # Exact shape check. At most two nonzero blocks in a maximizing allocation.
    assert (H+B).lo>0 and B.hi<0
    d=-B/(H+B)
    w=4*u*v/(Z*(Z+v-u))
    assert 0<=w.lo<=w.hi<=36*U//100 and (w/d).hi<=13*U//10
    return max((cost(1)+cost(f)).hi,(cost(rho/2+s)+cost(rho/2-s)).hi)
def next_g(K,n,Z,u,v,g,relaxed=False):
    # A common auxiliary scalar chosen at allocation E.
    L=f*(1-f)/denom(f,Z,u,v)
    R=1/(Z*(Z+v-u))+f/denom(f,Z,u,v)
    t=1/Z+4*u*(Z+v)/Z*L/K
    s=1/Z-2*((Z+v-u)*R-2*u*v/Z*L)/K
    c=s/(t+g/K)
    H=c*(Z+v-u)
    B=u*c*c-v+(1-c)*(1-c)*u*v/Z
    def cost(x):
        return x*(H+(1-x)*B)/denom(x,Z,u,v)
    vals=[cost(Q(i,n)).hi for i in range(1,n+1)]
    dp=[0]
    for j in range(1,n*13//12+1):
        dp.append(max(dp[-1],max(dp[j-i-1]+x for i,x in enumerate(vals[:j]))))
    top=dp[-1]
    if relaxed:
        top=top_pair(H,B,Z,u,v,cost)
    # Track an actual upper bound, chosen as a real number on the fixed-point grid.
    high=(c*c*g+K*(1-c)*(1-c)/Z+4*I(top,top)).hi
    assert high>0
    return I(high,high)
def scaled_asin(x,K):
    # sqrt(K)*arcsin(x/sqrt(K))
    h=x*x/K
    assert x.lo>0 and h.hi<U*3//5
    a=box(1)
    ans=box(1)
    for i in range(1,151):
        a=a*h*Q((2*i-1)**2,2*i*(2*i+1))
        ans+=a
        if a.hi<10**50:break
    return x*(ans+I(0,(a*h/(1-h)).hi))
def upper(K,q,J=30,relaxed=False):
    assert 1<=J<=30 and K>=4
    Z,V,_=data(q)
    Z=[a*(1+Q((60-2*i)**2,K)*rho) for i,a in enumerate(Z)]
    g=1/V[-1]
    for i in range(29,29-J,-1):
        v=V[i]
        u=V[i-1] if i>30-J else box(0)
        assert Z[i].lo>u.hi and v.lo>0
        g=next_g(K,q*12,Z[i],u,v,g,relaxed)
    return scaled_asin(sqrtI((sum(Z[30-J:])+V[-1])*g),K)-J*beta_scale(K)
def sectors(q,Z,u,v,t,s=None,sqr=sqrtI):
    # Rows store (squared weight, x, block coordinate, internal coordinate).
    if s is None:s=Q(1,24) if q==1 else Q(0)
    rows=[]
    for w,xx in [(1-t,[1,f]),(t,[rho/2+s,rho/2-s])]:
        if w.hi==0:continue
        pair=[]
        for x in xx:
            D=denom(x,Z,u,v)
            c=sqr(x*(1-x)) if x!=1 else box(0)
            pair.append((x,c,x*(Z+v-u*(2*x-1))/D,-c*(Z-2*u*x)/D))
        rows.append((w,pair))
    return rows
def lens(rows):
    return [sum(w*sum(r[i]*r[i] for r in pair) for w,pair in rows) for i in [2,3]]
def drive(K,p,R,rows,sqr=sqrtI):
    # p is the uniform amplitude divided by h. R is the normalized internal mass.
    x0,x1=lens(rows)
    a=sqr((1-p*p/K)*(1-R)/x0)
    b=sqr((1-p*p/K)*R/x1)
    delta=(sqrtI(1-Q(2,K))-1)/2
    out=inner=box(0)
    for w,pair in rows:
        da=delta*a*sum(r[2] for r in pair)
        # uniform input coefficients -p/sqrt(K)
        new=(1-2*rho/K)*p
        for x,c,r,s in pair:
            A=a*r+da
            B=b*s
            new+=2*(x*A-c*B)
            W=2*c*(A-p/K)+(2*x-1)*B
            inner+=w*W*W
        out+=w*new*new
    return sqr(out),inner/(1-out/K)
def lower(K,q,J=30,tilt=0):
    assert 1<=J<=30 and K>=4
    Z,V,t=data(q)
    r=box(f*(1-f)/rho)/(1-rho/K)
    for i in range(29,29-J,-1):
        v=V[i]
        u=V[i-1] if i>0 else box(0)
        rows=sectors(q,Z[i],u,v,t if i==29 else box(0))
        if i==29:
            x,y=lens(rows)
            R=y/(x+y)
            p=sqrtI((1-R)/(1-R/K))
        if i==30-J and tilt:
            assert J>1
            pr=rows[0][1]
            x,c,r0,s=pr[1]
            pr[1]=(x,c,r0+tilt,s)
        p,R=drive(K,p,R,rows)
    return scaled_asin(p,K)-J*beta_scale(K),R-r,p,R

def example():
    K=540213700
    T=17538
    target=offset(T,K)
    assert target.digits(22)=='0.9717243476911514703665'
    for q in [1,2]:
        lo,e,p,R=lower(K,q)
        hi=upper(K,q)
        assert e.lo>U//10**9 and R.hi<U//4 and lo.hi<hi.lo
        want=T+2-q
        t=offset(want,K)
        assert t.hi<lo.lo<=hi.hi<(t+beta_scale(K)).lo
        print('K',K,'q',q,'T*',want,lo.digits(18),hi.digits(18))
    print('required at T',target.digits(24))
if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions on.')
    example()
