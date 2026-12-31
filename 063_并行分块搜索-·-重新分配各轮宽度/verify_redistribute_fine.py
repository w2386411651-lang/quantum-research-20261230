"""Finite tail certificates for two 10,000-round instances.
All signs are proved by integer arithmetic and Arb. The float search
only suggests the positive rational Z used in each validated bound.
"""
from flint import arb as R,ctx
ctx.prec=192
K=178339783
J=10000
h=(1/R(K)).sqrt()
def bg(y):return 2*(h*y.sqrt()).asin()/h
def trig(n,M):
 w={65:71,200:220}[n]
 slope=n*(bg(R(w+1)/n)-bg(R(w)/n))
 base=bg(R(w)/n)-w*slope/n
 gap=h.asin()/h+J*base+M*slope/n-R.pi()/(2*h)
 return base,slope,gap

def upper():
    n=65
    t=1/R(K)
    r=R(77)/1000
    y=-R(39)/1000
    s=(1-t).sqrt()
    p=h*(1-r*r).sqrt()
    b=s*(1-r*r).sqrt()
    a=R(63)/n
    W=2*(a*(1-a)).sqrt()
    p,r=(1-2*a*t)*p+2*a*h*s*b+h*W*r,abs(h*W*p+(2*a-1)*r-s*W*b)
    assert p>0 and r>0 and p*p+r*r<1
    b=(1-p*p-r*r).sqrt()
    def ratio(m):
        x=R(m)/n
        return ((x-1)*(2-x)/(x*(1-x*t))).sqrt()
    x=R(71)/n
    f=x-1
    A=1-2*x*t
    S=2*(x*t*(1-x*t)).sqrt()
    d=ratio(71)
    k=1-d*d
    lam=(1-2*f-A*d*d)/k
    sigma=(k*(1-lam*lam)).sqrt()
    co=(1-y*y).sqrt()
    p,r=A*p+S*(d*r+k.sqrt()*b*co),abs(S*d*p-(1-2*f)*r+d*(1-2*f-A)/k.sqrt()*b*co+sigma*b*y)
    assert p>0 and r>0 and p*p+r*r<1
    D=r/(1-p*p).sqrt()
    for m in (71,72):
        assert m<K and ratio(m)<D and D**2<(1-1/R(n))/(1-R(m)*t/n)
    assert 4990+5008==J-2 and 4990*71+5008*72+71+63==715000
    gap=(p.asin()-R.pi()/2)/h+4990*bg(R(71)/n)+5008*bg(R(72)/n)
    assert 0<gap<bg(R(71)/n)
    print('common',D.str(12),'required',ratio(72).str(12),'slack',gap.str(12))
    assert (4*(2*(R(11)/10).sqrt()*J+R(8528)/10000)**2/R.pi()**2).floor()==K
    assert 220*(J-1)+193==2199973

def price(n,M,coeff,second):
 base,slope,gap=trig(n,M)
 D=10**7
 vv=coeff+[0]
 V=[c/D for c in coeff]
 L=len(V)
 assert 0<L<J and min(coeff)>0 and R(M)/n<K/2 and K>7 and n%5==0
 assert 4*n//5 < M//J < 7*n//5-1 and slope>0 and gap>0
 print('params',gap.str(10))
 for r in [R(4)/5,R(7)/5]:
    va=gap+bg(r)-base-r*slope
    assert va<0
    print('endpoint',va.str(10))
 l=4*n//5;hi=7*n//5
 def weight(i,z,m):
    u,v=V[i+1] if i+1<L else 0,V[i]
    def one(x):
        return x*(z+(v-u)*x)/(z*(z+v-u)-4*u*v*x*(1-x))
    y=m/n
    return z+max(one(min(1,y))+one(max(y-1,0)),2*one(y/2))
 total=R(vv[0])/D+R(D)/(4*vv[0])-1
 for i in range(L):
    vals=[]
    v,u=vv[i:i+2]
    for m in range(l,hi+1):
        if i==1 and not second[0]<=m<=second[1]:continue
        a,b=.69,1.4
        for _ in range(36):
            q=(2*a+b)/3;r=(2*b+a)/3
            if weight(i,q,m)<weight(i,r,m):b=r
            else:a=q
        z=round(D*(a+b)/2)
        assert z>u
        scores=[0]
        scale=10**12
        for j in range(1,n+1):
            num=D*j*(n*z+(v-u)*j)
            den=n*n*z*(z+v-u)-4*u*v*j*(n-j)
            assert den>0
            scores.append((num*scale+den-1)//den)
        best=[0]
        for w in range(1,m+1):
            best.append(max(best[-1],max(scores[p]+best[w-p] for p in range(1,min(n,w)+1))))
        vals.append((R(z)/D+R(best[-1])/scale-R(m)*slope/n-base).upper())
    total+=max(vals)

 c=h.asin()/h+L*bg(R(7)/5)
 assert 0<c*h<R(1)/4
 net=gap+total+c**3/(5*K)
 print('n',n,'second',second,'price',total.str(12),'error',(c**3/(5*K)).str(10),'net',net.str(12))
 assert net<0

def main():
 if not __debug__: raise SystemExit("keep assertions enabled")
 upper()
 price(65,714999,[5000000,2000000,1400000,1100000,800000,600000],(52,91))
 cases=[
     ((160,205),[5006728,1921606,1369553,1027505,819728,632648,486478,377704,274744,196663,130010,64681]),
     ((206,215),[5009293,1940713,1345006,1013342,807124,621551,476187,368030,265511,196663,130010,64681]),
     ((216,280),[5013597,1960276,1011901,805839,645180,498082,388595,285124,215700,148548,82918,32983]),
 ]
 start=160
 for (a,b),c in cases:
    assert a==start and a<=b
    price(200,2199972,c,(a,b))
    start=b+1
 assert start==281
 print("PASS: exact variable totals 715000 and 2199973 (200 upper uses uniform theorem).")

if __name__=="__main__":main()
