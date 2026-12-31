"""Exact rational continued fractions for the four integer certificates.
The fast quotient proposals are checked by an independent matrix product.
"""
from pathlib import Path

def as_int(text):
    if len(text)<=384:return int(text)
    h=len(text)//2
    return as_int(text[:-h])*10**h+as_int(text[-h:])

def combine(x,y):
    a,b,c,d=x
    u,v,w,z=y
    return (a*u+b*w,a*v+b*z,c*u+d*w,c*v+d*z)

def proposal(a,b,h,out):
    k=max(0,a.bit_length()-2*h-128)
    if k:a,b=a>>k,b>>k
    if h<=512:
        A,B,C,D=1,0,0,1
        while A.bit_length()<=h:
            q,r=divmod(a,b)
            a,b=b,r
            A,B,C,D=A*q+B,A,C*q+D,C
            out.append(q)
        return A,B,C,D
    i=len(out)
    M=proposal(a,b,h//2,out)
    A,B,C,D=M
    left=h-A.bit_length()+1
    if left<1:return M
    sign=(-1)**(len(out)-i)
    a,b=(D*a-B*b)*sign,(A*b-C*a)*sign
    assert a>b>0
    return combine(M,proposal(a,b,left,out))

def product(q,i,j):
    if j-i<=128:
        a,b,c,d=1,0,0,1
        for k in q[i:j]:
            a,b,c,d=a*k+b,a,c*k+d,c
        return a,b,c,d
    m=(i+j)//2
    return combine(product(q,i,m),product(q,m,j))

def cf(a,b):
    x,y=a,b
    qs=[]
    while x.bit_length()>1024:
        n=len(qs)
        A,B,C,D=proposal(x,y,(x.bit_length()-256)//2,qs)
        sign=(-1)**(len(qs)-n)
        x,y=(D*x-B*y)*sign,(A*y-C*x)*sign
        assert x>y>0
    while y:
        q,r=divmod(x,y)
        qs.append(q)
        x,y=y,r
    if len(qs)%2==0:
        qs[-1]-=1
        qs.append(1)
    assert all(q>=1 for q in qs)
    A,B,C,D=product(qs,0,len(qs))
    assert (A,C)==(a,b) and A*D-B*C==-1
    return qs

def scan(K,L,num):
    lines=Path(__file__).with_name('threshold-'+str(K)+'.txt').read_text('ascii').splitlines()
    n,d=map(as_int,lines[2:4])
    qs=cf(n,d)
    assert int(lines[0])==K and len(qs)==int(lines[1])
    q=L+1
    p,u,oldp,oldu=0,1,1,0
    pos=0
    best=[0,0,0,0]
    for i,a in enumerate(qs):
        if i%2==1:
            j=(L*u+p)%q
            estimate=(a+2)*(num*j*(q-j)+q)
            if estimate>best[0]:best=[estimate,i,a,j]
            assert estimate<10**9*q
            pos+=int(a+2>=33)
        p,u,oldp,oldu=(p*a+oldp)%q,(u*a+oldu)%q,p,u
    assert (p,u)==(d%q,n%q)
    expected={19:[1039114824,5123,3606,2],27:[474675916,2023,3227,1],
              42:[1119433582,2381,5595,5],57:[7407356088,512641,103789,4]}
    assert best==expected[K]
    print('PASS',K,len(qs),'near',pos,'max',best,'ratio',best[0]/(10**9*q),flush=True)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions enabled')
    for k in [(19,2,144000),(27,3,49000),(42,5,40000),(57,7,4460)]:scan(*k)
