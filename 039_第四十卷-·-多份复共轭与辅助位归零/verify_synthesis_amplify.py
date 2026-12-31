"""Exact checks for dyadic amplitude amplification. Standard library only."""
from fractions import Fraction as F
from math import isqrt

def tau(i,d):
    return (-1)**(((i%d)&(i//d)).bit_count())

def walsh(d):
    n=d*d
    # A matrix unit |u><v| is sent to a signed |u+x><v+x|.
    for j in range(n):
        for u in range(d):
            for v in range(d):
                for x in range(d):
                    a=sum(tau((x+d*z)^j,d)*(-1)**((z&(u^v)).bit_count())
                          for z in range(d))
                    b=d*(-1)**(((j//d)&(u^v)).bit_count()) if x==(u^v^(j%d)) else 0
                    assert a==b
    for i in range(n):
        assert sum(tau(i^j,d)*tau(j,d) for j in range(n))==n*(i==0)
        assert sum(tau(i^j,d) for j in range(n))==d

def rounds(d):
    # cos(k Delta) and sin(k Delta), common denominator d**k.
    # k even: cos scalar, sin a multiple of sqrt(n-1), and vice versa.
    c,s,k=1,0,0
    m=d*d-1
    while c>=0:
        if k%2:
            c,s=m*c-s,c+s
        else:
            c,s=c-s,c+m*s
        k+=1
    return k-1

def split(x):
    assert x>=0
    u=x.denominator
    assert u&(u-1)==0
    h=u.bit_length()//2
    a=x.numerator*(4**h//u)
    assert F(a,4**h)==x
    if a:
        digits=[(a>>i)&3 for i in range(0,a.bit_length(),2)]
        assert sum(v<<(2*k) for k,v in enumerate(digits))==a

def grow(d):
    n=d*d
    m=n-1
    L=rounds(d)
    for precision in range(1,65):
        grid=2**precision
        S=F(1,n)
        for k in range(1,L+1):
            R=1-S
            if n*R<=1:
                left=F(1,n)-R
                split(left)
                assert left+m*(R+left)==S and n*(R+left)==1
                return k,precision
            z=S*grid**2/(m*R)
            a=isqrt((z.numerator-1)//z.denominator)
            if a==0: break
            t=F(a,grid)
            T=S-m*t*t*R
            assert T>0 and S<=m*(t+F(1,grid))**2*R
            split(T)
            S=((1+m*t)**2*R+T)/n
            Rnew=((1-t)**2*R+T)*m/n
            assert S+Rnew==1
    raise ArithmeticError(d)

def qubit_five():
    assert 9*F(1,6)**2==F(1,2)**2
    a,b=F(1,2),F(1,6)
    assert (a+3*b)/2==a and (a-b)/2==b
    assert (b+3*b)/2==F(1,3) and 9*F(1,3)**2==1

if __name__=='__main__':
    qubit_five()
    for d in (2,4,8):
        walsh(d)
    for d in (2,4,8,16,32,64,128):
        k,p=grow(d)
        assert k<=rounds(d)
        g=1 if d==2 else 2*d-1
        print('d=%d L=%d rounds=%d grid=2^%d calls=%d'%(d,rounds(d),k,p,g+k*(g+1)))
    print('PASS Walsh, exact residuals, terminal normalization, qubit denominators')
