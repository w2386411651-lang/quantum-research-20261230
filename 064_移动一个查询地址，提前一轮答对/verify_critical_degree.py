"""Algebraic degree of the three-round threshold. Python 3.11+, python-flint 0.9.0."""
from pathlib import Path
if not __debug__:raise SystemExit("Keep assertions enabled")
from flint import fmpz_mpoly_ctx
ctx=fmpz_mpoly_ctx.get(('w','y','x','f'))
w,y,x,f=ctx.gens()
c,d=f*(1-f),1-2*f
D=1+x-y-4*c*x*y
A=1+2*f*x
E=4*c*y*A-2*f*D
L=w*A+E
V=w*(1+d)*D-w*(w+y)*A
# Gamma=(G/D^2)
G=D*D+f*((1+f*(x-y))**2+c*(x+y)**2)
T=(4*x*x-1)*D**2+4*x*x*f*f*(1+x+d*y)**2
# Tie proxy after clearing positive denominators.
C=(x-y)*(1+x-y)-2*x*y*(1+3*f)*(1+x-y)-2*x*y*f*(1+f)*(x-y-4*x*y)
P=4*d**2*(w*w*(G-c*A*A)-D**2)-(L-w*d*d*A)**2
Q=(w*w*d*d*G-c*L*L)*V**2-(1+f*f)*w*w*d*d*D*D*L*L
R=P.resultant(Q,'w')
S=C.resultant(T,'y')
A1=S//(4*f*f*x*x*(x+1)**2*(2*x*f+1)**2)
B1=C.resultant(R,'y')
H=A1.resultant(B1,'x')
from flint import fmpz_poly
def one(h):
    a=[0]*(h.degrees()[-1]+1)
    for (i,j,k,m),v in h.to_dict().items():
        assert i==j==k==0
        a[m]=int(v)
    return fmpz_poly(a)

def translated(g):
    r=fmpz_poly([0]);k=1
    a=fmpz_poly([79666461527637769073705,1])
    for v in reversed(g.coeffs()):
        r=r*a+v*k
        k*=10**24
    return r
def excludes(g):
    r=translated(g)
    return abs(r[0])>sum(abs(v) for v in r.coeffs()[1:])
def factor_test():
    h=one(H)
    assert S==A1*4*f*f*x*x*(x+1)**2*(2*x*f+1)**2
    assert h.degree()==982
    const,factors=h.factor()
    z=fmpz_poly([const])
    r=[]
    for g,n in factors:
        z*=g**n
        if not excludes(g):
            r.append(g)
    assert z==h and len(r)==1
    g=r[0]
    assert g.degree()==96 and excludes(g.derivative())
    l=translated(g)
    assert l[0]*sum(l.coeffs())<0
    return [int(x) for x in g.coeffs()]

# Independent integer-only check of irreducibility of the degree-96 factor.
def trim(a):
    while a and not a[-1]:a.pop()
    return a
def rem(a,b):
    b=trim([x%61 for x in b])
    inv=pow(b[-1],-1,61)
    a=trim([x%61 for x in a])
    while len(a)>=len(b):
        t=a[-1]*inv%61
        off=len(a)-len(b)
        for j,bj in enumerate(b):a[off+j]=(a[off+j]-t*bj)%61
        trim(a)
    return a
def polynomial_gcd(a,b):
    while b:a,b=b,rem(a,b)
    return a
def irreducible(g):
    assert len(g)==97 and g[-1]%61
    def mul(a,b):
        c=[0]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            if x:
                for j,y in enumerate(b):c[i+j]+=x*y
        return rem(c,g)
    r=[0,1]
    for k in range(1,97):
        b=r
        for i in '11101':
            r=mul(r,r)
            if i=='1':r=mul(r,b)
        if k in (32,48):
            v=r+[0,0];v[1]=(v[1]-1)%61
            assert len(polynomial_gcd(g,trim(v)))==1
    assert r==[0,1]

if __name__=='__main__':
    g=factor_test()
    path=Path(__file__).resolve().with_name("critical-three-coefficients.txt")
    from math import gcd
    assert gcd(*g)==1 and g[-1]>0
    assert g==[int(v) for v in path.read_text("ascii").splitlines()]
    irreducible(g)
    print("PASS: degree 982 eliminant, one candidate on the closed interval")
    print("PASS: 97 integer coefficients, degree 96 irreducible modulo 61")
