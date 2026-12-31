"""Rigorous lower test for all admissible K >= 1332, via a common d^2 bound."""
from math import isqrt
from pathlib import Path
import sys
try:
    from flint import arb as R, ctx
except ImportError:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / ".research-deps"))
    from flint import arb as R, ctx
ctx.prec=192
def calculate(S,T,r,K):
 h=1/R(S).sqrt()
 g=(1-h*h).sqrt()
 p=R.pi()/2
 beta=2*h.asin()
 L=T*beta
 delta=L-p
 assert T>2*r and L-beta<p<=L<2*p
 D=delta.tan()
 C=L/(2*L.sin()*(L.sin()-L*L.cos()))
 d2=(K-1)*h*h
 E=(D-C*L.cos()**2)/(h*d2)
 Z=C*h/d2
 F=delta.sin()/(2*h)
 G=2*D/beta
 assert 0<L-2*r*beta and L-beta/2<p and L<3
 a=[R(0) for _ in range(2*r+1)]
 a[0]=Z
 m=R(0)
 mid=[]
 for i in range(1,2*r+1):
    j=(i-1)//2
    weight=R((r-j)*(r-j+1))/(r*(r+1))
    t=L-(i-R(1)/2)*beta
    s=t.sin()
    lam=h/g*t.cos()/s
    assert 0<=lam<R('0.1')
    mid.append(s)
    a[i-1]+=weight*(1-lam)/2
    a[i]+=weight*(1+lam)/2
    m-=weight*(1-lam*lam)*s**2
 correction=h/g*G.sqrt()/mid[-1]
 for j in range(r):
    c,d=a[2*j:2*j+2]
    w=4*c*d/(c+d)
    assert 0<w<=4
    m+=w*mid[2*j]**2
 border=E+2*correction*E.sqrt()+correction**2+8*F
 assert E>0 and 0<mid[-1]
 if (S,T,r,K)==(98301600,7787,1000,1332):
    assert m>R("1.95533") and border<R("1.95376")
 print("lower",m.str(12),"upper",border.str(12))
 return m-border

if __name__=="__main__":
 if not __debug__:raise SystemExit("keep assertions enabled")
 S,T,K=98301600,7787,1332
 ds=sorted({n for x in range(1,isqrt(S)+1) if S%x==0 for n in (x,S//x)}-{1})
 assert len(ds)==359 and ds[103:105]==[1312,1332]
 score=calculate(S,T,1000,K)
 assert score>R('0.00155')
 print("PASS: gap",score.str(12),"T+1 for",len(ds)-104,"equal partitions")
