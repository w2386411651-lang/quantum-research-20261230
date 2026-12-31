"""Re-run the finite obstacle check of chapter 10. No floating-point comparisons."""
from fractions import Fraction as Q
from parallel_curve import Curve,turn
from rounds import cannot_be_exact,balanced,rounds
from single_rational import Curve as Single
from two_exact import meets

def exact_bound(K,n,m,T,b,B):
    k=K-1
    L=Q(K*n,m)
    c=Q(1,k)
    assert B>b>c
    h=(L-K)/K*(1-c/b)
    a=(h-c)/(1+h)
    p=1-2/L
    x=turn(K*n,m,T-2)[0]**2
    r2=(1-p*p)*(1-Curve(K,n,m).low)
    F=p*p/(B+a)+(1-p*p-r2)/(B-c)+r2/(B-b)
    return x/F-B

def main():
    if not __debug__:raise SystemExit('keep assertions enabled')
    assert exact_bound(6,15,4,3,Q(1,3),Q(5,6))==Q(191,1015431)
    assert exact_bound(10,18,5,4,Q(2,11),Q(5,14))==Q(103403,407509656)
    unresolved=[]
    forced=[]
    for K in [3,4,8,16,5,6,7,11,32,10]:
        for n in range(2,76):
            for m in range(1,n):
                c=Curve(K,n,m)
                t=c.first(1)
                if t>=c.G or t<=c.l or t<2:continue
                ok=cannot_be_exact(c,t)
                if ok:
                    assert not c.valid and not balanced(c,t,1)
                    assert not Single(K,n,m).at(t).meets(1)
                    if t==2:assert not meets(K,n,m,1)
                    forced.append((K,n,m,t))
                if c.valid or m==1 or t==2 or balanced(c,t,1):continue
                lo,hi,_,_=rounds(K,n,m)
                if lo!=hi:unresolved.append([K,n,m,t])
    print('excluded at the first budget of the envelope:', forced)
    print('two remaining candidate depths:', unresolved)
    assert unresolved==[[16,31,2,11],[6,65,2,9],[7,54,2,9],[11,63,5,8],[32,27,7,8],[32,54,14,8],[32,63,2,23],[10,7,2,4],[10,63,2,12]]
    assert len(forced)==3
    print('PASS: 27750 parameters / 9 undecided by this test')

if __name__=='__main__': main()
