"""One explicit failure of the simple ceiling in each exceptional mixed family.
The certificate is the decimal integer data, not the search that found it.
No external packages required. Keep Python assertions enabled.
"""
from decimal import Decimal as D, localcontext, ROUND_HALF_EVEN
from pathlib import Path
from fractions import Fraction as Q
import argparse
from verify_wide import I, U, box, AD

class Number:
    """Rounded centre plus operation depth. See capacity-exceptions.md."""
    __slots__=('v','depth')
    def __init__(self,v,depth=0):
        self.v=D(v)
        assert self.v.is_finite() and self.v.copy_abs()<100000000
        self.depth=depth
        assert depth<=100
    def __neg__(self):return Number(self.v.copy_negate(),self.depth)
    def __add__(self,w):
        w=num(w)
        return Number(self.v+w.v,1+max(self.depth,w.depth))
    __radd__=__add__
    def __sub__(self,w):return self+(-w)
    def __rsub__(self,w):return w+(-self)
    def __mul__(self,w):
        w=num(w)
        return Number(self.v*w.v,1+max(self.depth,w.depth))
    __rmul__=__mul__
    def __truediv__(self,w):
        w=num(w)
        assert w.v.copy_abs()>D('1e-8')
        return Number(self.v/w.v,1+max(self.depth,w.depth))
    def __rtruediv__(self,w):return num(w)/self

def num(x):return x if isinstance(x,Number) else Number(x)

def evaluate(K,L,Z,mu,e,j=None,h=0,short=False):
    # j=None: concentrated. j=0: equally split. Otherwise j entries rounded up.
    p=1-2*(L+e)/K
    r=4*e*(1-e)/K
    if j is None:
        parts=[(-1,L),(1-2*e,1),(1,K-L-1)]
    else:
        q=L+1
        t=1-2*(L+e)/q
        parts=[(t+2*j*h/q if j else t,q-j),(1,K-q)]
        if j:parts.append((t-2*(q-j)*h/q,j))
    F=G=H=0
    terms=[]
    w=Z+1-mu
    base=Z*w
    for t,k in parts:
        d=1-t*t
        a=1/(base-mu*d)
        A=(w-d)*a
        B=(w+mu*d)*a
        C=t*w*a
        F+=k*A
        G+=k*B
        H+=k*C
        terms.append((t,k,d,a,A,C))
    g=H/(G+1)
    phi=(F-H*g)/K
    scale=p/phi
    gap=p*scale-Z-1+mu*r
    if short:return gap
    n1=n2=0
    u=g*(Z+1)
    for t,k,d,a,A,C in terms:
        b=scale*(A-g*C)-p
        n1+=k*b*b
        if isinstance(t,int):continue
        c=scale*(t-u)*a
        n2+=k*d*c*c
    return gap,n1/K-(1-p*p-r),n2/K-r

def coarse(x):
    s=10**50
    a=int(x*s)
    return I((a-2)*(U//s),(a+2)*(U//s))

def local_tests(K,L,Z,m,e,weight,root):
    Z,m,e,weight=map(coarse,(Z.v,m.v,e.v,weight.v))
    assert weight.lo>0 and weight.hi<U
    for a,b in zip((Z,m,e),(root[0],root[1],root[3])):
        assert (a-b).absmax()<U//10**29
    eps=I(-U//10**40,U//10**40)
    f=e+eps
    p=1-2*(L+f)/K
    r=4*f*(1-f)/K
    assert min(r.lo,(1-p*p-r).lo)>U//1000
    assert f.lo>0 and f.hi<U and (L+f).hi*2<K*U
    assert 0<m.lo<m.hi<Z.lo<Z.hi<10*U
    # Powers one and two in the mass repair are evaluated only on
    # the two specified branches; no optimality of these vectors is needed.
    for j in [None]+list(range(L+1)):
        args=(K,L,Z,m,AD(f,[box(1)]),j,AD(eps,[box(1)]))
        q,x,y=evaluate(*args)
        assert q.d[0].hi<-U and max(x.d[0].absmax(),y.d[0].absmax())<100*U
        nu=(q.v+Z+1-m*r)/(p*p)
        assert (nu*p-m).lo>0 and nu.lo>0
        assert (q.v).absmax()<U//100
    assert (1+100)*K<10000
    assert (L+f+L*eps).hi<(L+1)*U

def verify(K):
    if K==57:
        from verify_capacity_57 import certify
        from verify_capacity_57_grid import verify as grid
        root=certify()
        grid()
    else:
        from verify_capacity_mixed import certify,grid
        root=certify(K)
        grid(K)
    L={19:2,27:3,42:5,57:7}[K]
    path=Path(__file__).with_name('threshold-'+str(K)+'.txt')
    fields=path.read_text('ascii').splitlines()
    assert len(fields)==7 and all(s.isascii() and s.isdigit() for s in fields)
    assert int(fields[0])==K and fields[2][0]!='0'
    P=len(fields[2])
    assert 100<=P<=400000
    with localcontext() as ctx:
        ctx.prec=2*P+3400
        ctx.Emin=-99999999
        ctx.Emax=99999999
        ctx.rounding=ROUND_HALF_EVEN
        n,d,z,m,t=map(D,fields[2:])
        assert 0<d<n and max(map(len,fields[4:]))<2*P+90
        Z=Number(z.scaleb(-2*P-70))
        mu=Number(m.scaleb(-2*P-70))
        alpha=Number(t.scaleb(-P-70))
        e=Number(d/n,1)
        h=Number(D(1)/n,1)
        local_tests(K,L,Z,mu,e,alpha,root)
        M=L*n+d
        j=int(M%(L+1))
        assert 1<=j<=L
        E=evaluate(K,L,Z,mu,e)
        F=evaluate(K,L,Z,mu,e,0)
        G=evaluate(K,L,Z,mu,e,j,h,True)
        w=[a+alpha*(b-a) for a,b in zip(E,F)]
        # All numbers before scaling have absolute error below 10^(-2P-200).
        # The inequalities have more than 100 decimal guard digits.
        nn=n*n
        vals=[x.v*nn for x in (E[0],F[0],G,w[0])]
        assert D('2e-7')<vals[0]<1 and D('-0.1')<vals[1]<0
        assert D('2e-7')<vals[2]<1 and -1<vals[3]<D('-2e-8')
        assert max((x.v*n).copy_abs() for x in w[1:])<D('1e-12')
        print('PASS',K,'digits',P,'residue',j,'scaled E, F, grid F, mix',
              *(format(x,'.10g') for x in vals),flush=True)
        print('n',str(n)[:24],str(n)[-24:],'slots',str(M+1)[:24],str(M+1)[-24:])

def main():
    if not __debug__:raise SystemExit("Keep Python assertions enabled")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('K',nargs='*',type=int)
    args=parser.parse_args()
    for K in args.K or [19,27,42,57]:verify(K)

if __name__=='__main__':main()
