"""Exact minimum parallel queries for two-round, zero-error partial search.

Use minimum_slots(K,n) or feasible(K,n,m). Only Python's standard library.
The exact integer tests are described in capacity-quartic.md. The optional
decimal search is a speed hint. Its proposals are checked by the same tests.
"""
import argparse
from decimal import Decimal as D, localcontext, DecimalException
from functools import lru_cache
from math import isqrt
from pathlib import Path

SPECIAL={11,19,27,42,57}
L={19:2,27:3,42:5,57:7}

def parse_int(s):
    """Convert a nonempty string of ASCII decimal digits."""
    if len(s)<=384:return int(s)
    k=len(s)//2
    return parse_int(s[:-k])*10**k+parse_int(s[-k:])

def digits(n):
    return str(D(n))

@lru_cache(maxsize=4)
def witness(K):
    if K not in L:raise ValueError('no mixed-family table for this block count')
    data=Path(__file__).with_name('threshold-'+str(K)+'.txt').read_text('ascii').splitlines()
    if len(data)!=7 or int(data[0])!=K:raise ValueError('incorrect certificate')
    return parse_int(data[2]),parse_int(data[3])

def _special(K,n):
    if K==11:
        import capacity_lookup
        return capacity_lookup.minimum_slots(n)
    N,d=witness(K)
    if n>N:raise ValueError('n exceeds the first certified exception for this block count')
    return L[K]*n+(n*d+N-1)//N+int(n==N)

def _check(K,n):
    if type(K)!=int or type(n)!=int or K<2 or n<1:
        raise ValueError('K and n must be integers with K >= 2 and n >= 1')

def _trim(a):
    while a and not a[-1]:a.pop()
    return a

def _mul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):c[i+j]+=x*y
    return c

def _sq(a):
    c=[0]*(2*len(a)-1)
    for i,x in enumerate(a):
        c[2*i]+=x*x
        for j in range(i):c[i+j]+=2*x*a[j]
    return c

def _rem(a,b):
    # minus the remainder, up to a strictly positive scale
    a=list(a)
    while a and len(a)>=len(b):
        t=len(a)-len(b)
        v=a[-1] if b[-1]>0 else -a[-1]
        z=abs(b[-1])
        for i in range(t):a[i]*=z
        for i in range(t,len(a)-1):a[i]=z*a[i]-v*b[i-t]
        a.pop()
        _trim(a)
    return [-x for x in a]

def _at(p,x):
    a,b=x
    if not a:return p[0]
    if a==b:return sum(p)
    t,z=1,p[-1]
    for c in reversed(p[:-1]):
        t*=b
        z=z*a+c*t
    return z

def _root(coeff,l,r):
    a=_trim(coeff[:])
    if not a:return True
    x,y=_at(a,l),_at(a,r)
    if not x or not y or (x>0)!=(y>0):return True
    if len(a)<=2 or l==r:return False
    b=[i*a[i] for i in range(1,len(a))]
    delta=0
    while b:
        u,v=_at(b,l),_at(b,r)
        if u:
            delta+=int((x>0)!=(u>0))
            x=u
        if v:
            delta-=int((y>0)!=(v>0))
            y=v
        a,b=b,_rem(a,b)
    return delta>0

def _quartic(W,H,B,Z,l,r):
    s=[W*z-h-b for z,h,b in zip(_sq(Z),H,B)]
    F=[a-4*b for a,b in zip(_sq(s),_mul(H,B))]
    return _root(F,l,r)

def _ordinary(K,n,m):
    if m<=0:return False
    N=K*n
    if K==2:return 2*m>=n or (2*n-4*m)**2<=2*n*n
    if K<=10:
        return 4*m>=N or (K-1)*(N-4*m)**2<=4*K*m*(N-m)
    if 2*m>=N:return True
    C=N-2*m
    V=N*N-C*C
    P=C*C-V
    if P<=0:return True
    if K*P*P>N**4:return False
    b=m%n
    W=4*K*b*(n-b)
    if K*P*P+4*C*C*W<=N**4:return True
    # An available integer number of full blocks can be enough even
    # when the concentrated global strategy at m does not work.
    u=K-2*(m//n)
    v=2*u*u-K*K
    if v<=0 or K*v*v<=K**4:return True
    A=V-W
    E=N*A
    R=K*(n-2*b)*V-C*W
    delta=E*E-R*R
    if not (A>W>0 and delta>0):raise ArithmeticError('outside the two-round reduction')
    H=[N**4-K*P*P,-2*K*P*V,-K*V*V]
    start,end=(0,1),(1,1)
    if R<0:
        x=2*R*R*A
        y=R*R*A+W*E*E
        cut=end if x>=y else (x,y)
        if _quartic(W,H,[0,2*N*N*A,-N*N*A],[2*C,-C],start,cut):return True
        if cut==end:return False
        start=cut
    return _quartic(W,[E*E*x for x in H],[0,2*N*N*delta*A,-N*N*delta*V],
                     [2*E*C,R*N-E*C],start,end)


def feasible(K,n,m):
    _check(K,n)
    if type(m)!=int or m<0:raise ValueError("m must be a nonnegative integer")
    if K in SPECIAL:return _special(K,n)<=m
    return _ordinary(K,n,m)

def _angle(K,n):
    N=K*n
    u=isqrt((N*N+isqrt(n**4*K**3))//2)
    return (N+1-u)//2

def minimum_slots(K,n):
    _check(K,n)
    if K in SPECIAL:return _special(K,n)
    if K==2:return (2*n+3-isqrt(2*n*n))//4
    if K<=10:
        lo,hi=0,n
    else:
        a=_angle(K,n)
        if _ordinary(K,n,a):return a
        lo=a
        hi=a+isqrt(n*n//(4*(K-1)))+1
        if hi-lo>10**6:
            try:
                approx=_proposal(K,n)
                if lo<approx<hi:
                    if _ordinary(K,n,approx):
                        hi=approx
                        if not _ordinary(K,n,hi-1):return hi
                    else:
                        lo=approx
                        if _ordinary(K,n,lo+1):return lo+1
            except (ArithmeticError,DecimalException,ValueError):
                pass
    while hi>lo+1:
        m=(hi+lo)//2
        if _ordinary(K,n,m):hi=m
        else:lo=m
    return hi

def _model(K,L,rho,y,active):
    sqrt=D.sqrt
    p=1-2*rho/K
    V=1-p*p
    f=rho-L
    r=4*f*(1-f)/(K*V)
    G=1-r
    J=1-2*f-p*r
    if active:
        d=G-sqrt(G*G-r*(G*G-J*J)*y*y)
        x=(d+J*y)/G
        b=1-d
    else:
        x=0*y
        b=sqrt(1-r*G*y*y)
    i=b+G*x-J*y
    o=p*(1+b)+J*x-G*y
    P=p*p-V*b
    eq=o*(b-r*x+p*r*y)-y*K*P
    gap=K*P*P+V*r*o*o-1
    return {'eq':eq,'gap':gap,'i':i}

def _proposal(K,n):
    # Newton steps are speed hints, independently checked at adjacent integers.
    with localcontext() as ctx:
        overhead=2*(K.bit_length()+2)//3+24
        target=overhead+n.bit_length()//3+20
        ctx.prec=overhead+44
        root=D(K).sqrt()
        a=K*(1-((1+1/root)/2).sqrt())/2
        L0=int(a)
        u=a-L0
        x0=a+D('0.71')*u*(1-u)/root
        y0=D('1.45')/root
        for active in (False,True):
            ctx.prec=overhead+44
            t,y=x0,y0
            iters=10
            while True:
                S=D(1).scaleb(-ctx.prec//2)
                for _ in range(iters):
                    z=_model(K,L0,t,y,active)
                    j=_model(K,L0,t+S,y,active)
                    k=_model(K,L0,t,y+S,active)
                    g,e=z['gap'],z['eq']
                    A,B,C,F=j['gap']-g,k['gap']-g,j['eq']-e,k['eq']-e
                    det=A*F-C*B
                    t+=S*(e*B-g*F)/det
                    y+=S*(g*C-e*A)/det
                if ctx.prec>=target:break
                ctx.prec=min(target,2*ctx.prec-overhead)
                iters=3
            if active or _model(K,L0,t,y,active)['i']>=1:
                return int((n*t).to_integral_value(rounding='ROUND_CEILING'))

def natural(s):
    if not (s.isascii() and s.isdigit()):
        raise argparse.ArgumentTypeError('expected a nonnegative decimal integer')
    return parse_int(s)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('K',type=natural,help='number of blocks')
    parser.add_argument('n',type=natural,help='positions per block')
    parser.add_argument('--slots',type=natural,metavar='M',help='test a specified budget instead')
    parser.add_argument('--json',action='store_true',help='integers as decimal strings')
    args=parser.parse_args()
    try:
        K,n,m=args.K,args.n,args.slots
        if m is None:
            result=digits(minimum_slots(K,n))
            row=dict(minimum_slots=result)
        else:
            result=feasible(K,n,m)
            row=dict(slots=digits(m),feasible=result)
    except ValueError as exc:parser.error(str(exc))
    if args.json:
        import json
        print(json.dumps(dict(K=digits(K),n=digits(n),**row)))
    else:print(result)

if __name__=='__main__':main()
