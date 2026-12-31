"""Two unequal partitions with identical coarse statistics. Python 3.11+, python-flint 0.9."""
from pathlib import Path
import sys
try:
    from flint import arb as R, arb_mat as Mat, ctx
except ImportError:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'.research-deps'))
    from flint import arb as R, arb_mat as Mat, ctx

def prefix(T,h,r,beta,eta,p):
    x,y,z,a,b,w=map(R,(1,0,0,1,0,0))
    ca,sa=(r*beta).cos(),(r*beta).sin()
    cb,sb=beta.cos(),beta.sin()
    for i in range(T-2):
        t=(2*i+1)*beta/2
        angle=h*eta*((p*r).sin()-(1-r*r)*(r*(p-t)).sin())/r
        c,s=angle.cos(),angle.sin()
        proj=c*x+s*y
        change=(cb-1)*proj-sb*z
        x+=change*c
        y+=change*s
        z=sb*proj+cb*z
        proj=-s*a+c*b
        change=(ca-1)*proj-sa*w
        a-=change*s
        b+=change*c
        w=sa*proj+ca*w
    assert (x*x+y*y+z*z).contains(1) and (a*a+b*b+w*w).contains(1)
    d=(a*a+b*b).sqrt()*h
    return (a*x+b*y)/d, ((a*y-b*x)/d)**2, z/(1-h*h).sqrt()

def diag(v):
    return Mat([[x if i==j else 0 for j in range(len(v))] for i,x in enumerate(v)])

def minors(A):
    return [Mat([[A[i,j] for j in range(m)] for i in range(m)]).det()
            for m in range(1,A.nrows()+1)]

def good(S,h,params,sizes):
    P,eta02,c=params
    assert sum(sizes)==S and sizes[0]*2==S and min(sizes)>1
    u=Mat([[(R(n)/S).sqrt()] for n in sizes])
    k=len(sizes)
    Q=u*u.transpose()
    Pi=diag([1]*k)-Q
    D2=diag([1]+[0]*(k-1))
    e=[1/R(n) for n in sizes]
    f2=[2*(1-e[0])]+[2*(1-x).sqrt() for x in e[1:]]
    f1=[c+((1-x*(D2[i,i]+f2[i]**2))/(1-x)).sqrt() for i,x in enumerate(e)]
    assert all(x>0 for x in f1) and c>0
    H=Pi*(c*c)+Q*eta02
    G=D2+diag(f2)*Pi*diag(f2)
    v=u*P-diag(f2)*u
    L=diag([x*x for x in f1])-v*v.transpose()
    X=(G+H-L+G*Q-Q*G)/2
    assert (X+X.transpose()).overlaps(G+H-L)
    gm=minors(G)
    assert all(t>0 for t in gm)
    schur=H-X.transpose()*G.inv()*X
    sm=minors(schur)
    assert all(t>0 for t in sm), sm
    return gm,sm

def main():
    if not __debug__: raise SystemExit('keep assertions enabled')
    ctx.prec=224
    S,T=98_301_600,7787
    A=2*S
    h=1/R(S).sqrt()
    p=R.pi()/2
    beta=2*h.asin()
    r=2*(1/R(A).sqrt()).asin()/beta
    E=p*(1-r*r)/4+(1+r*r)*(2*p*r).sin()/(8*r)
    delta=T*beta-p
    assert 0<delta<beta/2
    params=prefix(T,h,r,beta,1/R(2).sqrt(),p)
    print("D, E, P, eta0^2, c:",*[v.str(14) for v in (delta*S,E,*params)])
    assert S%2700==0
    singles=48*S//100
    m=S//100
    left={1:singles,2:m,S//4:2}
    right={1:singles,26:27,27:m-26,S//4:1}
    assert sum(left.values())==sum(right.values())==48_167_786
    for blocks in (left,right):
        assert sum(n*k for n,k in blocks.items())==S
        assert min(blocks)==1 and max(blocks)==S//4
    assert singles+2*m==S//2
    gm,sm=good(S,h,params,[S//2,S//4,S//4])
    assert min(gm)>R("2.99") and min(sm)>R("0.00001878")
    print("G, Schur leading minors:",*[x.str(13) for x in gm+sm])
    C=R.pi()/4
    def gap(E,prop): return E*prop-S*(delta+E*delta**2)
    assert gap(E,1)>R("0.145") and gap(C,R(singles)/S)>R("0.114")
    k=singles//27+right[27]
    assert k*27==S*3//4-26*27
    rho=R(27*k)/S
    d2=R(k-1)/S
    Rlast=2*delta/(beta-delta)
    v=((delta/E).sqrt()+beta/2)/(1-h*h).sqrt()
    q=(1-(v+(Rlast/rho).sqrt())**2).sqrt()-h*v/rho.sqrt()-(Rlast/d2).sqrt()
    prop=27*d2*q*q
    assert q>R('0.9691') and prop>R('0.7043') and gap(E,prop)>R('0.02465')
    print("k, rho, last residue bound, q, prop:",k,*[x.str(12) for x in (rho,Rlast,q,prop)])
    print("gaps, B C and A-right:",*[x.str(12) for x in (gap(C,R(singles)/S),gap(E,1),gap(E,prop))])
if __name__=='__main__': main()
