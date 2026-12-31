"""Verify primal and dual witnesses for variable-sized blocks.
Standalone verifier: Python 3.11+, python-flint 0.9.0. No optimiser.
"""
from pathlib import Path
from flint import arb as R,ctx
import csv
ctx.prec=320
U=10**30
P=R.pi()/2

def block(n,i,u,h,u1,h1):
    # Congruence by diag(n^2, n^2 sin(beta_i)), using n^2 if i=0.
    C=n-2*i
    W=4*i*(n-i)
    D=n*n
    B=n*C
    L=2*(u*D*D-u1*B*B-h1*W*D)
    M=2*(u1-h1)*B*W
    N=2*(h*W*D-u1*W*W-h1*W*C*C) if i else 2*(h-h1)*D*D
    return L,M,N,B,W

def prove_step(m,S,A,H,H1):
    p,u,v,h,g=H
    p1,u1,v1,h1,g1=H1
    assert h>=h1 and g>=g1
    small=[block(S,j,u,h,u1,h1) for j in range(m+1)]
    large=[block(A,j,v,g,v1,g1) for j in range(m+1)]
    for j,(L,M,N,B,W) in enumerate(small):
        det=L*N-M*M
        assert L>0 and det>0
        for l in range(m-j+1):
            X,Y,Z,C,V=large[l]
            # off-diagonal 2-by-2 block
            a=p1*B*C-p*S*S*A*A
            b=-p1*B*V
            c=-p1*W*C
            d=p1*W*V
            # Schur complement times det
            xx=det*X-(N*a*a-2*M*a*c+L*c*c)
            xy=det*Y-(N*a*b-M*(a*d+b*c)+L*c*d)
            zz=det*Z-(N*b*b-2*M*b*d+L*d*d)
            assert xx>0 and xx*zz>xy*xy,(m,S,A,j,l,H,H1)

def prove_lower(m,T,S,A,data):
    assert len(data)==T
    one,k,v1,h1,g1=data[-1]
    assert one==U and v1==h1==g1==0
    for i in range(1,T):
        prove_step(m,S,A,data[i-1],data[i])
    p,u,v,h,g=data[0]
    q=S*S*A*A
    margin=None
    for j in range(m+1):
        for l in range(m-j+1):
            b=S-2*j
            a=A-2*l
            r=p*b*a*S*A-(u*b*b+h*(S*S-b*b))*A*A-(v*a*a+g*(A*A-a*a))*S*S+k*S*A*A
            assert r>0,(m,T,S,A,j,l,r)
            if margin is None or r<margin:margin=r
    return R(margin)/(U*q)

def prove_upper(m,T,S,A,angles):
    B=2*(R(m)/S).sqrt().asin()
    G=2*(R(m)/A).sqrt().asin()
    assert (T-1)*B<P<T*B and S<m/(P/(2*T)).sin()**2<S+1
    cb,sb=B.cos(),B.sin()
    ca,sa=G.cos(),G.sin()
    x,y,z,u,v,w=map(R,(1,0,0,1,0,0))
    for num in angles:
        theta=R(num)/U
        c,s=theta.cos(),theta.sin()
        e,f=c*x+s*y,-s*u+c*v
        d=(cb-1)*e-sb*z
        q=(ca-1)*f-sa*w
        x+=c*d
        y+=s*d
        z=sb*e+cb*z
        u-=s*q
        v+=c*q
        w=sa*f+ca*w
    gap=-x*u-y*v
    excess=x*x+y*y-1/R(S)
    assert gap>0 and excess>0,(m,T,S,A,gap,excess)
    return gap,excess

def main():
    if not __debug__:raise SystemExit("keep assertions enabled")
    root=Path(__file__).resolve().parent
    cases={}
    with (root/"unequal-dual.csv").open(newline="",encoding="utf-8") as f:
        rows=csv.reader(f)
        assert next(rows)=="m T S A_ok i angle p u v h g".split()
        for row in rows:
            m,T,S,A,i,angle,*H=map(int,row)
            angles,data=cases.setdefault((m,T,S,A),([],[]))
            assert i==len(data)+1 and len(H)==5
            data.append(H)
            angles.append(angle)
    keys=[(1,T) for T in range(2,14)]+[(m,T) for m in (1,2,3,8) for T in range(14,61)]
    assert [(m,T) for m,T,S,A in cases]==keys
    total=checks=0
    mins=[R(1)]*3
    with (root/"unequal-threshold.csv").open(newline="",encoding="utf-8") as f:
        ranges=list(csv.reader(f))[1:]
    assert len(ranges)==len(cases)
    for (m,T,S,A),(angles,data) in cases.items():
        assert S>=2*m and A>=S
        b1,b2=prove_upper(m,T,S,A,angles)
        b3=prove_lower(m,T,S,A+1,data)
        mins=[min(a,b.lower()) for a,b in zip(mins,[b1,b2,b3])]
        M,J,s,low,high,_=map(int,ranges[total])
        assert (m,T,S)==(M,J,s) and low==A<high
        if T<14 or (m==3 and T==46):print(m,T,S,A,A+1,b3.str(8))
        total+=1
        checks+=(T-1)*(m+1)*(m+2)//2
    assert mins[0]>R("1e-13") and mins[1]>R("2e-16") and mins[2]>R("4e-13")
    assert total==200 and checks==108522 and sum(k[1] for k in cases)==7046
    print("minimum margins",*[x.str(10) for x in mins])
    print("PASS: exact cutoffs",total,"matrices",checks,"rounds",sum(k[1] for k in cases))

if __name__=="__main__":main()
