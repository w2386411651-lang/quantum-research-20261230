"""Rigorous signs at both ends of each majority-block interval.
Run python -B verify_unequal_threshold.py with python-flint 0.9.0.
No search, optimiser or machine float is needed.
"""
import csv
from pathlib import Path
from flint import arb as R, ctx
ctx.prec=224
pi=R.pi()
p=pi/2

def beta(m,s):
    return 2*(R(m)/s).sqrt().asin()

def upper(m,j,S,A,c):
    h=(1/R(S)).sqrt()
    b=beta(m,S)
    a=beta(m,A)
    r=a/b
    k=(r*p).sin()/r
    cb,sb=b.cos(),b.sin()
    ca,sa=a.cos(),a.sin()
    x,y,z,u,v,w=map(R,(1,0,0,1,0,0))
    for i in range(j):
        t=b*(2*i+1)/2
        f=k-(1-r*r)*(r*(p-t)).sin()/r
        angle=h*f*c/(10**11)
        C,D=angle.cos(),angle.sin()
        e,t=C*x+D*y,-D*u+C*v
        l=(cb-1)*e-sb*z
        q=(ca-1)*t-sa*w
        x+=C*l
        y+=D*l
        z=sb*e+cb*z
        u-=D*q
        v+=C*q
        w=sa*t+ca*w
    assert (x*x+y*y+z*z).contains(1) and (u*u+v*v+w*w).contains(1)
    cross=x*u+y*v
    excess=x*x+y*y-1/R(S)
    assert cross<0 and excess>0,(m,j,S,A,c,cross,excess)
    return -cross,excess

def lower(m,j,S,A):
    b=beta(m,S)
    r=beta(m,A)/b
    E=pi*(1-r*r)/8+(1+r*r)*(pi*r).sin()/(8*r)
    d=j*b-p
    margin=E/S-d-E*d*d
    assert 0<r<1 and E>0 and margin>0,(m,j,S,A,margin)
    return margin

def main():
    if not __debug__: raise SystemExit("keep assertions on")
    path=Path(__file__).with_name("unequal-threshold.csv")
    rows=[]
    with path.open(encoding="utf-8",newline="") as f:
        data=csv.reader(f)
        assert next(data)==['m','T','S','feasible_A','impossible_A','c_1e11']
        for row in data: rows.append(tuple(map(int,row)))
    keys=[(1,j) for j in range(2,14)]+[(m,j) for m in (1,2,3,8) for j in range(14,61)]
    assert [(m,j) for m,j,*_ in rows]==keys
    exact={26:35,104:113,162:285,196:372}
    stats={m:[] for m in (1,2,3,8)}
    mins=[R(1)]*3
    for m,j,S,A,B,c in rows:
        bound=m/((pi/(4*j)).sin()**2)
        assert 2*m<=S<=A<B and S<bound<S+1
        assert (j-1)*beta(m,S)<p<j*beta(m,S)
        u,v=upper(m,j,S,A,c)
        t=lower(m,j,S,B)
        mins=[min(a,b.lower()) for a,b in zip(mins,[u,v,t])]
        if j<=13:
            print("development",m,j,S,A,B,"strict margins",u.str(6),v.str(6),t.str(6))
            if S in exact:
                assert B==A+1 and exact.pop(S)==A
        else:stats[m].append(B-A-1)
    assert not exact
    for m,vals in stats.items():
        print("m",m,"exact",vals.count(0),"of",len(vals),"median",sorted(vals)[23],"maximum",max(vals))
    print("minimum margins:",*[a.str(8) for a in mins])
    print("PASS: 12 development and 188 fixed cases. Interior gaps are unclassified.")

if __name__=="__main__":main()
