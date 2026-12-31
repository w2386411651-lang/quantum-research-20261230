"""Rigorous test of the parallel empty-or-singleton criterion."""
import csv
from pathlib import Path
from flint import arb as R,ctx
ctx.prec=192
pi=R.pi()

def decide(m,S):
    if S<=2*m:
        return 1,1+int(S==2*m)
    b=R(m)/S
    beta=2*b.sqrt().asin()
    T=int((pi/(2*beta)).ceil().unique_fmpz())
    assert (T-1)*beta<pi/2<T*beta
    if 3*m>=S:
        assert T==2 and -(T*beta).cos() > 1/R(S).sqrt()
        return T,T
    a=pi/(4*T)
    ratio=(R((S-m)*(S-1))/m).sqrt()
    left,right=R(0),a
    for _ in range(52):
        d=(left+right)/2
        val=ratio*d.sin()-(2*T*d).cos()
        if val>0:right=d
        else:
            assert val<0
            left=d
    d=left.union(right)
    assert 0<d<a
    r=(1-b).sqrt()
    assert 2*T*(r*a.cos()).acos()<pi
    theta=2*T*(r*d.cos()).acos()
    assert pi/2<theta<pi
    phi=theta.cos()+(2*T*d).sin()/R(S).sqrt()
    assert phi>0 or phi<0,(m,S)
    return T,T+int(phi>0)

def main():
    if not __debug__:raise SystemExit("keep assertions enabled")
    for m in [1,2,3,8]:
        exceptions=[]
        for S in range(1,10001):
            T,U=decide(m,S)
            if m>=S:assert U==1
            if U>T:
                cut=m/(pi/(4*T)).sin()**2
                if T==1:delta=0
                else:delta=int(cut.floor().unique_fmpz())-S
                exceptions.append((T,S,delta))
        print(m,len(exceptions),[x for x in exceptions if x[2]!=0])
        assert len(exceptions)=={1:78,2:55,3:45,8:27}[m] and all(delta==0 for _,_,delta in exceptions)
    with Path(__file__).with_name("unequal-threshold.csv").open(encoding="utf-8",newline="") as f:
        rows=list(csv.reader(f))[1:]
    helped=[]
    for row in rows:
        m,T,S,A,B,_=map(int,row)
        t,Q=decide(m,S)
        assert t==T and Q==T+1,(m,S)
        helped.append((m,T,S))
    assert len(set(helped))==200
    print("PASS: 40000 cases, plus the 200 cases admitting a large-block improvement.")

if __name__=='__main__':main()
