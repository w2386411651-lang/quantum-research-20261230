"""First local maxima for the low block counts. Run with assertions."""
from verify_grid_continuous import (A, Q, asball, points, prod, slope2, valid,
                                    solve, test, system)
import csv

def candidates(Y,t,q):
    a=Y[-1]
    n=int(float(a)*q)
    assert n<q*a<n+1
    l=asball(Q(n,q))
    r=asball(Q(n+1,q))
    y=[x.mid() for x in Y[:-1]]
    z=solve(y+[(q*a-n).mid()],t,l,r)
    if 0<z[-1]<1:
        chk=test(z,t,l,r)
        assert chk
        return valid(chk,t,l,r),'mix'
    h,b=(l,r) if z[-1]<0 else (r,l)
    z=solve(y,t,h)
    chk=test(z,t,h)
    assert chk
    P=valid(chk,t,h)
    row=system(chk,t,h,None,True)[0]
    assert (prod(b)-prod(h))*slope2(*row,prod(h),prod(b))<0
    return P,'left' if h is l else 'right'

def scan():
    for J,lo in ((2,12),(3,22),(4,36)):
        for K,t,Y,V in points(J,lo):
            x=Y[-1]
            N=int(1/float(x))
            assert N*x<1<(N+1)*x
            P,s=candidates(Y,t,N)
            Q_,r=candidates(Y,t,N+1)
            R,u=candidates(Y,t,N+2)
            assert P<Q_ or Q_<P
            assert R<Q_,(J,K,N,P,Q_,R,s,r,u)
            peak=N if P>Q_ else N+1
            yield J,K,x,V,N,peak,P,Q_,R,s,r,u

def decimal(x,n):
    scale=10**n
    y=int(float(x)*scale) if n<=10 else int((x*scale).mid().floor().unique_fmpz())
    assert A(y)<x*scale<A(y+1)
    a,b=divmod(abs(y),scale)
    return ('-' if y<0 else '')+str(a)+'.'+str(b).zfill(n)

def rows():
    data=[]
    exceptions=[]
    for J,K,x,V,N,peak,P,B,R,s,r,u in scan():
        assert 1/x<N+A(1)/2 or 1/x>N+A(1)/2
        nearest=N+int(1/x>N+A(1)/2)
        if peak!=nearest:exceptions.append((J,K,nearest,peak))
        data.append([J,K,decimal(x,18),decimal(V,24),N,peak,
                     decimal(P,24),decimal(B,24),decimal(R,24),
                     decimal(B-P,28),decimal(R-B,28),s,r,u])
    assert len(data)==86
    assert exceptions==[(4,50,62,63)],exceptions
    data.sort()
    return [['J','K','alpha','continuous','N','first_peak_q','P_N','P_N_plus_1','P_N_plus_2',
             'change_1','change_2','support_N','support_N_plus_1','support_N_plus_2']]+data

def check():
    from pathlib import Path
    import io,sys
    out=io.StringIO()
    csv.writer(out,lineterminator='\n').writerows(rows())
    v=out.getvalue()
    if '--emit' in sys.argv:print(v,end='')
    else:
        assert v==Path(__file__).with_name('grid-first.csv').read_text(encoding='ascii')
        print('PASS: 86 first peaks, 258 exact comparisons to continuous positions, one rounding exception')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions on')
    check()
