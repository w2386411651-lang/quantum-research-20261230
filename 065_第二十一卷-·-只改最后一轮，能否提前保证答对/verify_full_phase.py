"""Diagnostics only. Compare the real all-sector threshold to the envelope threshold.
The exact depth census uses full_curve.py separately.
"""
from math import sqrt,pi,asin,acos,sin,cos,atan2,ceil
from collections import Counter
def sample(K,m,n):
    k=K-1;L=K*n/m;e=1/sqrt(L);theta=asin(e);beta=asin(sqrt(m/n))
    cphi=(K-2)/(2*k);Y=acos(cphi)/(2*beta)
    h=acos(cphi*cos(beta))/(2*beta)
    ell=ceil(h-.5)
    w=2*abs(Y-round(Y))
    R=sqrt((m%K)*(K-m%K)/k)/m
    M=sqrt(L-K);S=1+M*M
    A=(K-2+2*cos(2*ell*beta))/K
    B=2*sin(2*ell*beta)/sqrt(K)
    c=abs(K-2-2*k*cos(2*ell*beta))/(K*sqrt(k))
    G=M*B-A
    p=1-2/L;u=2*sqrt(k)*R/L
    r=sqrt(4*(L-1)/L**2-u*u)
    P=p+M*r;Q=sqrt(G*G+S*c*c);D=sqrt(P*P+S*u*u)
    l1=atan2(u,r);l2=atan2(c,B)
    d0=A*p-sqrt(c*c+B*B)*sin(2*theta)
    if B*u<=c*r:
        case='ideal'; direct=d0
    elif G*u<=c*P:
        case='full'; direct=A*p-B*r-c*u
    else:
        case='partial'; direct=((M*A+B)*(M*p-r)-Q*D)/S
    t=2*sin(2*theta)*sqrt(c*c+B*B)*sin(max(0,l1-l2)/2)**2
    corr=t-max(0,G*u-c*P)**2/(Q*D+G*P+S*c*u)
    assert abs(direct-d0-corr)<4e-15
    a=sqrt(k/K)
    # arcsine half-angle difference of the readout angles
    x0=a*d0; x1=a*(d0+corr)
    diff=atan2(a*corr,sqrt(1-x0*x0)+sqrt(1-x1*x1))/theta
    theory=k/L*(max(0,R-w)**2/2-max(0,2*R-3*w)**2/12)
    norm=abs(diff-theory)*L**1.5
    return case,norm,w,R

def main():
    if not __debug__:raise SystemExit('keep assertions enabled')
    for ks in [(3,4,8,16),(5,6,7,11,32,64)]:
        stats=Counter();maximum=0.
        for K in ks:
            for m in sorted({2,3,K,K+1}):
                R=sqrt((m%K)*(K-m%K)/(K-1))/m
                for q in (15,35,77,170,500,1275):
                    for w in (0,R,2*R/3,1,.35,.8):
                        for sign in (-1,1):
                            at=m/sin(acos((K-2)/(2*(K-1)))/(2*q+sign*w))**2
                            for n in range(round(at)-2,round(at)+3):
                                step,norm,y,r=sample(K,m,n)
                                stats[step]+=1
                                maximum=max(maximum,norm)
                                if abs(y-r)<.0001:stats['near R']+=1
                                if abs(y-2*r/3)<.0001:stats['near 2R/3']+=1
        print(ks,dict(stats),'max scaled discrepancy',maximum)

if __name__=='__main__':main()
