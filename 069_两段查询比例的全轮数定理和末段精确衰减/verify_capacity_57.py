"""K=57, two rounds. Exact mixed-branch threshold and global certificate.

Python 3.9+, only the standard library and adjacent modules.
Run python -B verify_capacity_57.py with assertions enabled.
"""
from fractions import Fraction as Q
from verify_wide import box,I,U,AD,inverse,dot
K=57

def sector(Z,mu,nu,parts,full=True):
    F=G=H=0
    terms=[]
    for count,f in parts:
        t=1-2*f
        d=1-t*t
        det=Z*(Z+1-mu)-mu*d
        F+=count*(Z+1-mu-d)/det
        G+=count*(Z+1-mu+mu*d)/det
        H+=count*t*(Z+1-mu)/det
        terms.append((count,t,d,det))
    g=H/(G+1)
    slack=1-nu*(F-H*g)/K
    if not full:
        return slack
    A=B=C=S=Y=0
    for count,t,d,det in terms:
        a=(Z-mu+t*t-g*t*(Z+1-mu))/det
        b=(t-g*(Z+1))/det
        l=t*a+d*b
        A+=count*a
        B+=count*a*a
        C+=count*d*b*b
        S+=count*l
        Y+=count*l*l
    N=B+C
    return slack,[A*A/(K*N),C/N,S*S/(K*N),(Y-S*S/K)/N],g

def equations(vals,details=False):
    Z,mu,nu,f,w=vals
    E,x,g=sector(Z,mu,nu,[(7,1),(1,f),(49,0)])
    F,y,l=sector(Z,mu,nu,[(8,(7+f)/8),(49,0)])
    p=1-2*(7+f)/K
    r=4*f*(1-f)/K
    u,v,s,b=[i+w*(j-i) for i,j in zip(x,y)]
    if details:
        return p,r,g,l,x,y
    return [E,F,u-p*p,v-r,b-(K-1)*s]

def jac(vals):
    h=[AD(t,[box(int(j==i)) for j in range(5)]) for i,t in enumerate(vals)]
    return [t.d for t in equations(h)]

SCALE=10**100
CENTER=[
    75199053014690297061398946082561627850245633621258028391387197827339369912924112161686262073022071949,
    12778395527624291192967157741001045952215533460263157535985679439228483093742479279213652711672781422,
    150455596239570567592536685928752875086763620877903580822179509126735645225007189355517116573957341858,
    597615906691700939149455762011980003650289553262110120679713381466897476073654433921535671004843391,
    1259309562252357939697714422997111407872314276252911047491145493023388605309109006383874161925965,
]
RADIUS=U//10**95

def enclosure():
    return [I(c*(U//SCALE)-RADIUS,c*(U//SCALE)+RADIUS) for c in CENTER]

def digits(x, places=38):
    unit=U//10**places
    assert x.lo>=0 and x.lo//unit==x.hi//unit
    s=str(x.lo//unit).zfill(places+1)
    return s[:-places]+'.'+s[-places:]

def certify(verbose=False):
    """The five intervals returned are in order Z, mu, nu, fraction, F mass."""
    from verify_capacity_108 import compression
    assert K==57 and U==10**110 and SCALE==10**100
    X=enclosure()
    center=[box(Q(v,SCALE)) for v in CENTER]
    J=jac(X)
    M=inverse(J)
    err=equations(center)
    for i,row in enumerate(M):
        assert 100*dot(row,err).absmax()<RADIUS
        assert 100*sum((int(i==j)-dot(row,col)).absmax()
                       for j,col in enumerate(zip(*J)))<U
    Z,mu,nu,f,w=X
    p,r,g,l,x,y=equations(X,True)
    assert (100*f-5).lo>0 and (6-100*f).lo>0
    assert (10000*w-1).lo>0 and (2-10000*w).lo>0
    assert (nu*p-mu-10).lo>0 and (Z-mu-6).lo>0
    assert nu.lo>0 and mu.lo>0 and r.lo>0
    assert (1-p*p-r).lo>0
    for u,v,s,b in [x,y]:
        assert min(i.lo for i in [u,v,s,b,1-u-v,1-s-b])>0
    assert (r-x[1]).lo>0 and (y[1]-r).lo>0
    assert (g-l).lo>0
    # This cancellation is a consequence of the kernel equations.
    end=nu*p*p+mu*r-Z-1
    assert end.lo<=0<=end.hi
    lo,hi,m,M,C,margin=compression(K,7,7+f,Z,mu)
    assert (margin-Q(3,100)).lo>0
    margins=[]
    for j in range(9,58):
        slack=sector(Z,mu,nu,[(j,(7+f)/j),(K-j,0)],False)
        assert (slack-Q(18,10000)).lo>0
        margins.append((slack,j))
    assert all(t.lo>margins[0][0].hi for t,j in margins[1:])
    if verbose:
        print("PASS: K=57 mixed root and global compression")
        for key,t in zip(("Z","mu","nu","c","F mass","g_E","g_F","p","r","R_E","R_F"),
                         [Z,mu,nu,7+f,w,g,l,p,r,x[1],y[1]]):
            print(key,digits(t,60))
        print("compression margin",digits(margin))
        print("smallest unselected slack (9 blocks)",digits(margins[0][0]))
        print("PASS: 49 unused equal-block types and two kernels")
    return X

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Keep Python assertions enabled.")
    certify(True)
