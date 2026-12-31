"""Two-sided finite certificate at (K,n,m,T)=(10,63,2,12).
Only exact fractions and outward rational intervals are used.
Does not import the solution or rely on the branch selection theorem.
"""
from fractions import Fraction as Q
from verify_eight import interval, root, D

DATA = """
150743783819290380219150566626839181477512953005 -417749055082691615264772150415964051660705170853 -833044612390945792100193238029390725185275918246
1695798151204688927839778097250526758787879326937 -574605714049806944848142395845170377281191650182 -655660618074695141966323775231001811279316861835
2205026269062167481055809531048794017912094329285 -574605714049806944848142395845170377280191650182 -493127773672444601956727578452854737355686224992
2893400545782454541039051411936993212931283456855 -497641904745451302352194530448798045742054270434 -304165914076368087283355238869902185620247857060
3710391219215054843211899585004439059654676999494 -412331959672599874446115345105707590642992074756 0
-574605714049806944848142395845170377280191650182 -405454419222096099316596416262188279171686486332 -177075188089378114301978172348689589639039088179
"""

def prefix():
    # a=cos(8d), b=sin(8d)/sqrt(314), d=2 asin(1/sqrt(315)).
    a,b=Q(1),Q(0)
    for _ in range(8):
        a,b=(313*a-628*b)/315,(2*a+313*b)/315
        assert a>b>0 and a*a+314*b*b==1
    return a,b

def check_dual(beta,ds,etas):
    k,L,M2=9,315,305
    assert len(ds)==4 and len(etas)==3
    for f,g,eta in zip(ds,ds[1:],etas):
        assert all(x<y for x,y in zip(f,g))
        b=[(y-eta)*(eta-x)/(y-x) for x,y in zip(f,g)]
        assert b[0]<=b[1]<=b[2] and b[0]+k*b[1]+M2*b[2]>=0
    A,B,C=ds[0]
    assert A>B>C>beta
    p=Q(313,315)
    u=Q(4,315)
    W=p*p/(A-beta)+u*u/(B-beta)+(1-p*p-u*u)/(C-beta)
    x=prefix()[0]**2
    value=x/W+beta
    a,b,c=ds[-1]
    assert a>0>b and c==0 and value>0
    v=1/a+1/(k*b)
    assert v>0
    return Q(9,10)*v*value

def check_path(y,z):
    assert Q(8,628)<y*y<Q(9,314) and y>0 and abs(z)<1
    c,s=prefix()
    p=interval(c)
    q=root(314)*s
    b=q*y
    r=q*root(1-y*y)
    g=(p+2*b+root(310)*r)*Q(2,315)
    p,b,r=p-g,abs(2*g-b),root(310)*g-r
    assert min(p.lo,b.lo,r.lo)>0
    M=root(305)
    w=(p+3*z*b+M*r)*Q(2,315)
    p,b,r=p-w,root((z*b-3*w).square()+(1-z*z)*b.square())*Q(1,3),M*w-r
    for t in (10,11):
        assert min(p.lo,b.lo,r.lo)>0
        assert (p.square()+9*b.square()+r.square()).contains(1)
        w=(p-9*b+M*r)*Q(2,315)
        p,b,r=p-w,b+w,M*w-r
    assert p.lo>b.hi and min(p.lo,b.lo,r.lo)>0
    assert (p.square()+9*b.square()+r.square()).contains(1)
    return Q(9,10)*Q((p-b).hi,D)**2

def main():
    if not __debug__:raise SystemExit('keep assertions enabled')
    rows=[[Q(int(v),10**48) for v in row.split()] for row in DATA.strip().splitlines()]
    y,z,beta=rows[0]
    low=check_dual(beta,rows[1:5],rows[5])
    high=check_path(y,z)
    assert 0<low<=high
    a,b=10**30*low,10**30*high
    print("Failure bracket / 10^30:",a.numerator//a.denominator,
          -(-b.numerator//b.denominator))
    assert high-low<Q(1,10**30)
    # 13 steps are enough by 12 concentrated global steps + 1 local step.
    p,s=prefix()
    for j in range(9,13):
        p,s=(313*p-628*s)/315,(2*p+313*s)/315
        assert s>0
    g=2*(p+(305-9)*s)/315
    assert p+s>0 and (p-g)-(s+g)<-Q(48,1000)
    assert Q(1688594366525432571095,10**30) < low
    assert high<Q(1688594366525432571096,10**30)
    print('PASS')
if __name__=='__main__':main()
