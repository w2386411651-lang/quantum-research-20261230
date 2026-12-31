"""Cross-check exact decisions, certificates, equality and display."""
from abstain_decide import compare,knots,tests,rational_compare
from abstain import Q,Quad,route,minimize,zero_error,show,saturated
from exact import query_count
import random

def example():
    for k,p,s2,m,a,d,goal in [
        (Q(1,9),Q(25,54),Q(49,324),Q(25,21),Q(215,567),Q(-500,567),Q(25,729)),
        (Q(1,3),Q(4,9),Q(11,81),Q(1),Q(17,45),Q(-7,9),Q(5,81))]:
        g=(13+3*k)/36
        assert p==Q(5,6)-g and s2==Q(1,36)+g*g-k*g/3
        f=[Q(5,6),k/6,Q(1,6)]
        def refl(row):
            h=sum(b*x for b,x in zip([1,3,8],row))/6
            return [x-h for x in row]
        z=-m/3
        assert a<=1 and d<=0
        assert [v*x for v,x in zip([a,z,d],f)]==refl([v*x for v,x in zip([1,z,0],refl(f))])
        assert a>(25*a+3*z+8*d)/36==goal==p*p-m*s2
    assert show((Q(-17,49),Q(-17,49)),4)=='[-0.3470, -0.3469]'
    assert show((Q(-1),Q(1)),2)=='[-1.00, 1.00]'
    assert show(route(3,40,5,1).kappa.bounds(),8)=='[-0.34803731, -0.34803730]'
    assert compare(4,3,2,0,Q(1,243))==0
    assert compare(4,3,2,Q(5,81),0)==0
    eps=Q(1,10**80)
    assert compare(4,3,2,Q(5,81)-eps,0)<0
    assert compare(4,3,2,Q(5,81)+eps,0)==0
    assert compare(3,9,3,Q(1,100),Q(1,30000))==1
    for j in [0,1]:
        assert compare(3,9,3,Q(1,100),Q(3320991714439648+j,10**20))==2*j-1
        assert compare(4,11,4,Q(1679109381458440297+j,10**20),0)==j-1

def main():
    example()
    n=m=k=z=0
    for K,b,T in [(3,9,3),(4,3,2),(3,40,5),(4,50,5),(4,11,4),(8,50,8),(3,80,7),(10,50,10)]:
        if saturated(K,b,T):continue
        cuts=knots(K,b,T)
        for a,c in zip(cuts,cuts[1:]):
            for t in [(a+c)/2,(a+2*c)/3]:
                f=route(K,b,T,t)
                R=Q(1,5)
                e=Q(1,20)
                W,x,y,v=tests(K,b,T,R,e,t)
                sig=[Quad(u(t),w(t),W(t)).sign() for u,w in [x,y,v]]
                assert sig==[(t*f.p-f.s).sign(),(R-(1-t*t)*f.p*f.p).sign(),(K*e-(K-1)*(t*f.p-f.s)*(t*f.p-f.s)).sign()]
                n+=1
        for t in cuts:
            f=route(K,b,T,t)
            if f.p.b or (t*f.p-f.s).sign()<0:continue
            R=(1-t*t)*f.p.a**2
            e=Q(K-1,K)*(t*f.p.a-f.s.a)**2
            assert compare(K,b,T,R,e)==0
            k+=1
    rng=random.Random(4135)
    for i in range(125):
        K,b=rng.randint(2,12),rng.randint(1,32)
        T=rng.randint(0,query_count(K,b))
        R=Q(rng.randrange(0,41),40)
        lo,hi,*_=minimize(K,b,T,R,30)
        assert compare(K,b,T,R,lo)<=0 and compare(K,b,T,R,hi)>=0
        m+=1
        if lo==hi:
            assert compare(K,b,T,R,lo)==0
            z+=1
        if i%5==0:
            a,c=zero_error(K,b,T,30)
            if a>0:assert compare(K,b,T,a-Q(1,2**31),0)<0
            assert compare(K,b,T,min(1,c),0)==0
    print('PASS: example, 80-place perturbations, negative display.')
    print('Interior, knots, intervals, collapsed intervals',n,k,m,z)

if __name__=='__main__':main()
