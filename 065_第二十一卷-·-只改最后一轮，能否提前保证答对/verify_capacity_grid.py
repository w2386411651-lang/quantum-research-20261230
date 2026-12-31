"""Uniform interval bounds for the exact two-candidate test at K=11."""
from fractions import Fraction as Q
from verify_capacity_eleven import U,K,AD,I,box,dot,inverse,certify
from verify_capacity_first import data
from verify_wide_hessian import seed
from verify_wide_scale import blockpair

def calc(a):
    Z,m,_,e,x=a
    v=e*x
    c=[Z,m,e,v]
    def jet(X):
        return data(*[AD(t,[AD(y,[box(0)]*4) for y in t.d]) for t in seed(X)])
    f0,g0,r0=jet(c)
    # Larger than 200/n in each coordinate for n >= 10^40.
    width=U//10**30
    big=[r+I(-width,width) for r in c]
    f,g,r=jet(big)
    # s = - E_z^(-1) E_v at the critical point
    J=[row.v.d[:2] for row in (g0,r0)]
    B=inverse(J)
    s=[-dot(row,[g0.v.d[3],r0.v.d[3]]) for row in B]
    approx=s
    det=J[0][0]*J[1][1]-J[0][1]*J[1][0]
    assert det.lo*det.hi>0
    b0,b1=-g0.v.d[3],-r0.v.d[3]
    s=[(b0*J[1][1]-b1*J[0][1])/det,(J[0][0]*b1-J[1][0]*b0)/det]
    assert max(t.absmax() for t in approx+s)<100*U
    assert max((u-v).absmax() for u,v in zip(approx,s))<U//10**40
    M=[row.v.d[:2] for row in (g,r)]
    slope=max(sum((int(i==j)-dot(row,col)).absmax()
                 for j,col in enumerate(zip(*M))) for i,row in enumerate(B))
    ev=max(dot(row,[g.v.d[3]-g0.v.d[3],r.v.d[3]-r0.v.d[3]]).absmax() for row in B)
    ee=max(dot(row,[g.v.d[2],r.v.d[2]]).absmax() for row in B)
    A=f.d[3].d[3]
    cross=dot(f.d[3].d[:2],s)
    assert slope<U//10**25 and ev<U//10**25 and ee<10*U
    assert max(x.absmax() for x in s)<100*U
    assert max(x.absmax() for row in f.d for x in row.d)<100*U
    assert r.v.d[3].lo>U
    assert min(A.lo, cross.lo)>U//2 and -4*U<f0.v.d[2].lo<=f0.v.d[2].hi<-3*U
    assert A.hi<U and 144*U<cross.lo<cross.hi<145*U
    assert all(t.lo<=0<=t.hi for t in (g0.v.v,r0.v.v,f0.v.v,f0.v.d[0],f0.v.d[1],f0.v.d[3]))
    assert all((y-x).absmax()<U//10**23 for row,row0 in zip(f.d,f0.d) for x,y in zip(row.d,row0.d))
    assert max((x-y).absmax() for x,y in zip(f.v.d,f0.v.d))<U//10**23
    Z,m,e,v=big
    p=1-2*(1+e)/K
    nu=(f.v.v+Z+1-m*(4*e*(1-e)/K))/(p*p)
    assert nu.lo>6*U and nu.hi<7*U and (nu*p-m).lo>0
    assert 32*U//10<Z.lo<Z.hi<34*U//10
    assert 112*U//100<m.lo<m.hi<117*U//100
    assert (13*e-1).lo>0 and e.hi<9*U//100
    assert v.lo>0 and (e+2*v).hi<U
    c0,c1,c2=[blockpair(K,1/e,[Z,m,nu,box(1),box(0)],Q(i),True) for i in range(3)]
    y1,y2=4*e*(1-2*e),8*e*(1-3*e)
    lead=((c2-c0)/y2-(c1-c0)/y1)/(y2-y1)
    assert lead.lo>U//10
    print('PASS: fixed point, slopes, curvature, sector and potential intervals')
    return f0.d[3].d[3],dot(f0.d[3].d[:2],s),-f0.v.d[2]

def psi(A,B,t):
    M=A+B
    tau=A/(2*M)
    if 2*t.lo>=U:t=1-t
    assert 0<=t.lo<=t.hi<=U//2
    if t.hi<=tau.lo:return M*t*t/2
    assert t.lo>=tau.hi
    return A/8-A*M/(2*B)*(t-Q(1,2))*(t-Q(1,2))

if __name__=='__main__':
    if not __debug__:raise SystemExit("Keep assertions enabled")
    from verify_capacity_eleven import digits,N_BLOCK as n, EXTRA as d, J as j
    a=certify()
    A,B,L=calc(a)
    assert n>=10**40
    for key,v in zip(('A','B','L','tau','A/(8L)'),(A,B,L,A/(2*(A+B)),A/(8*L))):
        print(key,digits(v,47))
    e,x=a[3:]
    t=n*e*x-j
    r=n*(d-n*e)
    p=psi(A,B,t)
    diff=p-L*r
    print('phase',digits(t,12),'scaled gap',digits(r,9),'scaled signed minimum (main term)',digits(diff,9))
    assert (diff-Q(12,10000)).lo>0 and (diff-Q(13,10000)).hi<0
    # remainder budgets for the unit box; all constants exact
    assert 102*Q(1,10**25)+Q(2,10**40)<Q(2,10**23)
    assert 204*Q(1,10**23)+4*100*Q(1,10**23)+Q(100,10**40)<Q(1,10**19)
    assert 204**2*Q(1,2*10**23)+Q(1,10**25)<Q(3,10**19)
    print('PASS: scaled absolute error below 1e-18')
