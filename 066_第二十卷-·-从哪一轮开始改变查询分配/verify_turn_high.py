from verify_grid_continuous import (A,asball,Q,rho,f,H,branch,signs,slope2,hull)
import verify_analytic_short as short
def validate(y,t,z,dbg=False):
    if not y or not 0<y[-1]<1:return False
    J=len(y)//2
    for i,row in enumerate(short.system(y,t,z,True)):
        Z,u,v,_,g,ge=row
        if not (Z>u and u>=0 and v>0 and g>0 and ge>0):return False
        arg,amin,neg,w,k,h=signs(row)
        if dbg:print(i,'w,k,h',float(w.upper()),float(k.upper()),float(h.lower()))
        if not (arg>0 and amin>0 and neg>0 and w<A('0.50') and k<4):return False
        if i==0:
            if not h>0:return False
        elif not (u==0 or (slope2(*row,f,f)<0 and slope2(*row,f,H*H)<0)):
            return False
    return True

def jump(j,y,t,T,z,S):
    if y is None:return short.center(j,T,S)
    _,M,V=short.deriv(y,t,z)
    u=short.column(y)-M.solve(V)*short.column([T-t,S-z])
    return short.center(j,T,S,[x.mid() for x in u.entries()])

def follow(j,y,t,T,z,S,lvl=0):
    try:
        v=jump(j,y,t,T,z,S)
        if all(a>0 for a in v) and v[-1]<1:return v
    except (ValueError,ZeroDivisionError):
        pass
    if lvl>12:raise ValueError((j,t,T,z,S))
    t1=((t+T)/2).mid();z1=((z+S)/2).mid()
    v=follow(j,y,t,t1,z,z1,lvl+1)
    return follow(j,v,t1,T,z1,S,lvl+1)

def point(j,t,z,y):
    Y=short.test(j,t,z,y)
    assert validate(Y,t,z),(j,t,z,'uncertified point')
    return 4*t*(sum(Y[:j])+Y[2*j-1])**2

def zcheck(j,t,y,S):
    # Cover a full interval down to zero, plus finitely many odd integers.
    def full(y,T,a,b,depth):
        z=hull(a,b)
        v=follow(j,y,t.mid(),t.mid(),T,z.mid())
        Y=short.test(j,t,z,v)
        if validate(Y,t,z):return 1
        if depth==0:return 0
        m=(a+b)/2
        l=full(v,z.mid(),a,m,depth-1)
        if not l:return 0
        r=full(v,z.mid(),m,b,depth-1)
        return l+r if r else 0
    for q in (1,3,5,9,17,33,65,129,257,513,1025,2049,4097):
        b=Q(1,576*q*q)
        n=full(y,S,Q(0),b,q.bit_length()-1)
        if not n:continue
        if q==1:return n,0
        prev=None
        v=y
        s=S
        for a in range(1,q+1,2):
            z=asball(Q(1,576*a*a))
            v=follow(j,v,t.mid(),t.mid(),s,z.mid())
            s=z.mid()
            cur=point(j,t,z,v)
            assert prev is None or cur>prev,(j,t,a,cur,prev)
            prev=cur
        return n,(q+1)//2
    raise ValueError((j,t,'z subdivision'))
def tail(j,a,b,y,T,S,depth=0):
    t=hull(a,b)
    z=hull(Q(0),Q(1,576))
    v=follow(j,y,T,t.mid(),S,z.mid())
    Y=short.test(j,t,z,v)
    if validate(Y,t,z):return 1
    assert depth<24
    m=(a+b)/2
    return sum(tail(j,l,r,v,t.mid(),z.mid(),depth+1) for l,r in [(a,m),(m,b)])
limits={5:69,6:74,7:99,8:127,9:158,10:193,11:232,12:274}
def check(j,mode='all',cut=512):
    lo=limits[j]
    S=hull(Q(0),Q(1,576)).mid()
    T=A(0)
    y=short.center(j,T,S)
    if mode!='head':
        n=tail(j,Q(0),Q(1,cut),y,T,S)
        print('tail',j,cut,n,flush=True)
    if mode=='tail':return
    nn=pp=0
    for k in range(cut-1,lo-1,-1):
        t=asball(Q(1,k))
        y=follow(j,y,T,t.mid(),S,S)
        T=t.mid()
        n,p=zcheck(j,t,y,S)
        nn+=n;pp+=p
        if p or k==lo or k%100==0:print(j,k,n,p,flush=True)
    print('head',j,lo,cut-1,nn,pp,flush=True)

if __name__=='__main__':
    import sys
    if not __debug__:raise SystemExit('Keep assertions on')
    cases=[int(i) for i in sys.argv[1:]] or list(range(5,13))
    for j in cases:
        assert 5<=j<=12
        check(j,cut=512 if j<=9 else 640)
