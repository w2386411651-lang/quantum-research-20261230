"""Strict thresholds for the number of queried addresses outside the main block."""
from verify_saving_example import B, Mat, Jet, branch, sqrt, Instance, CASES, ctx
from fractions import Fraction

# The unknown ycap is the fraction d/n for one input block.
CEILS = [318,324,1899,6947,14414]
class Cap(Instance):
    def residual(self,U,ycap,both):
        N = self.j-1
        A, S, d, k, lam = self.A, self.S, self.d, self.k, self.lam
        t, rho = self.t, self.rho
        b = [0]+list(U[:N])
        xs = [0]+list(U[N:2*N])
        Z, u, v = U[2*N:2*N+3]
        w = U[-1] if both else B(1)
        z = (rho/2-ycap)*(rho/2-ycap)
        E = branch(Z, u, v, t, 1/v)
        F = branch(Z, u, v, t, 1/v, z)
        ve = E[0] if both else F[0]
        avg = [a+w*(q-a) for a, q in zip(E, F)]
        p = sqrt(t)*ve/2
        C = sqrt(1-p*p)
        eq = [1-avg[2], 1-avg[4]-avg[1]/(4*v*v)]
        if both:
            eq.append((F[0]-ve)/4)
        trace = []
        for i in range(N, 0, -1):
            x, a, ap = xs[i], b[i], b[i-1]
            l = S*p/C
            y = A*x-l
            det = (1-A*d*a)*(1+A*d*ap)+d*d*a*ap
            L = ((1+A*d*ap)*y-d*ap*x)/det
            H = ((1-A*d*a)*x+d*a*y)/det
            mu, nu = L*a, H*ap
            T = k*(mu*mu+nu*nu-2*lam*mu*nu)
            eq.append(x*x+T-1)
            R = d*x-k*(mu-lam*nu)
            if i == N:
                eq.extend([a-u*C*R/sqrt(rho*(1-rho*t)), avg[3]-C*C*R*R])
            else:
                eq.append(W-R)
            trace.append((p, C, x, y, l, L, H, mu, nu, R, T, det))
            if i > 1:
                D = sqrt(y*y+T)
                W = (d*y+k*(nu-lam*mu))/D
                p, C = A*p+S*C*x, C*D
        assert len(eq) == len(U)
        return eq,trace,E,F


    def system(self,a,both):
        # Include signed L1=0 as the final equation.
        eq,trace,_,_ = self.residual(a[:-1],a[-1],both)
        return eq+[trace[-1][5]]

    def center(self,both):
        a=list(self.start)+[B(self.ceiling)/self.n]
        for k in range(25):
            r,h=self.derive(a,both)
            step=h.solve(r).entries()
            a=[(b-x).mid() for b,x in zip(a,step)]
            if all(abs(x)<B("1e-60") for x in step):return a
        raise ArithmeticError('root not found')

def create(i):
    args=CASES[i][:4]
    j,K,n,m=args
    c=Cap(*args)
    base=Instance(*args)
    both=i>=2
    c.ceiling=CEILS[i]
    base.z=B((m-2*c.ceiling)**2)/(4*n*n)
    c.start=base.center(both)
    return c,both

def dual(c,both,Y):
    from verify_spread_prefix import prefix
    out,tr,E,F=c.residual(Y[:-1],Y[-1],both)
    prefix(c,Y,tr,skip_first=True)
    assert c.A>B(".006") and c.S>0
    Z,u,v=Y[2*c.j-2:2*c.j+1]
    s=Y[-1]
    if both:
        assert 0<Y[-2]<1 and F[2]>E[2] and E[2]<1
    else:
        assert F[0]>E[0]
    assert all(x>0 for x in (E[0],F[0],E[1],F[1]))
    assert F[0]**2/4>1 and 0<c.f<s<s+1/B(c.n)<c.rho/2
    f,t,rho=c.f,c.t,c.rho
    assert Z>u>0 and v>u
    g=1/v
    a=Z+v-u
    A=1+t*Z*g
    value=F[0]
    w=4*u*v/(Z*a)
    assert w<B(".43") and (Z-u)*(1-t*v*g)>2*t*rho*a
    assert w*Z/(v-u)<2 and rho<B("1.1")
    P=4*u*v
    G=4*(u-v-t*g*v*(Z-u))-value*(4*t*u*(Z+v))
    D=g-value*A
    C2=D*P**2-2*P*G-16*t*a*P
    C1=D*(-2*P*Z*a+P**2*(1-rho))+4*a*(-P*(2-rho)+2*t*P*rho)+G*(2*Z*a-2*P*(1-rho))
    ph=s*(rho-s)
    if both:
        assert C2>0
    else:
        assert C1+2*C2*f>0 and C1+2*C2*ph>0
    print('dual',c.n,'w',w.str(7),'C2',C2.str(7),'p_slope', (C1+2*C2*ph).str(7))

def terminal(c,b,Y):
    Z,u,v=Y[2*(c.j-1):2*c.j+1]
    y=Y[-1]
    def sector(vec):
        Z,u,v,s=vec
        z=(c.rho/2-s)*(c.rho/2-s)
        return branch(Z,u,v,c.t,1/v,z)
    fixed=sector([Z,u,v,y])
    def target(vec):
        val=sector(vec)
        return [val[i]-fixed[i] for i in (0,2,3)]+[val[4]+val[1]/(4*vec[2]*vec[2])]
    def dh(a):
        row=target([Jet(w,[B(int(j==i)) for j in range(4)]) for i,w in enumerate(a)])
        return [q.b for q in row],Mat([q.d for q in row])
    def blocks(v):
        f,h=dh(v)
        x=h.tolist()
        return Mat([[w] for w in f[:3]]), Mat([row[:3] for row in x[:3]]), Mat([[row[3]] for row in x[:3]])
    # Match V, X and R of the original F sector alone as y varies.
    origin=[Z,u,v]
    delta=1/B(c.n)
    assert y>c.f and y+delta < c.rho/2
    count=128
    step=delta/count
    signs=[]
    bound=[]
    last=origin
    for k in range(count):
        middle=y+step*(B(k)+B(".5"))
        interval=middle+B(0,(step/2).upper())
        v0=[w.mid() for w in last]
        for _ in range(4):
            a,G,h=blocks(v0+[middle.mid()])
            v0=[(w-d).mid() for w,d in zip(v0,G.solve(a).entries())]
        a,H,h=blocks(v0+[middle.mid()])
        inv=Mat([[x.mid() for x in row] for row in H.inv().tolist()])
        assert not inv.det().contains(0)
        res=[abs(z) for z in (inv*a).entries()]
        base=[(abs(d)*step/2+e+B("1e-35")).upper() for d,e in zip((inv*h).entries(),res)]
        rad=[(s*2).upper() for s in base]
        assert all(abs(w-u)<r for w,u,r in zip(v0,last,rad))
        box=[w+B(0,r) for w,r in zip(v0,rad)]
        assert box[0]>box[1]>0 and box[2]>0
        _,M,Yh=blocks(box+[interval])
        R=(inv*M).tolist()
        rem=[sum(abs(w-int(i==j))*r for j,(w,r) in enumerate(zip(row,rad))) for i,row in enumerate(R)]
        sizes=[e+abs(z)*interval.rad()+r for e,z,r in zip(res,(inv*Yh).entries(),rem)]
        assert all(s<r for s,r in zip(sizes,rad)),(c.n,k,[float(s/r) for s,r in zip(sizes,rad)])
        assert all(s<B('.82')*r for s,r in zip(sizes,rad))
        bound.append(max((s/r).upper() for s,r in zip(sizes,rad)))
        assert Yh[0,0]>B('0.0014'),(k,Yh[0,0])
        signs.append(Yh[0,0].lower())
        # Improve the end-point enclosure only to link adjacent panels.
        end=y+step*(k+1)
        last=box
        for _ in range(3):
            _,M,_=blocks([q.union(w) for q,w in zip(last,v0)]+[end])
            rr=(inv*M).tolist()
            av,_,_=blocks(v0+[end])
            z=[w-x for w,x in zip(v0,(inv*av).entries())]
            last=[zi+sum((int(i==j)-q)*(last[j]-v0[j]) for j,q in enumerate(row)) for i,(zi,row) in enumerate(zip(z,rr))]
    print('terminal',c.n,'contraction',float(max(bound)),'Vy lower',float(min(signs)))

SCALE=10**34
LOWER=["3170220559960235064002933908000566156",
       "3230850651349889351777314555114876555",
       "18987081727020715723068755897053185327",
       "69464285435372530127638310343771502050",
       "144135706502551745447829130370747519459"] 
def farey(a,b):
    # Bracket [a,b] by neighbours. The first mediant inside has the least denominator.
    l,d=a.numerator//a.denominator,1
    r,e=l+1,1
    while True:
        p,q=l+r,d+e
        if Fraction(p,q)<a:
            u,v=a.numerator,a.denominator
            k=(u*d-l*v-1)//(r*v-e*u)
            l,d=l+k*r,d+k*e
        elif b<Fraction(p,q):
            u,v=b.numerator,b.denominator
            k=(v*r-u*e-1)//(d*u-l*v)
            r,e=r+k*l,e+k*d
        else:
            assert r*d-l*e==1 and Fraction(l,d)<a<=Fraction(p,q)<=b<Fraction(r,e)
            return (l,d,p,q,r,e)

def whole(i,q=1):
    c,both=create(i)
    Y=c.enclose(both)
    dual(c,both,Y)
    terminal(c,both,Y)
    theta=Y[-1]*c.n
    u=int(LOWER[i])
    assert u<theta*SCALE<u+1
    l,d,p,D,r,e=farey(Fraction(u,SCALE),Fraction(u+1,SCALE))
    assert D>64000000000000000 and D==d+e
    print('threshold',theta.str(36),'first ambiguous denominator',D)
    for k in sorted(set((1,10,100,1000,q))):
        lo=k*u//SCALE+1
        hi=(k*(u+1)+SCALE-1)//SCALE
        if k==1: assert lo==CEILS[i]==hi
        if k<D: assert lo==hi
        print('  q',k,'outside',lo if lo==hi else (lo,hi))

if __name__=='__main__':
    import argparse
    if not __debug__: raise SystemExit('Keep Python assertions enabled.')
    parser=argparse.ArgumentParser()
    parser.add_argument('--scale',type=int,default=64000000000000000)
    args=parser.parse_args()
    if args.scale<1: parser.error('Require a positive integer.')
    for i in range(5):
        whole(i,args.scale)
    print('PASS: five exact cutoffs, dual comparisons, 640 interval panels and rational bounds.')
