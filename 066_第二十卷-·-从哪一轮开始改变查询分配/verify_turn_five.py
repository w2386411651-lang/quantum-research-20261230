from verify_grid_continuous import A,Q,asball,points,deriv,solve,test,valid
from verify_grid_all import assessbox
import verify_analytic_short as short
from verify_turn_high import follow
from verify_grid_first import candidates,decimal
from verify_analytic_low import assess
def predictor(y,t,nt):
    _,M,V=deriv(y,t,None,None)
    pred=short.column(y)-M.solve(V)*(nt-t)
    return solve([z.mid() for z in pred.entries()],nt)

def path5():
    for k,t,Y,p in points(5,54):
        yield k,t,Y,p
    y=[v.mid() for v in Y]
    for i in range(1,11):
        nt=asball(Q(10,540-i))
        y=predictor(y,t,nt)
        t=nt
    Y=test(y,t)
    assert Y
    yield 53,t,Y,valid(Y,t)

def step5(old,y,nt,z):
    return follow(5,y,old,nt,z,z)

def coarse5(q,old,y,t):
    z=(A(11)/24-A(1)/(12*q))**2
    if y is None:return short.locate(5,t,z)
    if t*53>A('0.99999'):
        for i in range(1,11):
            nt=asball(Q(10,540-i))
            y=step5(old,y,nt,z)
            old=nt
        return y
    else:return step5(old,y,t,z)

def samples():
    starts=[None]*4
    old=None
    for K,t,Y,P in path5():
        data=[]
        for i in range(4):
            q=i+1
            v=coarse5(q,old,starts[i],t)
            starts[i]=v
            z=(A(11)/24-A(1)/(12*q))**2
            B=short.test(5,t,z,v)
            assert B
            data.append(assess(B,t,z))
        assert all(a<b for a,b in zip(data,data[1:]))
        old=t
        rat,_=assessbox(Y,t,P,4,starts[-1])
        a=Y[-1]
        n=int(1/float(a))
        assert n*a<1<(n+1)*a
        R=[candidates(Y,t,n+i) for i in range(3)]
        x,y,z=[v[0] for v in R]
        assert x<y or x>y
        assert y>z
        peak=n+int(x<y)
        assert rat<0.049
        yield K,Y,P,n,peak,R,data

import verify_grid_oscillation as osc
import verify_grid_alpha as ga
import verify_analytic_low as low
from verify_analytic_short import column, Mat, ctx
def verify5(y,t):
    # Certify F=0 by a contraction on the sup-norm ball of radius r.
    J=len(y)//2
    n=len(y)
    y=[x.mid() for x in y]
    r=A(1)/(10**230)
    box=[x+A(0,r.upper()) for x in y]
    F,M=osc.deriv(y,t)
    _,D=osc.deriv(box,t)
    C=M.inv()
    assert all(abs(x)<r/4 for x in (C*F).entries())
    assert all(sum(abs(b-int(i==k)) for k,b in enumerate(row))<A(1)/4
               for i,row in enumerate((C*D).tolist()))
    osc.system(box,t,True)
    x=box[-1]
    assert 0<4*t*(sum(box[:J])+box[2*J-1])**2<1
    assert A('0.00005')<x<A('0.026')
    osc.farey_test(x,10**100)
    # Hessian of the continuous stationary objective, with its x-row last.
    H=Mat([row[:-1] for row in D.tolist()[:-1]])
    B=column([row[-1] for row in D.tolist()[:-1]])
    for k in range(1,2*J+1):
        assert Mat([row[:k] for row in H.tolist()[:k]]).det()>0
    lam=-D[n-1,n-1]
    d=(B.transpose()*H.solve(B))[0,0]
    assert A('1e-12')<lam<A('0.00029')
    assert A('1e-6')<d<A('0.29')
    assert lam/(2*(lam+d))<A('0.002')
    if J>=3:
        assert x>A('0.005') and lam<A('0.00009') and lam/(2*(lam+d))<A('0.001')
    for r in (1-x/2,(1-x)/2):
        G,V=osc.tied(box,t,lam,d,H.solve(B).entries(),r)
        assert A('0.90')<(G-V)/G<A('1.10')
    return x,lam,d


def extra(Y,K):
    saved=(ctx.prec,short.rho,short.H,short.f,low.rho,low.f,osc.rho)
    try:
        ctx.prec=960
        osc.rho=low.rho=short.rho=A(13)/12
        short.f=low.f=A(1)/12
        short.H=short.rho/2
        t=A(1)/K
        y=osc.solve([a.mid() for a in Y],t)
        x,lam,d=verify5(y,t)
        assert Y[-1].contains(x)
        return ga.row(5,K,x),lam,d
    finally:
        ctx.prec,short.rho,short.H,short.f,low.rho,low.f,osc.rho=saved

def rebuild():
    import io, csv
    rows=[]
    params=[]
    for K,Y,P,n,peak,R,data in samples():
        line,lam,d=extra(Y,K)
        params.append((K,line))
        x=Y[-1]
        assert 1/x<n+A(1)/2 or 1/x>n+A(1)/2
        p,b,c=[v[0] for v in R]
        rows.append([5,K,decimal(x,18),decimal(P,24),n,peak,
                    decimal(p,24),decimal(b,24),decimal(c,24),
                    decimal(b-p,28),decimal(c-b,28),*[v[1] for v in R],
                    *[decimal(v,21) for v in data], n+int(1/x>n+A(1)/2)])
    assert len(rows)==16
    header=['J','K','alpha','continuous','N','first_peak_q','P_N','P_N_plus_1','P_N_plus_2',
             'change_1','change_2','support_N','support_N_plus_1','support_N_plus_2',
             'P1','P2','P3','P4','nearest']
    out=io.StringIO()
    csv.writer(out,lineterminator='\n').writerows([header]+sorted(rows))
    text='\n'.join([ga.HEADER]+[s for k,s in sorted(params)])+'\n'
    return {'turn-five.csv':out.getvalue(),'turn-five-alpha.csv':text}

def check():
    from pathlib import Path
    for name,text in rebuild().items():
        assert Path(__file__).with_name(name).read_text('ascii')==text
    print("PASS: 5 rounds, 53 through 68, all grids, exact first maxima and peak densities")

if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions enabled')
    check()
