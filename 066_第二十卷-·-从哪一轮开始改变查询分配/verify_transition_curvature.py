"""Rigorous limits of the transition derivatives and the pure critical curve.

Run python -B verify_transition_curvature.py. Requires python-flint,
verify_transition_constant.py and verify_critical_infinite.py.
"""
from fractions import Fraction
from math import comb
from typing import NamedTuple
from verify_transition_constant import (arb, ctx, trial, root_box,
    check_path, step, slopes_at_tie, evaluate)
from flint import arb_series as Series, arb_mat


def qbox(a,b):
    a,b = arb(a),arb(b)
    return arb((a+b)/2,((b-a)/2).upper())


class Raw(NamedTuple):
    X: Series
    R: Series
    Q: Series
    c: Series
    L: Series


def raw(z,u,v,f,g,scale,split=False):
    # g is the scaled readout argument. Series variable is t/scale^2.
    h = Series([0,1])
    phi,Y,W = Series(),Series(),Series()
    dphi,dY,dW = ([Series() for _ in range(3)] for _ in range(3))
    for x in ((1,f) if not split else ((1+f)/2,(1+f)/2)):
        m = x*(1-x)
        D = z*(z+v-u)-4*m*v*u
        p = x*(z+(v-u)*x)/D
        y = x*(z+v+(1-2*x)*u)/D
        w = m*u*(1+v/z)/D
        phi,Y,W = phi+p,Y+y,W+w
        Dz = (2*z+v-u,-z-4*m*v,z-4*m*u)
        dp = (x,-x*x,x*x)
        dy = (x,x*(1-2*x),x)
        dw = (-m*u*v/(z*z),m*(1+v/z),m*u/z)
        for i in range(3):
            dphi[i] += (dp[i]-p*Dz[i])/D
            dY[i] += (dy[i]-y*Dz[i])/D
            dW[i] += (dw[i]-w*Dz[i])/D
    p = g+2*scale*Y
    q = g+4*scale*W
    denom = 1+h*scale*z*q
    corr = h*z*p*p/(4*denom)
    c = 1-h*scale*z*p/denom
    for i in range(3):
        dz = int(i==0)
        dn = h*(dz*p*p+4*scale*z*p*dY[i])/4
        dd = h*scale*(dz*q+4*scale*z*dW[i])
        dphi[i] -= (dn-corr*dd)/denom
    return Raw(-dphi[0],dphi[1],-dphi[2],c,phi-corr)


def bounds():
    # Single boxes for the scaled forcing in the two linear problems.
    z,u,v,f,g = [qbox(a,b) for a,b in [(1,'1.05'),(0,'.26'),(0,'.514'),
                                       ('.09230','.09242'),(0,5)]]
    for k,power in [(1,6),(2,55)]:
        inputs = []
        for t,e in zip((z,u,v,f,g),(17,16,15,1,20)):
            inputs.append(Series([t,arb(0,10**e) if k==2 else arb(0)]))
        r = raw(*inputs,qbox(0,1))
        shift = inputs[2]/r.c
        for term in (r.X,r.R,r.Q,r.c,shift,r.L):
            assert abs(term[k])<10**power,(k,term[k].str(8))
    # Polynomially weighted geometric sums, uniform up to either end.
    theta = Fraction(88,100)
    moments = [1/(1-theta)]
    for k in range(1,5):
        moments.append((3**k+theta*sum(comb(k,j)*moments[j]
                                       for j in range(k)))/(1-theta))
    assert moments[2]<3000 and moments[4]<3000000


class Node(NamedTuple):
    v: arb
    u: arb
    g: arb
    T: arb
    phi: arb
    data: object


def chain(m):
    points,f0 = trial(1350)
    f = root_box(points,f0)
    u,v,_,eu,ev,h = check_path(points,f)
    p = [arb(v,(ev+arb('.03')*eu).upper()),arb(u,eu)]
    rad = (eu+h/arb('.44')).upper()
    p += [arb(points[-i-1][0],rad) for i in range(2,m+4)]
    assert all(x>0 for x in p)
    nodes = []
    g = 1/p[0]
    for i,(v,u) in enumerate(zip(p,p[1:])):
        r = step(v,u,f,points[-i-1][1])
        z = r.z
        c = f*(1-f)
        D = z*(z+v-u)-4*c*v*u
        t = z+f*(v-u)
        w = c*(v+u)**2
        T = 2/z**3+2*f*(t*(t*t+w)+w*(2*z+v-u))/D**3
        phi = 1/z+f*t/D
        nodes.append(Node(v,u,g,T,phi,r))
        g += 4*phi
    return f,nodes


class Forcing(NamedTuple):
    X: arb
    R: arb
    Q: arb
    S: arb
    cp: arb
    L: arb
    extra: arb
    tie: arb


def forcing(i,node,slopes,k):
    v,u,g,T,r = node.v,node.u,node.g,node.T,node.data
    z = r.z
    z0,u0,v0,f0,g0 = [Series([x,dx]) for x,dx in zip((z,u,v,slopes[0],g),slopes[1:])]
    out = raw(z0,u0,v0,f0,g0,arb(1))
    assert (out.X[0]-1).contains(0)
    assert (out.R[0]-r.R).contains(0) and (out.Q[0]-r.Q).contains(0)
    X = out.X[k]
    R = out.R[k]-r.zu*X
    Q = out.Q[k]+r.zv*X
    S = (v0/out.c)[k]
    extra = tie = arb(0)
    if i==0:
        other = raw(z0,u0,v0,f0,g0,arb(1),True)
        assert (other.L[0]-out.L[0]).contains(0)
        extra = (out.c*out.c/(4*v0*v0))[k]
        tie = other.L[k]-out.L[k]+(1-other.X[0])*X/T
    return Forcing(X,R,Q,S,out.c[k],out.L[k],extra,tie)


def endpoint(f,node):
    v,u,T,r = node.v,node.u,node.T,node.data
    z = r.z
    eta,tau,L,Y,C = slopes_at_tie(v,u,f,r)
    h = (1+f)/2
    H = z*(z+v-u)-4*u*v*h*(1-h)
    bZ = 1-2*h*((z+(v-u)*h)*(2*z+v-u)-H)/H**2
    GV = r.Q-2*h*(1-h)*((z-2*u*h)/H)**2+bZ*r.zv
    GU = 2*h*(1-h)*((z+2*v*h)/H)**2-r.R+bZ*r.zu
    assert (L-GU-eta*GV).contains(0)
    return eta,tau,L,Y,C,bZ,GV,GU


def solve(f,nodes,k,m,slopes):
    terms = [forcing(i,nodes[i],slopes[i],k) for i in range(m+2)]
    e,d,w = [None]*(m+1),[None]*(m+1),[None]*(m+1)
    e[m] = qbox(0,'.56')
    d[m] = arb(0,(9*nodes[m].v).upper())
    w[m] = arb(0,10**(12 if k==1 else 64)*(m+1)**(2*k))
    def src(i):
        r,q = nodes[i].data,nodes[i+1].data
        return q.B*terms[i+2].S-r.P*terms[i+1].S+terms[i+1].Q-terms[i].R
    for i in reversed(range(1,m)):
        r,q = nodes[i].data,nodes[i+1].data
        den = r.P+q.M-q.B*e[i+1]
        assert den>arb('.13')
        e[i] = r.B/den
        d[i] = (q.Qf-r.Rf+q.B*d[i+1])/den
        w[i] = (src(i)+q.B*w[i+1])/den
    r,q = nodes[0].data,nodes[1].data
    eta,tau,L,Y,C,bZ,GV,GU = endpoint(f,nodes[0])
    den = r.M+1/(2*nodes[0].v**3)
    FU = r.P-r.B*eta+q.M-q.B*e[1]
    Ff = r.Rf-r.B*tau-q.Qf-q.B*d[1]
    A = Y+L*Ff/FU
    D = bZ*bZ/nodes[0].T+GV*GV/den+L*L/FU
    # Independent 3x3 solve before eliminating any terminal variable.
    T = nodes[0].T
    a,b = r.zu,r.zv
    H = arb_mat([[T,-T*a,-T*b],
                 [-T*a,r.P+q.M-q.B*e[1]+T*a*a,-r.B+T*a*b],
                 [-T*b,-r.B+T*a*b,den+T*b*b]])
    vec = arb_mat([[bZ],[GU-bZ*a],[GV-bZ*b]])
    assert (D-(vec.transpose()*H.solve(vec))[0,0]).contains(0)
    theta = (r.B*terms[1].S+terms[0].Q+terms[0].extra)/den
    U = (src(0)+q.B*w[1]+r.B*theta)/FU
    forcing_G = L*U+GV*theta+GU*terms[1].S+terms[0].tie
    fk = forcing_G/A
    xs = [None]*(m+1)
    xs[1] = U-Ff*fk/FU
    xs[0] = eta*xs[1]+tau*fk+theta
    for i in range(1,m):
        xs[i+1] = e[i]*xs[i]+d[i]*fk+w[i]
    return fk,forcing_G,A,C,D,xs,terms


def curve(m,n):
    f,nodes = chain(m)
    ctx.dps = 135
    ctx.cap = 3
    bounds()
    zeros = [(f,0,0,0,0,0) for _ in nodes]
    s,B,A,C,D,vs,terms = solve(f,nodes,1,m,zeros)
    assert s>arb('.95511283849') and s<arb('.95511283851')
    dg = -vs[0]/nodes[0].v**2
    slopes = []
    for i in range(n+2):
        node,r = nodes[i],nodes[i].data
        dv = vs[i]
        du = vs[i+1]+terms[i+1].S
        dz = r.zv*dv+r.zu*du+r.zf*s+terms[i].X/node.T
        slopes.append((f,dz,du,dv,s,dg))
        dg += 4*(-dz+r.R*du-r.Q*dv+terms[i].L)
        g = nodes[i+1].g
        # Add partial_f Phi with the variables held fixed.
        z,v,u = r.z,node.v,node.u
        den = z*(z+v-u)-4*u*v*f*(1-f)
        phif = (z+2*(v-u)*f)/den+4*u*v*(1-2*f)*f*(z+(v-u)*f)/den**2
        dg += 4*phif*s-terms[i+1].cp*g
    d,_,a2,c2,d2,ws,_ = solve(f,nodes,2,n,slopes)
    assert all((x-y).contains(0) for x,y in [(A,a2),(C,c2),(D,d2)])
    verify_series(f,nodes,slopes,s,d,vs,ws,60)
    return dict(A=A,B=B,C=C,D=D,s=s,d=d)


def verify_series(f,nodes,slopes,s,d,vs,ws,n):
    # Substitute into the original normalized equations, eliminating the
    # readout variables in the reverse order to the matching solve.
    def vanishes(h):
        for k in range(3):
            assert h[k].contains(0) and abs(h[k])<arb('1e-40')
    p = Series([f,s,d])
    v = [Series([nodes[i].v,vs[i],ws[i]]) for i in range(n+1)]
    cs = []
    for i in range(n+1):
        node = nodes[i]
        _,dz,du,_,_,dg = slopes[i]
        z,u,g = Series([node.data.z,dz]),Series([node.u,du]),Series([node.g,dg])
        cs.append(raw(z,u,v[i],p,g,arb(1)).c)
    g = 1/v[0]
    for i in range(n):
        u = v[i+1]/cs[i+1]
        z = Series([nodes[i].data.z,slopes[i][1]])
        assert (g[1]-slopes[i][-1]).contains(0)
        dz2 = raw(z,u,v[i],p,g,arb(1)).X[2]/nodes[i].T
        z += Series([0,0,dz2])
        t = raw(z,u,v[i],p,g,arb(1))
        vanishes(t.X-1)
        vanishes(t.c-cs[i])
        if i==0:
            vanishes(t.Q+t.c*t.c/(4*v[i]*v[i])-1)
            other = raw(z,u,v[i],p,g,arb(1),True)
            vanishes(other.L-t.L)
        else:
            vanishes(t.Q-prev)
        prev = t.R
        g = (g+4*t.L)/cs[i+1]


def main():
    r = curve(850,480)
    z = evaluate(900,380)
    A,B,C,D = (r[k] for k in ('A','B','C','D'))
    assert (A-z['slope']).contains(0) and (C-z['psi']).contains(0)
    assert (B/A-r['s']).contains(0)
    rho = 1+z['f']
    r.update({'s/c_star':r['s']/z['c_star'],'1/lambda':1/z['lambda'],
              'A/D':A/D,'A^2/(2D)':A*A/(2*D),
              '2sqrt(rho)A^2/D':2*rho.sqrt()*A*A/D,
              'C/A':C/A,'B/A':B/A})
    for k,t in r.items():
        p=t*10**40
        q=p.floor().unique_fmpz()
        assert q is not None and q<p<q+1,(k,t.str(50))
        a,b=divmod(int(q),10**40)
        print(k,'lower=%d.%040d'%(a,b),'width=1e-40')
    print('PASS: first and second order coefficients at the critical point.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled.')
    main()
