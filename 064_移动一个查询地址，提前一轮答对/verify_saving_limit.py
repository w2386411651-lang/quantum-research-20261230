"""Enclose the zero-end angle gains and the convergence coefficients.

Run python -B verify_saving_limit.py with assertions enabled. Dependencies:
python-flint, verify_transition_constant.py and verify_critical_infinite.py.
The Newton proposals are not used as error estimates.
"""
from verify_transition_constant import arb, ctx, trial, root_box, step
from flint import arb_mat


def potential(Z,u,v,pair):
    """Phi, gradient and Hessian in Z,u,v for a specified allocation."""
    phi = arb(0)
    g = [arb(0) for _ in range(3)]
    H = [[arb(0) for _ in range(3)] for _ in range(3)]
    for x in pair:
        c = 4*x*(1-x)
        D = Z*(Z+v-u)-c*u*v
        assert D>0
        dp = x,-x*x,x*x
        d = 2*Z+v-u,-Z-c*v,Z-c*u
        dd = ((2,-1,1),(-1,0,-c),(1,-c,0))
        p = x*(Z+(v-u)*x)/D
        h = [(dp[i]-p*d[i])/D for i in range(3)]
        phi += p
        for i in range(3):
            g[i] += h[i]
            for j in range(3):
                H[i][j] -= (p*dd[i][j]+h[i]*d[j]+h[j]*d[i])/D
    return phi,g,H


def allocations(f,offset):
    h = (1+f)/2
    return (arb(1),f),(h+offset,h-offset)


def terminal(Z,u,v,E,F,tau,mixed):
    p,g,H = potential(Z,u,v,E)
    q,b,D = potential(Z,u,v,F)
    b = [x-y for x,y in zip(b,g)]
    for i in range(3):
        g[i] += tau*b[i]
        for j in range(3):
            H[i][j] += tau*(D[i][j]-H[i][j])
        if mixed:
            H[i].append(b[i])
    g[0] += 1
    g[2] += 1-1/(4*v*v)
    H[2][2] += 1/(2*v**3)
    if mixed:
        g.append(q-p)
        H.append(b+[arb(0)])
    return g,H


def proposal(f,offset,N,mixed):
    # Left-to-right block elimination, then one 3x3 or 4x4 terminal solve.
    f,offset = f.mid(),offset.mid()
    E,F = allocations(f,offset)
    v = [arb(0)]+[arb('.227').mid()/2**j for j in reversed(range(N))]+[arb('.5122').mid()]
    Z = [arb(0)]+[(1+f).sqrt().mid()]*N+[arb('1.03238').mid()]
    tau = arb(0)
    for _ in range(8):
        rows = []
        p,q = arb(0),arb(0)
        for i in range(1,N+1):
            _,g,H = potential(Z[i],v[i-1],v[i],E)
            g[0] += 1
            g[1] += p
            H[1][1] += q
            if i==1:
                a,b = -g[0]/H[0][0],-H[0][2]/H[0][0]
                c,d = arb(0),arb(0)
            else:
                K = H[0][0]*H[1][1]-H[1][0]*H[0][1]
                def solve(r,s):
                    return (s*H[0][1]-r*H[1][1])/K,(r*H[1][0]-s*H[0][0])/K
                a,c = solve(g[0],g[1])
                b,d = solve(H[0][2],H[1][2])
            rows.append((a.mid(),b.mid(),c.mid(),d.mid()))
            p = (g[2]+H[2][0]*a+H[2][1]*c).mid()
            q = (H[2][2]+H[2][0]*b+H[2][1]*d).mid()
        g,H = terminal(Z[-1],v[N],v[-1],E,F,tau,mixed)
        g[1] += p
        H[1][1] += q
        sol = arb_mat(H).solve(arb_mat([[-x] for x in g]))
        Z[-1] = (Z[-1]+sol[0,0]).mid()
        v[-1] = (v[-1]+sol[2,0]).mid()
        if mixed:
            tau = (tau+sol[3,0]).mid()
        dv = sol[1,0].mid()
        for i in reversed(range(1,N+1)):
            a,b,c,d = rows[i-1]
            Z[i] = (Z[i]+a+b*dv).mid()
            v[i] = (v[i]+dv).mid()
            dv = (c+d*dv).mid()
    return Z,v,tau


def enclosure(Z,u,v,pair):
    # Use the length formulas rather than the Hessian used for the proposals.
    phi,X,R,Q = [arb(0) for _ in range(4)]
    for x in pair:
        c = x*(1-x)
        D = Z*(Z+v-u)-4*c*v*u
        assert D>0
        p = x*(Z+(v-u)*x)/D
        phi += p
        X += (p*(2*Z+v-u)-x)/D
        R += c*((Z+2*x*v)/D)**2
        Q += c*((Z-2*x*u)/D)**2
    return phi,X,R,Q


def root_sensitivity(f,offset):
    # The average endpoint Hessian is in this same interval matrix.
    Z,u,v = [arb(arb(s),arb('.000321')) for s in ('1.03238','.22718','.512213')]
    tau = arb(arb('.000015'),arb('.000016'))
    E,F = allocations(f,offset)
    _,H = terminal(Z,u,v,E,F,tau,True)
    H[1][1] += arb(arb('.0585'),arb('.00151'))
    assert sum(abs(H[i][3]) for i in range(3))<10
    inv = arb_mat([r[:3] for r in H[:3]]).inv()
    for i in range(3):
        assert sum(abs(inv[i,j]) for j in range(3))<100


def gamma_at_split(f,Z,u,v,tau):
    # At z=0, d_z[phi(h+sqrt(z))+phi(h-sqrt(z))]=phi''(h).
    h = (1+f)/2
    p = h*h
    K = 4*u*v
    a = Z+v-u
    D = Z*a-K*h*(1-h)
    phi = h*(Z+h*(v-u))/D
    dp = (Z+2*h*(v-u)-K*(2*h-1)*phi)/D
    ddp = (2*(v-u)-2*K*phi-2*K*(2*h-1)*dp)/D
    # Cross-check independently with the factorization at the tie.
    d,w = (v-u)/Z,K/(Z*a)
    M = 1+d+f*(1+d*f)/(1-w*f*(1-f))
    c2 = w*(2*d-w*M)
    den = 1+w*f*(1+f)-w*(w*f+2)*p+w*w*p*p
    C = c2*(p-f)/(a*den)
    assert C>0 and (C+ddp).contains(0)
    return -tau*ddp


def certify(f,offset,N,m,mixed):
    assert m<N and N>=12 and f>arb('.09230') and f<arb('.09242')
    E,F = allocations(f,offset)
    Z,v,tau = proposal(f,offset,N,mixed)
    assert all(x.is_exact() for x in Z+v+[tau])
    assert v[0].is_zero() and tau>=0 and tau<arb('.00003')
    assert tau>0 if mixed else tau.is_zero()
    assert all(0<v[i]<1 and 1<Z[i]<arb('1.05') for i in range(1,N+2))
    assert all(abs(x-arb(s))<arb('.00032') for x,s in
               zip((Z[-1],v[N],v[-1]),('1.03238','.22718','.512213')))
    root_sensitivity(f,offset)
    rho = 1+f
    val = v[-1]+1/(4*v[-1])
    res = arb(0)
    peak = arb(0)
    for i in range(1,N+2):
        u,w = v[i-1],v[i]
        P,X,R,Q = enclosure(Z[i],u,w,E)
        if i<=N:
            # Independent infinite-prefix residuals for the coefficient.
            assert w<arb('.232') and u<arb('.56')*w
            data = step(w,u,f,Z[i])
            if i==1:
                err = arb('.56')*w
            else:
                err = (abs(data.R-qold)+arb('.12')*err)/arb('.13')
            peak = max(peak,err.upper())
            qold = data.Q
        else:
            other = enclosure(Z[i],u,w,F)
            gap = abs(other[0]-P)
            P,X,R,Q = [x+tau*(y-x) for x,y in zip((P,X,R,Q),other)]
            a = abs(1-X)+abs(R-qold)+arb('.12')*err+abs(1-Q-1/(4*w*w))
        val += Z[i]+P-2*rho.sqrt()
        res += abs(1-X)
        if i>1:
            res += abs(R-prev)
        prev = Q
    res += abs(1-Q-1/(4*v[-1]**2))
    upper = arb('.00003')*gap if mixed else arb(0)
    # Convex tangent lower bound and a fixed-point upper trial, then
    # the uniform geometric bound on the difference to infinite length.
    tail = arb('.00172')*arb('.492')**(N-1)
    B = arb(val,(2*res+upper+tail).upper())
    # Convert an infinite-prefix endpoint residual to the mixed or pure root.
    dy = 100*a
    dtau = (gap+10*dy)/3 if mixed else arb(0)
    du = dy+1000*dtau
    U = arb(v[N],du.upper())
    T = arb(tau,dtau.upper())
    if mixed:
        assert T>0 and T<arb('.00003')
        if offset.is_zero():
            gamma = gamma_at_split(f,arb(Z[-1],du.upper()),U,arb(v[-1],du.upper()),T)
            print_interval('split.gamma',gamma)
            print_interval('split.gamma/(2*sqrt(rho))',gamma/(2*rho.sqrt()))
    x = arb(v[N-m],(du+peak/arb('.44')).upper())
    assert x>0
    r = (1-2*f-f*f)/(1+f*f)
    alpha = r/(1+(1-r*r).sqrt())
    assert arb('.49')<alpha<arb('.501')
    tail_H = 100000*x/(arb('.44')*alpha)
    assert tail_H<arb('.5')
    H = x*arb(1,(2*tail_H).upper())/alpha**m
    B0 = step(arb(0),arb(0),f,rho.sqrt().mid()).B
    coeff = B0*(1-alpha**2)*H**2/(2*alpha)
    return B,T,U,coeff,alpha**2


def print_interval(name,value):
    p = value*10**40
    q = p.floor().unique_fmpz()
    assert q is not None and q<p<q+1,(name,value.str(55))
    a,b = divmod(int(q),10**40)
    print(name,'lower=%d.%040d'%(a,b),'width=1e-40')


def common_bounds():
    Z,u,v = [arb(arb(s),arb('.000321')) for s in ('1.03238','.22718','.512213')]
    f = arb(arb('.09236'),arb('.000061'))
    c = f*(1-f)
    assert c/(arb('1.05')+arb('.232'))**2>arb('.05')
    assert c/(1+f)<arb('.08')
    D = Z*(Z+v-u)-4*c*u*v
    p = 1/Z+f*(Z+(v-u)*f)/D
    A = v+1/(4*v)+Z+p-2*(1+f).sqrt()
    assert A-u*arb('.08')>arb('.965') and A-u*arb('.05')<arb('.976')


def main():
    points,f0 = trial(630)
    fc = root_box(points,f0)
    ctx.dps = 190
    common_bounds()
    N,m = 380,175
    f = arb(6)/65
    z = arb(0)
    scale = 2*(1+f).sqrt()
    critical = certify(fc,z,N,m,False)
    pure = certify(f,z,N,m,False)
    split = certify(f,z,N,m,True)
    odd = certify(f,arb(1)/130,N,m,True)
    assert pure[0]<odd[0]<split[0]
    assert split[3]<odd[3]<pure[3]
    for key,result in [('critical',critical),('pure',pure),('split',split),('odd',odd)]:
        for i,var in enumerate(('B','tau','U','coeff','lambda')):
            if var=='tau' and result[i].is_zero():
                continue
            print_interval(key+'.'+var,result[i])
    for key,a,b in [('split-pure',split,pure),('odd-pure',odd,pure),('split-odd',split,odd)]:
        print_interval(key+'.gain',a[0]-b[0])
        print_interval(key+'.rounds',(a[0]-b[0])/scale)
        print_interval(key+'.coeff',b[3]-a[3])
    print('PASS: infinite angle constants, differences and convergence coefficients.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled.')
    main()
