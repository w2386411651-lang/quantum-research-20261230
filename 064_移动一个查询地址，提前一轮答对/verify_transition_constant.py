"""Rigorous enclosure of the coefficient of lambda^(J-1).

Run python -B verify_transition_constant.py. Requires python-flint
and verify_critical_infinite.py. The latter supplies trial points only.
No accuracy assertion about their generation is used.
"""
from typing import NamedTuple
from verify_critical_infinite import proposal, arb, ctx


class Step(NamedTuple):
    R: arb
    Q: arb
    B: arb
    P: arb
    M: arb
    Rf: arb
    Qf: arb
    z: arb
    zv: arb
    zu: arb
    zf: arb


def trial(count):
    xs,f = proposal(2*count,8)
    ctx.dps = count//3+60
    c,d = f*(1-f),1-2*f
    points = []
    for r,q in zip(xs,xs[1:]):
        z = (1-((r-q)**2+4*f*r*q)/4).rsqrt().mid()
        v = ((2*f-z*(q-d*r))/(4*c*q)).mid()
        points.append((v,z))
    return points,f


def normalize(v,u,f,z):
    assert z>1 and z<arb('1.05')
    c = f*(1-f)
    D = z*(z+v-u)-4*c*v*u
    H = (z+f*(v-u))**2+c*(v+u)**2
    r = 1/(z*z)+f*H/(D*D)-1
    return arb(z,abs(r).upper())


def step(v,u,f,trial_z):
    z = normalize(v,u,f,trial_z)
    c,d = f*(1-f),1-2*f
    D = z*(z+v-u)-4*c*v*u
    t = z+f*(v-u)
    w = c*(u+v)**2
    H = t*t+w
    a,b = z+2*f*v,z-2*f*u
    s = 2*c/D**3
    e = s*a*(z*z+4*f*v*z+2*f*v*(v+d*u))
    q = s*b*(z*z-4*f*u*z+2*f*u*(u+d*v))
    T = 2/z**3+2*f*(t*H+w*(2*z+v-u))/D**3
    # Recheck the ordering of the mixed derivatives directly on X.
    Xv = f*((2*f*t+2*c*(v+u))*D-2*H*(z-4*c*u))/D**3
    Xu = f*((-2*f*t+2*c*(v+u))*D+2*H*(z+4*c*v))/D**3
    assert (Xv+q).contains(0) and (Xu-e).contains(0)
    B = s*a*b*d*z-e*q/T
    P = s*a*a*(z+4*c*v)-e*e/T
    M = s*b*b*(z-4*c*u)-q*q/T
    Hf = 2*t*(v-u)+d*(v+u)**2
    zf = ((H+f*Hf)/(D*D)+8*f*H*d*u*v/D**3)/T
    R,Q = c*a*a/(D*D),c*b*b/(D*D)
    Rf = (d*a*a+4*c*v*a)/(D*D)+8*d*u*v*R/D-e*zf
    Qf = (d*b*b-4*c*u*b)/(D*D)+8*d*u*v*Q/D-q*zf
    return Step(R,Q,B,P,M,Rf,Qf,z,-q/T,e/T,zf)


def check_path(points,f):
    assert f>arb('.079') and f<arb('.100')
    u = arb(0)
    c = f*(1-f)
    bound = arb(0)
    for i,(v,z) in enumerate(points):
        assert v.is_exact() and z.is_exact()
        last = i+1==len(points)
        if last:
            assert arb('.509')<v<arb('.514') and arb('.17')<u<arb('.26')
        else:
            assert v>0 and v<arb('.26') and u<arb('.56')*v
        z = normalize(v,u,f,z)
        D = z*(z+v-u)-4*c*v*u
        R,Q = c*((z+2*f*v)/D)**2,c*((z-2*f*u)/D)**2
        if i==0:
            err = arb('.56')*v
        else:
            err = abs(R-prev)+arb('.114')*err
            if not last:
                err /= arb('.13')
        if not last:
            bound = max(bound,err.upper())
            u,prev = v,Q
    ev = abs(Q-1+1/(4*v*v))/3
    eu = (err+arb('.1')*ev)/arb('.09')
    return u,v,z,eu.upper(),ev.upper(),bound


def root_box(points,f0):
    assert f0.is_exact()
    u,v,z,eu,ev,_ = check_path(points,f0)
    h = (1+f0)/2
    w = 4*v*u/(z*(z+v-u))
    r = 4*v*u/(z*(v-u))
    C = 1-r*(h+f0)-w*f0*h*(1-r)
    G = (1-f0)**2*(v-u)*C/(2*z*(z+v-u)*(1-w*f0*(1-f0))*(1-w*h*(1-h)))
    radius = 500*(ev+eu+abs(G))
    return arb(f0,radius.upper())


def slopes_at_tie(v,u,f,t):
    # The tie factor vanishes. Only its differential contributes.
    h = (1+f)/2
    z = t.z
    S = z*(v-u)
    K = 4*v*u
    D = z*z+S
    w = K/D
    pref = (1-f)**2/(2*z*D*(1-w*f*(1-f))*(1-w*h*(1-h)))
    eta = t.B/(t.M+1/(2*v**3))
    tau = t.Qf/(t.M+1/(2*v**3))
    def diff(vp,up,fp):
        zp = vp*t.zv+up*t.zu+fp*t.zf
        Sp = zp*(v-u)+z*(vp-up)
        Kp = 4*(vp*u+v*up)
        wp = (Kp-w*(2*z*zp+Sp))/D
        return pref*(Sp-Kp*(h+f)-3*K*fp/2-w*f*h*(Sp-Kp)
                     -(wp*f*h+w*(h+f/2)*fp)*(S-K))
    bG,aG = -diff(eta,1,0),diff(tau,0,1)
    # Independent check by differentiating the unscaled potentials.
    def phi_x(x):
        Dx = D-K*x*(1-x)
        return (z+2*(v-u)*x)/Dx+K*(1-2*x)*x*(z+(v-u)*x)/Dx**2
    Dh = D-K*h*(1-h)
    Xh = 2*h*((z+(v-u)*h)*(2*z+v-u)-Dh)/Dh**2
    Rh = 2*h*(1-h)*((z+2*v*h)/Dh)**2
    Qh = 2*h*(1-h)*((z-2*u*h)/Dh)**2
    GV = Qh-t.Q+(Xh-1)*t.zv
    GU = t.R-Rh+(Xh-1)*t.zu
    Gf = phi_x(f)-phi_x(h)+(Xh-1)*t.zf
    assert (bG+GU+eta*GV).contains(0) and (aG-Gf-tau*GV).contains(0)
    psi = -(2*(v-u)*Dh-2*K*h*(z+(v-u)*h)-2*K*(2*h-1)*phi_x(h)*Dh)/Dh**2
    return eta,tau,bG,aG,psi


def evaluate(count,m):
    points,f0 = trial(count)
    assert 1<=m and m+3<len(points)
    f = root_box(points,f0)
    u,v,_,eu,ev,bound = check_path(points,f)
    u = arb(u,eu)
    v = arb(v,(ev+arb('.03')*eu).upper())
    end = step(v,u,f,points[-1][1])
    radius = (eu+bound/arb('.44')).upper()
    # Orbit error by geometric summation of .56-Lipschitz backtracking.
    x = [arb(points[-2-i][0],radius) for i in range(m+2)]
    assert all(p>0 for p in x)
    pre = [step(x[i],x[i+1],f,points[-2-i][1]) for i in range(m+1)]
    zero = step(arb(0),arb(0),f,(1+f).sqrt().mid())
    beta = (1-2*f-f*f)/(1+f*f)
    alpha = beta/(1+(1-beta*beta).sqrt())
    assert arb('.49')<alpha<arb('.5')
    # A common tail bound for the normalized orbit and its derivative.
    S = 100000*x[m]/(arb('.44')*alpha)
    assert S>0 and S<arb('.5')
    factor = arb(1,(2*S).upper())
    H = x[m]*factor/alpha**m
    H1 = factor
    a = arb(alpha,(100000*x[m]).upper())
    k = arb(0,(9*x[m]).upper())
    for i in reversed(range(m)):
        t,r = pre[i],pre[i+1]
        D = t.P+r.M-r.B*a
        assert D>arb('.13')
        a,k = t.B/D,(r.Qf+r.B*k-t.Rf)/D
        H1 *= a/alpha
    eta,tau,bG,aG,psi = slopes_at_tie(v,u,f,end)
    FU = end.P-end.B*eta+pre[0].M-pre[0].B*a
    Ff = end.Rf-end.B*tau-pre[0].Qf-pre[0].B*k
    slope = aG+bG*Ff/FU
    coeff_U = zero.B*(1-alpha*alpha)*H*H1/(alpha*FU)
    coeff_G = bG*coeff_U
    coeff = coeff_G/slope
    return {'f':f,'alpha':alpha,'lambda':alpha*alpha,'U':u,'V':v,
            'H':H,'H1':H1,'b_G':bG,'F_U':FU,'F_f':Ff,'slope':slope,
            'psi':psi,'psi/slope':psi/slope,'C_U':coeff_U,'C_V':eta*coeff_U,
            'C_G':coeff_G,'c_star':coeff}


def certify():
    results = evaluate(1800,870)
    for key,t in results.items():
        length = 250 if key=='c_star' else 40
        scaled = t*10**length
        lower = scaled.floor().unique_fmpz()
        assert lower is not None and lower<scaled<lower+1
        digits = str(lower).zfill(length)
        if key=='c_star':
            assert digits==(
                '15957053693172037031813690021542765446862531952323'
                '90558209104263621249794406760626735684241109244603'
                '58322125622806847713314487039883695110123966206161'
                '99350403202525464350982362067486763961519101739641'
                '22318208099066752574312381136040018210178506651356')
        print(key,'lower=0.'+digits,'width=1e-'+str(length))
    print('PASS: all coefficients and the infinite product remainder.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled.')
    certify()
