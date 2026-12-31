"""Three/four-variable certificates for pure concentrated prefixes.
Run with assertions on and python-flint 0.9.0.  No trajectory of length J
is solved for: only p0, r0, terminal nu and optionally a mixing weight.
"""
import verify_analytic_short as short
import verify_analytic_low as low
from verify_analytic_short import A, Mat, Jet, branch, signs, column, ctx


def root(x):
    if isinstance(x, Jet):
        b = x.b.sqrt()
        return Jet(b, [z/(2*b) for z in x.d])
    return x.sqrt()


def dot(x, y):
    return x[0]*y[0]+x[1]*y[1]


def advance(K, p, r, omega, audit=False):
    """Larger-root transfer.  Returns p',r',omega', Z/s, v/s, s'/s."""
    t = A(1)/K
    f = short.f
    L = 1-2*f
    a = 1-2*(1+f)*t
    b = root(4*f*(1-f)*t)
    det = a*L+b*b

    def invT(x):
        return [(L*x[0]+b*x[1])/det, (b*x[0]-a*x[1])/det]

    beta = [p,-omega*r]
    Tb = [a*p-b*omega*r, b*p+L*omega*r]
    U = [p-a*Tb[0]-b*Tb[1], -omega*r-b*Tb[0]+L*Tb[1]]
    left, right = invT([p,-r]), invT(U)
    m = dot(right,right)+dot(beta,U)
    n = dot(left,right)
    disc = n*n-m*(dot(left,left)-1)
    z = (n+root(disc))/m
    Z = 1/z
    P, R = [x-z*y for x,y in zip(left,right)]
    S = Tb[0]/P-Z
    v = Tb[1]/R-Z
    if audit:
        assert p>0 and r>0 and p*p+r*r<1
        assert m>0 and disc>0 and z>0
        assert P>0 and R>0 and S>0 and v>0 and 0<=omega<Z
        c = S*P/p
        assert v/(Z+v)<c<1
        assert v-omega*c*c-omega*v/Z*(1-c)**2>0
        check_allocation(K,Z,omega,v,K/S,None)
    return P,R,v/S,Z,v,S


def check_allocation(K,Z,u,v,g,mode):
    """None: pure E.  0: E plus exact balance.  q>0: E plus first neighbor."""
    t = A(1)/K
    ge = branch(Z,u,v,t,g)[0]
    row = Z,u,v,t,g,ge
    arg,amin,neg,w,k,h = signs(row)
    assert Z>u and u>=0 and v>0 and g>0
    assert arg>0 and amin>0 and neg>0 and w<A('0.5') and k<4
    if mode is None:
        assert u==0 or h>0 or low.slope(*row)<0
        assert ge>branch(Z,u,v,t,g,A(0))[0]
    else:
        assert u>0
        assert h>0 if mode==0 else h<0


def terminal_cubic(K,a,omega,x):
    """Coefficients c1,c2,c3 of det(I+nu L R), evaluated by a 3x3 matrix."""
    t = A(1)/K
    e = [root(t),root(t),root(1-2*t)]
    d = [1-2*x,1-2*(short.rho-x),A(1)]
    b = [i*j for i,j in zip(e,d)]
    L = Mat([[K*e[i]*e[j]-int(i==j) for j in range(3)] for i in range(3)])
    R = Mat([[int(i==j)*(d[i]**2/a+(1-d[i]**2)/(a-omega))
              +b[i]*b[j]/(a*(a-1)) for j in range(3)] for i in range(3)])
    M = L*R
    def tr(X):
        return sum(X[i,i] for i in range(3))
    return tr(M),(tr(M)**2-tr(M*M))/2,M.det()


def equations(vec,J,K,mode,audit=False):
    t = A(1)/K
    p,r,nu = vec[:3]
    omega = A(0)
    for _ in range(J-1):
        p,r,omega,_,_,_ = advance(K,p,r,omega,audit)
    a = p*p+omega*r*r
    Z = a-nu
    g = 1/nu
    first = branch(Z,omega,nu,t,g)
    mixed = mode is not None
    residual = [t*first[0]-1]
    if mixed:
        z = A(0) if mode==0 else (A(11)/24-A(1)/(12*mode))**2
        last = branch(Z,omega,nu,t,g,z)
        residual.append(t*(last[0]-first[0]))
        step = [x+vec[-1]*(y-x) for x,y in zip(first,last)]
    else:
        step = first
    _,c2,X,R,Qout = step
    residual.extend([X-Qout-c2*g*g/4,R-r*r*X])
    if audit:
        assert p>0 and r>0 and p*p+r*r<1
        assert 0<omega<Z and nu>0 and a<1
        check_allocation(K,Z,omega,nu,g,mode)
        f = short.f
        cols = [terminal_cubic(K,a,omega,f)]
        if mixed:
            assert 0<vec[-1]<1
            x = short.rho/2 if mode==0 else f+A(1)/(12*mode)
            cols.append(terminal_cubic(K,a,omega,x))
            diff = [u-v for u,v in zip(cols[1],cols[0])]
            assert diff[0]<0
            assert (diff[0]-8*t*(x*(short.rho-x)-f)/(a*(a-1))).contains(0)
            assert (diff[0]+nu*(diff[1]+nu*diff[2])).contains(0)
        else:
            b,c,d = cols[0]
            assert (b+2*c*nu+3*d*nu*nu).contains(0)
        for b,c,d in cols:
            assert (1+nu*(b+nu*(c+nu*d))).contains(0)
        assert (4*t*p*p*X-1).contains(0)
    return residual


def deriv(y,J,K,mode):
    n = len(y)
    jets = [Jet(x,[A(int(i==j)) for j in range(n)]) for i,x in enumerate(y)]
    out = equations(jets,J,K,mode)
    return column([q.b for q in out]),Mat([q.d for q in out])


def certify(J,K,mode,guess):
    y = [A(x).mid() for x in guess.split()]
    assert len(y)==3+int(mode is not None)
    for _ in range(5):
        F,M = deriv(y,J,K,mode)
        y = [x.mid() for x in (column(y)-M.solve(F)).entries()]
    radius = A(1)/10**95
    box = [x+A(0,radius.upper()) for x in y]
    F,M = deriv(y,J,K,mode)
    _,D = deriv(box,J,K,mode)
    C = M.inv()
    assert all(abs(x)<radius/4 for x in (C*F).entries())
    assert all(sum(abs(x-int(i==j)) for j,x in enumerate(row))<A(1)/4
               for i,row in enumerate((C*D).tolist()))
    equations(box,J,K,mode,True)
    prob = box[0]**2
    assert 0<prob<1
    print('J',J,'K',K,'mode',mode,'variables',len(y),'P',prob.str(19))


# Guesses only.  The actual proof uses the interval tests in certify().
EXAMPLES = [
    (2,17,19,'0.95148949291319773982754092579 0.07103780427888175386960876665 '
             '0.1273107757889774852080917075 0.00001621525963378046143594393'),
    (3,68,1,'0.7690605042995235114144619588 0.1598362640061399334448729047 '
            '0.04223893250061470648647015154 0.00621167499556682742884796615'),
    (3,274,None,'0.4225543730696521617905417869 0.2260907709154517130955419485 '
                '0.01117041979818312507587860807'),
    (4,69,0,'0.9010544616616841732184306584 0.1120765810249983525131827967 '
            '0.04168045630786941262670233845 0.0041190052306420531828985077'),
    (5,69,0,'0.9805904673473945874709843205 0.05148811685652642247271087440 '
            '0.04168095329668312729553211420 0.0047607556046221679923585165'),
    (6,100,0,'0.9753991015018359771500342689 0.05828838189471190663328867073 '
             '0.02952075454499255517278285315 0.0039500289808048771512931846'),
    (8,200,0,'0.9481538066347207035460740134 0.08440803830960371215026143456 '
             '0.01518805302745449200470946825 0.0029276447192236634696207799'),
    (12,1000,0,'0.7316987113495634945008200291 0.1810679705265101192123574980 '
               '0.00310669125455126677071158812 0.0020925625134540644253619699'),
]


def checks():
    old = ctx.prec,short.f,short.rho,short.H,low.f,low.rho
    try:
        ctx.prec = 600
        short.f = low.f = A(1)/12
        short.rho = low.rho = A(13)/12
        short.H = short.rho/2
        for data in EXAMPLES:
            certify(*data)
    finally:
        ctx.prec,short.f,short.rho,short.H,low.f,low.rho = old


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    checks()
