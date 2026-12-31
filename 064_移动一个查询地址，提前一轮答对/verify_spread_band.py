"""Rigorous checks for the off-main-block cap, including its sharp edge.

Run python -B verify_spread_band.py. Python 3.11+, python-flint, and the local
critical/transition/saving verifiers. No files are written.
"""
from fractions import Fraction as Q
from verify_wide import I, U, box, dot
from verify_terminal_pair import seg
import verify_critical_uniform as d
import verify_critical_mix as mix
import verify_transition_short as short
from verify_transition_constant import check_path
from verify_saving_limit import arb, ctx, proposal, allocations, enclosure, print_interval


def bounds():
    f0,f1 = mix.FL,mix.FH
    assert f0==Q('.09230') and f1==Q('.09242')
    inside = short.inside
    y = short.Y
    # Each extremum is contained using monotonicity in f and prefix length.
    lo,hi = short.anchor(6,f1),d.tube(32,f0,f0)[0]
    vlo,vhi = short.anchor(6,f0)[-1],d.tube(32,f1,f1)[0][-1]
    u,v = I(lo[-2].lo,hi[1].hi),I(vlo.lo,vhi.hi)
    inside(u,'.22707','.22727')
    inside(v,'.5122','.51222')
    inside(d.norm_root(v,u,f0,f1),'1.03230','1.03245')
    inside(short.anchor(12,f1)[-2],'.22711','.22712')
    # y contains the paths for all N>=6. For N>=12 they also stay in mix.Y.
    du = seg('-.125','-.027')
    for i in range(100):
        r = seg(Q(i,1000),Q(i+1,1000))
        H,b = short.jac(y,r,du)
        h = mix.solve(H,b)
        for x,cap in zip(h,('.35','6.2','.08')):
            inside(x,0,cap)
        inside(h[1],'2.8','5.92')
        inside(dot(b,h),2,5)
        inside(-b[0],'.07','.11')
        # N>=12: only used at tau=0 in the overlapping box.
        H,b,k,g = mix.jac(y,box(0),r)
        inside(g.d[5]-dot(b,mix.solve(H,k)),'-1.1','-.5')
    tau = Q('.00004')
    for (a,b,cap),target in zip([('1.03230','1.03245','.35'),
                                  ('.22707','.22727','5.92'),
                                  ('.51220','.51222','.08')],y):
        mix.inside(seg(Q(a)-tau*Q(cap),b),target)
    for (a,b,cap),target in zip([('1.03230','1.03245','.35'),
                                  ('.22711','.22727','5.92'),
                                  ('.51220','.51222','.08')],mix.Y):
        mix.inside(seg(Q(a)-tau*Q(cap),b),target)
    assert Q('1.1')*(Q('.092369')-f0)<2*tau
    original=short.ZVAR
    try:
        short.ZVAR=seg(0,'.01')
        inside(short.deriv_z(y),'-.008','-.0003')
    finally:
        short.ZVAR=original
    print('PASS: weights, endpoint derivatives, roots and full offset interval 0 <= z <= .01.')


def edge(f):
    # Enclose the infinite stationary root with the certified residual recursion.
    Z,v,_ = proposal(f,arb(0),260,False)
    u,w,z,eu,ev,_ = check_path(list(zip(v[1:],Z[1:])),f)
    u = arb(u,eu)
    w = arb(w,(ev+arb('.03')*eu).upper())
    z = arb(z,(ev+arb('1.03')*eu).upper())
    A = z+w-u
    d0,W = (w-u)/z,4*u*w/(z*A)
    c = 1+f
    M = 1+d0+f*(1+d0*f)/(1-W*f*(1-f))
    c1 = -2*d0+W*(c*(1-d0)-2)-M*W*(W*(1-c)-2)
    c2 = W*(2*d0-W*M)
    zc = c*c/4+f+c1/c2
    assert c2>0 and zc>0 and zc<arb('.01')
    p = c*c/4-zc
    D = 1-W*c*(1-c)+W*(W*(1-c)-2)*p+W*W*p*p
    C = c2*(p-f)/(A*D)
    assert C>0
    return zc,zc.sqrt(),(1-f)/2-zc.sqrt(),C


def displacement(off,C):
    # Use only the exact point f=.09230. The recurrence works on a nonempty
    # enclosing interval as well. All changed parameters are local to this call.
    a,b = Q('.0980489840897950776'),Q('.0980489840897950777')
    assert arb(str(a)) < off < arb(str(b))
    old = d.START,d.STOP
    try:
        d.START,d.STOP = mix.FL,mix.FH
        d.early()
        _,T,_ = d.derivatives(59,mix.FL,mix.FL+Q('1e-18'),seg(a,b))
        short.inside(T,'.70305391449','.70305391451')
    finally:
        d.START,d.STOP = old
    lo,hi = arb('.70305391449')/(2*off*C),arb('.70305391451')/(2*off*C)
    assert arb('724.60145599')<lo and hi<arb('724.60145604')
    print('PASS: off-cap displacement coefficient in (724.60145599,724.60145604).')


def finite_edges():
    f=Q(6,65)
    for n,lo,hi in [(6,'32.11','32.12'), (7,'30.04','30.05'), (8,'29.64','29.65')]:
        points=short.anchor(n,f)
        u,v=points[-2:]
        Z=d.norm_root(v,u,f,f)
        z=mix.coeff([Z,u,v],box(f))[1]
        assert (Q(71,2)-Q(hi))**2*U<65**2*z.lo<=65**2*z.hi<(Q(71,2)-Q(lo))**2*U
        print('J',n+1,'critical outside slots in',lo,hi)


def value(r):
    # Same global convex bound as in verify_saving_limit. Use the uniform
    # truncation bound rather than extrapolating two numerical solutions.
    f=arb(6)/65
    mixed = r>6
    off = arb(71-2*r)/130 if mixed else arb(0)
    N=175
    Z,v,tau = proposal(f,off,N,mixed)
    assert all(x.is_exact() for x in Z+v+[tau])
    assert v[0].is_zero() and 0<=tau<arb('.00004')
    assert all(0<v[i]<1 and 1<Z[i]<arb('1.05') for i in range(1,N+2))
    if not mixed:
        assert tau.is_zero()
    E,F=allocations(f,off)
    val=v[-1]+1/(4*v[-1])
    err=arb(0)
    for i in range(1,N+2):
        p,X,R,Q0=enclosure(Z[i],v[i-1],v[i],E)
        if i==N+1:
            other=enclosure(Z[i],v[i-1],v[i],F)
            gap=abs(other[0]-p) if mixed else arb(0)
            p,X,R,Q0=[a+tau*(b-a) for a,b in zip((p,X,R,Q0),other)]
        val+=Z[i]+p-2*(1+f).sqrt()
        err+=abs(1-X)
        if i>1:
            err+=abs(R-prev)
        prev=Q0
    err+=abs(1-Q0-1/(4*v[-1]**2))
    return arb(val,(2*err+arb('.00004')*gap+arb('.00172')*arb('.492')**(N-1)).upper())


def main():
    bounds()
    ctx.dps=160
    zc,off,eps,C=edge(arb(923)/10000)
    for label,x in [('z_star',zc),('eps_star',eps),('C_star',C)]:
        print_interval(label,x)
    displacement(off,C)
    zc,off,eps,C=edge(arb(6)/65)
    print_interval('z_c(6/65)',zc)
    print_interval('eps(6/65)',eps)
    q=arb(71)/2-65*off
    assert arb('29.51')<q<arb('29.52')
    finite_edges()
    E=value(6)
    last=E
    for r in range(30,36):
        B=value(r)
        assert B>last
        print_interval('r='+str(r)+' density',(B-E)/(2*(arb(71)/65).sqrt()))
        last=B
    print('PASS: sharp cap, first gains, limiting angular densities for 71/65.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled.')
    main()
