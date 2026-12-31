"""Four-round least overtaking database block lengths.
Python 3.11+, python-flint 0.9.0; keep assertions enabled.
The --quick option certifies the exact final transition only.
"""
import sys
from verify_band_four import (A, Jet, Mat, Q, asball, hull, ratio, deriv,
                              score, test, I, ZMAX, ctx)
import verify_analytic_short as sh

FIRST = 2314374
LAST = 2335518
MAXK = 587934958
D0 = 12*(FIRST-1)+1
D1 = 12*LAST+1


def first_derivatives(y, t, z, f):
    """Each Jet here is the value and its t derivative at fixed z,f."""
    _, J, Qp = deriv(y, t, z, f)
    C = Mat([[q.mid() for q in row] for row in J.inv().tolist()])
    assert not C.det().contains(0)
    # Solve for -Y_t. Preconditioning is only used to narrow the balls.
    yt = (C*J).solve(C*Mat([[row[0]] for row in Qp.tolist()])).entries()
    assert all(q.is_finite() for q in yt)
    V = [Jet(q, [-d]) for q,d in zip(y, yt)]
    T = Jet(t, [A(1)])
    S = Jet(z, [A(0)])
    B = Jet(f, [A(0)])
    ratio(B)
    trace = sh.system(V, T, S, True)
    Z, u, v, _, g, ge = trace[0]
    p = (1+B)*(1+B)/4-S
    a = Z+v-u
    d = Z*a
    r = 2*p-B*(1+B)
    L = d*r-8*u*v*p*(p-B)
    D = d*d-4*u*v*d*r+16*u*u*v*v*p*(p-B)
    den = (1+T*Z*g)*D+4*T*u*(Z+v)*L
    # Last-step derivative via the exact two-root factorization.
    dV = -16*u*v*sh.signs(trace[0])[-1]*(p-B)/den
    for a,b,c,_,d,e in trace[1:]:
        dV *= sh.branch(a,b,c,T,d)[1]
    mz = dV*V[-1]/4
    # The outer Jet tracks f with Y fixed. The inner one tracks t with Y(t).
    def wrap(x, i=0):
        return Jet(x, [Jet(A(i), [A(0)])])
    ratio(wrap(B, 1))
    try:
        mf = sh.system([wrap(x) for x in V], wrap(T), wrap(S), True)[-1][-1].d[0]/4
    finally:
        ratio(f)
    return mz.b/576, mz.d[0]/576, mf.b, mf.d[0]


def uniform(quick):
    f = hull(Q(FIRST-1, D0), I)
    K0 = MAXK-1 if quick else 10000
    N, R = (1 if quick else 256), 10
    count = 0
    for i in range(N):
        t = hull(Q(i,K0*N),Q(i+1,K0*N))
        seed = None
        for j in range(R):
            z = hull(ZMAX*j/R,ZMAX*(j+1)/R)
            y = test(f,t,z,seed)
            assert y and score(y,t,z,f) is not None
            mz,dz,mf,df = first_derivatives(y,t,z,f)
            assert mf>A("3.54") and -A("12e-9")<mz<0
            assert -160<df<-145 and -A("1.5e-6")<dz<A("3.2e-7"), (i,j,df,dz)
            seed = [a.mid() for a in y]
            count += 1
    print("PASS: mixed partials on",count,"boxes for K>=",K0,flush=True)


def mass(f,t,z):
    f,t,z = map(asball,(f,t,z))
    y = test(f,t,z)
    assert score(y,t,z,f) is not None
    return 2*(sum(y[:4])+y[7])


def gap(k,t,base):
    a,b = 13*k+1,12*k+1
    assert 13*b-12*a==1
    return mass(Q(k,b), t, Q(a%2,4*b*b))-base


def endpoints():
    assert 2*D0>D1
    assert Q(145,12*D1)-Q("3.2e-7") > Q("1.1e-7")
    assert Q(160,12*D0)+Q("1.5e-6") < Q("2e-6")
    assert Q("3.54")/(D1*D1)-Q("12e-9")*144/(D0*D0)>Q("4.5e-15")
    assert Q("2e-6")/(22000*22001)<Q("4.5e-15")
    assert Q("2e-6")/(10000*10001)<5*Q("4.5e-15")
    base = mass(I,Q(0),ZMAX)
    lim = gap(LAST,Q(0),base)
    assert A("2.88900e-15") < lim < A("2.88901e-15")
    print("limit difference",lim)
    for K,k in [(10000,FIRST),(22000,2325804),(MAXK-1,LAST-1),(MAXK,LAST)]:
        t = Q(1,K)
        base = mass(I,t,ZMAX)
        a,b = gap(k-1,t,base),gap(k,t,base)
        assert a<0<b
        if K==10000:
            assert A("-0.695")<a*10**15<A("-0.694") and A("3.931")<b*10**15<A("3.932")
        elif K==22000:
            assert A("-2.631")<a*10**15<A("-2.630") and A("1.960")<b*10**15<A("1.961")
        elif K==MAXK-1:
            assert A("-4.563")<a*10**15<A("-4.562")
        else:
            assert A("4.562")<b*10**15<A("4.563")
        print("K",K,"first k",k,"m,n",13*k+1,12*k+1,"mass gaps",a,b,flush=True)
        if K in (MAXK-1, MAXK):
            r = b if K==MAXK-1 else a
            p = asball(t)*r*(2*base+r)
            print("probability gap for k=2335517",p)
            if K==MAXK-1:
                assert A("3.9719e-25")<r<A("3.9721e-25")
                assert A("1.2563e-32")<p<A("1.2565e-32")
            else:
                assert A("-2.4485e-24")<r<A("-2.4483e-24")
                assert A("-7.745e-32")<p<A("-7.744e-32")
    assert (LAST-1)%2==1 and (FIRST-1)%2==1


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    quick = "--quick" in sys.argv
    endpoints()
    uniform(quick)
    print("PASS: final transition" if quick else "PASS: staircase and final transition")
