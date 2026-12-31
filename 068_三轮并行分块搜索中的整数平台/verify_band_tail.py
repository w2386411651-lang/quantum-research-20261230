"""Interval checks on the decay of the optimal terminal gain.
Python 3.11+ and python-flint 0.9.0. Assertions required.
"""
from verify_band_four import A, Mat, Q, asball, ratio, sh, ctx, I, W, ZMAX
ctx.prec=300

def gain(j,f,z):
    f,z=map(asball,(f,z))
    ratio(f)
    t=A(0)
    a=sh.center(j,t,z)
    for _ in range(2):
        F,M,_=sh.deriv(a,t,z)
        a=[v.mid() for v in (sh.column(a)-M.solve(F)).entries()]
    F,M,_=sh.deriv(a,t,z)
    C=Mat([[v.mid() for v in row] for row in M.inv().tolist()])
    assert not C.det().contains(0)
    rad=A('1e-58')
    n=len(a)
    y=sh.rect(a,[rad]*n)
    _,D,_=sh.deriv(y,t,z)
    for i,(x,row) in enumerate(zip((C*F).entries(),(C*D).tolist())):
        assert abs(x)+sum(abs(v-int(i==k)) for k,v in enumerate(row))*rad<rad
    assert all(A('1.02')<p<A('1.06') for p in y[:j-1])
    v=y[j:2*j]
    assert all(A(0)<p<A('.232') for p in v[:-1])
    assert all(x<A('.56')*w for x,w in zip(v[:-2],v[1:-1]))
    for q,p in zip([y[j-1],v[-2],v[-1],y[-1]],['1.029080','.229270','.511315','.001895']):
        assert abs(q-A(p))<A('0.000070')
    return 2*(sum(y[:j])+v[-1]-j*(1+f).sqrt())

def test(j,f,z):
    w=f*(1-f)/(1+f)
    lam=(1-2*f-w)/(1-w)
    if f==I:assert lam==Q(119,145)
    l=asball(lam)
    r=l/(1+(1-l*l).sqrt())
    a,b,c=(gain(i,f,z) for i in [j,j+1,j+2])
    assert a>b>c
    v=(b-c)/(a-b)
    coef=(a-b)/((1-r*r)*r**(2*(j-2)))
    print('J',j,'f',f,'z',z,'ratio',v.str(20),'error',(v-r*r).str(10),'C estimate',coef.str(16),flush=True)
    if f==I and j==30:
        assert A('8.52e-18')<r*r-v<A('8.54e-18')
        assert abs(coef-A('0.0008403368720177180' if z else '0.0008402612745779343'))<A('1e-19')
    return v,r*r,coef

def main():
    if not __debug__: raise SystemExit("Keep assertions enabled")
    for j,f,z in [(13,I,0),(20,I,0),(30,I,0),(30,I,ZMAX),(24,I-W,0),(24,I+W,0)]:
        test(j,f,z)
    print("PASS: 18 interval solutions. Asymptotic statement uses the proof.")

if __name__=='__main__':main()
