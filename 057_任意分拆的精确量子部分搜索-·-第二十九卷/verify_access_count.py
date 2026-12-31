"""Check numerical values of the asymptotic constants in the phase comparison."""
from flint import arb as R, ctx
ctx.prec=192
if not __debug__: raise SystemExit('keep assertions enabled')
p=R.pi()/2
def crit(a,k):
    return 5*k/2-8*k*k/(2*a+3*k) if k<2*a else a
for t in [R(11)/10,R(3)/2,R(2),R(4),R(10)]:
    l=1/t.sqrt()
    e=p*(1-l*l)/4+(1+l*l)*(2*p*l).sin()/(8*l)
    m=5*p-6*e
    k=4*p*e/(m+(m*m-8*p*e).sqrt())
    assert 0<k<2*e<p and (crit(p/2,k)-e).contains(0)
    gap=e-crit(e,k)
    assert 0<gap<e
    print(*[x.str(9) for x in [t,e,k,gap,2*gap/p,2*e/p]])

def mid(f,left,right,steps=150):
    for _ in range(steps):
        point=(left+right)/2
        u=f(point)
        if u>0:left=point
        else:
            assert u<0
            right=point
    return left.union(right)
t=mid(lambda t:1-3*t-11*t*t-3*t**3,R(0),R(1))
e=t*(5-t)/(2*(1+3*t))
g=t*(1-t)**2/((1+3*t)*(1+t))
lam=mid(lambda l:(1-l**2)/4+(1+l**2)*(2*p*l).sin()/(8*l*p)-e,R(0),R(1),100)
ratio=1/lam**2
assert (p*e-crit(p*e,p*t)-p*g).contains(0)
print("t, k, E, ratio, gain, proportion")
print(*[x.str(16) for x in (t,p*t,p*e,ratio,p*g,2*g)])
assert R("2.29325420636")<ratio<R("2.29325420637")
assert R("0.30102340456")<p*t<R("0.30102340457")
assert R("0.13345111826")<2*g<R("0.13345111827")
print("PASS: phase optimum")
