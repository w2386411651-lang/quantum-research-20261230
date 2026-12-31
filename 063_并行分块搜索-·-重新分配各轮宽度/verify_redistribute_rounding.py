"""Exact polynomial inequality and finite angle tests for discrete widths."""
from flint import arb as R, fmpq as Q, fmpq_poly as P, ctx
from math import comb
ctx.prec = 192


def check_constant():
    x = P([0,1])
    # f(1-f)(4+5f)/(4*(1+f)^(3/2)) < .222
    test = 16*Q(222,1000)**2*(1+x)**3-x**2*(1-x)**2*(4+5*x)**2
    d = test.degree()
    h = Q(1,64)
    for m in range(64):
        poly = test(P([h*m,h]))
        for i in range(d+1):
            assert sum(poly[j]*comb(i,j)/comb(d,j) for j in range(i+1)) > 0
    assert 3-2*R(2).sqrt() < R(".172")
    assert R(".222")*(R(16)/15)/(1+(1-R(".172")*16/15).sqrt()) < R(1)/8
    print("PASS: 64 exact Bernstein checks and the 1/8 constant.")


def example(J,K,n):
    h = (R(1)/K).sqrt()
    omega = h.asin()
    def beta(w):
        return 2*(R(w)/(K*n)).sqrt().asin()
    target = (R.pi()/2-omega)/J
    root = K*n*(target/2).sin()**2
    m = int(root.floor().unique_fmpz())
    assert beta(m) < target < beta(m+1)
    T = J*(m+(target-beta(m))/(beta(m+1)-beta(m)))
    assert T < R(K*n)/2
    lower = int(T.ceil().unique_fmpz())
    upper = int((T+(R(n)/8 if n>1 else 0)).ceil().unique_fmpz())
    a,u = divmod(upper,J)
    b = a+int(u>0)
    assert n <= a <= b and 16*b <= K*n
    def d2(w):
        f=R(w%n)/n
        y=R(w)/n
        return f*(1-f)/(y*(1-y/K))
    dmax=max(d2(a).upper(),d2(b).upper())
    theta=(h*((1-dmax)/(1-dmax/K)).sqrt()).asin()
    assert theta+(J-u)*beta(a)+u*beta(b) > R.pi()/2
    for z in range(lower,upper):
        e,r = divmod(z,J)
        d=max(d2(e).upper(),d2(e+int(r>0)).upper())
        th=(h*((1-d)/(1-d/K)).sqrt()).asin()
        if th+(J-r)*beta(e)+r*beta(e+1)>R.pi()/2:
            upper,a,u,b=z,e,r,e+int(r>0)
            break
    print(J,K,n,"T",T.str(10),"limits",lower,upper,
          "balanced",a,J-u,b,u,"gap",upper-lower)
    return lower,upper


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    check_constant()
    bounds = [(11179,11179),(22172,22172),(33155,33155),(44135,44135),
              (55114,55114),(66091,66092),(77069,77069),(88046,88046),
              (714999,715002),(2199970,2199978)]
    for n,answer in zip((1,2,3,4,5,6,7,8,65,200),bounds):
        assert example(10000,178339783,n) == answer
    print("PASS: 10 finite discrete total-width intervals.")
