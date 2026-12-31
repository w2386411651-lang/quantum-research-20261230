"""Finite one-slot certificates with a queryable large block.

Run with Python 3.11+ and python-flint 0.9.0. No external input.
"""
from pathlib import Path
import sys

try:
    from flint import arb as R, ctx
except ImportError:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / ".research-deps"))
    from flint import arb as R, ctx


def prefix(T, beta, r, eps, p):
    """Return the small side at T-2, the large side at T and two directions."""
    q = (p*r).sin()/r
    cb, sb = beta.cos(), beta.sin()
    ca, sa = (r*beta).cos(), (r*beta).sin()
    x, y, z, u, v, w = map(R, (1, 0, 0, 1, 0, 0))
    last = []
    for i in range(T):
        t = beta*(2*i+1)/2
        theta = eps*(q - (1-r*r)*(r*(p-t)).sin()/r)
        c, s = theta.cos(), theta.sin()
        # Large side rotates about (-s,c) in every round.
        proj = -s*u+c*v
        change = (ca-1)*proj-sa*w
        u -= s*change
        v += c*change
        w = sa*proj+ca*w
        # Small side rotates about (c,s) through round T-2.
        if i < T-2:
            proj = c*x+s*y
            change = (cb-1)*proj-sb*z
            x += c*change
            y += s*change
            z = sb*proj+cb*z
        else:
            last.append((c,s))
    assert (x*x+y*y+z*z).contains(1) and z>0
    assert (u*u+v*v+w*w).contains(1)
    return x,y,z,u,v,last


def finish(K, S, h, xi, data):
    x,y,whole,u,v,last = data
    d = R(K-1).sqrt()*h
    c = (1-R(K)/S).sqrt()
    g = (1-h*h).sqrt()
    q,z = d*whole/g,c*whole/g
    assert q>0 and z>0 and (x*x+y*y+q*q+z*z).contains(1)
    for (i,j),coef in zip(last,(xi,R(1)),strict=True):
        amp = h*(i*x+j*y)+d*coef*q+c*z
        x -= 2*h*amp*i
        y -= 2*h*amp*j
        q = ((coef*q-2*d*amp)**2+(1-coef*coef)*q*q).sqrt()
        z = abs(z-2*c*amp)
        assert q>0 and z>0 and (x*x+y*y+q*q+z*z).contains(1)
    cross = u*x+v*y
    inter = x*x+y*y-q*q/(K-1)
    alpha = 1/(1-cross)
    weight = 1/(1+(S-1)*alpha*(inter-cross))
    assert -cross>R('5.89e-12') and inter>R('3.62e-12'), (K,cross,inter)
    assert 0<alpha<1 and 0<weight<1
    assert (alpha*cross+1-alpha).contains(0)
    assert (weight*(alpha*inter+1-alpha)-(1-weight)/(S-1)).contains(0)
    return -cross,inter


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    ctx.prec=224
    S,A,T=98_301_600,147_452_400,7787
    h=1/R(S).sqrt()
    beta=2*h.asin()
    p=R.pi()/2
    delta=T*beta-p
    assert 0<delta<beta
    r=2*(1/R(A).sqrt()).asin()/beta
    assert 0<r<1
    E=p*(1-r*r)/4+(1+r*r)*(2*p*r).sin()/(8*r)
    gap=E-S*(delta+E*delta**2)
    assert gap>R("0.0077")
    print("S*delta", (S*delta).str(12), "E", E.str(12), "gap",gap.str(12))
    # Use the parameters for the largest block count simultaneously.
    ks=sorted(k for k in range(2,3701) if S%k==0)
    assert len(ks)==143 and ks[103:105]==[1312,1332] and ks[-1]==3700
    kappa=(ks[-1]-1)*h
    a=4*kappa/(2*E+3*kappa)
    xi=(5-(2-a)**2)/4
    eps=h*(a+2*h)
    assert 0<a<1 and R(1)/4<xi<1
    data=prefix(T,beta,r,eps,p)
    out={K:finish(K,S,h,xi,data) for K in ks}
    print("xi",xi.str(12),"eps",eps.str(12))
    for j,what in enumerate(("-cross","inter")):
        key=min(ks,key=lambda k:out[k][j])
        assert key==3700 and all(out[key][j]<out[k][j] for k in ks if k!=key)
        print("minimum",what,"at K",key,out[key][j].str(12))
    print("PASS:",len(ks),"equal partitions with full access.")


if __name__=="__main__":
    main()
