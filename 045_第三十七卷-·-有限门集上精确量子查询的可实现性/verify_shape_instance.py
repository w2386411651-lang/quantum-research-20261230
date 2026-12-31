"""Two partitions with the same five sizes and identical numbers of blocks."""
from verify_arbitrary_instance import R,ctx,good,prefix

def main():
    if not __debug__: raise SystemExit("keep assertions enabled")
    ctx.prec=224
    S,T=98_301_600,7787
    B,M=8_191_799,8_191_805
    d=(B-4)//23
    assert B==4+23*d and d==356165 and M+5*B==S//2
    u={2:1,4:12,27:3033998,B:1,M:1}
    v={2:1,4:12+4*(d-1),27:3033998-4*d,B:5,M:1}
    assert set(u)==set(v) and v[27]==1609338 and v[4]==1424668
    for part in (u,v):
        assert sum(part.values())==3034013 and all(c>0 for c in part.values())
        assert sum(n*c for n,c in part.items())==S
    h=1/R(S).sqrt()
    p=R.pi()/2
    beta=2*h.asin()
    r=2*(1/R(2*S).sqrt()).asin()/beta
    E=p*(1-r*r)/4+(1+r*r)*(2*p*r).sin()/(8*r)
    delta=T*beta-p
    assert 0<delta<beta/2
    params=prefix(T,h,r,beta,1/R(2).sqrt(),p)
    gm,sm=good(S,h,params,[S//2]+[B]*5+[M])
    print("G",*[x.str(10) for x in gm])
    print("Schur",*[x.str(10) for x in sm])
    assert min(gm)>R("2.99") and min(sm)>R("0.0000142")
    # Restrict only the final projection, never the admissible queries.
    def excluded(k,E):
        rho=R(27*k)/S
        d2=R(k-1)/S
        Rlast=2*delta/(beta-delta)
        amp=((delta/E).sqrt()+beta/2)/(1-h*h).sqrt()
        q=(1-(amp+(Rlast/rho).sqrt())**2).sqrt()-h*amp/rho.sqrt()-(Rlast/d2).sqrt()
        prop=27*d2*q*q
        gap=E*prop-S*(delta+E*delta**2)
        print(k,*[x.str(13) for x in (rho,q,prop,gap)])
        assert q>0 and gap>0
        return gap
    assert excluded(u[27],E)>R("0.05758")
    assert excluded(v[27],R.pi()/4)>R("0.05753")
    assert E-S*(delta+E*delta**2)>R("0.145")
if __name__=='__main__':main()
